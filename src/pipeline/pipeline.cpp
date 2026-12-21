#include "arise/pipeline/pipeline.hpp"

#include "arise/chem/molecule.hpp"
#include "arise/core/error.hpp"
#include "arise/core/formula.hpp"
#include "arise/filter/carbon_fit.hpp"
#include "arise/hmbc/partners.hpp"
#include "arise/io/carbon_csv.hpp"
#include "arise/io/correlation_csv.hpp"
#include "arise/io/pasted_peaks.hpp"
#include "arise/io/peak_csv.hpp"

#include <algorithm>
#include <span>
#include <utility>

namespace arise::pipeline {
namespace {

// `error` with its message prefixed by "<what>: ".
core::Error named(std::string_view what, core::Error error) {
    error.message = std::string{what} + ": " + error.message;
    return error;
}

core::Result<std::vector<io::CarbonPeak>> read_carbon(const SpectrumText& spectrum) {
    auto peaks = spectrum.format == TextFormat::Csv ? io::parse_carbon_csv(spectrum.text)
                                                    : io::parse_pasted_carbon(spectrum.text);
    if (!peaks.ok()) {
        return named("13C spectrum", std::move(peaks).error());
    }
    return peaks;
}

core::Result<std::optional<std::vector<io::DeptPeak>>> read_dept(
    std::string_view name, const std::optional<SpectrumText>& spectrum) {
    if (!spectrum.has_value()) {
        return std::optional<std::vector<io::DeptPeak>>{};
    }
    auto peaks = spectrum->format == TextFormat::Csv ? io::parse_dept_csv(spectrum->text)
                                                     : io::parse_pasted_dept(spectrum->text);
    if (!peaks.ok()) {
        return named(name, std::move(peaks).error());
    }
    return std::optional{std::move(peaks).value()};
}

// The CID of a cleaned PubChem candidate, whose name is "CID <n>" (io::import_pubchem_csv).
core::Result<std::uint64_t> cid_of(const io::Candidate& candidate) {
    constexpr std::string_view kPrefix = "CID ";
    const std::string_view name = candidate.name;
    std::uint64_t cid = 0;
    if (!name.starts_with(kPrefix) || name.size() == kPrefix.size()) {
        return core::Error{
            .code = core::ErrorCode::Internal,
            .message = "PubChem candidate without a CID: '" + candidate.name + "'",
        };
    }
    for (const char c : name.substr(kPrefix.size())) {
        if (c < '0' || c > '9') {
            return core::Error{
                .code = core::ErrorCode::Internal,
                .message = "PubChem candidate without a CID: '" + candidate.name + "'",
            };
        }
        cid = (cid * 10) + static_cast<std::uint64_t>(c - '0');
    }
    return cid;
}

// A candidate's fit, and when the fit did not eliminate it, its molecule and perception
// (kept for scoring, so it does not repeat the fit's ring and aromaticity work).
struct Assessed {
    filter::CarbonFit fit;
    std::optional<chem::Molecule> molecule;
    std::optional<chem::Perception> perception;
};

// The candidate's fit: Eliminated when its SMILES does not read or it violates a confirmed
// group; otherwise the carbon fit, with the molecule's perception left in `perception`
// (made only for candidates the groups keep).
core::Result<filter::CarbonFit> fit_of(const chem::Molecule& molecule,
                                       std::span<const nmr1d::CarbonAssignment> peaks,
                                       const filter::ConfirmedGroups& confirmed,
                                       filter::SuggestOptions options,
                                       std::optional<chem::Perception>& perception) {
    filter::CarbonFit fit;
    auto groups = filter::check_confirmed_groups(molecule, confirmed);
    if (!groups.ok()) {
        return std::move(groups).error();
    }
    if (groups.value().tier == filter::Tier::Eliminated) {
        fit.verdict = std::move(groups).value();
        return fit;
    }
    perception.emplace(molecule);
    auto carbon = filter::check_carbon_fit(molecule, *perception, peaks, options);
    if (!carbon.ok() || groups.value().tier == filter::Tier::Active) {
        return carbon;
    }
    // Back-burnered by a group confirmed only as likely (from 1H): keep the carbon fit, list
    // the group's reasons first, and take the worse tier.
    fit = std::move(carbon).value();
    auto reasons = std::move(groups.value().reasons);
    reasons.insert(reasons.end(), fit.verdict.reasons.begin(), fit.verdict.reasons.end());
    fit.verdict.reasons = std::move(reasons);
    fit.verdict.tier = std::max(fit.verdict.tier, groups.value().tier);
    return fit;
}

core::Result<Assessed> assess(const io::Candidate& candidate,
                              std::span<const nmr1d::CarbonAssignment> peaks,
                              const filter::ConfirmedGroups& confirmed,
                              filter::SuggestOptions options) {
    auto molecule = chem::parse_smiles(candidate.smiles);
    if (!molecule.ok()) {
        Assessed unread;
        unread.fit.verdict.tier = filter::Tier::Eliminated;
        unread.fit.verdict.reasons.push_back("the SMILES does not read: " +
                                             molecule.error().message);
        return unread;
    }
    std::optional<chem::Perception> perception;
    auto fit = fit_of(molecule.value(), peaks, confirmed, options, perception);
    if (!fit.ok()) {
        return std::move(fit).error();
    }
    const bool kept = fit.value().verdict.tier != filter::Tier::Eliminated;
    if (!kept) {
        perception.reset();
    }
    return Assessed{
        .fit = std::move(fit).value(),
        .molecule = kept ? std::optional{std::move(molecule).value()} : std::nullopt,
        .perception = std::move(perception),
    };
}

// Candidate indices best first: by the carbon fit (filter::order_by_fit) without keys; with
// keys (one per candidate, none for one not scored), by tier, then scored before unscored,
// then key, then cleaned order.
std::vector<std::size_t> ranking_order(const std::vector<filter::CarbonFit>& fits,
                                       const std::vector<std::optional<double>>& keys) {
    if (keys.empty()) {
        return filter::order_by_fit(fits);
    }
    std::vector<std::size_t> order(fits.size());
    for (std::size_t i = 0; i < order.size(); ++i) {
        order[i] = i;
    }
    std::stable_sort(order.begin(), order.end(), [&](std::size_t a, std::size_t b) {
        if (fits[a].verdict.tier != fits[b].verdict.tier) {
            return fits[a].verdict.tier < fits[b].verdict.tier;
        }
        if (keys[a].has_value() != keys[b].has_value()) {
            return keys[a].has_value();
        }
        return keys[a].has_value() && *keys[a] < *keys[b];
    });
    return order;
}

// The shift tables a ranking scores with: none, 13C only, or 13C and 1H.
struct Tables {
    const predict::ShiftTable* carbon = nullptr;
    const predict::ShiftTable* proton = nullptr;
};

// rank, scoring with the tables there are.
core::Result<Ranking> rank_with(std::string_view formula, std::string_view pubchem_csv,
                                const SpectraText& spectra,
                                const filter::ConfirmedGroups& confirmed,
                                filter::SuggestOptions options, Tables tables);

}  // namespace

core::Result<std::string> search_url(std::string_view formula) {
    const auto parsed = core::Formula::parse(formula);
    if (!parsed.ok()) {
        return parsed.error();
    }
    return io::pubchem_formula_search_url(parsed.value());
}

core::Result<std::vector<nmr1d::CarbonAssignment>> read_spectra(const SpectraText& spectra) {
    const auto carbon = read_carbon(spectra.carbon);
    if (!carbon.ok()) {
        return carbon.error();
    }
    const auto dept135 = read_dept("DEPT-135 spectrum", spectra.dept135);
    if (!dept135.ok()) {
        return dept135.error();
    }
    const auto dept90 = read_dept("DEPT-90 spectrum", spectra.dept90);
    if (!dept90.ok()) {
        return dept90.error();
    }
    nmr1d::DeptSpectra dept{.carbon = carbon.value()};
    if (dept135.value().has_value()) {
        dept.dept135 = std::span<const io::DeptPeak>{*dept135.value()};
    }
    if (dept90.value().has_value()) {
        dept.dept90 = std::span<const io::DeptPeak>{*dept90.value()};
    }
    return nmr1d::classify_carbons(dept);
}

core::Result<std::optional<std::vector<io::ObservedPeak>>> read_protons(
    const SpectraText& spectra) {
    if (!spectra.proton.has_value()) {
        return std::optional<std::vector<io::ObservedPeak>>{};
    }
    auto peaks = spectra.proton->format == TextFormat::Csv
                     ? io::parse_peak_csv(spectra.proton->text)
                     : io::parse_pasted_protons(spectra.proton->text);
    if (!peaks.ok()) {
        return named("1H spectrum", std::move(peaks).error());
    }
    return std::optional{std::move(peaks).value()};
}

core::Result<std::optional<std::vector<io::CorrelationPeak>>> read_hsqc(
    const SpectraText& spectra) {
    if (!spectra.hsqc.has_value()) {
        return std::optional<std::vector<io::CorrelationPeak>>{};
    }
    auto peaks = spectra.hsqc->format == TextFormat::Csv
                     ? io::parse_hsqc_csv(spectra.hsqc->text)
                     : io::parse_pasted_hsqc(spectra.hsqc->text);
    if (!peaks.ok()) {
        return named("HSQC spectrum", std::move(peaks).error());
    }
    return std::optional{std::move(peaks).value()};
}

predict::HsqcScoreOptions hsqc_options() {
    predict::HsqcScoreOptions options;
    options.fit_carbon_offset = true;
    return options;
}

core::Result<std::optional<std::vector<io::CorrelationPeak>>> read_hmbc(
    const SpectraText& spectra) {
    if (!spectra.hmbc.has_value()) {
        return std::optional<std::vector<io::CorrelationPeak>>{};
    }
    auto peaks = spectra.hmbc->format == TextFormat::Csv
                     ? io::parse_hmbc_csv(spectra.hmbc->text)
                     : io::parse_pasted_hmbc(spectra.hmbc->text);
    if (!peaks.ok()) {
        return named("HMBC spectrum", std::move(peaks).error());
    }
    return std::optional{std::move(peaks).value()};
}

predict::HmbcScoreOptions hmbc_options() {
    predict::HmbcScoreOptions options;
    options.four_bond = 0.5;
    return options;
}

core::Result<Suggestions> suggest(const SpectraText& spectra, filter::SuggestOptions options,
                                  filter::ProtonOptions proton_options) {
    const auto peaks = read_spectra(spectra);
    if (!peaks.ok()) {
        return peaks.error();
    }
    const auto protons = read_protons(spectra);
    if (!protons.ok()) {
        return protons.error();
    }
    const auto windows = filter::measured_hallmark_windows();
    if (!windows.ok()) {
        return windows.error();
    }
    Suggestions suggestions{
        .carbon = filter::suggest_groups(peaks.value(), windows.value(), options),
        .proton = {},
    };
    if (protons.value().has_value()) {
        const auto proton_windows = filter::measured_proton_windows();
        if (!proton_windows.ok()) {
            return proton_windows.error();
        }
        suggestions.proton = filter::suggest_groups_from_protons(
            *protons.value(), proton_windows.value(), proton_options);
    }
    return suggestions;
}

std::string_view to_string(TextFormat format) noexcept {
    switch (format) {
        case TextFormat::Csv:
            return "csv";
        case TextFormat::Pasted:
            return "pasted";
    }
    return "";
}

std::optional<TextFormat> text_format_named(std::string_view name) {
    for (const auto format : {TextFormat::Csv, TextFormat::Pasted}) {
        if (to_string(format) == name) {
            return format;
        }
    }
    return std::nullopt;
}

std::optional<chem::Group> group_named(std::string_view name) {
    for (const auto group : chem::kAllGroups) {
        if (chem::to_string(group) == name) {
            return group;
        }
    }
    return std::nullopt;
}

core::Result<Ranking> rank(std::string_view formula, std::string_view pubchem_csv,
                           const SpectraText& spectra, const filter::ConfirmedGroups& confirmed,
                           filter::SuggestOptions options) {
    return rank_with(formula, pubchem_csv, spectra, confirmed, options, {});
}

core::Result<Ranking> rank(std::string_view formula, std::string_view pubchem_csv,
                           const SpectraText& spectra, const filter::ConfirmedGroups& confirmed,
                           filter::SuggestOptions options, const predict::ShiftTable& table) {
    return rank_with(formula, pubchem_csv, spectra, confirmed, options, {.carbon = &table});
}

core::Result<Ranking> rank(std::string_view formula, std::string_view pubchem_csv,
                           const SpectraText& spectra, const filter::ConfirmedGroups& confirmed,
                           filter::SuggestOptions options, const predict::ShiftTable& carbon_table,
                           const predict::ShiftTable& proton_table) {
    return rank_with(formula, pubchem_csv, spectra, confirmed, options,
                     {.carbon = &carbon_table, .proton = &proton_table});
}

namespace {

// The HSQC cross peaks a ranking with `tables` uses: none without a 1H table or an HSQC.
core::Result<std::optional<std::vector<io::CorrelationPeak>>> hsqc_for(const SpectraText& spectra,
                                                                       Tables tables) {
    if (tables.carbon == nullptr || tables.proton == nullptr) {
        return std::optional<std::vector<io::CorrelationPeak>>{};
    }
    return read_hsqc(spectra);
}

// The HMBC cross peaks' partners a ranking uses: none without an HSQC in use or an HMBC.
core::Result<std::optional<std::vector<hmbc::CrossPeakPartners>>> partners_for(
    const SpectraText& spectra, const std::optional<std::vector<io::CorrelationPeak>>& hsqc,
    const std::vector<nmr1d::CarbonAssignment>& peaks) {
    if (!hsqc.has_value()) {
        return std::optional<std::vector<hmbc::CrossPeakPartners>>{};
    }
    const auto hmbc = read_hmbc(spectra);
    if (!hmbc.ok()) {
        return hmbc.error();
    }
    if (!hmbc.value().has_value()) {
        return std::optional<std::vector<hmbc::CrossPeakPartners>>{};
    }
    auto partners = hmbc::find_partners(*hmbc.value(), *hsqc, peaks);
    if (!partners.ok()) {
        return std::move(partners).error();
    }
    return std::optional{std::move(partners).value()};
}

// One candidate's scores: 13C, then HSQC when there are cross peaks, then HMBC when there are
// HMBC cross peaks too. All none when the candidate was eliminated before its molecule was
// kept.
struct Scores {
    std::optional<predict::CarbonScore> carbon;
    std::optional<predict::HsqcScore> hsqc;
    std::optional<predict::HmbcScore> hmbc;
};

core::Result<Scores> scores_of(const Assessed& assessed,
                               const std::vector<nmr1d::CarbonAssignment>& peaks,
                               const std::optional<std::vector<io::CorrelationPeak>>& hsqc,
                               const std::optional<std::vector<hmbc::CrossPeakPartners>>& partners,
                               Tables tables) {
    Scores scores;
    if (tables.carbon == nullptr || !assessed.molecule.has_value() ||
        !assessed.perception.has_value()) {
        return scores;
    }
    const auto& molecule = *assessed.molecule;
    const auto& perception = *assessed.perception;
    // The 13C predictions are made once and shared by the 13C and HSQC scores (both use the
    // default prediction options).
    const auto carbon_predictions =
        predict::predict_carbon_shifts(molecule, perception, *tables.carbon);
    const auto& classes = assessed.fit.most_classes;
    auto carbon = predict::score_carbons(molecule, classes, carbon_predictions, peaks);
    if (!carbon.ok()) {
        return std::move(carbon).error();
    }
    scores.carbon = std::move(carbon).value();
    if (hsqc.has_value()) {
        const auto options = hsqc_options();
        auto scored =
            predict::score_hsqc(molecule, classes, carbon_predictions,
                                predict::predict_carbon_shifts(molecule, perception, *tables.proton,
                                                               options.proton_predict),
                                *hsqc, options);
        if (!scored.ok()) {
            return std::move(scored).error();
        }
        scores.hsqc = std::move(scored).value();
    }
    if (scores.hsqc.has_value() && partners.has_value()) {
        auto scored =
            predict::score_hmbc(molecule, *scores.carbon, *scores.hsqc, *partners, hmbc_options());
        if (!scored.ok()) {
            return std::move(scored).error();
        }
        scores.hmbc = std::move(scored).value();
    }
    return scores;
}

// The ranking key of `scores`: the combined score with an HSQC (and the HMBC's, when it has
// one), else the 13C score.
std::optional<double> key_of(const Scores& scores) {
    if (!scores.carbon.has_value()) {
        return std::nullopt;
    }
    if (!scores.hsqc.has_value()) {
        return scores.carbon->score;
    }
    double key = scores.carbon->score + (kHsqcWeight * scores.hsqc->score);
    if (scores.hmbc.has_value() && scores.hmbc->score.has_value()) {
        key += kHmbcWeight * *scores.hmbc->score;
    }
    return key;
}

core::Result<Ranking> rank_with(std::string_view formula, std::string_view pubchem_csv,
                                const SpectraText& spectra,
                                const filter::ConfirmedGroups& confirmed,
                                filter::SuggestOptions options, Tables tables) {
    const auto parsed = core::Formula::parse(formula);
    if (!parsed.ok()) {
        return parsed.error();
    }
    const auto peaks = read_spectra(spectra);
    if (!peaks.ok()) {
        return peaks.error();
    }
    const auto hsqc = hsqc_for(spectra, tables);
    if (!hsqc.ok()) {
        return hsqc.error();
    }
    const auto partners = partners_for(spectra, hsqc.value(), peaks.value());
    if (!partners.ok()) {
        return partners.error();
    }
    auto imported = io::import_pubchem_csv(pubchem_csv);
    if (!imported.ok()) {
        return std::move(imported).error();
    }
    const auto& candidates = imported.value().candidates;
    std::vector<filter::CarbonFit> fits;
    std::vector<Scores> scores(candidates.size());
    std::vector<std::optional<double>> keys;
    fits.reserve(candidates.size());
    if (tables.carbon != nullptr) {
        keys.resize(candidates.size());
    }
    for (std::size_t i = 0; i < candidates.size(); ++i) {
        auto assessed = assess(candidates[i], peaks.value(), confirmed, options);
        if (!assessed.ok()) {
            return std::move(assessed).error();
        }
        auto scored =
            scores_of(assessed.value(), peaks.value(), hsqc.value(), partners.value(), tables);
        if (!scored.ok()) {
            return std::move(scored).error();
        }
        scores[i] = std::move(scored).value();
        if (tables.carbon != nullptr) {
            keys[i] = key_of(scores[i]);
        }
        fits.push_back(std::move(assessed).value().fit);
    }
    Ranking ranking{
        .formula = parsed.value().hill(),
        .rows = imported.value().rows,
        .removed = std::move(imported.value().removed),
        .candidates = {},
    };
    ranking.candidates.reserve(candidates.size());
    for (const auto index : ranking_order(fits, keys)) {
        const auto cid = cid_of(candidates[index]);
        if (!cid.ok()) {
            return cid.error();
        }
        auto& fit = fits[index];
        const bool both = scores[index].carbon.has_value() && scores[index].hsqc.has_value();
        const auto combined = both ? keys[index] : std::nullopt;
        ranking.candidates.push_back({
            .cid = cid.value(),
            .smiles = candidates[index].smiles,
            .verdict = std::move(fit.verdict),
            .assumed_overlaps = fit.assumed_overlaps,
            .environments_fewest = fit.environments_fewest,
            .environments_most = fit.environments_most,
            .notes = std::move(fit.notes),
            .prediction = std::move(scores[index].carbon),
            .hsqc = std::move(scores[index].hsqc),
            .hmbc = std::move(scores[index].hmbc),
            .combined = combined,
        });
    }
    return ranking;
}

}  // namespace

}  // namespace arise::pipeline
