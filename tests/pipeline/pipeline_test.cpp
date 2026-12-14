// pipeline (plan "web client"): the stateless calls the page makes. Each must give exactly
// what calling the underlying modules directly gives; the real-data case is the committed
// C15H20O3 PubChem search with the benchmark's nmrshiftdb2 spectrum
// (tests/data/reference/benchmark_spectrum.tsv).

#include "arise/pipeline/pipeline.hpp"

#include "arise/chem/molecule.hpp"
#include "arise/chem/perception.hpp"
#include "arise/core/error.hpp"
#include "arise/core/formula.hpp"
#include "arise/filter/carbon_fit.hpp"
#include "arise/filter/groups.hpp"
#include "arise/filter/proton_groups.hpp"
#include "arise/hmbc/partners.hpp"
#include "arise/io/carbon_csv.hpp"
#include "arise/io/correlation_csv.hpp"
#include "arise/io/pasted_peaks.hpp"
#include "arise/io/peak_csv.hpp"
#include "arise/io/pubchem.hpp"
#include "arise/nmr1d/dept.hpp"
#include "arise/predict/hmbc_score.hpp"
#include "arise/predict/hsqc_score.hpp"
#include "arise/predict/score.hpp"
#include "arise/predict/shift_table.hpp"
#include "group_shifts.hpp"
#include "pubchem_fixture.hpp"
#include "reference_fixtures.hpp"
#include "test_molecules.hpp"

#include <gtest/gtest.h>

#include <algorithm>
#include <cstdint>
#include <optional>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

namespace {

using arise::core::ErrorCode;
using arise::filter::ConfirmedGroups;
using arise::filter::SuggestOptions;
using arise::filter::Tier;
using arise::nmr1d::CarbonType;
using arise::pipeline::group_named;
using arise::pipeline::rank;
using arise::pipeline::read_spectra;
using arise::pipeline::search_url;
using arise::pipeline::SpectraText;
using arise::pipeline::SpectrumText;
using arise::pipeline::suggest;
using arise::pipeline::TextFormat;
using arise::test::compound_cid;
using arise::test::compound_formula;
using arise::test::compound_smiles;

constexpr arise::filter::ProtonOptions kProtonDefaults{};

// ---- the benchmark case as the chemist would enter it ----------------------------

struct CasePeak {
    std::string shift;  // as written in benchmark_spectrum.tsv
    CarbonType type;
};

struct Case {
    std::string formula;
    std::vector<CasePeak> peaks;
};

// The fields of a tab-separated line.
std::vector<std::string_view> fields(std::string_view line) {
    std::vector<std::string_view> parts;
    while (true) {
        const auto tab = line.find('\t');
        parts.push_back(line.substr(0, tab));
        if (tab == std::string_view::npos) {
            return parts;
        }
        line.remove_prefix(tab + 1);
    }
}

CarbonType type_named(std::string_view name) {
    for (const auto type : {CarbonType::C, CarbonType::CH, CarbonType::CH2, CarbonType::CH3}) {
        if (arise::nmr1d::to_string(type) == name) {
            return type;
        }
    }
    ADD_FAILURE() << "unknown carbon type '" << name << "'";
    return CarbonType::C;
}

// benchmark_spectrum.tsv: "formula", "record", "structure" and "peak" lines; each peak has
// one type (RDKit's hydrogen count on the record's structure, written by the builder).
Case benchmark_case() {
    const std::string text = arise::test::join_chunks(arise::test::kBenchmarkSpectrumChunks);
    Case c;
    std::string_view rest = text;
    while (!rest.empty()) {
        const auto end = rest.find('\n');
        const auto line = rest.substr(0, end);
        rest = end == std::string_view::npos ? std::string_view{} : rest.substr(end + 1);
        if (line.empty() || line.front() == '#') {
            continue;
        }
        const auto parts = fields(line);
        if (parts[0] == "formula") {
            c.formula = std::string{parts[1]};
        } else if (parts[0] == "peak") {
            EXPECT_EQ(parts.size(), 3U) << line;
            c.peaks.push_back({.shift = std::string{parts[1]}, .type = type_named(parts[2])});
        }
    }
    EXPECT_FALSE(c.formula.empty());
    EXPECT_FALSE(c.peaks.empty());
    return c;
}

// The spectra the case's types imply, pasted as shift<TAB>intensity: DEPT-135 up for CH
// and CH3, down for CH2, absent for C; DEPT-90 up for CH only.
SpectraText pasted_spectra(const Case& c) {
    std::string carbon;
    std::string dept135;
    std::string dept90;
    for (const auto& peak : c.peaks) {
        carbon += peak.shift + "\n";
        if (peak.type == CarbonType::CH || peak.type == CarbonType::CH3) {
            dept135 += peak.shift + "\t100\n";
        } else if (peak.type == CarbonType::CH2) {
            dept135 += peak.shift + "\t-100\n";
        }
        if (peak.type == CarbonType::CH) {
            dept90 += peak.shift + "\t100\n";
        }
    }
    return {
        .carbon = {.format = TextFormat::Pasted, .text = carbon},
        .dept135 = SpectrumText{.format = TextFormat::Pasted, .text = dept135},
        .dept90 = SpectrumText{.format = TextFormat::Pasted, .text = dept90},
    };
}

// The text of a DEPT spectrum, or none when it is absent.
std::string text_of(const std::optional<SpectrumText>& spectrum) {
    return spectrum.has_value() ? spectrum->text : std::string{};
}

// The same spectra as CSV text in ARISE's peak-list format.
SpectraText csv_spectra(const Case& c) {
    const auto pasted = pasted_spectra(c);
    const auto to_csv = [](std::string text, std::string_view header) {
        for (auto& ch : text) {
            ch = ch == '\t' ? ',' : ch;
        }
        return SpectrumText{.format = TextFormat::Csv, .text = std::string{header} + text};
    };
    return {
        .carbon = to_csv(pasted.carbon.text, "shift_ppm\n"),
        .dept135 = to_csv(text_of(pasted.dept135), "shift_ppm,intensity\n"),
        .dept90 = to_csv(text_of(pasted.dept90), "shift_ppm,intensity\n"),
    };
}

// ---- search_url -------------------------------------------------------------------

TEST(PipelineSearchUrl, IsTheIoAddressForTheFormula) {
    const auto formula = compound_formula("Acetone");
    const auto parsed = arise::core::Formula::parse(formula);
    ASSERT_TRUE(parsed.ok()) << parsed.error().message;
    const auto url = search_url(formula);
    ASSERT_TRUE(url.ok()) << url.error().message;
    EXPECT_EQ(url.value(), arise::io::pubchem_formula_search_url(parsed.value()));
}

TEST(PipelineSearchUrl, AFormulaThatDoesNotReadIsAParseError) {
    const auto url = search_url("not a formula");
    ASSERT_FALSE(url.ok());
    EXPECT_EQ(url.error().code, ErrorCode::ParseError);
}

// ---- read_spectra -----------------------------------------------------------------

TEST(PipelineReadSpectra, ClassifiesTheBenchmarkPeaksAsTheirTypes) {
    const auto c = benchmark_case();
    const auto peaks = read_spectra(pasted_spectra(c));
    ASSERT_TRUE(peaks.ok()) << peaks.error().message;
    ASSERT_EQ(peaks.value().size(), c.peaks.size());
    for (std::size_t i = 0; i < c.peaks.size(); ++i) {
        EXPECT_EQ(peaks.value()[i].possible.resolved(), std::optional{c.peaks[i].type})
            << "peak " << c.peaks[i].shift;
    }
}

TEST(PipelineReadSpectra, CsvAndPastedTextGiveTheSamePeaks) {
    const auto c = benchmark_case();
    const auto pasted = read_spectra(pasted_spectra(c));
    const auto csv = read_spectra(csv_spectra(c));
    ASSERT_TRUE(pasted.ok()) << pasted.error().message;
    ASSERT_TRUE(csv.ok()) << csv.error().message;
    EXPECT_EQ(pasted.value(), csv.value());
}

TEST(PipelineReadSpectra, IsClassifyCarbonsOnTheParsedLists) {
    const auto c = benchmark_case();
    const auto spectra = pasted_spectra(c);
    const auto carbon = arise::io::parse_pasted_carbon(spectra.carbon.text);
    const auto dept135 = arise::io::parse_pasted_dept(text_of(spectra.dept135));
    const auto dept90 = arise::io::parse_pasted_dept(text_of(spectra.dept90));
    ASSERT_TRUE(carbon.ok() && dept135.ok() && dept90.ok());
    const auto direct = arise::nmr1d::classify_carbons(
        {.carbon = carbon.value(), .dept135 = dept135.value(), .dept90 = dept90.value()});
    ASSERT_TRUE(direct.ok()) << direct.error().message;
    const auto peaks = read_spectra(spectra);
    ASSERT_TRUE(peaks.ok()) << peaks.error().message;
    EXPECT_EQ(peaks.value(), direct.value());
}

TEST(PipelineReadSpectra, WithoutDeptEveryTypeIsPossible) {
    auto spectra = pasted_spectra(benchmark_case());
    spectra.dept135.reset();
    spectra.dept90.reset();
    const auto peaks = read_spectra(spectra);
    ASSERT_TRUE(peaks.ok()) << peaks.error().message;
    for (const auto& peak : peaks.value()) {
        EXPECT_EQ(peak.possible, arise::nmr1d::CarbonTypeSet::all());
    }
}

TEST(PipelineReadSpectra, ErrorsNameTheSpectrumAndKeepTheirCode) {
    auto spectra = pasted_spectra(benchmark_case());
    const auto expect_error = [](const SpectraText& s, ErrorCode code, std::string_view prefix) {
        const auto result = read_spectra(s);
        ASSERT_FALSE(result.ok());
        EXPECT_EQ(result.error().code, code) << result.error().message;
        EXPECT_TRUE(result.error().message.starts_with(prefix)) << result.error().message;
    };
    auto bad_carbon = spectra;
    bad_carbon.carbon.text = "29,5\n";
    expect_error(bad_carbon, ErrorCode::ParseError, "13C spectrum: line 1");
    auto far_carbon = spectra;
    far_carbon.carbon.text += "400\n";
    expect_error(far_carbon, ErrorCode::OutOfRange, "13C spectrum: line");
    auto bad_135 = spectra;
    bad_135.dept135 =
        SpectrumText{.format = TextFormat::Pasted, .text = text_of(spectra.dept135) + "29\n"};
    expect_error(bad_135, ErrorCode::ParseError, "DEPT-135 spectrum: line");
    auto bad_90 = spectra;
    bad_90.dept90 = SpectrumText{.format = TextFormat::Csv, .text = "shift_ppm\n29\n"};
    expect_error(bad_90, ErrorCode::ParseError, "DEPT-90 spectrum: line");
}

// ---- suggest ----------------------------------------------------------------------

TEST(PipelineSuggest, IsSuggestGroupsWithTheMeasuredWindows) {
    const auto spectra = pasted_spectra(benchmark_case());
    const auto peaks = read_spectra(spectra);
    const auto windows = arise::filter::measured_hallmark_windows();
    ASSERT_TRUE(peaks.ok() && windows.ok());
    for (const bool use_dept : {true, false}) {
        const SuggestOptions options{.use_dept = use_dept};
        const auto suggestions = suggest(spectra, options, kProtonDefaults);
        ASSERT_TRUE(suggestions.ok()) << suggestions.error().message;
        EXPECT_EQ(suggestions.value().carbon,
                  arise::filter::suggest_groups(peaks.value(), windows.value(), options));
    }
}

TEST(PipelineSuggest, PassesSpectrumErrorsOn) {
    auto spectra = pasted_spectra(benchmark_case());
    spectra.carbon.text.clear();
    const SuggestOptions options;
    const auto suggestions = suggest(spectra, options, kProtonDefaults);
    ASSERT_FALSE(suggestions.ok());
    EXPECT_TRUE(suggestions.error().message.starts_with("13C spectrum"))
        << suggestions.error().message;
}

// ---- text formats -----------------------------------------------------------------

TEST(PipelineTextFormat, NamesReadBack) {
    for (const auto format : {TextFormat::Csv, TextFormat::Pasted}) {
        EXPECT_EQ(arise::pipeline::text_format_named(arise::pipeline::to_string(format)),
                  std::optional{format});
    }
    EXPECT_EQ(arise::pipeline::to_string(TextFormat::Csv), "csv");
    EXPECT_EQ(arise::pipeline::to_string(TextFormat::Pasted), "pasted");
    EXPECT_EQ(arise::pipeline::text_format_named("CSV"), std::nullopt);
    EXPECT_EQ(arise::pipeline::text_format_named(""), std::nullopt);
}

// ---- group_named ------------------------------------------------------------------

TEST(PipelineGroupNamed, ReadsEveryGroupByItsName) {
    for (const auto group : arise::chem::kAllGroups) {
        EXPECT_EQ(group_named(arise::chem::to_string(group)), std::optional{group});
    }
    EXPECT_EQ(group_named("no such group"), std::nullopt);
    EXPECT_EQ(group_named(""), std::nullopt);
}

// ---- rank -------------------------------------------------------------------------

// PubChem's CSV for the given compounds, as PubChem writes it.
std::string pubchem_csv(const std::vector<std::string_view>& names) {
    std::string csv = "\"CID\",\"ConnectivitySMILES\"\n";
    for (const auto name : names) {
        csv += std::to_string(compound_cid(name)) + ",\"" + compound_smiles(name) + "\"\n";
    }
    return csv;
}

// Two compounds with one formula (PubChem's, in test_compounds.tsv).
std::vector<std::string_view> same_formula() {
    return {"Acetone", "Propylene Oxide"};
}

std::string formula_of_same_formula() {
    return compound_formula("Acetone");
}

SpectraText some_spectrum() {
    // The benchmark's 13C list, as text: the carbon fit needs peaks, and these tests
    // compare with direct filter calls instead of expecting particular verdicts.
    auto spectra = pasted_spectra(benchmark_case());
    spectra.dept135.reset();
    spectra.dept90.reset();
    return spectra;
}

constexpr SuggestOptions kDefaults{};

ConfirmedGroups no_groups() {
    return {};
}

// check_confirmed_groups on the molecule `smiles`; fails the test if that cannot run.
arise::filter::Verdict group_verdict(const std::string& smiles, const ConfirmedGroups& confirmed) {
    const auto molecule = arise::chem::parse_smiles(smiles);
    const auto verdict = molecule.ok()
                             ? arise::filter::check_confirmed_groups(molecule.value(), confirmed)
                             : arise::core::Result<arise::filter::Verdict>{molecule.error()};
    if (!verdict.ok()) {
        ADD_FAILURE() << smiles << ": " << verdict.error().message;
        return {};
    }
    return verdict.value();
}

// Expects `candidate` to have the verdict check_confirmed_groups gives when that
// eliminates it (before any carbon fit), and no elimination otherwise.
void expect_group_verdict(const arise::pipeline::RankedCandidate& candidate,
                          const ConfirmedGroups& confirmed) {
    SCOPED_TRACE("CID " + std::to_string(candidate.cid));
    const auto expected = group_verdict(candidate.smiles, confirmed);
    if (expected.tier == Tier::Eliminated) {
        EXPECT_EQ(candidate.verdict, expected);
        EXPECT_EQ(candidate.environments_most, 0);
    } else {
        EXPECT_NE(candidate.verdict.tier, Tier::Eliminated);
    }
}

TEST(PipelineRank, AConfirmedGroupEliminatesTheCandidatesWithoutIt) {
    ASSERT_EQ(compound_formula("Acetone"), compound_formula("Propylene Oxide"));
    const ConfirmedGroups ketone{.present = {arise::chem::Group::Ketone}, .absent = {}};
    const auto ranking = rank(formula_of_same_formula(), pubchem_csv(same_formula()),
                              some_spectrum(), ketone, kDefaults);
    ASSERT_TRUE(ranking.ok()) << ranking.error().message;
    for (const auto& candidate : ranking.value().candidates) {
        expect_group_verdict(candidate, ketone);
    }
    // Exactly the candidate without a ketone is eliminated, and it ranks last.
    const auto& last = ranking.value().candidates.back();
    EXPECT_EQ(last.verdict.tier, Tier::Eliminated);
    EXPECT_EQ(last.cid, static_cast<std::uint64_t>(compound_cid("Propylene Oxide")));
    EXPECT_NE(ranking.value().candidates.front().verdict.tier, Tier::Eliminated);
}

TEST(PipelineRank, AGroupConfirmedBothWaysIsInvalid) {
    const ConfirmedGroups both{
        .present = {arise::chem::Group::Ketone},
        .absent = {arise::chem::Group::Ketone},
    };
    const auto ranking = rank(formula_of_same_formula(), pubchem_csv(same_formula()),
                              some_spectrum(), both, kDefaults);
    ASSERT_FALSE(ranking.ok());
    EXPECT_EQ(ranking.error().code, ErrorCode::InvalidArgument);
}

TEST(PipelineRank, AnUnreadableSmilesIsEliminatedWithItsReason) {
    const auto broken = arise::test::syntax_case("aromatic lowercase atom after a Kekule ring");
    ASSERT_FALSE(arise::chem::parse_smiles(broken).ok());
    const std::string csv = pubchem_csv(same_formula()) + "999999999,\"" + broken + "\"\n";
    const auto ranking =
        rank(formula_of_same_formula(), csv, some_spectrum(), no_groups(), kDefaults);
    ASSERT_TRUE(ranking.ok()) << ranking.error().message;
    const auto& candidates = ranking.value().candidates;
    ASSERT_EQ(candidates.size(), 3U);
    const auto& last = candidates.back();
    EXPECT_EQ(last.cid, 999999999U);
    EXPECT_EQ(last.verdict.tier, Tier::Eliminated);
    ASSERT_EQ(last.verdict.reasons.size(), 1U);
    EXPECT_NE(last.verdict.reasons[0].find("SMILES"), std::string::npos) << last.verdict.reasons[0];
}

TEST(PipelineRank, RecordsTheFormulaRowsAndRemovals) {
    // A mixture of the two compounds is removed by cleaning, and recorded.
    const std::string csv = pubchem_csv(same_formula()) + "5,\"" + compound_smiles("Acetone") +
                            "." + compound_smiles("Propylene Oxide") + "\"\n";
    const auto ranking =
        rank(formula_of_same_formula(), csv, some_spectrum(), no_groups(), kDefaults);
    ASSERT_TRUE(ranking.ok()) << ranking.error().message;
    const auto imported = arise::io::import_pubchem_csv(csv);
    ASSERT_TRUE(imported.ok());
    const auto hill = arise::core::Formula::parse(formula_of_same_formula());
    ASSERT_TRUE(hill.ok());
    EXPECT_EQ(ranking.value().formula, hill.value().hill());
    EXPECT_EQ(ranking.value().rows, imported.value().rows);
    EXPECT_EQ(ranking.value().removed, imported.value().removed);
    EXPECT_EQ(ranking.value().candidates.size(), imported.value().candidates.size());
}

TEST(PipelineRank, InputErrorsPassThrough) {
    const auto csv = pubchem_csv(same_formula());
    const auto bad_formula = rank("not a formula", csv, some_spectrum(), no_groups(), kDefaults);
    ASSERT_FALSE(bad_formula.ok());
    EXPECT_EQ(bad_formula.error().code, ErrorCode::ParseError);
    const auto bad_csv =
        rank(formula_of_same_formula(), "CID,SMILES\n", some_spectrum(), no_groups(), kDefaults);
    ASSERT_FALSE(bad_csv.ok());
    EXPECT_EQ(bad_csv.error().code, ErrorCode::ParseError);
    auto no_peaks = some_spectrum();
    no_peaks.carbon.text.clear();
    const auto bad_spectrum =
        rank(formula_of_same_formula(), csv, no_peaks, no_groups(), kDefaults);
    ASSERT_FALSE(bad_spectrum.ok());
    EXPECT_TRUE(bad_spectrum.error().message.starts_with("13C spectrum"))
        << bad_spectrum.error().message;
}

// What calling the filter functions directly gives for a search: each cleaned
// candidate's carbon fit, in import order (ascending CID), and their order_by_fit.
struct DirectRanking {
    std::vector<arise::io::Candidate> candidates;
    std::vector<arise::filter::CarbonFit> fits;
    std::vector<std::size_t> order;
};

// check_carbon_fit on the molecule `smiles`; fails the test if that cannot run.
arise::filter::CarbonFit fit_directly(const std::string& smiles,
                                      const std::vector<arise::nmr1d::CarbonAssignment>& peaks) {
    const auto molecule = arise::chem::parse_smiles(smiles);
    const auto fit = molecule.ok()
                         ? arise::filter::check_carbon_fit(molecule.value(), peaks, kDefaults)
                         : arise::core::Result<arise::filter::CarbonFit>{molecule.error()};
    if (!fit.ok()) {
        ADD_FAILURE() << smiles << ": " << fit.error().message;
        return {};
    }
    return fit.value();
}

DirectRanking direct_ranking(const std::string& csv, const SpectraText& spectra) {
    DirectRanking direct;
    const auto imported = arise::io::import_pubchem_csv(csv);
    const auto peaks = read_spectra(spectra);
    if (!imported.ok() || !peaks.ok()) {
        ADD_FAILURE() << "the search or the spectra do not read";
        return direct;
    }
    direct.candidates = imported.value().candidates;
    for (const auto& candidate : direct.candidates) {
        direct.fits.push_back(fit_directly(candidate.smiles, peaks.value()));
    }
    direct.order = arise::filter::order_by_fit(direct.fits);
    return direct;
}

// The ranked form of the direct result's candidate `index`.
arise::pipeline::RankedCandidate expected_candidate(const DirectRanking& direct,
                                                    std::size_t index) {
    const auto& candidate = direct.candidates[index];
    const auto& fit = direct.fits[index];
    constexpr std::string_view kPrefix = "CID ";
    EXPECT_TRUE(candidate.name.starts_with(kPrefix)) << candidate.name;
    return {
        .cid = std::stoull(candidate.name.substr(kPrefix.size())),
        .smiles = candidate.smiles,
        .verdict = fit.verdict,
        .assumed_overlaps = fit.assumed_overlaps,
        .environments_fewest = fit.environments_fewest,
        .environments_most = fit.environments_most,
        .notes = fit.notes,
        .prediction = std::nullopt,
        .hsqc = std::nullopt,
        .hmbc = std::nullopt,
        .combined = std::nullopt,
    };
}

// What rank should give a candidate whose groups are only soft-confirmed: its carbon fit
// (always run), with the group's reasons first and the worse of the two tiers.
arise::pipeline::RankedCandidate expected_soft(
    const arise::pipeline::RankedCandidate& candidate,
    const std::vector<arise::nmr1d::CarbonAssignment>& peaks, const ConfirmedGroups& confirmed) {
    const auto fit = fit_directly(candidate.smiles, peaks);
    const auto groups = group_verdict(candidate.smiles, confirmed);
    auto reasons = groups.reasons;
    reasons.insert(reasons.end(), fit.verdict.reasons.begin(), fit.verdict.reasons.end());
    return {
        .cid = candidate.cid,
        .smiles = candidate.smiles,
        .verdict = {.tier = std::max(groups.tier, fit.verdict.tier), .reasons = reasons},
        .assumed_overlaps = fit.assumed_overlaps,
        .environments_fewest = fit.environments_fewest,
        .environments_most = fit.environments_most,
        .notes = fit.notes,
        .prediction = std::nullopt,
        .hsqc = std::nullopt,
        .hmbc = std::nullopt,
        .combined = std::nullopt,
    };
}

// A group confirmed from 1H evidence is soft (the chemist's decision, 2026-11-22): a
// candidate without it is back-burnered and still gets its carbon fit; its tier is the
// worse of the two, with the group's reason first.
// ---- rank with predicted 13C shifts (ADR 0004) ---------------------------------------

// A shift table from a few named molecules, each carbon at 10 ppm x (its symmetry class +
// 1): arbitrary numbers that give the candidates different predictions and scores.
arise::predict::ShiftTable small_table() {
    static const std::vector<arise::chem::Molecule> molecules = [] {
        std::vector<arise::chem::Molecule> read;
        for (const auto* name : {"Ethyl Acetate", "1,4-Dioxane", "Gamma-Butyrolactone"}) {
            auto molecule = arise::chem::parse_smiles(compound_smiles(name));
            EXPECT_TRUE(molecule.ok()) << name;
            if (molecule.ok()) {
                read.push_back(std::move(molecule).value());
            }
        }
        return read;
    }();
    std::vector<std::vector<std::optional<arise::core::Ppm>>> shifts;
    shifts.reserve(molecules.size());
    for (const auto& molecule : molecules) {
        const auto classes = arise::chem::symmetry_classes(molecule);
        auto& mine = shifts.emplace_back(molecule.atoms().size());
        for (std::size_t atom = 0; atom < mine.size(); ++atom) {
            if (molecule.atoms()[atom].element == arise::chem::Element::C) {
                mine[atom] = arise::core::Ppm{10.0 * static_cast<double>(classes[atom] + 1)};
            }
        }
    }
    std::vector<arise::predict::ShiftExample> examples;
    examples.reserve(molecules.size());
    for (std::size_t i = 0; i < molecules.size(); ++i) {
        examples.push_back({.molecule = &molecules[i], .shifts = shifts[i]});
    }
    return arise::predict::ShiftTable::build(examples, 4);
}

// predict::score_carbons on `smiles` directly.
std::optional<arise::predict::CarbonScore> direct_score(const std::string& smiles,
                                                        const arise::predict::ShiftTable& table) {
    const auto molecule = arise::chem::parse_smiles(smiles);
    const auto peaks = arise::pipeline::read_spectra(some_spectrum());
    if (!molecule.ok() || !peaks.ok()) {
        ADD_FAILURE() << smiles;
        return std::nullopt;
    }
    const auto scored = arise::predict::score_carbons(molecule.value(), peaks.value(), table);
    EXPECT_TRUE(scored.ok()) << smiles;
    return scored.ok() ? std::optional{scored.value()} : std::nullopt;
}

// A candidate's prediction: none when eliminated, else score_carbons' own; 1 if scored.
std::size_t expect_prediction(const arise::pipeline::RankedCandidate& candidate,
                              const arise::predict::ShiftTable& table) {
    SCOPED_TRACE("CID " + std::to_string(candidate.cid));
    if (candidate.verdict.tier == Tier::Eliminated) {
        EXPECT_FALSE(candidate.prediction.has_value());
        return 0;
    }
    EXPECT_TRUE(candidate.prediction.has_value());
    EXPECT_EQ(candidate.prediction, direct_score(candidate.smiles, table));
    return 1;
}

TEST(PipelineRank, WithATableScoresEveryCandidateNotEliminatedAsScoreCarbonsDoes) {
    const auto table = small_table();
    const auto broken = arise::test::syntax_case("aromatic lowercase atom after a Kekule ring");
    const std::string csv = pubchem_csv(same_formula()) + "999999999,\"" + broken + "\"\n";
    const ConfirmedGroups ketone{.present = {arise::chem::Group::Ketone}, .absent = {}};
    const auto ranking =
        rank(formula_of_same_formula(), csv, some_spectrum(), ketone, kDefaults, table);
    ASSERT_TRUE(ranking.ok()) << ranking.error().message;
    std::size_t scored = 0;
    for (const auto& candidate : ranking.value().candidates) {
        scored += expect_prediction(candidate, table);
    }
    EXPECT_EQ(scored, 1U);  // acetone: the oxide lacks the ketone, the third does not read
}

// Adjacent candidates `a` then `b` are in order: tier, then score, then cleaned order
// (`place` of a CID).
template <typename Place>
void expect_in_order(const arise::pipeline::RankedCandidate& a,
                     const arise::pipeline::RankedCandidate& b, const Place& place) {
    ASSERT_LE(a.verdict.tier, b.verdict.tier) << a.cid << " " << b.cid;
    if (a.verdict.tier != b.verdict.tier || !a.prediction || !b.prediction) {
        return;
    }
    ASSERT_LE(a.prediction->score, b.prediction->score) << a.cid << " " << b.cid;
    if (a.prediction->score == b.prediction->score) {
        EXPECT_LT(place(a.cid), place(b.cid)) << a.cid << " " << b.cid;
    }
}

TEST(PipelineRank, WithATableOrdersByTierThenScoreThenCleanedOrder) {
    // A small real PubChem search with the benchmark's peaks, without DEPT types.
    const auto csv = std::string{arise::test::kPubChemC4H8O2};
    const auto table = small_table();
    const auto ranking = rank("C4H8O2", csv, some_spectrum(), no_groups(), kDefaults, table);
    ASSERT_TRUE(ranking.ok()) << ranking.error().message;
    const auto imported = arise::io::import_pubchem_csv(csv);
    ASSERT_TRUE(imported.ok());
    std::vector<std::string> cleaned;  // PubChem names: "CID <number>", in cleaned order
    for (const auto& candidate : imported.value().candidates) {
        cleaned.push_back(candidate.name);
    }
    const auto place = [&](std::uint64_t cid) {
        const auto at = std::find(cleaned.begin(), cleaned.end(), "CID " + std::to_string(cid));
        EXPECT_NE(at, cleaned.end()) << cid;
        return at - cleaned.begin();
    };
    const auto& candidates = ranking.value().candidates;
    ASSERT_EQ(candidates.size(), cleaned.size());
    ASSERT_GT(candidates.size(), 10U);
    for (std::size_t i = 1; i < candidates.size(); ++i) {
        expect_in_order(candidates[i - 1], candidates[i], place);
    }
}

TEST(PipelineRank, WithoutATableNothingIsScoredAndTheOrderIsTheCarbonFits) {
    const auto csv = std::string{arise::test::kPubChemC4H8O2};
    const auto plain = rank("C4H8O2", csv, some_spectrum(), no_groups(), kDefaults);
    ASSERT_TRUE(plain.ok()) << plain.error().message;
    for (const auto& candidate : plain.value().candidates) {
        EXPECT_FALSE(candidate.prediction.has_value()) << candidate.cid;
    }
    // The scored ranking holds the same candidates with the same verdicts.
    const auto scored = rank("C4H8O2", csv, some_spectrum(), no_groups(), kDefaults, small_table());
    ASSERT_TRUE(scored.ok());
    const auto by_cid = [](std::vector<arise::pipeline::RankedCandidate> list) {
        for (auto& c : list) {
            c.prediction.reset();
        }
        std::sort(list.begin(), list.end(),
                  [](const auto& x, const auto& y) { return x.cid < y.cid; });
        return list;
    };
    EXPECT_EQ(by_cid(scored.value().candidates), by_cid(plain.value().candidates));
}

// ---- rank with predicted 13C shifts and an HSQC (P4 part C) ---------------------------

// A 1H table from the same named molecules as small_table: every carbon with hydrogens at
// 0.5 ppm x (its symmetry class + 1), arbitrary numbers inside the 1H window.
arise::predict::ShiftTable small_proton_table() {
    static const std::vector<arise::chem::Molecule> molecules = [] {
        std::vector<arise::chem::Molecule> read;
        for (const auto* name : {"Ethyl Acetate", "1,4-Dioxane", "Gamma-Butyrolactone"}) {
            auto molecule = arise::chem::parse_smiles(compound_smiles(name));
            EXPECT_TRUE(molecule.ok()) << name;
            if (molecule.ok()) {
                read.push_back(std::move(molecule).value());
            }
        }
        return read;
    }();
    std::vector<std::vector<std::optional<arise::core::Ppm>>> shifts;
    shifts.reserve(molecules.size());
    for (const auto& molecule : molecules) {
        const auto classes = arise::chem::symmetry_classes(molecule);
        auto& mine = shifts.emplace_back(molecule.atoms().size());
        for (std::size_t atom = 0; atom < mine.size(); ++atom) {
            if (molecule.atoms()[atom].element == arise::chem::Element::C &&
                molecule.hydrogen_count(atom) > 0) {
                mine[atom] = arise::core::Ppm{0.5 * static_cast<double>(classes[atom] + 1)};
            }
        }
    }
    std::vector<arise::predict::ShiftExample> examples;
    examples.reserve(molecules.size());
    for (std::size_t i = 0; i < molecules.size(); ++i) {
        examples.push_back({.molecule = &molecules[i], .shifts = shifts[i]});
    }
    return arise::predict::ShiftTable::build(examples, 4);
}

// Illustrative cross peaks, not measured data: 1H shift, then 13C shift.
constexpr std::string_view kSomeHsqc = "4.1\t60.5\n2.0\t21.0\n1.2\t14.2\n3.7\t67.0\n";

SpectraText with_hsqc(TextFormat format, std::string text) {
    auto spectra = some_spectrum();
    spectra.hsqc = SpectrumText{.format = format, .text = std::move(text)};
    return spectra;
}

SpectraText some_hsqc_spectra() {
    return with_hsqc(TextFormat::Pasted, std::string{kSomeHsqc});
}

TEST(PipelineReadHsqc, NoHsqcIsNone) {
    const auto hsqc = arise::pipeline::read_hsqc(some_spectrum());
    ASSERT_TRUE(hsqc.ok()) << hsqc.error().message;
    EXPECT_FALSE(hsqc.value().has_value());
}

TEST(PipelineReadHsqc, CsvAndPastedTextGiveTheIoReadersPeaks) {
    std::string csv = "h_ppm,c_ppm\n" + std::string{kSomeHsqc};
    std::replace(csv.begin(), csv.end(), '\t', ',');
    const auto pasted = arise::pipeline::read_hsqc(some_hsqc_spectra());
    const auto from_csv = arise::pipeline::read_hsqc(with_hsqc(TextFormat::Csv, csv));
    ASSERT_TRUE(pasted.ok()) << pasted.error().message;
    ASSERT_TRUE(from_csv.ok()) << from_csv.error().message;
    const auto& pasted_peaks = pasted.value();
    const auto& csv_peaks = from_csv.value();
    ASSERT_TRUE(pasted_peaks.has_value() && csv_peaks.has_value());
    EXPECT_EQ(pasted_peaks, csv_peaks);
    EXPECT_EQ(pasted_peaks.value_or(std::vector<arise::io::CorrelationPeak>{}),
              arise::io::parse_pasted_hsqc(kSomeHsqc).value());
    EXPECT_EQ(csv_peaks.value_or(std::vector<arise::io::CorrelationPeak>{}),
              arise::io::parse_hsqc_csv(csv).value());
}

TEST(PipelineReadHsqc, ErrorsNameTheSpectrumAndKeepTheirCode) {
    const auto parse = arise::pipeline::read_hsqc(with_hsqc(TextFormat::Pasted, "7,28 128.4\n"));
    ASSERT_FALSE(parse.ok());
    EXPECT_EQ(parse.error().code, ErrorCode::ParseError);
    EXPECT_TRUE(parse.error().message.starts_with("HSQC spectrum: line 1"))
        << parse.error().message;
    const auto range = arise::pipeline::read_hsqc(with_hsqc(TextFormat::Pasted, "128.4 7.28\n"));
    ASSERT_FALSE(range.ok());
    EXPECT_EQ(range.error().code, ErrorCode::OutOfRange);
    EXPECT_TRUE(range.error().message.starts_with("HSQC spectrum: line 1"))
        << range.error().message;
}

TEST(PipelineRank, TheHsqcWeightAndOptionsAreThoseChosenInP4PartC) {
    // docs/results.md, P4 part C: 13C + 2 x HSQC with the per-sample 13C offset of variant B2, the
    // other HSQC score options at their defaults.
    EXPECT_EQ(arise::pipeline::kHsqcWeight, 2.0);
    const auto options = arise::pipeline::hsqc_options();
    const arise::predict::HsqcScoreOptions defaults;
    EXPECT_TRUE(options.fit_carbon_offset);
    EXPECT_EQ(options.carbon_expected_error, defaults.carbon_expected_error);
    EXPECT_EQ(options.proton_expected_error, defaults.proton_expected_error);
    EXPECT_EQ(options.cap, defaults.cap);
    EXPECT_EQ(options.unknown, defaults.unknown);
    EXPECT_EQ(options.carbon_predict.max_radius, defaults.carbon_predict.max_radius);
    EXPECT_EQ(options.carbon_predict.min_molecules, defaults.carbon_predict.min_molecules);
    EXPECT_EQ(options.proton_predict.max_radius, defaults.proton_predict.max_radius);
    EXPECT_EQ(options.proton_predict.min_molecules, defaults.proton_predict.min_molecules);
}

// predict::score_hsqc on `smiles` directly, with the pipeline's options.
std::optional<arise::predict::HsqcScore> direct_hsqc(const std::string& smiles,
                                                     const arise::predict::ShiftTable& carbon,
                                                     const arise::predict::ShiftTable& proton) {
    const auto molecule = arise::chem::parse_smiles(smiles);
    const auto peaks = arise::io::parse_pasted_hsqc(kSomeHsqc);
    if (!molecule.ok() || !peaks.ok()) {
        ADD_FAILURE() << smiles;
        return std::nullopt;
    }
    const auto scored = arise::predict::score_hsqc(molecule.value(), peaks.value(), carbon, proton,
                                                   arise::pipeline::hsqc_options());
    EXPECT_TRUE(scored.ok()) << smiles;
    return scored.ok() ? std::optional{scored.value()} : std::nullopt;
}

// A candidate's HSQC score: none when eliminated, else score_hsqc's own, and the combined
// score is the 13C score plus kHsqcWeight times it.
void expect_hsqc_score(const arise::pipeline::RankedCandidate& candidate,
                       const arise::predict::ShiftTable& carbon,
                       const arise::predict::ShiftTable& proton) {
    SCOPED_TRACE("CID " + std::to_string(candidate.cid));
    if (candidate.verdict.tier == Tier::Eliminated) {
        EXPECT_FALSE(candidate.hsqc.has_value());
        EXPECT_FALSE(candidate.combined.has_value());
        return;
    }
    const auto direct = direct_hsqc(candidate.smiles, carbon, proton);
    EXPECT_EQ(candidate.hsqc, direct);
    ASSERT_TRUE(direct.has_value() && candidate.prediction.has_value());
    const double expected =
        candidate.prediction.value_or(arise::predict::CarbonScore{}).score +
        (arise::pipeline::kHsqcWeight * direct.value_or(arise::predict::HsqcScore{}).score);
    EXPECT_EQ(candidate.combined, std::optional{expected});
}

TEST(PipelineRank, WithAnHsqcScoresEveryCandidateNotEliminatedAsScoreHsqcDoes) {
    const auto carbon = small_table();
    const auto proton = small_proton_table();
    const auto broken = arise::test::syntax_case("aromatic lowercase atom after a Kekule ring");
    const std::string csv = pubchem_csv(same_formula()) + "999999999,\"" + broken + "\"\n";
    const ConfirmedGroups ketone{.present = {arise::chem::Group::Ketone}, .absent = {}};
    const auto ranking = rank(formula_of_same_formula(), csv, some_hsqc_spectra(), ketone,
                              kDefaults, carbon, proton);
    ASSERT_TRUE(ranking.ok()) << ranking.error().message;
    std::size_t scored = 0;
    for (const auto& candidate : ranking.value().candidates) {
        scored += expect_prediction(candidate, carbon);
        expect_hsqc_score(candidate, carbon, proton);
    }
    EXPECT_EQ(scored, 1U);  // acetone: the oxide lacks the ketone, the third does not read
}

// Adjacent candidates `a` then `b` are in order: tier, then combined score, then cleaned
// order (`place` of a CID). Returns whether 13C alone would have put them the other way.
template <typename Place>
bool expect_in_combined_order(const arise::pipeline::RankedCandidate& a,
                              const arise::pipeline::RankedCandidate& b, const Place& place) {
    EXPECT_LE(a.verdict.tier, b.verdict.tier) << a.cid << " " << b.cid;
    if (a.verdict.tier != b.verdict.tier || !a.combined.has_value() || !b.combined.has_value() ||
        !a.prediction.has_value() || !b.prediction.has_value()) {
        return false;
    }
    EXPECT_LE(*a.combined, *b.combined) << a.cid << " " << b.cid;
    if (*a.combined == *b.combined) {
        EXPECT_LT(place(a.cid), place(b.cid)) << a.cid << " " << b.cid;
    }
    return a.prediction->score > b.prediction->score;
}

// The PubChem names ("CID <number>") of `csv`'s candidates, in cleaned order.
std::vector<std::string> cleaned_names(const std::string& csv) {
    const auto imported = arise::io::import_pubchem_csv(csv);
    EXPECT_TRUE(imported.ok());
    std::vector<std::string> names;
    if (imported.ok()) {
        for (const auto& candidate : imported.value().candidates) {
            names.push_back(candidate.name);
        }
    }
    return names;
}

TEST(PipelineRank, WithAnHsqcOrdersByTierThenCombinedScoreThenCleanedOrder) {
    const auto csv = std::string{arise::test::kPubChemC4H8O2};
    const auto ranking = rank("C4H8O2", csv, some_hsqc_spectra(), no_groups(), kDefaults,
                              small_table(), small_proton_table());
    ASSERT_TRUE(ranking.ok()) << ranking.error().message;
    const auto cleaned = cleaned_names(csv);
    const auto place = [&](std::uint64_t cid) {
        const auto at = std::find(cleaned.begin(), cleaned.end(), "CID " + std::to_string(cid));
        EXPECT_NE(at, cleaned.end()) << cid;
        return at - cleaned.begin();
    };
    const auto& candidates = ranking.value().candidates;
    ASSERT_EQ(candidates.size(), cleaned.size());
    ASSERT_GT(candidates.size(), 10U);
    bool differs_from_13c_alone = false;
    for (std::size_t i = 1; i < candidates.size(); ++i) {
        differs_from_13c_alone =
            expect_in_combined_order(candidates[i - 1], candidates[i], place) ||
            differs_from_13c_alone;
    }
    // The HSQC changes the order somewhere, so the test would notice it being ignored.
    EXPECT_TRUE(differs_from_13c_alone);
}

TEST(PipelineRank, WithoutAnHsqcThe1HTableChangesNothing) {
    const auto csv = std::string{arise::test::kPubChemC4H8O2};
    const auto carbon = small_table();
    const auto with_1h_table =
        rank("C4H8O2", csv, some_spectrum(), no_groups(), kDefaults, carbon, small_proton_table());
    const auto without = rank("C4H8O2", csv, some_spectrum(), no_groups(), kDefaults, carbon);
    ASSERT_TRUE(with_1h_table.ok()) << with_1h_table.error().message;
    ASSERT_TRUE(without.ok()) << without.error().message;
    EXPECT_EQ(with_1h_table.value(), without.value());
}

TEST(PipelineRank, WithoutA1HTableAnHsqcIsNotUsed) {
    const auto csv = std::string{arise::test::kPubChemC4H8O2};
    const auto carbon = small_table();
    const auto with_hsqc_only =
        rank("C4H8O2", csv, some_hsqc_spectra(), no_groups(), kDefaults, carbon);
    const auto plain = rank("C4H8O2", csv, some_spectrum(), no_groups(), kDefaults, carbon);
    ASSERT_TRUE(with_hsqc_only.ok() && plain.ok());
    EXPECT_EQ(with_hsqc_only.value(), plain.value());
    for (const auto& candidate : with_hsqc_only.value().candidates) {
        EXPECT_FALSE(candidate.hsqc.has_value()) << candidate.cid;
    }
}

TEST(PipelineRank, AnHsqcThatDoesNotReadIsAnErrorWhenItWouldBeUsed) {
    const auto csv = std::string{arise::test::kPubChemC4H8O2};
    const auto ranking = rank("C4H8O2", csv, with_hsqc(TextFormat::Pasted, "7,28 128.4\n"),
                              no_groups(), kDefaults, small_table(), small_proton_table());
    ASSERT_FALSE(ranking.ok());
    EXPECT_EQ(ranking.error().code, ErrorCode::ParseError);
    EXPECT_TRUE(ranking.error().message.starts_with("HSQC spectrum:")) << ranking.error().message;
}

// ---- rank with an HMBC as well (P5 part D) ---------------------------------------------

// Illustrative cross peaks, not measured data: two of kSomeHsqc's 1H shifts against each of the
// first four 13C peaks of some_spectrum(), so every cross peak has an HSQC and a 13C partner.
std::string some_hmbc() {
    const auto peaks = arise::pipeline::read_spectra(some_spectrum());
    EXPECT_TRUE(peaks.ok());
    std::string text;
    for (std::size_t i = 0; peaks.ok() && i < 4 && i < peaks.value().size(); ++i) {
        for (const auto* proton : {"4.1", "1.2"}) {
            text +=
                std::string{proton} + "\t" + std::to_string(peaks.value()[i].shift.value()) + "\n";
        }
    }
    return text;
}

SpectraText with_hmbc(SpectraText spectra, TextFormat format, std::string text) {
    spectra.hmbc = SpectrumText{.format = format, .text = std::move(text)};
    return spectra;
}

SpectraText some_hmbc_spectra() {
    return with_hmbc(some_hsqc_spectra(), TextFormat::Pasted, some_hmbc());
}

TEST(PipelineReadHmbc, NoHmbcIsNone) {
    const auto hmbc = arise::pipeline::read_hmbc(some_hsqc_spectra());
    ASSERT_TRUE(hmbc.ok()) << hmbc.error().message;
    EXPECT_FALSE(hmbc.value().has_value());
}

TEST(PipelineReadHmbc, CsvAndPastedTextGiveTheIoReadersPeaks) {
    const auto pasted_text = some_hmbc();
    std::string csv = "h_ppm,c_ppm\n" + pasted_text;
    std::replace(csv.begin(), csv.end(), '\t', ',');
    const auto pasted = arise::pipeline::read_hmbc(some_hmbc_spectra());
    const auto from_csv =
        arise::pipeline::read_hmbc(with_hmbc(some_hsqc_spectra(), TextFormat::Csv, csv));
    ASSERT_TRUE(pasted.ok()) << pasted.error().message;
    ASSERT_TRUE(from_csv.ok()) << from_csv.error().message;
    ASSERT_TRUE(pasted.value().has_value() && from_csv.value().has_value());
    EXPECT_EQ(pasted.value(), from_csv.value());
    EXPECT_EQ(pasted.value().value_or(std::vector<arise::io::CorrelationPeak>{}),
              arise::io::parse_pasted_hmbc(pasted_text).value());
    EXPECT_EQ(from_csv.value().value_or(std::vector<arise::io::CorrelationPeak>{}),
              arise::io::parse_hmbc_csv(csv).value());
}

TEST(PipelineReadHmbc, ErrorsNameTheSpectrumAndKeepTheirCode) {
    const auto parse = arise::pipeline::read_hmbc(
        with_hmbc(some_hsqc_spectra(), TextFormat::Pasted, "7,28 128.4\n"));
    ASSERT_FALSE(parse.ok());
    EXPECT_EQ(parse.error().code, ErrorCode::ParseError);
    EXPECT_TRUE(parse.error().message.starts_with("HMBC spectrum: line 1"))
        << parse.error().message;
    const auto range = arise::pipeline::read_hmbc(
        with_hmbc(some_hsqc_spectra(), TextFormat::Pasted, "128.4 7.28\n"));
    ASSERT_FALSE(range.ok());
    EXPECT_EQ(range.error().code, ErrorCode::OutOfRange);
}

TEST(PipelineRank, TheHmbcWeightAndOptionsAreThoseChosenInP5PartC) {
    // docs/results.md, P5 part C: C-H1 held on both sets, so the page uses BMRB's choice,
    // base + 0.5 x HMBC with a four-bond cost of half the cap.
    EXPECT_EQ(arise::pipeline::kHmbcWeight, 0.5);
    const auto options = arise::pipeline::hmbc_options();
    EXPECT_EQ(options.four_bond, 0.5);
    EXPECT_EQ(options.cap, arise::predict::HmbcScoreOptions{}.cap);
}

// score_hmbc run directly on a candidate's own 13C and HSQC pairings and the spectra's partners.
void direct_hmbc(const arise::pipeline::RankedCandidate& candidate, const SpectraText& spectra,
                 std::optional<arise::predict::HmbcScore>& out) {
    const auto molecule = arise::chem::parse_smiles(candidate.smiles);
    const auto carbon = arise::pipeline::read_spectra(spectra);
    const auto hsqc = arise::pipeline::read_hsqc(spectra);
    const auto hmbc = arise::pipeline::read_hmbc(spectra);
    ASSERT_TRUE(molecule.ok() && carbon.ok() && hsqc.ok() && hmbc.ok());
    const auto& hsqc_peaks = hsqc.value();
    const auto& hmbc_peaks = hmbc.value();
    ASSERT_TRUE(hsqc_peaks.has_value() && hmbc_peaks.has_value() &&
                candidate.prediction.has_value() && candidate.hsqc.has_value());
    const auto partners = arise::hmbc::find_partners(*hmbc_peaks, *hsqc_peaks, carbon.value());
    ASSERT_TRUE(partners.ok());
    const auto direct =
        arise::predict::score_hmbc(molecule.value(), *candidate.prediction, *candidate.hsqc,
                                   partners.value(), arise::pipeline::hmbc_options());
    ASSERT_TRUE(direct.ok()) << direct.error().message;
    out = direct.value();
}

// A candidate's HMBC score: none when eliminated, else score_hmbc's own on the candidate's own
// 13C and HSQC pairings, and the combined score adds kHmbcWeight times it (0 without one).
void expect_hmbc_score(const arise::pipeline::RankedCandidate& candidate,
                       const SpectraText& spectra) {
    SCOPED_TRACE("CID " + std::to_string(candidate.cid));
    if (candidate.verdict.tier == Tier::Eliminated) {
        EXPECT_FALSE(candidate.hmbc.has_value());
        return;
    }
    std::optional<arise::predict::HmbcScore> direct;
    direct_hmbc(candidate, spectra, direct);
    ASSERT_TRUE(direct.has_value() && candidate.prediction.has_value() &&
                candidate.hsqc.has_value());
    EXPECT_EQ(candidate.hmbc, direct);
    const double expected = candidate.prediction->score +
                            (arise::pipeline::kHsqcWeight * candidate.hsqc->score) +
                            (arise::pipeline::kHmbcWeight * direct->score.value_or(0.0));
    EXPECT_EQ(candidate.combined, std::optional{expected});
}

TEST(PipelineRank, WithAnHmbcScoresEveryCandidateNotEliminatedAsScoreHmbcDoes) {
    const auto csv = std::string{arise::test::kPubChemC4H8O2};
    const auto spectra = some_hmbc_spectra();
    const auto ranking =
        rank("C4H8O2", csv, spectra, no_groups(), kDefaults, small_table(), small_proton_table());
    ASSERT_TRUE(ranking.ok()) << ranking.error().message;
    std::size_t scored = 0;
    for (const auto& candidate : ranking.value().candidates) {
        expect_hmbc_score(candidate, spectra);
        scored += candidate.hmbc.has_value() && candidate.hmbc->score.has_value() ? 1U : 0U;
    }
    EXPECT_GT(scored, 0U);
}

TEST(PipelineRank, WithAnHmbcOrdersByTierThenCombinedScoreThenCleanedOrder) {
    const auto csv = std::string{arise::test::kPubChemC4H8O2};
    const auto with = rank("C4H8O2", csv, some_hmbc_spectra(), no_groups(), kDefaults,
                           small_table(), small_proton_table());
    const auto without = rank("C4H8O2", csv, some_hsqc_spectra(), no_groups(), kDefaults,
                              small_table(), small_proton_table());
    ASSERT_TRUE(with.ok() && without.ok());
    const auto cleaned = cleaned_names(csv);
    const auto place = [&](std::uint64_t cid) {
        const auto at = std::find(cleaned.begin(), cleaned.end(), "CID " + std::to_string(cid));
        EXPECT_NE(at, cleaned.end()) << cid;
        return at - cleaned.begin();
    };
    const auto& candidates = with.value().candidates;
    for (std::size_t i = 1; i < candidates.size(); ++i) {
        expect_in_combined_order(candidates[i - 1], candidates[i], place);
    }
    // The HMBC changes the order somewhere, so the test would notice it being ignored.
    std::vector<std::uint64_t> with_order;
    std::vector<std::uint64_t> without_order;
    with_order.reserve(candidates.size());
    without_order.reserve(without.value().candidates.size());
    for (const auto& candidate : candidates) {
        with_order.push_back(candidate.cid);
    }
    for (const auto& candidate : without.value().candidates) {
        without_order.push_back(candidate.cid);
    }
    EXPECT_NE(with_order, without_order);
}

TEST(PipelineRank, WithoutAnHsqcAnHmbcIsNotUsed) {
    // HMBC partners come through the HSQC's pairings (docs/methods/p5_hmbc.md, B1).
    const auto csv = std::string{arise::test::kPubChemC4H8O2};
    const auto carbon = small_table();
    const auto proton = small_proton_table();
    const auto hmbc_only =
        rank("C4H8O2", csv, with_hmbc(some_spectrum(), TextFormat::Pasted, "7,28 bad\n"),
             no_groups(), kDefaults, carbon, proton);
    const auto plain = rank("C4H8O2", csv, some_spectrum(), no_groups(), kDefaults, carbon, proton);
    ASSERT_TRUE(hmbc_only.ok() && plain.ok());
    EXPECT_EQ(hmbc_only.value(), plain.value());
}

TEST(PipelineRank, WithoutAnHmbcTheHsqcRankingIsUnchanged) {
    const auto csv = std::string{arise::test::kPubChemC4H8O2};
    const auto ranking = rank("C4H8O2", csv, some_hsqc_spectra(), no_groups(), kDefaults,
                              small_table(), small_proton_table());
    ASSERT_TRUE(ranking.ok());
    for (const auto& candidate : ranking.value().candidates) {
        EXPECT_FALSE(candidate.hmbc.has_value()) << candidate.cid;
        if (candidate.prediction.has_value() && candidate.hsqc.has_value()) {
            EXPECT_EQ(candidate.combined,
                      std::optional{candidate.prediction->score +
                                    (arise::pipeline::kHsqcWeight * candidate.hsqc->score)});
        }
    }
}

TEST(PipelineRank, AnHmbcThatDoesNotReadIsAnErrorWhenItWouldBeUsed) {
    const auto csv = std::string{arise::test::kPubChemC4H8O2};
    const auto ranking =
        rank("C4H8O2", csv, with_hmbc(some_hsqc_spectra(), TextFormat::Pasted, "7,28 128.4\n"),
             no_groups(), kDefaults, small_table(), small_proton_table());
    ASSERT_FALSE(ranking.ok());
    EXPECT_EQ(ranking.error().code, ErrorCode::ParseError);
    EXPECT_TRUE(ranking.error().message.starts_with("HMBC spectrum:")) << ranking.error().message;
}

TEST(PipelineRank, ALikelyGroupBackBurnersAndKeepsTheCarbonFit) {
    ASSERT_EQ(compound_formula("Methyl formate"), compound_formula("Acetic Acid"));
    const ConfirmedGroups likely_methoxy{
        .present = {},
        .absent = {},
        .likely_present = {arise::chem::Group::Methoxy},
    };
    const auto spectra = some_spectrum();
    const auto ranking =
        rank(compound_formula("Acetic Acid"), pubchem_csv({"Methyl formate", "Acetic Acid"}),
             spectra, likely_methoxy, kDefaults);
    ASSERT_TRUE(ranking.ok()) << ranking.error().message;
    const auto peaks = read_spectra(spectra);
    ASSERT_TRUE(peaks.ok());
    for (const auto& candidate : ranking.value().candidates) {
        EXPECT_EQ(candidate, expected_soft(candidate, peaks.value(), likely_methoxy))
            << "CID " << candidate.cid;
    }
}

TEST(PipelineRank, ACandidateWithoutTheLikelyGroupIsBackBurneredNotEliminated) {
    const ConfirmedGroups likely_methoxy{
        .present = {},
        .absent = {},
        .likely_present = {arise::chem::Group::Methoxy},
    };
    // Two illustrative 13C peaks: acetic acid's own carbon fit is Active, so only the likely
    // group can move it to the back burner.
    const SpectraText two_peaks{
        .carbon = {.format = TextFormat::Pasted, .text = "21\n177\n"},
        .dept135 = std::nullopt,
        .dept90 = std::nullopt,
    };
    const auto ranking =
        rank(compound_formula("Acetic Acid"), pubchem_csv({"Methyl formate", "Acetic Acid"}),
             two_peaks, likely_methoxy, kDefaults);
    ASSERT_TRUE(ranking.ok()) << ranking.error().message;
    const auto acid = std::find_if(
        ranking.value().candidates.begin(), ranking.value().candidates.end(), [](const auto& c) {
            return c.cid == static_cast<std::uint64_t>(compound_cid("Acetic Acid"));
        });
    ASSERT_NE(acid, ranking.value().candidates.end());
    EXPECT_EQ(acid->verdict.tier, Tier::BackBurner);
    EXPECT_EQ(
        acid->verdict.reasons,
        std::vector<std::string>{"likely present (from 1H): methoxy; the candidate has none"});
    // Methyl formate has the group: its fit stands alone, and it ranks first.
    EXPECT_EQ(ranking.value().candidates.front().cid,
              static_cast<std::uint64_t>(compound_cid("Methyl formate")));
}

// ---- 1H -----------------------------------------------------------------------------

// The first record of the nmrshiftdb2 1H extract whose molecule has a methoxy group and a
// benzene ring (a rule, not a chosen record), as the 1H list a chemist would paste: one line
// per carbon with an assigned 1H shift, "shift<TAB>H count".
struct ProtonCase {
    long long id = 0;
    std::string pasted;
};

ProtonCase methoxy_benzene_case() {
    static const std::string extract = arise::test::join_chunks(arise::test::kNmrshiftdb1hChunks);
    for (const auto& record : arise::tools::parse_shift_extract(extract)) {
        const auto molecule = arise::chem::parse_smiles(record.smiles);
        if (!molecule.ok() || molecule.value().atoms().size() != record.shifts.size() ||
            arise::chem::count_group(molecule.value(), arise::chem::Group::Methoxy) == 0 ||
            arise::chem::count_group(molecule.value(), arise::chem::Group::BenzeneRing) == 0) {
            continue;
        }
        ProtonCase c{.id = record.id, .pasted = {}};
        for (std::size_t atom = 0; atom < record.shifts.size(); ++atom) {
            const auto& shift = record.shifts[atom];
            if (shift.has_value()) {
                c.pasted += std::to_string(*shift) + "\t" +
                            std::to_string(molecule.value().hydrogen_count(atom)) + "\n";
            }
        }
        return c;
    }
    ADD_FAILURE() << "no methoxy benzene record in the 1H extract";
    return {};
}

SpectraText with_protons(const std::string& pasted) {
    auto spectra = some_spectrum();
    spectra.proton = SpectrumText{.format = TextFormat::Pasted, .text = pasted};
    return spectra;
}

TEST(PipelineReadProtons, NoProtonSpectrumIsNone) {
    const auto protons = arise::pipeline::read_protons(some_spectrum());
    ASSERT_TRUE(protons.ok()) << protons.error().message;
    EXPECT_FALSE(protons.value().has_value());
}

TEST(PipelineReadProtons, CsvAndPastedTextGiveTheSamePeaks) {
    const auto c = methoxy_benzene_case();
    std::string csv = "shift_ppm,integral\n" + c.pasted;
    std::replace(csv.begin(), csv.end(), '\t', ',');
    auto csv_spectra = some_spectrum();
    csv_spectra.proton = SpectrumText{.format = TextFormat::Csv, .text = csv};
    const auto pasted = arise::pipeline::read_protons(with_protons(c.pasted));
    const auto from_csv = arise::pipeline::read_protons(csv_spectra);
    ASSERT_TRUE(pasted.ok() && from_csv.ok());
    ASSERT_TRUE(pasted.value().has_value());
    EXPECT_EQ(pasted.value(), from_csv.value());
    EXPECT_EQ(*pasted.value(), arise::io::parse_pasted_protons(c.pasted).value());
}

TEST(PipelineReadProtons, ErrorsNameTheSpectrum) {
    const auto result = arise::pipeline::read_protons(with_protons("3,8\n"));
    ASSERT_FALSE(result.ok());
    EXPECT_EQ(result.error().code, ErrorCode::ParseError);
    EXPECT_TRUE(result.error().message.starts_with("1H spectrum: line 1"))
        << result.error().message;
}

TEST(PipelineSuggest, MergesTheFilterFunctionsFor13CAnd1H) {
    const auto c = methoxy_benzene_case();
    const auto spectra = with_protons(c.pasted);
    const auto suggestions = suggest(spectra, kDefaults, kProtonDefaults);
    ASSERT_TRUE(suggestions.ok()) << suggestions.error().message;
    const auto peaks = read_spectra(spectra);
    const auto windows = arise::filter::measured_hallmark_windows();
    const auto proton_windows = arise::filter::measured_proton_windows();
    const auto protons = arise::io::parse_pasted_protons(c.pasted);
    ASSERT_TRUE(peaks.ok() && windows.ok() && proton_windows.ok() && protons.ok());
    EXPECT_EQ(suggestions.value().carbon,
              arise::filter::suggest_groups(peaks.value(), windows.value(), kDefaults));
    EXPECT_EQ(suggestions.value().proton,
              arise::filter::suggest_groups_from_protons(protons.value(), proton_windows.value()));
    // The record has both groups, and its own 1H spectrum suggests them.
    std::vector<arise::chem::Group> from_1h;
    for (const auto& s : suggestions.value().proton) {
        from_1h.push_back(s.group);
    }
    EXPECT_EQ(from_1h, (std::vector<arise::chem::Group>{arise::chem::Group::BenzeneRing,
                                                        arise::chem::Group::Methoxy}))
        << "nmrshiftdb2 " << c.id;
}

TEST(PipelineSuggest, WithoutA1HSpectrumThereIsNo1HEvidence) {
    const auto suggestions = suggest(some_spectrum(), kDefaults, kProtonDefaults);
    ASSERT_TRUE(suggestions.ok()) << suggestions.error().message;
    EXPECT_TRUE(suggestions.value().proton.empty());
}

// The whole committed search (9,989 cleaned candidates): rank must give exactly the
// order and verdicts of calling the filter functions directly.
TEST(PipelineReference, RanksTheBenchmarkSearchAsTheFilterFunctionsDo) {
    const auto c = benchmark_case();
    const std::string csv = arise::test::join_chunks(arise::test::kBenchmarkPubchemChunks);
    const auto spectra = pasted_spectra(c);
    const auto ranking = rank(c.formula, csv, spectra, no_groups(), kDefaults);
    ASSERT_TRUE(ranking.ok()) << ranking.error().message;
    const auto direct = direct_ranking(csv, spectra);
    const auto& ranked = ranking.value().candidates;
    ASSERT_EQ(ranked.size(), direct.order.size());
    ASSERT_FALSE(ranked.empty());
    for (std::size_t k = 0; k < ranked.size(); ++k) {
        EXPECT_EQ(ranked[k], expected_candidate(direct, direct.order[k])) << "rank " << k;
    }
}

}  // namespace
