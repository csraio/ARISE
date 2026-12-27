#include "prune_pipeline.hpp"

#include "arise/chem/perception.hpp"
#include "arise/core/error.hpp"
#include "arise/io/number.hpp"
#include "arise/pipeline/pipeline.hpp"
#include "group_shifts.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <map>
#include <set>
#include <string>
#include <utility>

namespace arise::bench {

namespace {

std::vector<std::string_view> split(std::string_view text, char separator) {
    std::vector<std::string_view> parts;
    while (true) {
        const auto end = text.find(separator);
        parts.push_back(text.substr(0, end));
        if (end == std::string_view::npos) {
            return parts;
        }
        text = text.substr(end + 1);
    }
}

core::Error case_error(std::size_t line, const std::string& message) {
    return {
        .code = core::ErrorCode::ParseError,
        .message = "benchmark case, line " + std::to_string(line) + ": " + message,
    };
}

core::Error invalid(const std::string& message) {
    return {.code = core::ErrorCode::InvalidArgument, .message = "arise_bench: " + message};
}

std::optional<nmr1d::CarbonTypeSet> parse_types(std::string_view text) {
    constexpr std::array kTypes{
        nmr1d::CarbonType::C,
        nmr1d::CarbonType::CH,
        nmr1d::CarbonType::CH2,
        nmr1d::CarbonType::CH3,
    };
    nmr1d::CarbonTypeSet types;
    for (const auto name : split(text, ' ')) {
        bool known = false;
        for (const auto type : kTypes) {
            if (nmr1d::to_string(type) == name) {
                types = types | nmr1d::CarbonTypeSet{type};
                known = true;
            }
        }
        if (!known) {
            return std::nullopt;
        }
    }
    return types;
}

std::optional<long long> parse_whole(std::string_view text) {
    if (text.empty() || text.size() > 18 ||
        !std::all_of(text.begin(), text.end(), [](char c) { return c >= '0' && c <= '9'; })) {
        return std::nullopt;
    }
    long long value = 0;
    for (const char c : text) {
        value = (value * 10) + (c - '0');
    }
    return value;
}

// The fields a case must have once each.
struct CaseFields {
    std::optional<std::string> formula;
    std::optional<long long> record;
    std::optional<std::string> structure;
};

// Reads one data line into `fields` or `c.peaks`.
std::optional<core::Error> read_case_line(std::size_t number, std::string_view line,
                                          CaseFields& fields, BenchmarkCase& c) {
    const auto parts = split(line, '\t');
    const auto kind = parts.front();
    const auto twice = [&] { return case_error(number, std::string{kind} + " listed twice"); };
    if (kind == "peak") {
        if (parts.size() != 3) {
            return case_error(number, "a peak needs a shift and its DEPT types");
        }
        const auto shift = io::parse_decimal(parts[1]);
        const auto types = parse_types(parts[2]);
        if (!shift || !std::isfinite(shift.value()) || !types) {
            return case_error(number, "bad peak '" + std::string{line} + "'");
        }
        c.peaks.push_back({.shift = core::Ppm{shift.value()}, .possible = *types});
        return std::nullopt;
    }
    if (parts.size() != 2 || parts[1].empty()) {
        return case_error(number, "expected '" + std::string{kind} + "' and one value");
    }
    if (kind == "formula") {
        if (fields.formula) {
            return twice();
        }
        fields.formula = std::string{parts[1]};
    } else if (kind == "record") {
        const auto record = parse_whole(parts[1]);
        if (!record) {
            return case_error(number, "bad record id '" + std::string{parts[1]} + "'");
        }
        if (fields.record) {
            return twice();
        }
        fields.record = record;
    } else if (kind == "structure") {
        if (fields.structure) {
            return twice();
        }
        fields.structure = std::string{parts[1]};
    } else {
        return case_error(number, "unknown line kind '" + std::string{kind} + "'");
    }
    return std::nullopt;
}

// The number of `most` carbon environments of `molecule` whose carbons are all sp.
int sp_environments(const chem::Molecule& molecule) {
    const auto classes = chem::nmr_equivalence(molecule).most;
    std::map<std::size_t, bool> all_sp;
    for (std::size_t atom = 0; atom < classes.size(); ++atom) {
        if (molecule.atoms()[atom].element != chem::Element::C) {
            continue;
        }
        const bool sp = chem::carbon_hybridization(molecule, atom) == chem::Hybridization::Sp;
        const auto [it, added] = all_sp.emplace(classes[atom], sp);
        if (!added) {
            it->second = it->second && sp;
        }
    }
    return static_cast<int>(std::count_if(all_sp.begin(), all_sp.end(),
                                          [](const auto& entry) { return entry.second; }));
}

}  // namespace

core::Result<BenchmarkCase> parse_benchmark_case(std::string_view text) {
    BenchmarkCase c;
    CaseFields fields;
    std::size_t number = 0;
    for (const auto line : split(text, '\n')) {
        ++number;
        if (line.empty() || line.front() == '#') {
            continue;
        }
        if (const auto error = read_case_line(number, line, fields, c)) {
            return *error;
        }
    }
    if (!fields.formula || !fields.record || !fields.structure || c.peaks.empty()) {
        return core::Error{
            .code = core::ErrorCode::ParseError,
            .message = "benchmark case: needs a formula, a record, a structure and peaks",
        };
    }
    c.formula = *fields.formula;
    c.record = *fields.record;
    c.structure = *fields.structure;
    return c;
}

std::string_view to_string(Scenario scenario) noexcept {
    switch (scenario) {
        case Scenario::Worst:
            return "worst";
        case Scenario::Typical:
            return "typical";
        case Scenario::NoDept:
            return "no-dept";
    }
    return "";
}

core::Result<Evidence> evidence_for(Scenario scenario, const BenchmarkCase& c) {
    Evidence evidence;
    evidence.peaks = c.peaks;
    if (scenario == Scenario::Worst) {
        return evidence;
    }
    const auto truth = chem::parse_smiles(c.structure);
    if (!truth) {
        return core::Error{
            .code = core::ErrorCode::ParseError,
            .message = "benchmark case: the structure does not read: " + truth.error().message,
        };
    }
    if (scenario == Scenario::Typical) {
        for (const auto group : chem::kAllGroups) {
            if (chem::count_group(truth.value(), group) > 0) {
                evidence.groups.present.push_back(group);
            }
        }
        const int exchangeable = chem::exchangeable_hydrogens(truth.value());
        evidence.exchangeable =
            filter::ConfirmedExchangeable{.min = exchangeable, .max = exchangeable};
        return evidence;
    }
    for (auto& peak : evidence.peaks) {
        peak.possible = nmr1d::CarbonTypeSet::all();
    }
    const auto windows = filter::measured_hybridization_windows();
    if (!windows) {
        return windows.error();
    }
    const int sp = sp_environments(truth.value());
    const auto suggestion = filter::suggest_hybridization(evidence.peaks, windows.value(), sp);
    if (!suggestion) {
        return suggestion.error();
    }
    filter::ConfirmedCarbonCounts counts;
    if (sp > 0) {
        counts.sp = sp;
    }
    counts.sp2 = suggestion.value().sp2.min;
    counts.sp3 = suggestion.value().sp3.min;
    evidence.counts = counts;
    return evidence;
}

core::Result<io::PubChemImport> clean(std::string_view pubchem_csv) {
    return io::import_pubchem_csv(pubchem_csv);
}

Parsed parse(const io::PubChemImport& imported) {
    Parsed parsed;
    parsed.molecules.reserve(imported.candidates.size());
    for (const auto& candidate : imported.candidates) {
        auto molecule = chem::parse_smiles(candidate.smiles);
        if (molecule) {
            parsed.molecules.push_back(std::move(molecule).value());
            parsed.smiles.push_back(candidate.smiles);
        } else {
            ++parsed.unreadable;
        }
    }
    return parsed;
}

core::Result<std::vector<filter::CarbonFit>> prune(std::span<const chem::Molecule> molecules,
                                                   const Evidence& evidence) {
    std::vector<std::optional<chem::Perception>> perceptions;
    return prune(molecules, evidence, perceptions);
}

core::Result<std::vector<filter::CarbonFit>> prune(
    std::span<const chem::Molecule> molecules, const Evidence& evidence,
    std::vector<std::optional<chem::Perception>>& perceptions) {
    std::vector<filter::CarbonFit> fits;
    fits.reserve(molecules.size());
    perceptions.clear();
    perceptions.resize(molecules.size());
    for (std::size_t i = 0; i < molecules.size(); ++i) {
        const auto& molecule = molecules[i];
        auto groups = filter::check_confirmed_groups(molecule, evidence.groups);
        if (!groups) {
            return groups.error();
        }
        if (groups.value().tier == filter::Tier::Active && evidence.exchangeable) {
            groups = filter::check_confirmed_exchangeable(molecule, *evidence.exchangeable);
            if (!groups) {
                return groups.error();
            }
        }
        if (groups.value().tier != filter::Tier::Active) {
            filter::CarbonFit eliminated;
            eliminated.verdict = std::move(groups).value();
            fits.push_back(std::move(eliminated));
            continue;
        }
        const auto& perception = perceptions[i].emplace(molecule);
        auto fit = evidence.counts ? filter::check_carbon_fit(molecule, perception, evidence.peaks,
                                                              *evidence.counts)
                                   : filter::check_carbon_fit(molecule, perception, evidence.peaks);
        if (!fit) {
            return fit.error();
        }
        fits.push_back(std::move(fit).value());
    }
    return fits;
}

predict::ShiftTable benchmark_table(std::string_view extract_text) {
    const auto rows = tools::parse_shift_extract(extract_text);
    std::vector<chem::Molecule> molecules;
    std::vector<std::vector<std::optional<core::Ppm>>> shifts;
    molecules.reserve(rows.size());
    shifts.reserve(rows.size());
    for (const auto& row : rows) {
        auto molecule = chem::parse_smiles(row.smiles);
        if (!molecule || molecule.value().atoms().size() != row.shifts.size()) {
            continue;
        }
        molecules.push_back(std::move(molecule).value());
        auto& mine = shifts.emplace_back();
        mine.reserve(row.shifts.size());
        for (const auto& shift : row.shifts) {
            mine.push_back(shift ? std::optional{core::Ppm{*shift}} : std::nullopt);
        }
    }
    std::vector<predict::ShiftExample> examples;
    examples.reserve(molecules.size());
    for (std::size_t i = 0; i < molecules.size(); ++i) {
        examples.push_back({.molecule = &molecules[i], .shifts = shifts[i]});
    }
    return predict::ShiftTable::build(examples, 4);
}

core::Result<std::vector<std::optional<predict::CarbonScore>>> score(
    std::span<const chem::Molecule> molecules, std::span<const filter::CarbonFit> fits,
    std::span<const std::optional<chem::Perception>> perceptions,
    std::span<const nmr1d::CarbonAssignment> peaks, const predict::ShiftTable& table) {
    std::vector<std::vector<predict::ShiftPrediction>> predictions;
    return score(molecules, fits, perceptions, peaks, table, predictions);
}

core::Result<std::vector<std::optional<predict::CarbonScore>>> score(
    std::span<const chem::Molecule> molecules, std::span<const filter::CarbonFit> fits,
    std::span<const std::optional<chem::Perception>> perceptions,
    std::span<const nmr1d::CarbonAssignment> peaks, const predict::ShiftTable& table,
    std::vector<std::vector<predict::ShiftPrediction>>& predictions) {
    if (fits.size() != molecules.size() || perceptions.size() != molecules.size()) {
        return core::Error{
            .code = core::ErrorCode::InvalidArgument,
            .message = "the scoring stage needs one fit and one perception per molecule",
        };
    }
    predictions.assign(molecules.size(), {});
    std::vector<std::optional<predict::CarbonScore>> scores(molecules.size());
    for (std::size_t i = 0; i < molecules.size(); ++i) {
        if (fits[i].verdict.tier == filter::Tier::Eliminated) {
            continue;
        }
        const auto& kept = perceptions[i];
        predictions[i] = kept ? predict::predict_carbon_shifts(molecules[i], *kept, table)
                              : predict::predict_carbon_shifts(
                                    molecules[i], chem::Perception{molecules[i]}, table);
        auto scored =
            predict::score_carbons(molecules[i], fits[i].most_classes, predictions[i], peaks);
        if (!scored) {
            return std::move(scored).error();
        }
        scores[i] = std::move(scored).value();
    }
    return scores;
}

std::vector<std::size_t> rank(std::span<const filter::CarbonFit> fits) {
    return filter::order_by_fit(fits);
}

namespace {

// The record `record` of a shift extract, or none.
std::optional<tools::ShiftRecord> find_record(std::string_view extract, long long record) {
    for (auto& row : tools::parse_shift_extract(extract)) {
        if (row.id == record) {
            return std::move(row);
        }
    }
    return std::nullopt;
}

// Adds `peak` to `peaks` unless an equal cross peak is there already.
void add_once(std::vector<io::CorrelationPeak>& peaks, const io::CorrelationPeak& peak) {
    if (std::find(peaks.begin(), peaks.end(), peak) == peaks.end()) {
        peaks.push_back(peak);
    }
}

}  // namespace

core::Result<DerivedCorrelations> derive_correlations(long long record,
                                                      std::string_view carbon_extract,
                                                      const predict::ShiftTable& proton_table) {
    const auto row = find_record(carbon_extract, record);
    if (!row) {
        return core::Error{
            .code = core::ErrorCode::NotFound,
            .message = "record " + std::to_string(record) + " is not in the 13C extract",
        };
    }
    const auto molecule = chem::parse_smiles(row->smiles);
    if (!molecule || molecule.value().atoms().size() != row->shifts.size()) {
        return core::Error{
            .code = core::ErrorCode::ParseError,
            .message = "record " + std::to_string(record) +
                       ": the structure does not read or does not match its shifts",
        };
    }
    const auto& m = molecule.value();
    const auto protons = predict::predict_carbon_shifts(m, proton_table);
    DerivedCorrelations derived;
    for (std::size_t a = 0; a < m.atoms().size(); ++a) {
        const auto& carbon_a = row->shifts[a];
        const auto& proton_a = protons[a].shift;
        if (m.hydrogen_count(a) == 0 || !carbon_a || !proton_a) {
            continue;
        }
        const auto proton = *proton_a;
        add_once(derived.hsqc,
                 {.proton = proton, .carbon = core::Ppm{*carbon_a}, .intensity = std::nullopt});
        const auto distances = chem::bond_distances(m, a);
        if (!distances) {
            return distances.error();
        }
        for (std::size_t b = 0; b < m.atoms().size(); ++b) {
            const int bonds = distances.value()[b];
            const auto& carbon_b = row->shifts[b];
            if (m.atoms()[b].element == chem::Element::C && carbon_b &&
                (bonds == 1 || bonds == 2)) {
                add_once(
                    derived.hmbc,
                    {.proton = proton, .carbon = core::Ppm{*carbon_b}, .intensity = std::nullopt});
            }
        }
    }
    if (derived.hsqc.empty() || derived.hmbc.empty()) {
        return invalid("record " + std::to_string(record) +
                       ": no HSQC or no HMBC cross peak could be derived");
    }
    return derived;
}

core::Result<std::vector<std::optional<predict::HsqcScore>>> score_hsqc(
    std::span<const chem::Molecule> molecules, std::span<const filter::CarbonFit> fits,
    std::span<const std::optional<chem::Perception>> perceptions,
    std::span<const std::vector<predict::ShiftPrediction>> carbon_predictions,
    std::span<const io::CorrelationPeak> hsqc, const predict::ShiftTable& proton_table) {
    if (fits.size() != molecules.size() || perceptions.size() != molecules.size() ||
        carbon_predictions.size() != molecules.size()) {
        return invalid(
            "the HSQC stage needs one fit, perception and 13C prediction list per "
            "molecule");
    }
    const auto options = pipeline::hsqc_options();
    std::vector<std::optional<predict::HsqcScore>> scores(molecules.size());
    for (std::size_t i = 0; i < molecules.size(); ++i) {
        if (carbon_predictions[i].empty()) {
            continue;
        }
        const auto& kept = perceptions[i];
        const auto protons =
            kept ? predict::predict_carbon_shifts(molecules[i], *kept, proton_table,
                                                  options.proton_predict)
                 : predict::predict_carbon_shifts(molecules[i], chem::Perception{molecules[i]},
                                                  proton_table, options.proton_predict);
        auto scored = predict::score_hsqc(molecules[i], fits[i].most_classes, carbon_predictions[i],
                                          protons, hsqc, options);
        if (!scored) {
            return std::move(scored).error();
        }
        scores[i] = std::move(scored).value();
    }
    return scores;
}

predict::ProtonScoreOptions proton_options() {
    predict::ProtonScoreOptions options;
    options.use_integrals = true;
    options.fit_offset = false;
    return options;
}

core::Result<std::vector<std::optional<predict::ProtonScore>>> score_protons(
    std::span<const chem::Molecule> molecules, std::span<const filter::CarbonFit> fits,
    std::span<const std::optional<chem::Perception>> perceptions,
    std::span<const std::vector<predict::ShiftPrediction>> carbon_predictions,
    std::span<const io::ObservedPeak> protons, const predict::ShiftTable& proton_table) {
    if (fits.size() != molecules.size() || perceptions.size() != molecules.size() ||
        carbon_predictions.size() != molecules.size()) {
        return invalid(
            "the 1H stage needs one fit, perception and 13C prediction list per molecule");
    }
    const auto options = proton_options();
    std::vector<std::optional<predict::ProtonScore>> scores(molecules.size());
    for (std::size_t i = 0; i < molecules.size(); ++i) {
        if (carbon_predictions[i].empty()) {
            continue;
        }
        const auto& kept = perceptions[i];
        auto scored =
            kept ? predict::score_protons(molecules[i], *kept, fits[i].most_classes, protons,
                                          proton_table, options)
                 : predict::score_protons(molecules[i], chem::Perception{molecules[i]},
                                          fits[i].most_classes, protons, proton_table, options);
        if (!scored) {
            return std::move(scored).error();
        }
        scores[i] = std::move(scored).value();
    }
    return scores;
}

core::Result<std::vector<std::optional<predict::HmbcScore>>> score_hmbc(
    std::span<const chem::Molecule> molecules,
    std::span<const std::optional<predict::CarbonScore>> carbon_scores,
    std::span<const std::optional<predict::HsqcScore>> hsqc_scores,
    std::span<const io::CorrelationPeak> hmbc, std::span<const io::CorrelationPeak> hsqc,
    std::span<const nmr1d::CarbonAssignment> peaks) {
    if (carbon_scores.size() != molecules.size() || hsqc_scores.size() != molecules.size()) {
        return invalid("the HMBC stage needs one 13C and one HSQC score per molecule");
    }
    const auto partners = hmbc::find_partners(hmbc, hsqc, peaks);
    if (!partners) {
        return partners.error();
    }
    const auto options = pipeline::hmbc_options();
    std::vector<std::optional<predict::HmbcScore>> scores(molecules.size());
    for (std::size_t i = 0; i < molecules.size(); ++i) {
        const auto& carbon = carbon_scores[i];
        const auto& hsqc_score = hsqc_scores[i];
        if (!carbon || !hsqc_score) {
            continue;
        }
        auto scored =
            predict::score_hmbc(molecules[i], *carbon, *hsqc_score, partners.value(), options);
        if (!scored) {
            return std::move(scored).error();
        }
        scores[i] = std::move(scored).value();
    }
    return scores;
}

namespace {

core::Error parse_error(const std::string& message) {
    return {.code = core::ErrorCode::ParseError, .message = "arise_bench: " + message};
}

// The data lines of a '#'-commented text, split into tab-separated fields.
std::vector<std::vector<std::string_view>> data_fields(std::string_view text) {
    std::vector<std::vector<std::string_view>> lines;
    for (const auto line : split(text, '\n')) {
        if (!line.empty() && line.front() != '#') {
            lines.push_back(split(line, '\t'));
        }
    }
    return lines;
}

// The measured lists of one BMRB sample, as classify_carbons and the scoring stages take them.
struct SampleLists {
    std::vector<io::CarbonPeak> carbon;
    std::vector<io::DeptPeak> dept135;
    std::vector<io::DeptPeak> dept90;
    std::vector<io::CorrelationPeak> hsqc;
    std::vector<io::CorrelationPeak> hmbc;
    std::vector<io::ObservedPeak> protons;
};

// "-" for none, a finite decimal (a shift or an integral), or none for anything else.
std::optional<std::optional<double>> read_shift(std::string_view text) {
    if (text == "-") {
        return std::optional<double>{};
    }
    const auto value = io::parse_decimal(text);
    if (!value || !std::isfinite(value.value())) {
        return std::nullopt;
    }
    return std::optional<double>{value.value()};
}

// The fields joined back into their line, for error messages.
std::string line_of(const std::vector<std::string_view>& fields) {
    std::string joined;
    for (const auto field : fields) {
        joined += (joined.empty() ? "" : "\t") + std::string{field};
    }
    return joined;
}

// Adds a 2D cross peak with both shifts to its list; one without either shift is not usable.
void add_cross_peak(std::string_view list, std::optional<double> h, std::optional<double> c,
                    SampleLists& lists) {
    if (h && c) {
        (list == "HSQC" ? lists.hsqc : lists.hmbc)
            .push_back({
                .proton = core::Ppm{*h},
                .carbon = core::Ppm{*c},
                .intensity = std::nullopt,
            });
    }
}

// Adds one bmrb_peaks.tsv / bmrb_hmbc.tsv line of the sample to `lists`.
std::optional<core::Error> add_peak(const std::vector<std::string_view>& fields,
                                    SampleLists& lists) {
    const auto line = [&] { return line_of(fields); };
    if (fields.size() != 10) {
        return parse_error("a BMRB peak line needs 10 fields: " + line());
    }
    const auto h = read_shift(fields[4]);
    const auto c = read_shift(fields[5]);
    if (!h || !c) {
        return parse_error("bad shift in: " + line());
    }
    const auto list = fields[2];
    if (list == "HSQC" || list == "HMBC") {
        add_cross_peak(list, *h, *c, lists);
        return std::nullopt;
    }
    if (list == "1H") {
        const auto integral = read_shift(fields[7]);
        if (!*h || !integral) {
            return parse_error(
                "a 1H peak needs a 1H shift and an integral that is '-' or a "
                "number: " +
                line());
        }
        lists.protons.push_back({.shift = core::Ppm{**h}, .integral = *integral});
        return std::nullopt;
    }
    if (list != "13C" && list != "DEPT135" && list != "DEPT90") {
        return std::nullopt;
    }
    if (!*c) {
        return parse_error("a " + std::string{list} + " peak without a 13C shift: " + line());
    }
    const core::Ppm shift{**c};
    if (list == "13C") {
        lists.carbon.push_back({.shift = shift, .intensity = std::nullopt});
    } else if (list == "DEPT90") {
        lists.dept90.push_back({.shift = shift, .intensity = 1.0});
    } else if (fields[6] == "positive" || fields[6] == "negative") {
        lists.dept135.push_back(
            {.shift = shift, .intensity = fields[6] == "positive" ? 1.0 : -1.0});
    } else {
        return parse_error("a DEPT-135 peak needs the phase positive or negative: " + line());
    }
    return std::nullopt;
}

}  // namespace

core::Result<TakenCase> taken_case(std::string_view walked) {
    std::optional<TakenCase> taken;
    for (const auto& fields : data_fields(walked)) {
        if (fields.size() != 7) {
            return parse_error("a walked.tsv line needs 7 fields");
        }
        if (fields[6] != "taken") {
            continue;
        }
        const auto rows = parse_whole(fields[5]);
        if (!rows) {
            return parse_error("the taken case needs a PubChem row count, got '" +
                               std::string{fields[5]} + "'");
        }
        if (taken) {
            return parse_error("walked.tsv lists two cases taken");
        }
        taken = TakenCase{
            .entry = std::string{fields[1]},
            .sample = std::string{fields[2]},
            .formula = std::string{fields[4]},
            .rows = static_cast<std::size_t>(*rows),
        };
    }
    if (!taken) {
        return core::Error{
            .code = core::ErrorCode::NotFound,
            .message = "arise_bench: walked.tsv lists no case taken",
        };
    }
    return *taken;
}

core::Result<RealCase> read_real_case(const TakenCase& taken, std::string_view cases_text,
                                      std::string_view peaks_text, std::string_view hmbc_text) {
    const auto ours = [&](const std::vector<std::string_view>& fields) {
        return fields.size() >= 2 && fields[0] == taken.entry && fields[1] == taken.sample;
    };
    RealCase real;
    real.taken = taken;
    for (const auto& fields : data_fields(cases_text)) {
        if (ours(fields)) {
            if (fields.size() != 7 || fields[4].empty()) {
                return parse_error("bad BMRB case line for " + taken.entry);
            }
            real.spectrum.structure = std::string{fields[4]};
        }
    }
    if (real.spectrum.structure.empty()) {
        return core::Error{
            .code = core::ErrorCode::NotFound,
            .message = "arise_bench: BMRB case " + taken.entry + " sample " + taken.sample +
                       " is not in bmrb_cases.tsv",
        };
    }
    SampleLists lists;
    for (const auto text : {peaks_text, hmbc_text}) {
        for (const auto& fields : data_fields(text)) {
            if (!ours(fields)) {
                continue;
            }
            if (const auto error = add_peak(fields, lists)) {
                return *error;
            }
        }
    }
    if (lists.carbon.empty() || lists.dept135.empty() || lists.dept90.empty() ||
        lists.hsqc.empty() || lists.hmbc.empty()) {
        return invalid("BMRB case " + taken.entry +
                       " needs 13C, DEPT-135, DEPT-90, HSQC and HMBC peaks");
    }
    auto peaks = nmr1d::classify_carbons({
        .carbon = lists.carbon,
        .dept135 = std::span<const io::DeptPeak>{lists.dept135},
        .dept90 = std::span<const io::DeptPeak>{lists.dept90},
    });
    if (!peaks) {
        return peaks.error();
    }
    real.spectrum.formula = taken.formula;
    real.spectrum.peaks = std::move(peaks).value();
    real.correlations.hsqc = std::move(lists.hsqc);
    real.correlations.hmbc = std::move(lists.hmbc);
    real.protons = std::move(lists.protons);
    return real;
}

core::Result<Summary> summarize(std::vector<double> samples_ms) {
    if (samples_ms.empty()) {
        return invalid("no timing samples");
    }
    if (std::any_of(samples_ms.begin(), samples_ms.end(),
                    [](double s) { return !std::isfinite(s) || s < 0; })) {
        return invalid("a timing sample is negative or not finite");
    }
    std::sort(samples_ms.begin(), samples_ms.end());
    const std::size_t n = samples_ms.size();
    const double median =
        n % 2 == 1 ? samples_ms[n / 2] : (samples_ms[(n / 2) - 1] + samples_ms[n / 2]) / 2.0;
    return Summary{.min = samples_ms.front(), .median = median, .max = samples_ms.back()};
}

namespace {

// The budget an option sets, or none for another option.
std::optional<double>* budget_of(Options& options, std::string_view flag) {
    if (flag == "--budget-ms") {
        return &options.budget_ms;
    }
    if (flag == "--score-budget-ms") {
        return &options.score_budget_ms;
    }
    if (flag == "--full-score-budget-ms") {
        return &options.full_score_budget_ms;
    }
    return nullptr;
}

}  // namespace

core::Result<Options> parse_options(std::span<const std::string_view> args) {
    Options options;
    for (std::size_t i = 0; i < args.size(); i += 2) {
        if (i + 1 >= args.size()) {
            return invalid("'" + std::string{args[i]} + "' needs a value");
        }
        const auto value = args[i + 1];
        if (args[i] == "--runs") {
            const auto runs = parse_whole(value);
            if (!runs || *runs < 1) {
                return invalid("--runs needs a whole number of at least 1, got '" +
                               std::string{value} + "'");
            }
            options.runs = static_cast<std::size_t>(*runs);
        } else if (auto* const target = budget_of(options, args[i])) {
            const auto budget = io::parse_decimal(value);
            if (!budget || !std::isfinite(budget.value()) || budget.value() <= 0) {
                return invalid(std::string{args[i]} + " needs a positive number, got '" +
                               std::string{value} + "'");
            }
            *target = budget.value();
        } else if (args[i] == "--table") {
            if (value.empty()) {
                return invalid("--table needs a file name");
            }
            options.table_path = std::string{value};
        } else {
            return invalid("unknown option '" + std::string{args[i]} + "'");
        }
    }
    return options;
}

int exit_code(double median_ms, std::optional<double> budget_ms) noexcept {
    return budget_ms && median_ms > *budget_ms ? 1 : 0;
}

}  // namespace arise::bench
