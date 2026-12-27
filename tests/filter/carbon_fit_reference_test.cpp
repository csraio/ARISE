// filter::check_carbon_fit and order_by_fit on nmrshiftdb2's assigned 13C spectra (plan 3c).
// Each record's peak list is its distinct assigned shifts; each peak's types are those of
// the carbons assigned to it, as a complete DEPT (DEPT-90 and DEPT-135) would give them.
//   * The true structure stays Active at the measured rate; each exception (a split
//     ARISE's rules do not expect, or a database quirk) is printed for the chemist.
//   * Without DEPT (plan 3c-b): on the hold-out half (odd IDs), the chemist accepts ARISE's
//     suggested sp2/sp3 minimums and types the true sp peak count; the true structure must
//     stay Active at the measured rate. The PubChem ranking without DEPT, with and without
//     the accepted counts, is an on-demand report.
//   * For records that are PubChem candidates (nmrshiftdb2_pubchem_matches.tsv), every
//     candidate of the same formula (pubchem_rdkit_oracle.tsv) is ranked, and the place of
//     the true structure is reported: what this step buys.
//   * What an HSQC could give instead of DEPT (the HSQC plan, PR A) is an on-demand report
//     over the same PubChem records, with missed-cross-peak rates measured on BMRB.
// Both read the full extract, so they are measured natively and skipped under wasm.

#include "arise/chem/molecule.hpp"
#include "arise/chem/perception.hpp"
#include "arise/core/formula.hpp"
#include "arise/filter/carbon_fit.hpp"
#include "arise/filter/hybridization.hpp"
#include "arise/hmbc/partners.hpp"
#include "arise/io/carbon_csv.hpp"
#include "arise/io/correlation_csv.hpp"
#include "arise/io/peak_csv.hpp"
#include "arise/io/pubchem.hpp"
#include "arise/predict/hmbc_score.hpp"
#include "arise/predict/hsqc_score.hpp"
#include "arise/predict/proton_score.hpp"
#include "arise/predict/score.hpp"
#include "arise/predict/shift_table.hpp"
#include "benchmark_fixtures.hpp"
#include "bmrb_cases.hpp"
#include "group_shifts.hpp"
#include "nmrexp_fixture.hpp"
#include "nmrshiftdb_hmbc.hpp"
#include "reference_fixtures.hpp"
#include "test_molecules.hpp"

#include <gtest/gtest.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <iterator>
#include <map>
#include <optional>
#include <random>
#include <set>
#include <sstream>
#include <string>
#include <string_view>
#include <tuple>
#include <utility>
#include <vector>

namespace {

// Also used by BenchmarkData, which runs under wasm too.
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

#ifndef __EMSCRIPTEN__  // the helpers below serve tests that do not run under wasm

// The share of fully assigned nmrshiftdb2 records whose true structure check_carbon_fit
// keeps Active, measured by the test below after the chemist's nitrosamine, ring gem-pair
// and allene rules (2026-11-09) and their extensions to charge-separated nitrosamines,
// chiral allenes and sulfilimine S (2026-11-11): 27,814 of 27,901 (0.996882), recorded
// rounded down. The
// pass mark is this rate less three binomial standard errors (records are the units).
// Re-measure on purpose when the rules or the extract change.
constexpr double kMeasuredActiveRate = 0.996;

// The share of hold-out records (odd IDs) whose true structure, Active without confirmed
// counts, stays Active once the chemist accepts suggest_hybridization's minimums and types
// the true sp peak count: measured by the test below, 2026-11-22: 13,789 of 13,827
// (0.997252), recorded rounded down. Most that drop are CF3/CF2 carbons above the sp3
// range. Re-measure on purpose when the windows, the rules or the extract change.
constexpr double kMeasuredAcceptedSuggestionRate = 0.997;

using arise::filter::CarbonFit;
using arise::filter::Tier;
using arise::nmr1d::CarbonAssignment;
using arise::nmr1d::CarbonTypeSet;

// The record's peak list, or none when a carbon has no assigned shift.
std::optional<std::vector<CarbonAssignment>> observed_peaks(
    const arise::chem::Molecule& molecule, const arise::tools::ShiftRecord& record) {
    if (record.shifts.size() != molecule.atoms().size()) {
        return std::nullopt;
    }
    std::map<double, CarbonTypeSet> by_shift;
    for (std::size_t atom = 0; atom < record.shifts.size(); ++atom) {
        if (molecule.atoms()[atom].element != arise::chem::Element::C) {
            continue;
        }
        const auto shift = record.shifts[atom];
        if (!shift) {
            return std::nullopt;
        }
        const auto type = arise::chem::carbon_type(molecule, atom);
        auto& possible = by_shift[*shift];
        possible = possible | (type ? CarbonTypeSet{*type} : CarbonTypeSet::all());
    }
    std::vector<CarbonAssignment> peaks;
    peaks.reserve(by_shift.size());
    for (const auto& [shift, possible] : by_shift) {
        peaks.push_back({.shift = arise::core::Ppm{shift}, .possible = possible});
    }
    return peaks;
}

// The peaks without DEPT: every type possible.
std::vector<CarbonAssignment> without_dept(std::vector<CarbonAssignment> peaks) {
    for (auto& peak : peaks) {
        peak.possible = CarbonTypeSet::all();
    }
    return peaks;
}

// What a chemist would confirm without DEPT: the suggested sp2/sp3 minimums, and the sp
// peak count typed from the true structure (the distinct shifts of its sp carbons).
arise::filter::ConfirmedCarbonCounts accepted_counts(const arise::chem::Molecule& molecule,
                                                     const arise::tools::ShiftRecord& record,
                                                     const std::vector<CarbonAssignment>& peaks,
                                                     const arise::filter::HybridizationWindows& w) {
    std::vector<double> sp_shifts;
    for (std::size_t atom = 0; atom < record.shifts.size(); ++atom) {
        const auto shift = record.shifts[atom];
        if (!shift ||
            arise::chem::carbon_hybridization(molecule, atom) != arise::chem::Hybridization::Sp) {
            continue;
        }
        if (std::find(sp_shifts.begin(), sp_shifts.end(), *shift) == sp_shifts.end()) {
            sp_shifts.push_back(*shift);
        }
    }
    const int sp = static_cast<int>(sp_shifts.size());
    const auto suggestion = arise::filter::suggest_hybridization(peaks, w, sp);
    EXPECT_TRUE(suggestion) << record.id;
    if (!suggestion) {
        return {};
    }
    arise::filter::ConfirmedCarbonCounts confirmed;
    if (sp > 0) {
        confirmed.sp = sp;
    }
    confirmed.sp2 = suggestion.value().sp2.min;
    confirmed.sp3 = suggestion.value().sp3.min;
    return confirmed;
}

const arise::filter::HybridizationWindows& windows() {
    static const auto measured = arise::filter::measured_hybridization_windows();
    EXPECT_TRUE(measured);
    static const auto value = measured ? measured.value() : arise::filter::HybridizationWindows{};
    return value;
}

const std::vector<arise::tools::ShiftRecord>& extract_records() {
    static const std::string extract = arise::test::join_chunks(arise::test::kNmrshiftdbAllChunks);
    static const auto records = arise::tools::parse_shift_extract(extract);
    return records;
}

// Element and hydrogen counts: candidates of one PubChem formula share them.
std::map<std::string, int> composition(const arise::chem::Molecule& molecule) {
    std::map<std::string, int> counts;
    for (std::size_t atom = 0; atom < molecule.atoms().size(); ++atom) {
        ++counts[std::string{arise::chem::symbol(molecule.atoms()[atom].element)}];
        counts["H"] += molecule.hydrogen_count(atom);
    }
    return counts;
}

struct Candidate {
    std::string smiles;
    arise::chem::Molecule molecule;
    std::map<std::string, int> composition;
};

std::vector<Candidate> oracle_candidates() {
    std::vector<Candidate> candidates;
    const std::string text = arise::test::join_chunks(arise::test::kRdkitOracleChunks);
    for (const auto line : split(text, '\n')) {
        if (line.empty() || line.front() == '#') {
            continue;
        }
        const auto smiles = line.substr(0, line.find('\t'));
        auto parsed = arise::chem::parse_smiles(smiles);
        if (parsed) {
            auto counts = composition(parsed.value());
            candidates.push_back({
                .smiles = std::string{smiles},
                .molecule = std::move(parsed).value(),
                .composition = std::move(counts),
            });
        }
    }
    return candidates;
}

// Where the true candidate lands: how many candidates rank strictly ahead of it, and how
// many share its ranking key (tier, overlaps, reasons) but come earlier in input order.
struct Place {
    bool active = false;
    std::size_t ahead = 0;
    std::size_t level = 0;
    std::size_t candidates = 0;
};

Place place_of(const std::vector<CarbonAssignment>& peaks, const std::vector<Candidate>& all,
               const Candidate& truth,
               const std::optional<arise::filter::ConfirmedCarbonCounts>& confirmed = {}) {
    std::vector<CarbonFit> fits;
    std::optional<std::size_t> truth_index;
    for (const auto& candidate : all) {
        if (candidate.composition != truth.composition) {
            continue;
        }
        if (candidate.smiles == truth.smiles) {
            truth_index = fits.size();
        }
        const auto fit =
            confirmed ? arise::filter::check_carbon_fit(candidate.molecule, peaks, *confirmed)
                      : arise::filter::check_carbon_fit(candidate.molecule, peaks);
        fits.push_back(fit ? fit.value() : CarbonFit{});
    }
    Place place{.candidates = fits.size()};
    if (!truth_index) {
        return place;
    }
    const auto& mine = fits[*truth_index];
    place.active = mine.verdict.tier == Tier::Active;
    const auto key = [](const CarbonFit& fit) {
        return std::tuple{static_cast<int>(fit.verdict.tier), fit.assumed_overlaps,
                          fit.verdict.reasons.size()};
    };
    for (std::size_t i = 0; i < fits.size(); ++i) {
        if (i == *truth_index) {
            continue;
        }
        if (key(fits[i]) < key(mine)) {
            ++place.ahead;
        } else if (key(fits[i]) == key(mine)) {
            ++place.level;
        }
    }
    return place;
}

using RecordsById = std::map<long long, const arise::tools::ShiftRecord*>;

// Ranks one nmrshiftdb2_pubchem_matches.tsv row (record id, candidate SMILES) among its
// PubChem candidates, printing its place; the rank of the true structure (worst case among
// ties), or none when the record is out of scope.
// How the chemist's 13C evidence is given when ranking.
enum class Evidence : std::uint8_t {
    Dept,              // complete DEPT types
    NoDept,            // peaks only
    NoDeptWithCounts,  // peaks plus accepted hybridization counts (accepted_counts)
};

// The worst-case rank of `truth` from peaks without DEPT, with the accepted counts when
// `evidence` asks for them; prints a true structure that leaves Active.
std::size_t rank_without_dept(const arise::chem::Molecule& molecule,
                              const arise::tools::ShiftRecord& record,
                              const std::vector<CarbonAssignment>& peaks,
                              const std::vector<Candidate>& candidates, const Candidate& truth,
                              Evidence evidence) {
    const auto plain = without_dept(peaks);
    const auto place = evidence == Evidence::NoDept
                           ? place_of(plain, candidates, truth)
                           : place_of(plain, candidates, truth,
                                      accepted_counts(molecule, record, plain, windows()));
    if (!place.active) {
        std::cout << "  not active without DEPT: " << record.id << " " << truth.smiles << "\n";
    }
    return place.ahead + place.level + 1;
}

// One nmrshiftdb2_pubchem_matches.tsv row resolved: the record, its structure and peak list
// (complete DEPT types), and its true structure among the PubChem candidates.
struct Match {
    const arise::tools::ShiftRecord* record = nullptr;
    arise::chem::Molecule molecule;
    std::vector<CarbonAssignment> peaks;
    const Candidate* truth = nullptr;
};

// The row (record id, candidate SMILES) resolved, or none when the record is out of scope.
std::optional<Match> find_match(std::string_view line, const RecordsById& by_id,
                                const std::vector<Candidate>& candidates) {
    const auto fields = split(line, '\t');
    EXPECT_EQ(fields.size(), 2U) << line;
    if (fields.size() != 2) {
        return std::nullopt;
    }
    const auto found = by_id.find(std::stoll(std::string{fields[0]}));
    if (found == by_id.end()) {
        return std::nullopt;  // outside the extract's scope (e.g. too many heavy atoms)
    }
    auto molecule = arise::chem::parse_smiles(found->second->smiles);
    EXPECT_TRUE(molecule) << fields[0];
    if (!molecule) {
        return std::nullopt;
    }
    auto peaks = observed_peaks(molecule.value(), *found->second);
    if (!peaks) {
        return std::nullopt;  // a carbon without an assigned shift
    }
    const auto truth = std::find_if(candidates.begin(), candidates.end(),
                                    [&](const Candidate& c) { return c.smiles == fields[1]; });
    EXPECT_NE(truth, candidates.end()) << fields[1];
    if (truth == candidates.end()) {
        return std::nullopt;
    }
    return Match{
        .record = found->second,
        .molecule = std::move(molecule).value(),
        .peaks = std::move(*peaks),
        .truth = &*truth,
    };
}

std::optional<std::size_t> rank_match(std::string_view line, const RecordsById& by_id,
                                      const std::vector<Candidate>& candidates,
                                      Evidence evidence = Evidence::Dept) {
    const auto match = find_match(line, by_id, candidates);
    if (!match) {
        return std::nullopt;
    }
    if (evidence != Evidence::Dept) {
        return rank_without_dept(match->molecule, *match->record, match->peaks, candidates,
                                 *match->truth, evidence);
    }
    const auto place = place_of(match->peaks, candidates, *match->truth);
    EXPECT_TRUE(place.active) << match->record->id << " " << match->truth->smiles;
    std::cout << "  " << match->record->id << " " << match->truth->smiles << ": rank "
              << place.ahead + 1 << " to " << place.ahead + place.level + 1 << " of "
              << place.candidates << "\n";
    return place.ahead + place.level + 1;
}

#endif

TEST(CarbonFitReference, TrueStructuresStayActiveAtTheMeasuredRate) {
#ifdef __EMSCRIPTEN__
    GTEST_SKIP() << "measured natively over the full extract; far slower under wasm checks";
#else
    std::size_t checked = 0;
    std::size_t active = 0;
    std::map<int, std::size_t> overlaps;
    for (const auto& record : extract_records()) {
        const auto molecule = arise::chem::parse_smiles(record.smiles);
        if (!molecule) {
            continue;
        }
        const auto peaks = observed_peaks(molecule.value(), record);
        if (!peaks || peaks->empty()) {
            continue;
        }
        const auto fit = arise::filter::check_carbon_fit(molecule.value(), *peaks);
        ASSERT_TRUE(fit) << record.id;
        ++checked;
        ++overlaps[fit.value().assumed_overlaps];
        if (fit.value().verdict.tier == Tier::Active) {
            ++active;
        } else {
            std::cout << "  back burner: " << record.id << " " << record.smiles << ": "
                      << fit.value().verdict.reasons.front() << "\n";
        }
    }
    ASSERT_GT(checked, 20000U);
    const auto n = static_cast<double>(checked);
    const double rate = static_cast<double>(active) / n;
    const double pass_mark =
        kMeasuredActiveRate -
        (3.0 * std::sqrt(kMeasuredActiveRate * (1.0 - kMeasuredActiveRate) / n));
    std::cout << "[ carbon fit ] true structures checked " << checked << ", active " << active
              << " (" << rate << "), pass mark " << pass_mark << "; assumed overlaps:";
    for (const auto& [count, records] : overlaps) {
        std::cout << " " << count << ":" << records;
    }
    std::cout << "\n";
    EXPECT_GE(rate, pass_mark);
#endif
}

TEST(CarbonFitReference, TrueStructuresStayActiveAmongTheirPubChemCandidates) {
#ifdef __EMSCRIPTEN__
    GTEST_SKIP() << "measured natively over the full extract; far slower under wasm checks";
#else
    RecordsById by_id;
    for (const auto& record : extract_records()) {
        by_id.emplace(record.id, &record);
    }
    const auto candidates = oracle_candidates();
    const std::string text = arise::test::join_chunks(arise::test::kNmrshiftdbPubchemMatchesChunks);
    std::vector<std::size_t> ranks;
    for (const auto line : split(text, '\n')) {
        if (line.empty() || line.front() == '#') {
            continue;
        }
        if (const auto rank = rank_match(line, by_id, candidates)) {
            ranks.push_back(*rank);
        }
    }
    ASSERT_GT(ranks.size(), 50U);
    std::sort(ranks.begin(), ranks.end());
    std::cout << "[ carbon fit ] " << ranks.size() << " records; worst-case rank of the true "
              << "structure: median " << ranks[ranks.size() / 2] << ", 90th percentile "
              << ranks[(ranks.size() * 9) / 10] << ", worst " << ranks.back() << "\n";
#endif
}

#ifndef __EMSCRIPTEN__
// One hold-out record without DEPT: whether it counts (readable, fully assigned, Active
// without confirmed counts), whether it stays Active with the accepted counts, whether both
// suggested ranges were single numbers, and the first reason if it left Active.
struct AcceptedOutcome {
    bool counted = false;
    bool active = false;
    bool exact = false;
    std::string reason;
};

AcceptedOutcome accepted_outcome(const arise::tools::ShiftRecord& record) {
    const auto molecule = arise::chem::parse_smiles(record.smiles);
    if (!molecule) {
        return {};
    }
    const auto observed = observed_peaks(molecule.value(), record);
    if (!observed || observed->empty()) {
        return {};
    }
    const auto peaks = without_dept(*observed);
    const auto plain = arise::filter::check_carbon_fit(molecule.value(), peaks);
    EXPECT_TRUE(plain) << record.id;
    if (!plain || plain.value().verdict.tier != Tier::Active) {
        return {};  // measured by TrueStructuresStayActiveAtTheMeasuredRate
    }
    const auto confirmed = accepted_counts(molecule.value(), record, peaks, windows());
    const auto suggestion = arise::filter::suggest_hybridization(peaks, windows(), confirmed.sp);
    const auto fit = arise::filter::check_carbon_fit(molecule.value(), peaks, confirmed);
    EXPECT_TRUE(suggestion && fit) << record.id;
    if (!suggestion || !fit) {
        return {};
    }
    const auto& s = suggestion.value();
    AcceptedOutcome outcome{
        .counted = true,
        .active = fit.value().verdict.tier == Tier::Active,
        .exact = s.sp2.min == s.sp2.max && s.sp3.min == s.sp3.max,
        .reason = {},
    };
    if (!outcome.active) {
        outcome.reason = fit.value().verdict.reasons.front();
    }
    return outcome;
}
#endif

TEST(CarbonFitReference, AcceptedHybridizationSuggestionsKeepTrueStructuresActive) {
#ifdef __EMSCRIPTEN__
    GTEST_SKIP() << "measured natively over the full extract; far slower under wasm checks";
#else
    std::size_t checked = 0;
    std::size_t active = 0;
    std::size_t exact = 0;  // both suggested ranges a single number
    for (const auto& record : extract_records()) {
        if (record.id % 2 == 0) {
            continue;  // the windows were measured on even IDs
        }
        const auto outcome = accepted_outcome(record);
        checked += outcome.counted ? 1U : 0U;
        active += outcome.active ? 1U : 0U;
        exact += outcome.exact ? 1U : 0U;
        if (outcome.counted && !outcome.active) {
            std::cout << "  back burner: " << record.id << " " << record.smiles << ": "
                      << outcome.reason << "\n";
        }
    }
    ASSERT_GT(checked, 10000U);
    const auto n = static_cast<double>(checked);
    const double rate = static_cast<double>(active) / n;
    const double pass_mark = kMeasuredAcceptedSuggestionRate -
                             (3.0 * std::sqrt(kMeasuredAcceptedSuggestionRate *
                                              (1.0 - kMeasuredAcceptedSuggestionRate) / n));
    std::cout << "[ hybridization ] hold-out true structures checked " << checked << ", active "
              << active << " (" << rate << "), pass mark " << pass_mark
              << "; both ranges exact for " << exact << "\n";
    EXPECT_GE(rate, pass_mark);
#endif
}

// A report, not a check, taking about 5 minutes, so it runs only on demand: run
// build/dev/tests/filter/arise_filter_tests with --gtest_also_run_disabled_tests and
// --gtest_filter='*PubChemRanksWithoutDept*'.
// Measured 2026-11-22 over 114 records: median worst-case rank 340 without DEPT, 120 with
// accepted sp2 and sp3 counts (38 with a complete DEPT).
TEST(CarbonFitReference, DISABLED_PubChemRanksWithoutDeptWithAndWithoutAcceptedCounts) {
#ifdef __EMSCRIPTEN__
    GTEST_SKIP() << "measured natively over the full extract; far slower under wasm checks";
#else
    RecordsById by_id;
    for (const auto& record : extract_records()) {
        by_id.emplace(record.id, &record);
    }
    const auto candidates = oracle_candidates();
    const std::string text = arise::test::join_chunks(arise::test::kNmrshiftdbPubchemMatchesChunks);
    for (const auto evidence : {Evidence::NoDept, Evidence::NoDeptWithCounts}) {
        std::vector<std::size_t> ranks;
        for (const auto line : split(text, '\n')) {
            if (line.empty() || line.front() == '#') {
                continue;
            }
            if (const auto rank = rank_match(line, by_id, candidates, evidence)) {
                ranks.push_back(*rank);
            }
        }
        ASSERT_GT(ranks.size(), 50U);
        std::sort(ranks.begin(), ranks.end());
        std::cout << "[ carbon fit ] without DEPT"
                  << (evidence == Evidence::NoDept ? "" : ", accepted sp2 and sp3 counts") << ": "
                  << ranks.size() << " records; worst-case rank: median " << ranks[ranks.size() / 2]
                  << ", 90th percentile " << ranks[(ranks.size() * 9) / 10] << ", worst "
                  << ranks.back() << "\n";
    }
#endif
}

#ifndef __EMSCRIPTEN__
// ---- What an HSQC could give instead of DEPT (the HSQC plan, PR A, 2026-12-05) ---------------

// How each 13C peak's carbon types are known in a scenario.
enum class Typing : std::uint8_t {
    Perfect,          // DEPT-90 and DEPT-135: every type
    Edited,           // edited HSQC (or DEPT-135 alone): {C}, {CH, CH3} or {CH2}
    Plain,            // plain HSQC: {C} or {CH, CH2, CH3}
    EditedIntegrals,  // edited HSQC plus the 1H integrals, the safe rule
    None,             // no types: every type possible
};

// One peak's types under `typing`, from the true types of its carbons and their total H.
// - A peak with a protonated carbon has a cross peak, so it reads as protonated only (a
//   quaternary carbon at the same shift is hidden); `missed` drops that cross peak.
// - A peak without a cross peak reads as {C}, or as every type when `absent_unknown`.
// - The safe integral rule (the HSQC plan): a total below 3 rules out CH3, below 2 rules out
//   CH2. Overlapping 1H peaks only raise a total, so the rule never removes a true type.
CarbonTypeSet typed(CarbonTypeSet truth, int hydrogens, Typing typing, bool missed,
                    bool absent_unknown) {
    using arise::nmr1d::CarbonType;
    if (typing == Typing::Perfect) {
        return truth;
    }
    if (typing == Typing::None) {
        return CarbonTypeSet::all();
    }
    const bool protonated = truth.contains(CarbonType::CH) || truth.contains(CarbonType::CH2) ||
                            truth.contains(CarbonType::CH3);
    if (!protonated || missed) {
        return absent_unknown ? CarbonTypeSet::all() : CarbonTypeSet{CarbonType::C};
    }
    if (typing == Typing::Plain) {
        return {CarbonType::CH, CarbonType::CH2, CarbonType::CH3};
    }
    CarbonTypeSet set;
    if (truth.contains(CarbonType::CH) || truth.contains(CarbonType::CH3)) {
        set = set | CarbonTypeSet{CarbonType::CH, CarbonType::CH3};
    }
    if (truth.contains(CarbonType::CH2)) {
        set = set | CarbonTypeSet{CarbonType::CH2};
    }
    if (typing == Typing::EditedIntegrals) {
        if (hydrogens < 3) {
            set = set & CarbonTypeSet{CarbonType::C, CarbonType::CH, CarbonType::CH2};
        }
        if (hydrogens < 2) {
            set = set & CarbonTypeSet{CarbonType::C, CarbonType::CH, CarbonType::CH3};
        }
    }
    return set;
}

// The total H on the carbons of each peak of observed_peaks (same order: by shift).
std::vector<int> peak_hydrogens(const arise::chem::Molecule& molecule,
                                const arise::tools::ShiftRecord& record) {
    std::map<double, int> by_shift;
    for (std::size_t atom = 0; atom < record.shifts.size(); ++atom) {
        const auto& shift = record.shifts[atom];
        if (molecule.atoms()[atom].element == arise::chem::Element::C && shift.has_value()) {
            by_shift[*shift] += molecule.hydrogen_count(atom);
        }
    }
    std::vector<int> totals;
    totals.reserve(by_shift.size());
    for (const auto& entry : by_shift) {
        totals.push_back(entry.second);
    }
    return totals;
}

// One scenario of the report.
struct Scenario {
    std::string name;
    Typing typing = Typing::Perfect;
    // The share of protonated peaks whose cross peak is missed, drawn with std::mt19937
    // (its output sequence is fixed by the standard) from `seed`.
    double miss_rate = 0;
    std::uint32_t seed = 0;
    // Confirmed minimum counts instead of (or as well as) per-peak types: the number of peaks
    // with a CH2 cross peak in an edited HSQC, and the accepted sp2 and sp3 counts.
    bool ch2_minimum = false;
    bool hybridization = false;
    // A peak without a cross peak is of unknown type, not {C}.
    bool absent_unknown = false;
};

Scenario scenario(std::string name, Typing typing, bool ch2_minimum = false,
                  bool hybridization = false, double miss_rate = 0, std::uint32_t seed = 0,
                  bool absent_unknown = false) {
    return {
        .name = std::move(name),
        .typing = typing,
        .miss_rate = miss_rate,
        .seed = seed,
        .ch2_minimum = ch2_minimum,
        .hybridization = hybridization,
        .absent_unknown = absent_unknown,
    };
}

struct ScenarioResult {
    std::vector<std::size_t> ranks;
    std::size_t active = 0;
};

// The match's peaks typed as `scenario` says, drawing missed cross peaks from `draws`.
std::vector<CarbonAssignment> scenario_peaks(const Scenario& scenario, const Match& match,
                                             std::mt19937& draws) {
    // A draw below this misses: the rate as a share of mt19937's 2^32 outputs.
    const auto miss_below = static_cast<std::uint64_t>(scenario.miss_rate * 4294967296.0);
    const auto hydrogens = peak_hydrogens(match.molecule, *match.record);
    EXPECT_EQ(hydrogens.size(), match.peaks.size()) << match.record->id;
    auto peaks = match.peaks;
    for (std::size_t i = 0; i < peaks.size() && i < hydrogens.size(); ++i) {
        const bool missed = scenario.miss_rate > 0 &&
                            peaks[i].possible != CarbonTypeSet{arise::nmr1d::CarbonType::C} &&
                            draws() < miss_below;
        peaks[i].possible = typed(peaks[i].possible, hydrogens[i], scenario.typing, missed,
                                  scenario.absent_unknown);
    }
    return peaks;
}

// The counts the chemist confirms in `scenario`, if any.
std::optional<arise::filter::ConfirmedCarbonCounts> scenario_counts(
    const Scenario& scenario, const Match& match, const std::vector<CarbonAssignment>& peaks) {
    if (!scenario.hybridization && !scenario.ch2_minimum) {
        return std::nullopt;
    }
    auto confirmed = scenario.hybridization
                         ? accepted_counts(match.molecule, *match.record, peaks, windows())
                         : arise::filter::ConfirmedCarbonCounts{};
    if (scenario.ch2_minimum) {
        confirmed.ch2 = static_cast<int>(
            std::count_if(match.peaks.begin(), match.peaks.end(), [](const auto& peak) {
                return peak.possible.contains(arise::nmr1d::CarbonType::CH2);
            }));
    }
    return confirmed;
}

ScenarioResult run_scenario(const Scenario& scenario, const std::vector<Match>& matches,
                            const std::vector<Candidate>& candidates) {
    std::mt19937 draws{scenario.seed};
    ScenarioResult result;
    for (const auto& match : matches) {
        const auto peaks = scenario_peaks(scenario, match, draws);
        const auto place =
            place_of(peaks, candidates, *match.truth, scenario_counts(scenario, match, peaks));
        result.active += place.active ? 1U : 0U;
        result.ranks.push_back(place.ahead + place.level + 1);
    }
    std::sort(result.ranks.begin(), result.ranks.end());
    return result;
}

// BMRB protonated 13C peaks (every assigned carbon has bonded H) in cases with an HSQC: how
// many have no one-bond HSQC row assigned to their carbon, and how many have no HSQC peak
// within `tolerance` once the case's offset (the median gap between one-bond HSQC rows and
// the nearest 13C peak of the same carbon) is removed.
struct CrossPeakCounts {
    std::size_t protonated = 0;
    std::size_t unassigned = 0;
    std::size_t unpaired = 0;
};

bool shares_atom(const std::vector<std::size_t>& a, const std::vector<std::size_t>& b) {
    return std::any_of(a.begin(), a.end(), [&](std::size_t atom) {
        return std::find(b.begin(), b.end(), atom) != b.end();
    });
}

bool one_bond(const arise::test::BmrbPeak& row) {
    return row.c_shift && shares_atom(row.c_atoms, row.h_atoms);
}

// The gap between one-bond HSQC row `row` and the nearest 13C peak of the same carbon.
std::optional<double> nearest_gap(const arise::test::BmrbPeak& row,
                                  const std::vector<arise::test::BmrbPeak>& carbon) {
    if (!one_bond(row) || !row.c_shift.has_value()) {
        return std::nullopt;
    }
    std::optional<double> nearest;
    for (const auto& peak : carbon) {
        if (!peak.c_shift.has_value() || !shares_atom(row.c_atoms, peak.c_atoms)) {
            continue;
        }
        const double gap = *row.c_shift - *peak.c_shift;
        if (!nearest.has_value() || std::abs(gap) < std::abs(*nearest)) {
            nearest = gap;
        }
    }
    return nearest;
}

double case_offset(const std::vector<arise::test::BmrbPeak>& carbon,
                   const std::vector<arise::test::BmrbPeak>& hsqc) {
    std::vector<double> gaps;
    for (const auto& row : hsqc) {
        if (const auto gap = nearest_gap(row, carbon)) {
            gaps.push_back(*gap);
        }
    }
    if (gaps.empty()) {
        return 0;
    }
    std::sort(gaps.begin(), gaps.end());
    return gaps[gaps.size() / 2];
}

CrossPeakCounts bmrb_cross_peaks(double tolerance) {
    CrossPeakCounts counts;
    for (const auto& one : arise::test::bmrb_cases()) {
        const auto carbon = one.list("13C");
        const auto hsqc = one.list("HSQC");
        if (carbon.empty() || hsqc.empty()) {
            continue;
        }
        const double offset = case_offset(carbon, hsqc);
        for (const auto& peak : carbon) {
            const bool protonated =
                peak.c_shift && !peak.c_atoms.empty() &&
                std::all_of(peak.c_atoms.begin(), peak.c_atoms.end(),
                            [&](std::size_t atom) { return one.hydrogens[atom] > 0; });
            if (!protonated) {
                continue;
            }
            ++counts.protonated;
            const bool assigned = std::any_of(hsqc.begin(), hsqc.end(), [&](const auto& row) {
                return one_bond(row) && shares_atom(row.c_atoms, peak.c_atoms);
            });
            const bool paired = std::any_of(hsqc.begin(), hsqc.end(), [&](const auto& row) {
                return row.c_shift && std::abs(*row.c_shift - offset - *peak.c_shift) <= tolerance;
            });
            counts.unassigned += assigned ? 0U : 1U;
            counts.unpaired += paired ? 0U : 1U;
        }
    }
    return counts;
}

double share(std::size_t part, std::size_t whole) {
    return whole == 0 ? 0.0 : static_cast<double>(part) / static_cast<double>(whole);
}
#endif

#ifndef __EMSCRIPTEN__
// The missed-cross-peak rates measured on BMRB, printed: (no one-bond row assigned, no HSQC
// peak within 0.3 ppm after the case offset).
std::pair<double, double> print_bmrb_rates() {
    double unassigned_rate = 0;
    double unpaired_rate = 0;
    const std::array<double, 3> tolerances = {0.1, 0.3, 0.6};
    for (std::size_t t = 0; t < tolerances.size(); ++t) {
        const auto counts = bmrb_cross_peaks(tolerances[t]);
        EXPECT_GT(counts.protonated, 1000U);
        std::cout << "[ hsqc ] BMRB protonated 13C peaks " << counts.protonated
                  << "; no one-bond HSQC row assigned " << counts.unassigned << " ("
                  << share(counts.unassigned, counts.protonated) << "); no HSQC peak within "
                  << tolerances[t] << " ppm after the case offset " << counts.unpaired << " ("
                  << share(counts.unpaired, counts.protonated) << ")\n";
        unassigned_rate = share(counts.unassigned, counts.protonated);
        if (t == 1) {
            unpaired_rate = share(counts.unpaired, counts.protonated);
        }
    }
    return {unassigned_rate, unpaired_rate};
}

std::vector<Match> pubchem_matches(const std::vector<Candidate>& candidates) {
    RecordsById by_id;
    for (const auto& record : extract_records()) {
        by_id.emplace(record.id, &record);
    }
    const std::string text = arise::test::join_chunks(arise::test::kNmrshiftdbPubchemMatchesChunks);
    std::vector<Match> matches;
    for (const auto line : split(text, '\n')) {
        if (line.empty() || line.front() == '#') {
            continue;
        }
        if (auto match = find_match(line, by_id, candidates)) {
            matches.push_back(std::move(*match));
        }
    }
    return matches;
}

std::string_view typing_name(Typing typing) {
    switch (typing) {
        case Typing::Edited:
            return "edited HSQC";
        case Typing::Plain:
            return "plain HSQC";
        case Typing::EditedIntegrals:
            return "edited HSQC + integrals";
        case Typing::Perfect:
            return "perfect types";
        case Typing::None:
            return "no types";
    }
    return "";
}

// Scenarios 6 and 7 with missed cross peaks at `rate`, for three seeds.
void add_missed_scenarios(std::vector<Scenario>& scenarios, const std::string& label, double rate) {
    for (const std::uint32_t seed : {1U, 2U, 3U}) {
        const std::string suffix = ", missed " + label + ", seed " + std::to_string(seed);
        scenarios.push_back(
            scenario("7 edited HSQC (no cross peak = unknown) + accepted sp2 and sp3" + suffix,
                     Typing::Edited, false, true, rate, seed, true));
        for (const auto typing : {Typing::Edited, Typing::Plain, Typing::EditedIntegrals}) {
            scenarios.push_back(scenario("6 " + std::string{typing_name(typing)} + suffix, typing,
                                         false, false, rate, seed));
            scenarios.push_back(scenario(
                "7 " + std::string{typing_name(typing)} + " (no cross peak = unknown)" + suffix,
                typing, false, false, rate, seed, true));
        }
    }
}
#endif

// A report, not a check (the HSQC plan, PR A): how much of what complete DEPT types buy
// survives with what an HSQC can give, with and without missed cross peaks, and with
// confirmed minimum counts instead of per-peak types. Run on demand, like the report above,
// with --gtest_filter='*HsqcTypingValue*' (about 3 minutes in the release build).
// Measured 2026-12-05 over 114 records (worst-case rank of the true structure, median / 90th
// percentile; true structures Active):
//   - complete DEPT types 38 / 203 (114); no types 340 / 2931 (114); no types with the
//     accepted sp2 and sp3 counts 120 / 1875 (113);
//   - edited HSQC 44 / 203; plain HSQC 135 / 817; edited HSQC with the safe integral rule
//     41 / 203 (all 114), when no cross peak is ever missed;
//   - BMRB: of 3,928 protonated 13C peaks, 74 (1.9%) have no one-bond HSQC row assigned, and
//     219 (5.6%) no HSQC peak within 0.3 ppm once the case offset is removed. Missed at those
//     rates, with "no cross peak" read as C, 82 to 110 of 114 true structures stay Active,
//     depending on the seed and rate;
//   - with "no cross peak" read as unknown, all 114 stay Active at either rate: edited HSQC
//     102-132 / 848-1035; with the accepted sp2 and sp3 counts, 48-54 / 550-603 (113, as without
//     HSQC);
//   - a confirmed CH2 minimum instead of per-peak types: 227 / 1904, or 90 / 1427 with the
//     accepted sp2 and sp3 counts.
// Not modelled: a quaternary carbon picking up a neighbour's cross peak in a crowded region.
TEST(CarbonFitReference, DISABLED_HsqcTypingValue) {
#ifdef __EMSCRIPTEN__
    GTEST_SKIP() << "measured natively over the full extract; far slower under wasm checks";
#else
    const auto [unassigned_rate, unpaired_rate] = print_bmrb_rates();
    const auto candidates = oracle_candidates();
    const auto matches = pubchem_matches(candidates);
    ASSERT_GT(matches.size(), 50U);
    std::vector<Scenario> scenarios = {
        scenario("1 perfect types (DEPT-90 + DEPT-135)", Typing::Perfect),
        scenario("  no types", Typing::None),
        scenario("  no types + accepted sp2 and sp3", Typing::None, false, true),
        scenario("2 edited HSQC / DEPT-135 only", Typing::Edited),
        scenario("3 plain HSQC", Typing::Plain),
        scenario("4 edited HSQC + 1H integrals (safe rule)", Typing::EditedIntegrals),
        scenario("5 no types + confirmed CH2 minimum", Typing::None, true),
        scenario("5 no types + confirmed CH2 minimum + accepted sp2 and sp3", Typing::None, true,
                 true),
        scenario("7 edited HSQC (no cross peak = unknown)", Typing::Edited, false, false, 0, 0,
                 true),
        scenario("7 plain HSQC (no cross peak = unknown)", Typing::Plain, false, false, 0, 0, true),
        scenario("7 edited HSQC + integrals (no cross peak = unknown)", Typing::EditedIntegrals,
                 false, false, 0, 0, true),
        scenario("7 edited HSQC (no cross peak = unknown) + accepted sp2 and sp3", Typing::Edited,
                 false, true, 0, 0, true),
    };
    add_missed_scenarios(scenarios, "unassigned", unassigned_rate);
    add_missed_scenarios(scenarios, "unpaired at 0.3 ppm", unpaired_rate);
    for (const auto& one : scenarios) {
        const auto result = run_scenario(one, matches, candidates);
        const auto& r = result.ranks;
        std::cout << "[ hsqc ] " << one.name << ": " << r.size() << " records, active "
                  << result.active << "; worst-case rank median " << r[r.size() / 2]
                  << ", 90th percentile " << r[(r.size() * 9) / 10] << ", worst " << r.back()
                  << "\n";
    }
#endif
}

#ifndef __EMSCRIPTEN__
// ---- Ranking by predicted 13C shifts (the engine-2 plan, P2, 2026-12-06) ---------------------

// A shift table trained on the extract records of one ID parity, and the structures it saw
// (all sphere codes at the widest radius, sorted), so a true structure is never scored by a
// table that was trained on it.
struct Trained {
    arise::predict::ShiftTable table;
    std::set<std::vector<std::uint64_t>> structures;
};

std::vector<std::uint64_t> structure_of(const arise::chem::Molecule& molecule) {
    const int radius = static_cast<int>(molecule.atoms().size());
    const auto codes = arise::chem::sphere_codes(molecule, radius);
    std::vector<std::uint64_t> all;
    all.reserve(codes.atoms());
    for (std::size_t atom = 0; atom < codes.atoms(); ++atom) {
        all.push_back(codes.code(atom, radius));
    }
    std::sort(all.begin(), all.end());
    return all;
}

using Structures = std::set<std::vector<std::uint64_t>>;

// A table trained on `records` with an ID of `parity` (every ID when empty), leaving out the
// records whose structure is in `excluded`; `left_out` counts those.
Trained train_from(const std::vector<arise::tools::ShiftRecord>& records,
                   std::optional<long long> parity, const Structures& excluded,
                   std::size_t& left_out) {
    std::vector<arise::chem::Molecule> molecules;
    std::vector<std::vector<std::optional<arise::core::Ppm>>> shifts;
    Trained trained;
    left_out = 0;
    for (const auto& record : records) {
        if (parity && record.id % 2 != *parity) {
            continue;
        }
        auto molecule = arise::chem::parse_smiles(record.smiles);
        if (!molecule || molecule.value().atoms().size() != record.shifts.size()) {
            continue;
        }
        if (!excluded.empty() && excluded.contains(structure_of(molecule.value()))) {
            ++left_out;
            continue;
        }
        std::vector<std::optional<arise::core::Ppm>> mine;
        mine.reserve(record.shifts.size());
        for (const auto& shift : record.shifts) {
            mine.push_back(shift ? std::optional{arise::core::Ppm{*shift}} : std::nullopt);
        }
        trained.structures.insert(structure_of(molecule.value()));
        molecules.push_back(std::move(molecule).value());
        shifts.push_back(std::move(mine));
    }
    std::vector<arise::predict::ShiftExample> examples;
    examples.reserve(molecules.size());
    for (std::size_t i = 0; i < molecules.size(); ++i) {
        examples.push_back({.molecule = &molecules[i], .shifts = shifts[i]});
    }
    trained.table = arise::predict::ShiftTable::build(examples, 4);
    return trained;
}

Trained train_on(long long parity) {
    std::size_t left_out = 0;
    return train_from(extract_records(), parity, {}, left_out);
}

// The worst-case rank of the true structure among its PubChem candidates, ordered by the
// predicted-13C score alone, and by the carbon fit's tier first, then the score.
struct ScoredRanks {
    std::size_t by_score = 0;
    std::size_t by_tier_then_score = 0;
    // The best (tier, score) among all candidates: what ARISE sees without knowing the truth.
    std::pair<int, double> best;
};

// The (tier, score) of every candidate of the truth's formula; `mine` gets the truth's index.
std::vector<std::pair<int, double>> candidate_keys(const std::vector<CarbonAssignment>& peaks,
                                                   const std::vector<Candidate>& all,
                                                   const Candidate& truth,
                                                   const arise::predict::ShiftTable& table,
                                                   const arise::predict::ScoreOptions& options,
                                                   std::optional<std::size_t>& mine) {
    std::vector<std::pair<int, double>> keys;
    for (const auto& candidate : all) {
        if (candidate.composition != truth.composition) {
            continue;
        }
        if (candidate.smiles == truth.smiles) {
            mine = keys.size();
        }
        const auto score = arise::predict::score_carbons(candidate.molecule, peaks, table, options);
        const auto fit = arise::filter::check_carbon_fit(candidate.molecule, peaks);
        EXPECT_TRUE(score && fit) << candidate.smiles;
        keys.emplace_back(fit ? static_cast<int>(fit.value().verdict.tier) : 0,
                          score ? score.value().score : options.cap);
    }
    return keys;
}

ScoredRanks scored_ranks(const std::vector<CarbonAssignment>& peaks,
                         const std::vector<Candidate>& all, const Candidate& truth,
                         const arise::predict::ShiftTable& table,
                         const arise::predict::ScoreOptions& options) {
    std::optional<std::size_t> mine;
    const auto keys = candidate_keys(peaks, all, truth, table, options, mine);
    ScoredRanks ranks{
        .by_score = 1,
        .by_tier_then_score = 1,
        .best =
            keys.empty() ? std::pair{0, options.cap} : *std::min_element(keys.begin(), keys.end()),
    };
    if (!mine) {
        return ranks;
    }
    for (std::size_t i = 0; i < keys.size(); ++i) {
        if (i != *mine) {
            ranks.by_score += keys[i].second <= keys[*mine].second ? 1U : 0U;
            ranks.by_tier_then_score += keys[i] <= keys[*mine] ? 1U : 0U;
        }
    }
    return ranks;
}

std::string rank_summary(std::vector<std::size_t> ranks) {
    std::sort(ranks.begin(), ranks.end());
    const auto first = std::count(ranks.begin(), ranks.end(), std::size_t{1});
    const auto top10 =
        std::count_if(ranks.begin(), ranks.end(), [](std::size_t r) { return r <= 10; });
    return std::to_string(ranks.size()) + " records: median " +
           std::to_string(ranks[ranks.size() / 2]) + ", 90th percentile " +
           std::to_string(ranks[(ranks.size() * 9) / 10]) + ", worst " +
           std::to_string(ranks.back()) + "; first " + std::to_string(first) + ", top 10 " +
           std::to_string(top10);
}

// The peaks of one typing scenario (the chemist's three-way comparison, 2026-12-06): full
// DEPT types, the types an edited HSQC gives with "no cross peak = unknown", or none.
std::vector<CarbonAssignment> peaks_for(const Match& match, Typing typing) {
    const auto hydrogens = peak_hydrogens(match.molecule, *match.record);
    auto peaks = match.peaks;
    for (std::size_t i = 0; i < peaks.size() && i < hydrogens.size(); ++i) {
        peaks[i].possible = typed(peaks[i].possible, hydrogens[i], typing, false, true);
    }
    return peaks;
}
#endif

// A report, not a check (the engine-2 plan, P2): the true structure's worst-case rank among
// its PubChem candidates when candidates are ordered by how well their predicted 13C shifts
// match the record's peaks, alone or after the carbon fit's tier. Two-fold: records with odd
// IDs are scored by a table trained on even IDs and the reverse, and a record whose structure
// the table saw is left out. Three typings: full DEPT, edited HSQC (no cross peak =
// unknown), none; and, with full DEPT, other caps. Run on demand with
// --gtest_filter='*PubChemRanksWithPredictedShifts*' (about a minute in the release build).
// Measured 2026-12-06 over 114 records with the default ScoreOptions (cap 12), carbon-fit tier
// then score (median / 90th percentile / worst rank; ranked first; in the top 10):
//   - full DEPT: 1 / 6 / 21; 67; 108 (the carbon fit alone: 38 / 203 / 282);
//   - edited HSQC, no cross peak = unknown: 1 / 14 / 95; 61; 98;
//   - no types: 4 / 57 / 637; 35; 76.
// Caps 3, 5, 8 rank worse (first 63, 66, 67; worst 95, 62, 47); cap 20 equals cap 12.
TEST(CarbonFitReference, DISABLED_PubChemRanksWithPredictedShifts) {
#ifdef __EMSCRIPTEN__
    GTEST_SKIP() << "measured natively over the full extract; far slower under wasm checks";
#else
    const std::array<Trained, 2> tables = {train_on(0), train_on(1)};
    const auto candidates = oracle_candidates();
    const auto matches = pubchem_matches(candidates);
    std::vector<const Match*> scored;
    for (const auto& match : matches) {
        const auto& trained = tables[static_cast<std::size_t>(1 - (match.record->id % 2))];
        if (!trained.structures.contains(structure_of(match.molecule))) {
            scored.push_back(&match);
        }
    }
    std::cout << "[ predicted 13C ] " << scored.size() << " of " << matches.size()
              << " records scored (the rest: structure in the scoring table's training half)\n";
    ASSERT_GT(scored.size(), 50U);
    const std::array<std::pair<const char*, Typing>, 3> typings = {
        std::pair{"full DEPT", Typing::Perfect},
        std::pair{"edited HSQC (no cross peak = unknown)", Typing::Edited},
        std::pair{"no types", Typing::None},
    };
    for (const auto& [label, typing] : typings) {
        std::vector<std::size_t> alone;
        std::vector<std::size_t> tiered;
        for (const auto* match : scored) {
            const auto& table = tables[static_cast<std::size_t>(1 - (match->record->id % 2))].table;
            const auto ranks = scored_ranks(peaks_for(*match, typing), candidates, *match->truth,
                                            table, arise::predict::ScoreOptions{});
            alone.push_back(ranks.by_score);
            tiered.push_back(ranks.by_tier_then_score);
        }
        std::cout << "[ predicted 13C ] " << label << ", score alone: " << rank_summary(alone)
                  << "\n[ predicted 13C ] " << label
                  << ", carbon-fit tier then score: " << rank_summary(tiered) << "\n";
    }
    for (const double cap : {3.0, 5.0, 8.0, 20.0}) {
        arise::predict::ScoreOptions options;
        options.cap = cap;
        std::vector<std::size_t> tiered;
        for (const auto* match : scored) {
            const auto& table = tables[static_cast<std::size_t>(1 - (match->record->id % 2))].table;
            tiered.push_back(scored_ranks(peaks_for(*match, Typing::Perfect), candidates,
                                          *match->truth, table, options)
                                 .by_tier_then_score);
        }
        std::cout << "[ predicted 13C ] full DEPT, cap " << cap
                  << ", carbon-fit tier then score: " << rank_summary(tiered) << "\n";
    }
#endif
}

// ---- The fresh P2b benchmark (the chemist's rule, 2026-12-06) -------------------------------

// Each kept formula's candidates section of tests/data/benchmark (benchmark_fixtures.hpp),
// by formula.
std::map<std::string, std::string, std::less<>> benchmark_sections() {
    const std::string text = arise::test::join_chunks(arise::test::kBenchmarkCandidatesChunks);
    std::map<std::string, std::string, std::less<>> sections;
    std::string* current = nullptr;
    for (const auto line : split(text, '\n')) {
        if (line.starts_with("## ")) {
            current = &sections[std::string{line.substr(3)}];
        } else if (current != nullptr && !line.empty()) {
            current->append(line).push_back('\n');
        }
    }
    return sections;
}

// The (CID, SMILES) data lines of a candidates section.
std::vector<std::pair<std::string_view, std::string_view>> section_rows(std::string_view section) {
    std::vector<std::pair<std::string_view, std::string_view>> rows;
    for (const auto line : split(section, '\n')) {
        if (!line.empty() && line.front() != '#') {
            const auto tab = line.find('\t');
            rows.emplace_back(line.substr(0, tab), tab == std::string_view::npos
                                                       ? std::string_view{}
                                                       : line.substr(tab + 1));
        }
    }
    return rows;
}

// The formulas picked.tsv kept, in walking order.
std::vector<std::string> kept_formulas() {
    const std::string text = arise::test::join_chunks(arise::test::kBenchmarkPickedChunks);
    std::vector<std::string> kept;
    for (const auto line : split(text, '\n')) {
        const auto fields = split(line, '\t');
        if (!line.empty() && line.front() != '#' && fields.size() == 4 &&
            fields[3].starts_with("kept")) {
            kept.emplace_back(fields[1]);
        }
    }
    return kept;
}

struct BenchmarkMatch {
    long long id = 0;
    std::string formula;
    std::string smiles;
};

std::vector<BenchmarkMatch> benchmark_matches() {
    const std::string text = arise::test::join_chunks(arise::test::kBenchmarkMatchesChunks);
    std::vector<BenchmarkMatch> matches;
    for (const auto line : split(text, '\n')) {
        if (line.empty() || line.front() == '#') {
            continue;
        }
        const auto fields = split(line, '\t');
        EXPECT_EQ(fields.size(), 3U) << line;
        if (fields.size() == 3) {
            matches.push_back({
                .id = std::stoll(std::string{fields[0]}),
                .formula = std::string{fields[1]},
                .smiles = std::string{fields[2]},
            });
        }
    }
    return matches;
}

// One candidates section: its header's distinct count matches its lines, CIDs ascend, and
// no SMILES repeats.
void expect_section_consistent(const std::string& formula, std::string_view section) {
    const auto rows = section_rows(section);
    const auto marker = section.find(" rows, ");
    ASSERT_NE(marker, std::string_view::npos) << formula;
    const auto distinct = std::stoul(std::string{section.substr(marker + 7)});
    EXPECT_EQ(rows.size(), distinct) << formula;
    std::set<std::string_view> seen;
    long long previous = 0;
    for (const auto& [cid, smiles] : rows) {
        const long long value = std::stoll(std::string{cid});
        EXPECT_GT(value, previous) << formula << " CID " << cid;
        previous = value;
        EXPECT_TRUE(seen.insert(smiles).second) << formula << " repeats " << smiles;
    }
}

// Every row of matches.tsv names a kept formula and one of its candidates' SMILES.
void expect_matches_are_candidates(
    const std::map<std::string, std::string, std::less<>>& sections) {
    std::map<std::string, std::set<std::string_view>, std::less<>> smiles_of;
    for (const auto& [formula, section] : sections) {
        for (const auto& [cid, smiles] : section_rows(section)) {
            smiles_of[formula].insert(smiles);
        }
    }
    const auto matches = benchmark_matches();
    EXPECT_GT(matches.size(), 1000U);
    for (const auto& match : matches) {
        const auto found = smiles_of.find(match.formula);
        const bool listed = found != smiles_of.end() && found->second.contains(match.smiles);
        EXPECT_TRUE(listed) << match.id << " " << match.formula << " " << match.smiles;
    }
}

TEST(BenchmarkData, FiftyKeptFormulasEachWithItsCandidatesAndMatches) {
    const auto kept = kept_formulas();
    const auto sections = benchmark_sections();
    ASSERT_EQ(kept.size(), 50U);
    EXPECT_EQ(sections.size(), kept.size());
    for (const auto& formula : kept) {
        const auto found = sections.find(formula);
        ASSERT_NE(found, sections.end()) << formula;
        expect_section_consistent(formula, found->second);
    }
    expect_matches_are_candidates(sections);
}

#ifndef __EMSCRIPTEN__
// PubChem's CSV answer cleaned by io::import_pubchem_csv, then read by ARISE's SMILES reader.
std::vector<Candidate> imported_candidates(std::string_view csv) {
    const auto imported = arise::io::import_pubchem_csv(csv);
    EXPECT_TRUE(imported) << (imported ? "" : imported.error().message);
    std::vector<Candidate> candidates;
    if (!imported) {
        return candidates;
    }
    for (const auto& entry : imported.value().candidates) {
        auto parsed = arise::chem::parse_smiles(entry.smiles);
        if (parsed) {
            auto counts = composition(parsed.value());
            candidates.push_back({
                .smiles = entry.smiles,
                .molecule = std::move(parsed).value(),
                .composition = std::move(counts),
            });
        }
    }
    return candidates;
}

// A formula's candidates as the web page would have them: PubChem's CSV cleaned by
// io::import_pubchem_csv, then read by ARISE's SMILES reader.
std::vector<Candidate> cleaned_candidates(std::string_view section) {
    std::string csv = "\"CID\",\"ConnectivitySMILES\"\n";
    for (const auto& [cid, smiles] : section_rows(section)) {
        csv.append(cid).append(",\"").append(smiles).append("\"\n");
    }
    return imported_candidates(csv);
}

// Counts of benchmark records that could not be scored, by reason.
struct Skipped {
    std::size_t outside_extract = 0;
    std::size_t partly_assigned = 0;
    std::size_t cleaned_away = 0;
    std::size_t seen_in_training = 0;
};

// A benchmark record that can be scored, with its formula's candidates.
struct BenchmarkRecord {
    Match match;
    const std::vector<Candidate>* candidates = nullptr;
};

// The benchmark records that can be scored; their truths point into `by_formula`.
std::vector<BenchmarkRecord> benchmark_records(
    const std::map<std::string, std::vector<Candidate>, std::less<>>& by_formula,
    const std::array<Trained, 2>& tables, Skipped& skipped) {
    RecordsById by_id;
    for (const auto& record : extract_records()) {
        by_id.emplace(record.id, &record);
    }
    std::vector<BenchmarkRecord> records;
    for (const auto& match : benchmark_matches()) {
        const auto record = by_id.find(match.id);
        const auto formula = by_formula.find(match.formula);
        if (record == by_id.end() || formula == by_formula.end()) {
            ++skipped.outside_extract;
            continue;
        }
        auto molecule = arise::chem::parse_smiles(record->second->smiles);
        auto peaks = molecule ? observed_peaks(molecule.value(), *record->second) : std::nullopt;
        if (!peaks) {
            ++skipped.partly_assigned;
            continue;
        }
        const auto& candidates = formula->second;
        const auto truth =
            std::find_if(candidates.begin(), candidates.end(),
                         [&](const Candidate& c) { return c.smiles == match.smiles; });
        if (truth == candidates.end()) {
            ++skipped.cleaned_away;
            continue;
        }
        const auto& trained = tables[static_cast<std::size_t>(1 - (match.id % 2))];
        if (trained.structures.contains(structure_of(molecule.value()))) {
            ++skipped.seen_in_training;
            continue;
        }
        records.push_back({
            .match =
                Match{
                    .record = record->second,
                    .molecule = std::move(molecule).value(),
                    .peaks = std::move(*peaks),
                    .truth = &*truth,
                },
            .candidates = &candidates,
        });
    }
    return records;
}
#endif

#ifndef __EMSCRIPTEN__
// The true structure's rank in every record under one typing, by the score alone and by the
// carbon fit's tier then the score; a record with an odd ID is scored by scoring[0] (trained
// on even IDs), one with an even ID by scoring[1].
std::pair<std::vector<std::size_t>, std::vector<std::size_t>> typing_ranks(
    const std::vector<BenchmarkRecord>& records, Typing typing,
    const std::array<const arise::predict::ShiftTable*, 2>& scoring) {
    std::vector<std::size_t> alone;
    std::vector<std::size_t> tiered;
    for (const auto& record : records) {
        const auto& match = record.match;
        const auto& table = *scoring[static_cast<std::size_t>(1 - (match.record->id % 2))];
        const auto ranks = scored_ranks(peaks_for(match, typing), *record.candidates, *match.truth,
                                        table, arise::predict::ScoreOptions{});
        alone.push_back(ranks.by_score);
        tiered.push_back(ranks.by_tier_then_score);
    }
    return {alone, tiered};
}
#endif

// The confirmation report of the fresh P2b benchmark (the chemist's rule, 2026-12-06): the
// 50 formulas of tests/data/benchmark, none used for tuning, scored once with the defaults
// frozen (ScoreOptions{}: cap 12, the measured expected errors), two-fold as
// DISABLED_PubChemRanksWithPredictedShifts. Candidates are cleaned as the web page cleans
// them. Run on demand with --gtest_filter='*FreshBenchmarkRanks*' (about 7 minutes in the
// release build). Run once on 2026-12-07 (data fetched that day), 894 records scored (147 left
// out: a carbon without an assigned shift; 28: structure in the scoring table's training
// half). Median / 90th percentile / worst rank; ranked first; in the top 10:
//   - carbon fit alone, full DEPT: 45 / 230 / 955; 12; 163;
//   - full DEPT, tier then score: 1 / 8 / 262; 495; 826 (on the 114 tuning records: 67 and
//     108 of 114);
//   - edited HSQC (no cross peak = unknown): 2 / 26 / 1326; 408; 706;
//   - no types: 6 / 108 / 2376; 229; 517.
TEST(CarbonFitReference, DISABLED_FreshBenchmarkRanksWithPredictedShifts) {
#ifdef __EMSCRIPTEN__
    GTEST_SKIP() << "measured natively over the full extract; far slower under wasm checks";
#else
    const std::array<Trained, 2> tables = {train_on(0), train_on(1)};
    std::map<std::string, std::vector<Candidate>, std::less<>> by_formula;
    for (const auto& [formula, section] : benchmark_sections()) {
        by_formula.emplace(formula, cleaned_candidates(section));
    }
    Skipped skipped;
    const auto records = benchmark_records(by_formula, tables, skipped);
    std::cout << "[ fresh benchmark ] " << by_formula.size() << " formulas, " << records.size()
              << " records scored; not scored: " << skipped.outside_extract
              << " outside the extract, " << skipped.partly_assigned << " partly assigned, "
              << skipped.cleaned_away << " removed by cleaning, " << skipped.seen_in_training
              << " structure in the scoring table's training half\n";
    ASSERT_GT(records.size(), 500U);
    std::vector<std::size_t> fit_only;
    for (const auto& record : records) {
        const auto place = place_of(record.match.peaks, *record.candidates, *record.match.truth);
        fit_only.push_back(place.ahead + place.level + 1);
    }
    std::cout << "[ fresh benchmark ] carbon fit alone, full DEPT: " << rank_summary(fit_only)
              << "\n";
    const std::array<std::pair<const char*, Typing>, 3> typings = {
        std::pair{"full DEPT", Typing::Perfect},
        std::pair{"edited HSQC (no cross peak = unknown)", Typing::Edited},
        std::pair{"no types", Typing::None},
    };
    const std::array<const arise::predict::ShiftTable*, 2> scoring = {
        &tables[0].table,
        &tables[1].table,
    };
    for (const auto& [label, typing] : typings) {
        const auto [alone, tiered] = typing_ranks(records, typing, scoring);
        std::cout << "[ fresh benchmark ] " << label << ", score alone: " << rank_summary(alone)
                  << "\n[ fresh benchmark ] " << label
                  << ", carbon-fit tier then score: " << rank_summary(tiered) << "\n";
    }
#endif
}

#ifndef __EMSCRIPTEN__
// ---- HSQC realism (the chemist's decision, 2026-12-06) -------------------------------------
// The safe edited-HSQC route (no cross peak = unknown) ranked well with perfect HSQC data. Two
// real errors were not modelled: a quaternary carbon picking up a neighbour's cross peak where
// 13C peaks crowd, and the CH2 sign set the wrong way round. These measure both.

// A case's HSQC-to-13C offset found without assignments, as ARISE would have to: the median gap
// between each HSQC peak and the 13C peak nearest it in the 13C dimension.
// The signed gap from `shift` to the nearest of `carbon`'s 13C shifts; empty if none.
std::optional<double> nearest_carbon_gap(double shift,
                                         const std::vector<arise::test::BmrbPeak>& carbon) {
    std::optional<double> nearest;
    double best = 0;
    for (const auto& peak : carbon) {
        if (!peak.c_shift.has_value()) {
            continue;
        }
        const double gap = shift - *peak.c_shift;
        if (!nearest.has_value() || std::abs(gap) < best) {
            nearest = gap;
            best = std::abs(gap);
        }
    }
    return nearest;
}

double blind_offset(const std::vector<arise::test::BmrbPeak>& carbon,
                    const std::vector<arise::test::BmrbPeak>& hsqc) {
    std::vector<double> gaps;
    for (const auto& row : hsqc) {
        if (!row.c_shift.has_value()) {
            continue;
        }
        if (const auto gap = nearest_carbon_gap(*row.c_shift, carbon)) {
            gaps.push_back(*gap);
        }
    }
    if (gaps.empty()) {
        return 0;
    }
    std::sort(gaps.begin(), gaps.end());
    return gaps[gaps.size() / 2];
}

// BMRB 13C peaks by what their assigned carbons carry, at one pairing tolerance.
struct RealismCounts {
    std::size_t protonated = 0;  // every assigned carbon has H
    std::size_t missed = 0;      // ... with no HSQC peak within the tolerance
    std::size_t quaternary = 0;  // no assigned carbon has H
    std::size_t picked_up = 0;   // ... with an HSQC peak within the tolerance (real data)
    std::size_t crowded = 0;     // ... with a protonated 13C peak within the tolerance
    std::size_t both = 0;        // ... both of the last two
};

// Whether every assigned carbon of `peak` has (true) or lacks (false) hydrogens; empty if
// mixed or unknown.
std::optional<bool> carries_hydrogens(const arise::test::BmrbCase& one,
                                      const arise::test::BmrbPeak& peak) {
    if (!peak.c_shift.has_value() || peak.c_atoms.empty()) {
        return std::nullopt;
    }
    std::size_t with = 0;
    for (const auto atom : peak.c_atoms) {
        if (one.hydrogens[atom] < 0) {
            return std::nullopt;
        }
        with += one.hydrogens[atom] > 0 ? 1U : 0U;
    }
    if (with == peak.c_atoms.size()) {
        return true;
    }
    return with == 0 ? std::optional{false} : std::nullopt;
}

void count_case(const arise::test::BmrbCase& one, double tolerance, RealismCounts& counts) {
    const auto carbon = one.list("13C");
    const auto hsqc = one.list("HSQC");
    if (carbon.empty() || hsqc.empty()) {
        return;
    }
    const double offset = blind_offset(carbon, hsqc);
    for (const auto& peak : carbon) {
        const auto kind = carries_hydrogens(one, peak);
        if (!kind.has_value() || !peak.c_shift.has_value()) {
            continue;
        }
        const double shift = *peak.c_shift;
        const bool cross = std::any_of(hsqc.begin(), hsqc.end(), [&](const auto& row) {
            return row.c_shift.has_value() && std::abs(*row.c_shift - offset - shift) <= tolerance;
        });
        if (*kind) {
            ++counts.protonated;
            counts.missed += cross ? 0U : 1U;
            continue;
        }
        const bool crowded = std::any_of(carbon.begin(), carbon.end(), [&](const auto& other) {
            return &other != &peak && other.c_shift.has_value() &&
                   carries_hydrogens(one, other) == std::optional{true} &&
                   std::abs(*other.c_shift - shift) <= tolerance;
        });
        ++counts.quaternary;
        counts.picked_up += cross ? 1U : 0U;
        counts.crowded += crowded ? 1U : 0U;
        counts.both += cross && crowded ? 1U : 0U;
    }
}

RealismCounts bmrb_realism(double tolerance) {
    RealismCounts counts;
    for (const auto& one : arise::test::bmrb_cases()) {
        count_case(one, tolerance, counts);
    }
    return counts;
}

// The edited-HSQC class of protonated types: CH and CH3 share a sign, CH2 has the other;
// `flipped` swaps them, as a CH2 sign set the wrong way round would.
CarbonTypeSet edited_of(CarbonTypeSet truth, bool flipped) {
    using arise::nmr1d::CarbonType;
    const bool odd = truth.contains(CarbonType::CH) || truth.contains(CarbonType::CH3);
    const bool even = truth.contains(CarbonType::CH2);
    const bool as_odd = flipped ? even : odd;
    const bool as_even = flipped ? odd : even;
    CarbonTypeSet set;
    if (as_odd) {
        set = set | CarbonTypeSet{CarbonType::CH, CarbonType::CH3};
    }
    if (as_even) {
        set = set | CarbonTypeSet{CarbonType::CH2};
    }
    return set;
}

bool is_protonated(CarbonTypeSet set) {
    using arise::nmr1d::CarbonType;
    return set.contains(CarbonType::CH) || set.contains(CarbonType::CH2) ||
           set.contains(CarbonType::CH3);
}

// The record's peaks typed as a real edited HSQC would type them under the safe rule:
// a protonated carbon whose cross peak is `missed` is unknown; a quaternary carbon is unknown
// unless a protonated peak lies within `tolerance` of it, in which case it takes the nearest
// such peak's class (a neighbour's cross peak picked up).
std::vector<CarbonAssignment> realistic_hsqc_peaks(const Match& match, double tolerance,
                                                   const std::vector<bool>& missed, bool flipped) {
    auto peaks = match.peaks;
    for (std::size_t i = 0; i < peaks.size(); ++i) {
        const auto truth = match.peaks[i].possible;
        if (is_protonated(truth)) {
            peaks[i].possible = missed[i] ? CarbonTypeSet::all() : edited_of(truth, flipped);
            continue;
        }
        std::optional<std::size_t> nearest;
        for (std::size_t j = 0; j < peaks.size(); ++j) {
            const double gap =
                std::abs(match.peaks[j].shift.value() - match.peaks[i].shift.value());
            const bool closer =
                !nearest.has_value() ||
                gap < std::abs(match.peaks[*nearest].shift.value() - match.peaks[i].shift.value());
            if (j != i && is_protonated(match.peaks[j].possible) && gap <= tolerance && closer) {
                nearest = j;
            }
        }
        peaks[i].possible = nearest.has_value() ? edited_of(match.peaks[*nearest].possible, flipped)
                                                : CarbonTypeSet::all();
    }
    return peaks;
}

// Which protonated peaks of the record miss their cross peak, drawn at `rate` with a seed
// fixed by the record, so every run sees the same draws.
std::vector<bool> missed_cross_peaks(const Match& match, double rate) {
    std::mt19937 draws{static_cast<std::uint32_t>(match.record->id)};
    const auto below = static_cast<std::uint64_t>(rate * 4294967296.0);
    std::vector<bool> missed(match.peaks.size(), false);
    for (std::size_t i = 0; i < missed.size(); ++i) {
        missed[i] = is_protonated(match.peaks[i].possible) && draws() < below;
    }
    return missed;
}
#endif

// A report, not a check: on BMRB's real 13C and HSQC lists, aligned without assignments (the
// median gap from each HSQC peak to its nearest 13C peak), how often a protonated carbon has
// no HSQC peak within the tolerance, and how often a quaternary carbon has one (a neighbour's
// cross peak picked up), next to what crowding alone predicts (a protonated 13C peak within the
// tolerance). Run on demand with --gtest_filter='*HsqcRealismOnBmrb*'.
// Measured 2026-12-07 (3,928 protonated and 1,415 quaternary peaks): no cross peak for 25.8%,
// 13.3%, 6.5%, 2.2% of protonated peaks at 0.1, 0.2, 0.3, 0.5 ppm; a cross peak picked up by
// 0.9%, 1.6%, 2.3%, 3.3% of quaternary peaks, of which crowding alone accounts for 3/13,
// 16/23, 24/33, 40/47.
TEST(CarbonFitReference, DISABLED_HsqcRealismOnBmrb) {
#ifdef __EMSCRIPTEN__
    GTEST_SKIP() << "measured natively; far slower under wasm checks";
#else
    for (const double tolerance : {0.1, 0.2, 0.3, 0.5}) {
        const auto c = bmrb_realism(tolerance);
        std::cout << "[ hsqc realism ] tolerance " << tolerance << " ppm: protonated peaks "
                  << c.protonated << ", no cross peak " << c.missed << " ("
                  << share(c.missed, c.protonated) << "); quaternary peaks " << c.quaternary
                  << ", picking up a cross peak " << c.picked_up << " ("
                  << share(c.picked_up, c.quaternary) << "), crowded " << c.crowded << " ("
                  << share(c.crowded, c.quaternary) << "), both " << c.both << "\n";
        EXPECT_GT(c.quaternary, 500U);
    }
#endif
}

// A report, not a check: the fresh P2b benchmark ranked with edited-HSQC types under the safe
// rule but with real errors in: cross peaks missed at BMRB's measured rate (the same blind
// alignment), neighbours' cross peaks picked up by quaternary carbons where 13C peaks crowd, and
// the CH2 sign set the wrong way round; and with the sign chosen by ARISE itself (the sign whose
// best candidate scores better). Run on demand with --gtest_filter='*RealisticHsqc*' (about 8
// minutes in the release build). Measured 2026-12-07 over 894 records (median / 90th percentile
// / worst rank; first; top 10), next to perfect edited HSQC (2 / 26 / 1326; 408; 706) and no
// types (6 / 108 / 2376; 229; 517) from DISABLED_FreshBenchmarkRanksWithPredictedShifts:
//   - 0.1 ppm: sign right 3 / 43 / 479; 341; 647. Flipped 657 / 3536 / 10507; 5; 29. Chosen by
//     ARISE (right in 847): 3 / 72 / 6334; 328; 609.
//   - 0.3 ppm: sign right 2 / 36 / 1241; 392; 680. Flipped 747 / 3947 / 11644; 4; 23. Chosen by
//     ARISE (right in 855): 2 / 53 / 5599; 380; 647.
TEST(CarbonFitReference, DISABLED_FreshBenchmarkRanksWithRealisticHsqc) {
#ifdef __EMSCRIPTEN__
    GTEST_SKIP() << "measured natively over the full extract; far slower under wasm checks";
#else
    const std::array<Trained, 2> tables = {train_on(0), train_on(1)};
    std::map<std::string, std::vector<Candidate>, std::less<>> by_formula;
    for (const auto& [formula, section] : benchmark_sections()) {
        by_formula.emplace(formula, cleaned_candidates(section));
    }
    Skipped skipped;
    const auto records = benchmark_records(by_formula, tables, skipped);
    ASSERT_GT(records.size(), 500U);
    for (const double tolerance : {0.1, 0.3}) {
        const auto counts = bmrb_realism(tolerance);
        const double rate = share(counts.missed, counts.protonated);
        std::vector<std::size_t> right;
        std::vector<std::size_t> flipped;
        std::vector<std::size_t> chosen;
        std::size_t chose_right = 0;
        for (const auto& record : records) {
            const auto& match = record.match;
            const auto& table = tables[static_cast<std::size_t>(1 - (match.record->id % 2))].table;
            const auto missed = missed_cross_peaks(match, rate);
            const auto a = scored_ranks(realistic_hsqc_peaks(match, tolerance, missed, false),
                                        *record.candidates, *match.truth, table, {});
            const auto b = scored_ranks(realistic_hsqc_peaks(match, tolerance, missed, true),
                                        *record.candidates, *match.truth, table, {});
            right.push_back(a.by_tier_then_score);
            flipped.push_back(b.by_tier_then_score);
            const bool pick_right = a.best <= b.best;
            chose_right += pick_right ? 1U : 0U;
            chosen.push_back(pick_right ? a.by_tier_then_score : b.by_tier_then_score);
        }
        std::cout << "[ realistic hsqc ] tolerance " << tolerance << " ppm, missed rate " << rate
                  << ":\n  sign right: " << rank_summary(right)
                  << "\n  sign flipped: " << rank_summary(flipped)
                  << "\n  sign chosen by ARISE (right " << chose_right << " of " << records.size()
                  << "): " << rank_summary(chosen) << "\n";
    }
#endif
}

#ifndef __EMSCRIPTEN__
// A shift table written by `arise_self_train_shifts --write-table`, or none.
std::optional<arise::predict::ShiftTable> read_table(const std::string& path) {
    std::ifstream in(path, std::ios::binary);
    const std::string text{std::istreambuf_iterator<char>(in), std::istreambuf_iterator<char>()};
    std::vector<std::byte> bytes(text.size());
    std::transform(text.begin(), text.end(), bytes.begin(),
                   [](char c) { return static_cast<std::byte>(c); });
    auto table = arise::predict::ShiftTable::read(bytes);
    EXPECT_TRUE(table) << path << ": " << (table ? "" : table.error().message);
    return table ? std::optional{std::move(table).value()} : std::nullopt;
}

// How many records rank better, the same and worse in `after` than in `before`.
std::string paired_change(const std::vector<std::size_t>& before,
                          const std::vector<std::size_t>& after) {
    std::size_t better = 0;
    std::size_t worse = 0;
    for (std::size_t i = 0; i < before.size() && i < after.size(); ++i) {
        better += after[i] < before[i] ? 1U : 0U;
        worse += after[i] > before[i] ? 1U : 0U;
    }
    return std::to_string(better) + " better, " + std::to_string(before.size() - better - worse) +
           " same, " + std::to_string(worse) + " worse";
}

// The two-sided exact sign test's p for `better` against `worse` (ties already dropped): twice
// the binomial(n, 1/2) probability of a count no larger than the smaller one, at most 1.
double sign_test_p(std::size_t better, std::size_t worse) {
    const std::size_t n = better + worse;
    const std::size_t k = std::min(better, worse);
    double term = std::pow(0.5, static_cast<double>(n));
    double tail = 0;
    for (std::size_t i = 0; i <= k; ++i) {
        tail += term;
        term = term * static_cast<double>(n - i) / static_cast<double>(i + 1);
    }
    return std::min(1.0, 2.0 * tail);
}

// Case by case from `before` to `after` (lower is better), with the sign test's p.
template <typename Rank>
std::string paired_with_p(const std::vector<Rank>& before, const std::vector<Rank>& after) {
    std::size_t better = 0;
    std::size_t worse = 0;
    for (std::size_t i = 0; i < before.size() && i < after.size(); ++i) {
        better += after[i] < before[i] ? 1U : 0U;
        worse += after[i] > before[i] ? 1U : 0U;
    }
    std::ostringstream out;
    out << better << " better, " << before.size() - better - worse << " same, " << worse
        << " worse (sign test p = " << std::setprecision(2) << sign_test_p(better, worse) << ")";
    return out.str();
}
#endif

// A report, not a check (the engine-2 plan, P3, 2026-12-07): does filling the scoring
// tables' gaps from NMRexp self-training rank the fresh P2b benchmark better? The two
// gap-filled tables are built by the NMRexp workflow's labels and
//   arise_self_train_shifts --write-table <extract> <assigned_even.tsv> even <even.arst>
//   (and the same for odd);
// they leave out every label whose structure is in the half they score. Run on demand:
//   ARISE_FILLED_TABLES=<even.arst>:<odd.arst> <tests> --gtest_filter='*NmrexpFilledTables*'
// (skipped without the variable). Records, typings and ranks as
// DISABLED_FreshBenchmarkRanksWithPredictedShifts; each typing is printed with the base
// tables, then with the filled tables and the per-record change (about 14 minutes in the
// release build). Measured 2026-12-07 on the 894 records with the labels of NMRexp run
// 47758269096 (no label dropped: build_nmrexp.py already leaves out nmrshiftdb2 skeletons);
// tier then score, median / 90th percentile / worst rank; first; top 10; per record:
//   - full DEPT: base 1 / 8 / 262; 495; 826 -> filled 1 / 8 / 190; 516; 825
//     (206 better, 609 same, 79 worse);
//   - edited HSQC: base 2 / 26 / 1326; 408; 706 -> filled 2 / 22 / 920; 417; 721
//     (311 better, 484 same, 99 worse);
//   - no types: base 6 / 108 / 2376; 229; 517 -> filled 5 / 85 / 982; 237; 542
//     (459 better, 285 same, 150 worse).
// Each filled table is about 27.7 MB (16.3 MB gzip), inside the 40 MB download budget (the
// chemist raised it from 20 MB on 2026-12-07).
TEST(CarbonFitReference, DISABLED_FreshBenchmarkRanksWithNmrexpFilledTables) {
#ifdef __EMSCRIPTEN__
    GTEST_SKIP() << "measured natively over the full extract; far slower under wasm checks";
#else
    const char* paths = std::getenv("ARISE_FILLED_TABLES");  // NOLINT(concurrency-mt-unsafe)
    if (paths == nullptr) {
        GTEST_SKIP() << "set ARISE_FILLED_TABLES=<even.arst>:<odd.arst>";
    }
    const std::string both{paths};
    const auto colon = both.find(':');
    ASSERT_NE(colon, std::string::npos) << both;
    const auto even = read_table(both.substr(0, colon));
    const auto odd = read_table(both.substr(colon + 1));
    ASSERT_TRUE(even && odd);
    const std::array<Trained, 2> tables = {train_on(0), train_on(1)};
    std::map<std::string, std::vector<Candidate>, std::less<>> by_formula;
    for (const auto& [formula, section] : benchmark_sections()) {
        by_formula.emplace(formula, cleaned_candidates(section));
    }
    Skipped skipped;
    const auto records = benchmark_records(by_formula, tables, skipped);
    std::cout << "[ filled tables ] " << records.size() << " records scored\n";
    ASSERT_GT(records.size(), 500U);
    const std::array<const arise::predict::ShiftTable*, 2> base = {
        &tables[0].table,
        &tables[1].table,
    };
    const std::array<const arise::predict::ShiftTable*, 2> filled = {&*even, &*odd};
    const std::array<std::pair<const char*, Typing>, 3> typings = {
        std::pair{"full DEPT", Typing::Perfect},
        std::pair{"edited HSQC (no cross peak = unknown)", Typing::Edited},
        std::pair{"no types", Typing::None},
    };
    for (const auto& [label, typing] : typings) {
        const auto before = typing_ranks(records, typing, base).second;
        const auto after = typing_ranks(records, typing, filled).second;
        std::cout << "[ filled tables ] " << label
                  << ", tier then score:\n  base:   " << rank_summary(before)
                  << "\n  filled: " << rank_summary(after) << "\n  " << paired_change(before, after)
                  << "\n";
    }
#endif
}

// ---- P4 part C, ranking with 13C and HSQC together (docs/methods/p4_hsqc.md) ---------------

#ifndef __EMSCRIPTEN__
const std::vector<arise::tools::ShiftRecord>& proton_records() {
    static const std::string extract = arise::test::join_chunks(arise::test::kNmrshiftdb1hChunks);
    static const auto records = arise::tools::parse_shift_extract(extract);
    return records;
}

// The 13C and 1H tables one candidate is scored with.
struct ScoringTables {
    const arise::predict::ShiftTable* carbon = nullptr;
    const arise::predict::ShiftTable* proton = nullptr;
};

// What part C orders a candidate by, after its carbon-fit tier: its 13C score and its HSQC
// score without (B1) and with (B2) the fitted 13C offset.
struct PartCKey {
    int tier = 0;
    double carbon = 0;
    std::array<double, 2> hsqc{};
};

// A score's value, or `cap` (with a test failure) when it could not be computed.
template <typename Score>
double score_or_cap(const arise::core::Result<Score>& result, double cap) {
    if (!result) {
        ADD_FAILURE() << result.error().message;
        return cap;
    }
    return result.value().score;
}

PartCKey part_c_key(const arise::chem::Molecule& molecule,
                    const std::vector<CarbonAssignment>& carbon,
                    const std::vector<arise::io::CorrelationPeak>& hsqc,
                    const ScoringTables& tables) {
    const double cap = arise::predict::ScoreOptions{}.cap;
    PartCKey key{.tier = 0, .carbon = cap, .hsqc = {cap, cap}};
    const arise::chem::Perception perception{molecule};
    const auto fit = arise::filter::check_carbon_fit(molecule, perception, carbon);
    if (!fit) {
        ADD_FAILURE() << fit.error().message;
        return key;
    }
    key.tier = static_cast<int>(fit.value().verdict.tier);
    const auto& classes = fit.value().most_classes;
    key.carbon = score_or_cap(
        arise::predict::score_carbons(molecule, perception, classes, carbon, *tables.carbon), cap);
    for (std::size_t variant = 0; variant < 2; ++variant) {
        arise::predict::HsqcScoreOptions options;
        options.fit_carbon_offset = variant == 1;
        key.hsqc[variant] =
            score_or_cap(arise::predict::score_hsqc(molecule, perception, classes, hsqc,
                                                    *tables.carbon, *tables.proton, options),
                         cap);
    }
    return key;
}

// One way of ordering candidates after their tier: carbon_weight x the 13C score plus
// hsqc_weight x the HSQC score of `variant` (0 = B1, 1 = B2).
struct Ordering {
    std::string name;
    double carbon_weight = 0;
    double hsqc_weight = 0;
    std::size_t variant = 0;
};

double ordering_score(const PartCKey& key, const Ordering& ordering) {
    return (ordering.carbon_weight * key.carbon) +
           (ordering.hsqc_weight * key.hsqc[ordering.variant]);
}

// The rank of the true structure: its candidates are `truth` (indices into `keys`); the one
// ordered last stands for it. Every other candidate ordered before it counts ahead of it, and
// each one tied with it (the truth's other copies included) counts a whole place, or half a
// place when `mid` (a mid-rank).
double part_c_rank(const std::vector<PartCKey>& keys, const std::vector<std::size_t>& truth,
                   const Ordering& ordering, bool mid) {
    const auto key_of = [&](std::size_t i) {
        return std::pair{keys[i].tier, ordering_score(keys[i], ordering)};
    };
    std::size_t mine = truth.front();
    for (const auto i : truth) {
        mine = key_of(i) > key_of(mine) ? i : mine;
    }
    const auto me = key_of(mine);
    double rank = 1;
    for (std::size_t i = 0; i < keys.size(); ++i) {
        if (i == mine) {
            continue;
        }
        const auto other = key_of(i);
        if (other < me) {
            rank += 1;
        } else if (other == me) {
            rank += mid ? 0.5 : 1.0;
        }
    }
    return rank;
}

// The worst-case rank: every candidate ordered no later than the truth counts ahead of it.
std::size_t worst_case_rank(const std::vector<PartCKey>& keys,
                            const std::vector<std::size_t>& truth, const Ordering& ordering) {
    return static_cast<std::size_t>(part_c_rank(keys, truth, ordering, false));
}

// The mid-rank, used by the re-analysis of C-H2 (docs/methods/p4_hsqc.md, Changes).
double mid_rank(const std::vector<PartCKey>& keys, const std::vector<std::size_t>& truth,
                const Ordering& ordering) {
    return part_c_rank(keys, truth, ordering, true);
}

// Part C's orderings: the tier alone, 13C alone, the HSQC alone (B1, B2), and 13C plus
// w x HSQC for w of 0.5, 1 and 2 (B1, B2). The last six are the choices tuned.
std::vector<Ordering> part_c_orderings() {
    std::vector<Ordering> orderings = {
        {.name = "carbon-fit tier alone", .carbon_weight = 0, .hsqc_weight = 0, .variant = 0},
        {.name = "13C alone", .carbon_weight = 1, .hsqc_weight = 0, .variant = 0},
        {.name = "HSQC alone, B1", .carbon_weight = 0, .hsqc_weight = 1, .variant = 0},
        {.name = "HSQC alone, B2", .carbon_weight = 0, .hsqc_weight = 1, .variant = 1},
    };
    const std::array<std::pair<double, const char*>, 3> weights = {
        std::pair{0.5, "0.5"},
        std::pair{1.0, "1"},
        std::pair{2.0, "2"},
    };
    for (const auto& [w, label] : weights) {
        for (std::size_t variant = 0; variant < 2; ++variant) {
            std::string name = "13C + ";
            name.append(label).append(" x HSQC, ").append(variant == 0 ? "B1" : "B2");
            orderings.push_back({
                .name = std::move(name),
                .carbon_weight = 1,
                .hsqc_weight = w,
                .variant = variant,
            });
        }
    }
    return orderings;
}
constexpr std::size_t kTierAlone = 0;
constexpr std::size_t kCarbonAlone = 1;
constexpr std::size_t kHsqcAlone = 2;  // + variant
constexpr std::size_t kFirstCombined = 4;

// A BMRB case ready to rank: its structure, formula, 13C peaks (every type possible) and
// HSQC cross peaks, and whether it is in the tuning half (an odd entry number).
struct HsqcCase {
    std::string id;
    bool tuning = false;
    std::string formula;
    arise::chem::Molecule molecule;
    std::map<std::string, int> composition;
    std::vector<std::uint64_t> structure;
    std::vector<CarbonAssignment> carbon;
    std::vector<arise::io::CorrelationPeak> hsqc;
};

// BMRB cases that could not be ranked, by reason.
struct CaseSkips {
    std::size_t no_carbon_list = 0;
    std::size_t no_hsqc_list = 0;
    std::size_t unreadable = 0;
    std::size_t no_snapshot = 0;
    std::size_t truth_missing = 0;
    std::size_t several_truths = 0;  // ranked, but with more than one true candidate
};

std::optional<std::string> hill_formula(const std::map<std::string, int>& counts) {
    std::string text;
    for (const auto& [element, count] : counts) {
        if (count > 0) {
            text += element + std::to_string(count);
        }
    }
    const auto formula = arise::core::Formula::parse(text);
    return formula ? std::optional{formula.value().hill()} : std::nullopt;
}

// The BMRB structure as ARISE reads it, if every atom has the entry's hydrogen count.
std::optional<arise::chem::Molecule> bmrb_molecule(const arise::test::BmrbCase& one) {
    auto molecule = arise::chem::parse_smiles(one.smiles);
    if (!molecule || molecule.value().atoms().size() != one.hydrogens.size()) {
        return std::nullopt;
    }
    for (std::size_t atom = 0; atom < one.hydrogens.size(); ++atom) {
        if (molecule.value().hydrogen_count(atom) != one.hydrogens[atom]) {
            return std::nullopt;
        }
    }
    return std::move(molecule).value();
}

long long entry_number(std::string_view entry) {
    long long number = 0;
    for (const char c : entry) {
        if (c >= '0' && c <= '9') {
            number = (number * 10) + (c - '0');
        }
    }
    return number;
}

std::vector<CarbonAssignment> untyped_carbon_peaks(const arise::test::BmrbCase& one) {
    std::vector<CarbonAssignment> peaks;
    for (const auto& peak : one.list("13C")) {
        if (peak.c_shift) {
            peaks.push_back(
                {.shift = arise::core::Ppm{*peak.c_shift}, .possible = CarbonTypeSet::all()});
        }
    }
    return peaks;
}

// The cross peaks of the case's 2D list `name` ("HSQC" or "HMBC") with both coordinates.
std::vector<arise::io::CorrelationPeak> listed_cross_peaks(const arise::test::BmrbCase& one,
                                                           std::string_view name = "HSQC") {
    std::vector<arise::io::CorrelationPeak> peaks;
    for (const auto& peak : one.list(name)) {
        if (peak.h_shift && peak.c_shift) {
            peaks.push_back({
                .proton = arise::core::Ppm{*peak.h_shift},
                .carbon = arise::core::Ppm{*peak.c_shift},
                .intensity = std::nullopt,
            });
        }
    }
    return peaks;
}

// The case ready to rank, or none (counted in `skips`) when it cannot be.
std::optional<HsqcCase> hsqc_case(const arise::test::BmrbCase& one,
                                  const std::set<std::string, std::less<>>& formulas,
                                  CaseSkips& skips) {
    auto carbon = untyped_carbon_peaks(one);
    auto hsqc = listed_cross_peaks(one);
    if (carbon.empty()) {
        ++skips.no_carbon_list;
        return std::nullopt;
    }
    if (hsqc.empty()) {
        ++skips.no_hsqc_list;
        return std::nullopt;
    }
    auto molecule = bmrb_molecule(one);
    if (!molecule) {
        ++skips.unreadable;
        return std::nullopt;
    }
    auto counts = composition(*molecule);
    const auto formula = hill_formula(counts);
    if (!formula || !formulas.contains(*formula)) {
        ++skips.no_snapshot;
        return std::nullopt;
    }
    auto structure = structure_of(*molecule);
    return HsqcCase{
        .id = one.id(),
        .tuning = entry_number(one.entry) % 2 == 1,
        .formula = *formula,
        .molecule = std::move(*molecule),
        .composition = std::move(counts),
        .structure = std::move(structure),
        .carbon = std::move(carbon),
        .hsqc = std::move(hsqc),
    };
}

std::string read_text_file(const std::string& path) {
    std::ifstream in(path, std::ios::binary);
    return {std::istreambuf_iterator<char>(in), std::istreambuf_iterator<char>()};
}

// The formulas of the snapshot release's manifest, unpacked by the part C workflow into
// `dir` (pubchem-snapshots-manifest.tsv, and csv/<formula>.csv per formula).
std::set<std::string, std::less<>> snapshot_formulas(const std::string& dir) {
    std::set<std::string, std::less<>> formulas;
    const auto text = read_text_file(dir + "/pubchem-snapshots-manifest.tsv");
    for (const auto line : split(text, '\n')) {
        if (!line.empty() && line.front() != '#') {
            formulas.emplace(line.substr(0, line.find('\t')));
        }
    }
    return formulas;
}

// One ranked case: its worst-case ranks under every part C ordering, and the mid-ranks of the
// C-H2 re-analysis (the tier alone, the HSQC alone with B1, with B2).
struct CaseRanks {
    std::string id;
    bool tuning = false;
    std::string formula;
    std::size_t candidates = 0;
    std::vector<std::size_t> ranks;
    std::array<double, 3> mid{};
};

// Ranks `one` among `candidates` (with their structures) under every ordering, or none when
// no candidate has its structure.
std::optional<CaseRanks> rank_case(const HsqcCase& one, const std::vector<Candidate>& candidates,
                                   const std::vector<std::vector<std::uint64_t>>& structures,
                                   const ScoringTables& tables,
                                   const std::vector<Ordering>& orderings, CaseSkips& skips) {
    std::vector<PartCKey> keys;
    std::vector<std::size_t> truth;
    for (std::size_t i = 0; i < candidates.size(); ++i) {
        if (candidates[i].composition != one.composition) {
            continue;
        }
        if (structures[i] == one.structure) {
            truth.push_back(keys.size());
        }
        keys.push_back(part_c_key(candidates[i].molecule, one.carbon, one.hsqc, tables));
    }
    if (truth.empty()) {
        ++skips.truth_missing;
        return std::nullopt;
    }
    skips.several_truths += truth.size() > 1 ? 1U : 0U;
    CaseRanks ranked{
        .id = one.id,
        .tuning = one.tuning,
        .formula = one.formula,
        .candidates = keys.size(),
        .ranks = {},
        .mid = {},
    };
    for (const auto& ordering : orderings) {
        ranked.ranks.push_back(worst_case_rank(keys, truth, ordering));
    }
    ranked.mid = {
        mid_rank(keys, truth, orderings[kTierAlone]),
        mid_rank(keys, truth, orderings[kHsqcAlone]),
        mid_rank(keys, truth, orderings[kHsqcAlone + 1]),
    };
    return ranked;
}

// The median rank and the number ranked first, as rank_summary computes them.
std::pair<std::size_t, std::size_t> median_and_first(std::vector<std::size_t> ranks) {
    std::sort(ranks.begin(), ranks.end());
    return {ranks[ranks.size() / 2],
            static_cast<std::size_t>(std::count(ranks.begin(), ranks.end(), std::size_t{1}))};
}

template <typename Case>
std::vector<std::size_t> ranks_under(const std::vector<Case>& cases, bool tuning,
                                     std::size_t ordering) {
    std::vector<std::size_t> ranks;
    for (const auto& one : cases) {
        if (one.tuning == tuning) {
            ranks.push_back(one.ranks[ordering]);
        }
    }
    return ranks;
}

// The combined ordering the tuning half chooses (the method's rule): the lowest median rank,
// then more ranked first, then B1 before B2, then the smaller w (the order they are listed).
std::size_t chosen_ordering(const std::vector<CaseRanks>& cases,
                            const std::vector<Ordering>& orderings) {
    std::size_t best = kFirstCombined;
    std::tuple<std::size_t, long long, std::size_t> best_key{};
    for (std::size_t i = kFirstCombined; i < orderings.size(); ++i) {
        const auto [median, first] = median_and_first(ranks_under(cases, true, i));
        const std::tuple<std::size_t, long long, std::size_t> key{
            median, -static_cast<long long>(first), orderings[i].variant};
        if (i == kFirstCombined || key < best_key) {
            best = i;
            best_key = key;
        }
    }
    return best;
}

// Ranks every case with a snapshot, formula by formula, reading each answer once.
std::vector<CaseRanks> rank_bmrb_cases(const std::vector<HsqcCase>& cases, const std::string& dir,
                                       const ScoringTables& tables,
                                       const std::vector<Ordering>& orderings,
                                       std::size_t formula_limit, CaseSkips& skips) {
    std::map<std::string, std::vector<const HsqcCase*>, std::less<>> by_formula;
    for (const auto& one : cases) {
        by_formula[one.formula].push_back(&one);
    }
    std::vector<CaseRanks> ranked;
    std::size_t done = 0;
    for (const auto& [formula, mine] : by_formula) {
        if (formula_limit > 0 && done++ >= formula_limit) {
            break;
        }
        std::string path = dir;
        path.append("/csv/").append(formula).append(".csv");
        const auto csv = read_text_file(path);
        EXPECT_FALSE(csv.empty()) << "no snapshot answer for " << formula;
        const auto candidates = imported_candidates(csv);
        std::vector<std::vector<std::uint64_t>> structures;
        structures.reserve(candidates.size());
        for (const auto& candidate : candidates) {
            structures.push_back(structure_of(candidate.molecule));
        }
        for (const auto* one : mine) {
            auto ranks = rank_case(*one, candidates, structures, tables, orderings, skips);
            if (ranks) {
                ranked.push_back(std::move(*ranks));
            }
        }
    }
    return ranked;
}

// Every BMRB structure, so the BMRB tables can leave them out.
Structures bmrb_structures(const std::vector<arise::test::BmrbCase>& all) {
    Structures structures;
    for (const auto& one : all) {
        const auto molecule = bmrb_molecule(one);
        if (molecule) {
            structures.insert(structure_of(*molecule));
        }
    }
    return structures;
}

void write_case_ranks(const std::vector<CaseRanks>& cases, const std::vector<Ordering>& orderings,
                      const std::string& path, std::string_view part) {
    std::ofstream out(path);
    out << "# P4 " << part
        << ", the true structure's worst-case rank per BMRB case and ordering "
           "(docs/methods/p4_hsqc.md).\ncase\thalf\tformula\tcandidates";
    for (const auto& ordering : orderings) {
        out << '\t' << ordering.name;
    }
    out << "\tmid-rank: carbon-fit tier alone\tmid-rank: HSQC alone, B1\tmid-rank: HSQC alone, "
           "B2\n";
    for (const auto& one : cases) {
        out << one.id << '\t' << (one.tuning ? "tuning" : "held-out") << '\t' << one.formula << '\t'
            << one.candidates;
        for (const auto rank : one.ranks) {
            out << '\t' << rank;
        }
        for (const auto rank : one.mid) {
            out << '\t' << rank;
        }
        out << '\n';
    }
    EXPECT_TRUE(out.good()) << path;
}

// The held-out (or tuning) cases' mid-ranks: 0 the tier alone, 1 the HSQC alone with B1, 2 B2.
std::vector<double> mid_ranks_of(const std::vector<CaseRanks>& cases, bool tuning,
                                 std::size_t which) {
    std::vector<double> ranks;
    for (const auto& one : cases) {
        if (one.tuning == tuning) {
            ranks.push_back(one.mid[which]);
        }
    }
    return ranks;
}

void print_bmrb_results(const std::vector<CaseRanks>& ranked,
                        const std::vector<Ordering>& orderings, std::size_t chosen,
                        std::string_view part) {
    std::cout << "[ " << part << " ] tuning half (odd entries):\n";
    for (std::size_t i = 0; i < orderings.size(); ++i) {
        std::cout << "  " << orderings[i].name << ": " << rank_summary(ranks_under(ranked, true, i))
                  << "\n";
    }
    const std::size_t hsqc_alone = kHsqcAlone + orderings[chosen].variant;
    std::cout << "[ " << part << " ] chosen on the tuning half: " << orderings[chosen].name
              << "\n[ " << part << " ] held-out half (even entries):\n";
    for (const auto i : {kTierAlone, kCarbonAlone, hsqc_alone, chosen}) {
        std::cout << "  " << orderings[i].name << ": "
                  << rank_summary(ranks_under(ranked, false, i)) << "\n";
    }
    std::cout << "  C-H1, 13C alone -> " << orderings[chosen].name << ": "
              << paired_change(ranks_under(ranked, false, kCarbonAlone),
                               ranks_under(ranked, false, chosen))
              << "\n  C-H2, tier alone -> " << orderings[hsqc_alone].name << ": "
              << paired_change(ranks_under(ranked, false, kTierAlone),
                               ranks_under(ranked, false, hsqc_alone))
              << "\n  C-H2 re-analysis, after the results were seen (mid-ranks), tier alone -> "
              << orderings[hsqc_alone].name << ": "
              << paired_with_p(mid_ranks_of(ranked, false, 0),
                               mid_ranks_of(ranked, false, 1 + orderings[chosen].variant))
              << "\n";
}

// ---- Part C's secondary set: P2b with an HSQC rebuilt from assignments ----------------------

// One cross peak per distinct (1H, 13C) pair of the record's carbons with hydrogens, or none
// when one of them has no 1H shift in `proton`.
std::optional<std::vector<arise::io::CorrelationPeak>> rebuilt_hsqc(
    const arise::chem::Molecule& molecule, const arise::tools::ShiftRecord& carbon,
    const arise::tools::ShiftRecord& proton) {
    std::set<std::pair<double, double>> pairs;
    for (std::size_t atom = 0; atom < molecule.atoms().size(); ++atom) {
        if (molecule.atoms()[atom].element != arise::chem::Element::C ||
            molecule.hydrogen_count(atom) == 0) {
            continue;
        }
        const auto h = proton.shifts[atom];
        const auto c = carbon.shifts[atom];
        if (!h || !c) {
            return std::nullopt;
        }
        pairs.emplace(*h, *c);
    }
    std::vector<arise::io::CorrelationPeak> peaks;
    peaks.reserve(pairs.size());
    for (const auto& [h, c] : pairs) {
        peaks.push_back({
            .proton = arise::core::Ppm{h},
            .carbon = arise::core::Ppm{c},
            .intensity = std::nullopt,
        });
    }
    return peaks;
}

// Secondary records that could not be ranked, by reason.
struct SecondarySkips {
    std::size_t no_proton_record = 0;
    std::size_t partly_assigned = 0;
    std::size_t seen_in_training = 0;
};

// One secondary record's worst-case ranks under the orderings given, and the C-H2
// re-analysis's mid-ranks under the first (the tier alone) and third (the HSQC alone).
struct SecondaryRanks {
    std::vector<std::size_t> worst;
    std::array<double, 2> mid{};
};

// The true structure's ranks in one P2b record under the given orderings, or none (counted).
std::optional<SecondaryRanks> rank_secondary(
    const BenchmarkRecord& record,
    const std::map<long long, const arise::tools::ShiftRecord*>& protons,
    const std::array<Trained, 2>& carbon_tables, const std::array<Trained, 2>& proton_tables,
    const std::vector<Ordering>& orderings, SecondarySkips& skips) {
    const auto& match = record.match;
    const auto found = protons.find(match.record->id);
    if (found == protons.end() || found->second->smiles != match.record->smiles) {
        ++skips.no_proton_record;
        return std::nullopt;
    }
    const auto hsqc = rebuilt_hsqc(match.molecule, *match.record, *found->second);
    if (!hsqc || hsqc->empty()) {
        ++skips.partly_assigned;
        return std::nullopt;
    }
    const auto half = static_cast<std::size_t>(1 - (match.record->id % 2));
    if (proton_tables[half].structures.contains(structure_of(match.molecule))) {
        ++skips.seen_in_training;
        return std::nullopt;
    }
    const ScoringTables tables{
        .carbon = &carbon_tables[half].table,
        .proton = &proton_tables[half].table,
    };
    const auto peaks = without_dept(match.peaks);
    std::vector<PartCKey> keys;
    std::vector<std::size_t> truth;
    for (const auto& candidate : *record.candidates) {
        if (candidate.composition != match.truth->composition) {
            continue;
        }
        if (candidate.smiles == match.truth->smiles) {
            truth.push_back(keys.size());
        }
        keys.push_back(part_c_key(candidate.molecule, peaks, *hsqc, tables));
    }
    EXPECT_FALSE(truth.empty()) << match.truth->smiles;
    if (truth.empty()) {
        return std::nullopt;
    }
    SecondaryRanks ranks;
    ranks.worst.reserve(orderings.size());
    for (const auto& ordering : orderings) {
        ranks.worst.push_back(worst_case_rank(keys, truth, ordering));
    }
    ranks.mid = {mid_rank(keys, truth, orderings[0]), mid_rank(keys, truth, orderings[2])};
    return ranks;
}

// Ranks the secondary set with the chosen ordering; prints counts only when `dry`.
void run_secondary(const std::vector<Ordering>& orderings, std::size_t chosen, bool dry) {
    const std::array<Trained, 2> carbon_tables = {train_on(0), train_on(1)};
    std::size_t unused = 0;
    const std::array<Trained, 2> proton_tables = {
        train_from(proton_records(), 0, {}, unused),
        train_from(proton_records(), 1, {}, unused),
    };
    std::map<std::string, std::vector<Candidate>, std::less<>> by_formula;
    for (const auto& [formula, section] : benchmark_sections()) {
        by_formula.emplace(formula, cleaned_candidates(section));
    }
    Skipped skipped;
    const auto records = benchmark_records(by_formula, carbon_tables, skipped);
    std::map<long long, const arise::tools::ShiftRecord*> protons;
    for (const auto& record : proton_records()) {
        protons.emplace(record.id, &record);
    }
    const std::size_t hsqc_alone = kHsqcAlone + orderings[chosen].variant;
    const std::vector<Ordering> used = {
        orderings[kTierAlone],
        orderings[kCarbonAlone],
        orderings[hsqc_alone],
        orderings[chosen],
    };
    SecondarySkips skips;
    std::array<std::vector<std::size_t>, 4> ranks;
    std::array<std::vector<double>, 2> mid;
    for (const auto& record : records) {
        const auto mine =
            rank_secondary(record, protons, carbon_tables, proton_tables, used, skips);
        for (std::size_t i = 0; mine && i < ranks.size(); ++i) {
            ranks[i].push_back(mine->worst[i]);
        }
        for (std::size_t i = 0; mine && i < mid.size(); ++i) {
            mid[i].push_back(mine->mid[i]);
        }
    }
    std::cout << "[ part C, P2b rebuilt HSQC ] " << ranks[0].size() << " of " << records.size()
              << " P2b records ranked; not ranked: " << skips.no_proton_record << " no 1H record, "
              << skips.partly_assigned << " a carbon with hydrogens without a 1H shift, "
              << skips.seen_in_training << " structure in the 1H table's training half\n";
    ASSERT_FALSE(ranks[0].empty());
    if (dry) {
        return;
    }
    for (std::size_t i = 0; i < used.size(); ++i) {
        std::cout << "  " << used[i].name << ": " << rank_summary(ranks[i]) << "\n";
    }
    std::cout << "  13C alone -> " << used[3].name << ": " << paired_change(ranks[1], ranks[3])
              << "\n  tier alone -> " << used[2].name << ": " << paired_change(ranks[0], ranks[2])
              << "\n  re-analysis, after the results were seen (mid-ranks), tier alone -> "
              << used[2].name << ": " << paired_with_p(mid[0], mid[1]) << "\n";
}

std::size_t env_count(const char* name) {
    const char* text = std::getenv(name);  // NOLINT(concurrency-mt-unsafe)
    return text == nullptr ? 0 : static_cast<std::size_t>(std::strtoull(text, nullptr, 10));
}
#endif

// The rank part C reports is the worst case: a candidate ordered the same as the truth counts
// ahead of it, and of several true candidates the one ordered last stands for the truth.
TEST(CarbonFitReference, PartCRanksTheTruthWorstCaseAmongTies) {
#ifdef __EMSCRIPTEN__
    GTEST_SKIP() << "the part C report runs natively";
#else
    const std::vector<PartCKey> keys = {
        {.tier = 0, .carbon = 1.0, .hsqc = {4.0, 0.5}},
        {.tier = 0, .carbon = 2.0, .hsqc = {1.0, 3.0}},
        {.tier = 0, .carbon = 2.0, .hsqc = {2.0, 3.0}},
        {.tier = 1, .carbon = 0.5, .hsqc = {0.0, 0.0}},
    };
    const auto orderings = part_c_orderings();
    EXPECT_EQ(worst_case_rank(keys, {1}, orderings[kCarbonAlone]), 3U);
    EXPECT_EQ(worst_case_rank(keys, {0}, orderings[kCarbonAlone]), 1U);
    EXPECT_EQ(worst_case_rank(keys, {3}, orderings[kCarbonAlone]), 4U);  // tier comes first
    EXPECT_EQ(worst_case_rank(keys, {0}, orderings[kTierAlone]), 3U);
    EXPECT_EQ(worst_case_rank(keys, {0, 1}, orderings[kCarbonAlone]), 3U);
    EXPECT_EQ(worst_case_rank(keys, {1}, orderings[kHsqcAlone]), 1U);      // B1
    EXPECT_EQ(worst_case_rank(keys, {0}, orderings[kHsqcAlone + 1]), 1U);  // B2
    // 13C + 2 x HSQC, B1: 9.0, 4.0, 6.0 for the tier-0 candidates.
    EXPECT_EQ(orderings[kFirstCombined + 4].name, "13C + 2 x HSQC, B1");
    EXPECT_EQ(worst_case_rank(keys, {2}, orderings[kFirstCombined + 4]), 2U);
#endif
}

// The re-analysis of C-H2 (docs/methods/p4_hsqc.md, Changes, made after the results were
// seen) uses mid-ranks: candidates tied with the truth share the middle place, counting half.
TEST(CarbonFitReference, PartCMidRanksShareTiedPlaces) {
#ifdef __EMSCRIPTEN__
    GTEST_SKIP() << "the part C report runs natively";
#else
    const std::vector<PartCKey> keys = {
        {.tier = 0, .carbon = 1.0, .hsqc = {4.0, 0.5}},
        {.tier = 0, .carbon = 2.0, .hsqc = {1.0, 3.0}},
        {.tier = 0, .carbon = 2.0, .hsqc = {2.0, 3.0}},
        {.tier = 1, .carbon = 0.5, .hsqc = {0.0, 0.0}},
    };
    const auto orderings = part_c_orderings();
    EXPECT_EQ(mid_rank(keys, {0}, orderings[kTierAlone]), 2.0);
    EXPECT_EQ(mid_rank(keys, {3}, orderings[kTierAlone]), 4.0);
    EXPECT_EQ(mid_rank(keys, {1}, orderings[kHsqcAlone + 1]), 2.5);  // B2: 0.5, 3, 3
    EXPECT_EQ(mid_rank(keys, {1}, orderings[kCarbonAlone]), 2.5);
    EXPECT_EQ(mid_rank(keys, {0}, orderings[kCarbonAlone]), 1.0);
    EXPECT_EQ(mid_rank(keys, {1, 2}, orderings[kCarbonAlone]), 2.5);
    // Worst-case ranks are unchanged: a tie counts a whole place.
    EXPECT_EQ(worst_case_rank(keys, {1}, orderings[kHsqcAlone + 1]), 3U);
#endif
}

// The tuning half chooses by median rank, then more ranked first, then B1 before B2, then the
// smaller w; held-out cases never count.
TEST(CarbonFitReference, PartCChoosesByMedianThenFirstThenB1ThenSmallerW) {
#ifdef __EMSCRIPTEN__
    GTEST_SKIP() << "the part C report runs natively";
#else
    const auto orderings = part_c_orderings();
    ASSERT_EQ(orderings.size(), kFirstCombined + 6);
    // Ranks per case under each ordering; the combined ones are 0.5 B1, 0.5 B2, 1 B1, 1 B2,
    // 2 B1, 2 B2.
    const auto cases_with = [&](const std::vector<std::vector<std::size_t>>& combined) {
        std::vector<CaseRanks> cases;
        for (std::size_t c = 0; c < 3; ++c) {
            CaseRanks one{
                .id = std::to_string(c),
                .tuning = true,
                .formula = "",
                .candidates = 10,
                .ranks = std::vector<std::size_t>(kFirstCombined, 9),
                .mid = {},
            };
            for (const auto& ranks : combined) {
                one.ranks.push_back(ranks[c]);
            }
            cases.push_back(std::move(one));
        }
        CaseRanks held{
            .id = "held",
            .tuning = false,
            .formula = "",
            .candidates = 10,
            .ranks = std::vector<std::size_t>(kFirstCombined + 6, 1),
            .mid = {},
        };
        held.ranks[kFirstCombined] = 100;
        cases.push_back(std::move(held));
        return cases;
    };
    // The lowest median wins.
    EXPECT_EQ(chosen_ordering(
                  cases_with({{5, 5, 5}, {5, 5, 5}, {5, 5, 5}, {3, 4, 9}, {5, 5, 5}, {5, 5, 5}}),
                  orderings),
              kFirstCombined + 3);
    // Same median: more ranked first wins.
    EXPECT_EQ(chosen_ordering(
                  cases_with({{2, 2, 2}, {5, 5, 5}, {5, 5, 5}, {5, 5, 5}, {1, 2, 9}, {5, 5, 5}}),
                  orderings),
              kFirstCombined + 4);
    // Same median and first: B1 before B2, even with a larger w.
    EXPECT_EQ(chosen_ordering(
                  cases_with({{5, 5, 5}, {1, 2, 3}, {5, 5, 5}, {5, 5, 5}, {1, 2, 3}, {5, 5, 5}}),
                  orderings),
              kFirstCombined + 4);
    // All the same: the smaller w (B1).
    EXPECT_EQ(chosen_ordering(
                  cases_with({{2, 2, 2}, {2, 2, 2}, {2, 2, 2}, {2, 2, 2}, {2, 2, 2}, {2, 2, 2}}),
                  orderings),
              kFirstCombined);
#endif
}

// A report, not a check (P4 part C, docs/methods/p4_hsqc.md, every detail fixed before any
// result): the true structure's worst-case rank among its formula's PubChem candidates, ordered
// by the carbon-fit tier, then 13C alone, the HSQC alone, or 13C plus w x HSQC.
// - Primary: BMRB cases with a 13C list, an HSQC list and a formula in the snapshot release
//   pubchem-snapshots-2026-12-10. Tables leave out every BMRB structure. Odd entries choose w
//   and B1 or B2; even entries are scored once with that choice.
// - Secondary: P2b records with an HSQC rebuilt from their assigned 1H and 13C shifts, two-fold.
// Needs the unpacked release: ARISE_SNAPSHOT_DIR=<dir> (see .github/workflows/p4-hsqc-ranking.yml),
// skipped without it. ARISE_PART_C_OUT=<file> also writes every case's ranks.
// ARISE_PART_C_DRY_FORMULAS=<n> ranks the first n BMRB formulas only, and prints counts but
// no ranks for both sets (to check the run without seeing results).
#ifndef __EMSCRIPTEN__  // the part C helpers it uses are native-only
// The NMRexp labels the shipped 13C table is filled from (data/nmrexp_13c_labels.tar.gz,
// unpacked by CMake), as extract records. The records view the file's text, so the text is kept
// for the whole run, as in extract_records().
const std::vector<arise::tools::ShiftRecord>& nmrexp_label_records() {
    static const std::string text = read_text_file(std::string{arise::test::kNmrexpLabelsPath});
    static const auto records = arise::tools::parse_shift_extract(text);
    return records;
}

// The BMRB ranking of part C (`part` names it in the output) with `carbon` as the 13C table,
// the 1H table trained on every 1H extract record without a BMRB structure, and the snapshot
// release unpacked in ARISE_SNAPSHOT_DIR. `table_note` says how the 13C table was built; the
// secondary set is run only when `secondary`.
void bmrb_ranking_report(std::string_view part, const arise::predict::ShiftTable& carbon,
                         const std::string& table_note, bool secondary) {
    const char* dir_text = std::getenv("ARISE_SNAPSHOT_DIR");  // NOLINT(concurrency-mt-unsafe)
    if (dir_text == nullptr) {
        GTEST_SKIP() << "set ARISE_SNAPSHOT_DIR to the unpacked snapshot release";
    }
    const std::string dir{dir_text};
    const auto formulas = snapshot_formulas(dir);
    ASSERT_FALSE(formulas.empty()) << "no manifest in " << dir;
    const auto& all = arise::test::bmrb_cases();
    std::size_t proton_left_out = 0;
    const auto proton =
        train_from(proton_records(), std::nullopt, bmrb_structures(all), proton_left_out);
    CaseSkips skips;
    std::vector<HsqcCase> cases;
    for (const auto& one : all) {
        auto ready = hsqc_case(one, formulas, skips);
        if (ready) {
            cases.push_back(std::move(*ready));
        }
    }
    const auto orderings = part_c_orderings();
    const std::size_t dry = env_count("ARISE_PART_C_DRY_FORMULAS");
    const auto ranked = rank_bmrb_cases(cases, dir, {.carbon = &carbon, .proton = &proton.table},
                                        orderings, dry, skips);
    const auto tuning = static_cast<std::size_t>(
        std::count_if(ranked.begin(), ranked.end(), [](const CaseRanks& c) { return c.tuning; }));
    std::cout << "[ " << part << " ] " << all.size() << " BMRB cases; " << table_note
              << "; the 1H table leaves out " << proton_left_out
              << " 1H extract records with a BMRB structure\n[ " << part << " ] ranked "
              << ranked.size() << " (" << tuning << " tuning, " << ranked.size() - tuning
              << " held out); not ranked: " << skips.no_carbon_list << " no 13C list, "
              << skips.no_hsqc_list << " no HSQC list, " << skips.unreadable
              << " structure not read as BMRB gives it, " << skips.no_snapshot
              << " formula without a snapshot, " << skips.truth_missing
              << " true structure not among the cleaned candidates; " << skips.several_truths
              << " ranked with several true candidates\n";
    if (dry > 0) {
        if (secondary) {
            run_secondary(orderings, kFirstCombined, true);
        }
        return;
    }
    ASSERT_GT(tuning, 0U);
    ASSERT_GT(ranked.size(), tuning);
    if (const char* out = std::getenv("ARISE_PART_C_OUT")) {  // NOLINT(concurrency-mt-unsafe)
        write_case_ranks(ranked, orderings, out, part);
    }
    const std::size_t chosen = chosen_ordering(ranked, orderings);
    print_bmrb_results(ranked, orderings, chosen, part);
    if (secondary) {
        run_secondary(orderings, chosen, false);
    }
}
#endif

TEST(CarbonFitReference, DISABLED_HsqcRankingPartC) {
#ifdef __EMSCRIPTEN__
    GTEST_SKIP() << "measured natively over the snapshot release";
#else
    std::size_t left_out = 0;
    const auto carbon = train_from(extract_records(), std::nullopt,
                                   bmrb_structures(arise::test::bmrb_cases()), left_out);
    bmrb_ranking_report("part C", carbon.table,
                        "the 13C table leaves out " + std::to_string(left_out) +
                            " 13C extract records with a BMRB structure",
                        true);
#endif
}

// Part C2 (docs/methods/p4_hsqc.md): part C's BMRB ranking with the 13C table built as the
// shipped one (arise_self_train_shifts --write-table, base "all"): the extract, its gaps
// filled from the NMRexp labels, both without BMRB structures.
TEST(CarbonFitReference, DISABLED_HsqcRankingShippedTable) {
#ifdef __EMSCRIPTEN__
    GTEST_SKIP() << "measured natively over the snapshot release";
#else
    const auto excluded = bmrb_structures(arise::test::bmrb_cases());
    std::size_t extract_left_out = 0;
    std::size_t labels_left_out = 0;
    const auto base = train_from(extract_records(), std::nullopt, excluded, extract_left_out);
    const auto& labels = nmrexp_label_records();
    ASSERT_FALSE(labels.empty()) << "cannot read " << arise::test::kNmrexpLabelsPath;
    const auto filler = train_from(labels, std::nullopt, excluded, labels_left_out);
    const auto carbon = base.table.filled_from(filler.table);
    bmrb_ranking_report("part C2", carbon,
                        "the 13C table (extract filled from " + std::to_string(labels.size()) +
                            " NMRexp labels) leaves out " + std::to_string(extract_left_out) +
                            " extract records and " + std::to_string(labels_left_out) +
                            " NMRexp labels with a BMRB structure",
                        false);
#endif
}

// ---- P5 part C, ranking with 13C, HSQC and HMBC (docs/methods/p5_hmbc.md) -------------------

#ifndef __EMSCRIPTEN__
// The method's grid of four-bond costs (lambda: the share of the cap a four-bond peak costs).
constexpr std::array<double, 3> kLambdas = {0.0, 0.5, 1.0};
constexpr std::array<const char*, 3> kLambdaLabels = {"0", "0.5", "1"};
// The ordering HMBC is added to: P4's shipped choice, 13C + 2 x HSQC with B2.
constexpr double kBaseHsqcWeight = 2.0;

// What part C orders a candidate by after its carbon-fit tier: the base score, and its HMBC
// score at each lambda (none when no cross peak was counted).
struct HmbcKey {
    int tier = 0;
    double base = 0;
    std::array<std::optional<double>, 3> hmbc{};
};

// One ordering: the tier, then base_weight x base + hmbc_weight x the HMBC score at
// kLambdas[lambda] (0 for a candidate without one), then the base when `base_breaks_ties`.
struct HmbcOrdering {
    std::string name;
    double base_weight = 0;
    double hmbc_weight = 0;
    std::size_t lambda = 0;
    bool base_breaks_ties = false;
};

constexpr std::size_t kP5TierAlone = 0;
constexpr std::size_t kP5Base = 1;
constexpr std::size_t kP5HmbcAlone = 2;  // + the lambda's index
constexpr std::size_t kP5FirstCombined = 5;

// Part C's orderings, in the order the choice breaks ties: the tier alone, the base, HMBC
// alone at each lambda, then base + v x HMBC for v of 0.5, 1 and 2 and each lambda.
std::vector<HmbcOrdering> p5_orderings() {
    std::vector<HmbcOrdering> orderings = {
        {
            .name = "carbon-fit tier alone",
            .base_weight = 0,
            .hmbc_weight = 0,
            .lambda = 0,
            .base_breaks_ties = false,
        },
        {
            .name = "13C + 2 x HSQC, B2",
            .base_weight = 1,
            .hmbc_weight = 0,
            .lambda = 0,
            .base_breaks_ties = false,
        },
    };
    for (std::size_t lambda = 0; lambda < kLambdas.size(); ++lambda) {
        std::string name = "HMBC alone, lambda ";
        name.append(kLambdaLabels[lambda]).append(" (ties by the base)");
        orderings.push_back({
            .name = std::move(name),
            .base_weight = 0,
            .hmbc_weight = 1,
            .lambda = lambda,
            .base_breaks_ties = true,
        });
    }
    const std::array<std::pair<double, const char*>, 3> weights = {
        std::pair{0.5, "0.5"},
        std::pair{1.0, "1"},
        std::pair{2.0, "2"},
    };
    for (const auto& [v, label] : weights) {
        for (std::size_t lambda = 0; lambda < kLambdas.size(); ++lambda) {
            std::string name = "13C + 2 x HSQC + ";
            name.append(label).append(" x HMBC, lambda ").append(kLambdaLabels[lambda]);
            orderings.push_back({
                .name = std::move(name),
                .base_weight = 1,
                .hmbc_weight = v,
                .lambda = lambda,
                .base_breaks_ties = false,
            });
        }
    }
    return orderings;
}

// C-H2's HMBC-alone ordering (the method's Changes): the HMBC score with no tie-break.
HmbcOrdering hmbc_alone_untied(std::size_t lambda) {
    return {
        .name = std::string{"HMBC alone, lambda "} + kLambdaLabels[lambda],
        .base_weight = 0,
        .hmbc_weight = 1,
        .lambda = lambda,
        .base_breaks_ties = false,
    };
}

using HmbcSortKey = std::tuple<int, double, double>;

HmbcSortKey hmbc_sort_key(const HmbcKey& key, const HmbcOrdering& ordering) {
    const double hmbc = key.hmbc[ordering.lambda].value_or(0.0);
    return {key.tier, (ordering.base_weight * key.base) + (ordering.hmbc_weight * hmbc),
            ordering.base_breaks_ties ? key.base : 0.0};
}

// The true structure's rank: of its candidates (`truth`, indices into `keys`) the one ordered
// last stands for it; every other candidate ordered before it counts ahead, and each one tied
// with it counts a whole place (worst case) or half a place (`mid`, a mid-rank).
double p5_rank(const std::vector<HmbcKey>& keys, const std::vector<std::size_t>& truth,
               const HmbcOrdering& ordering, bool mid) {
    std::size_t mine = truth.front();
    for (const auto i : truth) {
        mine = hmbc_sort_key(keys[i], ordering) > hmbc_sort_key(keys[mine], ordering) ? i : mine;
    }
    const auto me = hmbc_sort_key(keys[mine], ordering);
    double rank = 1;
    for (std::size_t i = 0; i < keys.size(); ++i) {
        if (i == mine) {
            continue;
        }
        const auto other = hmbc_sort_key(keys[i], ordering);
        if (other < me) {
            rank += 1;
        } else if (other == me) {
            rank += mid ? 0.5 : 1.0;
        }
    }
    return rank;
}

// Whether every coordinate lies inside io's shift windows (the method's reader-window rule).
bool inside_reader_windows(const std::vector<CarbonAssignment>& carbon,
                           const std::vector<arise::io::CorrelationPeak>& hsqc,
                           const std::vector<arise::io::CorrelationPeak>& hmbc) {
    const auto carbon_ok = [](arise::core::Ppm c) {
        return c.value() >= arise::io::kMinCarbonShift.value() &&
               c.value() <= arise::io::kMaxCarbonShift.value();
    };
    const auto peak_ok = [&](const arise::io::CorrelationPeak& peak) {
        return carbon_ok(peak.carbon) &&
               peak.proton.value() >= arise::io::kMinProtonShift.value() &&
               peak.proton.value() <= arise::io::kMaxProtonShift.value();
    };
    return std::all_of(carbon.begin(), carbon.end(),
                       [&](const CarbonAssignment& peak) { return carbon_ok(peak.shift); }) &&
           std::all_of(hsqc.begin(), hsqc.end(), peak_ok) &&
           std::all_of(hmbc.begin(), hmbc.end(), peak_ok);
}

// A case ready to rank: what P4 part C ranks, plus the HMBC cross peaks' partners, and which
// of the given tables score it.
struct HmbcCase {
    HsqcCase spectra;
    std::size_t cross_peaks = 0;
    std::size_t partnered = 0;  // cross peaks with both an HSQC and a 13C partner
    std::vector<arise::hmbc::CrossPeakPartners> partners;
    std::size_t tables = 0;
};

// Cases that could not be ranked, by reason.
struct HmbcSkips {
    std::size_t no_hmbc_list = 0;
    std::size_t no_other_spectra = 0;  // no 13C or HSQC list, or no 13C or 1H record
    std::size_t partly_assigned = 0;   // a carbon, or an H on carbon, without an assigned shift
    std::size_t unreadable = 0;
    std::size_t no_snapshot = 0;
    std::size_t outside_windows = 0;
    std::size_t truth_missing = 0;
    std::size_t several_truths = 0;  // ranked, but with more than one true candidate
};

std::optional<HmbcCase> with_hmbc(HsqcCase spectra,
                                  const std::vector<arise::io::CorrelationPeak>& hmbc,
                                  std::size_t tables, HmbcSkips& skips) {
    if (!inside_reader_windows(spectra.carbon, spectra.hsqc, hmbc)) {
        ++skips.outside_windows;
        return std::nullopt;
    }
    auto partners = arise::hmbc::find_partners(hmbc, spectra.hsqc, spectra.carbon);
    if (!partners) {
        ADD_FAILURE() << spectra.id << ": " << partners.error().message;
        return std::nullopt;
    }
    const auto partnered = static_cast<std::size_t>(
        std::count_if(partners.value().begin(), partners.value().end(),
                      [](const auto& p) { return !p.hsqc.empty() && !p.carbon.empty(); }));
    return HmbcCase{
        .spectra = std::move(spectra),
        .cross_peaks = hmbc.size(),
        .partnered = partnered,
        .partners = std::move(partners).value(),
        .tables = tables,
    };
}

// A BMRB case with an HMBC list, as P4 part C reads its other lists.
std::optional<HmbcCase> bmrb_hmbc_case(const arise::test::BmrbCase& one,
                                       const std::set<std::string, std::less<>>& formulas,
                                       HmbcSkips& skips) {
    const auto hmbc = listed_cross_peaks(one, "HMBC");
    if (hmbc.empty()) {
        ++skips.no_hmbc_list;
        return std::nullopt;
    }
    CaseSkips p4;
    auto spectra = hsqc_case(one, formulas, p4);
    if (!spectra) {
        skips.no_other_spectra += p4.no_carbon_list + p4.no_hsqc_list;
        skips.unreadable += p4.unreadable;
        skips.no_snapshot += p4.no_snapshot;
        return std::nullopt;
    }
    return with_hmbc(std::move(*spectra), hmbc, 0, skips);
}

// The shift records of `records` by ID.
std::map<long long, const arise::tools::ShiftRecord*> by_id(
    const std::vector<arise::tools::ShiftRecord>& records) {
    std::map<long long, const arise::tools::ShiftRecord*> found;
    for (const auto& record : records) {
        found.emplace(record.id, &record);
    }
    return found;
}

const arise::tools::ShiftRecord* same_record(
    const std::map<long long, const arise::tools::ShiftRecord*>& records,
    const arise::test::HmbcRecord& record) {
    const auto found = records.find(record.id);
    return found != records.end() && found->second->smiles == record.smiles ? found->second
                                                                            : nullptr;
}

// An nmrshiftdb2 record with an HMBC list: its assigned 13C shifts as peaks without types, an
// HSQC rebuilt from its assigned 1H and 13C shifts, and its HMBC cross peaks. Odd IDs tune;
// tables[p] are built from the records of ID parity p, so a record is scored by the other
// parity's tables.
std::optional<HmbcCase> nmrshiftdb_hmbc_case(
    const arise::test::HmbcRecord& record,
    const std::map<long long, const arise::tools::ShiftRecord*>& carbons,
    const std::map<long long, const arise::tools::ShiftRecord*>& protons,
    const std::set<std::string, std::less<>>& formulas, HmbcSkips& skips) {
    const auto* carbon = same_record(carbons, record);
    const auto* proton = same_record(protons, record);
    if (carbon == nullptr || proton == nullptr) {
        ++skips.no_other_spectra;
        return std::nullopt;
    }
    auto molecule = arise::chem::parse_smiles(record.smiles);
    if (!molecule || molecule.value().atoms().size() != carbon->shifts.size()) {
        ++skips.unreadable;
        return std::nullopt;
    }
    const auto peaks = observed_peaks(molecule.value(), *carbon);
    auto hsqc = rebuilt_hsqc(molecule.value(), *carbon, *proton);
    if (!peaks || !hsqc || hsqc->empty()) {
        ++skips.partly_assigned;
        return std::nullopt;
    }
    auto counts = composition(molecule.value());
    const auto formula = hill_formula(counts);
    if (!formula || !formulas.contains(*formula)) {
        ++skips.no_snapshot;
        return std::nullopt;
    }
    std::vector<arise::io::CorrelationPeak> hmbc;
    hmbc.reserve(record.peaks.size());
    for (const auto& peak : record.peaks) {
        hmbc.push_back({
            .proton = arise::core::Ppm{peak.h_shift},
            .carbon = arise::core::Ppm{peak.c_shift},
            .intensity = std::nullopt,
        });
    }
    auto structure = structure_of(molecule.value());
    HsqcCase spectra{
        .id = "nmrshiftdb2 " + std::to_string(record.id),
        .tuning = record.id % 2 == 1,
        .formula = *formula,
        .molecule = std::move(molecule).value(),
        .composition = std::move(counts),
        .structure = std::move(structure),
        .carbon = without_dept(*peaks),
        .hsqc = std::move(*hsqc),
    };
    return with_hmbc(std::move(spectra), hmbc, static_cast<std::size_t>(1 - (record.id % 2)),
                     skips);
}

// One candidate's key: its tier, the base from the same 13C and HSQC (B2) scores whose pairings
// score_hmbc reads, and its HMBC score at each lambda.
HmbcKey hmbc_key(const arise::chem::Molecule& molecule, const HmbcCase& one,
                 const ScoringTables& tables) {
    const double cap = arise::predict::ScoreOptions{}.cap;
    HmbcKey key{.tier = 0, .base = cap * (1 + kBaseHsqcWeight), .hmbc = {}};
    const arise::chem::Perception perception{molecule};
    const auto fit = arise::filter::check_carbon_fit(molecule, perception, one.spectra.carbon);
    if (!fit) {
        ADD_FAILURE() << fit.error().message;
        return key;
    }
    key.tier = static_cast<int>(fit.value().verdict.tier);
    const auto& classes = fit.value().most_classes;
    const auto carbon = arise::predict::score_carbons(molecule, perception, classes,
                                                      one.spectra.carbon, *tables.carbon);
    arise::predict::HsqcScoreOptions options;
    options.fit_carbon_offset = true;  // B2
    const auto hsqc = arise::predict::score_hsqc(molecule, perception, classes, one.spectra.hsqc,
                                                 *tables.carbon, *tables.proton, options);
    if (!carbon || !hsqc) {
        ADD_FAILURE() << one.spectra.id << ": a 13C or HSQC score failed";
        return key;
    }
    key.base = carbon.value().score + (kBaseHsqcWeight * hsqc.value().score);
    for (std::size_t lambda = 0; lambda < kLambdas.size(); ++lambda) {
        arise::predict::HmbcScoreOptions hmbc_options;
        hmbc_options.four_bond = kLambdas[lambda];
        const auto hmbc = arise::predict::score_hmbc(molecule, carbon.value(), hsqc.value(),
                                                     one.partners, hmbc_options);
        if (!hmbc) {
            ADD_FAILURE() << one.spectra.id << ": " << hmbc.error().message;
            continue;
        }
        key.hmbc[lambda] = hmbc.value().score;
    }
    return key;
}

// One ranked case: worst-case ranks under every ordering of p5_orderings(), and C-H2's
// mid-ranks (the tier alone, then HMBC alone untied at each lambda).
struct HmbcCaseRanks {
    std::string id;
    bool tuning = false;
    std::string formula;
    std::size_t candidates = 0;
    std::size_t cross_peaks = 0;
    std::size_t partnered = 0;
    bool truth_scored = false;  // whether the true structure has an HMBC score
    std::vector<std::size_t> ranks;
    std::array<double, 4> mid{};
};

std::optional<HmbcCaseRanks> rank_hmbc_case(
    const HmbcCase& one, const std::vector<Candidate>& candidates,
    const std::vector<std::vector<std::uint64_t>>& structures, const ScoringTables& tables,
    const std::vector<HmbcOrdering>& orderings, HmbcSkips& skips) {
    std::vector<HmbcKey> keys;
    std::vector<std::size_t> truth;
    for (std::size_t i = 0; i < candidates.size(); ++i) {
        if (candidates[i].composition != one.spectra.composition) {
            continue;
        }
        if (structures[i] == one.spectra.structure) {
            truth.push_back(keys.size());
        }
        keys.push_back(hmbc_key(candidates[i].molecule, one, tables));
    }
    if (truth.empty()) {
        ++skips.truth_missing;
        return std::nullopt;
    }
    skips.several_truths += truth.size() > 1 ? 1U : 0U;
    HmbcCaseRanks ranked{
        .id = one.spectra.id,
        .tuning = one.spectra.tuning,
        .formula = one.spectra.formula,
        .candidates = keys.size(),
        .cross_peaks = one.cross_peaks,
        .partnered = one.partnered,
        .truth_scored = std::all_of(truth.begin(), truth.end(),
                                    [&](std::size_t i) { return keys[i].hmbc[0].has_value(); }),
        .ranks = {},
        .mid = {},
    };
    for (const auto& ordering : orderings) {
        ranked.ranks.push_back(static_cast<std::size_t>(p5_rank(keys, truth, ordering, false)));
    }
    ranked.mid[0] = p5_rank(keys, truth, orderings[kP5TierAlone], true);
    for (std::size_t lambda = 0; lambda < kLambdas.size(); ++lambda) {
        ranked.mid[1 + lambda] = p5_rank(keys, truth, hmbc_alone_untied(lambda), true);
    }
    return ranked;
}

// Ranks every case, formula by formula, reading each snapshot answer once; with a
// `formula_limit`, only that many formulas.
std::vector<HmbcCaseRanks> rank_hmbc_cases(const std::vector<HmbcCase>& cases,
                                           const std::string& dir,
                                           const std::vector<ScoringTables>& tables,
                                           const std::vector<HmbcOrdering>& orderings,
                                           std::size_t formula_limit, HmbcSkips& skips) {
    std::map<std::string, std::vector<const HmbcCase*>, std::less<>> by_formula;
    for (const auto& one : cases) {
        by_formula[one.spectra.formula].push_back(&one);
    }
    std::vector<HmbcCaseRanks> ranked;
    std::size_t done = 0;
    for (const auto& [formula, mine] : by_formula) {
        if (formula_limit > 0 && done++ >= formula_limit) {
            break;
        }
        std::string path = dir;
        path.append("/csv/").append(formula).append(".csv");
        const auto csv = read_text_file(path);
        EXPECT_FALSE(csv.empty()) << "no snapshot answer for " << formula;
        const auto candidates = imported_candidates(csv);
        std::vector<std::vector<std::uint64_t>> structures;
        structures.reserve(candidates.size());
        for (const auto& candidate : candidates) {
            structures.push_back(structure_of(candidate.molecule));
        }
        for (const auto* one : mine) {
            auto ranks =
                rank_hmbc_case(*one, candidates, structures, tables[one->tables], orderings, skips);
            if (ranks) {
                ranked.push_back(std::move(*ranks));
            }
        }
    }
    return ranked;
}

// The combined ordering the tuning half chooses (the method's rule): the lowest median rank,
// then more ranked first, then the earlier listed (smaller v, then smaller lambda).
std::size_t chosen_p5_ordering(const std::vector<HmbcCaseRanks>& cases,
                               const std::vector<HmbcOrdering>& orderings) {
    std::size_t best = kP5FirstCombined;
    std::pair<std::size_t, long long> best_key{};
    for (std::size_t i = kP5FirstCombined; i < orderings.size(); ++i) {
        const auto [median, first] = median_and_first(ranks_under(cases, true, i));
        const std::pair<std::size_t, long long> key{median, -static_cast<long long>(first)};
        if (i == kP5FirstCombined || key < best_key) {
            best = i;
            best_key = key;
        }
    }
    return best;
}

std::vector<double> mid_ranks_under(const std::vector<HmbcCaseRanks>& cases, bool tuning,
                                    std::size_t which) {
    std::vector<double> ranks;
    for (const auto& one : cases) {
        if (one.tuning == tuning) {
            ranks.push_back(one.mid[which]);
        }
    }
    return ranks;
}

void write_hmbc_case_ranks(const std::vector<HmbcCaseRanks>& cases,
                           const std::vector<HmbcOrdering>& orderings, const std::string& path,
                           std::string_view set) {
    std::ofstream out(path);
    out << "# P5 part C, " << set
        << ": the true structure's worst-case rank per case and ordering, then C-H2's "
           "mid-ranks (docs/methods/p5_hmbc.md).\n"
           "case\thalf\tformula\tcandidates\tcross peaks\twith both partners\ttruth has an "
           "HMBC score";
    for (const auto& ordering : orderings) {
        out << '\t' << ordering.name;
    }
    out << "\tmid-rank: carbon-fit tier alone";
    for (const auto* label : kLambdaLabels) {
        out << "\tmid-rank: HMBC alone, lambda " << label;
    }
    out << '\n';
    for (const auto& one : cases) {
        out << one.id << '\t' << (one.tuning ? "tuning" : "held-out") << '\t' << one.formula << '\t'
            << one.candidates << '\t' << one.cross_peaks << '\t' << one.partnered << '\t'
            << (one.truth_scored ? "yes" : "no");
        for (const auto rank : one.ranks) {
            out << '\t' << rank;
        }
        for (const auto rank : one.mid) {
            out << '\t' << rank;
        }
        out << '\n';
    }
    EXPECT_TRUE(out.good()) << path;
}

void print_hmbc_results(const std::vector<HmbcCaseRanks>& ranked,
                        const std::vector<HmbcOrdering>& orderings, std::size_t chosen,
                        std::string_view set) {
    std::cout << "[ " << set << " ] tuning half (odd):\n";
    for (std::size_t i = 0; i < orderings.size(); ++i) {
        std::cout << "  " << orderings[i].name << ": " << rank_summary(ranks_under(ranked, true, i))
                  << "\n";
    }
    const std::size_t lambda = orderings[chosen].lambda;
    std::cout << "[ " << set << " ] chosen on the tuning half: " << orderings[chosen].name << "\n[ "
              << set << " ] held-out half (even):\n";
    for (const auto i : {kP5TierAlone, kP5Base, kP5HmbcAlone + lambda, chosen}) {
        std::cout << "  " << orderings[i].name << ": "
                  << rank_summary(ranks_under(ranked, false, i)) << "\n";
    }
    std::size_t unscored = 0;
    std::size_t no_partnered = 0;
    for (const auto& one : ranked) {
        unscored += !one.tuning && !one.truth_scored ? 1U : 0U;
        no_partnered += !one.tuning && one.partnered == 0 ? 1U : 0U;
    }
    std::cout << "  C-H1, " << orderings[kP5Base].name << " -> " << orderings[chosen].name << ": "
              << paired_with_p(ranks_under(ranked, false, kP5Base),
                               ranks_under(ranked, false, chosen))
              << "\n  C-H2 (mid-ranks), carbon-fit tier alone -> " << hmbc_alone_untied(lambda).name
              << ": "
              << paired_with_p(mid_ranks_under(ranked, false, 0),
                               mid_ranks_under(ranked, false, 1 + lambda))
              << "\n  held-out cases whose true structure has no HMBC score: " << unscored
              << "; with no cross peak that has both partners: " << no_partnered << "\n";
}

// Ranks one set's cases and prints its report; with `dry`, only that many formulas and
// counts without ranks. ARISE_P5_OUT_DIR=<dir> also writes every case's ranks to <dir>/<file>.
void hmbc_set_report(std::string_view set, const std::vector<HmbcCase>& cases, HmbcSkips skips,
                     std::size_t total, const std::string& dir,
                     const std::vector<ScoringTables>& tables, std::size_t dry,
                     const std::string& file) {
    const auto orderings = p5_orderings();
    const auto ranked = rank_hmbc_cases(cases, dir, tables, orderings, dry, skips);
    const auto tuning = static_cast<std::size_t>(std::count_if(
        ranked.begin(), ranked.end(), [](const HmbcCaseRanks& c) { return c.tuning; }));
    std::cout << "[ " << set << " ] " << total << " records; ranked " << ranked.size() << " ("
              << tuning << " tuning, " << ranked.size() - tuning
              << " held out); not ranked: " << skips.no_hmbc_list << " no HMBC list, "
              << skips.no_other_spectra << " no 13C or HSQC (or 1H) data, " << skips.partly_assigned
              << " partly assigned, " << skips.unreadable << " structure not read, "
              << skips.no_snapshot << " formula without a snapshot, " << skips.outside_windows
              << " a list outside the reader windows, " << skips.truth_missing
              << " true structure not among the cleaned candidates; " << skips.several_truths
              << " ranked with several true candidates\n";
    if (dry > 0) {
        return;
    }
    ASSERT_GT(tuning, 0U);
    ASSERT_GT(ranked.size(), tuning);
    if (const char* out = std::getenv("ARISE_P5_OUT_DIR")) {  // NOLINT(concurrency-mt-unsafe)
        write_hmbc_case_ranks(ranked, orderings, std::string{out} + "/" + file, set);
    }
    print_hmbc_results(ranked, orderings, chosen_p5_ordering(ranked, orderings), set);
}

// BMRB: the shipped configuration of P4 part C2 (the 13C extract filled from the NMRexp labels,
// and the 1H table), every table without BMRB structures.
void run_bmrb_hmbc(const std::string& dir, const std::set<std::string, std::less<>>& formulas,
                   std::size_t dry) {
    const auto& all = arise::test::bmrb_cases();
    const auto excluded = bmrb_structures(all);
    std::size_t unused = 0;
    const auto base = train_from(extract_records(), std::nullopt, excluded, unused);
    const auto filler = train_from(nmrexp_label_records(), std::nullopt, excluded, unused);
    const auto carbon = base.table.filled_from(filler.table);
    const auto proton = train_from(proton_records(), std::nullopt, excluded, unused);
    HmbcSkips skips;
    std::vector<HmbcCase> cases;
    for (const auto& one : all) {
        auto ready = bmrb_hmbc_case(one, formulas, skips);
        if (ready) {
            cases.push_back(std::move(*ready));
        }
    }
    hmbc_set_report("P5 part C, BMRB", cases, skips, all.size(), dir,
                    {{.carbon = &carbon, .proton = &proton.table}}, dry, "bmrb_cases.tsv");
}

// nmrshiftdb2: two-fold tables by ID parity, the 13C folds filled from the NMRexp labels as the
// shipped table is; every table leaves out every structure of the set.
void run_nmrshiftdb_hmbc(const std::string& dir, const std::set<std::string, std::less<>>& formulas,
                         std::size_t dry) {
    const auto& records = arise::test::nmrshiftdb_hmbc_records();
    Structures excluded;
    for (const auto& record : records) {
        const auto molecule = arise::chem::parse_smiles(record.smiles);
        if (molecule) {
            excluded.insert(structure_of(molecule.value()));
        }
    }
    std::size_t unused = 0;
    const auto filler = train_from(nmrexp_label_records(), std::nullopt, excluded, unused);
    const std::array<arise::predict::ShiftTable, 2> carbon = {
        train_from(extract_records(), 0, excluded, unused).table.filled_from(filler.table),
        train_from(extract_records(), 1, excluded, unused).table.filled_from(filler.table),
    };
    const std::array<Trained, 2> proton = {
        train_from(proton_records(), 0, excluded, unused),
        train_from(proton_records(), 1, excluded, unused),
    };
    const auto carbons = by_id(extract_records());
    const auto protons = by_id(proton_records());
    HmbcSkips skips;
    std::vector<HmbcCase> cases;
    for (const auto& record : records) {
        auto ready = nmrshiftdb_hmbc_case(record, carbons, protons, formulas, skips);
        if (ready) {
            cases.push_back(std::move(*ready));
        }
    }
    std::vector<ScoringTables> tables;
    tables.reserve(carbon.size());
    for (std::size_t parity = 0; parity < 2; ++parity) {
        tables.push_back({.carbon = &carbon[parity], .proton = &proton[parity].table});
    }
    hmbc_set_report("P5 part C, nmrshiftdb2", cases, skips, records.size(), dir, tables, dry,
                    "nmrshiftdb2_cases.tsv");
}
#endif

// A report, not a check (P5 part C, docs/methods/p5_hmbc.md, every detail fixed before any
// result): the true structure's rank among its formula's PubChem candidates (snapshot release
// pubchem-snapshots-2026-12-10), ordered by the carbon-fit tier, then the base (13C + 2 x HSQC,
// B2), HMBC alone, or base + v x HMBC; v and lambda are chosen on each set's odd half and
// scored once on its even half. Two primary sets: BMRB cases with an HMBC list, and the
// nmrshiftdb2 HMBC records (two-fold tables, HSQC rebuilt from assignments).
// Needs the unpacked release: ARISE_SNAPSHOT_DIR=<dir> (see .github/workflows/p5-hmbc-ranking.yml),
// skipped without it. ARISE_P5_OUT_DIR=<dir> also writes every case's ranks;
// ARISE_P5_DRY_FORMULAS=<n> ranks the first n formulas of each set and prints counts only.
TEST(CarbonFitReference, DISABLED_HmbcRankingPartC) {
#ifdef __EMSCRIPTEN__
    GTEST_SKIP() << "measured natively over the snapshot release";
#else
    const char* dir_text = std::getenv("ARISE_SNAPSHOT_DIR");  // NOLINT(concurrency-mt-unsafe)
    if (dir_text == nullptr) {
        GTEST_SKIP() << "set ARISE_SNAPSHOT_DIR to the unpacked snapshot release";
    }
    const std::string dir{dir_text};
    const auto formulas = snapshot_formulas(dir);
    ASSERT_FALSE(formulas.empty()) << "no manifest in " << dir;
    const std::size_t dry = env_count("ARISE_P5_DRY_FORMULAS");
    run_bmrb_hmbc(dir, formulas, dry);
    run_nmrshiftdb_hmbc(dir, formulas, dry);
#endif
}

// ---- P5 part C, checks of the ranking helpers (docs/methods/p5_hmbc.md) --------------------

// The orderings are the method's: the tier alone, the base (P4's shipped 13C + 2 x HSQC, B2),
// HMBC alone at each lambda (ties broken by the base), then base + v x HMBC over the grid,
// smaller v first, then smaller lambda, which is the tie-break order of the choice.
TEST(CarbonFitReference, P5OrderingsAreTheMethodsGrid) {
#ifdef __EMSCRIPTEN__
    GTEST_SKIP() << "the P5 part C report runs natively";
#else
    EXPECT_EQ(kLambdas, (std::array{0.0, 0.5, 1.0}));
    const auto orderings = p5_orderings();
    std::vector<std::tuple<std::string, double, double, std::size_t, bool>> actual;
    actual.reserve(orderings.size());
    for (const auto& o : orderings) {
        actual.emplace_back(o.name, o.base_weight, o.hmbc_weight, o.lambda, o.base_breaks_ties);
    }
    const std::vector<std::tuple<std::string, double, double, std::size_t, bool>> expected = {
        {"carbon-fit tier alone", 0.0, 0.0, 0, false},
        {"13C + 2 x HSQC, B2", 1.0, 0.0, 0, false},
        {"HMBC alone, lambda 0 (ties by the base)", 0.0, 1.0, 0, true},
        {"HMBC alone, lambda 0.5 (ties by the base)", 0.0, 1.0, 1, true},
        {"HMBC alone, lambda 1 (ties by the base)", 0.0, 1.0, 2, true},
        {"13C + 2 x HSQC + 0.5 x HMBC, lambda 0", 1.0, 0.5, 0, false},
        {"13C + 2 x HSQC + 0.5 x HMBC, lambda 0.5", 1.0, 0.5, 1, false},
        {"13C + 2 x HSQC + 0.5 x HMBC, lambda 1", 1.0, 0.5, 2, false},
        {"13C + 2 x HSQC + 1 x HMBC, lambda 0", 1.0, 1.0, 0, false},
        {"13C + 2 x HSQC + 1 x HMBC, lambda 0.5", 1.0, 1.0, 1, false},
        {"13C + 2 x HSQC + 1 x HMBC, lambda 1", 1.0, 1.0, 2, false},
        {"13C + 2 x HSQC + 2 x HMBC, lambda 0", 1.0, 2.0, 0, false},
        {"13C + 2 x HSQC + 2 x HMBC, lambda 0.5", 1.0, 2.0, 1, false},
        {"13C + 2 x HSQC + 2 x HMBC, lambda 1", 1.0, 2.0, 2, false},
    };
    EXPECT_EQ(actual, expected);
    EXPECT_EQ((std::array{kP5TierAlone, kP5Base, kP5HmbcAlone, kP5FirstCombined}),
              (std::array<std::size_t, 4>{0, 1, 2, 5}));
    const auto untied = hmbc_alone_untied(1);
    EXPECT_EQ(
        std::tuple(untied.base_weight, untied.hmbc_weight, untied.lambda, untied.base_breaks_ties),
        std::tuple(0.0, 1.0, std::size_t{1}, false));
#endif
}

// Ranks are worst case (a tie counts ahead of the truth) or, for C-H2, mid-ranks (a tie counts
// half); a candidate without an HMBC score has an HMBC term of 0.
TEST(CarbonFitReference, P5RanksWorstCaseOrMidRankWithAMissingHmbcScoreAsZero) {
#ifdef __EMSCRIPTEN__
    GTEST_SKIP() << "the P5 part C report runs natively";
#else
    const std::vector<HmbcKey> keys = {
        {.tier = 0, .base = 3.0, .hmbc = {0.0, 0.0, 0.0}},
        {.tier = 0, .base = 1.0, .hmbc = {4.0, 6.0, 8.0}},
        {.tier = 0, .base = 2.0, .hmbc = {std::nullopt, std::nullopt, std::nullopt}},
        {.tier = 1, .base = 0.5, .hmbc = {0.0, 0.0, 0.0}},
    };
    const auto o = p5_orderings();
    // Base: 3, 1, 2 in tier 0.
    EXPECT_EQ(p5_rank(keys, {0}, o[kP5Base], false), 3.0);
    EXPECT_EQ(p5_rank(keys, {3}, o[kP5Base], false), 4.0);  // the tier comes first
    // Base + 0.5 x HMBC at lambda 0: 3, 3, 2 (no HMBC score counts as 0).
    EXPECT_EQ(p5_rank(keys, {1}, o[kP5FirstCombined], false), 3.0);
    EXPECT_EQ(p5_rank(keys, {1}, o[kP5FirstCombined], true), 2.5);
    // Base + 2 x HMBC at lambda 1: 3, 17, 2.
    EXPECT_EQ(p5_rank(keys, {1}, o[kP5FirstCombined + 8], false), 3.0);
    // HMBC alone at lambda 0, ties broken by the base: candidate 2 (0, then 2) before 0.
    EXPECT_EQ(p5_rank(keys, {0}, o[kP5HmbcAlone], false), 2.0);
    // C-H2: HMBC alone without a tie-break, mid-ranks: candidates 0 and 2 share places 1-2.
    EXPECT_EQ(p5_rank(keys, {0}, hmbc_alone_untied(0), true), 1.5);
    EXPECT_EQ(p5_rank(keys, {1}, hmbc_alone_untied(2), true), 3.0);
    // The tier alone, mid-ranks: three candidates share tier 0.
    EXPECT_EQ(p5_rank(keys, {0}, o[kP5TierAlone], true), 2.0);
    EXPECT_EQ(p5_rank(keys, {0}, o[kP5TierAlone], false), 3.0);
    EXPECT_EQ(p5_rank(keys, {3}, o[kP5TierAlone], true), 4.0);
    // Of several true candidates, the one ordered last stands for the truth.
    EXPECT_EQ(p5_rank(keys, {1, 2}, o[kP5Base], false), 2.0);
#endif
}

// The tuning half chooses by median rank, then more ranked first, then the order listed
// (smaller v, then smaller lambda); held-out cases never count.
TEST(CarbonFitReference, P5ChoosesByMedianThenFirstThenSmallerVThenSmallerLambda) {
#ifdef __EMSCRIPTEN__
    GTEST_SKIP() << "the P5 part C report runs natively";
#else
    const auto orderings = p5_orderings();
    constexpr std::size_t kGrid = 9;
    ASSERT_EQ(orderings.size(), kP5FirstCombined + kGrid);
    const auto cases_with = [&](const std::vector<std::vector<std::size_t>>& combined) {
        std::vector<HmbcCaseRanks> cases;
        for (std::size_t c = 0; c < 3; ++c) {
            HmbcCaseRanks one;
            one.id = std::to_string(c);
            one.tuning = true;
            one.ranks.assign(kP5FirstCombined, 9);
            for (const auto& ranks : combined) {
                one.ranks.push_back(ranks[c]);
            }
            cases.push_back(std::move(one));
        }
        HmbcCaseRanks held;
        held.id = "held";
        held.ranks.assign(kP5FirstCombined + kGrid, 1);
        held.ranks[kP5FirstCombined] = 100;
        cases.push_back(std::move(held));
        return cases;
    };
    const std::vector<std::size_t> five = {5, 5, 5};
    // The lowest median wins.
    EXPECT_EQ(
        chosen_p5_ordering(cases_with({five, five, five, five, five, {3, 4, 9}, five, five, five}),
                           orderings),
        kP5FirstCombined + 5);
    // Same median: more ranked first wins.
    EXPECT_EQ(chosen_p5_ordering(
                  cases_with({{2, 2, 2}, five, five, five, five, five, five, {1, 2, 9}, five}),
                  orderings),
              kP5FirstCombined + 7);
    // Same median and first: the earlier in the list (smaller v, then smaller lambda).
    EXPECT_EQ(chosen_p5_ordering(
                  cases_with({five, five, five, five, {1, 2, 3}, five, five, {1, 2, 3}, five}),
                  orderings),
              kP5FirstCombined + 4);
    // All the same: the first, whatever the held-out case says.
    const std::vector<std::size_t> two = {2, 2, 2};
    EXPECT_EQ(
        chosen_p5_ordering(cases_with({two, two, two, two, two, two, two, two, two}), orderings),
        kP5FirstCombined);
#endif
}

// The two-sided exact sign test: twice the binomial(n, 1/2) tail at the smaller count, at most
// 1 (values from the binomial formula: 2 x 1/1024; 2 x (1 + 6)/64).
TEST(CarbonFitReference, SignTestIsTheTwoSidedExactBinomial) {
#ifdef __EMSCRIPTEN__
    GTEST_SKIP() << "the P5 part C report runs natively";
#else
    EXPECT_NEAR(sign_test_p(0, 10), 2.0 / 1024.0, 1e-15);
    EXPECT_NEAR(sign_test_p(10, 0), 2.0 / 1024.0, 1e-15);
    EXPECT_NEAR(sign_test_p(5, 1), 14.0 / 64.0, 1e-15);
    EXPECT_EQ(sign_test_p(2, 2), 1.0);
    EXPECT_EQ(sign_test_p(0, 0), 1.0);
    EXPECT_EQ(paired_with_p(std::vector<double>{3, 2, 1}, std::vector<double>{1, 2, 4}),
              "1 better, 1 same, 1 worse (sign test p = 1)");
#endif
}

// Part C leaves out a spectrum with a coordinate outside io's shift windows (the method's
// Changes, part A), as the page would refuse such a list; a coordinate on the edge is inside.
TEST(CarbonFitReference, P5LeavesOutListsOutsideTheReaderWindows) {
#ifdef __EMSCRIPTEN__
    GTEST_SKIP() << "the P5 part C report runs natively";
#else
    using arise::core::Ppm;
    using arise::io::CorrelationPeak;
    const auto peak = [](double h, double c) {
        return CorrelationPeak{.proton = Ppm{h}, .carbon = Ppm{c}, .intensity = std::nullopt};
    };
    const auto carbon = [](double c) {
        return std::vector<CarbonAssignment>{
            {.shift = Ppm{c}, .possible = CarbonTypeSet::all()},
        };
    };
    const double h_low = arise::io::kMinProtonShift.value();
    const double h_high = arise::io::kMaxProtonShift.value();
    const double c_low = arise::io::kMinCarbonShift.value();
    const double c_high = arise::io::kMaxCarbonShift.value();
    const std::vector<CorrelationPeak> fine = {peak(1.0, 20.0)};
    EXPECT_TRUE(inside_reader_windows(carbon(20.0), fine, fine));
    EXPECT_TRUE(inside_reader_windows(carbon(c_low), {peak(h_low, c_high)}, {peak(h_high, c_low)}));
    EXPECT_FALSE(inside_reader_windows(carbon(c_high + 0.5), fine, fine));
    EXPECT_FALSE(inside_reader_windows(carbon(20.0), {peak(h_high + 0.5, 20.0)}, fine));
    EXPECT_FALSE(inside_reader_windows(carbon(20.0), fine, {peak(1.0, c_low - 0.5)}));
    EXPECT_FALSE(inside_reader_windows(carbon(20.0), fine, {peak(h_low - 0.5, 20.0)}));
#endif
}

// ---- The 1D 1H score's ranking (docs/methods/p1h_scoring.md) ------------------------------

#ifndef __EMSCRIPTEN__
// The method's four 1H variants, by index: integrals ignored (I1) or used (I2), and no offset
// (O1) or a fitted one (O2).
constexpr std::array<const char*, 4> kP1hVariants = {"I1 O1", "I1 O2", "I2 O1", "I2 O2"};

arise::predict::ProtonScoreOptions p1h_options(std::size_t variant) {
    arise::predict::ProtonScoreOptions options;
    options.use_integrals = variant >= 2;
    options.fit_offset = variant % 2 == 1;
    return options;
}

// What the 1H ranking orders a candidate by after its carbon-fit tier: its 13C score, its HSQC
// score (B2) and its 1H score under each variant.
struct P1hKey {
    int tier = 0;
    double carbon = 0;
    double hsqc = 0;
    std::array<double, 4> proton{};
};

// One ordering: the tier, then carbon x 13C + hsqc x HSQC + proton x the 1H score of `variant`.
struct P1hOrdering {
    std::string name;
    double carbon = 0;
    double hsqc = 0;
    double proton = 0;
    std::size_t variant = 0;
};

constexpr std::size_t kP1hTierAlone = 0;
constexpr std::size_t kP1hCarbonAlone = 1;
constexpr std::size_t kP1hProtonAlone = 2;  // + the variant
constexpr std::size_t kP1hFirstCombined = 6;
constexpr std::size_t kP1hCombined = 12;
constexpr std::size_t kP1hHsqcBase = kP1hFirstCombined + kP1hCombined;  // 13C + 2 x HSQC, B2
constexpr std::size_t kP1hFirstWithHsqc = kP1hHsqcBase + 1;
// The combined grid in the order the choice breaks ties: I2 before I1, then O1 before O2,
// then the smaller v.
constexpr std::array<std::size_t, 4> kP1hVariantOrder = {2, 3, 0, 1};
constexpr std::array<std::pair<double, const char*>, 3> kP1hWeights = {
    std::pair{0.5, "0.5"},
    std::pair{1.0, "1"},
    std::pair{2.0, "2"},
};

// The method's orderings: the tier alone, 13C alone, the 1H score alone under each variant,
// 13C + v x 1H over the grid (in the choice's tie-break order), then, as a description,
// 13C + 2 x HSQC (B2) and that plus v x 1H over the same grid.
std::vector<P1hOrdering> p1h_orderings() {
    std::vector<P1hOrdering> orderings = {
        {.name = "carbon-fit tier alone", .carbon = 0, .hsqc = 0, .proton = 0, .variant = 0},
        {.name = "13C alone", .carbon = 1, .hsqc = 0, .proton = 0, .variant = 0},
    };
    for (std::size_t variant = 0; variant < kP1hVariants.size(); ++variant) {
        orderings.push_back({
            .name = std::string{"1H alone, "} + kP1hVariants[variant],
            .carbon = 0,
            .hsqc = 0,
            .proton = 1,
            .variant = variant,
        });
    }
    const auto grid = [&](double hsqc, const std::string& base) {
        for (const auto variant : kP1hVariantOrder) {
            for (const auto& [v, label] : kP1hWeights) {
                orderings.push_back({
                    .name = base + " + " + label + " x 1H, " + kP1hVariants[variant],
                    .carbon = 1,
                    .hsqc = hsqc,
                    .proton = v,
                    .variant = variant,
                });
            }
        }
    };
    grid(0, "13C");
    orderings.push_back(
        {.name = "13C + 2 x HSQC, B2", .carbon = 1, .hsqc = 2, .proton = 0, .variant = 0});
    grid(2, "13C + 2 x HSQC, B2");
    return orderings;
}

std::pair<int, double> p1h_sort_key(const P1hKey& key, const P1hOrdering& ordering) {
    return {key.tier, (ordering.carbon * key.carbon) + (ordering.hsqc * key.hsqc) +
                          (ordering.proton * key.proton[ordering.variant])};
}

// The true structure's rank, as P5 ranks it: of its candidates (`truth`) the one ordered last
// stands for it; each candidate ordered before it counts a place, and each tied with it a whole
// place (worst case) or half a place (`mid`).
double p1h_rank(const std::vector<P1hKey>& keys, const std::vector<std::size_t>& truth,
                const P1hOrdering& ordering, bool mid) {
    std::size_t mine = truth.front();
    for (const auto i : truth) {
        mine = p1h_sort_key(keys[i], ordering) > p1h_sort_key(keys[mine], ordering) ? i : mine;
    }
    const auto me = p1h_sort_key(keys[mine], ordering);
    double rank = 1;
    for (std::size_t i = 0; i < keys.size(); ++i) {
        if (i == mine) {
            continue;
        }
        const auto other = p1h_sort_key(keys[i], ordering);
        if (other < me) {
            rank += 1;
        } else if (other == me) {
            rank += mid ? 0.5 : 1.0;
        }
    }
    return rank;
}

// A BMRB case ready to rank: what P4 part C ranks, plus its 1D 1H peaks.
struct ProtonCase {
    HsqcCase spectra;
    std::vector<arise::io::ObservedPeak> protons;
};

struct ProtonSkips {
    CaseSkips p4;
    std::size_t no_proton_list = 0;
    std::size_t outside_windows = 0;
};

// The case's 1D 1H peaks, each with its listed integral.
std::vector<arise::io::ObservedPeak> listed_protons(const arise::test::BmrbCase& one) {
    std::vector<arise::io::ObservedPeak> peaks;
    for (const auto& peak : one.list("1H")) {
        if (peak.h_shift) {
            peaks.push_back({.shift = arise::core::Ppm{*peak.h_shift}, .integral = peak.integral});
        }
    }
    return peaks;
}

bool protons_inside_reader_windows(const std::vector<arise::io::ObservedPeak>& peaks) {
    return std::all_of(peaks.begin(), peaks.end(), [](const arise::io::ObservedPeak& peak) {
        return peak.shift.value() >= arise::io::kMinProtonShift.value() &&
               peak.shift.value() <= arise::io::kMaxProtonShift.value();
    });
}

std::optional<ProtonCase> bmrb_proton_case(const arise::test::BmrbCase& one,
                                           const std::set<std::string, std::less<>>& formulas,
                                           ProtonSkips& skips) {
    auto spectra = hsqc_case(one, formulas, skips.p4);
    if (!spectra) {
        return std::nullopt;
    }
    auto protons = listed_protons(one);
    if (protons.empty()) {
        ++skips.no_proton_list;
        return std::nullopt;
    }
    if (!inside_reader_windows(spectra->carbon, spectra->hsqc, {}) ||
        !protons_inside_reader_windows(protons)) {
        ++skips.outside_windows;
        return std::nullopt;
    }
    return ProtonCase{.spectra = std::move(*spectra), .protons = std::move(protons)};
}

// One candidate's key. The 1H scores share the 13C score's equivalence classes and one set of
// 1H predictions.
P1hKey p1h_key(const arise::chem::Molecule& molecule, const std::vector<CarbonAssignment>& carbon,
               const std::vector<arise::io::CorrelationPeak>& hsqc,
               const std::vector<arise::io::ObservedPeak>& protons, const ScoringTables& tables) {
    const double cap = arise::predict::ScoreOptions{}.cap;
    P1hKey key{.tier = 0, .carbon = cap, .hsqc = cap, .proton = {cap, cap, cap, cap}};
    const arise::chem::Perception perception{molecule};
    const auto fit = arise::filter::check_carbon_fit(molecule, perception, carbon);
    if (!fit) {
        ADD_FAILURE() << fit.error().message;
        return key;
    }
    key.tier = static_cast<int>(fit.value().verdict.tier);
    const auto& classes = fit.value().most_classes;
    key.carbon = score_or_cap(
        arise::predict::score_carbons(molecule, perception, classes, carbon, *tables.carbon), cap);
    if (!hsqc.empty()) {
        arise::predict::HsqcScoreOptions options;
        options.fit_carbon_offset = true;  // B2
        key.hsqc = score_or_cap(arise::predict::score_hsqc(molecule, perception, classes, hsqc,
                                                           *tables.carbon, *tables.proton, options),
                                cap);
    }
    const auto predictions = arise::predict::predict_carbon_shifts(
        molecule, perception, *tables.proton, arise::predict::ProtonScoreOptions{}.predict);
    for (std::size_t variant = 0; variant < key.proton.size(); ++variant) {
        key.proton[variant] =
            score_or_cap(arise::predict::score_protons(molecule, classes, predictions, protons,
                                                       p1h_options(variant)),
                         cap);
    }
    return key;
}

// One ranked case: worst-case ranks under every ordering, and H2's mid-ranks (the tier alone,
// then the 1H score alone under each variant).
struct ProtonCaseRanks {
    std::string id;
    bool tuning = false;
    std::string formula;
    std::size_t candidates = 0;
    std::size_t peaks = 0;
    std::size_t with_integral = 0;
    std::vector<std::size_t> ranks;
    std::array<double, 5> mid{};
};

ProtonCaseRanks ranks_of(const std::vector<P1hKey>& keys, const std::vector<std::size_t>& truth,
                         const std::vector<P1hOrdering>& orderings) {
    ProtonCaseRanks ranked;
    ranked.candidates = keys.size();
    for (const auto& ordering : orderings) {
        ranked.ranks.push_back(static_cast<std::size_t>(p1h_rank(keys, truth, ordering, false)));
    }
    ranked.mid[0] = p1h_rank(keys, truth, orderings[kP1hTierAlone], true);
    for (std::size_t variant = 0; variant < kP1hVariants.size(); ++variant) {
        ranked.mid[1 + variant] = p1h_rank(keys, truth, orderings[kP1hProtonAlone + variant], true);
    }
    return ranked;
}

std::optional<ProtonCaseRanks> rank_proton_case(
    const ProtonCase& one, const std::vector<Candidate>& candidates,
    const std::vector<std::vector<std::uint64_t>>& structures, const ScoringTables& tables,
    const std::vector<P1hOrdering>& orderings, ProtonSkips& skips) {
    std::vector<P1hKey> keys;
    std::vector<std::size_t> truth;
    for (std::size_t i = 0; i < candidates.size(); ++i) {
        if (candidates[i].composition != one.spectra.composition) {
            continue;
        }
        if (structures[i] == one.spectra.structure) {
            truth.push_back(keys.size());
        }
        keys.push_back(p1h_key(candidates[i].molecule, one.spectra.carbon, one.spectra.hsqc,
                               one.protons, tables));
    }
    if (truth.empty()) {
        ++skips.p4.truth_missing;
        return std::nullopt;
    }
    skips.p4.several_truths += truth.size() > 1 ? 1U : 0U;
    auto ranked = ranks_of(keys, truth, orderings);
    ranked.id = one.spectra.id;
    ranked.tuning = one.spectra.tuning;
    ranked.formula = one.spectra.formula;
    ranked.peaks = one.protons.size();
    ranked.with_integral = static_cast<std::size_t>(
        std::count_if(one.protons.begin(), one.protons.end(),
                      [](const arise::io::ObservedPeak& p) { return p.integral.has_value(); }));
    return ranked;
}

// Ranks every case, formula by formula, reading each snapshot answer once; with a
// `formula_limit`, only that many formulas.
std::vector<ProtonCaseRanks> rank_proton_cases(const std::vector<ProtonCase>& cases,
                                               const std::string& dir, const ScoringTables& tables,
                                               const std::vector<P1hOrdering>& orderings,
                                               std::size_t formula_limit, ProtonSkips& skips) {
    std::map<std::string, std::vector<const ProtonCase*>, std::less<>> by_formula;
    for (const auto& one : cases) {
        by_formula[one.spectra.formula].push_back(&one);
    }
    std::vector<ProtonCaseRanks> ranked;
    std::size_t done = 0;
    for (const auto& [formula, mine] : by_formula) {
        if (formula_limit > 0 && done++ >= formula_limit) {
            break;
        }
        std::string path = dir;
        path.append("/csv/").append(formula).append(".csv");
        const auto csv = read_text_file(path);
        EXPECT_FALSE(csv.empty()) << "no snapshot answer for " << formula;
        const auto candidates = imported_candidates(csv);
        std::vector<std::vector<std::uint64_t>> structures;
        structures.reserve(candidates.size());
        for (const auto& candidate : candidates) {
            structures.push_back(structure_of(candidate.molecule));
        }
        for (const auto* one : mine) {
            auto ranks = rank_proton_case(*one, candidates, structures, tables, orderings, skips);
            if (ranks) {
                ranked.push_back(std::move(*ranks));
            }
        }
    }
    return ranked;
}

// The combined ordering the tuning half chooses (the method's rule): the lowest median rank,
// then more ranked first, then the earliest listed (I2 before I1, O1 before O2, smaller v).
std::size_t chosen_p1h_ordering(const std::vector<ProtonCaseRanks>& cases) {
    std::size_t best = kP1hFirstCombined;
    std::pair<std::size_t, long long> best_key{};
    for (std::size_t i = kP1hFirstCombined; i < kP1hFirstCombined + kP1hCombined; ++i) {
        const auto [median, first] = median_and_first(ranks_under(cases, true, i));
        const std::pair<std::size_t, long long> key{median, -static_cast<long long>(first)};
        if (i == kP1hFirstCombined || key < best_key) {
            best = i;
            best_key = key;
        }
    }
    return best;
}

std::vector<double> p1h_mid_ranks(const std::vector<ProtonCaseRanks>& cases, bool tuning,
                                  std::size_t which) {
    std::vector<double> ranks;
    for (const auto& one : cases) {
        if (one.tuning == tuning) {
            ranks.push_back(one.mid[which]);
        }
    }
    return ranks;
}

void write_proton_case_ranks(const std::vector<ProtonCaseRanks>& cases,
                             const std::vector<P1hOrdering>& orderings, const std::string& path) {
    std::ofstream out(path);
    out << "# The 1D 1H score's ranking on BMRB: the true structure's worst-case rank per case and "
           "ordering, then H2's mid-ranks (docs/methods/p1h_scoring.md).\n"
           "case\thalf\tformula\tcandidates\t1H peaks\twith an integral";
    for (const auto& ordering : orderings) {
        out << '\t' << ordering.name;
    }
    out << "\tmid-rank: carbon-fit tier alone";
    for (const auto* variant : kP1hVariants) {
        out << "\tmid-rank: 1H alone, " << variant;
    }
    out << '\n';
    for (const auto& one : cases) {
        out << one.id << '\t' << (one.tuning ? "tuning" : "held-out") << '\t' << one.formula << '\t'
            << one.candidates << '\t' << one.peaks << '\t' << one.with_integral;
        for (const auto rank : one.ranks) {
            out << '\t' << rank;
        }
        for (const auto rank : one.mid) {
            out << '\t' << rank;
        }
        out << '\n';
    }
    EXPECT_TRUE(out.good()) << path;
}

void print_proton_results(const std::vector<ProtonCaseRanks>& ranked,
                          const std::vector<P1hOrdering>& orderings, std::size_t chosen) {
    std::cout << "[ 1H score, BMRB ] tuning half (odd):\n";
    for (std::size_t i = 0; i < kP1hFirstCombined + kP1hCombined; ++i) {
        std::cout << "  " << orderings[i].name << ": " << rank_summary(ranks_under(ranked, true, i))
                  << "\n";
    }
    const std::size_t variant = orderings[chosen].variant;
    const std::size_t alone = kP1hProtonAlone + variant;
    const std::size_t with_hsqc = kP1hFirstWithHsqc + (chosen - kP1hFirstCombined);
    std::cout << "[ 1H score, BMRB ] chosen on the tuning half: " << orderings[chosen].name
              << "\n[ 1H score, BMRB ] held-out half (even):\n";
    for (const auto i : {kP1hTierAlone, kP1hCarbonAlone, alone, chosen, kP1hHsqcBase, with_hsqc}) {
        std::cout << "  " << orderings[i].name << ": "
                  << rank_summary(ranks_under(ranked, false, i)) << "\n";
    }
    std::cout << "  H1, 13C alone -> " << orderings[chosen].name << ": "
              << paired_with_p(ranks_under(ranked, false, kP1hCarbonAlone),
                               ranks_under(ranked, false, chosen))
              << "\n  H2 (mid-ranks), carbon-fit tier alone -> " << orderings[alone].name << ": "
              << paired_with_p(p1h_mid_ranks(ranked, false, 0),
                               p1h_mid_ranks(ranked, false, 1 + variant))
              << "\n  described, " << orderings[kP1hHsqcBase].name << " -> "
              << orderings[with_hsqc].name << ": "
              << paired_with_p(ranks_under(ranked, false, kP1hHsqcBase),
                               ranks_under(ranked, false, with_hsqc))
              << "\n";
}

// The secondary set's 1D 1H list: one peak per distinct 1H shift of the record's carbons with
// hydrogens, with their hydrogens as its integral; none when one of them has no 1H shift.
std::optional<std::vector<arise::io::ObservedPeak>> rebuilt_protons(
    const arise::chem::Molecule& molecule, const arise::tools::ShiftRecord& proton) {
    std::map<double, int> hydrogens;
    for (std::size_t atom = 0; atom < molecule.atoms().size(); ++atom) {
        if (molecule.atoms()[atom].element != arise::chem::Element::C ||
            molecule.hydrogen_count(atom) == 0) {
            continue;
        }
        const auto h = proton.shifts[atom];
        if (!h) {
            return std::nullopt;
        }
        hydrogens[*h] += molecule.hydrogen_count(atom);
    }
    std::vector<arise::io::ObservedPeak> peaks;
    peaks.reserve(hydrogens.size());
    for (const auto& [shift, count] : hydrogens) {
        peaks.push_back({.shift = arise::core::Ppm{shift}, .integral = static_cast<double>(count)});
    }
    return peaks;
}

// One P2b record's ranks under `used` (with H2's mid-ranks under its first and third), or none
// (counted in `skips`) when it cannot be ranked.
std::optional<ProtonCaseRanks> rank_proton_secondary(
    const BenchmarkRecord& record,
    const std::map<long long, const arise::tools::ShiftRecord*>& protons,
    const std::array<Trained, 2>& carbon_tables, const std::array<Trained, 2>& proton_tables,
    const std::vector<P1hOrdering>& used, SecondarySkips& skips) {
    const auto& match = record.match;
    const auto found = protons.find(match.record->id);
    if (found == protons.end() || found->second->smiles != match.record->smiles) {
        ++skips.no_proton_record;
        return std::nullopt;
    }
    const auto peaks = rebuilt_protons(match.molecule, *found->second);
    if (!peaks || peaks->empty()) {
        ++skips.partly_assigned;
        return std::nullopt;
    }
    const auto half = static_cast<std::size_t>(1 - (match.record->id % 2));
    if (proton_tables[half].structures.contains(structure_of(match.molecule))) {
        ++skips.seen_in_training;
        return std::nullopt;
    }
    const ScoringTables tables{
        .carbon = &carbon_tables[half].table,
        .proton = &proton_tables[half].table,
    };
    const auto carbon = without_dept(match.peaks);
    std::vector<P1hKey> keys;
    std::vector<std::size_t> truth;
    for (const auto& candidate : *record.candidates) {
        if (candidate.composition != match.truth->composition) {
            continue;
        }
        if (candidate.smiles == match.truth->smiles) {
            truth.push_back(keys.size());
        }
        keys.push_back(p1h_key(candidate.molecule, carbon, {}, *peaks, tables));
    }
    EXPECT_FALSE(truth.empty()) << match.truth->smiles;
    if (truth.empty()) {
        return std::nullopt;
    }
    auto ranks = ranks_of(keys, truth, used);
    ranks.mid = {
        p1h_rank(keys, truth, used[0], true),
        p1h_rank(keys, truth, used[2], true),
    };
    return ranks;
}

void print_proton_secondary(const std::vector<ProtonCaseRanks>& ranked,
                            const std::vector<P1hOrdering>& used) {
    std::array<std::vector<std::size_t>, 4> ranks;
    std::array<std::vector<double>, 2> mid;
    for (const auto& one : ranked) {
        for (std::size_t i = 0; i < ranks.size(); ++i) {
            ranks[i].push_back(one.ranks[i]);
        }
        mid[0].push_back(one.mid[0]);
        mid[1].push_back(one.mid[1]);
    }
    for (std::size_t i = 0; i < used.size(); ++i) {
        std::cout << "  " << used[i].name << ": " << rank_summary(ranks[i]) << "\n";
    }
    std::cout << "  13C alone -> " << used[3].name << ": " << paired_with_p(ranks[1], ranks[3])
              << "\n  (mid-ranks) tier alone -> " << used[2].name << ": "
              << paired_with_p(mid[0], mid[1]) << "\n";
}

// The secondary set (a description): P2b records with a rebuilt 1D 1H list, two-fold tables as
// P4's secondary set, ranked with BMRB's chosen variant and weight.
void run_proton_secondary(const std::vector<P1hOrdering>& orderings, std::size_t chosen, bool dry) {
    const std::array<Trained, 2> carbon_tables = {train_on(0), train_on(1)};
    std::size_t unused = 0;
    const std::array<Trained, 2> proton_tables = {
        train_from(proton_records(), 0, {}, unused),
        train_from(proton_records(), 1, {}, unused),
    };
    std::map<std::string, std::vector<Candidate>, std::less<>> by_formula;
    for (const auto& [formula, section] : benchmark_sections()) {
        by_formula.emplace(formula, cleaned_candidates(section));
    }
    Skipped skipped;
    const auto records = benchmark_records(by_formula, carbon_tables, skipped);
    const auto protons = by_id(proton_records());
    const std::vector<P1hOrdering> used = {
        orderings[kP1hTierAlone],
        orderings[kP1hCarbonAlone],
        orderings[kP1hProtonAlone + orderings[chosen].variant],
        orderings[chosen],
    };
    SecondarySkips skips;
    std::vector<ProtonCaseRanks> ranked;
    for (const auto& record : records) {
        auto ranks =
            rank_proton_secondary(record, protons, carbon_tables, proton_tables, used, skips);
        if (ranks) {
            ranked.push_back(std::move(*ranks));
        }
    }
    std::cout << "[ 1H score, P2b rebuilt 1H ] " << ranked.size() << " of " << records.size()
              << " P2b records ranked; not ranked: " << skips.no_proton_record << " no 1H record, "
              << skips.partly_assigned << " a carbon with hydrogens without a 1H shift, "
              << skips.seen_in_training << " structure in the 1H table's training half\n";
    ASSERT_FALSE(ranked.empty());
    if (!dry) {
        print_proton_secondary(ranked, used);
    }
}

// BMRB: P4 part C2's cases and tables (the 13C extract filled from the NMRexp labels, and the 1H
// table, both without BMRB structures), with each case's 1D 1H list. Returns the choice.
std::size_t run_bmrb_protons(const std::string& dir,
                             const std::set<std::string, std::less<>>& formulas, std::size_t dry) {
    const auto& all = arise::test::bmrb_cases();
    const auto excluded = bmrb_structures(all);
    std::size_t unused = 0;
    const auto base = train_from(extract_records(), std::nullopt, excluded, unused);
    const auto filler = train_from(nmrexp_label_records(), std::nullopt, excluded, unused);
    const auto carbon = base.table.filled_from(filler.table);
    const auto proton = train_from(proton_records(), std::nullopt, excluded, unused);
    ProtonSkips skips;
    std::vector<ProtonCase> cases;
    for (const auto& one : all) {
        auto ready = bmrb_proton_case(one, formulas, skips);
        if (ready) {
            cases.push_back(std::move(*ready));
        }
    }
    const auto orderings = p1h_orderings();
    const auto ranked = rank_proton_cases(cases, dir, {.carbon = &carbon, .proton = &proton.table},
                                          orderings, dry, skips);
    const auto tuning = static_cast<std::size_t>(std::count_if(
        ranked.begin(), ranked.end(), [](const ProtonCaseRanks& c) { return c.tuning; }));
    std::cout << "[ 1H score, BMRB ] " << all.size() << " cases; ranked " << ranked.size() << " ("
              << tuning << " tuning, " << ranked.size() - tuning
              << " held out); not ranked: " << skips.p4.no_carbon_list << " no 13C list, "
              << skips.p4.no_hsqc_list << " no HSQC list, " << skips.no_proton_list
              << " no 1H list, " << skips.p4.unreadable << " structure not read, "
              << skips.p4.no_snapshot << " formula without a snapshot, " << skips.outside_windows
              << " a list outside the reader windows, " << skips.p4.truth_missing
              << " true structure not among the cleaned candidates; " << skips.p4.several_truths
              << " ranked with several true candidates\n";
    if (dry > 0) {
        return kP1hFirstCombined;
    }
    EXPECT_GT(tuning, 0U);
    EXPECT_GT(ranked.size(), tuning);
    if (tuning == 0 || ranked.size() == tuning) {
        return kP1hFirstCombined;
    }
    if (const char* out = std::getenv("ARISE_P1H_OUT_DIR")) {  // NOLINT(concurrency-mt-unsafe)
        write_proton_case_ranks(ranked, orderings, std::string{out} + "/bmrb_cases.tsv");
    }
    const auto chosen = chosen_p1h_ordering(ranked);
    print_proton_results(ranked, orderings, chosen);
    return chosen;
}
#endif

// A report, not a check (docs/methods/p1h_scoring.md, every detail fixed before any result):
// the true structure's rank among its formula's PubChem candidates (snapshot release
// pubchem-snapshots-2026-12-10), ordered by the carbon-fit tier, then 13C alone, the 1D 1H score
// alone, or 13C + v x 1H; v and the variant are chosen on BMRB's odd half and scored once on its
// even half. Also described: the same with 13C + 2 x HSQC as the base, and P2b records with a
// rebuilt 1H list. Needs the unpacked release: ARISE_SNAPSHOT_DIR=<dir> (see
// .github/workflows/p1h-ranking.yml), skipped without it. ARISE_P1H_OUT_DIR=<dir> also writes
// every BMRB case's ranks; ARISE_P1H_DRY_FORMULAS=<n> ranks the first n BMRB formulas and prints
// counts only.
TEST(CarbonFitReference, DISABLED_ProtonScoreRanking) {
#ifdef __EMSCRIPTEN__
    GTEST_SKIP() << "measured natively over the snapshot release";
#else
    const char* dir_text = std::getenv("ARISE_SNAPSHOT_DIR");  // NOLINT(concurrency-mt-unsafe)
    if (dir_text == nullptr) {
        GTEST_SKIP() << "set ARISE_SNAPSHOT_DIR to the unpacked snapshot release";
    }
    const std::string dir{dir_text};
    const auto formulas = snapshot_formulas(dir);
    ASSERT_FALSE(formulas.empty()) << "no manifest in " << dir;
    const std::size_t dry = env_count("ARISE_P1H_DRY_FORMULAS");
    const auto chosen = run_bmrb_protons(dir, formulas, dry);
    run_proton_secondary(p1h_orderings(), chosen, dry > 0);
#endif
}

// ---- The 1D 1H score on top of the page's full key (docs/methods/p1h_full_key.md) -----------

#ifndef __EMSCRIPTEN__
// The page's key (src/pipeline/pipeline.cpp): 13C + 2 x HSQC (B2) + 0.5 x HMBC, the HMBC scored
// with a four-bond cost of 0.5; and p1h_scoring.md's chosen 1H variant.
constexpr double kFullKeyHmbcWeight = 0.5;
constexpr double kFullKeyFourBond = 0.5;
constexpr std::size_t kFullKeyVariant = 2;  // I2 O1
constexpr std::array<std::pair<double, const char*>, 4> kFullKeyWeights = {
    std::pair{0.5, "0.5"},
    std::pair{1.0, "1"},
    std::pair{2.0, "2"},
    std::pair{4.0, "4"},
};
constexpr std::size_t kFullKeyBase = 0;

// The page's key from a candidate's scores; the HMBC term only when it has an HMBC score.
double full_key_base(double carbon, double hsqc, std::optional<double> hmbc) {
    return carbon + (kBaseHsqcWeight * hsqc) + (kFullKeyHmbcWeight * hmbc.value_or(0.0));
}

// The method's orderings, as P1hOrderings over a P1hKey whose `carbon` holds the page's whole
// key and whose 1H score of kFullKeyVariant is the candidate's: the key alone, then the key +
// v x 1H for each v, smaller v first.
std::vector<P1hOrdering> full_key_orderings() {
    const std::string base = "13C + 2 x HSQC + 0.5 x HMBC";
    std::vector<P1hOrdering> orderings = {
        {.name = base, .carbon = 1, .hsqc = 0, .proton = 0, .variant = kFullKeyVariant},
    };
    for (const auto& [v, label] : kFullKeyWeights) {
        orderings.push_back({
            .name = base + " + " + label + " x 1H, " + kP1hVariants[kFullKeyVariant],
            .carbon = 1,
            .hsqc = 0,
            .proton = v,
            .variant = kFullKeyVariant,
        });
    }
    return orderings;
}

// A case ready to rank: the 1H ranking's case, plus its HMBC cross peaks' partners (empty when
// the case has no HMBC list it can use).
struct FullKeyCase {
    ProtonCase proton;
    std::vector<arise::hmbc::CrossPeakPartners> partners;
};

struct FullKeySkips {
    ProtonSkips p1h;
    std::size_t hmbc_outside_windows = 0;  // ranked without its HMBC list
};

std::optional<FullKeyCase> full_key_case(const arise::test::BmrbCase& one,
                                         const std::set<std::string, std::less<>>& formulas,
                                         FullKeySkips& skips) {
    auto proton = bmrb_proton_case(one, formulas, skips.p1h);
    if (!proton) {
        return std::nullopt;
    }
    FullKeyCase ready{.proton = std::move(*proton), .partners = {}};
    const auto hmbc = listed_cross_peaks(one, "HMBC");
    if (hmbc.empty()) {
        return ready;
    }
    if (!inside_reader_windows({}, {}, hmbc)) {
        ++skips.hmbc_outside_windows;
        return ready;
    }
    auto partners =
        arise::hmbc::find_partners(hmbc, ready.proton.spectra.hsqc, ready.proton.spectra.carbon);
    if (!partners) {
        ADD_FAILURE() << one.entry << ": " << partners.error().message;
        return std::nullopt;
    }
    ready.partners = std::move(partners).value();
    return ready;
}

// One candidate's key: the page's key in `carbon` and its 1H score in `proton[kFullKeyVariant]`.
P1hKey full_key(const arise::chem::Molecule& molecule, const FullKeyCase& one,
                const ScoringTables& tables) {
    const double cap = arise::predict::ScoreOptions{}.cap;
    P1hKey key{.tier = 0, .carbon = cap * (1 + kBaseHsqcWeight), .hsqc = 0, .proton = {}};
    key.proton.fill(cap);
    const auto& spectra = one.proton.spectra;
    const arise::chem::Perception perception{molecule};
    const auto fit = arise::filter::check_carbon_fit(molecule, perception, spectra.carbon);
    if (!fit) {
        ADD_FAILURE() << fit.error().message;
        return key;
    }
    key.tier = static_cast<int>(fit.value().verdict.tier);
    const auto& classes = fit.value().most_classes;
    const auto carbon = arise::predict::score_carbons(molecule, perception, classes, spectra.carbon,
                                                      *tables.carbon);
    arise::predict::HsqcScoreOptions options;
    options.fit_carbon_offset = true;  // B2
    const auto hsqc = arise::predict::score_hsqc(molecule, perception, classes, spectra.hsqc,
                                                 *tables.carbon, *tables.proton, options);
    if (!carbon || !hsqc) {
        ADD_FAILURE() << spectra.id << ": a 13C or HSQC score failed";
        return key;
    }
    std::optional<double> hmbc;
    if (!one.partners.empty()) {
        arise::predict::HmbcScoreOptions hmbc_options;
        hmbc_options.four_bond = kFullKeyFourBond;
        const auto scored = arise::predict::score_hmbc(molecule, carbon.value(), hsqc.value(),
                                                       one.partners, hmbc_options);
        if (!scored) {
            ADD_FAILURE() << spectra.id << ": " << scored.error().message;
        } else {
            hmbc = scored.value().score;
        }
    }
    key.carbon = full_key_base(carbon.value().score, hsqc.value().score, hmbc);
    const auto predictions = arise::predict::predict_carbon_shifts(
        molecule, perception, *tables.proton, arise::predict::ProtonScoreOptions{}.predict);
    key.proton[kFullKeyVariant] = score_or_cap(
        arise::predict::score_protons(molecule, classes, predictions, one.proton.protons,
                                      p1h_options(kFullKeyVariant)),
        cap);
    return key;
}

// One ranked case: worst-case ranks under every ordering of full_key_orderings().
struct FullKeyCaseRanks {
    std::string id;
    bool tuning = false;
    std::string formula;
    std::size_t candidates = 0;
    bool hmbc = false;  // whether the case has an HMBC list it uses
    std::vector<std::size_t> ranks;
};

std::optional<FullKeyCaseRanks> rank_full_key_case(
    const FullKeyCase& one, const std::vector<Candidate>& candidates,
    const std::vector<std::vector<std::uint64_t>>& structures, const ScoringTables& tables,
    const std::vector<P1hOrdering>& orderings, FullKeySkips& skips) {
    const auto& spectra = one.proton.spectra;
    std::vector<P1hKey> keys;
    std::vector<std::size_t> truth;
    for (std::size_t i = 0; i < candidates.size(); ++i) {
        if (candidates[i].composition != spectra.composition) {
            continue;
        }
        if (structures[i] == spectra.structure) {
            truth.push_back(keys.size());
        }
        keys.push_back(full_key(candidates[i].molecule, one, tables));
    }
    if (truth.empty()) {
        ++skips.p1h.p4.truth_missing;
        return std::nullopt;
    }
    skips.p1h.p4.several_truths += truth.size() > 1 ? 1U : 0U;
    FullKeyCaseRanks ranked{
        .id = spectra.id,
        .tuning = spectra.tuning,
        .formula = spectra.formula,
        .candidates = keys.size(),
        .hmbc = !one.partners.empty(),
        .ranks = {},
    };
    for (const auto& ordering : orderings) {
        ranked.ranks.push_back(static_cast<std::size_t>(p1h_rank(keys, truth, ordering, false)));
    }
    return ranked;
}

// Ranks every case, formula by formula, reading each snapshot answer once; with a
// `formula_limit`, only that many formulas.
std::vector<FullKeyCaseRanks> rank_full_key_cases(const std::vector<FullKeyCase>& cases,
                                                  const std::string& dir,
                                                  const ScoringTables& tables,
                                                  const std::vector<P1hOrdering>& orderings,
                                                  std::size_t formula_limit, FullKeySkips& skips) {
    std::map<std::string, std::vector<const FullKeyCase*>, std::less<>> by_formula;
    for (const auto& one : cases) {
        by_formula[one.proton.spectra.formula].push_back(&one);
    }
    std::vector<FullKeyCaseRanks> ranked;
    std::size_t done = 0;
    for (const auto& [formula, mine] : by_formula) {
        if (formula_limit > 0 && done++ >= formula_limit) {
            break;
        }
        std::string path = dir;
        path.append("/csv/").append(formula).append(".csv");
        const auto csv = read_text_file(path);
        EXPECT_FALSE(csv.empty()) << "no snapshot answer for " << formula;
        const auto candidates = imported_candidates(csv);
        std::vector<std::vector<std::uint64_t>> structures;
        structures.reserve(candidates.size());
        for (const auto& candidate : candidates) {
            structures.push_back(structure_of(candidate.molecule));
        }
        for (const auto* one : mine) {
            auto ranks = rank_full_key_case(*one, candidates, structures, tables, orderings, skips);
            if (ranks) {
                ranked.push_back(std::move(*ranks));
            }
        }
    }
    return ranked;
}

// The v the tuning half chooses (the method's rule): the lowest median rank among the key + v x
// 1H orderings, then more ranked first, then the smaller v.
std::size_t chosen_full_key(const std::vector<FullKeyCaseRanks>& cases) {
    std::size_t best = kFullKeyBase + 1;
    std::pair<std::size_t, long long> best_key{};
    for (std::size_t i = kFullKeyBase + 1; i <= kFullKeyWeights.size(); ++i) {
        const auto [median, first] = median_and_first(ranks_under(cases, true, i));
        const std::pair<std::size_t, long long> key{median, -static_cast<long long>(first)};
        if (i == kFullKeyBase + 1 || key < best_key) {
            best = i;
            best_key = key;
        }
    }
    return best;
}

// One half's ranks under `ordering`: of the cases with an HMBC list (`hmbc` true), of those
// without (false), or of all.
std::vector<std::size_t> full_key_ranks(const std::vector<FullKeyCaseRanks>& cases, bool tuning,
                                        std::size_t ordering, std::optional<bool> hmbc) {
    std::vector<std::size_t> ranks;
    for (const auto& one : cases) {
        if (one.tuning == tuning && (!hmbc || one.hmbc == *hmbc)) {
            ranks.push_back(one.ranks[ordering]);
        }
    }
    return ranks;
}

void write_full_key_case_ranks(const std::vector<FullKeyCaseRanks>& cases,
                               const std::vector<P1hOrdering>& orderings, const std::string& path) {
    std::ofstream out(path);
    out << "# The 1D 1H score on top of the page's full key, BMRB: the true structure's worst-case "
           "rank per case and ordering (docs/methods/p1h_full_key.md).\n"
           "case\thalf\tformula\tcandidates\tHMBC list used";
    for (const auto& ordering : orderings) {
        out << '\t' << ordering.name;
    }
    out << '\n';
    for (const auto& one : cases) {
        out << one.id << '\t' << (one.tuning ? "tuning" : "held-out") << '\t' << one.formula << '\t'
            << one.candidates << '\t' << (one.hmbc ? "yes" : "no");
        for (const auto rank : one.ranks) {
            out << '\t' << rank;
        }
        out << '\n';
    }
    EXPECT_TRUE(out.good()) << path;
}

// The key against the key + v x 1H on one half: all cases, then with and without an HMBC list.
void print_full_key_half(const std::vector<FullKeyCaseRanks>& ranked,
                         const std::vector<P1hOrdering>& orderings, std::size_t chosen,
                         bool tuning) {
    const std::array<std::pair<std::optional<bool>, const char*>, 3> splits = {
        std::pair{std::optional<bool>{}, "all cases"},
        std::pair{std::optional<bool>{true}, "with an HMBC list"},
        std::pair{std::optional<bool>{false}, "without an HMBC list"},
    };
    for (const auto& [hmbc, label] : splits) {
        const auto base = full_key_ranks(ranked, tuning, kFullKeyBase, hmbc);
        const auto with_protons = full_key_ranks(ranked, tuning, chosen, hmbc);
        if (base.empty()) {
            std::cout << "  " << label << ": none\n";
            continue;
        }
        std::cout << "  " << label << ":\n    " << orderings[kFullKeyBase].name << ": "
                  << rank_summary(base) << "\n    " << orderings[chosen].name << ": "
                  << rank_summary(with_protons) << "\n    " << orderings[kFullKeyBase].name
                  << " -> " << orderings[chosen].name << ": " << paired_with_p(base, with_protons)
                  << "\n";
    }
}

void print_full_key_results(const std::vector<FullKeyCaseRanks>& ranked,
                            const std::vector<P1hOrdering>& orderings, std::size_t chosen) {
    std::cout << "[ 1H on the full key, BMRB ] tuning half (odd):\n";
    for (std::size_t i = 0; i < orderings.size(); ++i) {
        std::cout << "  " << orderings[i].name << ": "
                  << rank_summary(full_key_ranks(ranked, true, i, std::nullopt)) << "\n";
    }
    std::cout << "[ 1H on the full key, BMRB ] chosen on the tuning half: "
              << orderings[chosen].name << "\n[ 1H on the full key, BMRB ] tuning half, split:\n";
    print_full_key_half(ranked, orderings, chosen, true);
    std::cout << "[ 1H on the full key, BMRB ] held-out half (even; H3 as a description, the "
                 "method's Changes 1):\n";
    print_full_key_half(ranked, orderings, chosen, false);
}

// The method's cases (p1h_scoring.md's BMRB cases and tables, with each case's HMBC list where
// it has one), ranked by the page's key and the key + v x 1H.
void run_full_key(const std::string& dir, const std::set<std::string, std::less<>>& formulas,
                  std::size_t dry) {
    const auto& all = arise::test::bmrb_cases();
    const auto excluded = bmrb_structures(all);
    std::size_t unused = 0;
    const auto base = train_from(extract_records(), std::nullopt, excluded, unused);
    const auto filler = train_from(nmrexp_label_records(), std::nullopt, excluded, unused);
    const auto carbon = base.table.filled_from(filler.table);
    const auto proton = train_from(proton_records(), std::nullopt, excluded, unused);
    FullKeySkips skips;
    std::vector<FullKeyCase> cases;
    for (const auto& one : all) {
        auto ready = full_key_case(one, formulas, skips);
        if (ready) {
            cases.push_back(std::move(*ready));
        }
    }
    const auto orderings = full_key_orderings();
    const auto ranked = rank_full_key_cases(
        cases, dir, {.carbon = &carbon, .proton = &proton.table}, orderings, dry, skips);
    const auto count = [&](bool tuning, std::optional<bool> hmbc) {
        return full_key_ranks(ranked, tuning, kFullKeyBase, hmbc).size();
    };
    const auto& p4 = skips.p1h.p4;
    std::cout << "[ 1H on the full key, BMRB ] " << all.size() << " cases; ranked " << ranked.size()
              << " (" << count(true, std::nullopt) << " tuning, of them " << count(true, true)
              << " with an HMBC list; " << count(false, std::nullopt) << " held out, of them "
              << count(false, true) << " with an HMBC list); " << skips.hmbc_outside_windows
              << " ranked without their HMBC list, outside the reader windows; not ranked: "
              << p4.no_carbon_list << " no 13C list, " << p4.no_hsqc_list << " no HSQC list, "
              << skips.p1h.no_proton_list << " no 1H list, " << p4.unreadable
              << " structure not read, " << p4.no_snapshot << " formula without a snapshot, "
              << skips.p1h.outside_windows << " a list outside the reader windows, "
              << p4.truth_missing << " true structure not among the cleaned candidates; "
              << p4.several_truths << " ranked with several true candidates\n";
    if (dry > 0) {
        return;
    }
    ASSERT_GT(count(true, std::nullopt), 0U);
    ASSERT_GT(count(false, std::nullopt), 0U);
    if (const char* out = std::getenv("ARISE_P1H_OUT_DIR")) {  // NOLINT(concurrency-mt-unsafe)
        write_full_key_case_ranks(ranked, orderings, std::string{out} + "/full_key_cases.tsv");
    }
    print_full_key_results(ranked, orderings, chosen_full_key(ranked));
}
#endif

// A report, not a check (docs/methods/p1h_full_key.md, every detail fixed before any result):
// the true structure's rank among its formula's PubChem candidates (snapshot release
// pubchem-snapshots-2026-12-10), ordered by the carbon-fit tier, then the page's key (13C +
// 2 x HSQC + 0.5 x HMBC) or the key + v x 1H (I2 O1); v is chosen on BMRB's odd half and the
// even half is described (the method's Changes 1). Needs ARISE_SNAPSHOT_DIR=<dir> (see
// .github/workflows/p1h-ranking.yml), skipped without it; ARISE_P1H_OUT_DIR=<dir> also writes
// every case's ranks; ARISE_P1H_DRY_FORMULAS=<n> ranks the first n formulas and prints counts
// only.
TEST(CarbonFitReference, DISABLED_ProtonScoreFullKey) {
#ifdef __EMSCRIPTEN__
    GTEST_SKIP() << "measured natively over the snapshot release";
#else
    const char* dir_text = std::getenv("ARISE_SNAPSHOT_DIR");  // NOLINT(concurrency-mt-unsafe)
    if (dir_text == nullptr) {
        GTEST_SKIP() << "set ARISE_SNAPSHOT_DIR to the unpacked snapshot release";
    }
    const std::string dir{dir_text};
    const auto formulas = snapshot_formulas(dir);
    ASSERT_FALSE(formulas.empty()) << "no manifest in " << dir;
    run_full_key(dir, formulas, env_count("ARISE_P1H_DRY_FORMULAS"));
#endif
}

// ---- The 1D 1H ranking, checks of its helpers (docs/methods/p1h_scoring.md) ----------------

// The orderings are the method's: the tier alone, 13C alone, 1H alone under each variant, the
// 12-setting grid in the choice's tie-break order (I2 before I1, O1 before O2, smaller v), then
// the described HSQC base and its grid.
#ifndef __EMSCRIPTEN__
void expect_p1h_names(const std::vector<P1hOrdering>& orderings) {
    const std::vector<std::pair<std::size_t, std::string_view>> expected = {
        {kP1hTierAlone, "carbon-fit tier alone"},
        {kP1hCarbonAlone, "13C alone"},
        {kP1hProtonAlone + 3, "1H alone, I2 O2"},
        {kP1hFirstCombined, "13C + 0.5 x 1H, I2 O1"},
        {kP1hFirstCombined + 2, "13C + 2 x 1H, I2 O1"},
        {kP1hFirstCombined + 3, "13C + 0.5 x 1H, I2 O2"},
        {kP1hFirstCombined + 6, "13C + 0.5 x 1H, I1 O1"},
        {kP1hFirstCombined + 11, "13C + 2 x 1H, I1 O2"},
        {kP1hHsqcBase, "13C + 2 x HSQC, B2"},
        {kP1hFirstWithHsqc, "13C + 2 x HSQC, B2 + 0.5 x 1H, I2 O1"},
    };
    for (const auto& [index, name] : expected) {
        EXPECT_EQ(orderings[index].name, name) << "ordering " << index;
    }
}

// Each HSQC-based setting repeats the plain grid's weight and variant, with 2 x HSQC added.
void expect_p1h_hsqc_grid(const std::vector<P1hOrdering>& orderings) {
    for (std::size_t i = 0; i < kP1hCombined; ++i) {
        const auto& plain = orderings[kP1hFirstCombined + i];
        const auto& with_hsqc = orderings[kP1hFirstWithHsqc + i];
        EXPECT_EQ(plain.hsqc, 0.0);
        EXPECT_EQ(with_hsqc.hsqc, 2.0);
        EXPECT_EQ(plain.proton, with_hsqc.proton);
        EXPECT_EQ(plain.variant, with_hsqc.variant);
    }
}
#endif

TEST(CarbonFitReference, P1hOrderingsAreTheMethodsGrid) {
#ifdef __EMSCRIPTEN__
    GTEST_SKIP() << "the 1H ranking report runs natively";
#else
    const auto orderings = p1h_orderings();
    ASSERT_EQ(orderings.size(), kP1hFirstWithHsqc + kP1hCombined);
    expect_p1h_names(orderings);
    expect_p1h_hsqc_grid(orderings);
#endif
}

// Variant v uses integrals from index 2 (I2) and the offset at odd indices (O2).
TEST(CarbonFitReference, P1hVariantsAreTheMethods) {
#ifdef __EMSCRIPTEN__
    GTEST_SKIP() << "the 1H ranking report runs natively";
#else
    EXPECT_EQ(kP1hVariants, (std::array<const char*, 4>{"I1 O1", "I1 O2", "I2 O1", "I2 O2"}));
    EXPECT_FALSE(p1h_options(0).use_integrals);
    EXPECT_FALSE(p1h_options(0).fit_offset);
    EXPECT_FALSE(p1h_options(1).use_integrals);
    EXPECT_TRUE(p1h_options(1).fit_offset);
    EXPECT_TRUE(p1h_options(2).use_integrals);
    EXPECT_FALSE(p1h_options(2).fit_offset);
    EXPECT_TRUE(p1h_options(3).use_integrals);
    EXPECT_TRUE(p1h_options(3).fit_offset);
#endif
}

// Worst case counts ties against the truth; mid-ranks count them half; the tier comes first.
TEST(CarbonFitReference, P1hRanksWorstCaseOrMidRankWithinTheTier) {
#ifdef __EMSCRIPTEN__
    GTEST_SKIP() << "the 1H ranking report runs natively";
#else
    const auto orderings = p1h_orderings();
    const auto& alone = orderings[kP1hProtonAlone];
    const std::vector<P1hKey> keys = {
        {.tier = 0, .carbon = 0, .hsqc = 0, .proton = {1.0, 0, 0, 0}},  // the truth
        {.tier = 0, .carbon = 0, .hsqc = 0, .proton = {1.0, 0, 0, 0}},  // tied
        {.tier = 0, .carbon = 0, .hsqc = 0, .proton = {0.5, 0, 0, 0}},  // ahead
        {.tier = 1, .carbon = 0, .hsqc = 0, .proton = {0.0, 0, 0, 0}},  // a worse tier
    };
    EXPECT_EQ(p1h_rank(keys, {0}, alone, false), 3.0);
    EXPECT_EQ(p1h_rank(keys, {0}, alone, true), 2.5);
    EXPECT_EQ(p1h_rank(keys, {0}, orderings[kP1hTierAlone], false), 3.0);
#endif
}

// The choice: the lowest tuning median, then more ranked first, then the earliest listed.
TEST(CarbonFitReference, P1hChoosesByMedianThenFirstThenListOrder) {
#ifdef __EMSCRIPTEN__
    GTEST_SKIP() << "the 1H ranking report runs natively";
#else
    const auto with_ranks = [](bool tuning, std::size_t at, std::size_t rank) {
        ProtonCaseRanks one;
        one.tuning = tuning;
        one.ranks.assign(kP1hFirstWithHsqc + kP1hCombined, 5);
        one.ranks[at] = rank;
        return one;
    };
    // Every combined ordering ties at median 5: the first listed wins.
    EXPECT_EQ(chosen_p1h_ordering({with_ranks(true, 0, 5)}), kP1hFirstCombined);
    // A lower median wins wherever it is listed.
    EXPECT_EQ(chosen_p1h_ordering({with_ranks(true, kP1hFirstCombined + 7, 2)}),
              kP1hFirstCombined + 7);
    // The held-out half never decides.
    EXPECT_EQ(
        chosen_p1h_ordering({with_ranks(true, 0, 5), with_ranks(false, kP1hFirstCombined + 7, 1)}),
        kP1hFirstCombined);
    // Equal medians: more ranked first wins.
    const std::vector<ProtonCaseRanks> three = {
        with_ranks(true, 0, 5),
        with_ranks(true, 0, 5),
        with_ranks(true, kP1hFirstCombined + 4, 1),
    };
    EXPECT_EQ(chosen_p1h_ordering(three), kP1hFirstCombined + 4);
#endif
}

// The secondary set's rebuilt 1H list: one peak per distinct shift, its integral the hydrogens
// of the carbons at that shift; none when a carbon with hydrogens has no 1H shift.
#ifndef __EMSCRIPTEN__
// Toluene's 1H record for the rebuild check: 2 ppm on the methyl, 7 ppm on every ring CH.
arise::tools::ShiftRecord toluene_protons(const arise::chem::Molecule& molecule) {
    arise::tools::ShiftRecord record;
    record.shifts.assign(molecule.atoms().size(), std::nullopt);
    for (std::size_t atom = 0; atom < molecule.atoms().size(); ++atom) {
        const int hydrogens = molecule.hydrogen_count(atom);
        if (hydrogens > 0) {
            record.shifts[atom] = hydrogens == 3 ? 2.0 : 7.0;
        }
    }
    return record;
}
#endif

TEST(CarbonFitReference, P1hRebuildsA1hListFromAssignedShifts) {
#ifdef __EMSCRIPTEN__
    GTEST_SKIP() << "the 1H ranking report runs natively";
#else
    const auto toluene = arise::chem::parse_smiles(arise::test::compound_smiles("Toluene"));
    ASSERT_TRUE(toluene);
    const auto& molecule = toluene.value();
    auto record = toluene_protons(molecule);
    const auto peaks = rebuilt_protons(molecule, record);
    ASSERT_TRUE(peaks);
    const std::vector<arise::io::ObservedPeak> expected = {
        {.shift = arise::core::Ppm{2.0}, .integral = 3.0},
        {.shift = arise::core::Ppm{7.0}, .integral = 5.0},
    };
    EXPECT_EQ(*peaks, expected);
    const auto ring_ch = std::find_if(record.shifts.begin(), record.shifts.end(),
                                      [](const auto& shift) { return shift == 7.0; });
    ASSERT_NE(ring_ch, record.shifts.end());
    *ring_ch = std::nullopt;
    EXPECT_FALSE(rebuilt_protons(molecule, record));
#endif
}

// The BMRB fixture reads each 1H peak's integral: the counts the method's status gives
// (2,287 whole, 553 fractional and 1,007 without, of 3,847).
TEST(CarbonFitReference, P1hBmrbIntegralsAreReadAsListed) {
#ifdef __EMSCRIPTEN__
    GTEST_SKIP() << "the 1H ranking report runs natively";
#else
    std::size_t peaks = 0;
    std::size_t whole = 0;
    std::size_t fractional = 0;
    for (const auto& one : arise::test::bmrb_cases()) {
        for (const auto& peak : one.list("1H")) {
            ++peaks;
            if (peak.integral) {
                (std::floor(*peak.integral) == *peak.integral ? whole : fractional) += 1;
            }
        }
    }
    EXPECT_EQ(peaks, 3847U);
    EXPECT_EQ(whole, 2287U);
    EXPECT_EQ(fractional, 553U);
#endif
}

// ---- The 1D 1H score on top of the page's full key, checks (docs/methods/p1h_full_key.md) ----

// The orderings are the method's: the page's key, then the key + v x 1H (I2 O1) for v of 0.5,
// 1, 2 and 4, in the order the choice breaks ties (the smaller v first).
TEST(CarbonFitReference, P1hFullKeyOrderingsAreTheMethods) {
#ifdef __EMSCRIPTEN__
    GTEST_SKIP() << "the 1H ranking report runs natively";
#else
    const auto orderings = full_key_orderings();
    std::vector<std::tuple<std::string, double, double, double, std::size_t>> actual;
    actual.reserve(orderings.size());
    for (const auto& o : orderings) {
        actual.emplace_back(o.name, o.carbon, o.hsqc, o.proton, o.variant);
    }
    const std::vector<std::tuple<std::string, double, double, double, std::size_t>> expected = {
        {"13C + 2 x HSQC + 0.5 x HMBC", 1, 0, 0, 2},
        {"13C + 2 x HSQC + 0.5 x HMBC + 0.5 x 1H, I2 O1", 1, 0, 0.5, 2},
        {"13C + 2 x HSQC + 0.5 x HMBC + 1 x 1H, I2 O1", 1, 0, 1, 2},
        {"13C + 2 x HSQC + 0.5 x HMBC + 2 x 1H, I2 O1", 1, 0, 2, 2},
        {"13C + 2 x HSQC + 0.5 x HMBC + 4 x 1H, I2 O1", 1, 0, 4, 2},
    };
    EXPECT_EQ(actual, expected);
    EXPECT_STREQ(kP1hVariants[kFullKeyVariant], "I2 O1");
#endif
}

// The page's key (src/pipeline/pipeline.cpp, key_of): 13C + 2 x HSQC, plus 0.5 x HMBC only when
// the candidate has an HMBC score.
TEST(CarbonFitReference, P1hFullKeyBaseIsThePagesKey) {
#ifdef __EMSCRIPTEN__
    GTEST_SKIP() << "the 1H ranking report runs natively";
#else
    EXPECT_EQ(full_key_base(1.0, 2.0, std::nullopt), 5.0);
    EXPECT_EQ(full_key_base(1.0, 2.0, 4.0), 7.0);
    EXPECT_EQ(full_key_base(1.0, 2.0, 0.0), 5.0);
    EXPECT_EQ(kFullKeyFourBond, 0.5);
#endif
}

// The choice: the lowest tuning-half median among the four v (never the base), then more ranked
// first, then the smaller v; the held-out half plays no part.
TEST(CarbonFitReference, P1hFullKeyChoosesByMedianThenFirstThenSmallerV) {
#ifdef __EMSCRIPTEN__
    GTEST_SKIP() << "the 1H ranking report runs natively";
#else
    const auto with_ranks = [](bool tuning, std::vector<std::size_t> ranks) {
        FullKeyCaseRanks one;
        one.tuning = tuning;
        one.ranks = std::move(ranks);
        return one;
    };
    // The base ranks best, but it is not a choice; all v tie, so the smallest wins.
    EXPECT_EQ(chosen_full_key({with_ranks(true, {1, 5, 5, 5, 5})}), 1U);
    // The lowest median wins.
    EXPECT_EQ(chosen_full_key({with_ranks(true, {9, 5, 5, 2, 5})}), 3U);
    // Equal medians: more ranked first wins (v = 4 here).
    EXPECT_EQ(chosen_full_key({
                  with_ranks(true, {9, 3, 3, 3, 1}),
                  with_ranks(true, {9, 3, 3, 3, 3}),
                  with_ranks(true, {9, 4, 4, 4, 4}),
              }),
              4U);
    // Held-out ranks are ignored.
    EXPECT_EQ(
        chosen_full_key({with_ranks(true, {9, 5, 5, 5, 5}), with_ranks(false, {9, 9, 1, 9, 9})}),
        1U);
#endif
}

// The split the method reports: the ranks of one half under one ordering, of the cases with an
// HMBC list, of those without, or of all.
TEST(CarbonFitReference, P1hFullKeySplitsCasesByHmbc) {
#ifdef __EMSCRIPTEN__
    GTEST_SKIP() << "the 1H ranking report runs natively";
#else
    const auto one = [](bool tuning, bool hmbc, std::size_t rank) {
        FullKeyCaseRanks c;
        c.tuning = tuning;
        c.hmbc = hmbc;
        c.ranks = {rank, rank + 10};
        return c;
    };
    const std::vector<FullKeyCaseRanks> cases = {
        one(false, true, 1),
        one(false, false, 2),
        one(true, true, 3),
        one(false, true, 4),
    };
    EXPECT_EQ(full_key_ranks(cases, false, 0, std::nullopt), (std::vector<std::size_t>{1, 2, 4}));
    EXPECT_EQ(full_key_ranks(cases, false, 1, true), (std::vector<std::size_t>{11, 14}));
    EXPECT_EQ(full_key_ranks(cases, false, 0, false), (std::vector<std::size_t>{2}));
    EXPECT_EQ(full_key_ranks(cases, true, 0, true), (std::vector<std::size_t>{3}));
#endif
}

}  // namespace
