// bench/prune_pipeline (plan 3d): engineering tests of the benchmark's chain and timing
// helpers. The chain must rank exactly as calling the filter functions directly; the
// benchmark case is read from tests/data/reference/benchmark_spectrum.tsv.

#include "prune_pipeline.hpp"

#include "arise/chem/perception.hpp"
#include "arise/hmbc/partners.hpp"
#include "arise/pipeline/pipeline.hpp"
#include "arise/predict/hmbc_score.hpp"
#include "arise/predict/hsqc_score.hpp"
#include "arise/predict/score.hpp"
#include "pubchem_fixture.hpp"
#include "reference_fixtures.hpp"
#include "test_molecules.hpp"

#include <gtest/gtest.h>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <iostream>
#include <limits>
#include <optional>
#include <span>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

namespace {

using arise::bench::BenchmarkCase;
using arise::bench::evidence_for;
using arise::bench::parse_benchmark_case;
using arise::bench::Scenario;
using arise::core::ErrorCode;
using arise::filter::Tier;

std::string case_text() {
    return arise::test::join_chunks(arise::test::kBenchmarkSpectrumChunks);
}

BenchmarkCase benchmark_case() {
    const auto parsed = parse_benchmark_case(case_text());
    EXPECT_TRUE(parsed) << (parsed ? "" : parsed.error().message);
    return parsed ? parsed.value() : BenchmarkCase{};
}

// The value of the first line of `text` starting with "<kind>\t".
std::string line_value(const std::string& text, std::string_view kind) {
    const auto start = text.find("\n" + std::string{kind} + "\t");
    if (start == std::string::npos) {
        return {};
    }
    const auto from = start + kind.size() + 2;
    return text.substr(from, text.find('\n', from) - from);
}

// ---- The benchmark case ------------------------------------------------------------

TEST(BenchmarkCase, ReadsTheBuildersCase) {
    const auto text = case_text();
    const auto c = benchmark_case();
    EXPECT_EQ(c.formula, line_value(text, "formula"));
    EXPECT_EQ(std::to_string(c.record), line_value(text, "record"));
    EXPECT_EQ(c.structure, line_value(text, "structure"));
    std::size_t peak_lines = 0;
    for (std::size_t at = text.find("\npeak\t"); at != std::string::npos;
         at = text.find("\npeak\t", at + 1)) {
        ++peak_lines;
    }
    EXPECT_EQ(c.peaks.size(), peak_lines);
    EXPECT_GT(c.peaks.size(), 1U);
}

TEST(BenchmarkCase, TheTrueStructureHasTheCasesFormula) {
    const auto c = benchmark_case();
    const auto molecule = arise::chem::parse_smiles(c.structure);
    ASSERT_TRUE(molecule) << c.structure;
    int carbons = 0;
    for (const auto& atom : molecule.value().atoms()) {
        carbons += atom.element == arise::chem::Element::C ? 1 : 0;
    }
    EXPECT_TRUE(c.formula.starts_with("C" + std::to_string(carbons) + "H")) << c.formula;
}

void expect_case_error(const std::string& text, std::string_view needle) {
    const auto parsed = parse_benchmark_case(text);
    ASSERT_FALSE(parsed) << text;
    EXPECT_EQ(parsed.error().code, ErrorCode::ParseError);
    EXPECT_NE(parsed.error().message.find(needle), std::string::npos) << parsed.error().message;
}

TEST(BenchmarkCase, RejectsMalformedCases) {
    const auto text = case_text();
    const auto record = "\nrecord\t" + line_value(text, "record");
    const auto without = [&](const std::string& part) {
        auto copy = text;
        copy.erase(copy.find(part), part.size());
        return copy;
    };
    expect_case_error(without(record), "record");                // missing
    expect_case_error(text + record.substr(1) + "\n", "twice");  // repeated
    expect_case_error(text + "colour\tblue\n", "unknown");
    expect_case_error(text + "peak\tabc\tCH\n", "line");
    expect_case_error(text + "peak\t12.5\tCH5\n", "line");
    expect_case_error(text + "peak\t12.5\n", "line");
    expect_case_error(text + "record\t\n", "line");
    expect_case_error("# comments only\n", "formula");
}

// ---- Evidence ----------------------------------------------------------------------

TEST(BenchmarkEvidence, WorstConfirmsNothingButTheDeptTypes) {
    const auto c = benchmark_case();
    const auto evidence = evidence_for(Scenario::Worst, c);
    ASSERT_TRUE(evidence);
    EXPECT_EQ(evidence.value().peaks, c.peaks);
    EXPECT_TRUE(evidence.value().groups.present.empty());
    EXPECT_TRUE(evidence.value().groups.absent.empty());
    EXPECT_FALSE(evidence.value().exchangeable);
    EXPECT_FALSE(evidence.value().counts);
}

// Groups whose listing in `present` disagrees with the true structure having them.
std::vector<std::string> group_mismatches(const arise::chem::Molecule& truth,
                                          const std::vector<arise::chem::Group>& present) {
    std::vector<std::string> mismatches;
    for (const auto group : arise::chem::kAllGroups) {
        const bool listed = std::find(present.begin(), present.end(), group) != present.end();
        if (listed != (arise::chem::count_group(truth, group) > 0)) {
            mismatches.emplace_back(arise::chem::to_string(group));
        }
    }
    return mismatches;
}

TEST(BenchmarkEvidence, TypicalConfirmsTheTrueStructuresGroupsAndExchangeableCount) {
    const auto c = benchmark_case();
    const auto truth = arise::chem::parse_smiles(c.structure);
    ASSERT_TRUE(truth);
    const auto evidence = evidence_for(Scenario::Typical, c);
    ASSERT_TRUE(evidence);
    EXPECT_EQ(group_mismatches(truth.value(), evidence.value().groups.present),
              std::vector<std::string>{});
    const int oh_nh = arise::chem::exchangeable_hydrogens(truth.value());
    EXPECT_EQ(evidence.value().exchangeable,
              (arise::filter::ConfirmedExchangeable{.min = oh_nh, .max = oh_nh}));
}

// `peaks` with every DEPT type possible.
std::vector<arise::nmr1d::CarbonAssignment> untyped(
    std::vector<arise::nmr1d::CarbonAssignment> peaks) {
    for (auto& peak : peaks) {
        peak.possible = arise::nmr1d::CarbonTypeSet::all();
    }
    return peaks;
}

TEST(BenchmarkEvidence, NoDeptDropsTypesAndAcceptsTheSuggestedMinimums) {
    const auto c = benchmark_case();
    const auto evidence = evidence_for(Scenario::NoDept, c);
    ASSERT_TRUE(evidence);
    EXPECT_EQ(evidence.value().peaks, untyped(c.peaks));
    const auto windows = arise::filter::measured_hybridization_windows();
    ASSERT_TRUE(windows);
    const auto counts = evidence.value().counts.value_or(arise::filter::ConfirmedCarbonCounts{});
    EXPECT_TRUE(evidence.value().counts);
    const auto suggestion = arise::filter::suggest_hybridization(
        evidence.value().peaks, windows.value(), counts.sp.value_or(0));
    ASSERT_TRUE(suggestion);
    EXPECT_EQ(counts.sp2, suggestion.value().sp2.min);
    EXPECT_EQ(counts.sp3, suggestion.value().sp3.min);
}

TEST(BenchmarkEvidence, RejectsAnUnreadableStructure) {
    auto c = benchmark_case();
    c.structure = "";
    EXPECT_FALSE(evidence_for(Scenario::Typical, c));
}

// ---- The chain -----------------------------------------------------------------------

// The C4H8O2 search's candidates, read by the chain's first two stages.
arise::bench::Parsed small_search() {
    const auto imported = arise::bench::clean(arise::test::kPubChemC4H8O2);
    EXPECT_TRUE(imported);
    if (!imported) {
        return {};
    }
    auto parsed = arise::bench::parse(imported.value());
    EXPECT_EQ(parsed.molecules.size() + parsed.unreadable, imported.value().candidates.size());
    EXPECT_FALSE(parsed.molecules.empty());
    return parsed;
}

// check_carbon_fit called on each molecule directly.
std::vector<arise::filter::CarbonFit> direct_fits(
    const std::vector<arise::chem::Molecule>& molecules,
    const std::vector<arise::nmr1d::CarbonAssignment>& peaks) {
    std::vector<arise::filter::CarbonFit> fits;
    for (const auto& molecule : molecules) {
        const auto fit = arise::filter::check_carbon_fit(molecule, peaks);
        EXPECT_TRUE(fit);
        fits.push_back(fit ? fit.value() : arise::filter::CarbonFit{});
    }
    return fits;
}

TEST(BenchmarkChain, RanksExactlyAsTheFilterFunctionsDo) {
    // A small real search (C4H8O2) with the case's DEPT peaks: an engineering check that the
    // chain adds nothing of its own.
    const auto parsed = small_search();
    const auto evidence = evidence_for(Scenario::Worst, benchmark_case());
    ASSERT_TRUE(evidence);
    const auto fits = arise::bench::prune(parsed.molecules, evidence.value());
    ASSERT_TRUE(fits);
    const auto direct = direct_fits(parsed.molecules, evidence.value().peaks);
    EXPECT_EQ(fits.value(), direct);
    EXPECT_EQ(arise::bench::rank(fits.value()), arise::filter::order_by_fit(direct));
}

// The first `records` data lines of the nmrshiftdb2 13C extract, comments kept: a small
// table is enough to check that the scoring stage adds nothing of its own.
std::string extract_head(std::size_t records) {
    const auto all = arise::test::join_chunks(arise::test::kNmrshiftdbAllChunks);
    std::size_t end = 0;
    std::size_t data = 0;
    while (end < all.size() && data < records) {
        const auto next = all.find('\n', end);
        data += all[end] == '#' ? 0U : 1U;
        end = next == std::string::npos ? all.size() : next + 1;
    }
    return all.substr(0, end);
}

TEST(BenchmarkTable, BuildsTheShiftTableFromTheExtract) {
    const auto table = arise::bench::benchmark_table(extract_head(300));
    EXPECT_EQ(table.max_radius(), 4);
    for (int radius = 0; radius <= 4; ++radius) {
        EXPECT_GT(table.entries(radius), 0U) << radius;
    }
    EXPECT_EQ(arise::bench::benchmark_table("").entries(0), 0U);
}

// predict::score_carbons called directly, or none if it fails.
std::optional<arise::predict::CarbonScore> direct_score(
    const arise::chem::Molecule& molecule, const std::vector<arise::nmr1d::CarbonAssignment>& peaks,
    const arise::predict::ShiftTable& table) {
    auto scored = arise::predict::score_carbons(molecule, peaks, table);
    EXPECT_TRUE(scored);
    return scored ? std::optional{std::move(scored).value()} : std::nullopt;
}

// Each score is score_carbons' own, none for an eliminated candidate; returns how many
// were scored.
std::size_t expect_direct_scores(
    const std::vector<arise::chem::Molecule>& molecules,
    const std::vector<arise::filter::CarbonFit>& fits,
    const std::vector<std::optional<arise::predict::CarbonScore>>& scores,
    const std::vector<arise::nmr1d::CarbonAssignment>& peaks,
    const arise::predict::ShiftTable& table) {
    std::size_t scored = 0;
    for (std::size_t i = 0; i < molecules.size(); ++i) {
        const bool eliminated = fits[i].verdict.tier == Tier::Eliminated;
        const auto expected = eliminated ? std::nullopt : direct_score(molecules[i], peaks, table);
        EXPECT_EQ(scores[i], expected) << i;
        scored += eliminated ? 0U : 1U;
    }
    return scored;
}

// Pruning hands each kept candidate's perception on to scoring (as the pipeline does), and
// none for an eliminated one; the fits are those of pruning without them.
void expect_kept_perceptions(const arise::bench::Parsed& parsed,
                             const arise::bench::Evidence& evidence,
                             const std::vector<arise::filter::CarbonFit>& fits,
                             const std::vector<std::optional<arise::chem::Perception>>& kept) {
    const auto plain_fits = arise::bench::prune(parsed.molecules, evidence);
    ASSERT_TRUE(plain_fits);
    EXPECT_EQ(fits, plain_fits.value());
    ASSERT_EQ(kept.size(), parsed.molecules.size());
    for (std::size_t i = 0; i < kept.size(); ++i) {
        EXPECT_EQ(kept[i].has_value(), fits[i].verdict.tier != Tier::Eliminated) << i;
    }
}

TEST(BenchmarkChain, ScoresExactlyAsScoreCarbonsDoes) {
    const auto parsed = small_search();
    const auto table = arise::bench::benchmark_table(extract_head(300));
    arise::bench::Evidence evidence;
    evidence.peaks = benchmark_case().peaks;
    // Confirming no OH/NH eliminates some candidates, which must get no score.
    evidence.exchangeable = arise::filter::ConfirmedExchangeable{.min = 0, .max = 0};
    std::vector<std::optional<arise::chem::Perception>> perceptions;
    const auto fits = arise::bench::prune(parsed.molecules, evidence, perceptions);
    ASSERT_TRUE(fits);
    expect_kept_perceptions(parsed, evidence, fits.value(), perceptions);
    const auto scores =
        arise::bench::score(parsed.molecules, fits.value(), perceptions, evidence.peaks, table);
    ASSERT_TRUE(scores);
    ASSERT_EQ(scores.value().size(), parsed.molecules.size());
    EXPECT_GT(
        expect_direct_scores(parsed.molecules, fits.value(), scores.value(), evidence.peaks, table),
        0U);
    // Without the perceptions (none kept), scoring works them out and gives the same scores.
    const std::vector<std::optional<arise::chem::Perception>> none(parsed.molecules.size());
    const auto afresh =
        arise::bench::score(parsed.molecules, fits.value(), none, evidence.peaks, table);
    ASSERT_TRUE(afresh);
    EXPECT_EQ(afresh.value(), scores.value());
}

TEST(BenchmarkChain, ScoringNeedsOneFitAndOnePerceptionPerMolecule) {
    const auto parsed = small_search();
    const auto table = arise::bench::benchmark_table(extract_head(50));
    const std::vector<std::optional<arise::chem::Perception>> perceptions(parsed.molecules.size());
    const std::vector<arise::filter::CarbonFit> fits(parsed.molecules.size() + 1);
    const auto scores =
        arise::bench::score(parsed.molecules, fits, perceptions, benchmark_case().peaks, table);
    ASSERT_FALSE(scores);
    EXPECT_EQ(scores.error().code, ErrorCode::InvalidArgument);
    const std::vector<arise::filter::CarbonFit> one_each(parsed.molecules.size());
    const std::vector<std::optional<arise::chem::Perception>> too_few(parsed.molecules.size() - 1);
    const auto short_of_perceptions =
        arise::bench::score(parsed.molecules, one_each, too_few, benchmark_case().peaks, table);
    ASSERT_FALSE(short_of_perceptions);
    EXPECT_EQ(short_of_perceptions.error().code, ErrorCode::InvalidArgument);
}

// Indices whose Eliminated verdict disagrees with the molecule having OH/NH protons.
std::vector<std::size_t> elimination_mismatches(const std::vector<arise::chem::Molecule>& molecules,
                                                const std::vector<arise::filter::CarbonFit>& fits) {
    std::vector<std::size_t> mismatches;
    for (std::size_t i = 0; i < molecules.size() && i < fits.size(); ++i) {
        const bool has_oh_nh = arise::chem::exchangeable_hydrogens(molecules[i]) > 0;
        if ((fits[i].verdict.tier == Tier::Eliminated) != has_oh_nh) {
            mismatches.push_back(i);
        }
    }
    return mismatches;
}

// ---- Derived correlations and their scoring stages (2026-12-20) ----------------------

// A record in the shift extracts' format for test compound `name` (record `id`): per atom,
// `value(atom)` for a carbon (an empty value writes '-') and '.' for other elements. The
// values are arbitrary: these tests check bookkeeping, not chemistry.
template <typename Value>
std::string named_record(long long id, std::string_view name, Value value) {
    const auto smiles = arise::test::compound_smiles(name);
    const auto molecule = arise::chem::parse_smiles(smiles);
    EXPECT_TRUE(molecule) << name;
    if (!molecule) {
        return {};
    }
    std::string line = std::to_string(id) + "\t" + smiles + "\t";
    const auto& m = molecule.value();
    for (std::size_t atom = 0; atom < m.atoms().size(); ++atom) {
        if (atom != 0) {
            line += ' ';
        }
        if (m.atoms()[atom].element != arise::chem::Element::C) {
            line += '.';
            continue;
        }
        const std::optional<double> shift = value(m, atom);
        line += shift ? std::to_string(*shift) : std::string{"-"};
    }
    return line + "\n";
}

// 13C at 10 ppm x (atom + 1) on every carbon.
std::optional<double> carbon_value(const arise::chem::Molecule& /*m*/, std::size_t atom) {
    return 10.0 * static_cast<double>(atom + 1);
}

// 1H at 1 + 0.5 ppm x atom on every carbon with hydrogens.
std::optional<double> proton_value(const arise::chem::Molecule& m, std::size_t atom) {
    return m.hydrogen_count(atom) > 0 ? std::optional{1.0 + (0.5 * static_cast<double>(atom))}
                                      : std::nullopt;
}

arise::io::CorrelationPeak cross(double proton, double carbon) {
    return {
        .proton = arise::core::Ppm{proton},
        .carbon = arise::core::Ppm{carbon},
        .intensity = std::nullopt,
    };
}

// The cross peaks as (1H, 13C) pairs, sorted, to compare sets.
std::vector<std::pair<double, double>> pairs_of(const std::vector<arise::io::CorrelationPeak>& p) {
    std::vector<std::pair<double, double>> out;
    out.reserve(p.size());
    for (const auto& peak : p) {
        out.emplace_back(peak.proton.value(), peak.carbon.value());
    }
    std::sort(out.begin(), out.end());
    return out;
}

// The atom of `m` that is a carbon with `hydrogens` H and, if `next_to` is given, bonded to it.
std::size_t carbon_with(const arise::chem::Molecule& m, int hydrogens,
                        std::optional<std::size_t> next_to = std::nullopt) {
    for (std::size_t atom = 0; atom < m.atoms().size(); ++atom) {
        if (m.atoms()[atom].element != arise::chem::Element::C ||
            m.hydrogen_count(atom) != hydrogens) {
            continue;
        }
        const auto bonds = m.bonds_of(atom);
        if (!next_to || std::any_of(bonds.begin(), bonds.end(), [&](std::size_t bond) {
                return m.neighbor(bond, atom) == *next_to;
            })) {
            return atom;
        }
    }
    ADD_FAILURE() << "no such carbon";
    return 0;
}

// Ethyl Acetate's derived correlations, with 13C carbon_value and the 1H table trained on
// proton_value.
arise::core::Result<arise::bench::DerivedCorrelations> ethyl_acetate_derived() {
    return arise::bench::derive_correlations(
        7, named_record(7, "Ethyl Acetate", carbon_value),
        arise::bench::benchmark_table(named_record(7, "Ethyl Acetate", proton_value)));
}

TEST(BenchmarkDerived, EthylAcetateGivesItsOneBondAndTwoToThreeBondPairs) {
    const auto derived = ethyl_acetate_derived();
    ASSERT_TRUE(derived) << derived.error().message;
    const auto molecule = arise::chem::parse_smiles(arise::test::compound_smiles("Ethyl Acetate"));
    ASSERT_TRUE(molecule);
    const auto& m = molecule.value();
    // Its carbons by role: the carbonyl carbon (no H), the acetyl CH3 on it, the OCH2 and the
    // ethyl CH3 on that.
    const auto carbonyl = carbon_with(m, 0);
    const auto acetyl = carbon_with(m, 3, carbonyl);
    const auto ch2 = carbon_with(m, 2);
    const auto ethyl = carbon_with(m, 3, ch2);
    const auto c = [&](std::size_t atom) { return carbon_value(m, atom).value_or(0.0); };
    const auto h = [&](std::size_t atom) { return proton_value(m, atom).value_or(0.0); };
    const std::vector expected_hsqc{
        cross(h(acetyl), c(acetyl)),
        cross(h(ch2), c(ch2)),
        cross(h(ethyl), c(ethyl)),
    };
    EXPECT_EQ(pairs_of(derived.value().hsqc), pairs_of(expected_hsqc));
    // H of the acetyl CH3: the carbonyl carbon (2 bonds; the CH2 is 4). H of the CH2: the
    // ethyl CH3 (2) and the carbonyl carbon (3, through O). H of the ethyl CH3: the CH2 (2).
    const std::vector expected_hmbc{
        cross(h(acetyl), c(carbonyl)),
        cross(h(ch2), c(ethyl)),
        cross(h(ch2), c(carbonyl)),
        cross(h(ethyl), c(ch2)),
    };
    EXPECT_EQ(pairs_of(derived.value().hmbc), pairs_of(expected_hmbc));
}

TEST(BenchmarkDerived, GivesTheSameCrossPeaksInAtomOrderWithoutIntensities) {
    const auto derived = ethyl_acetate_derived();
    ASSERT_TRUE(derived) << derived.error().message;
    const auto& hsqc = derived.value().hsqc;
    const auto& hmbc = derived.value().hmbc;
    EXPECT_TRUE(std::none_of(hmbc.begin(), hmbc.end(),
                             [](const auto& peak) { return peak.intensity.has_value(); }));
    // Atom order: the same result every time, in the order of the carbon carrying the H.
    const auto again = ethyl_acetate_derived();
    ASSERT_TRUE(again);
    EXPECT_EQ(again.value().hsqc, hsqc);
    EXPECT_EQ(again.value().hmbc, hmbc);
    EXPECT_TRUE(std::is_sorted(hsqc.begin(), hsqc.end(), [](const auto& a, const auto& b) {
        return a.proton < b.proton;
    })) << "proton_value rises with the atom number, so atom order is 1H order";
}

TEST(BenchmarkDerived, EquivalentAtomsGiveEachCrossPeakOnce) {
    // 1,4-Dioxane: four CH2, all at one 13C and one 1H shift; from each H, the other CH2 is
    // two bonds away (C-C) and another three (C-O-C).
    const auto same_carbon = [](const arise::chem::Molecule&, std::size_t) {
        return std::optional{67.0};
    };
    const auto same_proton = [](const arise::chem::Molecule&, std::size_t) {
        return std::optional{3.5};
    };
    const auto derived = arise::bench::derive_correlations(
        3, named_record(3, "1,4-Dioxane", same_carbon),
        arise::bench::benchmark_table(named_record(3, "1,4-Dioxane", same_proton)));
    ASSERT_TRUE(derived) << derived.error().message;
    EXPECT_EQ(derived.value().hsqc, std::vector{cross(3.5, 67.0)});
    EXPECT_EQ(derived.value().hmbc, std::vector{cross(3.5, 67.0)});
}

TEST(BenchmarkDerived, ACarbonWithoutAnAssignedShiftTakesNoPart) {
    const auto molecule = arise::chem::parse_smiles(arise::test::compound_smiles("Ethyl Acetate"));
    ASSERT_TRUE(molecule);
    const auto& m = molecule.value();
    const auto carbonyl = carbon_with(m, 0);
    const auto acetyl = carbon_with(m, 3, carbonyl);
    const auto ch2 = carbon_with(m, 2);
    const auto ethyl = carbon_with(m, 3, ch2);
    // No assigned 13C on the carbonyl carbon: no HMBC cross peak reaches it, so the acetyl H
    // (whose only partner it is) give an HSQC cross peak but no HMBC one.
    const auto no_carbonyl = [&](const arise::chem::Molecule& mol, std::size_t atom) {
        return atom == carbonyl ? std::nullopt : carbon_value(mol, atom);
    };
    const auto derived = arise::bench::derive_correlations(
        7, named_record(7, "Ethyl Acetate", no_carbonyl),
        arise::bench::benchmark_table(named_record(7, "Ethyl Acetate", proton_value)));
    ASSERT_TRUE(derived) << derived.error().message;
    const auto c = [&](std::size_t atom) { return carbon_value(m, atom).value_or(0.0); };
    const auto h = [&](std::size_t atom) { return proton_value(m, atom).value_or(0.0); };
    EXPECT_EQ(
        pairs_of(derived.value().hsqc),
        pairs_of({cross(h(acetyl), c(acetyl)), cross(h(ch2), c(ch2)), cross(h(ethyl), c(ethyl))}));
    EXPECT_EQ(pairs_of(derived.value().hmbc),
              pairs_of({cross(h(ch2), c(ethyl)), cross(h(ethyl), c(ch2))}));
}

TEST(BenchmarkDerived, RejectsAMissingRecordAndAnEmptyResult) {
    const auto carbon = named_record(7, "Ethyl Acetate", carbon_value);
    const auto protons =
        arise::bench::benchmark_table(named_record(7, "Ethyl Acetate", proton_value));
    const auto missing = arise::bench::derive_correlations(8, carbon, protons);
    ASSERT_FALSE(missing);
    EXPECT_EQ(missing.error().code, ErrorCode::NotFound);
    // An empty 1H table predicts nothing, so there is no HSQC to time.
    const auto empty =
        arise::bench::derive_correlations(7, carbon, arise::bench::benchmark_table(""));
    ASSERT_FALSE(empty);
    EXPECT_EQ(empty.error().code, ErrorCode::InvalidArgument);
}

TEST(BenchmarkDerived, TheBenchmarkRecordGetsAnHsqcAndAnHmbcOnItsOwnPeaks) {
    const auto c = benchmark_case();
    const auto protons =
        arise::bench::benchmark_table(arise::test::join_chunks(arise::test::kNmrshiftdb1hChunks));
    const auto derived = arise::bench::derive_correlations(
        c.record, arise::test::join_chunks(arise::test::kNmrshiftdbAllChunks), protons);
    ASSERT_TRUE(derived) << derived.error().message;
    const auto is_peak = [&](const arise::io::CorrelationPeak& p) {
        return std::any_of(c.peaks.begin(), c.peaks.end(), [&](const auto& peak) {
            return std::abs(peak.shift.value() - p.carbon.value()) < 1e-9;
        });
    };
    const auto& hsqc = derived.value().hsqc;
    const auto& hmbc = derived.value().hmbc;
    EXPECT_TRUE(std::all_of(hsqc.begin(), hsqc.end(), is_peak));
    EXPECT_TRUE(std::all_of(hmbc.begin(), hmbc.end(), is_peak));
    // Every HMBC 1H is an HSQC 1H.
    for (const auto& peak : hmbc) {
        EXPECT_TRUE(std::any_of(hsqc.begin(), hsqc.end(),
                                [&](const auto& h) { return h.proton == peak.proton; }));
    }
    std::cout << "[ derived  ] record " << c.record << ": " << hsqc.size() << " HSQC and "
              << hmbc.size() << " HMBC cross peaks\n";
    EXPECT_GT(hmbc.size(), hsqc.size());
}

// The small search's spectra: Ethyl Acetate's derived correlations and its 13C peaks.
struct SmallSpectra {
    std::vector<arise::nmr1d::CarbonAssignment> peaks;
    arise::bench::DerivedCorrelations correlations;
    arise::predict::ShiftTable proton_table;
};

SmallSpectra small_spectra() {
    SmallSpectra spectra;
    spectra.proton_table =
        arise::bench::benchmark_table(named_record(7, "Ethyl Acetate", proton_value));
    const auto carbon = named_record(7, "Ethyl Acetate", carbon_value);
    auto derived = arise::bench::derive_correlations(7, carbon, spectra.proton_table);
    EXPECT_TRUE(derived);
    if (derived) {
        spectra.correlations = std::move(derived).value();
    }
    const auto molecule = arise::chem::parse_smiles(arise::test::compound_smiles("Ethyl Acetate"));
    EXPECT_TRUE(molecule);
    if (molecule) {
        for (std::size_t atom = 0; atom < molecule.value().atoms().size(); ++atom) {
            if (molecule.value().atoms()[atom].element == arise::chem::Element::C) {
                spectra.peaks.push_back({
                    .shift = arise::core::Ppm{carbon_value(molecule.value(), atom).value_or(0)},
                    .possible = arise::nmr1d::CarbonTypeSet::all(),
                });
            }
        }
    }
    return spectra;
}

// The small search taken through pruning and the 13C stage, with the small spectra.
// Confirming no OH/NH eliminates some candidates, which must get no score.
struct SmallChain {
    arise::bench::Parsed parsed;
    arise::predict::ShiftTable table;
    SmallSpectra spectra;
    arise::bench::Evidence evidence;
    std::vector<std::optional<arise::chem::Perception>> perceptions;
    std::vector<arise::filter::CarbonFit> fits;
    std::vector<std::vector<arise::predict::ShiftPrediction>> predictions;
    std::vector<std::optional<arise::predict::CarbonScore>> carbon;
};

SmallChain small_chain() {
    SmallChain chain;
    chain.parsed = small_search();
    chain.table = arise::bench::benchmark_table(extract_head(300));
    chain.spectra = small_spectra();
    chain.evidence.peaks = chain.spectra.peaks;
    chain.evidence.exchangeable = arise::filter::ConfirmedExchangeable{.min = 0, .max = 0};
    auto fits = arise::bench::prune(chain.parsed.molecules, chain.evidence, chain.perceptions);
    EXPECT_TRUE(fits);
    if (fits) {
        chain.fits = std::move(fits).value();
        auto carbon = arise::bench::score(chain.parsed.molecules, chain.fits, chain.perceptions,
                                          chain.evidence.peaks, chain.table, chain.predictions);
        EXPECT_TRUE(carbon);
        if (carbon) {
            chain.carbon = std::move(carbon).value();
        }
    }
    return chain;
}

TEST(BenchmarkChain, ScoreKeepsEachScoredCandidatesCarbonPredictions) {
    const auto chain = small_chain();
    const auto& molecules = chain.parsed.molecules;
    // The 13C scores are those of the overload without predictions.
    const auto plain = arise::bench::score(molecules, chain.fits, chain.perceptions,
                                           chain.evidence.peaks, chain.table);
    ASSERT_TRUE(plain);
    EXPECT_EQ(chain.carbon, plain.value());
    // Each scored candidate keeps its 13C predictions, the others an empty list.
    ASSERT_EQ(chain.predictions.size(), molecules.size());
    for (std::size_t i = 0; i < molecules.size(); ++i) {
        const auto expected = chain.carbon[i]
                                  ? arise::predict::predict_carbon_shifts(molecules[i], chain.table)
                                  : std::vector<arise::predict::ShiftPrediction>{};
        EXPECT_EQ(chain.predictions[i], expected) << i;
    }
}

// What differs between candidate `i`'s HSQC and HMBC scores from the benchmark's stages and
// from predict::score_hsqc and score_hmbc called directly, as the pipeline calls them; empty
// when nothing does.
std::string_view pipeline_difference(const SmallChain& chain,
                                     const std::optional<arise::predict::HsqcScore>& hsqc_score,
                                     const std::optional<arise::predict::HmbcScore>& hmbc_score,
                                     std::span<const arise::hmbc::CrossPeakPartners> partners,
                                     std::size_t i) {
    const auto& carbon = chain.carbon[i];
    if (!carbon) {
        return hsqc_score || hmbc_score ? "an eliminated candidate was scored" : "";
    }
    const auto& molecule = chain.parsed.molecules[i];
    const auto direct_hsqc =
        arise::predict::score_hsqc(molecule, chain.spectra.correlations.hsqc, chain.table,
                                   chain.spectra.proton_table, arise::pipeline::hsqc_options());
    if (!direct_hsqc || hsqc_score != std::optional{direct_hsqc.value()}) {
        return "the HSQC score differs";
    }
    const auto direct_hmbc = arise::predict::score_hmbc(molecule, *carbon, direct_hsqc.value(),
                                                        partners, arise::pipeline::hmbc_options());
    if (!direct_hmbc || hmbc_score != std::optional{direct_hmbc.value()}) {
        return "the HMBC score differs";
    }
    return "";
}

TEST(BenchmarkChain, ScoresHsqcAndHmbcExactlyAsThePipelineDoes) {
    const auto chain = small_chain();
    const auto& molecules = chain.parsed.molecules;
    const auto& hsqc = chain.spectra.correlations.hsqc;
    const auto& hmbc = chain.spectra.correlations.hmbc;
    const auto hsqc_scores =
        arise::bench::score_hsqc(molecules, chain.fits, chain.perceptions, chain.predictions, hsqc,
                                 chain.spectra.proton_table);
    ASSERT_TRUE(hsqc_scores) << hsqc_scores.error().message;
    const auto hmbc_scores = arise::bench::score_hmbc(molecules, chain.carbon, hsqc_scores.value(),
                                                      hmbc, hsqc, chain.evidence.peaks);
    ASSERT_TRUE(hmbc_scores) << hmbc_scores.error().message;
    const auto partners = arise::hmbc::find_partners(hmbc, hsqc, chain.evidence.peaks);
    ASSERT_TRUE(partners);
    for (std::size_t i = 0; i < molecules.size(); ++i) {
        EXPECT_EQ(pipeline_difference(chain, hsqc_scores.value()[i], hmbc_scores.value()[i],
                                      partners.value(), i),
                  "")
            << i;
    }
}

// A 1D 1H list for the small chain: one peak per derived HSQC cross peak, at its 1H shift,
// with an integral of 1.
std::vector<arise::io::ObservedPeak> small_protons(const SmallChain& chain) {
    std::vector<arise::io::ObservedPeak> peaks;
    peaks.reserve(chain.spectra.correlations.hsqc.size());
    for (const auto& cross : chain.spectra.correlations.hsqc) {
        peaks.push_back({.shift = cross.proton, .integral = 1.0});
    }
    return peaks;
}

TEST(BenchmarkChain, ProtonOptionsAreTheChosenVariant) {
    const auto options = arise::bench::proton_options();
    EXPECT_TRUE(options.use_integrals);
    EXPECT_FALSE(options.fit_offset);
    const arise::predict::ProtonScoreOptions defaults;
    EXPECT_EQ(options.cap, defaults.cap);
    EXPECT_EQ(options.unknown, defaults.unknown);
    EXPECT_EQ(options.expected_error, defaults.expected_error);
}

// What differs between candidate `i`'s 1H score from the benchmark's stage and from
// predict::score_protons called directly; empty when nothing does.
std::string_view proton_difference(const SmallChain& chain,
                                   std::span<const arise::io::ObservedPeak> peaks,
                                   const std::optional<arise::predict::ProtonScore>& score,
                                   std::size_t i) {
    if (!chain.carbon[i]) {
        return score ? "an eliminated candidate was scored" : "";
    }
    const auto& molecule = chain.parsed.molecules[i];
    const auto direct = arise::predict::score_protons(
        molecule, arise::chem::Perception{molecule}, chain.fits[i].most_classes, peaks,
        chain.spectra.proton_table, arise::bench::proton_options());
    if (!direct || score != std::optional{direct.value()}) {
        return "the 1H score differs";
    }
    return "";
}

TEST(BenchmarkChain, Scores1hExactlyAsPredictDoes) {
    const auto chain = small_chain();
    const auto& molecules = chain.parsed.molecules;
    const auto peaks = small_protons(chain);
    ASSERT_FALSE(peaks.empty());
    const auto scores =
        arise::bench::score_protons(molecules, chain.fits, chain.perceptions, chain.predictions,
                                    peaks, chain.spectra.proton_table);
    ASSERT_TRUE(scores) << scores.error().message;
    ASSERT_EQ(scores.value().size(), molecules.size());
    for (std::size_t i = 0; i < molecules.size(); ++i) {
        EXPECT_EQ(proton_difference(chain, peaks, scores.value()[i], i), "") << i;
    }
    EXPECT_TRUE(std::any_of(scores.value().begin(), scores.value().end(),
                            [](const auto& s) { return s.has_value(); }));
}

TEST(BenchmarkChain, TheSmallChainScoresSomeCandidatesAndEliminatesOthers) {
    const auto chain = small_chain();
    const auto scored = std::count_if(chain.carbon.begin(), chain.carbon.end(),
                                      [](const auto& c) { return c.has_value(); });
    EXPECT_GT(scored, 0);
    EXPECT_LT(static_cast<std::size_t>(scored), chain.parsed.molecules.size())
        << "some candidates should be eliminated";
}

// Inputs for the correlation stages with one entry per molecule of the small search, none
// scored.
struct UnscoredInputs {
    arise::bench::Parsed parsed = small_search();
    SmallSpectra spectra = small_spectra();
    std::vector<arise::filter::CarbonFit> fits =
        std::vector<arise::filter::CarbonFit>(parsed.molecules.size());
    std::vector<std::optional<arise::chem::Perception>> perceptions =
        std::vector<std::optional<arise::chem::Perception>>(parsed.molecules.size());
    std::vector<std::vector<arise::predict::ShiftPrediction>> predictions =
        std::vector<std::vector<arise::predict::ShiftPrediction>>(parsed.molecules.size());
    std::vector<std::optional<arise::predict::CarbonScore>> carbon =
        std::vector<std::optional<arise::predict::CarbonScore>>(parsed.molecules.size());
    std::vector<std::optional<arise::predict::HsqcScore>> hsqc =
        std::vector<std::optional<arise::predict::HsqcScore>>(parsed.molecules.size());
};

const auto short_by_one = [](const auto& v) { return std::span{v}.first(v.size() - 1); };

TEST(BenchmarkChain, HsqcStageNeedsOneEntryPerMolecule) {
    const UnscoredInputs in;
    const auto& peaks = in.spectra.correlations.hsqc;
    const auto& table = in.spectra.proton_table;
    const auto& molecules = in.parsed.molecules;
    for (const auto& result : {
             arise::bench::score_hsqc(molecules, short_by_one(in.fits), in.perceptions,
                                      in.predictions, peaks, table),
             arise::bench::score_hsqc(molecules, in.fits, short_by_one(in.perceptions),
                                      in.predictions, peaks, table),
             arise::bench::score_hsqc(molecules, in.fits, in.perceptions,
                                      short_by_one(in.predictions), peaks, table),
         }) {
        ASSERT_FALSE(result);
        EXPECT_EQ(result.error().code, ErrorCode::InvalidArgument);
    }
    // No candidate scored: nothing to do, and no error.
    const auto none =
        arise::bench::score_hsqc(molecules, in.fits, in.perceptions, in.predictions, peaks, table);
    ASSERT_TRUE(none);
    EXPECT_TRUE(std::none_of(none.value().begin(), none.value().end(),
                             [](const auto& s) { return s.has_value(); }));
}

TEST(BenchmarkChain, ProtonStageNeedsOneEntryPerMolecule) {
    const UnscoredInputs in;
    const std::vector<arise::io::ObservedPeak> peaks = {
        {.shift = arise::core::Ppm{1.0}, .integral = 3.0},
    };
    const auto& table = in.spectra.proton_table;
    const auto& molecules = in.parsed.molecules;
    for (const auto& result : {
             arise::bench::score_protons(molecules, short_by_one(in.fits), in.perceptions,
                                         in.predictions, peaks, table),
             arise::bench::score_protons(molecules, in.fits, short_by_one(in.perceptions),
                                         in.predictions, peaks, table),
             arise::bench::score_protons(molecules, in.fits, in.perceptions,
                                         short_by_one(in.predictions), peaks, table),
         }) {
        ASSERT_FALSE(result);
        EXPECT_EQ(result.error().code, ErrorCode::InvalidArgument);
    }
    // No candidate scored: nothing to do, and no error.
    const auto none = arise::bench::score_protons(molecules, in.fits, in.perceptions,
                                                  in.predictions, peaks, table);
    ASSERT_TRUE(none);
    EXPECT_TRUE(std::none_of(none.value().begin(), none.value().end(),
                             [](const auto& s) { return s.has_value(); }));
}

TEST(BenchmarkChain, HmbcStageNeedsOneEntryPerMolecule) {
    const UnscoredInputs in;
    const auto& correlations = in.spectra.correlations;
    for (const auto& result : {
             arise::bench::score_hmbc(in.parsed.molecules, short_by_one(in.carbon), in.hsqc,
                                      correlations.hmbc, correlations.hsqc, in.spectra.peaks),
             arise::bench::score_hmbc(in.parsed.molecules, in.carbon, short_by_one(in.hsqc),
                                      correlations.hmbc, correlations.hsqc, in.spectra.peaks),
         }) {
        ASSERT_FALSE(result);
        EXPECT_EQ(result.error().code, ErrorCode::InvalidArgument);
    }
}

TEST(BenchmarkChain, HardChecksEliminateBeforeTheCarbonFit) {
    const auto parsed = small_search();
    arise::bench::Evidence evidence;
    evidence.peaks = benchmark_case().peaks;
    evidence.exchangeable = arise::filter::ConfirmedExchangeable{.min = 0, .max = 0};
    const auto fits = arise::bench::prune(parsed.molecules, evidence);
    ASSERT_TRUE(fits);
    ASSERT_EQ(fits.value().size(), parsed.molecules.size());
    EXPECT_EQ(elimination_mismatches(parsed.molecules, fits.value()), std::vector<std::size_t>{});
    const auto eliminated =
        std::count_if(fits.value().begin(), fits.value().end(),
                      [](const auto& f) { return f.verdict.tier == Tier::Eliminated; });
    EXPECT_GT(eliminated, 0);
    EXPECT_LT(static_cast<std::size_t>(eliminated), parsed.molecules.size());
}

TEST(BenchmarkChain, RejectsContradictoryGroups) {
    arise::bench::Evidence evidence;
    evidence.peaks = benchmark_case().peaks;
    evidence.groups.present = {arise::chem::Group::Ketone};
    evidence.groups.absent = {arise::chem::Group::Ketone};
    const auto parsed = small_search();
    EXPECT_FALSE(arise::bench::prune(parsed.molecules, evidence));
}

#ifndef __EMSCRIPTEN__
// The true structure's tier in each scenario over the full case, as "scenario: tier".
std::vector<std::string> true_structure_tiers(const BenchmarkCase& c,
                                              const arise::bench::Parsed& parsed) {
    std::vector<std::string> tiers;
    const auto truth = std::find(parsed.smiles.begin(), parsed.smiles.end(), c.structure);
    if (truth == parsed.smiles.end()) {
        return {"the true structure is not among the candidates"};
    }
    const auto index = static_cast<std::size_t>(truth - parsed.smiles.begin());
    for (const auto scenario : {Scenario::Worst, Scenario::Typical, Scenario::NoDept}) {
        const std::string name{arise::bench::to_string(scenario)};
        const auto evidence = evidence_for(scenario, c);
        if (!evidence) {
            tiers.push_back(name + ": " + evidence.error().message);
            continue;
        }
        const auto fits = arise::bench::prune(parsed.molecules, evidence.value());
        tiers.push_back(
            name + ": " +
            (fits ? std::string{arise::filter::to_string(fits.value()[index].verdict.tier)}
                  : fits.error().message));
    }
    return tiers;
}
#endif

TEST(BenchmarkReference, TheTrueStructureStaysActiveInEveryScenario) {
    // The full case: every candidate of the 10,000+-row search, as arise_bench runs it.
#ifdef __EMSCRIPTEN__
    GTEST_SKIP() << "the full case is timed by arise_bench; far slower under wasm checks";
#else
    const auto c = benchmark_case();
    const auto csv = arise::test::join_chunks(arise::test::kBenchmarkPubchemChunks);
    const auto imported = arise::bench::clean(csv);
    ASSERT_TRUE(imported);
    EXPECT_GE(imported.value().rows, 10000U);
    const auto parsed = arise::bench::parse(imported.value());
    EXPECT_EQ(true_structure_tiers(c, parsed),
              (std::vector<std::string>{"worst: active", "typical: active", "no-dept: active"}));
#endif
}

// Speed work on chem::sphere_codes must leave every code unchanged: this fingerprints every
// atom's codes, radius 0 to 6, of every candidate of the full case (FNV-1a over the codes in
// atom order). Recorded 2026-12-09 from the sphere codes as merged in PR #44, before the
// speed-up of PR #56; regenerate only on purpose (the code definition changed), saying why
// in the commit message. CodesAreTheSameOnEveryPlatform covers the platforms.
TEST(BenchmarkReference, SphereCodesOfEveryCandidateMatchTheRecordedFingerprint) {
#ifdef __EMSCRIPTEN__
    GTEST_SKIP() << "the full case is timed by arise_bench; far slower under wasm checks";
#else
    constexpr int kRadius = 6;
    const auto csv = arise::test::join_chunks(arise::test::kBenchmarkPubchemChunks);
    const auto imported = arise::bench::clean(csv);
    ASSERT_TRUE(imported);
    const auto parsed = arise::bench::parse(imported.value());
    ASSERT_GE(parsed.molecules.size(), 9989U);
    std::uint64_t fingerprint = 1469598103934665603ULL;  // FNV-1a offset basis
    std::uint64_t shared = fingerprint;  // the same codes through a shared chem::Perception
    for (const auto& molecule : parsed.molecules) {
        const auto codes = arise::chem::sphere_codes(molecule, kRadius);
        const auto shared_codes =
            arise::chem::sphere_codes(molecule, arise::chem::Perception{molecule}, kRadius);
        for (std::size_t atom = 0; atom < codes.atoms(); ++atom) {
            for (int radius = 0; radius <= kRadius; ++radius) {
                fingerprint = (fingerprint ^ codes.code(atom, radius)) * 1099511628211ULL;
                shared = (shared ^ shared_codes.code(atom, radius)) * 1099511628211ULL;
            }
        }
    }
    std::cout << "[ sphere codes ] " << parsed.molecules.size() << " candidates, fingerprint "
              << std::hex << fingerprint << std::dec << "\n";
    EXPECT_EQ(fingerprint, 0x989122b65f41fd31ULL);
    EXPECT_EQ(shared, 0x989122b65f41fd31ULL);
#endif
}

// ---- Timing helpers --------------------------------------------------------------------

TEST(BenchmarkSummary, GivesMinMedianMax) {
    const auto odd = arise::bench::summarize({5.0, 1.0, 3.0});
    ASSERT_TRUE(odd);
    EXPECT_EQ(odd.value().min, 1.0);
    EXPECT_EQ(odd.value().median, 3.0);
    EXPECT_EQ(odd.value().max, 5.0);
    const auto even = arise::bench::summarize({4.0, 1.0, 2.0, 8.0});
    ASSERT_TRUE(even);
    EXPECT_EQ(even.value().median, 3.0);
    const auto one = arise::bench::summarize({2.5});
    ASSERT_TRUE(one);
    EXPECT_EQ(one.value().min, 2.5);
    EXPECT_EQ(one.value().median, 2.5);
    EXPECT_EQ(one.value().max, 2.5);
}

TEST(BenchmarkSummary, RejectsNoSamplesAndBadSamples) {
    EXPECT_FALSE(arise::bench::summarize({}));
    EXPECT_FALSE(arise::bench::summarize({1.0, -0.5}));
    EXPECT_FALSE(arise::bench::summarize({1.0, std::numeric_limits<double>::quiet_NaN()}));
    EXPECT_FALSE(arise::bench::summarize({std::numeric_limits<double>::infinity()}));
}

arise::core::Result<arise::bench::Options> options(std::vector<std::string_view> args) {
    return arise::bench::parse_options(args);
}

TEST(BenchmarkOptions, DefaultsAndValues) {
    const auto none = options({});
    ASSERT_TRUE(none);
    EXPECT_EQ(none.value().runs, 15U);
    EXPECT_FALSE(none.value().budget_ms);
    const auto set = options({"--runs", "3", "--budget-ms", "100"});
    ASSERT_TRUE(set);
    EXPECT_EQ(set.value().runs, 3U);
    EXPECT_EQ(set.value().budget_ms, 100.0);
    const auto decimal = options({"--budget-ms", "2.5"});
    ASSERT_TRUE(decimal);
    EXPECT_EQ(decimal.value().budget_ms, 2.5);
    EXPECT_FALSE(none.value().score_budget_ms);
    const auto both = options({"--budget-ms", "300", "--score-budget-ms", "250"});
    ASSERT_TRUE(both);
    EXPECT_EQ(both.value().budget_ms, 300.0);
    EXPECT_EQ(both.value().score_budget_ms, 250.0);
    const auto score_only = options({"--score-budget-ms", "2.5"});
    ASSERT_TRUE(score_only);
    EXPECT_FALSE(score_only.value().budget_ms);
    EXPECT_EQ(score_only.value().score_budget_ms, 2.5);
    EXPECT_FALSE(none.value().full_score_budget_ms);
    const auto full = options({"--score-budget-ms", "300", "--full-score-budget-ms", "900"});
    ASSERT_TRUE(full);
    EXPECT_EQ(full.value().score_budget_ms, 300.0);
    EXPECT_EQ(full.value().full_score_budget_ms, 900.0);
    EXPECT_FALSE(full.value().budget_ms);
    EXPECT_FALSE(none.value().table_path);
    const auto table = options({"--table", "shipped.arst"});
    ASSERT_TRUE(table);
    EXPECT_EQ(table.value().table_path, std::optional<std::string>{"shipped.arst"});
}

TEST(BenchmarkOptions, RejectsBadArguments) {
    for (const auto& args : std::vector<std::vector<std::string_view>>{
             {"--runs"},
             {"--runs", "0"},
             {"--runs", "-2"},
             {"--runs", "two"},
             {"--runs", "1.5"},
             {"--budget-ms", "0"},
             {"--budget-ms", "-1"},
             {"--budget-ms", "fast"},
             {"--budget-ms"},
             {"--score-budget-ms", "0"},
             {"--score-budget-ms", "-1"},
             {"--score-budget-ms", "fast"},
             {"--score-budget-ms"},
             {"--full-score-budget-ms", "0"},
             {"--full-score-budget-ms", "-1"},
             {"--full-score-budget-ms", "fast"},
             {"--full-score-budget-ms"},
             {"--table"},
             {"--table", ""},
             {"--verbose"},
         }) {
        const auto result = options(args);
        ASSERT_FALSE(result) << args.front();
        EXPECT_EQ(result.error().code, ErrorCode::InvalidArgument);
    }
}

TEST(BenchmarkExitCode, FailsOnlyOverTheBudget) {
    EXPECT_EQ(arise::bench::exit_code(250.0, std::nullopt), 0);
    EXPECT_EQ(arise::bench::exit_code(99.9, 100.0), 0);
    EXPECT_EQ(arise::bench::exit_code(100.0, 100.0), 0);
    EXPECT_EQ(arise::bench::exit_code(100.1, 100.0), 1);
}

TEST(BenchmarkScenario, NamesEachScenario) {
    EXPECT_EQ(arise::bench::to_string(Scenario::Worst), "worst");
    EXPECT_EQ(arise::bench::to_string(Scenario::Typical), "typical");
    EXPECT_EQ(arise::bench::to_string(Scenario::NoDept), "no-dept");
}

}  // namespace
