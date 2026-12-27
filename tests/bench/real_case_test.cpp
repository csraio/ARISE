// bench/prune_pipeline (docs/methods/benchmark_real_case.md): reading the real benchmark case,
// the BMRB sample the walk took (tests/data/benchmark_case/walked.tsv), and its measured lists.
// The synthetic tests use made-up shifts and a placeholder structure the reader never parses;
// the reference tests read the committed files.

#include "arise/chem/perception.hpp"
#include "bmrb_cases.hpp"
#include "prune_pipeline.hpp"
#include "reference_fixtures.hpp"

#include <gtest/gtest.h>

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

namespace {

using arise::bench::read_real_case;
using arise::bench::taken_case;
using arise::bench::TakenCase;
using arise::core::ErrorCode;
using arise::nmr1d::CarbonType;
using arise::nmr1d::CarbonTypeSet;

// ---- walked.tsv --------------------------------------------------------------------------

std::string walked(const std::vector<std::string>& lines) {
    std::string text = "# header\n# result: whatever\n";
    for (const auto& line : lines) {
        text += line + "\n";
    }
    return text;
}

TEST(BenchmarkRealCase, TakesTheOneTakenLine) {
    const auto taken = taken_case(walked({
        "1\tbmse1\t1\t9\tF1\t78\ttoo few rows",
        "2\tbmse2\t1\t8\tF2\t-\tcharged",
        "3\tbmse3\t2\t7\tF3\t12317\ttaken",
    }));
    ASSERT_TRUE(taken) << taken.error().message;
    EXPECT_EQ(taken.value().entry, "bmse3");
    EXPECT_EQ(taken.value().sample, "2");
    EXPECT_EQ(taken.value().formula, "F3");
    EXPECT_EQ(taken.value().rows, 12317U);
}

TEST(BenchmarkRealCase, NoTakenLineIsNotFound) {
    const auto taken = taken_case(walked({"1\tbmse1\t1\t9\tF1\t78\ttoo few rows"}));
    ASSERT_FALSE(taken);
    EXPECT_EQ(taken.error().code, ErrorCode::NotFound);
}

TEST(BenchmarkRealCase, RejectsMalformedWalks) {
    for (const auto& lines : std::vector<std::vector<std::string>>{
             {"1\tbmse1\t1\t9\tF1\t12000"},         // six fields
             {"1\tbmse1\t1\t9\tF1\t-\ttaken"},      // no row count
             {"1\tbmse1\t1\t9\tF1\t12x00\ttaken"},  // bad row count
             {"1\tbmse1\t1\t9\tF1\t12000\ttaken", "2\tbmse2\t1\t8\tF2\t12000\ttaken"},
         }) {
        const auto taken = taken_case(walked(lines));
        ASSERT_FALSE(taken) << lines.front();
        EXPECT_EQ(taken.error().code, ErrorCode::ParseError) << lines.front();
    }
}

// ---- the BMRB lists ----------------------------------------------------------------------

TakenCase synthetic_taken() {
    return {.entry = "bmse1", .sample = "1", .formula = "F1", .rows = 12000};
}

std::string text(const std::vector<std::string>& lines) {
    std::string all = "# header\n";
    for (const auto& line : lines) {
        all += line + "\n";
    }
    return all;
}

// A bmrb_peaks.tsv / bmrb_hmbc.tsv line of sample 1 of bmse1 unless told otherwise.
std::string peak(std::string_view list, std::string_view h, std::string_view c,
                 std::string_view phase = "-", std::string_view sample = "1",
                 std::string_view entry = "bmse1") {
    return std::string{entry} + "\t" + std::string{sample} + "\t" + std::string{list} + "\t1\t" +
           std::string{h} + "\t" + std::string{c} + "\t" + std::string{phase} + "\t-\t-\t-";
}

struct Lists {
    std::vector<std::string> cases{
        "bmse1\t1\tD2O\tname\tstructure\tC1 C2\t0 0",
        "bmse1\t2\tD2O\tname\tother\tC1\t0",
    };
    // 13C at 20, 30, 40 and 50 ppm; DEPT-135 negative at 30 and positive at 40 and 50;
    // DEPT-90 at 40. By classify_carbons' rules: 20 {C}, 30 {CH2}, 40 {CH}, 50 {CH3}.
    std::vector<std::string> peaks{
        peak("1H", "1.0", "-"),
        peak("13C", "-", "20.0"),
        peak("13C", "-", "30.0"),
        peak("13C", "-", "40.0"),
        peak("13C", "-", "50.0"),
        peak("DEPT135", "-", "30.01", "negative"),
        peak("DEPT135", "-", "40.0", "positive"),
        peak("DEPT135", "-", "50.0", "positive"),
        peak("DEPT90", "-", "40.0"),
        peak("HSQC", "1.5", "30.0"),
        peak("HSQC", "-", "35.0"),  // no 1H shift: not a usable cross peak
        peak("HSQC", "2.5", "40.0"),
        peak("13C", "-", "99.0", "-", "2"),  // another sample
        peak("HSQC", "9.0", "99.0", "-", "1", "bmse9"),
    };
    std::vector<std::string> hmbc{
        peak("HMBC", "1.5", "20.0"),
        peak("HMBC", "2.5", "50.0"),
        peak("HMBC", "3.5", "70.0", "-", "2"),
    };

    [[nodiscard]] arise::core::Result<arise::bench::RealCase> read() const {
        return read_real_case(synthetic_taken(), text(cases), text(peaks), text(hmbc));
    }
};

TEST(BenchmarkRealCase, TypesThe13cPeaksFromBothDepts) {
    const auto real = Lists{}.read();
    ASSERT_TRUE(real) << real.error().message;
    const auto& peaks = real.value().spectrum.peaks;
    ASSERT_EQ(peaks.size(), 4U);
    const std::vector<std::pair<double, CarbonTypeSet>> expected{
        {20.0, CarbonTypeSet{CarbonType::C}},
        {30.0, CarbonTypeSet{CarbonType::CH2}},
        {40.0, CarbonTypeSet{CarbonType::CH}},
        {50.0, CarbonTypeSet{CarbonType::CH3}},
    };
    for (std::size_t i = 0; i < peaks.size(); ++i) {
        EXPECT_EQ(peaks[i].shift.value(), expected[i].first) << i;
        EXPECT_EQ(peaks[i].possible, expected[i].second) << i;
    }
}

TEST(BenchmarkRealCase, KeepsTheCaseAndItsStructure) {
    const auto real = Lists{}.read();
    ASSERT_TRUE(real) << real.error().message;
    EXPECT_EQ(real.value().taken.entry, "bmse1");
    EXPECT_EQ(real.value().spectrum.formula, "F1");
    EXPECT_EQ(real.value().spectrum.structure, "structure");
    EXPECT_EQ(real.value().spectrum.record, 0);
}

TEST(BenchmarkRealCase, ReadsTheSamplesCrossPeaksWithBothShifts) {
    const auto real = Lists{}.read();
    ASSERT_TRUE(real) << real.error().message;
    using Peak = arise::io::CorrelationPeak;
    const auto at = [](double h, double c) {
        return Peak{
            .proton = arise::core::Ppm{h},
            .carbon = arise::core::Ppm{c},
            .intensity = std::nullopt,
        };
    };
    EXPECT_EQ(real.value().correlations.hsqc, (std::vector<Peak>{at(1.5, 30.0), at(2.5, 40.0)}));
    EXPECT_EQ(real.value().correlations.hmbc, (std::vector<Peak>{at(1.5, 20.0), at(2.5, 50.0)}));
}

// A 1D 1H line of sample `sample` of bmse1 with integral `integral`.
std::string proton(std::string_view h, std::string_view integral, std::string_view sample = "1") {
    return "bmse1\t" + std::string{sample} + "\t1H\t2\t" + std::string{h} + "\t-\t-\t" +
           std::string{integral} + "\t-\t-";
}

TEST(BenchmarkRealCase, ReadsTheSamples1hPeaksWithTheirIntegrals) {
    Lists lists;
    lists.peaks.push_back(proton("2.0", "3"));
    lists.peaks.push_back(proton("4.0", "1.5", "2"));  // another sample
    const auto real = lists.read();
    ASSERT_TRUE(real) << real.error().message;
    const std::vector<arise::io::ObservedPeak> expected = {
        {.shift = arise::core::Ppm{1.0}, .integral = std::nullopt},
        {.shift = arise::core::Ppm{2.0}, .integral = 3.0},
    };
    EXPECT_EQ(real.value().protons, expected);
}

TEST(BenchmarkRealCase, WithoutA1hListTheListIsEmpty) {
    Lists lists;
    lists.peaks.erase(lists.peaks.begin());  // the only 1H line
    const auto real = lists.read();
    ASSERT_TRUE(real) << real.error().message;
    EXPECT_TRUE(real.value().protons.empty());
}

TEST(BenchmarkRealCase, RejectsBad1hPeaks) {
    for (const auto& line : {proton("-", "3"), proton("2.0", "x"), proton("2.0", "inf")}) {
        Lists lists;
        lists.peaks.push_back(line);
        const auto real = lists.read();
        ASSERT_FALSE(real) << line;
        EXPECT_EQ(real.error().code, ErrorCode::ParseError) << line;
    }
}

TEST(BenchmarkRealCase, AMissingCaseIsNotFound) {
    Lists lists;
    lists.cases.erase(lists.cases.begin());
    const auto real = lists.read();
    ASSERT_FALSE(real);
    EXPECT_EQ(real.error().code, ErrorCode::NotFound);
}

TEST(BenchmarkRealCase, EachNeededListMustHavePeaks) {
    for (const std::string list : {"13C", "DEPT135", "DEPT90", "HSQC", "HMBC"}) {
        Lists lists;
        auto& lines = list == "HMBC" ? lists.hmbc : lists.peaks;
        std::erase_if(lines, [&](const std::string& line) {
            return line.starts_with("bmse1\t1\t" + list + "\t");
        });
        const auto real = lists.read();
        ASSERT_FALSE(real) << list;
        EXPECT_EQ(real.error().code, ErrorCode::InvalidArgument) << list;
    }
}

TEST(BenchmarkRealCase, RejectsBadLinesOfTheCase) {
    for (const auto& bad : {
             peak("DEPT135", "-", "20.0", "-"),       // a DEPT-135 peak needs a phase
             peak("DEPT135", "-", "20.0", "upward"),  // an unknown phase
             peak("13C", "-", "abc"),                 // a bad shift
             std::string{"bmse1\t1\t13C\t1"},         // missing fields
         }) {
        Lists lists;
        lists.peaks.push_back(bad);
        const auto real = lists.read();
        ASSERT_FALSE(real) << bad;
        EXPECT_EQ(real.error().code, ErrorCode::ParseError) << bad;
    }
}

TEST(BenchmarkRealCase, ADeptPeakWithoutIts13cPeakFailsAsClassifyCarbonsDoes) {
    Lists lists;
    lists.peaks.push_back(peak("DEPT90", "-", "77.0"));
    const auto real = lists.read();
    ASSERT_FALSE(real);
    EXPECT_EQ(real.error().code, ErrorCode::InvalidArgument);
}

// ---- the committed case ------------------------------------------------------------------

TakenCase committed_taken() {
    const auto taken = taken_case(arise::test::join_chunks(arise::test::kRealCaseWalkedChunks));
    EXPECT_TRUE(taken) << (taken ? "" : taken.error().message);
    return taken ? taken.value() : TakenCase{};
}

arise::bench::RealCase committed_case() {
    const auto real =
        read_real_case(committed_taken(), arise::test::join_chunks(arise::test::kBmrbCasesChunks),
                       arise::test::join_chunks(arise::test::kBmrbPeaksChunks),
                       arise::test::join_chunks(arise::test::kBmrbHmbcChunks));
    EXPECT_TRUE(real) << (real ? "" : real.error().message);
    return real ? real.value() : arise::bench::RealCase{};
}

const arise::test::BmrbCase* committed_bmrb_case() {
    const auto taken = committed_taken();
    for (const auto& one : arise::test::bmrb_cases()) {
        if (one.entry == taken.entry && one.sample == taken.sample) {
            return &one;
        }
    }
    return nullptr;
}

TEST(BenchmarkReference, TheRealCaseHasEveryPeakOfItsLists) {
    const auto real = committed_case();
    const auto* one = committed_bmrb_case();
    ASSERT_NE(one, nullptr);
    EXPECT_EQ(real.spectrum.peaks.size(), one->list("13C").size());
    EXPECT_EQ(real.correlations.hsqc.size(), one->list("HSQC").size());
    EXPECT_EQ(real.correlations.hmbc.size(), one->list("HMBC").size());
    EXPECT_EQ(real.protons.size(), one->list("1H").size());
    // docs/methods/p1h_full_key.md, section 6: the real case has a 1D 1H list of 7 peaks.
    EXPECT_EQ(real.protons.size(), 7U);
    EXPECT_EQ(real.spectrum.structure, one->smiles);
}

// "peak i, atom a" for every assigned carbon whose BMRB hydrogen count the peak's types do not
// allow (or that has no count from 0 to 3).
std::vector<std::string> disallowed_carbons(const arise::bench::RealCase& real,
                                            const arise::test::BmrbCase& one) {
    std::vector<std::string> found;
    const auto carbons = one.list("13C");
    for (std::size_t i = 0; i < carbons.size(); ++i) {
        for (const auto atom : carbons[i].c_atoms) {
            const auto hydrogens = one.hydrogens[atom];
            const bool allowed =
                hydrogens >= 0 && hydrogens <= 3 &&
                real.spectrum.peaks[i].possible.contains(static_cast<CarbonType>(hydrogens));
            if (!allowed) {
                found.push_back("peak " + std::to_string(i) + ", atom " + std::to_string(atom));
            }
        }
    }
    return found;
}

TEST(BenchmarkReference, TheRealCasesDeptTypesAllowItsAssignedCarbons) {
    // BMRB assigns each 13C peak to atoms; the types read from the DEPT lists must allow the
    // hydrogen count BMRB gives those atoms (an independent check of the DEPT reading).
    const auto real = committed_case();
    const auto* one = committed_bmrb_case();
    ASSERT_NE(one, nullptr);
    ASSERT_EQ(real.spectrum.peaks.size(), one->list("13C").size());
    EXPECT_EQ(disallowed_carbons(real, *one), std::vector<std::string>{});
}

#ifndef __EMSCRIPTEN__
// Every atom's radius-6 sphere codes, sorted: equal for two readings of one structure.
std::vector<std::uint64_t> sorted_codes(const arise::chem::Molecule& molecule) {
    constexpr int kRadius = 6;
    const auto codes = arise::chem::sphere_codes(molecule, kRadius);
    std::vector<std::uint64_t> all;
    all.reserve(codes.atoms());
    for (std::size_t atom = 0; atom < codes.atoms(); ++atom) {
        all.push_back(codes.code(atom, kRadius));
    }
    std::sort(all.begin(), all.end());
    return all;
}

// The candidates whose sorted sphere codes are the structure's.
std::vector<std::size_t> same_structure(const arise::bench::Parsed& parsed,
                                        const arise::chem::Molecule& structure) {
    const auto wanted = sorted_codes(structure);
    std::vector<std::size_t> matches;
    for (std::size_t i = 0; i < parsed.molecules.size(); ++i) {
        if (sorted_codes(parsed.molecules[i]) == wanted) {
            matches.push_back(i);
        }
    }
    return matches;
}

// The candidate's tier in each scenario, as "scenario: tier".
std::vector<std::string> tiers_of(const arise::bench::RealCase& real,
                                  const arise::bench::Parsed& parsed, std::size_t candidate) {
    std::vector<std::string> tiers;
    for (const auto scenario : {
             arise::bench::Scenario::Worst,
             arise::bench::Scenario::Typical,
             arise::bench::Scenario::NoDept,
         }) {
        const std::string name{arise::bench::to_string(scenario)};
        const auto evidence = arise::bench::evidence_for(scenario, real.spectrum);
        if (!evidence) {
            tiers.push_back(name + ": " + evidence.error().message);
            continue;
        }
        const auto fits = arise::bench::prune(parsed.molecules, evidence.value());
        tiers.push_back(
            name + ": " +
            (fits ? std::string{arise::filter::to_string(fits.value()[candidate].verdict.tier)}
                  : fits.error().message));
    }
    return tiers;
}
#endif

TEST(BenchmarkReference, TheRealCasesSearchHoldsItsStructureActiveInEveryScenario) {
#ifdef __EMSCRIPTEN__
    GTEST_SKIP() << "the full case is timed by arise_bench; far slower under wasm checks";
#else
    const auto real = committed_case();
    const auto imported =
        arise::bench::clean(arise::test::join_chunks(arise::test::kRealCasePubchemChunks));
    ASSERT_TRUE(imported);
    EXPECT_EQ(imported.value().rows, real.taken.rows);
    const auto parsed = arise::bench::parse(imported.value());
    const auto truth = arise::chem::parse_smiles(real.spectrum.structure);
    ASSERT_TRUE(truth);
    const auto matches = same_structure(parsed, truth.value());
    ASSERT_EQ(matches.size(), 1U) << "the true structure must be exactly one candidate";
    EXPECT_EQ(tiers_of(real, parsed, matches.front()),
              (std::vector<std::string>{"worst: active", "typical: active", "no-dept: active"}));
#endif
}

}  // namespace
