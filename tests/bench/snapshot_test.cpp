// bench/snapshot (plan 3d): the record of results the speed work must not change.

#include "snapshot.hpp"

#include "pubchem_fixture.hpp"
#include "reference_fixtures.hpp"

#include <gtest/gtest.h>

#include <algorithm>
#include <iterator>
#include <string>
#include <string_view>
#include <vector>

namespace {

using arise::bench::fingerprint;
using arise::bench::split_searches;

arise::bench::BenchmarkCase benchmark_case() {
    const auto parsed = arise::bench::parse_benchmark_case(
        arise::test::join_chunks(arise::test::kBenchmarkSpectrumChunks));
    EXPECT_TRUE(parsed);
    return parsed ? parsed.value() : arise::bench::BenchmarkCase{};
}

TEST(SnapshotFingerprint, MatchesPublishedFnv1aTestVectors) {
    // 64-bit FNV-1a test vectors of the IETF draft "The FNV Non-Cryptographic Hash
    // Algorithm" (draft-eastlake-fnv), checked against an independent Python computation.
    EXPECT_EQ(fingerprint(""), "cbf29ce484222325");
    EXPECT_EQ(fingerprint("a"), "af63dc4c8601ec8c");
    EXPECT_EQ(fingerprint("foobar"), "85944171f73967e8");
}

TEST(SnapshotSearches, SplitsByFormulaHeaders) {
    const std::string all = "ignored\n## A1\nrow 1\nrow 2\n## B2\nrow 3\n";
    const auto searches = split_searches(all);
    ASSERT_EQ(searches.size(), 2U);
    EXPECT_EQ(searches[0].first, "A1");
    EXPECT_EQ(searches[0].second, "row 1\nrow 2\n");
    EXPECT_EQ(searches[1].first, "B2");
    EXPECT_EQ(searches[1].second, "row 3\n");
    EXPECT_TRUE(split_searches("").empty());
    EXPECT_TRUE(split_searches("no headers\n").empty());
}

TEST(SnapshotSearches, FindsEveryRecordedSearch) {
    const auto all = arise::test::join_chunks(arise::test::kPubchemSearchesChunks);
    const auto searches = split_searches(all);
    EXPECT_EQ(searches.size(), 8U);
    const auto has = [&](std::string_view formula) {
        return std::any_of(searches.begin(), searches.end(),
                           [&](const auto& s) { return s.first == formula; });
    };
    EXPECT_TRUE(has("C4H8O2"));
    EXPECT_TRUE(has(benchmark_case().formula));
}

// The number of tab-separated fields of each result line of the C4H8O2 search, read as if
// it were the search of `as_case`.
std::vector<long> field_counts(const arise::bench::BenchmarkCase& as_case) {
    const std::vector<arise::bench::Search> searches{{"C4H8O2", arise::test::kPubChemC4H8O2}};
    const auto results = arise::bench::results(searches, as_case);
    EXPECT_TRUE(results && results.value().size() == 1);
    std::vector<long> counts;
    for (const auto& line : results ? results.value()[0].lines : std::vector<std::string>{}) {
        counts.push_back(std::count(line.begin(), line.end(), '\t') + 1);
    }
    return counts;
}

TEST(SnapshotResults, OneLinePerCandidateAndFitsOnlyForTheCasesSearch) {
    const auto imported = arise::bench::clean(arise::test::kPubChemC4H8O2);
    ASSERT_TRUE(imported);
    const auto candidates = arise::bench::parse(imported.value()).molecules.size();
    const auto plain = field_counts(benchmark_case());
    EXPECT_EQ(plain, std::vector<long>(candidates, 3));  // SMILES, fewest, most
    auto as_case = benchmark_case();
    as_case.formula = "C4H8O2";  // now the case's search: one fit field per scenario
    EXPECT_EQ(field_counts(as_case), std::vector<long>(candidates, 6));
}

TEST(SnapshotResults, RejectsAnUnreadableSearch) {
    const std::vector<arise::bench::Search> searches{{"X", "not a PubChem CSV\n"}};
    EXPECT_FALSE(arise::bench::results(searches, benchmark_case()));
}

TEST(SnapshotBody, OneHeaderPerSearchAndOneFingerprintPerLine) {
    const std::vector<arise::bench::SearchResults> all{
        {.formula = "A1", .lines = {"x", "y"}},
        {.formula = "B2", .lines = {}},
    };
    EXPECT_EQ(arise::bench::snapshot(all),
              "## A1 2\n" + fingerprint("x") + "\n" + fingerprint("y") + "\n## B2 0\n");
}

TEST(SnapshotExact, WritesTheIeee754BitsInHex) {
    // IEEE 754 binary64 encodings: +0, 1 (exponent 0x3ff), -2 (sign bit, exponent 0x400) and
    // 0.1 (the nearest double, mantissa 0x999999999999a).
    EXPECT_EQ(arise::bench::exact(0.0), "0000000000000000");
    EXPECT_EQ(arise::bench::exact(1.0), "3ff0000000000000");
    EXPECT_EQ(arise::bench::exact(-2.0), "c000000000000000");
    EXPECT_EQ(arise::bench::exact(0.1), "3fb999999999999a");
}

// Scoring inputs small enough for a quick test: empty tables and one HSQC and one HMBC
// cross peak (the HMBC stage checks the spectra before any candidate); only a scored
// candidate would read them.
arise::bench::ScoringInputs empty_inputs() {
    const arise::io::CorrelationPeak peak{
        .proton = arise::core::Ppm{1.0},
        .carbon = arise::core::Ppm{20.0},
        .intensity = {},
    };
    return {
        .carbon = arise::bench::benchmark_table(""),
        .proton = arise::bench::benchmark_table(""),
        .correlations = {.hsqc = {peak}, .hmbc = {peak}},
    };
}

// The scoring result lines that do not hold four fields, or that hold some of the three
// scores but not all: every candidate gets all three (the inputs hold an HSQC and an HMBC)
// or, eliminated, none.
std::vector<std::string> malformed(const std::vector<std::string>& lines) {
    std::vector<std::string> bad;
    std::copy_if(lines.begin(), lines.end(), std::back_inserter(bad), [](const auto& line) {
        const bool unscored = line.ends_with("\t-\t-\t-");
        return std::count(line.begin(), line.end(), '\t') != 3 ||
               unscored != (line.find("\t-\t") != std::string::npos);
    });
    return bad;
}

// The C4H8O2 search's scoring results, scored with the benchmark case's evidence (so many
// candidates are eliminated) and empty_inputs.
std::vector<arise::bench::SearchResults> small_scoring() {
    auto results = arise::bench::scoring_results(arise::test::kPubChemC4H8O2, benchmark_case(),
                                                 empty_inputs());
    EXPECT_TRUE(results);
    return results ? std::move(results).value() : std::vector<arise::bench::SearchResults>{};
}

TEST(SnapshotScoring, OneResultPerScenarioNamedByFormulaAndScenario) {
    const auto results = small_scoring();
    ASSERT_EQ(results.size(), 3U);
    const auto formula = benchmark_case().formula;
    EXPECT_EQ(results[0].formula, formula + " worst");
    EXPECT_EQ(results[1].formula, formula + " typical");
    EXPECT_EQ(results[2].formula, formula + " no-dept");
}

TEST(SnapshotScoring, OneLinePerCandidateAndScenarioWithFourFields) {
    const auto imported = arise::bench::clean(arise::test::kPubChemC4H8O2);
    ASSERT_TRUE(imported);
    const auto candidates = arise::bench::parse(imported.value()).molecules.size();
    const auto results = small_scoring();
    ASSERT_EQ(results.size(), 3U);
    std::size_t scored = 0;
    for (const auto& scenario : results) {
        EXPECT_EQ(scenario.lines.size(), candidates);
        EXPECT_EQ(malformed(scenario.lines), std::vector<std::string>{});
        scored += static_cast<std::size_t>(
            std::count_if(scenario.lines.begin(), scenario.lines.end(),
                          [](const auto& line) { return !line.ends_with("\t-\t-\t-"); }));
    }
    EXPECT_GT(scored, 0U);  // so the score fields are written somewhere
}

TEST(SnapshotScoring, RejectsAnUnreadableSearch) {
    EXPECT_FALSE(
        arise::bench::scoring_results("not a PubChem CSV\n", benchmark_case(), empty_inputs()));
}

#ifndef __EMSCRIPTEN__
// The first candidate whose fingerprint differs from the committed snapshot's, with its
// recomputed result line; empty when all match.
std::string first_difference(const std::vector<arise::bench::SearchResults>& all,
                             const std::string& committed) {
    const auto expected = arise::bench::snapshot(all);
    const auto body = committed.substr(committed.find("\n## ") + 1);
    if (body == expected) {
        return {};
    }
    std::size_t line = 0;
    for (const auto& search : all) {
        ++line;  // the "## " line
        for (const auto& result : search.lines) {
            const auto at = body.find(fingerprint(result));
            if (at == std::string::npos) {
                return search.formula + " candidate line " + std::to_string(line) + ": " + result;
            }
            ++line;
        }
    }
    return "the searches or their order changed";
}
#endif

TEST(BenchmarkReference, ResultsMatchTheEquivalenceSnapshot) {
    // tests/golden/equivalence_snapshot.tsv, written by bench/arise_snapshot before the speed
    // work: nmr_equivalence and the carbon fit must give exactly the same results.
#ifdef __EMSCRIPTEN__
    GTEST_SKIP() << "every recorded search; far slower under wasm checks";
#else
    const auto all = arise::test::join_chunks(arise::test::kPubchemSearchesChunks);
    const auto results = arise::bench::results(split_searches(all), benchmark_case());
    ASSERT_TRUE(results);
    const auto committed = arise::test::join_chunks(arise::test::kEquivalenceSnapshotChunks);
    EXPECT_TRUE(committed.starts_with(arise::bench::snapshot_header()))
        << "the snapshot's header changed; regenerate on purpose with bench/arise_snapshot";
    EXPECT_EQ(first_difference(results.value(), committed), "");
#endif
}

TEST(BenchmarkReference, ScoresMatchTheScoringSnapshot) {
    // tests/golden/scoring_snapshot.tsv, written by bench/arise_snapshot --scoring: every
    // candidate's 13C, HSQC and HMBC results in both benchmark cases (the pruning case, then
    // the real BMRB case since 2026-12-22), doubles to the last bit, must stay exactly the same.
#ifdef __EMSCRIPTEN__
    GTEST_SKIP() << "scores about 63,000 candidates; far slower under wasm checks";
#else
    const auto taken =
        arise::bench::taken_case(arise::test::join_chunks(arise::test::kRealCaseWalkedChunks));
    ASSERT_TRUE(taken);
    const auto real = arise::bench::read_real_case(
        taken.value(), arise::test::join_chunks(arise::test::kBmrbCasesChunks),
        arise::test::join_chunks(arise::test::kBmrbPeaksChunks),
        arise::test::join_chunks(arise::test::kBmrbHmbcChunks));
    ASSERT_TRUE(real);
    const auto results = arise::bench::scoring_snapshot_results(
        benchmark_case(), arise::test::join_chunks(arise::test::kBenchmarkPubchemChunks),
        real.value(), arise::test::join_chunks(arise::test::kRealCasePubchemChunks),
        arise::test::join_chunks(arise::test::kNmrshiftdbAllChunks),
        arise::test::join_chunks(arise::test::kNmrshiftdb1hChunks));
    ASSERT_TRUE(results);
    ASSERT_EQ(results.value().size(), 6U) << "two cases, three scenarios each";
    const auto committed = arise::test::join_chunks(arise::test::kScoringSnapshotChunks);
    EXPECT_TRUE(committed.starts_with(arise::bench::scoring_header()))
        << "the snapshot's header changed; regenerate on purpose with arise_snapshot --scoring";
    EXPECT_EQ(first_difference(results.value(), committed), "");
#endif
}

}  // namespace
