// Hold-out accuracy of the 13C predictor (the engine-2 plan, P1). The table is built from
// the even-ID nmrshiftdb2 records (tests/data/reference/nmrshiftdb2_13c_all.tsv) and
// predicts every carbon of the odd-ID records, except records whose structure also appears
// among the even IDs (nmrshiftdb2 can hold one molecule under several IDs), so no test
// molecule was seen in training. Structures are compared by all their sphere codes.
// Reported: coverage (carbons predicted), mean absolute error, median and 90th percentile
// of the absolute error, for each widest radius and minimum molecule count, so the
// defaults of PredictOptions rest on these numbers.

#include "arise/chem/molecule.hpp"
#include "arise/chem/perception.hpp"
#include "arise/predict/score.hpp"
#include "arise/predict/shift_table.hpp"
#include "holdout_support.hpp"
#include "reference_fixtures.hpp"

#include <gtest/gtest.h>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <iostream>
#include <optional>
#include <set>
#include <string>
#include <vector>

namespace {

using arise::core::Ppm;
using arise::test::holdout::Accuracy;
using arise::test::holdout::mean_of;
using arise::test::holdout::measure;
using arise::test::holdout::print_grid;
using arise::test::holdout::read_records;
using arise::test::holdout::split_records;

constexpr int kTableRadius = 8;

// Measured by this test on 2026-12-06 with the default PredictOptions (widest radius 4, a
// match from one molecule counts): 156,639 of 156,678 test carbons predicted, mean absolute
// error 2.99905 ppm. A wider radius gains under 0.01 ppm and doubles the table; requiring
// two or three molecules per match raises the error to 3.51 and 3.87 ppm. The literature's
// HOSE figure on nmrshiftdb2 is 2.85 ppm with 80% of the data for training (Jonas & Kuhn
// 2019, doi:10.1186/s13321-019-0374-3); here half the data trains. Re-measure on purpose
// when the codes, the table or the extract change.
constexpr std::size_t kMeasuredPredicted = 156639;
constexpr double kMeasuredMae = 2.99905;

// Prints the defaults' accuracy by matched radius and checks it against the measurement;
// score_carbons' default expected errors must be these per-radius errors.
void check_defaults(const Accuracy& chosen) {
    std::cout << "[ 13C holdout ] defaults: predicted " << chosen.predicted << "/" << chosen.carbons
              << ", MAE " << chosen.mae << " ppm; by widest matched radius:";
    for (std::size_t radius = 0; radius < chosen.by_radius.size(); ++radius) {
        std::cout << " " << radius << ": " << chosen.by_radius[radius].size() << " carbons, MAE "
                  << mean_of(chosen.by_radius[radius]) << ";";
    }
    std::cout << "\n";
    EXPECT_GE(chosen.predicted, kMeasuredPredicted);
    EXPECT_LE(chosen.mae, kMeasuredMae + 0.0001);
    const auto& expected = arise::predict::ScoreOptions{}.expected_error;
    ASSERT_EQ(expected.size(), chosen.by_radius.size());
    for (std::size_t radius = 0; radius < expected.size(); ++radius) {
        EXPECT_NEAR(expected[radius].value(), mean_of(chosen.by_radius[radius]), 0.0001)
            << "radius " << radius;
    }
}

TEST(CarbonShiftHoldout, PredictsTheOddIdsAtTheMeasuredError) {
#ifdef __EMSCRIPTEN__
    GTEST_SKIP() << "measured natively over the full extract; far slower under wasm checks";
#endif
    const std::string extract = arise::test::join_chunks(arise::test::kNmrshiftdbAllChunks);
    const auto records = read_records(arise::tools::parse_shift_extract(extract));
    const auto [training, tests, overlapping] = split_records(records);
    const auto table = arise::predict::ShiftTable::build(training, kTableRadius);
    std::size_t entries = 0;
    for (int radius = 0; radius <= kTableRadius; ++radius) {
        entries += table.entries(radius);
    }
    std::cout << "[ 13C holdout ] training records " << training.size() << ", test records "
              << tests.size() << " (" << overlapping << " odd-ID records left out: structure "
              << "also among the even IDs); table entries " << entries << ", "
              << table.write().size() << " bytes\n";
    print_grid("13C", tests, table, kTableRadius);
    const auto chosen = measure(tests, table, {});
    EXPECT_GT(tests.size(), 10000U);
    check_defaults(chosen);
}

}  // namespace
