// Hold-out accuracy of the 1H shift table (P4 part A, docs/methods/p4_hsqc.md). The table is
// the 13C machinery trained on tests/data/reference/nmrshiftdb2_1h_all.tsv, which gives each
// carbon the mean 1H shift of its hydrogens: built from the even-ID records, it predicts
// every labelled carbon of the odd-ID records whose structure no even-ID record shares.
// Reported, as the method fixes: the grid of widest radius 3-8 and minimum molecules 1-3,
// the defaults that grid's rule picks, the error by widest matched radius at those defaults,
// and the radius-0 baseline, with the method's two hypotheses.

#include "arise/predict/hsqc_score.hpp"
#include "arise/predict/shift_table.hpp"
#include "holdout_support.hpp"
#include "reference_fixtures.hpp"

#include <gtest/gtest.h>

#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <iostream>
#include <string>
#include <vector>

namespace {

using arise::test::holdout::Accuracy;
using arise::test::holdout::mean_of;
using arise::test::holdout::measure;
using arise::test::holdout::print_grid;
using arise::test::holdout::read_records;
using arise::test::holdout::Record;
using arise::test::holdout::split_records;

constexpr int kTableRadius = 8;

// Measured by this test on 2026-12-11 (docs/results.md, "P4 part A"): the rule picks widest
// radius 4 and minimum molecules 1, which predict 32,643 of 32,656 test carbons at MAE
// 0.259622 ppm (radius-0 baseline 0.785447 ppm), with these MAEs by widest matched radius 0-4
// (part B's expected 1H errors). Re-measure on purpose when the codes, the table or the
// extract change.
constexpr int kMeasuredRadius = 4;
constexpr std::uint32_t kMeasuredMinMolecules = 1;
constexpr std::size_t kMeasuredPredicted = 32643;
constexpr double kMeasuredMae = 0.259622;
constexpr std::array kMeasuredMaeByRadius{1.05461, 0.496548, 0.239994, 0.170053, 0.0895258};
// The method's rule: a pair within this much of the lowest MAE, with a smaller radius and
// then a smaller minimum, is preferred.
constexpr double kPreferSmallerWithin = 0.002;

struct Choice {
    arise::predict::PredictOptions options;
    Accuracy accuracy;
};

// The grid's pair the method's rule picks.
Choice choose_defaults(const std::vector<const Record*>& tests,
                       const arise::predict::ShiftTable& table) {
    std::vector<Choice> grid;
    double lowest = INFINITY;
    for (int radius = 3; radius <= kTableRadius; ++radius) {
        for (const std::uint32_t min_molecules : {1U, 2U, 3U}) {
            const arise::predict::PredictOptions options{
                .max_radius = radius,
                .min_molecules = min_molecules,
            };
            grid.push_back({.options = options, .accuracy = measure(tests, table, options)});
            lowest = std::min(lowest, grid.back().accuracy.mae);
        }
    }
    // The grid is in order of radius, then minimum: the first pair within reach is chosen.
    for (const auto& choice : grid) {
        if (choice.accuracy.mae <= lowest + kPreferSmallerWithin) {
            return choice;
        }
    }
    return grid.front();
}

void report_choice(const Choice& chosen) {
    const auto& a = chosen.accuracy;
    std::cout << "[ 1H holdout ] defaults by the method's rule: radius "
              << chosen.options.max_radius << ", min molecules " << chosen.options.min_molecules
              << "; predicted " << a.predicted << "/" << a.carbons << ", MAE " << a.mae
              << ", median " << a.median << ", p90 " << a.p90 << " ppm; by widest matched radius:";
    for (std::size_t radius = 0; radius < a.by_radius.size(); ++radius) {
        std::cout << " " << radius << ": " << a.by_radius[radius].size() << " carbons, MAE "
                  << mean_of(a.by_radius[radius]) << ";";
    }
    std::cout << "\n";
}

// Prints the radius-0 baseline and whether the method's two hypotheses hold.
void report_hypotheses(const Accuracy& a, const Accuracy& baseline) {
    std::cout << "[ 1H holdout ] radius-0 baseline: predicted " << baseline.predicted << "/"
              << baseline.carbons << ", MAE " << baseline.mae << ", median " << baseline.median
              << ", p90 " << baseline.p90 << " ppm\n";
    bool falls = true;
    for (std::size_t radius = 1; radius < a.by_radius.size(); ++radius) {
        falls = falls && mean_of(a.by_radius[radius]) < mean_of(a.by_radius[radius - 1]);
    }
    std::cout << "[ 1H holdout ] A-H1 (defaults beat the baseline): "
              << (a.mae < baseline.mae ? "holds" : "does not hold")
              << "; A-H2 (MAE falls with each wider radius): "
              << (falls ? "holds" : "does not hold") << "\n";
}

// Checks the error by widest matched radius against the measurement.
void check_by_radius(const Accuracy& a) {
    ASSERT_EQ(a.by_radius.size(), kMeasuredMaeByRadius.size());
    for (std::size_t radius = 0; radius < kMeasuredMaeByRadius.size(); ++radius) {
        EXPECT_NEAR(mean_of(a.by_radius[radius]), kMeasuredMaeByRadius[radius], 0.0001)
            << "radius " << radius;
    }
}

// Checks the choice and its accuracy against the measurement.
void check_measured(const Choice& chosen, const Accuracy& baseline) {
    const auto& a = chosen.accuracy;
    EXPECT_EQ(chosen.options.max_radius, kMeasuredRadius);
    EXPECT_EQ(chosen.options.min_molecules, kMeasuredMinMolecules);
    EXPECT_GE(a.predicted, kMeasuredPredicted);
    EXPECT_LE(a.mae, kMeasuredMae + 0.0001);
    EXPECT_LT(a.mae, baseline.mae);
    check_by_radius(a);
}

// The HSQC score's expected 1H errors and 1H lookup are these measurements.
void check_hsqc_defaults() {
    const arise::predict::HsqcScoreOptions hsqc;
    EXPECT_EQ(hsqc.proton_predict.max_radius, kMeasuredRadius);
    EXPECT_EQ(hsqc.proton_predict.min_molecules, kMeasuredMinMolecules);
    ASSERT_EQ(hsqc.proton_expected_error.size(), kMeasuredMaeByRadius.size());
    for (std::size_t radius = 0; radius < kMeasuredMaeByRadius.size(); ++radius) {
        EXPECT_NEAR(hsqc.proton_expected_error[radius].value(), kMeasuredMaeByRadius[radius],
                    0.0001)
            << "radius " << radius;
    }
}

// Prints the size of the table the page would ship: all records, up to `radius`.
void report_shipped_size(const std::vector<Record>& records, int radius) {
    std::vector<arise::predict::ShiftExample> all;
    all.reserve(records.size());
    for (const auto& record : records) {
        all.push_back({.molecule = &record.molecule, .shifts = record.shifts});
    }
    const auto shipped = arise::predict::ShiftTable::build(all, radius);
    std::cout << "[ 1H holdout ] table from all " << all.size() << " records, radius " << radius
              << ": " << shipped.write().size() << " bytes\n";
}

TEST(ProtonShiftHoldout, PredictsTheOddIdsAndBeatsTheRadiusZeroBaseline) {
#ifdef __EMSCRIPTEN__
    GTEST_SKIP() << "measured natively over the full extract; far slower under wasm checks";
#endif
    const std::string extract = arise::test::join_chunks(arise::test::kNmrshiftdb1hChunks);
    const auto records = read_records(arise::tools::parse_shift_extract(extract));
    const auto [training, tests, overlapping] = split_records(records);
    const auto table = arise::predict::ShiftTable::build(training, kTableRadius);
    std::cout << "[ 1H holdout ] records read " << records.size() << ", training "
              << training.size() << ", test " << tests.size() << " (" << overlapping
              << " odd-ID records left out: structure also among the even IDs)\n";
    print_grid("1H", tests, table, kTableRadius);
    EXPECT_GT(tests.size(), 4000U);

    const auto chosen = choose_defaults(tests, table);
    report_choice(chosen);
    const auto baseline = measure(tests, table, {.max_radius = 0, .min_molecules = 1});
    report_hypotheses(chosen.accuracy, baseline);
    check_measured(chosen, baseline);
    check_hsqc_defaults();
    report_shipped_size(records, chosen.options.max_radius);
}

}  // namespace
