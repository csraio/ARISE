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
#include "group_shifts.hpp"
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

// One readable extract record: its structure, shifts and structure fingerprint.
struct Record {
    long long id = 0;
    arise::chem::Molecule molecule;
    std::vector<std::optional<Ppm>> shifts;
    std::vector<std::uint64_t> structure;  // sorted codes at the widest radius
};

std::vector<Record> read_records(const std::vector<arise::tools::ShiftRecord>& extract) {
    std::vector<Record> records;
    for (const auto& row : extract) {
        auto molecule = arise::chem::parse_smiles(row.smiles);
        if (!molecule || molecule.value().atoms().size() != row.shifts.size()) {
            continue;
        }
        Record record{
            .id = row.id,
            .molecule = std::move(molecule).value(),
            .shifts = {},
            .structure = {},
        };
        for (const auto& shift : row.shifts) {
            record.shifts.push_back(shift ? std::optional<Ppm>{Ppm{*shift}} : std::nullopt);
        }
        const int radius = static_cast<int>(record.molecule.atoms().size());
        const auto codes = arise::chem::sphere_codes(record.molecule, radius);
        for (std::size_t atom = 0; atom < codes.atoms(); ++atom) {
            record.structure.push_back(codes.code(atom, radius));
        }
        std::sort(record.structure.begin(), record.structure.end());
        records.push_back(std::move(record));
    }
    return records;
}

struct Accuracy {
    std::size_t carbons = 0;
    std::size_t predicted = 0;
    double mae = 0;
    double median = 0;
    double p90 = 0;
    // Per widest matched radius (index): absolute errors.
    std::vector<std::vector<double>> by_radius;
};

double mean_of(const std::vector<double>& values) {
    double total = 0;
    for (const double v : values) {
        total += v;
    }
    return values.empty() ? 0.0 : total / static_cast<double>(values.size());
}

Accuracy measure(const std::vector<const Record*>& tests, const arise::predict::ShiftTable& table,
                 arise::predict::PredictOptions options) {
    Accuracy accuracy;
    std::vector<double> errors;
    for (const auto* record : tests) {
        const auto predictions =
            arise::predict::predict_carbon_shifts(record->molecule, table, options);
        for (std::size_t atom = 0; atom < predictions.size(); ++atom) {
            const auto& observed = record->shifts[atom];
            const auto& predicted = predictions[atom].shift;
            if (record->molecule.atoms()[atom].element != arise::chem::Element::C ||
                !observed.has_value()) {
                continue;
            }
            ++accuracy.carbons;
            if (predicted.has_value()) {
                const double error = std::abs(predicted->value() - observed->value());
                errors.push_back(error);
                const auto radius = static_cast<std::size_t>(predictions[atom].radius);
                if (accuracy.by_radius.size() <= radius) {
                    accuracy.by_radius.resize(radius + 1);
                }
                accuracy.by_radius[radius].push_back(error);
            }
        }
    }
    accuracy.predicted = errors.size();
    if (errors.empty()) {
        return accuracy;
    }
    accuracy.mae = mean_of(errors);
    std::sort(errors.begin(), errors.end());
    accuracy.median = errors[errors.size() / 2];
    accuracy.p90 = errors[(errors.size() * 9) / 10];
    return accuracy;
}

// Prints the table's entries per radius and the accuracy for each widest radius and
// minimum molecule count.
void print_grid(const std::vector<const Record*>& tests, const arise::predict::ShiftTable& table) {
    std::cout << "[ 13C holdout ] entries by radius:";
    for (int radius = 0; radius <= kTableRadius; ++radius) {
        std::cout << " " << radius << ":" << table.entries(radius);
    }
    std::cout << "\n";
    for (int radius = 3; radius <= kTableRadius; ++radius) {
        for (const std::uint32_t min_molecules : {1U, 2U, 3U}) {
            const auto a =
                measure(tests, table, {.max_radius = radius, .min_molecules = min_molecules});
            std::cout << "[ 13C holdout ] radius " << radius << ", min molecules " << min_molecules
                      << ": predicted " << a.predicted << "/" << a.carbons << ", MAE " << a.mae
                      << ", median " << a.median << ", p90 " << a.p90 << " ppm\n";
        }
    }
}

// The even-ID records as training examples, and the odd-ID records whose structure no
// even-ID record shares as tests; with the number of odd-ID records left out.
struct Split {
    std::vector<arise::predict::ShiftExample> training;
    std::vector<const Record*> tests;
    std::size_t overlapping = 0;
};

Split split_records(const std::vector<Record>& records) {
    Split split;
    std::set<std::vector<std::uint64_t>> seen;
    for (const auto& record : records) {
        if (record.id % 2 == 0) {
            split.training.push_back({.molecule = &record.molecule, .shifts = record.shifts});
            seen.insert(record.structure);
        }
    }
    for (const auto& record : records) {
        if (record.id % 2 == 0) {
            continue;
        }
        if (seen.contains(record.structure)) {
            ++split.overlapping;
        } else {
            split.tests.push_back(&record);
        }
    }
    return split;
}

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
    print_grid(tests, table);
    const auto chosen = measure(tests, table, {});
    EXPECT_GT(tests.size(), 10000U);
    check_defaults(chosen);
}

}  // namespace
