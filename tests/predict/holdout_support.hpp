#pragma once
// Shared by the hold-out accuracy tests of the shift tables (13C: shift_holdout_test.cpp,
// 1H: proton_holdout_test.cpp): reading an nmrshiftdb2 extract, splitting it by ID parity
// with no structure in both halves, and measuring a table's predictions on the test half.
// An extract holds one value per carbon (a 13C shift, or the mean 1H shift of the hydrogens
// on that carbon), so both tables are built and measured the same way.

#include "arise/chem/molecule.hpp"
#include "arise/chem/perception.hpp"
#include "arise/predict/shift_table.hpp"
#include "group_shifts.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <iostream>
#include <optional>
#include <set>
#include <string_view>
#include <vector>

namespace arise::test::holdout {

using arise::core::Ppm;

// One readable extract record: its structure, shifts and structure fingerprint.
struct Record {
    long long id = 0;
    arise::chem::Molecule molecule;
    std::vector<std::optional<Ppm>> shifts;
    std::vector<std::uint64_t> structure;  // sorted codes at the widest radius
};

inline std::vector<Record> read_records(const std::vector<arise::tools::ShiftRecord>& extract) {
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

inline double mean_of(const std::vector<double>& values) {
    double total = 0;
    for (const double v : values) {
        total += v;
    }
    return values.empty() ? 0.0 : total / static_cast<double>(values.size());
}

inline Accuracy measure(const std::vector<const Record*>& tests,
                        const arise::predict::ShiftTable& table,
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
inline void print_grid(std::string_view label, const std::vector<const Record*>& tests,
                       const arise::predict::ShiftTable& table, int table_radius) {
    std::cout << "[ " << label << " holdout ] entries by radius:";
    for (int radius = 0; radius <= table_radius; ++radius) {
        std::cout << " " << radius << ":" << table.entries(radius);
    }
    std::cout << "\n";
    for (int radius = 3; radius <= table_radius; ++radius) {
        for (const std::uint32_t min_molecules : {1U, 2U, 3U}) {
            const auto a =
                measure(tests, table, {.max_radius = radius, .min_molecules = min_molecules});
            std::cout << "[ " << label << " holdout ] radius " << radius << ", min molecules "
                      << min_molecules << ": predicted " << a.predicted << "/" << a.carbons
                      << ", MAE " << a.mae << ", median " << a.median << ", p90 " << a.p90
                      << " ppm\n";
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

inline Split split_records(const std::vector<Record>& records) {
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

}  // namespace arise::test::holdout
