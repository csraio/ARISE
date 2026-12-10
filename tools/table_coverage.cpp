#include "table_coverage.hpp"

#include "arise/chem/perception.hpp"

#include <algorithm>
#include <set>

namespace arise::tools {

CarbonCoverage coverage_of(const chem::Molecule& molecule, const predict::ShiftTable& table,
                           predict::PredictOptions options) {
    const int widest = std::max(0, std::min(options.max_radius, table.max_radius()));
    options.max_radius = widest;
    const chem::Perception perception{molecule};
    const auto predictions = predict::predict_carbon_shifts(molecule, perception, table, options);
    const auto codes = chem::sphere_codes(molecule, perception, widest);
    CarbonCoverage coverage;
    coverage.carbons_at.assign(static_cast<std::size_t>(widest) + 2, 0);
    for (std::size_t atom = 0; atom < molecule.atoms().size(); ++atom) {
        if (molecule.atoms()[atom].element != chem::Element::C) {
            continue;
        }
        const int radius = predictions[atom].radius;
        const int bucket = radius + 1;  // -1 (no match) goes to bucket 0
        ++coverage.carbons_at[static_cast<std::size_t>(bucket)];
        if (radius < widest) {
            coverage.missing.push_back(MissingSurrounding{
                .atom = atom,
                .radius = bucket,
                .code = codes.code(atom, bucket),
            });
        }
    }
    return coverage;
}

void MissingTally::add(std::string_view id, std::span<const MissingSurrounding> missing) {
    std::set<std::pair<int, std::uint64_t>> counted;
    for (const auto& entry : missing) {
        const std::pair key{entry.radius, entry.code};
        auto [it, added] = rows_.try_emplace(key);
        auto& row = it->second;
        if (added) {
            row.radius = entry.radius;
            row.code = entry.code;
            row.example_id = std::string{id};
            row.example_atom = entry.atom;
        }
        ++row.carbons;
        if (counted.insert(key).second) {
            ++row.molecules;
        }
    }
}

std::vector<MissingTally::Row> MissingTally::rows() const {
    std::vector<Row> rows;
    rows.reserve(rows_.size());
    for (const auto& [key, row] : rows_) {
        rows.push_back(row);
    }
    // rows_ is ordered by (radius, code), so a stable sort by molecules keeps that order
    // within ties.
    std::stable_sort(rows.begin(), rows.end(),
                     [](const Row& a, const Row& b) { return a.molecules > b.molecules; });
    return rows;
}

core::Result<CoverageInput> parse_coverage_input(std::string_view line) {
    const auto first = line.find('\t');
    if (first == std::string_view::npos || first == 0) {
        return core::Error{
            .code = core::ErrorCode::InvalidArgument,
            .message = "expected an identifier, a tab and a SMILES",
        };
    }
    const auto second = line.find('\t', first + 1);
    const auto smiles = line.substr(
        first + 1, second == std::string_view::npos ? std::string_view::npos : second - first - 1);
    if (smiles.empty()) {
        return core::Error{
            .code = core::ErrorCode::InvalidArgument,
            .message = "no SMILES after the identifier",
        };
    }
    return CoverageInput{
        .id = std::string{line.substr(0, first)},
        .smiles = std::string{smiles},
        .rest =
            second == std::string_view::npos ? std::string{} : std::string{line.substr(second + 1)},
    };
}

}  // namespace arise::tools
