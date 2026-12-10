#pragma once
// Development-only (docs/methods/coconut_coverage.md): how widely the 13C shift table
// matches each carbon of a molecule, and which surroundings the table lacks. Used by
// tools/table_coverage.cpp to measure the table's coverage of a structure set.

#include "arise/chem/molecule.hpp"
#include "arise/core/result.hpp"
#include "arise/predict/shift_table.hpp"

#include <cstddef>
#include <cstdint>
#include <map>
#include <span>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

namespace arise::tools {

/// One carbon the table did not match at the widest radius tried: the first surrounding
/// it lacks (or holds with too few molecules), one radius wider than the match.
struct MissingSurrounding {
    std::size_t atom = 0;
    int radius = 0;
    std::uint64_t code = 0;
};

/// The coverage of one molecule's carbons.
struct CarbonCoverage {
    /// carbons_at[r + 1] = the carbons whose widest matched radius is r, for r = -1 (no
    /// match at all) up to the widest radius tried.
    std::vector<std::size_t> carbons_at;
    /// One entry per carbon matched below the widest radius tried, in atom order.
    std::vector<MissingSurrounding> missing;
};

/// The coverage of `molecule` by `table`, as predict::predict_carbon_shifts matches it with
/// `options`; the widest radius tried is the smaller of options.max_radius and the table's.
[[nodiscard]] CarbonCoverage coverage_of(const chem::Molecule& molecule,
                                         const predict::ShiftTable& table,
                                         predict::PredictOptions options = {});

/// Missing surroundings summed over molecules.
class MissingTally {
public:
    struct Row {
        int radius = 0;
        std::uint64_t code = 0;
        std::size_t molecules = 0;  // molecules with at least one such carbon
        std::size_t carbons = 0;    // carbons over all those molecules
        std::string example_id;     // the first molecule added with it
        std::size_t example_atom = 0;
    };

    /// Adds one molecule's missing surroundings under `id`.
    void add(std::string_view id, std::span<const MissingSurrounding> missing);
    /// Every surrounding added: the most molecules first, then by radius, then by code.
    [[nodiscard]] std::vector<Row> rows() const;

private:
    std::map<std::pair<int, std::uint64_t>, Row> rows_;
};

/// One line of a coverage input file: an identifier, a SMILES, then any further
/// tab-separated columns, kept as they are.
struct CoverageInput {
    std::string id;
    std::string smiles;
    std::string rest;
};

/// InvalidArgument when the identifier or the SMILES is missing.
[[nodiscard]] core::Result<CoverageInput> parse_coverage_input(std::string_view line);

}  // namespace arise::tools
