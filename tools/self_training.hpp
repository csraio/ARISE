#pragma once
// Self-training of the 13C shift table on NMRexp's unassigned spectra (the engine-2 plan, P3,
// 2026-12-07). Development-only: tools/self_train_shifts runs it on GitHub Actions; ARISE's
// engine only ever reads the resulting table.
//
// Each pass predicts every NMRexp molecule with the table built so far, pairs its peaks with
// its carbon groups as predict::score_carbons does, and keeps only confident pairs: the whole
// spectrum is explained one-to-one (no unexplained peak, no assumed overlap), the pair agrees
// within `accept` expected errors, and it is clearly the best pairing both ways (the group's
// next-best peak and the peak's next-best group each cost at least `margin` more). The kept
// pairs become assigned shifts, which the next pass adds to the table.

#include "arise/chem/molecule.hpp"
#include "arise/predict/score.hpp"
#include "arise/predict/shift_table.hpp"

#include <cstddef>
#include <cstdint>
#include <optional>
#include <span>
#include <string>
#include <string_view>
#include <vector>

namespace arise::tools {

/// One NMRexp 13C spectrum as scripts/build_nmrexp.py writes it.
struct NmrexpRecord {
    long long number = 0;
    std::string solvent;
    std::string smiles;
    std::vector<double> shifts;  // ppm, in NMRexp's order
};

/// The data lines of build_nmrexp.py's TSV ('#' lines skipped); a malformed line (not four
/// tab-separated fields, a bad number, no shift) is skipped and counted in `malformed`.
[[nodiscard]] std::vector<NmrexpRecord> parse_nmrexp(std::string_view text, std::size_t& malformed);

/// The confidence rule. Costs are in expected errors, as in predict::score_carbons.
struct SelfTrainingOptions {
    double accept = 1.0;
    double margin = 1.0;
    int passes = 2;
    predict::ScoreOptions score;
};

/// One NMRexp molecule with the shifts its confident pairs assigned: one entry per atom of
/// `molecule` (empty for non-carbons and carbons left unassigned).
struct AssignedRecord {
    long long number = 0;
    std::string smiles;
    chem::Molecule molecule;
    std::vector<std::optional<double>> shifts;
};

/// The confident assignments of `record` with `table`, or none (unreadable SMILES, a
/// spectrum not explained one-to-one, or no confident pair).
[[nodiscard]] std::optional<AssignedRecord> assign_confident(const NmrexpRecord& record,
                                                             const predict::ShiftTable& table,
                                                             const SelfTrainingOptions& options);

/// What one pass did.
struct PassStats {
    std::size_t records = 0;
    std::size_t molecules = 0;  // with at least one confident pair
    std::size_t carbons = 0;    // assigned carbons
};

/// Runs options.passes passes: each builds the table (radius `max_radius`) from `base` plus
/// the previous pass's assignments and assigns every record anew. Returns the last pass's
/// assignments; `stats` gets one entry per pass.
[[nodiscard]] std::vector<AssignedRecord> self_train(std::span<const predict::ShiftExample> base,
                                                     std::span<const NmrexpRecord> records,
                                                     int max_radius,
                                                     const SelfTrainingOptions& options,
                                                     std::vector<PassStats>& stats);

/// `records` in the 13C extract's format (tools::parse_shift_extract): id, tab, SMILES, tab,
/// then the per-atom shifts separated by spaces ('.' for non-carbons, '-' for carbons
/// without a shift); ids are the NMRexp numbers.
[[nodiscard]] std::string to_extract_lines(std::span<const AssignedRecord> records);

/// The '#' header for to_extract_lines' output: the generator and its settings (`base_half`
/// of nmrshiftdb2, `passes`), the licences (NMRexp's CC BY 4.0 and nmrshiftdb2's), the
/// columns, and every '#' line of the NMRexp extract (`nmrexp_text`, build_nmrexp.py's
/// output) after "# NMRexp extract: ". Every line starts with '#'.
[[nodiscard]] std::string labels_header(std::string_view nmrexp_text, std::string_view base_half,
                                        int passes);

/// A whole-molecule fingerprint: every atom's sphere code at the widest radius (the atom
/// count), sorted. Atom order does not change it, so it finds the same structure written
/// differently; a held-out molecule's NMRexp labels are dropped by it before measuring.
[[nodiscard]] std::vector<std::uint64_t> structure_key(const chem::Molecule& molecule);

}  // namespace arise::tools
