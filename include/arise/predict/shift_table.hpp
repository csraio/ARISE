#pragma once
// The 2D shift predictor of engine 2 (the engine-2 plan, P1, 2026-12-06): a table of the
// shifts observed for each atom surrounding (chem::sphere_codes), and a prediction that
// looks a carbon up with its widest surrounding first, falling back to narrower ones.
// No chemistry is written in: every number comes from the training spectra.

#include "arise/chem/molecule.hpp"
#include "arise/chem/perception.hpp"
#include "arise/core/result.hpp"
#include "arise/core/units.hpp"

#include <cstddef>
#include <cstdint>
#include <optional>
#include <span>
#include <vector>

namespace arise::predict {

/// One training molecule: its structure and the observed shift of each atom, in atom order
/// (empty where the spectrum assigns none). Only carbon shifts are used.
struct ShiftExample {
    const chem::Molecule* molecule = nullptr;
    std::span<const std::optional<core::Ppm>> shifts;
};

/// What the training spectra say about one surrounding: the median of its shifts, the
/// median absolute deviation from that median (its spread), and how many molecules showed
/// it. Shifts are stored to 0.001 ppm.
struct CodeStats {
    core::Ppm median;
    core::Ppm spread;
    std::uint32_t molecules = 0;

    friend bool operator==(const CodeStats&, const CodeStats&) = default;
};

/// Observed carbon shifts by surrounding, for radius 0 to max_radius().
class ShiftTable {
public:
    ShiftTable() = default;

    /// Builds the table from `examples`, for radius 0 to `max_radius` (a negative radius
    /// counts as 0). For each radius and each sphere code of a carbon with a shift, a
    /// molecule contributes one value: the median shift of its carbons with that code, so a
    /// symmetric molecule counts once. Examples without a molecule, or whose shift list does
    /// not have one entry per atom, are skipped.
    [[nodiscard]] static ShiftTable build(std::span<const ShiftExample> examples, int max_radius);

    /// Reads a table written by write(): the magic bytes "ARST", format version 1, then
    /// fixed-width little-endian fields (see shift_table.cpp). ParseError for anything else:
    /// wrong magic or version, a truncated or overlong table, codes not strictly ascending
    /// within a radius, a negative spread, or a code seen by no molecule.
    [[nodiscard]] static core::Result<ShiftTable> read(std::span<const std::byte> bytes);

    /// The table as bytes for read(); the same table always gives the same bytes.
    [[nodiscard]] std::vector<std::byte> write() const;

    /// This table with its gaps filled from `other`: at each radius up to max_radius(), every
    /// entry of `other` whose code this table lacks is added; entries both hold keep this
    /// table's values. The engine-2 plan's P3 (2026-12-07): NMRexp's self-trained labels fill
    /// only surroundings nmrshiftdb2 never showed, never diluting the ones it did.
    [[nodiscard]] ShiftTable filled_from(const ShiftTable& other) const;

    [[nodiscard]] int max_radius() const noexcept;
    /// How many surroundings the table holds at `radius` (0 outside 0..max_radius()).
    [[nodiscard]] std::size_t entries(int radius) const noexcept;
    /// What the table holds for `code` at `radius`, if anything.
    [[nodiscard]] std::optional<CodeStats> find(int radius, std::uint64_t code) const;

    friend bool operator==(const ShiftTable&, const ShiftTable&) = default;

    struct Entry {
        std::uint64_t code = 0;
        std::int32_t median = 0;   // 0.001 ppm
        std::uint32_t spread = 0;  // 0.001 ppm
        std::uint32_t molecules = 0;

        friend bool operator==(const Entry&, const Entry&) = default;
    };

private:
    // Fills buckets_ from radii_; every way of making a table ends with it.
    void index();

    std::vector<std::vector<Entry>> radii_;  // per radius, sorted by code
    // Per radius: where each bucket of codes starts in radii_ (a bucket is the codes sharing
    // their top bits; one more start marks the end), so find() searches one bucket. Derived
    // from radii_, never written.
    std::vector<std::vector<std::uint32_t>> buckets_;
};

/// The predicted shift of one atom, and what it rests on.
struct ShiftPrediction {
    /// Empty for non-carbon atoms and for carbons whose surrounding the table never saw,
    /// even at radius 0: unknown, never evidence against a candidate.
    std::optional<core::Ppm> shift;
    /// The widest radius that matched (-1 if none): the larger, the closer the training
    /// molecules' surroundings are to this atom's.
    int radius = -1;
    core::Ppm spread;
    std::uint32_t molecules = 0;

    friend bool operator==(const ShiftPrediction&, const ShiftPrediction&) = default;
};

/// The chemist-facing knobs of predict_carbon_shifts.
struct PredictOptions {
    /// The widest radius tried (capped at the table's). 4 by measurement
    /// (CarbonShiftHoldout, 2026-12-06): wider gains under 0.01 ppm and doubles the table.
    int max_radius = 4;
    /// A surrounding counts only if at least this many training molecules showed it;
    /// otherwise the next narrower radius is tried. 1 by measurement: requiring more
    /// raised the hold-out error.
    std::uint32_t min_molecules = 1;
};

/// One prediction per atom of `molecule`, in atom order: each carbon is looked up with its
/// widest surrounding first (chem::sphere_codes), then narrower ones, until the table holds
/// it with enough molecules.
[[nodiscard]] std::vector<ShiftPrediction> predict_carbon_shifts(const chem::Molecule& molecule,
                                                                 const ShiftTable& table,
                                                                 PredictOptions options = {});

/// predict_carbon_shifts with the molecule's chem::Perception already done; the same
/// predictions.
[[nodiscard]] std::vector<ShiftPrediction> predict_carbon_shifts(const chem::Molecule& molecule,
                                                                 const chem::Perception& perception,
                                                                 const ShiftTable& table,
                                                                 PredictOptions options = {});

}  // namespace arise::predict
