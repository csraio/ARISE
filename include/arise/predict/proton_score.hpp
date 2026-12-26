#pragma once
// How well a candidate's predicted 1H shifts match the chemist's 1D 1H peaks
// (docs/methods/p1h_scoring.md, fixed before any 1D 1H score was computed). Each carbon group
// with hydrogens predicts one 1H peak, from the 1H table, carrying the group's hydrogens.
// Observed peaks are paired with predicted ones by optimal matching; each pair costs its error
// relative to how far predictions of that kind are expected to be off. Integrals, when used,
// are compared with the hydrogens a candidate puts under each peak. Lower is better. A score
// only orders candidates; it never eliminates one.

#include "arise/chem/molecule.hpp"
#include "arise/chem/perception.hpp"
#include "arise/core/result.hpp"
#include "arise/core/units.hpp"
#include "arise/io/peak_csv.hpp"
#include "arise/predict/hsqc_score.hpp"
#include "arise/predict/score.hpp"
#include "arise/predict/shift_table.hpp"

#include <cstddef>
#include <optional>
#include <span>
#include <vector>

namespace arise::predict {

/// The knobs of score_protons.
struct ProtonScoreOptions {
    /// The 1H table's lookup settings (ProtonShiftHoldout's defaults, as the HSQC score).
    PredictOptions predict;
    /// The expected absolute 1H error by widest matched radius: the HSQC score's, which is
    /// ProtonShiftHoldout's measured mean absolute error per radius. A radius past the end
    /// uses the last value.
    std::vector<core::Ppm> expected_error = HsqcScoreOptions{}.proton_expected_error;
    /// A pair costs its error divided by the expected error, at most `cap`; an unexplained
    /// peak costs `cap`. The 13C score's cap.
    double cap = ScoreOptions{}.cap;
    /// What pairing a group without a prediction costs: one expected error, so an unknown
    /// shift neither helps nor sinks a candidate.
    double unknown = 1.0;
    /// Variant I2 of the method: compare each peak's integral (rounded to whole hydrogens)
    /// with the hydrogens the candidate puts under it. Off is variant I1.
    bool use_integrals = false;
    /// Variant O2 of the method: after a first pairing, shift every observed peak by the
    /// median of (observed - predicted) over its pairs, then pair again. Off is O1.
    bool fit_offset = false;
};

/// One predicted 1H peak (a carbon group with hydrogens) and the observed peak it was
/// paired with.
struct ProtonGroup {
    /// The group's atoms (nmr_equivalence's `most` partition).
    std::vector<std::size_t> atoms;
    /// The median prediction of the group's atoms; empty if none was predicted.
    std::optional<core::Ppm> predicted;
    /// The widest radius matched by all of the group's atoms (-1 if none).
    int radius = -1;
    /// The hydrogens on the group's carbons.
    int hydrogens = 0;
    /// Index into the peak list.
    std::size_t peak = 0;
    double cost = 0;
    /// Whether the group shares its peak with another group (an assumed overlap).
    bool overlap = false;

    friend bool operator==(const ProtonGroup&, const ProtonGroup&) = default;
};

struct ProtonScore {
    /// The mean cost: the total over pairs, overlaps, unexplained peaks and (with
    /// `use_integrals`) the integral term, divided by the larger of the number of peaks
    /// counted (all but the unknown ones) and the number of groups.
    double score = 0;
    /// Peaks no group explains, beyond those the candidate's hydrogens on heteroatoms may
    /// account for.
    int unexplained = 0;
    /// Peaks no group explains that the candidate's hydrogens on heteroatoms may account for
    /// (an OH or NH the table cannot predict): not counted.
    int unknown = 0;
    /// Groups placed on a peak another group already took.
    int overlaps = 0;
    /// The shift subtracted from every observed peak (variant O2; 0 otherwise).
    core::Ppm offset{0.0};
    /// With `use_integrals`: the total |integral - hydrogens placed| over the peaks that
    /// hold a group and have an integral, divided by the total of their integrals (0 when
    /// none has one). Its cost in the total is cap x this / 2. 0 without `use_integrals`.
    double integral_mismatch = 0;
    /// Every group, in order of its first atom.
    std::vector<ProtonGroup> groups;

    friend bool operator==(const ProtonScore&, const ProtonScore&) = default;
};

/// Scores `molecule` against the chemist's 1D 1H peaks:
/// 1. predicts the 1H shift of each carbon's hydrogens (`table`), and groups carbons with
///    hydrogens by chem::nmr_equivalence().most;
/// 2. pairs peaks with groups one-to-one by smallest total cost (min_cost_assignment), where a
///    peak may stay unpaired (cost `cap`) and a group left without a peak shares the peak where
///    it costs least (an overlap, at that cost);
/// 3. counts the unpaired peaks as unknown, fewest hydrogens first (its rounded integral, or 1
///    without one), while their total stays within the candidate's hydrogens on atoms other
///    than carbon; the rest are unexplained.
/// InvalidArgument for an empty peak list, a peak with a non-finite shift or a negative or
/// non-finite integral, an empty or non-positive expected-error list, or a non-positive cap or
/// unknown cost.
[[nodiscard]] core::Result<ProtonScore> score_protons(const chem::Molecule& molecule,
                                                      std::span<const io::ObservedPeak> peaks,
                                                      const ShiftTable& table,
                                                      const ProtonScoreOptions& options = {});

/// score_protons with the candidate's chem::Perception and chem::nmr_equivalence().most classes
/// already worked out (as score_carbons takes them). The same result as the overload above.
/// InvalidArgument also when `most_classes` does not have one class per atom.
[[nodiscard]] core::Result<ProtonScore> score_protons(const chem::Molecule& molecule,
                                                      const chem::Perception& perception,
                                                      std::span<const std::size_t> most_classes,
                                                      std::span<const io::ObservedPeak> peaks,
                                                      const ShiftTable& table,
                                                      const ProtonScoreOptions& options = {});

/// score_protons with the candidate's 1H predictions already made, one per atom (on the 1H
/// table with `options.predict`, as score_hsqc makes them). The same result as the overloads
/// above. InvalidArgument also when `most_classes` or `predictions` does not have one entry
/// per atom.
[[nodiscard]] core::Result<ProtonScore> score_protons(const chem::Molecule& molecule,
                                                      std::span<const std::size_t> most_classes,
                                                      std::span<const ShiftPrediction> predictions,
                                                      std::span<const io::ObservedPeak> peaks,
                                                      const ProtonScoreOptions& options = {});

}  // namespace arise::predict
