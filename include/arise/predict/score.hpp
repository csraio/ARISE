#pragma once
// How well a candidate's predicted 13C shifts match the chemist's 13C peaks (the engine-2
// plan, P2, 2026-12-06): observed peaks are paired with the candidate's carbon groups by
// optimal matching, each pair costs its error relative to how far a prediction of that kind
// is expected to be off, and the candidate's score is the mean cost. Lower is better. A
// score only orders candidates; it never eliminates one.

#include "arise/chem/molecule.hpp"
#include "arise/chem/perception.hpp"
#include "arise/core/result.hpp"
#include "arise/core/units.hpp"
#include "arise/nmr1d/dept.hpp"
#include "arise/predict/shift_table.hpp"

#include <cstddef>
#include <optional>
#include <span>
#include <vector>

namespace arise::predict {

/// The knobs of score_carbons.
struct ScoreOptions {
    PredictOptions predict;
    /// The expected absolute error of a prediction by its widest matched radius (index):
    /// CarbonShiftHoldout's measured mean absolute error per radius (2026-12-06, checked
    /// by that test). A radius past the end uses the last value.
    std::vector<core::Ppm> expected_error = {
        core::Ppm{19.2089}, core::Ppm{6.0902},   core::Ppm{2.54097},
        core::Ppm{1.70455}, core::Ppm{0.761071},
    };
    /// A pair costs its error divided by the expected error, at most `cap`. A peak that no
    /// carbon group explains, and a pair whose DEPT types disagree, cost `cap`. 12 by
    /// measurement (CarbonFitReference.DISABLED_PubChemRanksWithPredictedShifts,
    /// 2026-12-06): ranking improved from cap 2 to 12 and stayed level at 20.
    double cap = 12.0;
    /// What pairing a carbon group without a prediction costs: one expected error, so an
    /// unknown carbon neither helps nor sinks a candidate.
    double unknown = 1.0;
};

/// One carbon group of the candidate (atoms nmr_equivalence's `most` partition puts
/// together) and the peak it was paired with.
struct GroupPairing {
    std::vector<std::size_t> atoms;
    /// The median prediction of the group's atoms; empty if none was predicted.
    std::optional<core::Ppm> predicted;
    /// The widest radius matched by all of the group's atoms (-1 if none).
    int radius = -1;
    /// Index into the peak list.
    std::size_t peak = 0;
    double cost = 0;
    /// Whether the group shares its peak with another group (an assumed overlap).
    bool overlap = false;

    friend bool operator==(const GroupPairing&, const GroupPairing&) = default;
};

struct CarbonScore {
    /// The mean cost: the total over pairs, overlaps and unexplained peaks, divided by the
    /// larger of the peak count and the group count.
    double score = 0;
    /// Peaks no group explains (more peaks than groups).
    int unexplained = 0;
    /// Groups placed on a peak another group already took (more groups than peaks).
    int overlaps = 0;
    /// Every group, in order of its first atom.
    std::vector<GroupPairing> groups;

    friend bool operator==(const CarbonScore&, const CarbonScore&) = default;
};

/// Scores `molecule` against the chemist's classified 13C peaks:
/// 1. predicts each carbon (predict_carbon_shifts) and groups carbons by
///    chem::nmr_equivalence(molecule).most;
/// 2. pairs peaks with groups one-to-one by smallest total cost (min_cost_assignment); a
///    peak's DEPT types must include the group's carbon type, or the pair costs `cap`;
/// 3. a group left over goes to the peak where it costs least (an overlap); a peak left
///    over is unexplained and costs `cap`.
/// InvalidArgument for an empty peak list, an empty `expected_error`, a non-positive
/// expected error, cap or unknown cost.
[[nodiscard]] core::Result<CarbonScore> score_carbons(
    const chem::Molecule& molecule, std::span<const nmr1d::CarbonAssignment> peaks,
    const ShiftTable& table, const ScoreOptions& options = {});

/// score_carbons with what the carbon fit already worked out for the candidate, so it is
/// not done again: its chem::Perception (shared with filter::check_carbon_fit) and its
/// chem::nmr_equivalence().most classes (filter::CarbonFit::most_classes). The same result
/// as the overload above. InvalidArgument also when `most_classes` does not have one class
/// per atom.
[[nodiscard]] core::Result<CarbonScore> score_carbons(
    const chem::Molecule& molecule, const chem::Perception& perception,
    std::span<const std::size_t> most_classes, std::span<const nmr1d::CarbonAssignment> peaks,
    const ShiftTable& table, const ScoreOptions& options = {});

/// score_carbons with the candidate's carbon predictions already made
/// (predict_carbon_shifts, one per atom, with `options.predict`), so a caller scoring the same
/// candidate twice (13C and HSQC) predicts once. The same result as the overloads above.
/// InvalidArgument also when `predictions` does not have one prediction per atom.
[[nodiscard]] core::Result<CarbonScore> score_carbons(
    const chem::Molecule& molecule, std::span<const std::size_t> most_classes,
    std::span<const ShiftPrediction> predictions, std::span<const nmr1d::CarbonAssignment> peaks,
    const ScoreOptions& options = {});

}  // namespace arise::predict
