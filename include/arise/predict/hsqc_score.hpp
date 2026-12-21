#pragma once
// How well a candidate's predicted HSQC matches the chemist's HSQC cross peaks (P4 part B,
// docs/methods/p4_hsqc.md, fixed before any HSQC score was computed). Each carbon group with
// hydrogens predicts one cross peak: its 13C shift from the 13C table and the 1H shift of its
// hydrogens from the 1H table. Observed cross peaks are paired with predicted ones by
// optimal matching; each pair costs its error on both axes relative to how far predictions
// of that kind are expected to be off. Lower is better. A score only orders candidates; it
// never eliminates one.

#include "arise/chem/molecule.hpp"
#include "arise/chem/perception.hpp"
#include "arise/core/result.hpp"
#include "arise/core/units.hpp"
#include "arise/io/correlation_csv.hpp"
#include "arise/predict/score.hpp"
#include "arise/predict/shift_table.hpp"

#include <cstddef>
#include <optional>
#include <span>
#include <vector>

namespace arise::predict {

/// The knobs of score_hsqc.
struct HsqcScoreOptions {
    PredictOptions carbon_predict;
    /// ProtonShiftHoldout chose the same widest radius and minimum molecules (2026-12-11).
    PredictOptions proton_predict;
    /// The expected absolute 13C error by widest matched radius: the 13C score's.
    std::vector<core::Ppm> carbon_expected_error = ScoreOptions{}.expected_error;
    /// The expected absolute 1H error by widest matched radius: ProtonShiftHoldout's
    /// measured mean absolute error per radius (2026-12-11, checked by that test). A radius
    /// past the end uses the last value.
    std::vector<core::Ppm> proton_expected_error = {
        core::Ppm{1.05461},  core::Ppm{0.496548},  core::Ppm{0.239994},
        core::Ppm{0.170053}, core::Ppm{0.0895258},
    };
    /// A pair costs sqrt(z13C^2 + z1H^2), each z its axis's error divided by the expected
    /// error, at most `cap`; an unexplained cross peak costs `cap`. The 13C score's cap.
    double cap = ScoreOptions{}.cap;
    /// The z of an axis without a prediction: one expected error, so an unknown shift
    /// neither helps nor sinks a candidate.
    double unknown = 1.0;
    /// Variant B2 of the method: after a first pairing, shift every observed 13C coordinate
    /// by the median of (observed - predicted) over its pairs, then pair again.
    bool fit_carbon_offset = false;
};

/// One predicted cross peak (a slot) of a carbon group with hydrogens, and what it was
/// paired with. Every group has one slot; a group of CH2 carbons has a second, optional one,
/// listed only when it was paired.
struct HsqcSlot {
    /// The group's atoms (nmr_equivalence's `most` partition).
    std::vector<std::size_t> atoms;
    /// The median predictions of the group's atoms; empty if none was predicted.
    std::optional<core::Ppm> carbon;
    std::optional<core::Ppm> proton;
    /// The widest radius matched by all of the group's atoms (-1 if none), per axis.
    int carbon_radius = -1;
    int proton_radius = -1;
    /// Whether this is a CH2 group's second slot.
    bool second = false;
    /// Index into the cross-peak list.
    std::size_t peak = 0;
    double cost = 0;
    /// Whether the slot shares its cross peak with another slot (an assumed overlap).
    bool overlap = false;

    friend bool operator==(const HsqcSlot&, const HsqcSlot&) = default;
};

struct HsqcScore {
    /// The mean cost: the total over pairs, overlaps and unexplained cross peaks, divided by
    /// the larger of the cross-peak count and the count of groups with hydrogens.
    double score = 0;
    /// Cross peaks no slot explains.
    int unexplained = 0;
    /// Groups placed on a cross peak another slot already took.
    int overlaps = 0;
    /// The 13C shift subtracted from every observed cross peak (variant B2; 0 otherwise).
    core::Ppm carbon_offset{0.0};
    /// Every group's first slot, and each second slot that was paired, in order of the
    /// group's first atom, first slot before second.
    std::vector<HsqcSlot> slots;

    friend bool operator==(const HsqcScore&, const HsqcScore&) = default;
};

/// Scores `molecule` against the chemist's HSQC cross peaks:
/// 1. predicts each carbon's 13C shift (`carbon_table`) and its hydrogens' 1H shift
///    (`proton_table`), and groups carbons with hydrogens by chem::nmr_equivalence().most;
/// 2. pairs cross peaks with slots one-to-one by smallest total cost (min_cost_assignment),
///    where a cross peak may stay unexplained (cost `cap`), a second slot may stay empty
///    (cost 0), and a first slot left empty shares the cross peak where it costs least (an
///    overlap, at that cost).
/// InvalidArgument for an empty cross-peak list, an empty or non-positive expected-error
/// list, or a non-positive cap or unknown cost.
[[nodiscard]] core::Result<HsqcScore> score_hsqc(const chem::Molecule& molecule,
                                                 std::span<const io::CorrelationPeak> peaks,
                                                 const ShiftTable& carbon_table,
                                                 const ShiftTable& proton_table,
                                                 const HsqcScoreOptions& options = {});

/// score_hsqc with the candidate's chem::Perception and chem::nmr_equivalence().most classes
/// already worked out (as score_carbons takes them). The same result as the overload above.
/// InvalidArgument also when `most_classes` does not have one class per atom.
[[nodiscard]] core::Result<HsqcScore> score_hsqc(const chem::Molecule& molecule,
                                                 const chem::Perception& perception,
                                                 std::span<const std::size_t> most_classes,
                                                 std::span<const io::CorrelationPeak> peaks,
                                                 const ShiftTable& carbon_table,
                                                 const ShiftTable& proton_table,
                                                 const HsqcScoreOptions& options = {});

/// score_hsqc with the candidate's predictions already made, one per atom: the 13C ones
/// (predict_carbon_shifts on the 13C table with `options.carbon_predict`, as score_carbons
/// makes them) and the 1H ones (on the 1H table with `options.proton_predict`). The same
/// result as the overloads above. InvalidArgument also when either list does not have one
/// prediction per atom.
[[nodiscard]] core::Result<HsqcScore> score_hsqc(
    const chem::Molecule& molecule, std::span<const std::size_t> most_classes,
    std::span<const ShiftPrediction> carbon_predictions,
    std::span<const ShiftPrediction> proton_predictions, std::span<const io::CorrelationPeak> peaks,
    const HsqcScoreOptions& options = {});

}  // namespace arise::predict
