#pragma once
// How well a candidate explains the chemist's HMBC cross peaks (P5 part B,
// docs/methods/p5_hmbc.md). Each cross peak links a proton with a carbon; through the
// pairings the 13C and HSQC scores already made, the candidate's atoms at those shifts are
// known, and the number of bonds between them decides whether the candidate explains the
// cross peak. Correlations the candidate allows but the spectrum lacks count for nothing. A
// score only orders candidates; it never eliminates one.

#include "arise/chem/molecule.hpp"
#include "arise/core/result.hpp"
#include "arise/hmbc/partners.hpp"
#include "arise/predict/hsqc_score.hpp"
#include "arise/predict/score.hpp"

#include <cstdint>
#include <optional>
#include <span>
#include <vector>

namespace arise::predict {

/// The knobs of score_hmbc.
struct HmbcScoreOptions {
    /// λ of the method: what a four-bond explanation costs, as a share of `cap` (0 to 1).
    /// Chosen on the tuning half by P5 part C; 0 until then.
    double four_bond = 0.0;
    /// What an unexplained cross peak costs: the 13C score's cap, so the scores share a scale.
    double cap = ScoreOptions{}.cap;
};

/// What the candidate makes of one cross peak, by its bond count n (1 + the shortest path
/// from the atom carrying the proton to the carbon):
/// - Explained: n = 2 or 3;
/// - FourBond: n = 4, costing `four_bond` x `cap`;
/// - Unexplained: n = 1, n of 5 or more, or no path, costing `cap`;
/// - Unknown: no HSQC cross peak or no 13C peak among its partners was paired with the
///   candidate's atoms; not counted, so a gap in the data never counts against a candidate.
enum class HmbcVerdict : std::uint8_t { Unknown, Explained, FourBond, Unexplained };

struct HmbcPeakResult {
    HmbcVerdict verdict = HmbcVerdict::Unknown;
    /// The smallest bond count over the partner atoms; empty when Unknown or without a path.
    std::optional<int> bonds;

    friend bool operator==(const HmbcPeakResult&, const HmbcPeakResult&) = default;
};

struct HmbcScore {
    /// The mean cost over the counted (not Unknown) cross peaks; empty when none is counted,
    /// so the candidate is ranked by its other scores alone.
    std::optional<double> score;
    int explained = 0;
    int four_bond = 0;
    int unexplained = 0;
    int unknown = 0;
    /// One result per cross peak, in the order of `partners`.
    std::vector<HmbcPeakResult> peaks;

    friend bool operator==(const HmbcScore&, const HmbcScore&) = default;
};

/// Scores `molecule` against HMBC cross peaks, given:
/// - `carbon`: its 13C score; each group's atoms were paired with 13C peak `group.peak`;
/// - `hsqc`: its HSQC score; each slot's atoms carry the proton of HSQC cross peak `slot.peak`
///   (an overlapping slot shares that cross peak and counts the same);
/// - `partners`: per HMBC cross peak, the HSQC cross peaks and 13C peaks it may belong to
///   (hmbc::find_partners over the same lists the two scores used).
/// The proton side of a cross peak is every atom of a slot paired with one of its HSQC
/// partners; its carbon side, every atom of a group paired with one of its 13C partners.
/// InvalidArgument for an empty `partners` list, `four_bond` outside 0 to 1, a cap that is not
/// positive, or a group or slot atom outside the molecule.
[[nodiscard]] core::Result<HmbcScore> score_hmbc(const chem::Molecule& molecule,
                                                 const CarbonScore& carbon, const HsqcScore& hsqc,
                                                 std::span<const hmbc::CrossPeakPartners> partners,
                                                 const HmbcScoreOptions& options = {});

}  // namespace arise::predict
