#pragma once
// Which peaks of the other spectra each HMBC cross peak could belong to (P5 part B,
// docs/methods/p5_hmbc.md). Spectra only: no molecule is involved (ADR 0003). A candidate's
// HMBC score (predict::score_hmbc) then looks up which of its atoms those peaks were paired
// with.

#include "arise/core/result.hpp"
#include "arise/core/units.hpp"
#include "arise/io/correlation_csv.hpp"
#include "arise/nmr1d/dept.hpp"

#include <cstddef>
#include <span>
#include <vector>

namespace arise::hmbc {

/// How far apart two coordinates may be and still belong to the same atom. The defaults are
/// the method's rule applied to P5 part A: the 95th percentile of the distance from a BMRB
/// HMBC coordinate to the nearest coordinate of the same sample's HSQC (1H, 0.119 ppm) and
/// 1D 13C list (0.714 ppm), rounded up to the next 0.01 ppm (checked by
/// HmbcReference.TolerancesAreThePartAPercentiles).
struct MatchOptions {
    core::Ppm proton_tolerance{0.12};
    core::Ppm carbon_tolerance{0.72};
};

/// The partners of one HMBC cross peak, as ascending indices into the lists given:
/// - `hsqc`: the HSQC cross peaks whose 1H coordinate lies within the proton tolerance of the
///   cross peak's 1H coordinate (the proton is the one an HSQC cross peak shows on its carbon);
/// - `carbon`: the 1D 13C peaks within the carbon tolerance of its 13C coordinate.
struct CrossPeakPartners {
    std::vector<std::size_t> hsqc;
    std::vector<std::size_t> carbon;

    friend bool operator==(const CrossPeakPartners&, const CrossPeakPartners&) = default;
};

/// The partners of every cross peak of `hmbc`, in its order. A distance equal to a tolerance
/// still matches. Empty `hsqc` or `carbon` lists give no partners of that kind.
/// InvalidArgument for an empty `hmbc` list or a tolerance that is not positive.
[[nodiscard]] core::Result<std::vector<CrossPeakPartners>> find_partners(
    std::span<const io::CorrelationPeak> hmbc, std::span<const io::CorrelationPeak> hsqc,
    std::span<const nmr1d::CarbonAssignment> carbon, const MatchOptions& options = {});

}  // namespace arise::hmbc
