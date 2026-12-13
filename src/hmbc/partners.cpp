#include "arise/hmbc/partners.hpp"

#include <cmath>
#include <string>

namespace arise::hmbc {
namespace {

core::Error invalid(const std::string& message) {
    return {.code = core::ErrorCode::InvalidArgument, .message = "HMBC partners: " + message};
}

bool within(core::Ppm a, core::Ppm b, core::Ppm tolerance) noexcept {
    return std::abs(a.value() - b.value()) <= tolerance.value();
}

}  // namespace

core::Result<std::vector<CrossPeakPartners>> find_partners(
    std::span<const io::CorrelationPeak> hmbc, std::span<const io::CorrelationPeak> hsqc,
    std::span<const nmr1d::CarbonAssignment> carbon, const MatchOptions& options) {
    if (hmbc.empty()) {
        return invalid("no HMBC cross peaks");
    }
    if (!(options.proton_tolerance.value() > 0) || !(options.carbon_tolerance.value() > 0)) {
        return invalid("tolerances must be positive");
    }
    std::vector<CrossPeakPartners> found(hmbc.size());
    for (std::size_t peak = 0; peak < hmbc.size(); ++peak) {
        for (std::size_t other = 0; other < hsqc.size(); ++other) {
            if (within(hmbc[peak].proton, hsqc[other].proton, options.proton_tolerance)) {
                found[peak].hsqc.push_back(other);
            }
        }
        for (std::size_t other = 0; other < carbon.size(); ++other) {
            if (within(hmbc[peak].carbon, carbon[other].shift, options.carbon_tolerance)) {
                found[peak].carbon.push_back(other);
            }
        }
    }
    return found;
}

}  // namespace arise::hmbc
