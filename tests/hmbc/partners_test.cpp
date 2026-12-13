#include "arise/hmbc/partners.hpp"

#include "arise/core/error.hpp"
#include "arise/core/units.hpp"
#include "arise/io/correlation_csv.hpp"
#include "arise/nmr1d/dept.hpp"

#include <gtest/gtest.h>

#include <cstddef>
#include <optional>
#include <vector>

namespace {

using arise::core::Ppm;
using arise::hmbc::CrossPeakPartners;
using arise::hmbc::find_partners;
using arise::hmbc::MatchOptions;
using arise::io::CorrelationPeak;
using arise::nmr1d::CarbonAssignment;

CorrelationPeak cross(double proton, double carbon) {
    return {.proton = Ppm{proton}, .carbon = Ppm{carbon}, .intensity = std::nullopt};
}

CarbonAssignment carbon_peak(double shift) {
    return {.shift = Ppm{shift}, .possible = {}};
}

std::vector<CrossPeakPartners> partners_ok(const std::vector<CorrelationPeak>& hmbc,
                                           const std::vector<CorrelationPeak>& hsqc,
                                           const std::vector<CarbonAssignment>& carbons,
                                           const MatchOptions& options = {}) {
    auto result = find_partners(hmbc, hsqc, carbons, options);
    EXPECT_TRUE(result.ok()) << (result.ok() ? "" : result.error().message);
    return result.ok() ? std::move(result).value() : std::vector<CrossPeakPartners>{};
}

TEST(HmbcPartners, DefaultTolerancesAreThePartAMeasurement) {
    // P5 part A (docs/results.md, 2026-12-13): the 95th percentiles 0.119 ppm (1H) and
    // 0.714 ppm (13C), rounded up to the next 0.01 ppm by the method's rule. The data
    // check is HmbcReference.TolerancesAreThePartAPercentiles.
    const MatchOptions options;
    EXPECT_DOUBLE_EQ(options.proton_tolerance.value(), 0.12);
    EXPECT_DOUBLE_EQ(options.carbon_tolerance.value(), 0.72);
}

TEST(HmbcPartners, FindsEveryHsqcProtonAndCarbonPeakWithinTolerance) {
    const MatchOptions options{.proton_tolerance = Ppm{0.1}, .carbon_tolerance = Ppm{0.5}};
    const auto found =
        partners_ok({cross(2.0, 50.0)}, {cross(1.95, 30.0), cross(2.2, 50.0), cross(2.05, 80.0)},
                    {carbon_peak(49.6), carbon_peak(50.4), carbon_peak(51.0)}, options);
    ASSERT_EQ(found.size(), 1U);
    EXPECT_EQ(found[0].hsqc, (std::vector<std::size_t>{0, 2}));
    EXPECT_EQ(found[0].carbon, (std::vector<std::size_t>{0, 1}));
}

TEST(HmbcPartners, MatchesOnTheProtonAxisOfTheHsqcOnly) {
    // An HSQC cross peak at the HMBC peak's 13C shift but another 1H shift is not a partner:
    // the HMBC carbon is a different atom from the one carrying the proton.
    const auto found = partners_ok({cross(2.0, 50.0)}, {cross(3.0, 50.0)}, {carbon_peak(50.0)});
    ASSERT_EQ(found.size(), 1U);
    EXPECT_TRUE(found[0].hsqc.empty());
    EXPECT_EQ(found[0].carbon, (std::vector<std::size_t>{0}));
}

TEST(HmbcPartners, TheToleranceItselfStillMatches) {
    const MatchOptions options{.proton_tolerance = Ppm{0.25}, .carbon_tolerance = Ppm{0.5}};
    const auto found =
        partners_ok({cross(2.0, 50.0)}, {cross(2.25, 10.0)}, {carbon_peak(50.5)}, options);
    ASSERT_EQ(found.size(), 1U);
    EXPECT_EQ(found[0].hsqc, (std::vector<std::size_t>{0}));
    EXPECT_EQ(found[0].carbon, (std::vector<std::size_t>{0}));
}

TEST(HmbcPartners, GivesOneEntryPerCrossPeakInOrder) {
    const auto found =
        partners_ok({cross(1.0, 20.0), cross(7.0, 130.0), cross(4.0, 70.0)},
                    {cross(7.0, 128.0), cross(1.0, 25.0)}, {carbon_peak(130.0), carbon_peak(20.0)});
    ASSERT_EQ(found.size(), 3U);
    EXPECT_EQ(found[0].hsqc, (std::vector<std::size_t>{1}));
    EXPECT_EQ(found[0].carbon, (std::vector<std::size_t>{1}));
    EXPECT_EQ(found[1].hsqc, (std::vector<std::size_t>{0}));
    EXPECT_EQ(found[1].carbon, (std::vector<std::size_t>{0}));
    EXPECT_TRUE(found[2].hsqc.empty());
    EXPECT_TRUE(found[2].carbon.empty());
}

TEST(HmbcPartners, WithoutAnHsqcOrA13CListNoPeakHasThosePartners) {
    const auto no_hsqc = partners_ok({cross(2.0, 50.0)}, {}, {carbon_peak(50.0)});
    ASSERT_EQ(no_hsqc.size(), 1U);
    EXPECT_TRUE(no_hsqc[0].hsqc.empty());
    EXPECT_FALSE(no_hsqc[0].carbon.empty());
    const auto no_carbon = partners_ok({cross(2.0, 50.0)}, {cross(2.0, 30.0)}, {});
    ASSERT_EQ(no_carbon.size(), 1U);
    EXPECT_FALSE(no_carbon[0].hsqc.empty());
    EXPECT_TRUE(no_carbon[0].carbon.empty());
}

TEST(HmbcPartners, RejectsAnEmptyHmbcList) {
    const auto result =
        find_partners({}, std::vector{cross(2.0, 30.0)}, std::vector{carbon_peak(30.0)});
    ASSERT_FALSE(result.ok());
    EXPECT_EQ(result.error().code, arise::core::ErrorCode::InvalidArgument);
}

TEST(HmbcPartners, RejectsToleranceThatAreNotPositive) {
    const std::vector hmbc{cross(2.0, 50.0)};
    for (const double bad : {0.0, -0.1}) {
        const MatchOptions proton{.proton_tolerance = Ppm{bad}, .carbon_tolerance = Ppm{0.5}};
        const MatchOptions carbon{.proton_tolerance = Ppm{0.1}, .carbon_tolerance = Ppm{bad}};
        EXPECT_FALSE(find_partners(hmbc, {}, {}, proton).ok()) << bad;
        EXPECT_FALSE(find_partners(hmbc, {}, {}, carbon).ok()) << bad;
    }
}

}  // namespace
