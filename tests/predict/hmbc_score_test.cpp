#include "arise/predict/hmbc_score.hpp"

#include "arise/chem/molecule.hpp"
#include "arise/chem/perception.hpp"
#include "arise/core/error.hpp"
#include "arise/hmbc/partners.hpp"
#include "arise/predict/hsqc_score.hpp"
#include "arise/predict/score.hpp"
#include "test_molecules.hpp"

#include <gtest/gtest.h>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <optional>
#include <vector>

namespace {

using arise::chem::Element;
using arise::chem::Molecule;
using arise::hmbc::CrossPeakPartners;
using arise::predict::CarbonScore;
using arise::predict::GroupPairing;
using arise::predict::HmbcScore;
using arise::predict::HmbcScoreOptions;
using arise::predict::HmbcVerdict;
using arise::predict::HsqcScore;
using arise::predict::HsqcSlot;
using arise::predict::score_hmbc;

// Scores are built by hand here: score_hmbc only reads which atoms each peak was paired
// with, so the tests choose the pairings and need no shift table. Bond counts between atoms
// come from chem::bond_distances (checked against RDKit), never counted by hand.

Molecule linalool() {
    auto result = arise::chem::parse_smiles(arise::test::compound_smiles("Linalool"));
    EXPECT_TRUE(result.ok());
    return result.ok() ? std::move(result).value() : Molecule{};
}

// The first carbon with hydrogens: the atom an HSQC slot stands for.
std::size_t carbon_with_hydrogen(const Molecule& molecule) {
    for (std::size_t atom = 0; atom < molecule.atoms().size(); ++atom) {
        if (molecule.atoms()[atom].element == Element::C && molecule.hydrogen_count(atom) > 0) {
            return atom;
        }
    }
    ADD_FAILURE() << "no carbon with hydrogens";
    return 0;
}

// The first carbon exactly `bonds` bonds from `from`.
std::size_t carbon_at(const Molecule& molecule, std::size_t from, int bonds) {
    const auto distances = arise::chem::bond_distances(molecule, from);
    EXPECT_TRUE(distances.ok());
    for (std::size_t atom = 0; distances.ok() && atom < molecule.atoms().size(); ++atom) {
        if (molecule.atoms()[atom].element == Element::C && distances.value()[atom] == bonds) {
            return atom;
        }
    }
    ADD_FAILURE() << "no carbon " << bonds << " bonds from atom " << from;
    return from;
}

GroupPairing group(std::vector<std::size_t> atoms, std::size_t peak) {
    return {
        .atoms = std::move(atoms),
        .predicted = std::nullopt,
        .radius = -1,
        .peak = peak,
        .cost = 0,
        .overlap = false,
    };
}

HsqcSlot slot(std::vector<std::size_t> atoms, std::size_t peak, bool overlap = false) {
    return {
        .atoms = std::move(atoms),
        .carbon = std::nullopt,
        .proton = std::nullopt,
        .carbon_radius = -1,
        .proton_radius = -1,
        .second = false,
        .peak = peak,
        .cost = 0,
        .overlap = overlap,
    };
}

CarbonScore carbons(std::vector<GroupPairing> groups) {
    return {.score = 0, .unexplained = 0, .overlaps = 0, .groups = std::move(groups)};
}

HsqcScore hsqc(std::vector<HsqcSlot> slots) {
    return {
        .score = 0,
        .unexplained = 0,
        .overlaps = 0,
        .carbon_offset = arise::core::Ppm{0.0},
        .slots = std::move(slots),
    };
}

CrossPeakPartners partners(std::vector<std::size_t> hsqc_peaks,
                           std::vector<std::size_t> carbon_peaks) {
    return {.hsqc = std::move(hsqc_peaks), .carbon = std::move(carbon_peaks)};
}

HmbcScore score_ok(const Molecule& molecule, const CarbonScore& carbon, const HsqcScore& hsqc_score,
                   const std::vector<CrossPeakPartners>& found,
                   const HmbcScoreOptions& options = {}) {
    auto result = score_hmbc(molecule, carbon, hsqc_score, found, options);
    EXPECT_TRUE(result.ok()) << (result.ok() ? "" : result.error().message);
    return result.ok() ? std::move(result).value() : HmbcScore{};
}

// One HMBC cross peak between the H on `proton_carbon` and the carbon `carbon`: HSQC peak 0
// is paired with the first, 13C peak 0 with the second.
HmbcScore one_peak(const Molecule& molecule, std::size_t proton_carbon, std::size_t carbon,
                   const HmbcScoreOptions& options = {}) {
    return score_ok(molecule, carbons({group({carbon}, 0)}), hsqc({slot({proton_carbon}, 0)}),
                    {partners({0}, {0})}, options);
}

// A cross peak whose carbon lies `path` steps (path + 1 bonds) from the proton's carbon.
void expect_explained(const Molecule& molecule, std::size_t h, int path) {
    const auto scored = one_peak(molecule, h, carbon_at(molecule, h, path));
    ASSERT_EQ(scored.peaks.size(), 1U);
    EXPECT_EQ(scored.peaks[0].verdict, HmbcVerdict::Explained) << path;
    EXPECT_EQ(scored.peaks[0].bonds, path + 1);
    EXPECT_EQ(scored.explained, 1);
    EXPECT_EQ(scored.score, 0.0);
}

TEST(HmbcScore, TwoAndThreeBondPeaksAreExplainedAtNoCost) {
    const auto molecule = linalool();
    const auto h = carbon_with_hydrogen(molecule);
    expect_explained(molecule, h, 1);
    expect_explained(molecule, h, 2);
}

TEST(HmbcScore, AFourBondPeakCostsLambdaTimesTheCap) {
    const auto molecule = linalool();
    const auto h = carbon_with_hydrogen(molecule);
    const auto scored =
        one_peak(molecule, h, carbon_at(molecule, h, 3), {.four_bond = 0.5, .cap = 12.0});
    ASSERT_EQ(scored.peaks.size(), 1U);
    EXPECT_EQ(scored.peaks[0].verdict, HmbcVerdict::FourBond);
    EXPECT_EQ(scored.peaks[0].bonds, 4);
    EXPECT_EQ(scored.four_bond, 1);
    EXPECT_DOUBLE_EQ(scored.score.value_or(-1), 6.0);
    EXPECT_DOUBLE_EQ(
        one_peak(molecule, h, carbon_at(molecule, h, 3), {.four_bond = 0.0, .cap = 12.0})
            .score.value_or(-1),
        0.0);
    EXPECT_DOUBLE_EQ(
        one_peak(molecule, h, carbon_at(molecule, h, 3), {.four_bond = 1.0, .cap = 12.0})
            .score.value_or(-1),
        12.0);
}

TEST(HmbcScore, OneBondAndFiveOrMoreBondsAreUnexplainedAtTheCap) {
    const auto molecule = linalool();
    const auto h = carbon_with_hydrogen(molecule);
    for (const auto carbon : {h, carbon_at(molecule, h, 4)}) {
        const auto scored = one_peak(molecule, h, carbon, {.four_bond = 0.5, .cap = 12.0});
        ASSERT_EQ(scored.peaks.size(), 1U);
        EXPECT_EQ(scored.peaks[0].verdict, HmbcVerdict::Unexplained) << carbon;
        EXPECT_EQ(scored.unexplained, 1);
        EXPECT_DOUBLE_EQ(scored.score.value_or(-1), 12.0);
    }
}

TEST(HmbcScore, UsesTheShortestPathOverEveryPartnerAtom) {
    const auto molecule = linalool();
    const auto h = carbon_with_hydrogen(molecule);
    const auto far = carbon_at(molecule, h, 5);
    const auto near = carbon_at(molecule, h, 2);
    // Two 13C peaks match the cross peak: one paired far away, one at three bonds.
    const auto scored = score_ok(molecule, carbons({group({far}, 0), group({near}, 1)}),
                                 hsqc({slot({h}, 0)}), {partners({0}, {0, 1})});
    ASSERT_EQ(scored.peaks.size(), 1U);
    EXPECT_EQ(scored.peaks[0].verdict, HmbcVerdict::Explained);
    EXPECT_EQ(scored.peaks[0].bonds, 3);
    // A group of several atoms counts by its nearest atom.
    const auto grouped = score_ok(molecule, carbons({group({far, near}, 0)}), hsqc({slot({h}, 0)}),
                                  {partners({0}, {0})});
    EXPECT_EQ(grouped.peaks[0].bonds, 3);
}

TEST(HmbcScore, APeakWithoutAPairedPartnerIsUnknownAndNotCounted) {
    const auto molecule = linalool();
    const auto h = carbon_with_hydrogen(molecule);
    const auto near = carbon_at(molecule, h, 1);
    const auto carbon = carbons({group({near}, 0)});
    const auto proton = hsqc({slot({h}, 0)});
    // No HSQC partner; no 13C partner; partners that no group or slot was paired with.
    const auto scored = score_ok(molecule, carbon, proton,
                                 {
                                     partners({}, {0}),
                                     partners({0}, {}),
                                     partners({5}, {0}),
                                     partners({0}, {7}),
                                     partners({0}, {0}),
                                 });
    ASSERT_EQ(scored.peaks.size(), 5U);
    const std::vector<arise::predict::HmbcPeakResult> unknown(
        4, {.verdict = HmbcVerdict::Unknown, .bonds = std::nullopt});
    EXPECT_TRUE(std::equal(unknown.begin(), unknown.end(), scored.peaks.begin(),
                           [](const auto& expected, const auto& actual) {
                               return expected.verdict == actual.verdict &&
                                      expected.bonds == actual.bonds;
                           }));
    EXPECT_EQ(scored.peaks[4].verdict, HmbcVerdict::Explained);
    EXPECT_EQ(scored.unknown, 4);
    EXPECT_EQ(scored.explained, 1);
    EXPECT_EQ(scored.score, 0.0);
}

TEST(HmbcScore, OnlyUnknownPeaksGiveNoScore) {
    const auto molecule = linalool();
    const auto h = carbon_with_hydrogen(molecule);
    const auto scored = score_ok(molecule, carbons({group({h}, 0)}), hsqc({slot({h}, 0)}),
                                 {partners({}, {}), partners({}, {0})});
    EXPECT_EQ(scored.unknown, 2);
    EXPECT_FALSE(scored.score.has_value());
}

TEST(HmbcScore, TheScoreIsTheMeanCostOverCountedPeaks) {
    const auto molecule = linalool();
    const auto h = carbon_with_hydrogen(molecule);
    const auto carbon = carbons({
        group({carbon_at(molecule, h, 1)}, 0),
        group({carbon_at(molecule, h, 3)}, 1),
        group({carbon_at(molecule, h, 5)}, 2),
    });
    const auto scored =
        score_ok(molecule, carbon, hsqc({slot({h}, 0)}),
                 {partners({0}, {0}), partners({0}, {1}), partners({0}, {2}), partners({}, {0})},
                 {.four_bond = 0.5, .cap = 12.0});
    EXPECT_EQ(scored.explained, 1);
    EXPECT_EQ(scored.four_bond, 1);
    EXPECT_EQ(scored.unexplained, 1);
    EXPECT_EQ(scored.unknown, 1);
    // (0 + 6 + 12) / 3 counted peaks.
    EXPECT_DOUBLE_EQ(scored.score.value_or(-1), 6.0);
}

TEST(HmbcScore, ASlotSharingItsCrossPeakCountsLikeAPairedOne) {
    const auto molecule = linalool();
    const auto h = carbon_with_hydrogen(molecule);
    const auto other = carbon_at(molecule, h, 6);
    // The cross peak's HSQC partner is held by a far slot and, as an overlap, by h's slot.
    const auto scored =
        score_ok(molecule, carbons({group({carbon_at(molecule, h, 1)}, 0)}),
                 hsqc({slot({other}, 0), slot({h}, 0, true)}), {partners({0}, {0})});
    EXPECT_EQ(scored.peaks[0].verdict, HmbcVerdict::Explained);
}

TEST(HmbcScore, DefaultsAreTheThirteenCScoresCapAndNoFourBondCost) {
    const HmbcScoreOptions options;
    EXPECT_EQ(options.cap, arise::predict::ScoreOptions{}.cap);
    EXPECT_EQ(options.four_bond, 0.0);
}

TEST(HmbcScore, RejectsInvalidOptionsAndAtomsOutsideTheMolecule) {
    const auto molecule = linalool();
    const auto h = carbon_with_hydrogen(molecule);
    const auto carbon = carbons({group({h}, 0)});
    const auto proton = hsqc({slot({h}, 0)});
    const std::vector found{partners({0}, {0})};
    for (const auto& bad : {
             HmbcScoreOptions{.four_bond = -0.1, .cap = 12.0},
             HmbcScoreOptions{.four_bond = 1.1, .cap = 12.0},
             HmbcScoreOptions{.four_bond = std::nan(""), .cap = 12.0},
             HmbcScoreOptions{.four_bond = 0.5, .cap = 0.0},
         }) {
        const auto result = score_hmbc(molecule, carbon, proton, found, bad);
        ASSERT_FALSE(result.ok());
        EXPECT_EQ(result.error().code, arise::core::ErrorCode::InvalidArgument);
    }
    const auto past = molecule.atoms().size();
    EXPECT_FALSE(score_hmbc(molecule, carbons({group({past}, 0)}), proton, found).ok());
    EXPECT_FALSE(score_hmbc(molecule, carbon, hsqc({slot({past}, 0)}), found).ok());
    EXPECT_FALSE(score_hmbc(molecule, carbon, proton, {}).ok());
}

}  // namespace
