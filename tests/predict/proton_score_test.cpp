// predict::score_protons (docs/methods/p1h_scoring.md). As in hsqc_score_test.cpp, the 1H table
// is trained on arbitrary numbers: each carbon with hydrogens gets 1 ppm times (its symmetry
// class + 1), so every group has a distinct, known predicted peak. These test the bookkeeping
// (pairing, overlaps, unknown and unexplained peaks, the integral term, the offset); how well the
// score ranks real candidates is the method's ranking measurement.

#include "arise/predict/proton_score.hpp"

#include "arise/chem/molecule.hpp"
#include "arise/chem/perception.hpp"
#include "test_molecules.hpp"

#include <gtest/gtest.h>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <map>
#include <optional>
#include <string_view>
#include <vector>

namespace {

using arise::chem::Element;
using arise::chem::Molecule;
using arise::core::Ppm;
using arise::io::ObservedPeak;
using arise::predict::ProtonScore;
using arise::predict::ProtonScoreOptions;
using arise::predict::score_protons;
using arise::predict::ShiftExample;
using arise::predict::ShiftTable;

Molecule named(std::string_view name) {
    auto molecule = arise::chem::parse_smiles(arise::test::compound_smiles(name));
    EXPECT_TRUE(molecule) << name;
    return molecule ? std::move(molecule).value() : Molecule{};
}

bool carries_hydrogen(const Molecule& molecule, std::size_t atom) {
    return molecule.atoms()[atom].element == Element::C && molecule.hydrogen_count(atom) > 0;
}

// The 1H table: per carbon with hydrogens, 1 ppm x (symmetry class + 1).
ShiftTable table_of(const Molecule& molecule) {
    const auto classes = arise::chem::symmetry_classes(molecule);
    std::vector<std::optional<Ppm>> values(molecule.atoms().size());
    for (std::size_t atom = 0; atom < values.size(); ++atom) {
        if (carries_hydrogen(molecule, atom)) {
            values[atom] = Ppm{static_cast<double>(classes[atom] + 1)};
        }
    }
    const std::vector<ShiftExample> examples = {{.molecule = &molecule, .shifts = values}};
    return ShiftTable::build(examples, 4);
}

// The molecule's own peaks: one per symmetry class of carbons with hydrogens, in class order,
// with the class's hydrogens as the integral.
std::vector<ObservedPeak> own_peaks(const Molecule& molecule) {
    const auto classes = arise::chem::symmetry_classes(molecule);
    std::map<std::size_t, ObservedPeak> by_class;
    for (std::size_t atom = 0; atom < molecule.atoms().size(); ++atom) {
        if (carries_hydrogen(molecule, atom)) {
            auto& peak = by_class[classes[atom]];
            peak.shift = Ppm{static_cast<double>(classes[atom] + 1)};
            peak.integral = peak.integral.value_or(0.0) + molecule.hydrogen_count(atom);
        }
    }
    std::vector<ObservedPeak> peaks;
    peaks.reserve(by_class.size());
    for (const auto& [_, peak] : by_class) {
        peaks.push_back(peak);
    }
    return peaks;
}

arise::core::Result<ProtonScore> score(const Molecule& molecule,
                                       const std::vector<ObservedPeak>& peaks,
                                       const Molecule& trained,
                                       const ProtonScoreOptions& options = {}) {
    return score_protons(molecule, peaks, table_of(trained), options);
}

ProtonScoreOptions with_integrals() {
    ProtonScoreOptions options;
    options.use_integrals = true;
    return options;
}

int total_hydrogens(const ProtonScore& result) {
    int total = 0;
    for (const auto& group : result.groups) {
        total += group.hydrogens;
    }
    return total;
}

// A score of a molecule against its own peaks: nothing to pay, and every group on its own
// peak, predicted at the widest radius, with the peak's integral as its hydrogens.
void expect_perfect(const ProtonScore& result, const std::vector<ObservedPeak>& peaks) {
    EXPECT_DOUBLE_EQ(result.score, 0.0);
    EXPECT_EQ(result.unexplained + result.unknown + result.overlaps, 0);
    EXPECT_DOUBLE_EQ(result.integral_mismatch, 0.0);
    for (const auto& group : result.groups) {
        auto expected = group;
        expected.predicted = peaks[group.peak].shift;
        expected.radius = 4;
        expected.hydrogens = static_cast<int>(peaks[group.peak].integral.value_or(-1.0));
        expected.cost = 0.0;
        expected.overlap = false;
        EXPECT_EQ(group, expected) << "group on peak " << group.peak;
    }
}

TEST(ScoreProtons, ATrainingMoleculeMatchesItsOwnPeaksPerfectly) {
    const auto toluene = named("Toluene");
    const auto peaks = own_peaks(toluene);
    ASSERT_EQ(peaks.size(), 4U);  // methyl, ortho, meta, para
    const auto plain = score(toluene, peaks, toluene);
    ASSERT_TRUE(plain) << plain.error().message;
    ASSERT_EQ(plain.value().groups.size(), 4U);
    expect_perfect(plain.value(), peaks);
    const auto integrals = score(toluene, peaks, toluene, with_integrals());
    ASSERT_TRUE(integrals) << integrals.error().message;
    ASSERT_EQ(integrals.value().groups.size(), 4U);
    expect_perfect(integrals.value(), peaks);
}

TEST(ScoreProtons, TheGroupsCarryEveryHydrogenOnCarbon) {
    for (const auto* name : {"Toluene", "Phenol", "4-Methyl-2-Pentanol", "Ethyl Acetate"}) {
        const auto molecule = named(name);
        int on_carbon = 0;
        for (std::size_t atom = 0; atom < molecule.atoms().size(); ++atom) {
            on_carbon +=
                molecule.atoms()[atom].element == Element::C ? molecule.hydrogen_count(atom) : 0;
        }
        const auto result = score(molecule, own_peaks(molecule), molecule);
        ASSERT_TRUE(result) << name;
        EXPECT_EQ(total_hydrogens(result.value()), on_carbon) << name;
    }
}

TEST(ScoreProtons, APairCostsItsRelativeError) {
    const auto toluene = named("Toluene");
    auto peaks = own_peaks(toluene);
    peaks[0].shift = peaks[0].shift + Ppm{0.3};
    ProtonScoreOptions options;
    options.expected_error = {Ppm{0.4}};
    const auto result = score(toluene, peaks, toluene, options);
    ASSERT_TRUE(result);
    EXPECT_NEAR(result.value().score, 0.75 / 4.0, 1e-12);
}

TEST(ScoreProtons, APairsCostIsCapped) {
    const auto toluene = named("Toluene");
    auto peaks = own_peaks(toluene);
    peaks[0].shift = peaks[0].shift + Ppm{20.0};
    const auto result = score(toluene, peaks, toluene);
    ASSERT_TRUE(result);
    EXPECT_GT(result.value().score, 0.0);
    EXPECT_LE(result.value().score, (ProtonScoreOptions{}.cap / 4.0) + 1e-12);
}

TEST(ScoreProtons, AGroupWithoutItsOwnPeakSharesTheCheapestOne) {
    const auto toluene = named("Toluene");
    auto peaks = own_peaks(toluene);
    peaks.erase(peaks.begin());
    const auto result = score(toluene, peaks, toluene);
    ASSERT_TRUE(result);
    EXPECT_EQ(result.value().overlaps, 1);
    EXPECT_EQ(result.value().unexplained, 0);
    EXPECT_EQ(std::count_if(result.value().groups.begin(), result.value().groups.end(),
                            [](const auto& g) { return g.overlap; }),
              1);
    EXPECT_GT(result.value().score, 0.0);
}

TEST(ScoreProtons, ALeftoverPeakIsUnexplainedWithoutHydrogensOnHeteroatoms) {
    const auto toluene = named("Toluene");
    auto peaks = own_peaks(toluene);
    peaks.push_back({.shift = Ppm{11.0}, .integral = 1.0});
    const auto result = score(toluene, peaks, toluene);
    ASSERT_TRUE(result);
    EXPECT_EQ(result.value().unexplained, 1);
    EXPECT_EQ(result.value().unknown, 0);
    EXPECT_DOUBLE_EQ(result.value().score, ProtonScoreOptions{}.cap / 5.0);  // five peaks
}

TEST(ScoreProtons, ALeftoverPeakIsUnknownWhenTheCandidateHasAnOh) {
    // Phenol's OH is not predicted by the 1H table; a leftover peak may be it, so it is not
    // counted, and the score's divisor leaves it out.
    const auto phenol = named("Phenol");
    auto peaks = own_peaks(phenol);
    const auto groups = peaks.size();
    peaks.push_back({.shift = Ppm{11.0}, .integral = 1.0});
    const auto result = score(phenol, peaks, phenol, with_integrals());
    ASSERT_TRUE(result);
    EXPECT_EQ(result.value().unknown, 1);
    EXPECT_EQ(result.value().unexplained, 0);
    EXPECT_DOUBLE_EQ(result.value().score, 0.0);
    EXPECT_EQ(result.value().groups.size(), groups);
}

TEST(ScoreProtons, LeftoverPeaksBeyondTheHeteroatomHydrogensAreUnexplained) {
    const auto phenol = named("Phenol");  // one H on oxygen
    auto two_hydrogens = own_peaks(phenol);
    two_hydrogens.push_back({.shift = Ppm{11.0}, .integral = 2.0});
    const auto big = score(phenol, two_hydrogens, phenol);
    ASSERT_TRUE(big);
    EXPECT_EQ(big.value().unknown, 0);
    EXPECT_EQ(big.value().unexplained, 1);

    // Two leftover peaks: the one with fewer hydrogens is taken as the OH first.
    auto two_peaks = own_peaks(phenol);
    const auto groups = two_peaks.size();
    two_peaks.push_back({.shift = Ppm{11.0}, .integral = 3.0});
    two_peaks.push_back({.shift = Ppm{12.0}, .integral = 1.0});
    const auto both = score(phenol, two_peaks, phenol);
    ASSERT_TRUE(both);
    EXPECT_EQ(both.value().unknown, 1);
    EXPECT_EQ(both.value().unexplained, 1);
    EXPECT_DOUBLE_EQ(both.value().score,
                     ProtonScoreOptions{}.cap / static_cast<double>(groups + 1));
}

TEST(ScoreProtons, ALeftoverPeakWithoutAnIntegralCountsAsOneHydrogen) {
    const auto phenol = named("Phenol");
    auto peaks = own_peaks(phenol);
    peaks.push_back({.shift = Ppm{11.0}, .integral = std::nullopt});
    const auto one = score(phenol, peaks, phenol);
    ASSERT_TRUE(one);
    EXPECT_EQ(one.value().unknown, 1);
    peaks.push_back({.shift = Ppm{12.0}, .integral = std::nullopt});
    const auto two = score(phenol, peaks, phenol);
    ASSERT_TRUE(two);
    EXPECT_EQ(two.value().unknown, 1);
    EXPECT_EQ(two.value().unexplained, 1);
}

TEST(ScoreProtons, WithoutIntegralsTheIntegralsAreIgnored) {
    const auto toluene = named("Toluene");
    auto peaks = own_peaks(toluene);
    peaks[0].integral = 7.0;
    const auto result = score(toluene, peaks, toluene);
    ASSERT_TRUE(result);
    EXPECT_DOUBLE_EQ(result.value().score, 0.0);
    EXPECT_DOUBLE_EQ(result.value().integral_mismatch, 0.0);
}

TEST(ScoreProtons, WithIntegralsAMisplacedHydrogenCountCosts) {
    // Toluene's integrals 3, 2, 2, 1 in class order; the first entered as 1 instead of 3:
    // mismatch 2 of 1 + 2 + 2 + 1 = 6, costing cap x (2/6) / 2 over 4 peaks.
    const auto toluene = named("Toluene");
    auto peaks = own_peaks(toluene);
    const auto methyl =
        std::find_if(peaks.begin(), peaks.end(), [](const auto& p) { return p.integral == 3.0; });
    ASSERT_NE(methyl, peaks.end());
    methyl->integral = 1.0;
    const auto result = score(toluene, peaks, toluene, with_integrals());
    ASSERT_TRUE(result);
    EXPECT_NEAR(result.value().integral_mismatch, 2.0 / 6.0, 1e-12);
    const double cap = ProtonScoreOptions{}.cap;
    EXPECT_NEAR(result.value().score, (cap * (2.0 / 6.0) / 2.0) / 4.0, 1e-12);
}

TEST(ScoreProtons, IntegralsAreRoundedToWholeHydrogens) {
    const auto toluene = named("Toluene");
    auto peaks = own_peaks(toluene);
    for (auto& peak : peaks) {
        peak.integral = peak.integral.value_or(0.0) + 0.3;
    }
    const auto result = score(toluene, peaks, toluene, with_integrals());
    ASSERT_TRUE(result);
    EXPECT_DOUBLE_EQ(result.value().integral_mismatch, 0.0);
}

TEST(ScoreProtons, APeakWithoutAnIntegralIsLeftOutOfTheIntegralTerm) {
    const auto toluene = named("Toluene");
    auto peaks = own_peaks(toluene);
    const auto methyl =
        std::find_if(peaks.begin(), peaks.end(), [](const auto& p) { return p.integral == 3.0; });
    ASSERT_NE(methyl, peaks.end());
    methyl->integral = std::nullopt;
    const auto result = score(toluene, peaks, toluene, with_integrals());
    ASSERT_TRUE(result);
    EXPECT_DOUBLE_EQ(result.value().integral_mismatch, 0.0);
    EXPECT_DOUBLE_EQ(result.value().score, 0.0);
}

TEST(ScoreProtons, GroupsOverlappingOnOnePeakAddTheirHydrogens) {
    // Toluene without its first peak: one group overlaps another group's peak. If that
    // peak's integral holds both groups' hydrogens, the integrals agree. Large expected errors
    // keep every pair below the cap, so the overlap lands on the nearest peak instead of
    // anywhere among equally capped choices.
    const auto toluene = named("Toluene");
    const auto all = own_peaks(toluene);
    auto options = with_integrals();
    options.expected_error = {Ppm{100.0}};
    const auto alone =
        score(toluene, std::vector<ObservedPeak>(all.begin() + 1, all.end()), toluene, options);
    ASSERT_TRUE(alone);
    ASSERT_EQ(alone.value().overlaps, 1);
    const auto shared = std::find_if(alone.value().groups.begin(), alone.value().groups.end(),
                                     [](const auto& g) { return g.overlap; });
    ASSERT_NE(shared, alone.value().groups.end());
    auto peaks = std::vector<ObservedPeak>(all.begin() + 1, all.end());
    peaks[shared->peak].integral = peaks[shared->peak].integral.value_or(0.0) + shared->hydrogens;
    const auto summed = score(toluene, peaks, toluene, options);
    ASSERT_TRUE(summed);
    EXPECT_DOUBLE_EQ(summed.value().integral_mismatch, 0.0);
    EXPECT_GT(alone.value().integral_mismatch, 0.0);
}

TEST(ScoreProtons, AGroupWithoutAPredictionCostsOneExpectedError) {
    const auto toluene = named("Toluene");
    const auto result = score_protons(toluene, own_peaks(toluene), ShiftTable{});
    ASSERT_TRUE(result);
    EXPECT_NEAR(result.value().score, 1.0, 1e-12);
    for (const auto& group : result.value().groups) {
        EXPECT_FALSE(group.predicted.has_value());
        EXPECT_EQ(group.radius, -1);
    }
}

TEST(ScoreProtons, AnotherMoleculeScoresWorseThanTheTrainingOne) {
    const auto toluene = named("Toluene");
    const auto peaks = own_peaks(toluene);
    const auto right = score(toluene, peaks, toluene, with_integrals());
    const auto wrong = score(named("Ethylbenzene"), peaks, toluene, with_integrals());
    ASSERT_TRUE(right && wrong);
    EXPECT_LT(right.value().score, wrong.value().score);
}

TEST(ScoreProtons, TheOffsetVariantRemovesAConstantShift) {
    const auto toluene = named("Toluene");
    auto peaks = own_peaks(toluene);
    for (auto& peak : peaks) {
        peak.shift = peak.shift + Ppm{0.2};
    }
    const auto plain = score(toluene, peaks, toluene);
    ASSERT_TRUE(plain);
    EXPECT_GT(plain.value().score, 0.0);
    EXPECT_DOUBLE_EQ(plain.value().offset.value(), 0.0);
    ProtonScoreOptions options;
    options.fit_offset = true;
    const auto fitted = score(toluene, peaks, toluene, options);
    ASSERT_TRUE(fitted);
    EXPECT_NEAR(fitted.value().offset.value(), 0.2, 1e-12);
    EXPECT_NEAR(fitted.value().score, 0.0, 1e-12);
}

TEST(ScoreProtons, TheOverloadsAgree) {
    const auto molecule = named("4-Methyl-2-Pentanol");
    auto peaks = own_peaks(molecule);
    peaks[0].shift = peaks[0].shift + Ppm{0.1};
    const auto table = table_of(molecule);
    const auto options = with_integrals();
    const auto plain = score_protons(molecule, peaks, table, options);
    const arise::chem::Perception perception{molecule};
    const auto classes = arise::chem::nmr_equivalence(molecule, perception).most;
    const auto perceived = score_protons(molecule, perception, classes, peaks, table, options);
    const auto predictions =
        arise::predict::predict_carbon_shifts(molecule, perception, table, options.predict);
    const auto predicted = score_protons(molecule, classes, predictions, peaks, options);
    ASSERT_TRUE(plain && perceived && predicted);
    EXPECT_EQ(plain.value(), perceived.value());
    EXPECT_EQ(plain.value(), predicted.value());
}

bool invalid(const arise::core::Result<ProtonScore>& result) {
    return !result && result.error().code == arise::core::ErrorCode::InvalidArgument;
}

TEST(ScoreProtons, RejectsInvalidPeaks) {
    const auto toluene = named("Toluene");
    const auto table = table_of(toluene);
    const auto peaks = own_peaks(toluene);
    EXPECT_TRUE(invalid(score_protons(toluene, std::vector<ObservedPeak>{}, table)));
    auto bad = peaks;
    bad[0].integral = -1.0;
    EXPECT_TRUE(invalid(score_protons(toluene, bad, table)));
    bad[0].integral = std::numeric_limits<double>::infinity();
    EXPECT_TRUE(invalid(score_protons(toluene, bad, table)));
    bad = peaks;
    bad[0].shift = Ppm{std::numeric_limits<double>::quiet_NaN()};
    EXPECT_TRUE(invalid(score_protons(toluene, bad, table)));
}

TEST(ScoreProtons, RejectsInvalidOptions) {
    const auto toluene = named("Toluene");
    const auto table = table_of(toluene);
    const auto peaks = own_peaks(toluene);
    ProtonScoreOptions options;
    options.expected_error = {};
    EXPECT_TRUE(invalid(score_protons(toluene, peaks, table, options)));
    options.expected_error = {Ppm{0.0}};
    EXPECT_TRUE(invalid(score_protons(toluene, peaks, table, options)));
    options = {};
    options.cap = 0.0;
    EXPECT_TRUE(invalid(score_protons(toluene, peaks, table, options)));
    options = {};
    options.unknown = -1.0;
    EXPECT_TRUE(invalid(score_protons(toluene, peaks, table, options)));
}

TEST(ScoreProtons, RejectsClassesOrPredictionsOfTheWrongLength) {
    const auto toluene = named("Toluene");
    const auto table = table_of(toluene);
    const auto peaks = own_peaks(toluene);
    const arise::chem::Perception perception{toluene};
    const std::vector<std::size_t> short_classes(1, 0);
    EXPECT_TRUE(invalid(score_protons(toluene, perception, short_classes, peaks, table)));
    const auto classes = arise::chem::nmr_equivalence(toluene, perception).most;
    const std::vector<arise::predict::ShiftPrediction> short_predictions(1);
    EXPECT_TRUE(invalid(score_protons(toluene, classes, short_predictions, peaks)));
}

}  // namespace
