// predict::score_hsqc (P4 part B, docs/methods/p4_hsqc.md). As in score_test.cpp, the tables
// are trained on arbitrary numbers: each carbon of a molecule gets 10 ppm times (its symmetry
// class + 1) as its 13C value, and each carbon with hydrogens 1 ppm times (class + 1) as its
// 1H value, so every group has a distinct, known predicted cross peak. These test the
// bookkeeping (costs on both axes, pairing, CH2 second slots, overlaps, unexplained cross
// peaks, the 13C offset); how well the score ranks real candidates is part C's measurement.

#include "arise/predict/hsqc_score.hpp"

#include "arise/chem/molecule.hpp"
#include "arise/chem/perception.hpp"
#include "test_molecules.hpp"

#include <gtest/gtest.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <map>
#include <optional>
#include <span>
#include <string_view>
#include <vector>

namespace {

using arise::chem::Element;
using arise::chem::Molecule;
using arise::core::Ppm;
using arise::io::CorrelationPeak;
using arise::predict::HsqcScoreOptions;
using arise::predict::score_hsqc;
using arise::predict::ShiftExample;
using arise::predict::ShiftTable;

Molecule named(std::string_view name) {
    auto molecule = arise::chem::parse_smiles(arise::test::compound_smiles(name));
    EXPECT_TRUE(molecule) << name;
    return molecule ? std::move(molecule).value() : Molecule{};
}

// The arbitrary training values: per carbon, `step` x (symmetry class + 1); for the 1H
// table (`hydrogens_only`), only carbons with hydrogens get one.
std::vector<std::optional<Ppm>> class_values(const Molecule& molecule, double step,
                                             bool hydrogens_only) {
    const auto classes = arise::chem::symmetry_classes(molecule);
    std::vector<std::optional<Ppm>> values(molecule.atoms().size());
    for (std::size_t atom = 0; atom < values.size(); ++atom) {
        if (molecule.atoms()[atom].element == Element::C &&
            (!hydrogens_only || molecule.hydrogen_count(atom) > 0)) {
            values[atom] = Ppm{step * static_cast<double>(classes[atom] + 1)};
        }
    }
    return values;
}

ShiftTable table_of(const Molecule& molecule, double step, bool hydrogens_only) {
    const auto values = class_values(molecule, step, hydrogens_only);
    const std::vector<ShiftExample> examples = {{.molecule = &molecule, .shifts = values}};
    return ShiftTable::build(examples, 4);
}

ShiftTable carbon_table(const Molecule& molecule) {
    return table_of(molecule, 10.0, false);
}

ShiftTable proton_table(const Molecule& molecule) {
    return table_of(molecule, 1.0, true);
}

// The molecule's own predicted cross peaks: one per symmetry class of carbons with
// hydrogens, in class order.
std::vector<CorrelationPeak> own_peaks(const Molecule& molecule) {
    const auto classes = arise::chem::symmetry_classes(molecule);
    std::map<std::size_t, CorrelationPeak> by_class;
    for (std::size_t atom = 0; atom < molecule.atoms().size(); ++atom) {
        if (molecule.atoms()[atom].element == Element::C && molecule.hydrogen_count(atom) > 0) {
            const auto k = static_cast<double>(classes[atom] + 1);
            by_class[classes[atom]] = {.proton = Ppm{k}, .carbon = Ppm{10.0 * k}, .intensity = {}};
        }
    }
    std::vector<CorrelationPeak> peaks;
    peaks.reserve(by_class.size());
    for (const auto& [_, peak] : by_class) {
        peaks.push_back(peak);
    }
    return peaks;
}

arise::core::Result<arise::predict::HsqcScore> score(const Molecule& molecule,
                                                     const std::vector<CorrelationPeak>& peaks,
                                                     const Molecule& trained,
                                                     const HsqcScoreOptions& options = {}) {
    return score_hsqc(molecule, peaks, carbon_table(trained), proton_table(trained), options);
}

// Every slot is a first slot on its own cross peak, matched at the widest radius on both
// axes and predicting that cross peak exactly.
void expect_exact_own_slots(const arise::predict::HsqcScore& result,
                            const std::vector<CorrelationPeak>& peaks) {
    for (const auto& slot : result.slots) {
        auto expected = slot;
        expected.carbon = peaks[slot.peak].carbon;
        expected.proton = peaks[slot.peak].proton;
        expected.carbon_radius = 4;
        expected.proton_radius = 4;
        expected.second = false;
        expected.cost = 0.0;
        expected.overlap = false;
        EXPECT_EQ(slot, expected) << "slot on cross peak " << slot.peak;
    }
}

TEST(ScoreHsqc, ATrainingMoleculeMatchesItsOwnCrossPeaksPerfectly) {
    const auto toluene = named("Toluene");
    const auto peaks = own_peaks(toluene);
    ASSERT_EQ(peaks.size(), 4U);  // methyl, ortho, meta, para: the ring carbon has no H
    const auto result = score(toluene, peaks, toluene);
    ASSERT_TRUE(result) << result.error().message;
    EXPECT_DOUBLE_EQ(result.value().score, 0.0);
    EXPECT_EQ(result.value().unexplained, 0);
    EXPECT_EQ(result.value().overlaps, 0);
    ASSERT_EQ(result.value().slots.size(), 4U);
    expect_exact_own_slots(result.value(), peaks);
}

TEST(ScoreHsqc, APairCostsTheLengthOfItsTwoRelativeErrors) {
    const auto toluene = named("Toluene");
    auto peaks = own_peaks(toluene);
    peaks[0].carbon = peaks[0].carbon + Ppm{1.0};  // z13C = 1 / 2
    peaks[0].proton = peaks[0].proton + Ppm{0.3};  // z1H = 0.3 / 0.4
    HsqcScoreOptions options;
    options.carbon_expected_error = {Ppm{2.0}};
    options.proton_expected_error = {Ppm{0.4}};
    const auto result = score(toluene, peaks, toluene, options);
    ASSERT_TRUE(result);
    EXPECT_NEAR(result.value().score, std::sqrt((0.5 * 0.5) + (0.75 * 0.75)) / 4.0, 1e-12);
}

TEST(ScoreHsqc, APairsCostIsCapped) {
    const auto toluene = named("Toluene");
    auto peaks = own_peaks(toluene);
    peaks[0].carbon = peaks[0].carbon + Ppm{150.0};
    const auto result = score(toluene, peaks, toluene);
    ASSERT_TRUE(result);
    EXPECT_LE(result.value().score, (HsqcScoreOptions{}.cap / 4.0) + 1e-12);
    EXPECT_GT(result.value().score, 0.0);
}

TEST(ScoreHsqc, ACrossPeakNoSlotExplainsCostsTheCap) {
    const auto toluene = named("Toluene");
    auto peaks = own_peaks(toluene);
    peaks.push_back({.proton = Ppm{9.0}, .carbon = Ppm{200.0}, .intensity = {}});
    const auto result = score(toluene, peaks, toluene);
    ASSERT_TRUE(result);
    EXPECT_EQ(result.value().unexplained, 1);
    EXPECT_DOUBLE_EQ(result.value().score, HsqcScoreOptions{}.cap / 5.0);  // five cross peaks
}

TEST(ScoreHsqc, AGroupWithoutItsOwnCrossPeakSharesTheCheapestOne) {
    const auto toluene = named("Toluene");
    auto peaks = own_peaks(toluene);
    peaks.erase(peaks.begin());
    const auto result = score(toluene, peaks, toluene);
    ASSERT_TRUE(result);
    EXPECT_EQ(result.value().overlaps, 1);
    EXPECT_EQ(result.value().unexplained, 0);
    EXPECT_EQ(std::count_if(result.value().slots.begin(), result.value().slots.end(),
                            [](const auto& s) { return s.overlap; }),
              1);
    EXPECT_GT(result.value().score, 0.0);
}

TEST(ScoreHsqc, ACh2GroupMayExplainASecondCrossPeak) {
    // 1,4-dioxane: one group of four equivalent CH2 carbons. A second cross peak beside its
    // own (two hydrogens of a CH2 at different shifts) is explained by the second slot.
    const auto dioxane = named("1,4-Dioxane");
    auto peaks = own_peaks(dioxane);
    ASSERT_EQ(peaks.size(), 1U);
    const auto alone = score(dioxane, peaks, dioxane);
    ASSERT_TRUE(alone);
    EXPECT_DOUBLE_EQ(alone.value().score, 0.0);  // an empty second slot costs nothing
    EXPECT_EQ(alone.value().slots.size(), 1U);
    peaks.push_back({
        .proton = peaks[0].proton + Ppm{0.05},
        .carbon = peaks[0].carbon,
        .intensity = {},
    });
    const auto both = score(dioxane, peaks, dioxane);
    ASSERT_TRUE(both);
    EXPECT_EQ(both.value().unexplained, 0);
    ASSERT_EQ(both.value().slots.size(), 2U);
    EXPECT_FALSE(both.value().slots[0].second);
    EXPECT_TRUE(both.value().slots[1].second);
    EXPECT_NE(both.value().slots[0].peak, both.value().slots[1].peak);
}

TEST(ScoreHsqc, OnlyACh2GroupHasASecondSlot) {
    // The same extra cross peak beside toluene's methyl (CH3) cross peak is unexplained.
    const auto toluene = named("Toluene");
    auto peaks = own_peaks(toluene);
    peaks.push_back({
        .proton = peaks[0].proton + Ppm{0.05},
        .carbon = peaks[0].carbon,
        .intensity = {},
    });
    const auto extra = score(toluene, peaks, toluene);
    ASSERT_TRUE(extra);
    EXPECT_EQ(extra.value().unexplained, 1);
}

TEST(ScoreHsqc, AnEmptySecondSlotNeverTakesAnotherGroupsCrossPeak) {
    // 4-methyl-2-pentanol has a CH2 group beside CH and CH3 groups. With large expected
    // errors every pair is cheap, so only the empty second slot's cost of 0 keeps the CH2's
    // second slot from taking a neighbour's cross peak and pushing that group onto an
    // overlap. (Its two isopropyl methyls are one symmetry class, so one cross peak here,
    // but two groups under nmr_equivalence's `most`: one of them overlaps, at no cost.)
    const auto alcohol = named("4-Methyl-2-Pentanol");
    const auto peaks = own_peaks(alcohol);
    HsqcScoreOptions options;
    options.carbon_expected_error = {Ppm{1000.0}};
    options.proton_expected_error = {Ppm{100.0}};
    const auto result = score(alcohol, peaks, alcohol, options);
    ASSERT_TRUE(result);
    EXPECT_DOUBLE_EQ(result.value().score, 0.0);
    ASSERT_GE(result.value().slots.size(), peaks.size());
    EXPECT_EQ(static_cast<std::size_t>(result.value().overlaps),
              result.value().slots.size() - peaks.size());
    EXPECT_EQ(std::count_if(result.value().slots.begin(), result.value().slots.end(),
                            [](const auto& slot) { return slot.second; }),
              0);
}

TEST(ScoreHsqc, AnAxisWithoutAPredictionCountsOneExpectedError) {
    const auto toluene = named("Toluene");
    const auto peaks = own_peaks(toluene);
    const auto neither = score_hsqc(toluene, peaks, ShiftTable{}, ShiftTable{});
    ASSERT_TRUE(neither);
    EXPECT_NEAR(neither.value().score, std::sqrt(2.0), 1e-12);
    const auto carbon_only = score_hsqc(toluene, peaks, carbon_table(toluene), ShiftTable{});
    ASSERT_TRUE(carbon_only);
    EXPECT_NEAR(carbon_only.value().score, 1.0, 1e-12);
    EXPECT_EQ(std::count_if(carbon_only.value().slots.begin(), carbon_only.value().slots.end(),
                            [](const auto& slot) {
                                return slot.proton.has_value() || slot.proton_radius != -1;
                            }),
              0);
}

TEST(ScoreHsqc, AnotherMoleculeScoresWorseThanTheTrainingOne) {
    const auto toluene = named("Toluene");
    const auto peaks = own_peaks(toluene);
    const auto right = score(toluene, peaks, toluene);
    const auto wrong = score(named("P-Xylene"), peaks, toluene);
    ASSERT_TRUE(right && wrong);
    EXPECT_LT(right.value().score, wrong.value().score);
}

TEST(ScoreHsqc, TheCarbonOffsetVariantRemovesAConstantShift) {
    const auto toluene = named("Toluene");
    auto peaks = own_peaks(toluene);
    for (auto& peak : peaks) {
        peak.carbon = peak.carbon + Ppm{0.8};
    }
    const auto plain = score(toluene, peaks, toluene);
    HsqcScoreOptions options;
    options.fit_carbon_offset = true;
    const auto fitted = score(toluene, peaks, toluene, options);
    ASSERT_TRUE(plain && fitted);
    EXPECT_GT(plain.value().score, 0.0);
    EXPECT_DOUBLE_EQ(plain.value().carbon_offset.value(), 0.0);
    EXPECT_NEAR(fitted.value().carbon_offset.value(), 0.8, 1e-9);
    EXPECT_NEAR(fitted.value().score, 0.0, 1e-9);
}

TEST(ScoreHsqc, PrecomputedClassesAndPerceptionGiveTheSameScore) {
    const auto toluene = named("Toluene");
    const auto peaks = own_peaks(toluene);
    const arise::chem::Perception perception{toluene};
    const auto classes = arise::chem::nmr_equivalence(toluene, perception).most;
    const auto shared = score_hsqc(toluene, perception, classes, peaks, carbon_table(toluene),
                                   proton_table(toluene));
    const auto fresh = score(toluene, peaks, toluene);
    ASSERT_TRUE(shared && fresh);
    EXPECT_EQ(shared.value(), fresh.value());
    const std::vector<std::size_t> short_classes(toluene.atoms().size() - 1, 0);
    EXPECT_FALSE(score_hsqc(toluene, perception, short_classes, peaks, carbon_table(toluene),
                            proton_table(toluene)));
}

// Expects score_hsqc given `m`'s 13C and 1H predictions to give exactly the score it gives when
// it predicts them itself.
void expect_given_equals_computed(const arise::chem::Molecule& m, const char* name,
                                  const arise::predict::ShiftTable& carbons,
                                  const arise::predict::ShiftTable& protons,
                                  const std::vector<arise::io::CorrelationPeak>& peaks,
                                  const HsqcScoreOptions& options) {
    const arise::chem::Perception perception{m};
    const auto classes = arise::chem::nmr_equivalence(m, perception).most;
    const auto carbon = arise::predict::predict_carbon_shifts(m, perception, carbons);
    const auto proton = arise::predict::predict_carbon_shifts(m, perception, protons);
    const auto computed = score_hsqc(m, peaks, carbons, protons, options);
    const auto given = score_hsqc(m, classes, carbon, proton, peaks, options);
    ASSERT_TRUE(computed && given) << name;
    EXPECT_EQ(given.value(), computed.value()) << name;
}

// Given the 13C and 1H predictions already made (the 13C ones shared with the 13C score),
// the HSQC score is exactly the one it gives when it predicts itself, with or without the
// fitted 13C offset.
TEST(ScoreHsqc, GivenPredictionsGiveTheSameScore) {
    const auto toluene = named("Toluene");
    const auto carbons = carbon_table(toluene);
    const auto protons = proton_table(toluene);
    const HsqcScoreOptions plain;
    HsqcScoreOptions fitted;
    fitted.fit_carbon_offset = true;
    const std::array options{plain, fitted};
    for (const auto* name : {"Toluene", "P-Xylene", "Acetophenone", "Linalool"}) {
        const auto m = named(name);
        for (const auto& option : options) {
            expect_given_equals_computed(m, name, carbons, protons, own_peaks(toluene), option);
            expect_given_equals_computed(m, name, carbons, protons, own_peaks(m), option);
        }
    }
}

TEST(ScoreHsqc, GivenPredictionsMustHaveOnePerAtom) {
    const auto toluene = named("Toluene");
    const arise::chem::Perception perception{toluene};
    const auto classes = arise::chem::nmr_equivalence(toluene, perception).most;
    const auto carbon =
        arise::predict::predict_carbon_shifts(toluene, perception, carbon_table(toluene));
    const auto proton =
        arise::predict::predict_carbon_shifts(toluene, perception, proton_table(toluene));
    const auto peaks = own_peaks(toluene);
    const auto shorter = [](const auto& v) { return std::span{v}.first(v.size() - 1); };
    for (const auto& result : {
             score_hsqc(toluene, classes, shorter(carbon), proton, peaks),
             score_hsqc(toluene, classes, carbon, shorter(proton), peaks),
             score_hsqc(toluene, shorter(classes), carbon, proton, peaks),
         }) {
        ASSERT_FALSE(result);
        EXPECT_EQ(result.error().code, arise::core::ErrorCode::InvalidArgument);
    }
    EXPECT_FALSE(score_hsqc(toluene, classes, carbon, proton, {}));
}

TEST(ScoreHsqc, RejectsBadInput) {
    const auto toluene = named("Toluene");
    const auto peaks = own_peaks(toluene);
    const auto carbons = carbon_table(toluene);
    const auto protons = proton_table(toluene);
    const auto rejects = [&](const std::vector<CorrelationPeak>& p, const HsqcScoreOptions& o) {
        const auto result = score_hsqc(toluene, p, carbons, protons, o);
        return !result && result.error().code == arise::core::ErrorCode::InvalidArgument;
    };
    EXPECT_TRUE(rejects({}, {}));
    HsqcScoreOptions options;
    options.proton_expected_error = {};
    EXPECT_TRUE(rejects(peaks, options));
    options = {};
    options.carbon_expected_error = {Ppm{0.0}};
    EXPECT_TRUE(rejects(peaks, options));
    options = {};
    options.cap = 0.0;
    EXPECT_TRUE(rejects(peaks, options));
    options = {};
    options.unknown = -1.0;
    EXPECT_TRUE(rejects(peaks, options));
}

}  // namespace
