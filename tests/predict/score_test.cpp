// predict::score_carbons (the engine-2 plan, P2). Tables are trained on arbitrary numbers:
// each carbon of a molecule gets 10 ppm times its symmetry class plus 10, so every group has
// a distinct, known prediction. These test the bookkeeping (pairing, costs, overlaps,
// unexplained peaks, DEPT gates); how well the score ranks real candidates is measured by
// CarbonFitReference.DISABLED_PubChemRanksWithPredictedShifts.

#include "arise/predict/score.hpp"

#include "arise/chem/molecule.hpp"
#include "arise/chem/perception.hpp"
#include "test_molecules.hpp"

#include <gtest/gtest.h>

#include <algorithm>
#include <cstddef>
#include <optional>
#include <set>
#include <string_view>
#include <vector>

namespace {

using arise::chem::Element;
using arise::chem::Molecule;
using arise::core::Ppm;
using arise::nmr1d::CarbonAssignment;
using arise::nmr1d::CarbonType;
using arise::nmr1d::CarbonTypeSet;
using arise::predict::score_carbons;
using arise::predict::ScoreOptions;
using arise::predict::ShiftExample;
using arise::predict::ShiftTable;

Molecule named(std::string_view name) {
    auto molecule = arise::chem::parse_smiles(arise::test::compound_smiles(name));
    EXPECT_TRUE(molecule) << name;
    return molecule ? std::move(molecule).value() : Molecule{};
}

// The arbitrary training shift of each atom: 10 x (symmetry class + 1) for carbons.
std::vector<std::optional<Ppm>> class_shifts(const Molecule& molecule) {
    const auto classes = arise::chem::symmetry_classes(molecule);
    std::vector<std::optional<Ppm>> shifts(molecule.atoms().size());
    for (std::size_t atom = 0; atom < shifts.size(); ++atom) {
        if (molecule.atoms()[atom].element == Element::C) {
            shifts[atom] = Ppm{10.0 * static_cast<double>(classes[atom] + 1)};
        }
    }
    return shifts;
}

ShiftTable table_of(const Molecule& molecule) {
    const auto shifts = class_shifts(molecule);
    const std::vector<ShiftExample> examples = {{.molecule = &molecule, .shifts = shifts}};
    return ShiftTable::build(examples, 4);
}

// The molecule's own training shifts as peaks: one per distinct value, any type.
std::vector<CarbonAssignment> own_peaks(const Molecule& molecule) {
    std::set<double> values;
    for (const auto& shift : class_shifts(molecule)) {
        if (shift) {
            values.insert(shift->value());
        }
    }
    std::vector<CarbonAssignment> peaks;
    peaks.reserve(values.size());
    for (const double v : values) {
        peaks.push_back({.shift = Ppm{v}, .possible = CarbonTypeSet::all()});
    }
    return peaks;
}

TEST(ScoreCarbons, ATrainingMoleculeMatchesItsOwnPeaksPerfectly) {
    const auto toluene = named("Toluene");
    const auto score = score_carbons(toluene, own_peaks(toluene), table_of(toluene));
    ASSERT_TRUE(score) << score.error().message;
    EXPECT_DOUBLE_EQ(score.value().score, 0.0);
    EXPECT_EQ(score.value().unexplained, 0);
    EXPECT_EQ(score.value().overlaps, 0);
    const auto& groups = score.value().groups;
    EXPECT_EQ(groups.size(), 5U);  // toluene's five carbon environments
    EXPECT_TRUE(std::all_of(groups.begin(), groups.end(),
                            [](const auto& g) { return g.radius == 4 && !g.overlap; }));
}

TEST(ScoreCarbons, ErrorIsDividedByTheExpectedErrorAndCapped) {
    const auto toluene = named("Toluene");
    auto peaks = own_peaks(toluene);
    peaks[0].shift = peaks[0].shift + Ppm{1.0};  // 1 ppm off
    ScoreOptions options;
    options.expected_error = {Ppm{2.0}};  // every radius: 2 ppm
    const auto score = score_carbons(toluene, peaks, table_of(toluene), options);
    ASSERT_TRUE(score);
    EXPECT_DOUBLE_EQ(score.value().score, 0.5 / 5.0);  // one pair costs 1/2, five pairs
    peaks[0].shift = peaks[0].shift + Ppm{100.0};
    const auto far = score_carbons(toluene, peaks, table_of(toluene), options);
    ASSERT_TRUE(far);
    EXPECT_LE(far.value().score, options.cap * 2.0 / 5.0);  // capped, even if re-paired
}

TEST(ScoreCarbons, APeakNoGroupExplainsCostsTheCap) {
    const auto toluene = named("Toluene");
    auto peaks = own_peaks(toluene);
    peaks.push_back({.shift = Ppm{500.0}, .possible = CarbonTypeSet::all()});
    const auto score = score_carbons(toluene, peaks, table_of(toluene));
    ASSERT_TRUE(score);
    EXPECT_EQ(score.value().unexplained, 1);
    EXPECT_DOUBLE_EQ(score.value().score, ScoreOptions{}.cap / 6.0);  // six peaks, five groups
}

TEST(ScoreCarbons, AGroupWithoutItsOwnPeakSharesTheCheapestOne) {
    const auto toluene = named("Toluene");
    auto peaks = own_peaks(toluene);
    peaks.erase(peaks.begin());  // drop the lowest peak
    const auto score = score_carbons(toluene, peaks, table_of(toluene));
    ASSERT_TRUE(score);
    EXPECT_EQ(score.value().overlaps, 1);
    EXPECT_EQ(std::count_if(score.value().groups.begin(), score.value().groups.end(),
                            [](const auto& g) { return g.overlap; }),
              1);
    EXPECT_GT(score.value().score, 0.0);
}

TEST(ScoreCarbons, DeptTypesForbidPairsOfTheWrongType) {
    const auto toluene = named("Toluene");
    const auto table = table_of(toluene);
    auto peaks = own_peaks(toluene);
    const auto plain = score_carbons(toluene, peaks, table);
    for (auto& peak : peaks) {
        peak.possible = CarbonTypeSet{CarbonType::CH2};  // toluene has no CH2
    }
    const auto gated = score_carbons(toluene, peaks, table);
    ASSERT_TRUE(plain && gated);
    EXPECT_DOUBLE_EQ(gated.value().score, ScoreOptions{}.cap);
    EXPECT_LT(plain.value().score, gated.value().score);
}

TEST(ScoreCarbons, AnotherMoleculeScoresWorseThanTheTrainingOne) {
    const auto toluene = named("Toluene");
    const auto table = table_of(toluene);
    const auto peaks = own_peaks(toluene);
    const auto right = score_carbons(toluene, peaks, table);
    const auto wrong = score_carbons(named("P-Xylene"), peaks, table);
    ASSERT_TRUE(right && wrong);
    EXPECT_LT(right.value().score, wrong.value().score);
}

TEST(ScoreCarbons, CarbonsWithoutAPredictionCostOneExpectedError) {
    const auto toluene = named("Toluene");
    const auto score = score_carbons(toluene, own_peaks(toluene), ShiftTable{});
    ASSERT_TRUE(score);
    EXPECT_DOUBLE_EQ(score.value().score, ScoreOptions{}.unknown);
    for (const auto& group : score.value().groups) {
        EXPECT_FALSE(group.predicted);
        EXPECT_EQ(group.radius, -1);
    }
}

// Given the classes the carbon fit already computed, scoring gives exactly what it gives
// when it computes them itself (ADR 0004's 0.3 s budget: nmr_equivalence once per candidate).
// The carbon fit's classes and the shared chem::Perception (worked out once for the fit
// and the scoring) give the same score as computing both afresh.
TEST(ScoreCarbons, PrecomputedClassesAndPerceptionGiveTheSameScore) {
    const auto toluene = named("Toluene");
    const auto table = table_of(toluene);
    for (const auto* name : {"Toluene", "P-Xylene", "Benzene", "Acetophenone", "Linalool"}) {
        const auto m = named(name);
        const arise::chem::Perception perception{m};
        for (const auto& peaks : {own_peaks(toluene), own_peaks(m)}) {
            const auto computed = score_carbons(m, peaks, table);
            const auto given =
                score_carbons(m, perception, arise::chem::nmr_equivalence(m).most, peaks, table);
            ASSERT_TRUE(computed && given) << name;
            EXPECT_EQ(given.value(), computed.value()) << name;
        }
    }
}

// Given the predictions already made (the pipeline makes them once per candidate and shares
// them with the HSQC score), scoring gives exactly what it gives when it predicts itself.
TEST(ScoreCarbons, GivenPredictionsGiveTheSameScore) {
    const auto toluene = named("Toluene");
    const auto table = table_of(toluene);
    for (const auto* name : {"Toluene", "P-Xylene", "Benzene", "Acetophenone", "Linalool"}) {
        const auto m = named(name);
        const arise::chem::Perception perception{m};
        const auto classes = arise::chem::nmr_equivalence(m, perception).most;
        const auto predictions = arise::predict::predict_carbon_shifts(m, perception, table);
        for (const auto& peaks : {own_peaks(toluene), own_peaks(m)}) {
            const auto computed = score_carbons(m, peaks, table);
            const auto given = score_carbons(m, classes, predictions, peaks);
            ASSERT_TRUE(computed && given) << name;
            EXPECT_EQ(given.value(), computed.value()) << name;
        }
    }
}

TEST(ScoreCarbons, GivenPredictionsMustHaveOnePerAtom) {
    const auto toluene = named("Toluene");
    const arise::chem::Perception perception{toluene};
    const auto classes = arise::chem::nmr_equivalence(toluene, perception).most;
    auto predictions =
        arise::predict::predict_carbon_shifts(toluene, perception, table_of(toluene));
    predictions.pop_back();
    const auto scored = score_carbons(toluene, classes, predictions, own_peaks(toluene));
    ASSERT_FALSE(scored);
    EXPECT_EQ(scored.error().code, arise::core::ErrorCode::InvalidArgument);
    // The classes are checked as before.
    auto short_classes = classes;
    short_classes.pop_back();
    const auto full = arise::predict::predict_carbon_shifts(toluene, perception, table_of(toluene));
    EXPECT_FALSE(score_carbons(toluene, short_classes, full, own_peaks(toluene)));
}

TEST(ScoreCarbons, PrecomputedClassesMustHaveOneClassPerAtom) {
    const auto toluene = named("Toluene");
    auto classes = arise::chem::nmr_equivalence(toluene).most;
    classes.pop_back();
    const arise::chem::Perception perception{toluene};
    const auto scored =
        score_carbons(toluene, perception, classes, own_peaks(toluene), table_of(toluene));
    ASSERT_FALSE(scored);
    EXPECT_EQ(scored.error().code, arise::core::ErrorCode::InvalidArgument);
}

// A perception made from a molecule of another size is worked out afresh.
TEST(ScoreCarbons, APerceptionOfAnotherMoleculeIsWorkedOutAfresh) {
    const auto toluene = named("Toluene");
    const auto acetophenone = named("Acetophenone");
    const arise::chem::Perception of_toluene{toluene};
    const auto table = table_of(toluene);
    const auto peaks = own_peaks(acetophenone);
    const auto computed = score_carbons(acetophenone, peaks, table);
    const auto given = score_carbons(acetophenone, of_toluene,
                                     arise::chem::nmr_equivalence(acetophenone).most, peaks, table);
    ASSERT_TRUE(computed && given);
    EXPECT_EQ(given.value(), computed.value());
}

TEST(ScoreCarbons, RejectsBadInput) {
    const auto toluene = named("Toluene");
    const auto table = table_of(toluene);
    EXPECT_FALSE(score_carbons(toluene, {}, table));
    const auto peaks = own_peaks(toluene);
    ScoreOptions no_errors;
    no_errors.expected_error.clear();
    EXPECT_FALSE(score_carbons(toluene, peaks, table, no_errors));
    ScoreOptions zero_error;
    zero_error.expected_error = {Ppm{0.0}};
    EXPECT_FALSE(score_carbons(toluene, peaks, table, zero_error));
    ScoreOptions zero_cap;
    zero_cap.cap = 0.0;
    EXPECT_FALSE(score_carbons(toluene, peaks, table, zero_cap));
    ScoreOptions zero_unknown;
    zero_unknown.unknown = 0.0;
    EXPECT_FALSE(score_carbons(toluene, peaks, table, zero_unknown));
}

}  // namespace
