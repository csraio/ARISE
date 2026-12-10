// tools/table_coverage (docs/methods/coconut_coverage.md): how widely the 13C shift table
// matches each carbon of a molecule, and which surroundings it lacks. Every expected value
// here comes from ARISE's own predictor and sphere codes, or from a table built from the
// molecule itself, so no check rests on a chemistry claim. The coverage of real structure
// sets is measured by tools/table_coverage.cpp on GitHub Actions.

#include "table_coverage.hpp"

#include "arise/chem/molecule.hpp"
#include "arise/chem/perception.hpp"
#include "arise/predict/shift_table.hpp"
#include "test_molecules.hpp"

#include <gtest/gtest.h>

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <numeric>
#include <optional>
#include <set>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

namespace {

using arise::chem::Element;
using arise::chem::Molecule;
using arise::core::ErrorCode;
using arise::core::Ppm;
using arise::predict::PredictOptions;
using arise::predict::ShiftExample;
using arise::predict::ShiftTable;
using arise::tools::coverage_of;
using arise::tools::MissingTally;

constexpr int kRadius = 4;

Molecule named(std::string_view name) {
    auto molecule = arise::chem::parse_smiles(arise::test::compound_smiles(name));
    EXPECT_TRUE(molecule) << name;
    return molecule ? std::move(molecule).value() : Molecule{};
}

std::size_t carbons(const Molecule& molecule) {
    std::size_t count = 0;
    for (const auto& atom : molecule.atoms()) {
        count += atom.element == Element::C ? 1 : 0;
    }
    return count;
}

// A table trained on `molecule` alone, every carbon given the same arbitrary shift: coverage
// depends only on which surroundings the table holds, never on the values.
ShiftTable table_of(const Molecule& molecule) {
    std::vector<std::optional<Ppm>> shifts(molecule.atoms().size());
    for (std::size_t atom = 0; atom < shifts.size(); ++atom) {
        if (molecule.atoms()[atom].element == Element::C) {
            shifts[atom] = Ppm{100.0};
        }
    }
    const std::vector<ShiftExample> examples{ShiftExample{.molecule = &molecule, .shifts = shifts}};
    return ShiftTable::build(examples, kRadius);
}

std::size_t total(const std::vector<std::size_t>& counts) {
    return std::accumulate(counts.begin(), counts.end(), std::size_t{0});
}

// The distinct codes at `radius` among the carbons of `molecule`.
std::set<std::uint64_t> carbon_codes(const Molecule& molecule, int radius) {
    const auto codes = arise::chem::sphere_codes(molecule, kRadius);
    std::set<std::uint64_t> distinct;
    for (std::size_t atom = 0; atom < molecule.atoms().size(); ++atom) {
        if (molecule.atoms()[atom].element == Element::C) {
            distinct.insert(codes.code(atom, radius));
        }
    }
    return distinct;
}

// Carbons per widest matched radius (bucket 0 = no match), as the predictor matched them.
std::vector<std::size_t> predicted_buckets(
    const Molecule& molecule, const std::vector<arise::predict::ShiftPrediction>& predictions) {
    std::vector<std::size_t> buckets(kRadius + 2, 0);
    for (std::size_t atom = 0; atom < molecule.atoms().size(); ++atom) {
        if (molecule.atoms()[atom].element == Element::C) {
            const int bucket = predictions[atom].radius + 1;
            ++buckets[static_cast<std::size_t>(bucket)];
        }
    }
    return buckets;
}

void expect_missing_agrees(const Molecule& molecule, const ShiftTable& table,
                           const std::string& name) {
    const auto coverage = coverage_of(molecule, table);
    const auto predictions = arise::predict::predict_carbon_shifts(molecule, table);
    const auto codes = arise::chem::sphere_codes(molecule, kRadius);
    const auto buckets = predicted_buckets(molecule, predictions);
    EXPECT_EQ(coverage.carbons_at, buckets) << name;
    EXPECT_EQ(coverage.missing.size(), total(buckets) - buckets.back()) << name;
    // Entries that break a rule: not one radius wider than the match, not that radius's
    // code, or a code the table does hold.
    std::size_t broken = 0;
    for (const auto& missing : coverage.missing) {
        const bool right = missing.radius == predictions[missing.atom].radius + 1 &&
                           missing.code == codes.code(missing.atom, missing.radius) &&
                           !table.find(missing.radius, missing.code);
        broken += right ? 0 : 1;
    }
    EXPECT_EQ(broken, 0U) << name;
}

// Missing entries that are not a carbon's own radius-0 code.
std::size_t not_radius_zero_carbons(const Molecule& molecule,
                                    const arise::tools::CarbonCoverage& coverage) {
    const auto codes = arise::chem::sphere_codes(molecule, kRadius);
    std::size_t other = 0;
    for (const auto& missing : coverage.missing) {
        const bool right = molecule.atoms()[missing.atom].element == Element::C &&
                           missing.radius == 0 && missing.code == codes.code(missing.atom, 0);
        other += right ? 0 : 1;
    }
    return other;
}

// Tally rows not seen in exactly `molecules` molecules with example "first" at radius 0,
// and the carbons over all rows.
std::pair<std::size_t, std::size_t> tally_check(const std::vector<MissingTally::Row>& rows,
                                                std::size_t molecules) {
    std::size_t other = 0;
    std::size_t carbons_seen = 0;
    for (const auto& row : rows) {
        const bool right =
            row.molecules == molecules && row.example_id == "first" && row.radius == 0;
        other += right ? 0 : 1;
        carbons_seen += row.carbons;
    }
    return {other, carbons_seen};
}

TEST(TableCoverage, ATableOfTheMoleculeItselfMatchesEveryCarbonAtTheWidestRadius) {
    for (const auto* name : {"Toluene", "Linalool", "Quinoline", "Acetic Anhydride"}) {
        const auto molecule = named(name);
        const auto coverage = coverage_of(molecule, table_of(molecule));
        std::vector<std::size_t> expected(kRadius + 2, 0);
        expected.back() = carbons(molecule);
        EXPECT_EQ(coverage.carbons_at, expected) << name;
        EXPECT_TRUE(coverage.missing.empty()) << name;
    }
}

TEST(TableCoverage, AnEmptyTableMatchesNoCarbonAndLacksEachRadiusZeroSurrounding) {
    const auto molecule = named("Linalool");
    const auto empty = ShiftTable::build({}, kRadius);
    const auto coverage = coverage_of(molecule, empty);
    ASSERT_EQ(coverage.carbons_at.size(), static_cast<std::size_t>(kRadius + 2));
    EXPECT_EQ(coverage.carbons_at[0], carbons(molecule));
    EXPECT_EQ(total(coverage.carbons_at), carbons(molecule));
    EXPECT_EQ(coverage.missing.size(), carbons(molecule));
    EXPECT_EQ(not_radius_zero_carbons(molecule, coverage), 0U);
}

// Each carbon lands in the bucket of the radius the predictor matched it at, and a carbon
// short of the widest radius names the sphere code one radius wider than its match.
TEST(TableCoverage, AgreesWithThePredictorAndTheSphereCodes) {
    const auto table = table_of(named("Toluene"));
    for (const auto* name : {"P-Xylene", "Styrene", "Acetophenone", "Biphenyl", "Methane"}) {
        expect_missing_agrees(named(name), table, name);
    }
}

TEST(TableCoverage, TheRadiusOptionCapsTheBuckets) {
    const auto molecule = named("Linalool");
    const auto coverage =
        coverage_of(molecule, table_of(molecule), PredictOptions{.max_radius = 2});
    ASSERT_EQ(coverage.carbons_at.size(), 4U);
    EXPECT_EQ(coverage.carbons_at[3], carbons(molecule));
    EXPECT_TRUE(coverage.missing.empty());
}

TEST(TableCoverage, AMoleculeWithoutCarbonsHasEmptyBuckets) {
    const auto molecule = named("Borane");
    const auto coverage = coverage_of(molecule, table_of(named("Toluene")));
    EXPECT_EQ(total(coverage.carbons_at), 0U);
    EXPECT_TRUE(coverage.missing.empty());
}

// The tally counts a molecule once per missing surrounding however many of its carbons
// share it, counts every carbon, and keeps the first molecule seen as the example.
TEST(MissingTally, CountsMoleculesOnceAndKeepsTheFirstExample) {
    const auto empty = ShiftTable::build({}, kRadius);
    const auto xylene = named("P-Xylene");
    const auto coverage = coverage_of(xylene, empty);
    MissingTally tally;
    tally.add("first", coverage.missing);
    tally.add("second", coverage.missing);
    const auto rows = tally.rows();
    const auto [other, carbons_seen] = tally_check(rows, 2);
    EXPECT_EQ(other, 0U);
    EXPECT_EQ(carbons_seen, 2 * carbons(xylene));
    // One row per distinct radius-0 code among the carbons.
    EXPECT_EQ(rows.size(), carbon_codes(xylene, 0).size());
}

// The order rows() promises: the most molecules first, then by radius, then by code.
bool comes_before(const MissingTally::Row& a, const MissingTally::Row& b) {
    if (a.molecules != b.molecules) {
        return a.molecules > b.molecules;
    }
    if (a.radius != b.radius) {
        return a.radius < b.radius;
    }
    return a.code < b.code;
}

TEST(MissingTally, ListsTheMostWidespreadFirstThenByRadiusAndCode) {
    const auto empty = ShiftTable::build({}, kRadius);
    MissingTally tally;
    tally.add("a", coverage_of(named("Toluene"), empty).missing);
    tally.add("b", coverage_of(named("Linalool"), empty).missing);
    tally.add("c", coverage_of(named("Toluene"), empty).missing);
    const auto rows = tally.rows();
    ASSERT_FALSE(rows.empty());
    EXPECT_TRUE(std::is_sorted(rows.begin(), rows.end(), comes_before));
    EXPECT_TRUE(std::adjacent_find(rows.begin(), rows.end(), [](const auto& a, const auto& b) {
                    return !comes_before(a, b);
                }) == rows.end());
}

TEST(CoverageInput, ReadsIdSmilesAndKeepsTheOtherColumns) {
    const auto smiles = arise::test::compound_smiles("Toluene");
    const auto line = "CNP1\t" + smiles + "\t7\t1\t0\tnone";
    const auto row = arise::tools::parse_coverage_input(line);
    ASSERT_TRUE(row);
    EXPECT_EQ(row.value().id, "CNP1");
    EXPECT_EQ(row.value().smiles, smiles);
    EXPECT_EQ(row.value().rest, "7\t1\t0\tnone");
    const auto bare = arise::tools::parse_coverage_input("CNP2\t" + smiles);
    ASSERT_TRUE(bare);
    EXPECT_EQ(bare.value().rest, "");
}

TEST(CoverageInput, RejectsLinesWithoutAnIdOrSmiles) {
    const auto smiles = arise::test::compound_smiles("Methane");
    for (const std::string& line :
         std::vector<std::string>{"", "CNP1", "CNP1\t", "\t" + smiles, "\t" + smiles + "\t7"}) {
        const auto row = arise::tools::parse_coverage_input(line);
        ASSERT_FALSE(row) << line;
        EXPECT_EQ(row.error().code, ErrorCode::InvalidArgument);
    }
}

}  // namespace
