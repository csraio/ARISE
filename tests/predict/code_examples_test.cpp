// tools/code_examples (the engine-2 plan, P3, 2026-12-07): finding the molecules behind one
// row of the 13C shift table, so a chemist can see which carbon a sphere code describes.
// Shifts are arbitrary numbers; these test the search and its agreement with the table.

#include "code_examples.hpp"

#include "arise/chem/molecule.hpp"
#include "arise/chem/perception.hpp"
#include "arise/predict/shift_table.hpp"
#include "test_molecules.hpp"

#include <gtest/gtest.h>

#include <array>
#include <cctype>
#include <cstddef>
#include <cstdint>
#include <optional>
#include <string>
#include <string_view>
#include <vector>

namespace {

using arise::chem::Element;
using arise::chem::Molecule;
using arise::tools::ShiftRecord;

Molecule named(std::string_view name) {
    auto molecule = arise::chem::parse_smiles(arise::test::compound_smiles(name));
    EXPECT_TRUE(molecule) << name;
    return molecule ? std::move(molecule).value() : Molecule{};
}

// Records of named molecules; every carbon gets a shift of 10 ppm times (its index + 1).
struct Records {
    std::vector<std::string> smiles;
    std::vector<ShiftRecord> rows;
};

Records records_of(const std::vector<std::string_view>& names) {
    Records records;
    records.smiles.reserve(names.size());
    for (const auto name : names) {
        records.smiles.emplace_back(arise::test::compound_smiles(name));
    }
    for (std::size_t i = 0; i < names.size(); ++i) {
        const auto molecule = named(names[i]);
        ShiftRecord row{
            .id = static_cast<long long>(i + 1),
            .smiles = records.smiles[i],
            .shifts = {},
        };
        for (std::size_t atom = 0; atom < molecule.atoms().size(); ++atom) {
            row.shifts.push_back(molecule.atoms()[atom].element == Element::C
                                     ? std::optional{10.0 * static_cast<double>(atom + 1)}
                                     : std::nullopt);
        }
        records.rows.push_back(std::move(row));
    }
    return records;
}

// The code of the first carbon of `name` at `radius`.
std::uint64_t first_carbon_code(std::string_view name, int radius) {
    const auto molecule = named(name);
    const auto codes = arise::chem::sphere_codes(molecule, radius);
    for (std::size_t atom = 0; atom < molecule.atoms().size(); ++atom) {
        if (molecule.atoms()[atom].element == Element::C) {
            return codes.code(atom, radius);
        }
    }
    ADD_FAILURE() << name << " has no carbon";
    return 0;
}

bool has_code(std::string_view name, int radius, std::uint64_t code) {
    const auto molecule = named(name);
    const auto codes = arise::chem::sphere_codes(molecule, radius);
    for (std::size_t atom = 0; atom < molecule.atoms().size(); ++atom) {
        if (molecule.atoms()[atom].element == Element::C && codes.code(atom, radius) == code) {
            return true;
        }
    }
    return false;
}

std::vector<std::string_view> some_names() {
    return {"Toluene", "P-Xylene", "Benzene", "Cyclohexane", "Tetrahydrofuran", "Acetophenone"};
}

TEST(CodeExamples, FindsEveryMoleculeWithTheCodeAndOnlyThose) {
    const auto names = some_names();
    const auto records = records_of(names);
    for (const int radius : {0, 1, 2}) {
        const auto code = first_carbon_code("Toluene", radius);
        const auto found = arise::tools::find_code(records.rows, radius, code, 100);
        std::vector<long long> expected;
        for (std::size_t i = 0; i < names.size(); ++i) {
            if (has_code(names[i], radius, code)) {
                expected.push_back(static_cast<long long>(i + 1));
            }
        }
        std::vector<long long> ids;
        ids.reserve(found.examples.size());
        for (const auto& example : found.examples) {
            ids.push_back(example.id);
        }
        EXPECT_EQ(ids, expected) << "radius " << radius;
        EXPECT_EQ(found.molecules, expected.size());
    }
}

// The single example find_code gives for the code of `atom` (radius 3) in `records`.
void expect_reported(const Records& records, const arise::chem::SphereCodes& codes,
                     std::size_t atom) {
    const auto found = arise::tools::find_code(records.rows, 3, codes.code(atom, 3), 1);
    ASSERT_EQ(found.examples.size(), 1U);
    const auto& example = found.examples[0];
    // The first carbon with the code is reported, so it never comes after `atom`.
    EXPECT_LE(example.atom, atom);
    EXPECT_EQ(codes.code(example.atom, 3), codes.code(atom, 3));
    EXPECT_EQ(std::optional{example.shift}, records.rows[0].shifts[example.atom]);
    EXPECT_EQ(example.smiles, records.smiles[0]);
}

TEST(CodeExamples, ReportsTheMatchingCarbonAndItsShift) {
    const auto records = records_of({"Toluene"});
    const auto molecule = named("Toluene");
    const auto codes = arise::chem::sphere_codes(molecule, 3);
    for (std::size_t atom = 0; atom < molecule.atoms().size(); ++atom) {
        if (molecule.atoms()[atom].element == Element::C) {
            expect_reported(records, codes, atom);
        }
    }
}

TEST(CodeExamples, AtomOrderDoesNotChangeWhatIsFound) {
    const auto records = records_of({"Toluene (atom order 2)"});
    const auto molecule = named("Toluene");
    const int radius = static_cast<int>(molecule.atoms().size());
    const auto codes = arise::chem::sphere_codes(molecule, radius);
    for (std::size_t atom = 0; atom < molecule.atoms().size(); ++atom) {
        if (molecule.atoms()[atom].element == Element::C) {
            EXPECT_EQ(arise::tools::find_code(records.rows, radius, codes.code(atom, radius), 1)
                          .molecules,
                      1U)
                << "atom " << atom;
        }
    }
}

TEST(CodeExamples, TheLimitCapsExamplesButNotTheCount) {
    const auto records = records_of(some_names());
    const auto code = first_carbon_code("Benzene", 0);
    const auto all = arise::tools::find_code(records.rows, 0, code, 100);
    ASSERT_GE(all.molecules, 2U);
    const auto one = arise::tools::find_code(records.rows, 0, code, 1);
    EXPECT_EQ(one.examples.size(), 1U);
    EXPECT_EQ(one.molecules, all.molecules);
    EXPECT_EQ(one.shifts, all.shifts);
}

// The table built from `records` (radius 2), as predict::ShiftTable::build sees them.
arise::predict::ShiftTable table_of(const std::vector<Molecule>& molecules,
                                    const Records& records) {
    std::vector<std::vector<std::optional<arise::core::Ppm>>> shifts;
    shifts.reserve(molecules.size());
    for (const auto& row : records.rows) {
        auto& mine = shifts.emplace_back();
        for (const auto& shift : row.shifts) {
            mine.push_back(shift ? std::optional{arise::core::Ppm{*shift}} : std::nullopt);
        }
    }
    std::vector<arise::predict::ShiftExample> examples;
    examples.reserve(molecules.size());
    for (std::size_t i = 0; i < molecules.size(); ++i) {
        examples.push_back({.molecule = &molecules[i], .shifts = shifts[i]});
    }
    return arise::predict::ShiftTable::build(examples, 2);
}

// find_code counts the molecules of `code` at `radius` as the table does.
void expect_count(const arise::predict::ShiftTable& table, const Records& records, int radius,
                  std::uint64_t code) {
    const auto row = table.find(radius, code);
    ASSERT_TRUE(row.has_value());
    const auto found = arise::tools::find_code(records.rows, radius, code, 0);
    EXPECT_EQ(found.molecules, row->molecules);
    // One value per molecule: the median of its carbons with the code.
    EXPECT_EQ(found.shifts.size(), found.molecules);
}

// Every code of `molecule`'s carbons, radius 0 to 2, is counted as the table counts it.
void expect_counts_match(const arise::predict::ShiftTable& table, const Records& records,
                         const Molecule& molecule) {
    const auto codes = arise::chem::sphere_codes(molecule, 2);
    for (std::size_t atom = 0; atom < molecule.atoms().size(); ++atom) {
        for (int radius = 0; radius <= 2 && molecule.atoms()[atom].element == Element::C;
             ++radius) {
            expect_count(table, records, radius, codes.code(atom, radius));
        }
    }
}

TEST(CodeExamples, CountsMoleculesAsTheShiftTableDoes) {
    const auto names = some_names();
    const auto records = records_of(names);
    std::vector<Molecule> molecules;
    molecules.reserve(names.size());
    for (const auto name : names) {
        molecules.push_back(named(name));
    }
    const auto table = table_of(molecules, records);
    for (const auto& molecule : molecules) {
        expect_counts_match(table, records, molecule);
    }
}

TEST(CodeExamples, CarbonsWithoutAShiftAreNotCounted) {
    auto records = records_of({"Toluene"});
    for (auto& shift : records.rows[0].shifts) {
        shift.reset();
    }
    const auto found =
        arise::tools::find_code(records.rows, 0, first_carbon_code("Toluene", 0), 10);
    EXPECT_EQ(found.molecules, 0U);
    EXPECT_TRUE(found.examples.empty());
}

TEST(CodeExamples, UnknownCodeOrNegativeRadiusFindsNothing) {
    const auto records = records_of(some_names());
    const auto code = first_carbon_code("Toluene", 1);
    EXPECT_EQ(arise::tools::find_code(records.rows, -1, code, 10).molecules, 0U);
    // A code from a wider radius is not looked for at radius 1 (it could only match by a
    // hash collision, which these molecules do not have).
    const auto wide = first_carbon_code("Toluene", 3);
    EXPECT_FALSE(has_code("Toluene", 1, wide));
    EXPECT_EQ(arise::tools::find_code(records.rows, 1, wide, 10).molecules, 0U);
}

TEST(CodeExamples, UnreadableRecordsAreSkippedAndCounted) {
    auto records = records_of({"Toluene", "Benzene"});
    records.rows[0].shifts.pop_back();  // one shift short of the atom count
    const std::string bad = "not a smiles";
    records.rows[1].smiles = bad;
    const auto found =
        arise::tools::find_code(records.rows, 0, first_carbon_code("Toluene", 0), 10);
    EXPECT_EQ(found.molecules, 0U);
    EXPECT_EQ(found.skipped, 2U);
}

// smiles_atom_offsets of `name`'s SMILES: one per atom, ascending, each at '[' or a letter.
void expect_offsets(std::string_view name) {
    const std::string smiles{arise::test::compound_smiles(name)};
    const auto offsets = arise::tools::smiles_atom_offsets(smiles);
    EXPECT_EQ(offsets.size(), named(name).atoms().size()) << name << ": " << smiles;
    for (std::size_t i = 0; i < offsets.size(); ++i) {
        ASSERT_LT(offsets[i], smiles.size());
        const char c = smiles[offsets[i]];
        EXPECT_TRUE(c == '[' || std::isalpha(static_cast<unsigned char>(c)) != 0)
            << name << " atom " << i;
        EXPECT_TRUE(i == 0 || offsets[i - 1] < offsets[i]) << name << " atom " << i;
    }
}

TEST(CodeExamples, SmilesAtomOffsetsPointAtEveryAtomInOrder) {
    const std::array<std::string_view, 6> names = {
        "Toluene",      "Bromofluoroiodomethane", "Pyridine N-Oxide",
        "Acetophenone", "Tetrahydrothiophene",    "Borane",
    };
    for (const auto name : names) {
        expect_offsets(name);
    }
}

TEST(CodeExamples, ParsesCodesAsTheTableDumpPrintsThem) {
    EXPECT_EQ(arise::tools::parse_code("0b5e2a9e3d0b4947"), std::optional{0x0b5e2a9e3d0b4947ULL});
    EXPECT_EQ(arise::tools::parse_code("0x0B5E2A9E3D0B4947"), std::optional{0x0b5e2a9e3d0b4947ULL});
    EXPECT_EQ(arise::tools::parse_code("ff"), std::optional{0xffULL});
    EXPECT_EQ(arise::tools::parse_code(""), std::nullopt);
    EXPECT_EQ(arise::tools::parse_code("0x"), std::nullopt);
    EXPECT_EQ(arise::tools::parse_code("12g4"), std::nullopt);
    EXPECT_EQ(arise::tools::parse_code("10000000000000000"), std::nullopt);  // 17 digits
}

}  // namespace
