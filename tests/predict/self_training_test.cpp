// tools/self_training (the engine-2 plan, P3): confident assignment of unassigned spectra.
// Tables are trained on arbitrary numbers (10 ppm per symmetry class), so each carbon group
// has a distinct, known prediction; these test the confidence rule and the bookkeeping. How
// much self-training on NMRexp helps is measured by tools/self_train_shifts on real data.

#include "self_training.hpp"

#include "arise/chem/molecule.hpp"
#include "arise/chem/perception.hpp"
#include "group_shifts.hpp"
#include "test_molecules.hpp"

#include <gtest/gtest.h>

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <optional>
#include <set>
#include <string>
#include <string_view>
#include <vector>

namespace {

using arise::chem::Element;
using arise::chem::Molecule;
using arise::core::Ppm;
using arise::predict::ShiftExample;
using arise::predict::ShiftTable;
using arise::tools::NmrexpRecord;
using arise::tools::SelfTrainingOptions;

Molecule named(std::string_view name) {
    auto molecule = arise::chem::parse_smiles(arise::test::compound_smiles(name));
    EXPECT_TRUE(molecule) << name;
    return molecule ? std::move(molecule).value() : Molecule{};
}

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

// The distinct training values of `molecule`, ascending: its own spectrum.
std::vector<double> own_spectrum(const Molecule& molecule) {
    std::set<double> values;
    for (const auto& shift : class_shifts(molecule)) {
        if (shift) {
            values.insert(shift->value());
        }
    }
    return {values.begin(), values.end()};
}

struct Trained {
    Molecule molecule;
    std::vector<std::optional<Ppm>> shifts;
    ShiftTable table;
};

Trained trained_on(std::string_view name) {
    Trained t{.molecule = named(name), .shifts = {}, .table = {}};
    t.shifts = class_shifts(t.molecule);
    const std::vector<ShiftExample> examples = {{.molecule = &t.molecule, .shifts = t.shifts}};
    t.table = ShiftTable::build(examples, 4);
    return t;
}

NmrexpRecord record_of(std::string_view name, std::vector<double> shifts) {
    return {
        .number = 7,
        .solvent = "CDCl3",
        .smiles = arise::test::compound_smiles(name),
        .shifts = std::move(shifts),
    };
}

// The assigned shifts of `record`, or none.
std::vector<std::optional<double>> shifts_of(
    const std::optional<arise::tools::AssignedRecord>& record) {
    return record ? record->shifts : std::vector<std::optional<double>>{};
}

TEST(SelfTraining, ATrainingMoleculesOwnSpectrumIsAssignedCompletely) {
    const auto toluene = trained_on("Toluene");
    const auto assigned = arise::tools::assign_confident(
        record_of("Toluene", own_spectrum(toluene.molecule)), toluene.table, {});
    EXPECT_EQ(assigned ? assigned->number : 0, 7);
    std::vector<std::optional<double>> expected;
    expected.reserve(toluene.shifts.size());
    for (const auto& shift : toluene.shifts) {
        expected.push_back(shift ? std::optional{shift->value()} : std::nullopt);
    }
    EXPECT_EQ(shifts_of(assigned), expected);
}

TEST(SelfTraining, ASpectrumNotExplainedOneToOneIsRejected) {
    const auto toluene = trained_on("Toluene");
    auto extra = own_spectrum(toluene.molecule);
    extra.push_back(500.0);
    EXPECT_FALSE(arise::tools::assign_confident(record_of("Toluene", extra), toluene.table, {}));
    auto missing = own_spectrum(toluene.molecule);
    missing.pop_back();
    EXPECT_FALSE(arise::tools::assign_confident(record_of("Toluene", missing), toluene.table, {}));
}

TEST(SelfTraining, APeakTooFarFromItsPredictionIsLeftUnassigned) {
    const auto toluene = trained_on("Toluene");
    auto spectrum = own_spectrum(toluene.molecule);
    spectrum.front() += 5.0;  // radius-4 matches expect under 1 ppm of error
    const auto assigned =
        arise::tools::assign_confident(record_of("Toluene", spectrum), toluene.table, {});
    const auto shifts = shifts_of(assigned);
    const auto kept =
        std::count_if(shifts.begin(), shifts.end(), [](const auto& s) { return s.has_value(); });
    EXPECT_GT(kept, 0);
    EXPECT_LT(kept, 7);  // not every one of toluene's seven carbons
    EXPECT_EQ(std::count(shifts.begin(), shifts.end(), std::optional{spectrum.front()}), 0);
}

TEST(SelfTraining, PairsWithoutAClearMarginAreLeftUnassigned) {
    // With 20 ppm expected errors, groups 10 ppm apart are no longer clearly told apart.
    const auto toluene = trained_on("Toluene");
    SelfTrainingOptions options;
    options.score.expected_error = {Ppm{20.0}};
    EXPECT_FALSE(arise::tools::assign_confident(
        record_of("Toluene", own_spectrum(toluene.molecule)), toluene.table, options));
}

TEST(SelfTraining, AnUnreadableStructureGivesNothing) {
    const auto toluene = trained_on("Toluene");
    NmrexpRecord record = record_of("Toluene", own_spectrum(toluene.molecule));
    record.smiles.clear();
    EXPECT_FALSE(arise::tools::assign_confident(record, toluene.table, {}));
}

TEST(SelfTraining, SelfTrainRunsTheRequestedPassesAndKeepsConfidentMolecules) {
    const auto toluene = trained_on("Toluene");
    const std::vector<ShiftExample> base = {
        {.molecule = &toluene.molecule, .shifts = toluene.shifts},
    };
    const std::vector<NmrexpRecord> records = {
        record_of("Toluene", own_spectrum(toluene.molecule)),
    };
    std::vector<arise::tools::PassStats> stats;
    SelfTrainingOptions options;
    options.passes = 3;
    const auto assigned = arise::tools::self_train(base, records, 4, options, stats);
    EXPECT_EQ(stats.size(), 3U);
    EXPECT_TRUE(std::all_of(stats.begin(), stats.end(), [](const auto& pass) {
        // one spectrum, kept whole: toluene's seven carbons
        return pass.records == 1U && pass.molecules == 1U && pass.carbons == 7U;
    }));
    EXPECT_EQ(assigned.size(), 1U);
}

TEST(SelfTraining, ParsesBuildNmrexpOutputAndCountsMalformedLines) {
    const auto toluene = arise::test::compound_smiles("Toluene");
    const std::string text =
        "# a comment\n"
        "1\tCDCl3\t" +
        toluene +
        "\t21.5 125.3 137.9\n"
        "2\tCDCl3\t" +
        toluene +
        "\n"  // no shifts column
        "3\tCDCl3\t" +
        toluene +
        "\t12.x\n"  // bad number
        "4\tDMSO-d6\t" +
        toluene + "\t-1.25 200\n";
    std::size_t malformed = 0;
    const auto records = arise::tools::parse_nmrexp(text, malformed);
    EXPECT_EQ(malformed, 2U);
    ASSERT_EQ(records.size(), 2U);
    EXPECT_EQ(records[0].number, 1);
    EXPECT_EQ(records[0].solvent, "CDCl3");
    EXPECT_EQ(records[0].smiles, toluene);
    EXPECT_EQ(records[0].shifts, (std::vector<double>{21.5, 125.3, 137.9}));
    EXPECT_EQ(records[1].shifts, (std::vector<double>{-1.25, 200.0}));
}

// The extract line expected for `molecule` with only `carbon` assigned, at 12.5 ppm: per atom,
// separated by spaces, the shift, '-' for other carbons, '.' for other elements.
std::string expected_line(const Molecule& molecule, std::size_t carbon) {
    std::string line = "42\twritten-as-given\t";
    for (std::size_t atom = 0; atom < molecule.atoms().size(); ++atom) {
        const bool is_carbon = molecule.atoms()[atom].element == Element::C;
        line += atom > 0 ? " " : "";
        if (!is_carbon) {
            line += '.';
        } else {
            line += atom == carbon ? "12.5" : "-";
        }
    }
    return line + "\n";
}

TEST(SelfTraining, WritesAssignedRecordsInTheExtractFormat) {
    const auto ethanol = named("Ethanol");
    arise::tools::AssignedRecord record{
        .number = 42,
        .smiles = "written-as-given",
        .molecule = ethanol,
        .shifts = {},
    };
    record.shifts.resize(ethanol.atoms().size());
    std::size_t first_carbon = ethanol.atoms().size();
    for (std::size_t atom = 0; atom < ethanol.atoms().size(); ++atom) {
        if (ethanol.atoms()[atom].element == Element::C && first_carbon == ethanol.atoms().size()) {
            first_carbon = atom;
            record.shifts[atom] = 12.5;
        }
    }
    const std::vector<arise::tools::AssignedRecord> records = {record};
    const auto line = arise::tools::to_extract_lines(records);
    // The extract's own reader reads it back.
    EXPECT_EQ(line, expected_line(ethanol, first_carbon));
    const auto read = arise::tools::parse_shift_extract(line);
    ASSERT_EQ(read.size(), 1U);
    EXPECT_EQ(read[0].id, 42);
    EXPECT_EQ(read[0].shifts.size(), ethanol.atoms().size());
    EXPECT_EQ(read[0].shifts[first_carbon], std::optional{12.5});
}

// A whole-molecule fingerprint keeps NMRexp labels of a held-out molecule out of the table
// that is measured on it (the engine-2 plan, P3, 2026-12-07).
TEST(SelfTraining, StructureKeyIgnoresAtomOrder) {
    const auto first = named("Toluene");
    const auto second = named("Toluene (atom order 2)");
    const auto key = arise::tools::structure_key(first);
    EXPECT_EQ(key.size(), first.atoms().size());
    EXPECT_TRUE(std::is_sorted(key.begin(), key.end()));
    EXPECT_EQ(key, arise::tools::structure_key(second));
}

TEST(SelfTraining, StructureKeySeparatesDifferentMolecules) {
    const std::vector<std::string_view> names = {
        "Toluene", "P-Xylene", "Benzene", "Tetrahydrofuran", "2,3-Dihydrofuran", "Cyclohexane",
    };
    std::set<std::vector<std::uint64_t>> keys;
    for (const auto name : names) {
        keys.insert(arise::tools::structure_key(named(name)));
    }
    EXPECT_EQ(keys.size(), names.size());
}

TEST(SelfTraining, StructureKeyOfAnEmptyMoleculeIsEmpty) {
    EXPECT_TRUE(arise::tools::structure_key(Molecule{}).empty());
}

// Every line of `header` is a comment, so the extract reader skips the whole header.
void expect_only_comments(const std::string& header) {
    std::size_t start = 0;
    while (start < header.size()) {
        EXPECT_EQ(header[start], '#') << header.substr(start, 40);
        start = header.find('\n', start) + 1;
    }
    EXPECT_TRUE(header.ends_with('\n'));
    EXPECT_TRUE(arise::tools::parse_shift_extract(header).empty());
}

// The committed labels record where they came from (CLAUDE.md, data files; the chemist's
// decision of 2026-12-08 to commit the NMRexp labels and build the table from them).
TEST(SelfTraining, LabelsHeaderNamesItsSourcesAndKeepsTheExtractHeader) {
    const std::string nmrexp =
        "# Generated by scripts/build_nmrexp.py on 2026-12-07; do not edit.\n"
        "# Source: NMRexp, file X.csv md5 abc\n"
        "1\tCDCl3\t" +
        arise::test::compound_smiles("Methane") + "\t10\n";
    const auto header = arise::tools::labels_header(nmrexp, "all", 2);
    const std::vector<std::string_view> wanted = {
        "tools/self_train_shifts.cpp",
        "base all, 2 passes",
        "BY 4.0",  // NMRexp's licence
        "NMREXP_NOTICE.md",
        "NMRSHIFTDB2_LICENSE.txt",
        // Every '#' line of the extract is kept, after a marker.
        "# NMRexp extract: Generated by scripts/build_nmrexp.py on 2026-12-07",
        "# NMRexp extract: Source: NMRexp, file X.csv md5 abc\n",
    };
    for (const auto text : wanted) {
        EXPECT_NE(header.find(text), std::string::npos) << text;
    }
    // Data lines are not copied.
    EXPECT_EQ(header.find("CDCl3"), std::string::npos);
    expect_only_comments(header);
}

TEST(SelfTraining, LabelsHeaderWithoutAnExtractHeaderStillNamesItsSources) {
    const auto header = arise::tools::labels_header(
        "1\tCDCl3\t" + arise::test::compound_smiles("Methane") + "\t10\n", "even", 1);
    EXPECT_NE(header.find("base even, 1 pass"), std::string::npos);
    EXPECT_EQ(header.find("NMRexp extract:"), std::string::npos);
    expect_only_comments(header);
}

}  // namespace
