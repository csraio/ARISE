// The committed NMRexp labels (data/nmrexp_13c_labels.tar.gz; the chemist's decision,
// 2026-12-08): the self-training assignments the shipped 13C table is filled from. CMake
// unpacks them at configure time (tests/CMakeLists.txt). These check where they came from,
// that every record is usable, that no labelled molecule is an nmrshiftdb2 record, and that
// the table built from them fits the download budget. Heavy: skipped by the asan preset;
// the budget test, which builds the whole table (minutes in a debug build), also by the dev
// preset (the chemist's decision, 2026-12-09), so the release builds check it, in CI on
// every pull request and locally before one.

#include "arise/chem/molecule.hpp"
#include "arise/predict/shift_table.hpp"
#include "group_shifts.hpp"
#include "nmrexp_fixture.hpp"
#include "reference_fixtures.hpp"
#include "self_training.hpp"

#include <gtest/gtest.h>

#include <cstddef>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <optional>
#include <set>
#include <sstream>
#include <string>
#include <string_view>
#include <vector>

namespace {

#ifndef __EMSCRIPTEN__  // the helpers below serve tests that do not run under wasm
// Reported by the self-training step of GitHub Actions run 48103500917 (the run that made
// the committed file), pass 2 of the base "all": spectra kept and carbons assigned.
constexpr std::size_t kReportedMolecules = 677851;
constexpr std::size_t kReportedCarbons = 2740001;
// The same run's report of the base "all": readable nmrshiftdb2 extract records.
constexpr std::size_t kReportedBaseRecords = 33789;
// The chemist's download budget for the predictor (raised from 20 MB on 2026-12-07).
constexpr std::size_t kBudgetBytes = std::size_t{40} * 1000 * 1000;

// A readable labels record.
struct Label {
    arise::chem::Molecule molecule;
    std::vector<std::optional<arise::core::Ppm>> shifts;
};

// The records of `rows` whose SMILES reads and whose shifts match its atoms.
std::vector<Label> readable(const std::vector<arise::tools::ShiftRecord>& rows) {
    std::vector<Label> read;
    read.reserve(rows.size());
    for (const auto& row : rows) {
        auto molecule = arise::chem::parse_smiles(row.smiles);
        if (!molecule || molecule.value().atoms().size() != row.shifts.size()) {
            continue;
        }
        Label label{.molecule = std::move(molecule).value(), .shifts = {}};
        label.shifts.reserve(row.shifts.size());
        for (const auto& shift : row.shifts) {
            label.shifts.push_back(shift ? std::optional{arise::core::Ppm{*shift}} : std::nullopt);
        }
        read.push_back(std::move(label));
    }
    return read;
}

struct Labels {
    std::string text;
    std::vector<arise::tools::ShiftRecord> rows;  // views into `text`
    std::vector<Label> readable;
};

// The unpacked labels' text, read once.
const std::string& labels_text() {
    static const std::string text = [] {
        std::ifstream in{std::string{arise::test::kNmrexpLabelsPath}};
        std::ostringstream read;
        read << in.rdbuf();
        return read.str();
    }();
    return text;
}

// The unpacked labels, read and parsed once (slow in a debug build: tests that need only the
// text or the SMILES use labels_text()).
const Labels& labels() {
    static const Labels all = [] {
        Labels read;
        read.text = labels_text();
        read.rows = arise::tools::parse_shift_extract(read.text);
        read.readable = readable(read.rows);
        return read;
    }();
    return all;
}

// The readable records of the nmrshiftdb2 13C extract, read once.
const std::vector<Label>& extract_records() {
    static const std::vector<Label> all = [] {
        static const std::string text = arise::test::join_chunks(arise::test::kNmrshiftdbAllChunks);
        return readable(arise::tools::parse_shift_extract(text));
    }();
    return all;
}

std::vector<arise::predict::ShiftExample> examples_of(const std::vector<Label>& records) {
    std::vector<arise::predict::ShiftExample> examples;
    examples.reserve(records.size());
    for (const auto& record : records) {
        examples.push_back({.molecule = &record.molecule, .shifts = record.shifts});
    }
    return examples;
}

// How many carbons of `label` are assigned, and whether any non-carbon is.
std::pair<std::size_t, bool> assigned_carbons(const Label& label) {
    std::size_t carbons = 0;
    bool other = false;
    const auto& atoms = label.molecule.atoms();
    for (std::size_t atom = 0; atom < atoms.size(); ++atom) {
        if (label.shifts[atom].has_value()) {
            const bool carbon = atoms[atom].element == arise::chem::Element::C;
            carbons += carbon ? 1U : 0U;
            other = other || !carbon;
        }
    }
    return {carbons, other};
}

#endif

TEST(NmrexpLabels, HeaderRecordsTheRunTheSourceAndTheLicences) {
#ifdef __EMSCRIPTEN__
    GTEST_SKIP() << "reads the unpacked labels file, which only native builds have";
#else
    const auto& text = labels_text();
    ASSERT_FALSE(text.empty()) << "cannot read " << arise::test::kNmrexpLabelsPath;
    const auto header = text.substr(0, text.find("\n1\t"));
    const std::vector<std::string_view> wanted = {
        "# Built by GitHub Actions run 48103500917",
        "tools/self_train_shifts.cpp (base all, 2 passes)",
        "NMREXP_NOTICE.md",
        "NMRSHIFTDB2_LICENSE.txt",
        "NMRexp_10to24_1_1004.csv (MD5 4e77af655abf917fdc9a07ff97ad6b55)",
    };
    for (const auto part : wanted) {
        EXPECT_NE(header.find(part), std::string::npos) << part;
    }
#endif
}

TEST(NmrexpLabels, EveryRecordIsReadableAndAssignsOnlyCarbonsAsTheRunReported) {
#ifdef __EMSCRIPTEN__
    GTEST_SKIP() << "reads the unpacked labels file, which only native builds have";
#else
    const auto& all = labels();
    EXPECT_EQ(all.rows.size(), kReportedMolecules);
    EXPECT_EQ(all.readable.size(), all.rows.size());
    std::size_t carbons = 0;
    std::size_t empty = 0;
    std::size_t other = 0;
    for (const auto& label : all.readable) {
        const auto [assigned, non_carbon] = assigned_carbons(label);
        carbons += assigned;
        empty += assigned == 0 ? 1U : 0U;
        other += non_carbon ? 1U : 0U;
    }
    EXPECT_EQ(carbons, kReportedCarbons);
    EXPECT_EQ(empty, 0U) << "records with no assigned carbon";
    EXPECT_EQ(other, 0U) << "records assigning a shift to a non-carbon";
#endif
}

TEST(NmrexpLabels, NoLabelledMoleculeIsAnNmrshiftdb2Record) {
#ifdef __EMSCRIPTEN__
    GTEST_SKIP() << "reads the unpacked labels file, which only native builds have";
#else
    // build_nmrexp.py leaves out every nmrshiftdb2 InChI skeleton; this checks the result.
    // Both files write each molecule as RDKit's canonical, non-stereo Kekule SMILES
    // (build_reference_sets.py and build_nmrexp.py call MolToSmiles alike), so one structure
    // is one string when both name the same RDKit version, and strings can be compared
    // without parsing 678,000 molecules.
    const auto extract = arise::test::join_chunks(arise::test::kNmrshiftdbAllChunks);
    const auto version_at = extract.find("# RDKit ");
    ASSERT_NE(version_at, std::string::npos);
    const auto version =
        extract.substr(version_at + 2, extract.find('\n', version_at) - version_at - 2);
    EXPECT_NE(labels_text().find("# NMRexp extract: " + version + "\n"), std::string::npos)
        << "the labels' extract was not written by " << version;
    const auto extract_rows = arise::tools::parse_shift_extract(extract);
    ASSERT_GE(extract_rows.size(), kReportedBaseRecords);
    std::set<std::string_view> known;
    for (const auto& row : extract_rows) {
        known.insert(row.smiles);
    }
    std::size_t shared = 0;
    const auto label_rows = arise::tools::parse_shift_extract(labels_text());
    ASSERT_EQ(label_rows.size(), kReportedMolecules);
    for (const auto& row : label_rows) {
        shared += known.contains(row.smiles) ? 1U : 0U;
    }
    EXPECT_EQ(shared, 0U);
#endif
}

TEST(NmrexpLabels, TheGapFilledTableFitsTheDownloadBudget) {
#ifdef __EMSCRIPTEN__
    GTEST_SKIP() << "reads the unpacked labels file, which only native builds have";
#else
    // The shipped table: every nmrshiftdb2 record, its gaps filled from the labels.
    // The extract was read whole: the run's report counts its readable records as the base.
    ASSERT_EQ(extract_records().size(), kReportedBaseRecords);
    const auto base = arise::predict::ShiftTable::build(examples_of(extract_records()), 4);
    const auto filled =
        base.filled_from(arise::predict::ShiftTable::build(examples_of(labels().readable), 4));
    const auto bytes = filled.write().size();
    std::cout << "[ nmrexp labels ] shipped table " << bytes << " bytes\n";
    EXPECT_LE(bytes, kBudgetBytes);
    EXPECT_GT(filled.entries(4), base.entries(4));
#endif
}

}  // namespace
