// ARISE's chemistry checked against independent references (plan 3a-ref):
// - RDKit, a separate implementation, over every cleaned PubChem candidate of C4H8O2,
//   C8H8O2 and C10H12O2 (hydrogens, symmetry classes, RDKit's published fragments);
// - ChEBI's expert-curated chemical classes (functional groups);
// - experimentally assigned 13C spectra from nmrshiftdb2 (equivalent carbons).
// No group definition here is ARISE's own: every disagreement is either an ARISE bug or a
// named row in docs/chem_group_definitions.md ("Known differences"), signed off there.
// The reference files are built by scripts/build_reference_sets.py; see their headers.
#include "arise/chem/molecule.hpp"
#include "arise/chem/perception.hpp"
#include "arise/core/formula.hpp"
#include "arise/io/carbon_csv.hpp"
#include "arise/io/number.hpp"
#include "arise/io/peak_csv.hpp"
#include "arise/io/pubchem.hpp"
#include "group_proton_shifts.hpp"
#include "group_shifts.hpp"
#include "hybridization_shifts.hpp"
#include "reference_fixtures.hpp"
#include "test_molecules.hpp"

#include <gtest/gtest.h>

#include <algorithm>
#include <array>
#include <cctype>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <iostream>
#include <map>
#include <optional>
#include <set>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

namespace {

using arise::chem::Group;

// The embedded reference files, joined once (they outlive every view taken into them).
const std::string& rdkit_oracle_text() {
    static const std::string text = arise::test::join_chunks(arise::test::kRdkitOracleChunks);
    return text;
}

const std::string& chebi_text() {
    static const std::string text = arise::test::join_chunks(arise::test::kChebiClassesChunks);
    return text;
}

const std::string& known_differences_text() {
    static const std::string text = arise::test::join_chunks(arise::test::kKnownDifferencesChunks);
    return text;
}

const std::string& group_definitions_text() {
    static const std::string text = arise::test::join_chunks(arise::test::kGroupDefinitionsChunks);
    return text;
}

const std::string& measurements_text() {
    static const std::string text = arise::test::join_chunks(arise::test::kMeasurementsChunks);
    return text;
}

const std::string& spec_oracle_text() {
    static const std::string text = arise::test::join_chunks(arise::test::kSpecOracleChunks);
    return text;
}

const std::string& valence_probes_text() {
    static const std::string text = arise::test::join_chunks(arise::test::kValenceProbesChunks);
    return text;
}

const std::string& dou_checks_text() {
    static const std::string text = arise::test::join_chunks(arise::test::kDouChecksChunks);
    return text;
}

const std::string& nmrshiftdb_text() {
    static const std::string text =
        arise::test::join_chunks(arise::test::kNmrshiftdb13cSampleChunks);
    return text;
}

// Data lines of a reference file (comment lines start with '#').
std::vector<std::string_view> data_lines(std::string_view text) {
    std::vector<std::string_view> lines;
    while (!text.empty()) {
        const auto end = text.find('\n');
        const auto line = text.substr(0, end);
        text = end == std::string_view::npos ? std::string_view{} : text.substr(end + 1);
        if (!line.empty() && line.front() != '#') {
            lines.push_back(line);
        }
    }
    return lines;
}

std::vector<std::string_view> split(std::string_view text, char separator) {
    std::vector<std::string_view> parts;
    while (true) {
        const auto end = text.find(separator);
        parts.push_back(text.substr(0, end));
        if (end == std::string_view::npos) {
            return parts;
        }
        text = text.substr(end + 1);
    }
}

// `text` split at every `separator` (a string of one or more characters).
std::vector<std::string_view> split_on(std::string_view text, std::string_view separator) {
    std::vector<std::string_view> parts;
    while (true) {
        const auto end = text.find(separator);
        parts.push_back(text.substr(0, end));
        if (end == std::string_view::npos) {
            return parts;
        }
        text = text.substr(end + separator.size());
    }
}

std::string_view trim(std::string_view text) {
    const auto first = text.find_first_not_of(' ');
    if (first == std::string_view::npos) {
        return {};
    }
    return text.substr(first, text.find_last_not_of(' ') - first + 1);
}

std::string lowercase(std::string_view text) {
    std::string lower{text};
    for (auto& c : lower) {
        if (c >= 'A' && c <= 'Z') {
            c = static_cast<char>(c - 'A' + 'a');
        }
    }
    return lower;
}

std::vector<int> integers(std::string_view text) {
    std::vector<int> values;
    for (const auto part : split(text, ' ')) {
        int value = 0;
        bool negative = false;
        for (const char c : part) {
            if (c == '-') {
                negative = true;
            } else {
                value = (value * 10) + (c - '0');
            }
        }
        values.push_back(negative ? -value : value);
    }
    return values;
}

// One line of pubchem_rdkit_oracle.tsv.
struct OracleEntry {
    std::string_view smiles;
    std::vector<int> hydrogens;
    std::vector<int> classes;
    std::vector<int> fragments;  // order of the file's "# fragments:" line
    bool aromaticity_differs = false;
    std::vector<int> inchi_classes;  // standard InChI's equivalence classes; empty if none
    // Per fragment (";"), the atoms RDKit's pattern matches per hallmark ("C=O_carbon=3,7/...").
    std::string_view key_atoms;
    // RDKit's hybridization of each atom: 1 sp, 2 sp2, 3 sp3; 0 non-carbon or other.
    std::vector<int> hybridizations;
};

// Oracle lines of `text` (pubchem_rdkit_oracle.tsv, or the accepted rows of
// spec_rdkit_oracle.tsv; rows marked 'rejected' are skipped).
std::vector<OracleEntry> oracle(std::string_view text) {
    std::vector<OracleEntry> entries;
    for (const auto line : data_lines(text)) {
        if (line.ends_with("\trejected")) {
            continue;
        }
        const auto fields = split(line, '\t');
        if (fields.size() != 8) {
            ADD_FAILURE() << "malformed oracle line: " << line;
            continue;
        }
        entries.push_back(OracleEntry{
            .smiles = fields[0],
            .hydrogens = integers(fields[1]),
            .classes = integers(fields[2]),
            .fragments = integers(fields[3]),
            .aromaticity_differs = fields[4] == "1",
            .inchi_classes = fields[5] == "-" ? std::vector<int>{} : integers(fields[5]),
            .key_atoms = fields[6],
            .hybridizations = integers(fields[7]),
        });
    }
    return entries;
}

std::vector<OracleEntry> oracle() {
    return oracle(rdkit_oracle_text());
}

std::string join(const std::vector<int>& values) {
    std::string text;
    for (const int value : values) {
        text += (text.empty() ? "" : " ") + std::to_string(value);
    }
    return text;
}

// Reports up to `shown` collected disagreements and fails if there are any.
void expect_no_disagreements(const std::vector<std::string>& problems, std::size_t checked) {
    constexpr std::size_t kShown = 200;
    std::string listing;
    for (std::size_t i = 0; i < problems.size() && i < kShown; ++i) {
        listing += "\n  " + problems[i];
    }
    EXPECT_TRUE(problems.empty()) << problems.size() << " of " << checked
                                  << " molecules disagree:" << listing;
}

// ---- RDKit oracle -------------------------------------------------------------------

TEST(Reference, OracleCoversThousandsOfRealCandidates) {
    // C4H8O2 122 + C8H8O2 and C10H12O2 (radical-free, cleaned): several thousand.
    EXPECT_GT(oracle().size(), 4000U);
}

TEST(Reference, EveryOracleMoleculeParses) {
    std::vector<std::string> problems;
    const auto entries = oracle();
    for (const auto& entry : entries) {
        const auto molecule = arise::chem::parse_smiles(entry.smiles);
        if (!molecule.ok()) {
            problems.push_back(std::string{entry.smiles} + ": " + molecule.error().message);
        }
    }
    expect_no_disagreements(problems, entries.size());
}

// ARISE's and RDKit's hybridization codes for the atoms of `molecule` that ARISE assigns or
// that are not carbons (1 sp, 2 sp2, 3 sp3, 0 none); charged carbons are counted in
// `charged`, and `charged_assigned` records whether ARISE assigned any of them.
struct HybridizationComparison {
    std::vector<int> ours;
    std::vector<int> theirs;
    std::size_t carbons = 0;
    std::size_t charged = 0;
    bool charged_assigned = false;
};

HybridizationComparison compare_hybridizations(const arise::chem::Molecule& molecule,
                                               const std::vector<int>& rdkit) {
    HybridizationComparison result;
    for (std::size_t i = 0; i < molecule.atoms().size(); ++i) {
        const auto& atom = molecule.atoms()[i];
        const auto hybridization = arise::chem::carbon_hybridization(molecule, i);
        const bool carbon = atom.element == arise::chem::Element::C;
        if (carbon && atom.charge != 0) {
            ++result.charged;
            result.charged_assigned = result.charged_assigned || hybridization.has_value();
            continue;
        }
        result.carbons += carbon ? 1U : 0U;
        result.ours.push_back(hybridization ? static_cast<int>(*hybridization) : 0);
        result.theirs.push_back(carbon ? rdkit[i] : 0);
    }
    return result;
}

TEST(Reference, CarbonHybridizationsMatchRdkit) {
    // chem::carbon_hybridization counts bonds (the chemist's rule, 2026-11-21); RDKit
    // assigns hybridization its own way. They must agree on every uncharged carbon; charged
    // carbons, where they can differ, are left unassigned by ARISE.
    std::vector<std::string> problems;
    std::size_t carbons = 0;
    std::size_t charged = 0;
    const auto entries = oracle();
    for (const auto& entry : entries) {
        const auto parsed = arise::chem::parse_smiles(entry.smiles);
        if (!parsed.ok()) {
            continue;  // reported by EveryOracleMoleculeParses
        }
        if (entry.hybridizations.size() != parsed.value().atoms().size()) {
            problems.push_back(std::string{entry.smiles} + ": oracle atom count differs");
            continue;
        }
        const auto result = compare_hybridizations(parsed.value(), entry.hybridizations);
        carbons += result.carbons;
        charged += result.charged;
        if (result.charged_assigned) {
            problems.push_back(std::string{entry.smiles} + ": a charged carbon was assigned");
        }
        if (result.ours != result.theirs) {
            problems.push_back(std::string{entry.smiles} + ": ARISE " + join(result.ours) +
                               " vs RDKit " + join(result.theirs));
        }
    }
    std::cout << "[ checked ] " << carbons << " uncharged carbons; " << charged
              << " charged carbons left unassigned\n";
    EXPECT_GT(carbons, 40000U);
    expect_no_disagreements(problems, entries.size());
}

TEST(Reference, HydrogenCountsMatchRdkit) {
    std::vector<std::string> problems;
    const auto entries = oracle();
    for (const auto& entry : entries) {
        const auto molecule = arise::chem::parse_smiles(entry.smiles);
        if (!molecule.ok()) {
            continue;  // reported by EveryOracleMoleculeParses
        }
        std::vector<int> ours;
        for (std::size_t i = 0; i < molecule.value().atoms().size(); ++i) {
            ours.push_back(molecule.value().hydrogen_count(i));
        }
        if (ours != entry.hydrogens) {
            problems.push_back(std::string{entry.smiles} + ": ARISE " + join(ours) + " vs RDKit " +
                               join(entry.hydrogens));
        }
    }
    expect_no_disagreements(problems, entries.size());
}

// Whether ARISE's symmetry classes agree with the references: every pair RDKit's ranks
// call equivalent, ARISE does too; every pair ARISE calls equivalent, RDKit or standard
// InChI does (InChI's equivalence layer also normalises resonance: the two O of a nitro
// group or a carboxylate). Returns the first disagreeing pair, or empty.
std::string symmetry_problem(const std::vector<int>& ours, const OracleEntry& entry) {
    const auto& rdkit = entry.classes;
    const auto& inchi = entry.inchi_classes;
    if (ours.size() != rdkit.size() || (!inchi.empty() && inchi.size() != rdkit.size())) {
        return "atom counts differ";
    }
    for (std::size_t a = 0; a < ours.size(); ++a) {
        for (std::size_t b = a + 1; b < ours.size(); ++b) {
            const bool by_rdkit = rdkit[a] == rdkit[b];
            const bool by_inchi = !inchi.empty() && inchi[a] == inchi[b];
            const bool by_arise = ours[a] == ours[b];
            if (by_rdkit != by_arise && (by_rdkit || !by_inchi)) {
                return "atoms " + std::to_string(a) + " and " + std::to_string(b) +
                       (by_arise ? " merged by ARISE only" : " split by ARISE only");
            }
        }
    }
    return {};
}

TEST(Reference, SymmetryClassesMatchRdkit) {
    // Rings RDKit calls aromatic but ARISE's model does not (azulene, azoles with two
    // heteroatoms, quinoid tautomers, arynes) are excluded: ARISE reads their Kekule bonds
    // literally by design (documented in perception.hpp).
    std::vector<std::string> problems;
    std::size_t checked = 0;
    for (const auto& entry : oracle()) {
        const auto molecule = arise::chem::parse_smiles(entry.smiles);
        if (entry.aromaticity_differs || !molecule.ok()) {
            continue;
        }
        ++checked;
        std::vector<int> ours;
        for (const auto cls : arise::chem::symmetry_classes(molecule.value())) {
            ours.push_back(static_cast<int>(cls));
        }
        const auto problem = symmetry_problem(ours, entry);
        if (!problem.empty()) {
            problems.push_back(std::string{entry.smiles} + ": " + problem + " (ARISE " +
                               join(ours) + ", RDKit " + join(entry.classes) + ")");
        }
    }
    expect_no_disagreements(problems, checked);
}

// chem::bond_distances gives RDKit's shortest-path bond counts (path_rdkit_oracle.tsv,
// scripts/build_path_oracle.py) for every pair of heavy atoms of every oracle molecule.
// Path lengths depend only on which atoms are bonded, so no molecule is excluded.
std::string distance_problem(const arise::chem::Molecule& molecule, const std::vector<int>& rdkit) {
    const auto count = molecule.atoms().size();
    if (rdkit.size() != (count * (count - 1)) / 2) {
        return "RDKit lists " + std::to_string(rdkit.size()) + " pairs for " +
               std::to_string(count) + " atoms";
    }
    std::size_t pair = 0;
    for (std::size_t a = 0; a < count; ++a) {
        const auto ours = arise::chem::bond_distances(molecule, a);
        if (!ours.ok()) {
            return ours.error().message;
        }
        for (std::size_t b = a + 1; b < count; ++b, ++pair) {
            if (ours.value()[b] != rdkit[pair]) {
                return "atoms " + std::to_string(a) + " and " + std::to_string(b) + ": ARISE " +
                       std::to_string(ours.value()[b]) + ", RDKit " + std::to_string(rdkit[pair]);
            }
        }
    }
    return {};
}

TEST(Reference, BondDistancesMatchRdkit) {
    const std::string text = arise::test::join_chunks(arise::test::kPathOracleChunks);
    std::vector<std::string> problems;
    std::size_t checked = 0;
    std::size_t pairs = 0;
    for (const auto line : data_lines(text)) {
        const auto fields = split(line, '\t');
        ASSERT_EQ(fields.size(), 2U) << "malformed path oracle line: " << line;
        const auto molecule = arise::chem::parse_smiles(fields[0]);
        ASSERT_TRUE(molecule.ok()) << fields[0];
        const auto rdkit = fields[1] == "-" ? std::vector<int>{} : integers(fields[1]);
        ++checked;
        pairs += rdkit.size();
        const auto problem = distance_problem(molecule.value(), rdkit);
        if (!problem.empty()) {
            problems.push_back(std::string{fields[0]} + ": " + problem);
        }
    }
    EXPECT_EQ(checked, oracle().size()) << "the path oracle covers the RDKit oracle";
    EXPECT_GT(pairs, 100000U);
    expect_no_disagreements(problems, checked);
}

// chem::sphere_codes at a radius as large as the molecule split atoms like RDKit's ranks
// (or standard InChI's equivalence layer), with the same exclusions and comparison as
// SymmetryClassesMatchRdkit: the codes add the smallest ring size, which equivalent atoms
// always share, so they must agree with RDKit wherever symmetry_classes does, and also where
// refinement without ring sizes merges atoms RDKit splits.
TEST(Reference, SphereCodesSplitAtomsAsRdkitDoes) {
    std::vector<std::string> problems;
    std::size_t checked = 0;
    for (const auto& entry : oracle()) {
        const auto molecule = arise::chem::parse_smiles(entry.smiles);
        if (entry.aromaticity_differs || !molecule.ok()) {
            continue;
        }
        ++checked;
        const auto& m = molecule.value();
        const int radius = static_cast<int>(m.atoms().size());
        const auto codes = arise::chem::sphere_codes(m, radius);
        std::map<std::uint64_t, int> first;
        std::vector<int> ours;
        for (std::size_t atom = 0; atom < codes.atoms(); ++atom) {
            const auto [found, added] =
                first.emplace(codes.code(atom, radius), static_cast<int>(first.size()));
            ours.push_back(found->second);
        }
        const auto problem = symmetry_problem(ours, entry);
        if (!problem.empty()) {
            problems.push_back(std::string{entry.smiles} + ": " + problem + " (ARISE " +
                               join(ours) + ", RDKit " + join(entry.classes) + ")");
        }
    }
    expect_no_disagreements(problems, checked);
}

// Column names from a "# <prefix> a b c" header line.
std::vector<std::string_view> header_names(std::string_view text, std::string_view prefix) {
    const auto start = text.find(prefix);
    if (start == std::string_view::npos) {
        return {};
    }
    text = text.substr(start + prefix.size());
    return split(text.substr(0, text.find('\n')), ' ');
}

// Signed-off differences from tests/data/reference/known_differences.tsv (columns: source,
// molecule, check, reason; docs/chem_group_definitions.md summarises them). Each row must
// still be a disagreement, so fixed cases cannot linger in the list.
class KnownDifferences {
public:
    explicit KnownDifferences(std::string_view source) {
        for (const auto line : data_lines(known_differences_text())) {
            const auto fields = split(line, '\t');
            if (fields.size() != 4) {
                ADD_FAILURE() << "malformed known difference: " << line;
            } else if (fields[0] == source) {
                unused_.insert({std::string{fields[1]}, std::string{fields[2]}});
            }
        }
        all_ = unused_;
    }

    // Whether {molecule, check} is listed; marks it as used.
    bool contains(const std::string& molecule, std::string_view check) {
        const std::pair<std::string, std::string> key{molecule, std::string{check}};
        unused_.erase(key);
        return all_.contains(key);
    }

    // Listed differences that no longer disagree.
    [[nodiscard]] std::vector<std::string> stale() const {
        std::vector<std::string> rows;
        for (const auto& [molecule, check] : unused_) {
            rows.push_back(molecule);
            rows.back().append(" ").append(check).append(" is listed but now agrees");
        }
        return rows;
    }

private:
    std::set<std::pair<std::string, std::string>> all_;
    std::set<std::pair<std::string, std::string>> unused_;
};

// RDKit fragments whose published definition (RDKit's FragmentDescriptors.csv) matches the
// sum of these ARISE groups. Fragments without an equivalent are not compared; ChEBI covers
// those groups.
struct FragmentCheck {
    std::string_view fragment;
    std::vector<Group> groups;
};

const std::vector<FragmentCheck>& fragment_checks() {
    static const std::vector<FragmentCheck> checks{
        {.fragment = "fr_ketone", .groups = {Group::Ketone}},
        {.fragment = "fr_aldehyde", .groups = {Group::Aldehyde}},
        {.fragment = "fr_COO2", .groups = {Group::CarboxylicAcid}},
        {.fragment = "fr_ester", .groups = {Group::CarboxylicEster}},
        {.fragment = "fr_Al_OH", .groups = {Group::Alcohol, Group::Enol}},
        {.fragment = "fr_phenol", .groups = {Group::Phenol}},
        {.fragment = "fr_nitrile", .groups = {Group::Nitrile}},
        {.fragment = "fr_urea", .groups = {Group::Urea}},
        {.fragment = "fr_benzene", .groups = {Group::BenzeneRing}},
        {.fragment = "fr_pyridine", .groups = {Group::PyridineRing}},
        {.fragment = "fr_furan", .groups = {Group::FuranRing}},
        {.fragment = "fr_thiophene", .groups = {Group::ThiopheneRing}},
        {.fragment = "fr_methoxy", .groups = {Group::Methoxy}},
    };
    return checks;
}

// The fragment checks one oracle molecule fails (and that are not signed-off differences),
// as " <fragment> <ARISE>/<RDKit>" items.
std::string fragment_differences(const arise::chem::Molecule& molecule, const OracleEntry& entry,
                                 const std::vector<std::string_view>& names,
                                 KnownDifferences& known) {
    std::string differences;
    for (const auto& check : fragment_checks()) {
        const auto column = std::find(names.begin(), names.end(), check.fragment);
        if (column == names.end()) {
            ADD_FAILURE() << check.fragment << " missing from the oracle";
            continue;
        }
        const int theirs = entry.fragments[static_cast<std::size_t>(column - names.begin())];
        int ours = 0;
        for (const auto group : check.groups) {
            ours += arise::chem::count_group(molecule, group);
        }
        if (ours != theirs && !known.contains(std::string{entry.smiles}, check.fragment)) {
            differences.append(" ")
                .append(check.fragment)
                .append(" ")
                .append(std::to_string(ours))
                .append("/")
                .append(std::to_string(theirs));
        }
    }
    return differences;
}

TEST(Reference, GroupCountsMatchRdkitFragments) {
    const auto names = header_names(rdkit_oracle_text(), "# fragments: ");
    ASSERT_FALSE(names.empty()) << "oracle has no '# fragments:' line";
    KnownDifferences known{"rdkit"};
    std::vector<std::string> problems;
    std::size_t checked = 0;
    for (const auto& entry : oracle()) {
        const auto molecule = arise::chem::parse_smiles(entry.smiles);
        if (entry.aromaticity_differs || !molecule.ok()) {
            continue;
        }
        ASSERT_EQ(entry.fragments.size(), names.size()) << entry.smiles;
        ++checked;
        const auto differences = fragment_differences(molecule.value(), entry, names, known);
        if (!differences.empty()) {
            problems.push_back(std::string{entry.smiles} + " (ARISE/RDKit):" + differences);
        }
    }
    const auto stale = known.stale();
    problems.insert(problems.end(), stale.begin(), stale.end());
    expect_no_disagreements(problems, checked);
}

// ---- ChEBI curated classes -------------------------------------------------------------

// docs/chem_group_definitions.md: each ChEBI class and the ARISE groups that satisfy it.
// Where ChEBI's class contains several ARISE groups, finding any one of them counts (user
// decision 2026-10-31): ChEBI files carbamate and carbonate esters under carboxylic esters,
// and pyridones under pyridines. ChEBI's ring classes are skeleton classes that include
// non-aromatic rings, so they are checked only where RDKit sees the aromatic ring
// (`rdkit_ring`, a column of the file's "# rings:" line).
struct ChebiCheck {
    int chebi = 0;
    std::vector<Group> groups;
    std::string_view rdkit_ring;
};

const std::vector<ChebiCheck>& chebi_checks() {
    static const std::vector<ChebiCheck> checks{
        {.chebi = 33575, .groups = {Group::CarboxylicAcid}, .rdkit_ring = {}},
        {.chebi = 17478, .groups = {Group::Aldehyde}, .rdkit_ring = {}},
        {.chebi = 17087, .groups = {Group::Ketone}, .rdkit_ring = {}},
        {
            .chebi = 33308,
            .groups = {Group::CarboxylicEster, Group::CarbamateEster, Group::CarbonateEster},
            .rdkit_ring = {},
        },
        {.chebi = 46722, .groups = {Group::CarbonateEster}, .rdkit_ring = {}},
        {.chebi = 35873, .groups = {Group::CarboxylicAnhydride}, .rdkit_ring = {}},
        {.chebi = 37622, .groups = {Group::Carboxamide}, .rdkit_ring = {}},
        {.chebi = 23003, .groups = {Group::CarbamateEster}, .rdkit_ring = {}},
        {.chebi = 47857, .groups = {Group::Urea}, .rdkit_ring = {}},
        {.chebi = 30879, .groups = {Group::Alcohol}, .rdkit_ring = {}},
        {.chebi = 33823, .groups = {Group::Enol}, .rdkit_ring = {}},
        {.chebi = 33853, .groups = {Group::Phenol}, .rdkit_ring = {}},
        {.chebi = 38183, .groups = {Group::Pyridone}, .rdkit_ring = {}},
        {.chebi = 25698, .groups = {Group::Ether}, .rdkit_ring = {}},
        {.chebi = 32952, .groups = {Group::Amine}, .rdkit_ring = {}},
        {.chebi = 35358, .groups = {Group::Sulfonamide}, .rdkit_ring = {}},
        {.chebi = 24631, .groups = {Group::Hydrazine}, .rdkit_ring = {}},
        {.chebi = 24709, .groups = {Group::Hydroxylamine}, .rdkit_ring = {}},
        {.chebi = 24783, .groups = {Group::Imine}, .rdkit_ring = {}},
        {.chebi = 25750, .groups = {Group::Oxime}, .rdkit_ring = {}},
        {.chebi = 18379, .groups = {Group::Nitrile}, .rdkit_ring = {}},
        {.chebi = 78840, .groups = {Group::Alkene}, .rdkit_ring = {}},
        {.chebi = 22712, .groups = {Group::BenzeneRing}, .rdkit_ring = "fr_benzene"},
        {
            .chebi = 26421,
            .groups = {Group::PyridineRing, Group::Pyridone},
            .rdkit_ring = "fr_pyridine",
        },
        {.chebi = 24129, .groups = {Group::FuranRing}, .rdkit_ring = "fr_furan"},
        {.chebi = 26455, .groups = {Group::PyrroleRing}, .rdkit_ring = "pyrrole_ring"},
        {.chebi = 26961, .groups = {Group::ThiopheneRing}, .rdkit_ring = "fr_thiophene"},
        // Methoxy has no ChEBI class; two narrower classes each imply it (2026-11-22).
        {.chebi = 25248, .groups = {Group::Methoxy}, .rdkit_ring = {}},
        {.chebi = 51683, .groups = {Group::Methoxy}, .rdkit_ring = {}},
    };
    return checks;
}

TEST(Reference, ChebiChecksCoverEveryGroup) {
    std::set<int> classes;
    std::set<Group> groups;
    for (const auto& check : chebi_checks()) {
        classes.insert(check.chebi);
        groups.insert(check.groups.begin(), check.groups.end());
    }
    EXPECT_EQ(classes.size(), chebi_checks().size());  // each class once
    EXPECT_EQ(groups.size(), arise::chem::kAllGroups.size());
}

// The signed-off group table of docs/chem_group_definitions.md: row number (the Group's
// position in kAllGroups, from 1), group name and the "CHEBI:<id> <name>" items of its
// ChEBI cell (several, separated by "; ", where narrower classes each imply the group).
struct ChebiItem {
    int chebi = 0;
    std::string_view name;
};

struct DefinitionRow {
    std::string_view group;
    std::vector<ChebiItem> classes;
};

std::map<int, DefinitionRow> definition_rows() {
    std::map<int, DefinitionRow> rows;
    for (const auto line : split(group_definitions_text(), '\n')) {
        const auto cells = split(line, '|');
        if (cells.size() != 9) {
            continue;  // not a row of the 7-column groups table
        }
        const auto number = integers(trim(cells[1]));
        const auto chebi = trim(cells[6]);
        if (number.size() != 1 || !chebi.starts_with("CHEBI:")) {
            continue;  // header or separator row
        }
        DefinitionRow row{.group = trim(cells[2]), .classes = {}};
        for (const auto item : split_on(chebi, "; ")) {
            const auto space = item.find(' ');
            const auto id = integers(item.substr(6, space - 6));
            row.classes.push_back({
                .chebi = id.size() == 1 && item.starts_with("CHEBI:") ? id.front() : -1,
                .name =
                    space == std::string_view::npos ? std::string_view{} : item.substr(space + 1),
            });
        }
        rows[number.front()] = row;
    }
    return rows;
}

// ChEBI's own name of each class, as the builder read it from the ChEBI ontology
// ("# class <id>: <name>" header lines of chebi_classes.tsv).
std::map<int, std::string_view> chebi_names() {
    constexpr std::string_view kPrefix = "# class ";
    std::map<int, std::string_view> names;
    for (const auto line : split(chebi_text(), '\n')) {
        const auto colon = line.find(": ");
        if (!line.starts_with(kPrefix) || colon == std::string_view::npos) {
            continue;
        }
        const auto id = integers(line.substr(kPrefix.size(), colon - kPrefix.size()));
        if (id.size() == 1) {
            names[id.front()] = line.substr(colon + 2);
        }
    }
    return names;
}

// What is wrong with the ChEBI classes of `group` (row `number` of the doc table); empty if
// nothing. The class IDs are typed twice by hand (the C++ table and the doc), and the doc
// pairs each with a name, so a typo in any of them disagrees with ChEBI's ontology.
std::string chebi_class_problem(Group group, const DefinitionRow& row,
                                const std::map<int, std::string_view>& names) {
    std::string problem;
    if (!lowercase(row.group).starts_with(arise::chem::to_string(group))) {
        problem.append(" doc row names ").append(row.group);
    }
    std::vector<int> ours;
    for (const auto& check : chebi_checks()) {
        if (check.groups.front() == group) {
            ours.push_back(check.chebi);
        }
    }
    std::vector<int> documented;
    for (const auto& item : row.classes) {
        documented.push_back(item.chebi);
        const auto name = names.find(item.chebi);
        if (name == names.end() || name->second != item.name) {
            problem.append(" doc says CHEBI:")
                .append(std::to_string(item.chebi))
                .append(" is '")
                .append(item.name)
                .append("', ChEBI says '")
                .append(name == names.end() ? std::string_view{"(not listed)"} : name->second)
                .append("'");
        }
    }
    if (ours != documented) {
        problem.append(" C++ and doc ChEBI IDs differ");
    }
    return problem;
}

TEST(Reference, ChebiClassIdsMatchTheSignedOffDefinitionsAndChebiNames) {
    const auto rows = definition_rows();
    const auto names = chebi_names();
    ASSERT_EQ(rows.size(), arise::chem::kAllGroups.size());
    EXPECT_EQ(names.size(), chebi_checks().size());
    for (std::size_t i = 0; i < arise::chem::kAllGroups.size(); ++i) {
        const auto group = arise::chem::kAllGroups[i];
        const auto row = rows.find(static_cast<int>(i) + 1);
        ASSERT_NE(row, rows.end()) << "doc has no row " << i + 1;
        EXPECT_EQ(chebi_class_problem(group, row->second, names), "")
            << arise::chem::to_string(group);
    }
}

// Whether `text` has the shape of a standard InChIKey: 14 letters, '-', 10 letters, '-', 1.
bool is_inchikey(std::string_view text) {
    constexpr std::string_view kShape = "AAAAAAAAAAAAAA-AAAAAAAAAA-A";
    if (text.size() != kShape.size()) {
        return false;
    }
    for (std::size_t i = 0; i < text.size(); ++i) {
        const bool letter = text[i] >= 'A' && text[i] <= 'Z';
        if (kShape[i] == '-' ? text[i] != '-' : !letter) {
            return false;
        }
    }
    return true;
}

// Ring checks that are not one of RDKit's published fr_* fragments: patterns ARISE's
// checks wrote themselves.
std::set<std::string_view> unpublished_ring_patterns() {
    std::set<std::string_view> patterns;
    for (const auto& check : chebi_checks()) {
        if (!check.rdkit_ring.empty() && !check.rdkit_ring.starts_with("fr_")) {
            patterns.insert(check.rdkit_ring);
        }
    }
    return patterns;
}

// What is wrong with a 'pubchem' row (columns: source, InChI, pattern, reason naming the
// PubChem CID and InChIKey); empty if nothing.
std::string_view pubchem_row_problem(const std::vector<std::string_view>& fields,
                                     const std::set<std::string_view>& patterns) {
    if (!patterns.contains(fields[2])) {
        return "no check uses the pattern";
    }
    if (!fields[1].starts_with("InChI=1S/")) {
        return "molecule is not a standard InChI";
    }
    const auto key = fields[3].find("InChIKey ");
    if (key == std::string_view::npos || !is_inchikey(fields[3].substr(key + 9, 27))) {
        return "reason names no InChIKey";
    }
    if (fields[3].find("PubChem CID ") == std::string_view::npos) {
        return "reason names no PubChem CID";
    }
    return {};
}

TEST(Reference, RingPatternsWithoutAnRdkitFragmentArePubChemCompounds) {
    // A ring pattern ARISE's checks wrote themselves must be tied in known_differences.tsv to
    // the PubChem compound it encodes: its InChI and InChIKey, as PubChem gives them
    // (scripts/build_reference_sets.py re-checks both against PubChem and RDKit).
    const auto patterns = unpublished_ring_patterns();
    EXPECT_EQ(patterns, (std::set<std::string_view>{"pyrrole_ring"}));
    std::multiset<std::string_view> backed;
    for (const auto line : data_lines(known_differences_text())) {
        const auto fields = split(line, '\t');
        if (fields.size() == 4 && fields[0] == "pubchem") {
            EXPECT_EQ(pubchem_row_problem(fields, patterns), "") << line;
            backed.insert(fields[2]);
        }
    }
    EXPECT_EQ(backed, (std::multiset<std::string_view>{patterns.begin(), patterns.end()}));
}

// Whether RDKit sees the aromatic ring `check` needs (always true for non-ring classes).
bool rdkit_sees_ring(const ChebiCheck& check, const std::vector<std::string_view>& rings,
                     const std::vector<int>& ring_counts) {
    if (check.rdkit_ring.empty()) {
        return true;
    }
    const auto column = std::find(rings.begin(), rings.end(), check.rdkit_ring);
    EXPECT_NE(column, rings.end()) << check.rdkit_ring;
    return column != rings.end() &&
           ring_counts[static_cast<std::size_t>(column - rings.begin())] > 0;
}

// The ChEBI classes on one line of chebi_classes.tsv that ARISE does not find (and that are
// not signed-off differences), as " CHEBI:<id> (<group>)" items.
std::string missing_chebi_classes(const arise::chem::Molecule& molecule, const std::string& id,
                                  std::string_view classes, const std::vector<int>& ring_counts,
                                  const std::vector<std::string_view>& rings,
                                  KnownDifferences& known) {
    std::string missing;
    for (const int cls : integers(classes)) {
        const auto check = std::find_if(chebi_checks().begin(), chebi_checks().end(),
                                        [&](const ChebiCheck& c) { return c.chebi == cls; });
        if (check == chebi_checks().end()) {
            ADD_FAILURE() << "unknown ChEBI class " << cls;
            continue;
        }
        if (!rdkit_sees_ring(*check, rings, ring_counts)) {
            continue;  // a non-aromatic member of a ChEBI skeleton class
        }
        const bool found =
            std::any_of(check->groups.begin(), check->groups.end(),
                        [&](Group group) { return arise::chem::count_group(molecule, group) > 0; });
        if (!found && !known.contains(id, std::to_string(cls))) {
            missing.append(" CHEBI:")
                .append(std::to_string(cls))
                .append(" (")
                .append(arise::chem::to_string(check->groups.front()))
                .append(")");
        }
    }
    return missing;
}

TEST(Reference, FindsEveryGroupChebiAsserts) {
    // ChEBI's annotation is incomplete, so only asserted classes are checked: when ChEBI
    // places a molecule in a class, ARISE must find one of the class's groups.
    const auto rings = header_names(chebi_text(), "# rings: ");
    ASSERT_FALSE(rings.empty()) << "ChEBI file has no '# rings:' line";
    KnownDifferences known{"chebi"};
    std::vector<std::string> problems;
    std::size_t checked = 0;
    for (const auto line : data_lines(chebi_text())) {
        const auto fields = split(line, '\t');
        if (fields.size() != 4) {
            ADD_FAILURE() << "malformed ChEBI line: " << line;
            continue;
        }
        const std::string id{fields[0]};
        const auto ring_counts = integers(fields[3]);
        ASSERT_EQ(ring_counts.size(), rings.size()) << line;
        const auto molecule = arise::chem::parse_smiles(fields[1]);
        ++checked;
        const std::string label = "CHEBI:" + id + " " + std::string{fields[1]};
        if (!molecule.ok()) {
            problems.push_back(label + ": " + molecule.error().message);
            continue;
        }
        const auto missing =
            missing_chebi_classes(molecule.value(), id, fields[2], ring_counts, rings, known);
        if (!missing.empty()) {
            problems.push_back(label);
            problems.back().append(": ChEBI says").append(missing);
        }
    }
    const auto stale = known.stale();
    problems.insert(problems.end(), stale.begin(), stale.end());
    EXPECT_GT(checked, 1000U);
    expect_no_disagreements(problems, checked);
}

// ---- nmrshiftdb2 experimental 13C assignments ------------------------------------------

// One line of nmrshiftdb2_13c_sample.tsv: per atom, the assigned peak, -1 for a carbon
// the database does not list, -2 for a non-carbon.
struct Assigned {
    std::string_view id;
    std::string_view smiles;
    std::vector<int> peaks;
};

std::vector<Assigned> assigned_spectra() {
    std::vector<Assigned> spectra;
    for (const auto line : data_lines(nmrshiftdb_text())) {
        const auto fields = split(line, '\t');
        if (fields.size() != 3) {
            ADD_FAILURE() << "malformed nmrshiftdb2 line: " << line;
            continue;
        }
        std::vector<int> peaks;
        for (const auto mark : split(fields[2], ' ')) {
            if (mark == ".") {
                peaks.push_back(-2);  // not carbon
            } else if (mark == "-") {
                peaks.push_back(-1);  // carbon not listed
            } else {
                peaks.push_back(integers(mark).front());
            }
        }
        spectra.push_back(Assigned{.id = fields[0], .smiles = fields[1], .peaks = peaks});
    }
    return spectra;
}

TEST(Reference, EquivalentCarbonsNeverHaveDifferentExperimentalShifts) {
    // If ARISE calls two listed carbons equivalent even after every split NMR may show
    // (nmr_equivalence().most), they must sit on the same peak: equivalent nuclei have
    // identical shifts. The converse is not required: carbons can overlap by accident.
    std::vector<std::string> problems;
    const auto spectra = assigned_spectra();
    for (const auto& spectrum : spectra) {
        const auto molecule = arise::chem::parse_smiles(spectrum.smiles);
        if (!molecule.ok()) {
            problems.push_back(std::string{spectrum.id} + ": " + molecule.error().message);
            continue;
        }
        const auto classes = arise::chem::nmr_equivalence(molecule.value()).most;
        std::map<std::size_t, int> peak_of_class;
        for (std::size_t i = 0; i < spectrum.peaks.size(); ++i) {
            if (spectrum.peaks[i] < 0) {
                continue;
            }
            const auto [it, inserted] = peak_of_class.emplace(classes[i], spectrum.peaks[i]);
            if (!inserted && it->second != spectrum.peaks[i]) {
                problems.push_back(std::string{spectrum.id} + " " + std::string{spectrum.smiles} +
                                   ": atom " + std::to_string(i) +
                                   " is equivalent to an atom on peak " +
                                   std::to_string(it->second) + " but sits on peak " +
                                   std::to_string(spectrum.peaks[i]));
                break;
            }
        }
    }
    expect_no_disagreements(problems, spectra.size());
}

TEST(Reference, ReportsUnlistedCarbonsWithoutAListedEquivalent) {
    // Assumes the database lists one atom per carbon environment (not verified, which is
    // one reason this check only reports). A carbon that is not listed should then be
    // equivalent to a listed one; if ARISE gives it a class of its own, either ARISE
    // failed to see a symmetry or the database left a peak unassigned.
    std::vector<std::string> problems;
    const auto spectra = assigned_spectra();
    for (const auto& spectrum : spectra) {
        const auto molecule = arise::chem::parse_smiles(spectrum.smiles);
        if (!molecule.ok()) {
            continue;  // reported by the test above
        }
        const auto classes = arise::chem::nmr_equivalence(molecule.value()).fewest;
        std::map<std::size_t, bool> listed;
        for (std::size_t i = 0; i < spectrum.peaks.size(); ++i) {
            if (spectrum.peaks[i] >= 0) {
                listed[classes[i]] = true;
            }
        }
        for (std::size_t i = 0; i < spectrum.peaks.size(); ++i) {
            if (spectrum.peaks[i] == -1 && !listed[classes[i]]) {
                problems.push_back(std::string{spectrum.id} + " " + std::string{spectrum.smiles} +
                                   ": carbon " + std::to_string(i) + " has no listed equivalent");
                break;
            }
        }
    }
    // Report-only: unassigned peaks in the database make this noisy (plan 3a-eq).
    std::cout << "[ reference ] " << problems.size() << " of " << spectra.size()
              << " spectra have an unlisted carbon without a listed equivalent\n";
    for (std::size_t i = 0; i < problems.size() && i < 10; ++i) {
        std::cout << "  " << problems[i] << "\n";
    }
}

// ---- Provenance: hand-typed values held to machine-read sources ------------------------

// Whether ARISE accepts `smiles` as a candidate structure (parses, closed shell, neutral).
bool arise_accepts(std::string_view smiles) {
    const auto molecule = arise::chem::parse_smiles(smiles);
    return molecule.ok() && !arise::chem::structure_issue(molecule.value()).has_value();
}

// Measurement rows of measurements.tsv whose first column is `kind`.
std::vector<std::vector<std::string_view>> measurements(std::string_view kind) {
    std::vector<std::vector<std::string_view>> rows;
    for (const auto line : data_lines(measurements_text())) {
        auto fields = split(line, '\t');
        if (fields.front() == kind) {
            rows.push_back(std::move(fields));
        }
    }
    return rows;
}

double decimal(std::string_view text) {
    const auto parsed = arise::io::parse_decimal(text);
    EXPECT_TRUE(parsed.ok()) << text;
    return parsed.ok() ? parsed.value() : 0.0;
}

// Whether a measured shift range ("shift-range", nucleus, low, high) lies inside ARISE's
// plausibility window for that nucleus; empty if it does.
std::string window_problem(const std::vector<std::string_view>& range) {
    const bool carbon = range[1] == "13C";
    if (!carbon && range[1] != "1H") {
        return "unknown nucleus " + std::string{range[1]};
    }
    const double low =
        carbon ? arise::io::kMinCarbonShift.value() : arise::io::kMinProtonShift.value();
    const double high =
        carbon ? arise::io::kMaxCarbonShift.value() : arise::io::kMaxProtonShift.value();
    if (decimal(range[2]) < low || decimal(range[3]) > high) {
        return std::string{range[1]} + " window " + std::to_string(low) + ".." +
               std::to_string(high) + " misses measured " + std::string{range[2]} + ".." +
               std::string{range[3]};
    }
    return {};
}

// ARISE's own Hill formula of `molecule`: element symbols with counts, hydrogens from each
// heavy atom's hydrogen_count (which includes bonded explicit [H] atoms).
std::string hill_formula(const arise::chem::Molecule& molecule) {
    std::map<std::string, int> counts;
    for (std::size_t atom = 0; atom < molecule.atoms().size(); ++atom) {
        const auto element = molecule.atoms()[atom].element;
        if (element == arise::chem::Element::H) {
            continue;
        }
        ++counts[std::string{arise::chem::symbol(element)}];
        counts["H"] += molecule.hydrogen_count(atom);
    }
    std::string text;
    for (const auto& [symbol, count] : counts) {
        if (count > 0) {
            text += symbol + std::to_string(count);
        }
    }
    const auto formula = arise::core::Formula::parse(text);
    EXPECT_TRUE(formula) << text;
    return formula ? formula.value().hill() : text;
}

// Records per formula in the 13C extract, by ARISE's reader.
std::map<std::string, int> extract_formulas() {
    const std::string extract = arise::test::join_chunks(arise::test::kNmrshiftdbAllChunks);
    std::map<std::string, int> counts;
    for (const auto& record : arise::tools::parse_shift_extract(extract)) {
        const auto molecule = arise::chem::parse_smiles(record.smiles);
        EXPECT_TRUE(molecule) << record.id;
        if (molecule) {
            ++counts[hill_formula(molecule.value())];
        }
    }
    return counts;
}

// tests/data/benchmark/formula_order.tsv (the P2b rule, 2026-12-06) lists exactly the extract's
// formulas with at least min_records records, except the tuning formulas (those with a
// tests/data/pubchem_<formula>.csv, named in its header), each once and with its record count
// as ARISE counts it, independently of the builder's RDKit.
// What formula_order.tsv says: its rule's minimum record count, the tuning formulas named
// in its header, and each listed formula with its record count.
struct FormulaOrder {
    int min_records = 0;
    std::set<std::string> tuning;
    std::map<std::string, int> listed;
};

// Reads a header line of formula_order.tsv: the rule line and the tuning formulas.
void read_order_header(std::string_view line, FormulaOrder& order) {
    if (line.starts_with("# rule\t")) {
        const auto fields = split(line, '\t');
        ASSERT_GE(fields.size(), 2U) << line;
        ASSERT_TRUE(fields[1].starts_with("min_records=")) << line;
        order.min_records = std::stoi(std::string{fields[1].substr(12)});
    } else if (line.starts_with("# except the tuning formulas (")) {
        for (const auto formula : split(line.substr(30, line.find(')') - 30), ' ')) {
            order.tuning.emplace(formula);
        }
    }
}

// Reads a data line of formula_order.tsv; `position` counts the data lines.
void read_order_entry(std::string_view line, FormulaOrder& order, std::size_t& position) {
    const auto fields = split(line, '\t');
    ASSERT_EQ(fields.size(), 3U) << line;
    EXPECT_EQ(std::stoul(std::string{fields[0]}), ++position) << line;
    const bool added =
        order.listed.emplace(std::string{fields[1]}, std::stoi(std::string{fields[2]})).second;
    EXPECT_TRUE(added) << "listed twice: " << line;
}

TEST(Provenance, BenchmarkFormulaOrderListsEveryEligibleFormula) {
#ifdef __EMSCRIPTEN__
    GTEST_SKIP() << "measured natively over the full extract; far slower under wasm checks";
#endif
    const std::string text = arise::test::join_chunks(arise::test::kBenchmarkFormulaOrderChunks);
    FormulaOrder order;
    std::size_t position = 0;
    for (const auto line : split(text, '\n')) {
        if (line.starts_with('#')) {
            read_order_header(line, order);
        } else if (!line.empty()) {
            read_order_entry(line, order, position);
        }
    }
    ASSERT_GT(order.min_records, 0);
    EXPECT_EQ(order.tuning.size(), 8U);
    std::map<std::string, int> eligible;
    for (const auto& [formula, count] : extract_formulas()) {
        if (count >= order.min_records && !order.tuning.contains(formula)) {
            eligible.emplace(formula, count);
        }
    }
    EXPECT_EQ(order.listed, eligible);
    EXPECT_GT(order.listed.size(), 600U);
}

TEST(Provenance, ShiftWindowsContainEveryShiftListedInNmrshiftdb) {
    // The plausibility windows are conventions; they must at least admit every shift
    // nmrshiftdb2 lists for an in-scope molecule (measured by the builder).
    const auto ranges = measurements("shift-range");
    ASSERT_EQ(ranges.size(), 2U);
    for (const auto& range : ranges) {
        EXPECT_EQ(window_problem(range), "");
    }
}

TEST(Provenance, DocumentedOximeShiftsAreTheMeasuredOnes) {
    // docs/chem_group_definitions.md quotes the C=N measurement that decided "no oxime
    // ether group"; its table rows must be exactly the builder's output.
    const auto rows = measurements("cn-shift");
    ASSERT_EQ(rows.size(), 2U);
    for (const auto& row : rows) {
        std::string expected = "| ";
        expected.append(row[1]).append(" | ").append(row[2]).append(" | ").append(row[3]);
        expected.append(" | ").append(row[4]).append("–").append(row[5]).append(" |");
        EXPECT_NE(group_definitions_text().find(expected), std::string::npos)
            << "doc lacks the measured row: " << expected;
    }
}

// "1234567" -> "1,234,567", as the doc writes counts.
std::string with_thousands(std::size_t value) {
    std::string digits = std::to_string(value);
    for (auto i = static_cast<std::ptrdiff_t>(digits.size()) - 3; i > 0; i -= 3) {
        digits.insert(static_cast<std::size_t>(i), ",");
    }
    return digits;
}

std::string_view source_label(std::string_view source) {
    if (source == "rdkit") {
        return "RDKit";
    }
    if (source == "chebi") {
        return "ChEBI";
    }
    if (source == "spec") {
        return "chem tests";
    }
    if (source == "valence") {
        return "valence probes";
    }
    if (source == "holdout") {
        return "hold-out";
    }
    if (source == "bmrb") {
        return "BMRB";
    }
    if (source == "proton") {
        return "RDKit (1H)";
    }
    return source == "pubchem" ? std::string_view{"PubChem"} : source;
}

// Rows per "source category" of known_differences.tsv, as the doc's table rows
// "| category | count | Source |".
std::set<std::string> known_difference_rows() {
    std::map<std::pair<std::string_view, std::string_view>, int> counts;
    for (const auto line : data_lines(known_differences_text())) {
        const auto fields = split(line, '\t');
        if (fields.size() == 4) {
            ++counts[{fields[0], fields[3].substr(0, fields[3].find(':'))}];
        }
    }
    std::set<std::string> rows;
    for (const auto& [key, count] : counts) {
        std::string row = "| ";
        row.append(key.second).append(" | ").append(std::to_string(count)).append(" | ");
        rows.insert(row.append(source_label(key.first)).append(" |"));
    }
    return rows;
}

// The doc's rows of the known-differences category table (first three cells).
std::set<std::string> documented_difference_rows() {
    const std::string_view text = group_definitions_text();
    const auto start = text.find("## Known differences");
    const auto end = text.find("\n## ", start + 1);
    std::set<std::string> rows;
    for (const auto line : split(text.substr(start, end - start), '\n')) {
        const auto cells = split(line, '|');
        if (cells.size() == 6 && !integers(trim(cells[2])).empty() &&
            trim(cells[2]).find_first_not_of("0123456789") == std::string_view::npos) {
            std::string row = "| ";
            row.append(trim(cells[1])).append(" | ").append(trim(cells[2])).append(" | ");
            rows.insert(row.append(trim(cells[3])).append(" |"));
        }
    }
    return rows;
}

TEST(Provenance, DocumentedCountsAreTheDataFilesCounts) {
    EXPECT_EQ(documented_difference_rows(), known_difference_rows());
    const auto chebi = data_lines(chebi_text()).size();
    const auto candidates = oracle().size();
    const std::string_view text = group_definitions_text();
    EXPECT_NE(text.find(with_thousands(chebi) + " molecules"), std::string_view::npos)
        << "doc should say " << with_thousands(chebi) << " molecules";
    EXPECT_NE(text.find(with_thousands(candidates) + " PubChem candidates"), std::string_view::npos)
        << "doc should say " << with_thousands(candidates) << " PubChem candidates";
}

// What disagrees between ARISE and RDKit on one valence probe (empty if nothing).
std::string valence_problem(const std::vector<std::string_view>& fields) {
    const bool rdkit_accepts = fields[1] == "ok";
    if (arise_accepts(fields[0]) != rdkit_accepts) {
        return rdkit_accepts ? "accept" : "reject";
    }
    if (!rdkit_accepts) {
        return {};
    }
    const auto molecule = arise::chem::parse_smiles(fields[0]);
    const auto expected = integers(fields[2]);
    return molecule.value().hydrogen_count(0) == expected.front() ? std::string{} : "hydrogens";
}

TEST(Provenance, ValencesMatchRdkitOnRuleGeneratedProbes) {
    // ARISE's normal valences (implicit hydrogens; radical and unusual-valence rejection)
    // against RDKit on every element with 0-6 neighbours, generated by rule in the builder.
    KnownDifferences known{"valence"};
    std::vector<std::string> problems;
    std::size_t checked = 0;
    for (const auto line : data_lines(valence_probes_text())) {
        const auto fields = split(line, '\t');
        ASSERT_EQ(fields.size(), 3U) << line;
        ++checked;
        const auto problem = valence_problem(fields);
        if (!problem.empty() && !known.contains(std::string{fields[0]}, problem)) {
            problems.push_back(std::string{fields[0]} + ": RDKit " + std::string{fields[1]} + " " +
                               std::string{fields[2]} + ", differs in " + problem);
        }
    }
    const auto stale = known.stale();
    problems.insert(problems.end(), stale.begin(), stale.end());
    EXPECT_GT(checked, 300U);
    expect_no_disagreements(problems, checked);
}

TEST(Provenance, DegreesOfUnsaturationMatchRdkitRingsAndPiBonds) {
    KnownDifferences known{"dou"};
    std::vector<std::string> problems;
    std::size_t checked = 0;
    for (const auto line : data_lines(dou_checks_text())) {
        const auto fields = split(line, '\t');
        ASSERT_EQ(fields.size(), 2U) << line;
        const auto formula = arise::core::Formula::parse(fields[0]);
        ASSERT_TRUE(formula.ok()) << line;
        ++checked;
        const auto dou = formula.value().degrees_of_unsaturation();
        const bool same = dou.ok() && dou.value() == integers(fields[1]).front();
        if (!same && !known.contains(std::string{fields[0]}, fields[1])) {
            problems.push_back(std::string{line} + ": ARISE " +
                               (dou.ok() ? std::to_string(dou.value()) : dou.error().message));
        }
    }
    const auto stale = known.stale();
    problems.insert(problems.end(), stale.begin(), stale.end());
    EXPECT_GT(checked, 1000U);
    expect_no_disagreements(problems, checked);
}

// What disagrees between ARISE and RDKit on one spec SMILES RDKit accepts: "accept",
// "hydrogens", "symmetry" or the fragments that differ (empty if nothing).
std::string spec_problem(const OracleEntry& entry, const std::vector<std::string_view>& names,
                         KnownDifferences& known) {
    if (!arise_accepts(entry.smiles)) {
        return "accept";
    }
    const auto molecule = arise::chem::parse_smiles(entry.smiles).value();
    std::vector<int> hydrogens;
    for (std::size_t i = 0; i < molecule.atoms().size(); ++i) {
        hydrogens.push_back(molecule.hydrogen_count(i));
    }
    if (hydrogens != entry.hydrogens) {
        return "hydrogens";
    }
    if (entry.aromaticity_differs) {
        return {};
    }
    std::vector<int> classes;
    for (const auto cls : arise::chem::symmetry_classes(molecule)) {
        classes.push_back(static_cast<int>(cls));
    }
    if (!symmetry_problem(classes, entry).empty()) {
        return "symmetry";
    }
    return fragment_differences(molecule, entry, names, known);
}

// The disagreement on one line of spec_rdkit_oracle.tsv that is not a signed-off
// difference; empty if none.
std::string spec_line_problem(std::string_view line, const std::vector<std::string_view>& names,
                              KnownDifferences& known) {
    const auto fields = split(line, '\t');
    if (fields.size() == 2 && fields[1] == "rejected") {
        const bool listed = known.contains(std::string{fields[0]}, "reject");
        return arise_accepts(fields[0]) && !listed
                   ? std::string{fields[0]} + ": RDKit rejects, ARISE accepts"
                   : std::string{};
    }
    const auto entries = oracle(line);
    if (entries.size() != 1) {
        return "malformed spec line: " + std::string{line};
    }
    const auto& entry = entries.front();
    const auto problem = spec_problem(entry, names, known);
    if (problem.starts_with(' ')) {  // fragment differences, already filtered
        return std::string{entry.smiles} + " (ARISE/RDKit):" + problem;
    }
    if (problem.empty() || known.contains(std::string{entry.smiles}, problem)) {
        return {};
    }
    return std::string{entry.smiles} + ": differs in " + problem;
}

// The character a C++ escape "\c" stands for (only the escapes the tests use matter).
char unescaped(char c) {
    switch (c) {
        case 'n':
            return '\n';
        case 't':
            return '\t';
        case 'r':
            return '\r';
        default:
            return c;
    }
}

// The string literal opening at source[open] (a '"'), escapes resolved, and the index of
// its closing '"'.
std::pair<std::string, std::size_t> read_literal(std::string_view source, std::size_t open) {
    std::string literal;
    std::size_t i = open + 1;
    for (; i < source.size() && source[i] != '"'; ++i) {
        if (source[i] == '\\' && i + 1 < source.size()) {
            ++i;
            literal += unescaped(source[i]);
        } else {
            literal += source[i];
        }
    }
    return {std::move(literal), i};
}

// The string literals of one test source (char literals and line comments skipped).
std::vector<std::string> string_literals(std::string_view source) {
    std::vector<std::string> literals;
    for (std::size_t i = 0; i < source.size(); ++i) {
        if (source.substr(i, 2) == "//") {
            i = std::min(source.find('\n', i), source.size());
        } else if (source[i] == '\'') {
            i += source.substr(i + 1, 1) == "\\" ? 3U : 2U;  // 'x' or '\x'
        } else if (source[i] == '"') {
            auto [literal, close] = read_literal(source, i);
            literals.push_back(std::move(literal));
            i = close;
        }
    }
    return literals;
}

// Whether `word` is written in SMILES: every character is an organic-subset atom (B C N O
// P S F Cl Br I, aromatic b c n o p s), a bracket atom, a digit or a SMILES bond, branch,
// ring or charge symbol, and it uses at least one of = # $ : / \ ( ) [ %.
bool smiles_shaped(std::string_view word) {
    if (word.starts_with('(')) {
        return false;  // prose in parentheses, e.g. "(sp3)"
    }
    constexpr std::string_view kSymbols = "=#$:/\\()%.+-";
    bool atom = false;
    bool punctuation = false;
    for (std::size_t i = 0; i < word.size(); ++i) {
        const char c = word[i];
        if (c == '[') {
            const auto close = word.find(']', i);
            if (close == std::string_view::npos) {
                return false;
            }
            atom = true;
            punctuation = true;
            i = close;
        } else if ((c == 'C' && i + 1 < word.size() && word[i + 1] == 'l') ||
                   (c == 'B' && i + 1 < word.size() && word[i + 1] == 'r')) {
            atom = true;
            ++i;
        } else if (std::string_view{"BCNOPSFIbcnops"}.find(c) != std::string_view::npos) {
            atom = true;
        } else if (std::isdigit(static_cast<unsigned char>(c)) != 0) {
            continue;
        } else if (kSymbols.find(c) != std::string_view::npos) {
            punctuation = punctuation || std::string_view{"+-."}.find(c) == std::string_view::npos;
        } else {
            return false;
        }
    }
    return atom && punctuation;
}

// The words of `text` (split at white space, commas and quotes) that look like a SMILES:
// SMILES-shaped, or read by ARISE as a molecule of two or more atoms.
std::vector<std::string> smiles_like_words(std::string_view text) {
    std::vector<std::string> found;
    std::size_t start = 0;
    while (start < text.size()) {
        const auto end = std::min(text.find_first_of(" \t\r\n,\"", start), text.size());
        const auto word = text.substr(start, end - start);
        start = end + 1;
        if (word.empty()) {
            continue;
        }
        const auto parsed = arise::chem::parse_smiles(word);
        if (smiles_shaped(word) || (parsed && parsed.value().atoms().size() >= 2)) {
            found.emplace_back(word);
        }
    }
    return found;
}

TEST(Provenance, NoTestContainsASmilesLiteral) {
    // The chemist's rule (2026-11-21): every molecule a test uses comes by name from
    // tests/fixtures/test_molecules.hpp (PubChem by CID, a named rule, or the RDKit-checked
    // syntax table), so no SMILES typed by hand can creep into a test.
    // Words that only look like SMILES, with the file allowed to use them and the reason
    // (this file may name them too, here).
    const std::set<std::pair<std::string, std::string>> allowed{
        // The formula reader's hint for "Co2": the message names CO, a formula.
        {"core/formula_test.cpp", "CO"},
        // "H on O/N/S": a message naming the elements O, N or S.
        {"hsqc/bmrb_test.cpp", "O/N/S"},
        // ARISE's hallmark name "C=O carbon" (chem::hallmarks), in a lab window table.
        {"io/window_csv_test.cpp", "C=O"},
        // ARISE's hallmark names: "C=O carbon", "C#N carbon", "O-C carbon (sp3)", ...
        {"filter/groups_test.cpp", "C=O"},
        {"filter/groups_test.cpp", "C#N"},
        {"filter/groups_test.cpp", "O-C"},
        // The same hallmark name in a 1H window row ("O-C carbon (sp3)").
        {"filter/proton_groups_test.cpp", "O-C"},
        // JSON's empty array, in the expected text of the web client's results.
        {"pipeline/json_test.cpp", "[]"},
        {"pipeline/json_test.cpp", ":[]"},
    };
    const auto is_allowed = [&allowed](const std::string& path, const std::string& word) {
        return std::any_of(allowed.begin(), allowed.end(), [&](const auto& entry) {
            return entry.second == word &&
                   (entry.first == path || path == "chem/reference_test.cpp");
        });
    };
    const auto sources = arise::test::join_chunks(arise::test::kSpecSourcesChunks);
    std::size_t files = 0;
    bool saw_reader_tests = false;
    std::string_view rest = sources;
    while (!rest.empty()) {
        const auto start = rest.find("\n## ");
        if (start == std::string_view::npos) {
            break;
        }
        const auto eol = rest.find('\n', start + 1);
        const std::string path{rest.substr(start + 4, eol - start - 4)};
        rest = rest.substr(eol + 1);
        const auto next = rest.find("\n## ");
        const auto body = rest.substr(0, next);
        ++files;
        saw_reader_tests = saw_reader_tests || path == "chem/molecule_test.cpp";
        for (const auto& literal : string_literals(body)) {
            for (const auto& word : smiles_like_words(literal)) {
                if (!is_allowed(path, word)) {
                    ADD_FAILURE() << path << " contains the SMILES-like word \"" << word
                                  << "\"; read the molecule by name (test_molecules.hpp)";
                }
            }
        }
    }
    EXPECT_GT(files, 25U);
    EXPECT_TRUE(saw_reader_tests) << "the embedded test sources lack chem/molecule_test.cpp";
}

TEST(Provenance, HandWrittenSpecMoleculesMatchRdkit) {
    // Every SMILES the hand-written tests read by name (test_compounds.tsv, rule_compounds.tsv,
    // smiles_syntax_cases.tsv): the tests assert ARISE's output, so ARISE agreeing with RDKit
    // checks the hand-written expectations for hydrogens, symmetry and the mapped fragments.
    const auto names = header_names(spec_oracle_text(), "# fragments: ");
    ASSERT_FALSE(names.empty()) << "spec oracle has no '# fragments:' line";
    KnownDifferences known{"spec"};
    std::vector<std::string> problems;
    std::size_t checked = 0;
    for (const auto line : data_lines(spec_oracle_text())) {
        ++checked;
        auto problem = spec_line_problem(line, names, known);
        if (!problem.empty()) {
            problems.push_back(std::move(problem));
        }
    }
    const auto stale = known.stale();
    problems.insert(problems.end(), stale.begin(), stale.end());
    EXPECT_GT(checked, 150U);
    expect_no_disagreements(problems, checked);
}

// ---- PubChem cleaning of charge-separated neutral molecules ----------------------------

// The recorded PubChem formula searches: formula -> CSV text.
std::map<std::string, std::string> pubchem_searches() {
    const auto all = arise::test::join_chunks(arise::test::kPubchemSearchesChunks);
    std::map<std::string, std::string> searches;
    std::string_view rest = all;
    while (rest.starts_with("## ")) {
        const auto eol = rest.find('\n');
        const std::string formula{rest.substr(3, eol - 3)};
        rest = rest.substr(eol + 1);
        const auto next = rest.find("\n## ");
        const auto end = next == std::string_view::npos ? rest.size() : next + 1;
        searches[formula] = std::string{rest.substr(0, end)};
        rest = rest.substr(end);
    }
    return searches;
}

// A removal reason in the oracle's words: duplicates are kept structures.
std::string_view cleaning_verdict(arise::io::RemovalReason reason) {
    if (reason == arise::io::RemovalReason::Mixture) {
        return "mixture";
    }
    return reason == arise::io::RemovalReason::Charged ? "ion" : "kept";
}

// What ARISE's cleaning did with each CID of one search: "mixture", "ion", or "kept"
// (a candidate or a duplicate of one).
std::map<std::string, std::string> arise_cleaning(std::string_view csv) {
    std::map<std::string, std::string> verdicts;
    const auto imported = arise::io::import_pubchem_csv(csv);
    EXPECT_TRUE(imported.ok());
    if (!imported.ok()) {
        return verdicts;
    }
    for (const auto& candidate : imported.value().candidates) {
        verdicts[candidate.name.substr(4)] = "kept";  // name is "CID <n>"
    }
    for (const auto& removal : imported.value().removed) {
        verdicts[std::to_string(removal.cid)] = std::string{cleaning_verdict(removal.reason)};
    }
    return verdicts;
}

TEST(Provenance, PubChemCleaningRemovesExactlyMixturesAndIons) {
    // RDKit's verdict on every recorded record: charge-separated neutral molecules (nitro,
    // N-oxides, zwitterions, isocyanides) are kept; only charges that do not cancel remove.
    std::map<std::string, std::map<std::string, std::string>> ours;
    for (const auto& [formula, csv] : pubchem_searches()) {
        ours[formula] = arise_cleaning(csv);
    }
    std::vector<std::string> problems;
    std::size_t checked = 0;
    const auto oracle_text = arise::test::join_chunks(arise::test::kCleaningOracleChunks);
    for (const auto line : data_lines(oracle_text)) {
        const auto fields = split(line, '\t');
        ASSERT_EQ(fields.size(), 3U) << line;
        ++checked;
        const auto& verdicts = ours[std::string{fields[0]}];
        const auto found = verdicts.find(std::string{fields[1]});
        const std::string arise = found == verdicts.end() ? "missing" : found->second;
        if (fields[2] != "unreadable" && arise != fields[2]) {
            problems.push_back(std::string{fields[0]} + " CID " + std::string{fields[1]} +
                               ": RDKit " + std::string{fields[2]} + ", ARISE " + arise);
        }
    }
    EXPECT_GT(checked, 20000U);
    EXPECT_EQ(ours.size(), 8U);  // seven oracle formulas and the benchmark's (plan 3d)
    expect_no_disagreements(problems, checked);
}

// What is wrong with one named compound (name, CID, formula, SMILES): empty if it is a
// candidate of its formula's recorded search and ARISE accepts its structure.
std::string named_compound_problem(const std::vector<std::string_view>& fields,
                                   const std::map<std::string, std::string>& searches) {
    if (fields.size() != 4) {
        return "malformed";
    }
    const auto search = searches.find(std::string{fields[2]});
    if (search == searches.end()) {
        return "no recorded search for " + std::string{fields[2]};
    }
    const auto imported = arise::io::import_pubchem_csv(search->second);
    if (!imported.ok()) {
        return imported.error().message;
    }
    const auto& candidates = imported.value().candidates;
    const auto name = "CID " + std::string{fields[1]};
    if (std::none_of(candidates.begin(), candidates.end(),
                     [&](const auto& c) { return c.name == name; })) {
        return name + " is not a candidate";
    }
    return arise_accepts(fields[3]) ? std::string{} : "ARISE rejects the structure";
}

TEST(Provenance, NamedChargeSeparatedCompoundsAreCandidates) {
    // Nitrobenzene, pyridine N-oxide, ... as PubChem writes them ([N+](=O)[O-]): kept by
    // the cleaning of their formula's search, and accepted as structures.
    const auto searches = pubchem_searches();
    const auto named = arise::test::join_chunks(arise::test::kNamedCompoundsChunks);
    const auto lines = data_lines(named);
    ASSERT_GE(lines.size(), 4U);
    for (const auto line : lines) {
        EXPECT_EQ(named_compound_problem(split(line, '\t'), searches), "") << line;
    }
}

// ---- Key atoms of the groups (chem::find_group) ------------------------------------------

// ARISE's key atoms of `groups` for `hallmark`, merged and sorted.
std::vector<std::size_t> arise_key_atoms(const arise::chem::Molecule& molecule,
                                         const std::vector<Group>& groups,
                                         std::string_view hallmark) {
    std::set<std::size_t> atoms;
    for (const auto group : groups) {
        const auto names = arise::chem::hallmarks(group);
        const auto at = std::find(names.begin(), names.end(), hallmark);
        if (at == names.end()) {
            continue;
        }
        const auto index = static_cast<std::size_t>(at - names.begin());
        for (const auto& occurrence : arise::chem::find_group(molecule, group)) {
            atoms.insert(occurrence.key_atoms[index].begin(), occurrence.key_atoms[index].end());
        }
    }
    return {atoms.begin(), atoms.end()};
}

// RDKit's key atoms per hallmark for one fragment column ("C=O_carbon=3,7/O-C_carbon=1").
std::vector<std::pair<std::string, std::vector<std::size_t>>> rdkit_key_atoms(
    std::string_view column) {
    std::vector<std::pair<std::string, std::vector<std::size_t>>> result;
    for (const auto item : split(column, '/')) {
        const auto eq = item.find('=', item.find("carbon"));
        std::string name{item.substr(0, eq)};
        std::replace(name.begin(), name.end(), '_', ' ');
        std::vector<std::size_t> atoms;
        if (item.substr(eq + 1) != "-") {
            for (const auto value : split(item.substr(eq + 1), ',')) {
                atoms.push_back(static_cast<std::size_t>(integers(value).front()));
            }
        }
        result.emplace_back(std::move(name), std::move(atoms));
    }
    return result;
}

// The fragments of one oracle molecule whose counts agree but whose key atoms do not.
std::string key_atom_differences(const arise::chem::Molecule& molecule, const OracleEntry& entry,
                                 const std::vector<std::string_view>& names) {
    std::string differences;
    const auto columns = split(entry.key_atoms, ';');
    for (const auto& check : fragment_checks()) {
        const auto column = std::find(names.begin(), names.end(), check.fragment);
        const auto index = static_cast<std::size_t>(column - names.begin());
        int ours = 0;
        for (const auto group : check.groups) {
            ours += arise::chem::count_group(molecule, group);
        }
        if (column == names.end() || ours != entry.fragments[index]) {
            continue;  // count differences are GroupCountsMatchRdkitFragments' business
        }
        for (const auto& [hallmark, theirs] : rdkit_key_atoms(columns[index])) {
            if (arise_key_atoms(molecule, check.groups, hallmark) != theirs) {
                differences.append(" ").append(check.fragment).append(" ").append(hallmark);
            }
        }
    }
    return differences;
}

TEST(Reference, KeyAtomsMatchRdkitFragmentPatterns) {
    // Where ARISE and RDKit count a fragment alike, the atoms that carry its hallmark must
    // be the ones RDKit's published pattern matches (positions in the builder's KEY_ATOMS).
    const auto names = header_names(rdkit_oracle_text(), "# fragments: ");
    std::vector<std::string> problems;
    std::size_t checked = 0;
    for (const auto& entry : oracle()) {
        const auto molecule = arise::chem::parse_smiles(entry.smiles);
        if (entry.aromaticity_differs || !molecule.ok()) {
            continue;
        }
        ++checked;
        const auto differences = key_atom_differences(molecule.value(), entry, names);
        if (!differences.empty()) {
            problems.push_back(std::string{entry.smiles} + ":" + differences);
        }
    }
    expect_no_disagreements(problems, checked);
}

// What is wrong with the occurrences of `group` in `molecule`: one atom list per hallmark,
// every key atom a carbon. Empty if nothing.
std::string occurrence_problem(const arise::chem::Molecule& molecule, Group group) {
    for (const auto& occurrence : arise::chem::find_group(molecule, group)) {
        if (occurrence.key_atoms.size() != arise::chem::hallmarks(group).size()) {
            return std::string{arise::chem::to_string(group)} + ": wrong number of hallmarks";
        }
        for (const auto& atoms : occurrence.key_atoms) {
            for (const auto atom : atoms) {
                if (molecule.atoms()[atom].element != arise::chem::Element::C) {
                    return std::string{arise::chem::to_string(group)} + ": key atom not carbon";
                }
            }
        }
    }
    return {};
}

TEST(Reference, EveryOccurrenceHasItsHallmarksOnCarbon) {
    std::vector<std::string> problems;
    std::size_t checked = 0;
    for (const auto& entry : oracle()) {
        const auto molecule = arise::chem::parse_smiles(entry.smiles);
        if (!molecule.ok()) {
            continue;
        }
        ++checked;
        for (const auto group : arise::chem::kAllGroups) {
            const auto problem = occurrence_problem(molecule.value(), group);
            if (!problem.empty()) {
                problems.push_back(std::string{entry.smiles} + ": " + problem);
            }
        }
    }
    expect_no_disagreements(problems, checked);
}

// ---- The chemist's "always split" rules against nmrshiftdb2 ----------------------------

#ifndef __EMSCRIPTEN__  // the helpers below serve a test that does not run under wasm
// Pairs of carbons that are topologically equivalent (symmetry_classes) but that ARISE
// always splits (nmr_equivalence().fewest: the chemist's E/Z and amide/thioamide rules),
// where nmrshiftdb2 assigns a shift to both carbons: "different" pairs support the rule,
// "same" pairs contradict it (or are a database entry giving both carbons one value).
struct SplitEvidence {
    std::size_t records = 0;
    std::size_t different = 0;
    std::size_t one_listed = 0;
    std::vector<std::string> same;
    // Per record with at least one pair listed on both carbons: the share of such pairs at
    // different shifts (records are the units: one molecule's pairs are not independent).
    std::size_t rated = 0;
    double share_sum = 0.0;
    double share_square_sum = 0.0;
};

// The share of always-split pairs nmrshiftdb2 lists at different shifts (mean over
// records), and the standard deviation of the per-record shares, measured by the test below
// after the chemist moved the weakly supported splits (amidines and guanidines, enamines
// and enaminones, N-acyl azoles) to the range and diazo carbons out (2026-11-08), and added
// the nitrosamine split (2026-11-09; its charge-separated form 2026-11-11): 0.90623 and
// 0.272786 over 650 records, recorded
// rounded down and up, so the pass mark (rate less three standard errors) only loosens.
// Each "same shift" pair is printed for the chemist. Re-measure on purpose when the rules
// or the extract change.
constexpr double kMeasuredSplitSupport = 0.906;
constexpr double kMeasuredSplitSupportSd = 0.273;

// The always-split carbon pairs (i, j) of one molecule.
std::vector<std::pair<std::size_t, std::size_t>> always_split_pairs(
    const arise::chem::Molecule& molecule) {
    const auto topological = arise::chem::symmetry_classes(molecule);
    const auto fewest = arise::chem::nmr_equivalence(molecule).fewest;
    std::vector<std::pair<std::size_t, std::size_t>> pairs;
    for (std::size_t i = 0; i < topological.size(); ++i) {
        if (molecule.atoms()[i].element != arise::chem::Element::C) {
            continue;
        }
        for (std::size_t j = i + 1; j < topological.size(); ++j) {
            if (topological[i] == topological[j] && fewest[i] != fewest[j]) {
                pairs.emplace_back(i, j);
            }
        }
    }
    return pairs;
}

void add_split_evidence(const arise::tools::ShiftRecord& record, SplitEvidence& evidence) {
    const auto molecule = arise::chem::parse_smiles(record.smiles);
    if (!molecule || record.shifts.size() != molecule.value().atoms().size()) {
        return;
    }
    const auto pairs = always_split_pairs(molecule.value());
    if (pairs.empty()) {
        return;
    }
    ++evidence.records;
    std::size_t different = 0;
    std::size_t both = 0;
    for (const auto& [i, j] : pairs) {
        const auto& a = record.shifts[i];
        const auto& b = record.shifts[j];
        if (!a || !b) {
            ++evidence.one_listed;
            continue;
        }
        ++both;
        if (*a != *b) {
            ++different;
            continue;
        }
        evidence.same.push_back(std::to_string(record.id) + " " + std::string{record.smiles} +
                                " atoms " + std::to_string(i) + "," + std::to_string(j) + " at " +
                                std::to_string(*a));
    }
    evidence.different += different;
    if (both > 0) {
        const double share = static_cast<double>(different) / static_cast<double>(both);
        ++evidence.rated;
        evidence.share_sum += share;
        evidence.share_square_sum += share * share;
    }
}

#endif

TEST(Reference, AlwaysSplitCarbonsAreSeparatePeaksWhereNmrshiftdb2ListsBoth) {
#ifdef __EMSCRIPTEN__
    GTEST_SKIP() << "measured natively over the full extract; far slower under wasm checks";
#else
    const auto extract = arise::test::join_chunks(arise::test::kNmrshiftdbAllChunks);
    SplitEvidence evidence;
    for (const auto& record : arise::tools::parse_shift_extract(extract)) {
        add_split_evidence(record, evidence);
    }
    for (const auto& line : evidence.same) {
        std::cout << "  same shift: " << line << "\n";
    }
    ASSERT_GT(evidence.rated, 100U);
    const auto n = static_cast<double>(evidence.rated);
    const double rate = evidence.share_sum / n;
    const double sd =
        std::sqrt(std::max(0.0, (evidence.share_square_sum - (n * rate * rate)) / (n - 1.0)));
    const double pass_mark = kMeasuredSplitSupport - (3.0 * kMeasuredSplitSupportSd / std::sqrt(n));
    std::cout << "[ reference ] always-split pairs in " << evidence.records
              << " records: " << evidence.different << " at different shifts, "
              << evidence.same.size() << " at the same shift, " << evidence.one_listed
              << " with one carbon unlisted; " << evidence.rated
              << " records rated, support (mean over records) " << rate << ", SD " << sd
              << ", pass mark " << pass_mark << "\n";
    EXPECT_GE(rate, pass_mark);
#endif
}

// ---- Measured hallmark shifts (M3b step 1) ---------------------------------------------

TEST(Provenance, GroupShiftsAreRecomputedFromTheExtract) {
    // data/group_shifts.tsv must be exactly what ARISE's key atoms measure
    // over the committed nmrshiftdb2 extract, so no number in it can be typed or stale.
#ifdef __EMSCRIPTEN__
    GTEST_SKIP() << "measured offline; about 30 s natively, far slower under wasm checks";
#else
    const auto extract = arise::test::join_chunks(arise::test::kNmrshiftdbAllChunks);
    const auto records = arise::tools::parse_shift_extract(extract);
    EXPECT_GT(records.size(), 30000U);
    const auto measured = std::string{arise::tools::group_shifts_header()} +
                          arise::tools::to_tsv(arise::tools::measure_group_shifts(records));
    EXPECT_EQ(arise::test::join_chunks(arise::test::kGroupShiftsChunks), measured)
        << "rerun build/dev/tools/arise_measure_group_shifts";
#endif
}

// ---- Group 1H windows (tools/group_proton_shifts) ------------------------------------
// The shift numbers in this test are arbitrary inputs, not measured values.

// One extract line for the test compound `name`: each carbon gets the shift given for its
// number of H (3, 2 or 1), or '-' if none is given; other atoms get '.'.
std::string proton_line(long long id, std::string_view name,
                        const std::map<int, std::string>& shift_by_h) {
    const auto smiles = arise::test::compound_smiles(name);
    const auto molecule = arise::chem::parse_smiles(smiles);
    EXPECT_TRUE(molecule.ok()) << name;
    std::string shifts;
    for (std::size_t atom = 0; molecule.ok() && atom < molecule.value().atoms().size(); ++atom) {
        std::string value = ".";
        if (molecule.value().atoms()[atom].element == arise::chem::Element::C) {
            const auto found = shift_by_h.find(molecule.value().hydrogen_count(atom));
            value = found == shift_by_h.end() ? "-" : found->second;
        }
        shifts += (shifts.empty() ? "" : " ") + value;
    }
    return std::to_string(id) + "\t" + smiles + "\t" + shifts + "\n";
}

const arise::tools::ProtonShifts* proton_row(const std::vector<arise::tools::ProtonShifts>& rows,
                                             Group group, std::string_view hallmark,
                                             arise::nmr1d::CarbonType type) {
    const auto found = std::find_if(rows.begin(), rows.end(), [&](const auto& row) {
        return row.group == group && row.hallmark == hallmark && row.type == type;
    });
    return found == rows.end() ? nullptr : &*found;
}

// The numbers of one measured window that the tests below check.
struct WindowSummary {
    std::size_t n = 0;
    std::size_t molecules = 0;
    double low = 0;
    double high = 0;
    std::size_t hits = 0;
    std::size_t true_hits = 0;
    std::size_t with_group = 0;
    std::size_t total = 0;
    bool round1 = false;

    friend bool operator==(const WindowSummary&, const WindowSummary&) = default;
    friend std::ostream& operator<<(std::ostream& out, const WindowSummary& w) {
        return out << "n " << w.n << ", molecules " << w.molecules << ", window " << w.low << "-"
                   << w.high << ", hits " << w.hits << "/" << w.true_hits << ", with "
                   << w.with_group << "/" << w.total << ", round1 " << w.round1;
    }
};

std::optional<WindowSummary> window_summary(const std::vector<arise::tools::ProtonShifts>& rows,
                                            Group group, std::string_view hallmark,
                                            arise::nmr1d::CarbonType type) {
    const auto* row = proton_row(rows, group, hallmark, type);
    if (row == nullptr) {
        return std::nullopt;
    }
    return WindowSummary{
        .n = row->n,
        .molecules = row->molecules,
        .low = row->low,
        .high = row->high,
        .hits = row->hits,
        .true_hits = row->true_hits,
        .with_group = row->with_group,
        .total = row->total,
        .round1 = row->round1,
    };
}

std::vector<arise::tools::ProtonShifts> small_proton_measurement() {
    const std::string extract =
        // A shift on anisole's ring carbon without H (0) must be ignored: no 1H there.
        "# comment line\n" + proton_line(2, "Anisole", {{3, "3.8"}, {1, "7.2"}, {0, "7.15"}}) +
        proton_line(3, "Anisole", {{3, "9.9"}, {1, "9.9"}}) +  // odd ID: hold-out
        proton_line(4, "Toluene", {{3, "2.3"}, {1, "7.1"}}) +
        proton_line(6, "Methyl formate", {{3, "3.7"}, {1, "8.0"}}) +
        proton_line(8, "Dimethyl Ether", {{3, "3.2"}}) +
        proton_line(10, "Methanol", {{3, "3.4"}}) +            // a CH3 in the window, no methoxy
        proton_line(12, "Ethanol", {{3, "1.2"}, {2, "3.6"}});  // a CH2 in the window
    const auto records = arise::tools::parse_shift_extract(extract);
    EXPECT_EQ(records.size(), 7U);
    return arise::tools::measure_group_proton_shifts(records);
}

TEST(GroupProtonShifts, MeasuresMethoxyWindowAndPrecisionOnEvenIds) {
    // OCH3 protons of anisole, methyl formate and dimethyl ether (two carbons); fewer than
    // 100 molecules, so the window is the full range 3.2-3.8. Even molecules with a CH3
    // proton in it: anisole, methyl formate, dimethyl ether and methanol (toluene's 2.3 is
    // outside; ethanol's 3.6 is a CH2, not a CH3); methanol has no methoxy. 3 of the 6 even
    // molecules have one.
    const auto rows = small_proton_measurement();
    EXPECT_EQ(window_summary(rows, Group::Methoxy, "O-CH3 carbon", arise::nmr1d::CarbonType::CH3),
              (WindowSummary{.n = 4,
                             .molecules = 3,
                             .low = 3.2,
                             .high = 3.8,
                             .hits = 4,
                             .true_hits = 3,
                             .with_group = 3,
                             .total = 6,
                             .round1 = true}));
}

TEST(GroupProtonShifts, MeasuresBenzeneWindowAndPrecisionOnEvenIds) {
    // Ring CH protons of anisole (7.2) and toluene (7.1); the formate CH at 8.0 is a CH
    // outside the window.
    const auto rows = small_proton_measurement();
    EXPECT_EQ(
        window_summary(rows, Group::BenzeneRing, "ring carbons", arise::nmr1d::CarbonType::CH),
        (WindowSummary{.n = 10,
                       .molecules = 2,
                       .low = 7.1,
                       .high = 7.2,
                       .hits = 2,
                       .true_hits = 2,
                       .with_group = 2,
                       .total = 6,
                       .round1 = true}));
    // Quaternary carbons carry no 1H: anisole's ipso carbon gives no row.
    EXPECT_EQ(window_summary(rows, Group::BenzeneRing, "ring carbons", arise::nmr1d::CarbonType::C),
              std::nullopt);
}

TEST(GroupProtonShifts, OnlyMethoxyAndBenzeneAreRoundOne) {
    // The chemist's decision, 2026-11-22.
    std::size_t enabled = 0;
    for (const auto& row : small_proton_measurement()) {
        const bool round1 =
            (row.group == Group::Methoxy && row.type == arise::nmr1d::CarbonType::CH3) ||
            (row.group == Group::BenzeneRing && row.type == arise::nmr1d::CarbonType::CH);
        EXPECT_EQ(row.round1, round1) << arise::chem::to_string(row.group) << " " << row.hallmark;
        enabled += row.round1 ? 1U : 0U;
    }
    EXPECT_EQ(enabled, 2U);
}

TEST(GroupProtonShifts, WritesTwoDecimalShiftsAndThreeDecimalRates) {
    const std::string extract = proton_line(2, "Anisole", {{3, "3.806"}, {1, "7.2"}}) +
                                proton_line(4, "Toluene", {{3, "2.3"}, {1, "7.1"}}) +
                                proton_line(6, "Methanol", {{3, "3.806"}});
    const auto rows =
        arise::tools::measure_group_proton_shifts(arise::tools::parse_shift_extract(extract));
    const auto* methoxy =
        proton_row(rows, Group::Methoxy, "O-CH3 carbon", arise::nmr1d::CarbonType::CH3);
    ASSERT_NE(methoxy, nullptr);
    const auto tsv = arise::tools::to_tsv(std::vector<arise::tools::ProtonShifts>{*methoxy});
    // group, hallmark, type, n, molecules, min, p1, p5, median, p95, p99, max, low, high,
    // hits, true hits, precision, with group, molecules, base, round.
    EXPECT_EQ(tsv,
              "methoxy\tO-CH3 carbon\tCH3\t1\t1\t3.81\t3.81\t3.81\t3.81\t3.81\t3.81\t"
              "3.81\t3.81\t3.81\t2\t1\t0.500\t1\t3\t0.333\t1\n");
}

TEST(Provenance, GroupProtonShiftsAreRecomputedFromTheExtract) {
    // data/group_proton_shifts.tsv must be exactly what ARISE's key atoms measure over the
    // committed nmrshiftdb2 1H extract, so no number in it can be typed or stale.
#ifdef __EMSCRIPTEN__
    GTEST_SKIP() << "measured offline; far slower under wasm checks";
#else
    const auto extract = arise::test::join_chunks(arise::test::kNmrshiftdb1hChunks);
    const auto records = arise::tools::parse_shift_extract(extract);
    EXPECT_GT(records.size(), 10000U);
    const auto measured = std::string{arise::tools::group_proton_shifts_header()} +
                          arise::tools::to_tsv(arise::tools::measure_group_proton_shifts(records));
    EXPECT_EQ(arise::test::join_chunks(arise::test::kGroupProtonShiftsChunks), measured)
        << "rerun build/dev/tools/arise_measure_group_proton_shifts";
#endif
}

// Differences between one group_proton_shifts.tsv row (`fields`) and RDKit's measurement
// of the same window (`rdkit`: n, molecules, min, 1st, median, 99th, max). Counts must be
// equal; shifts within the file's last decimal (0.01 ppm, rounded to half of it).
std::vector<std::string> proton_row_differences(const std::vector<std::string_view>& fields,
                                                const std::vector<std::string_view>& rdkit) {
    constexpr double kHalfLastDecimal = 0.0051;
    constexpr std::size_t kRdkitFields = 7;
    if (fields.size() < 12 || rdkit.size() != kRdkitFields) {
        return {"malformed row"};
    }
    // Columns of the file: 3 n, 4 molecules, 5 min, 6 p1, 8 median, 10 p99, 11 max.
    constexpr std::array<std::size_t, kRdkitFields> kColumns{3, 4, 5, 6, 8, 10, 11};
    std::vector<std::string> differences;
    for (std::size_t i = 0; i < kRdkitFields; ++i) {
        const auto ours = fields[kColumns[i]];
        const bool count = i < 2;
        if (count ? ours != rdkit[i]
                  : std::abs(decimal(ours) - decimal(rdkit[i])) > kHalfLastDecimal) {
            differences.push_back("column " + std::to_string(kColumns[i]) + ": " +
                                  std::string{ours} + " vs RDKit " + std::string{rdkit[i]});
        }
    }
    return differences;
}

// RDKit's "proton-shift" measurements, keyed "group/hallmark/H count": n, molecules, min,
// 1st, median, 99th, max.
std::map<std::string, std::vector<std::string_view>> rdkit_proton_rows() {
    std::map<std::string, std::vector<std::string_view>> rdkit;
    for (auto& row : measurements("proton-shift")) {
        if (row.size() != 11) {
            ADD_FAILURE() << "malformed proton-shift row";
            continue;
        }
        rdkit.emplace(std::string{row[1]} + "/" + std::string{row[2]} + "/" + std::string{row[3]},
                      std::vector<std::string_view>(row.begin() + 4, row.end()));
    }
    return rdkit;
}

// The 1H extract's records without the ids the builder's RDKit measurement left out.
std::vector<arise::tools::ShiftRecord> records_rdkit_measured(std::string_view extract) {
    const auto skip_rows = measurements("proton-skip");
    std::set<long long> skipped;
    for (const auto& row : skip_rows) {
        for (const auto id : integers(row[1])) {
            skipped.insert(id);
        }
    }
    EXPECT_EQ(skip_rows.size(), 1U);
    EXPECT_FALSE(skipped.empty());
    auto records = arise::tools::parse_shift_extract(extract);
    std::erase_if(records, [&](const auto& record) { return skipped.contains(record.id); });
    return records;
}

TEST(Provenance, GroupProtonShiftsMatchRdkitsMeasurement) {
    // The builder measures the round-1 windows (methoxy CH3, benzene ring CH) with RDKit's
    // published fragment patterns and Python's statistics (measurements.tsv, "proton-shift"),
    // leaving out the lines whose aromaticity the two models see differently ("proton-skip",
    // as every RDKit comparison does). ARISE's tool, on the same lines, must agree.
#ifdef __EMSCRIPTEN__
    // Skipped at run time, not compiled out, so its helpers stay used under wasm.
    GTEST_SKIP() << "measured offline; far slower under wasm checks";
#endif
    const auto rdkit = rdkit_proton_rows();
    EXPECT_EQ(rdkit.size(), 2U);
    const auto extract = arise::test::join_chunks(arise::test::kNmrshiftdb1hChunks);
    const auto tsv = arise::tools::to_tsv(
        arise::tools::measure_group_proton_shifts(records_rdkit_measured(extract)));
    std::vector<std::string> problems;
    std::size_t matched = 0;
    for (const auto line : data_lines(tsv)) {
        const auto fields = split(line, '\t');
        const auto found = rdkit.find(std::string{fields[0]} + "/" + std::string{fields[1]} + "/" +
                                      std::string{fields[2]});
        if (found == rdkit.end()) {
            continue;  // measured with ARISE's key atoms only
        }
        ++matched;
        for (const auto& difference : proton_row_differences(fields, found->second)) {
            problems.push_back(std::string{line} + ": " + difference);
        }
        if (fields.back() != "1") {
            problems.push_back(std::string{line} + ": RDKit checks only round-1 windows");
        }
    }
    EXPECT_EQ(problems, std::vector<std::string>{});
    EXPECT_EQ(matched, rdkit.size());
}

TEST(Provenance, DocumentedGroupProtonShiftsAreTheMeasuredOnes) {
    // The doc's 1H window table rows must be exactly group_proton_shifts.tsv's.
    const auto text = arise::test::join_chunks(arise::test::kGroupProtonShiftsChunks);
    std::size_t rows = 0;
    for (const auto line : data_lines(text)) {
        std::string row = "|";
        for (const auto field : split(line, '\t')) {
            row.append(" ").append(field).append(" |");
        }
        ++rows;
        EXPECT_NE(group_definitions_text().find(row), std::string::npos)
            << "doc lacks the measured row: " << row;
    }
    EXPECT_GT(rows, 20U);
}

// ---- Hybridization shifts (tools/hybridization_shifts) -----------------------------
// The shift numbers in this test are arbitrary inputs, not measured values.

TEST(HybridizationShifts, MeasuresEvenIdRecordsByArisesHybridization) {
    using arise::chem::Hybridization;
    using arise::test::compound_smiles;
    const std::string extract = "# comment line\n2\t" + compound_smiles("Acetonitrile") +
                                "\t10 20 .\n"
                                "3\t" +
                                compound_smiles("Acetonitrile") +
                                "\t99 99 .\n"  // odd ID: hold-out
                                "4\t" +
                                compound_smiles("Methyl isocyanide") +
                                "\t5 . 6\n"  // the charged carbon is unassigned
                                "6\t" +
                                compound_smiles("Propane") + "\t- 7 8\n";  // '-': not listed
    const auto records = arise::tools::parse_shift_extract(extract);
    ASSERT_EQ(records.size(), 4U);
    const auto measured = arise::tools::measure_hybridization_shifts(records);
    ASSERT_EQ(measured.size(), 2U);  // no sp2 carbon: no row
    EXPECT_EQ(measured[0].hybridization, Hybridization::Sp);
    EXPECT_EQ(measured[0].n, 1U);
    EXPECT_EQ(measured[0].molecules, 1U);
    EXPECT_EQ(measured[0].min, 20.0);
    EXPECT_EQ(measured[0].max, 20.0);
    EXPECT_EQ(measured[1].hybridization, Hybridization::Sp3);
    EXPECT_EQ(measured[1].n, 4U);  // 10 (ID 2), 6 (ID 4), 7 and 8 (ID 6)
    EXPECT_EQ(measured[1].molecules, 3U);
    EXPECT_EQ(measured[1].min, 6.0);
    EXPECT_EQ(measured[1].median, 7.5);
    EXPECT_EQ(measured[1].max, 10.0);
    EXPECT_EQ(arise::tools::to_tsv(measured).substr(0, 11), "sp\t1\t1\t20.0");
}

TEST(Provenance, HybridizationShiftsAreRecomputedFromTheExtract) {
    // data/hybridization_shifts.tsv must be exactly what ARISE's hybridization measures over
    // the committed nmrshiftdb2 extract, so no number in it can be typed or stale.
#ifdef __EMSCRIPTEN__
    GTEST_SKIP() << "measured offline; far slower under wasm checks";
#else
    const auto extract = arise::test::join_chunks(arise::test::kNmrshiftdbAllChunks);
    const auto records = arise::tools::parse_shift_extract(extract);
    const auto measured = std::string{arise::tools::hybridization_shifts_header()} +
                          arise::tools::to_tsv(arise::tools::measure_hybridization_shifts(records));
    EXPECT_EQ(arise::test::join_chunks(arise::test::kHybridizationShiftsChunks), measured)
        << "rerun build/dev/tools/arise_measure_hybridization_shifts";
#endif
}

// Differences between one hybridization_shifts.tsv row (`fields`) and RDKit's measurement
// of the same hybridization (`rdkit`: n, molecules, then the seven shifts). Counts must be
// equal; each shift may differ only by rounding of the last decimal.
std::vector<std::string> hybridization_row_differences(const std::vector<std::string_view>& fields,
                                                       const std::vector<std::string_view>& rdkit) {
    constexpr std::size_t kFields = 10;
    constexpr double kLastDecimal = 0.1001;
    if (fields.size() != kFields || rdkit.size() != kFields - 1) {
        return {"malformed row"};
    }
    std::vector<std::string> differences;
    for (std::size_t i = 1; i < kFields; ++i) {
        const bool count = i < 3;
        if (count ? fields[i] != rdkit[i - 1]
                  : std::abs(decimal(fields[i]) - decimal(rdkit[i - 1])) > kLastDecimal) {
            differences.push_back("column " + std::to_string(i) + ": " + std::string{fields[i]} +
                                  " vs RDKit " + std::string{rdkit[i - 1]});
        }
    }
    return differences;
}

TEST(Provenance, HybridizationShiftsMatchRdkitsMeasurement) {
    // The builder measures the same shifts with RDKit's hybridization and Python's
    // statistics (measurements.tsv, "hybridization-shift").
    std::map<std::string, std::vector<std::string_view>> rdkit;
    for (auto& row : measurements("hybridization-shift")) {
        rdkit.emplace(std::string{row[1]},
                      std::vector<std::string_view>(row.begin() + 2, row.end()));
    }
    EXPECT_EQ(rdkit.size(), 3U);
    std::size_t rows = 0;
    const auto text = arise::test::join_chunks(arise::test::kHybridizationShiftsChunks);
    for (const auto line : data_lines(text)) {
        const auto fields = split(line, '\t');
        const auto found = rdkit.find(std::string{fields.front()});
        ASSERT_NE(found, rdkit.end()) << line;
        EXPECT_EQ(hybridization_row_differences(fields, found->second), std::vector<std::string>{})
            << line;
        ++rows;
    }
    EXPECT_EQ(rows, 3U);
}

TEST(Provenance, DocumentedGroupShiftsAreTheMeasuredOnes) {
    // The doc's hallmark-shift table rows must be exactly group_shifts.tsv's.
    const auto text = arise::test::join_chunks(arise::test::kGroupShiftsChunks);
    std::size_t rows = 0;
    for (const auto line : data_lines(text)) {
        std::string row = "|";
        for (const auto field : split(line, '\t')) {
            row.append(" ").append(field).append(" |");
        }
        ++rows;
        EXPECT_NE(group_definitions_text().find(row), std::string::npos)
            << "doc lacks the measured row: " << row;
    }
    EXPECT_GT(rows, 20U);
}

}  // namespace
