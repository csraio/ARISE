// chem::sphere_codes (the engine-2 plan, P1): HOSE-style codes of each atom's surroundings.
// The codes must not depend on how a molecule was written (atom order, Kekulé form,
// explicit hydrogens), must agree with ARISE's symmetry classes, and must be the same on
// every platform, because the prediction table is built natively and read in wasm.
// Molecules come by name (test_molecules.hpp) or from the reference extracts.

#include "arise/chem/molecule.hpp"
#include "arise/chem/perception.hpp"
#include "group_shifts.hpp"
#include "reference_fixtures.hpp"
#include "test_molecules.hpp"

#include <gtest/gtest.h>

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <iostream>
#include <map>
#include <set>
#include <string>
#include <string_view>
#include <tuple>
#include <vector>

namespace {

using arise::chem::Molecule;
using arise::chem::sphere_codes;
using arise::chem::SphereCodes;
using arise::test::compound_smiles;

constexpr int kRadius = 6;

Molecule named(std::string_view name) {
    auto molecule = arise::chem::parse_smiles(compound_smiles(name));
    EXPECT_TRUE(molecule) << name;
    return molecule ? std::move(molecule).value() : Molecule{};
}

// Every atom's code at `radius`, sorted: what does not depend on the atom order.
std::vector<std::uint64_t> sorted_codes(const SphereCodes& codes, int radius) {
    std::vector<std::uint64_t> all;
    all.reserve(codes.atoms());
    for (std::size_t atom = 0; atom < codes.atoms(); ++atom) {
        all.push_back(codes.code(atom, radius));
    }
    std::sort(all.begin(), all.end());
    return all;
}

bool same_codes_at_every_radius(const Molecule& a, const Molecule& b) {
    const auto x = sphere_codes(a, kRadius);
    const auto y = sphere_codes(b, kRadius);
    for (int radius = 0; radius <= kRadius; ++radius) {
        if (sorted_codes(x, radius) != sorted_codes(y, radius)) {
            return false;
        }
    }
    return true;
}

std::vector<std::string> split(std::string_view text, char separator) {
    std::vector<std::string> parts;
    while (true) {
        const auto end = text.find(separator);
        parts.emplace_back(text.substr(0, end));
        if (end == std::string_view::npos) {
            return parts;
        }
        text = text.substr(end + 1);
    }
}

TEST(SphereCodes, GivesOneCodePerAtomAndRadius) {
    const auto toluene = named("Toluene");
    const auto codes = sphere_codes(toluene, 4);
    EXPECT_EQ(codes.max_radius(), 4);
    EXPECT_EQ(codes.atoms(), toluene.atoms().size());
}

TEST(SphereCodes, NegativeRadiusCountsAsZero) {
    const auto toluene = named("Toluene");
    const auto codes = sphere_codes(toluene, -3);
    EXPECT_EQ(codes.max_radius(), 0);
    EXPECT_EQ(sorted_codes(codes, 0), sorted_codes(sphere_codes(toluene, 2), 0));
}

TEST(SphereCodes, EmptyMoleculeGivesNoCodes) {
    const auto codes = sphere_codes(Molecule{}, 3);
    EXPECT_EQ(codes.atoms(), 0U);
    EXPECT_EQ(codes.max_radius(), 3);
}

TEST(SphereCodes, SameMoleculeInAnotherAtomOrderGivesTheSameCodes) {
    for (const auto& [original, renumbered] : std::vector<std::pair<std::string, std::string>>{
             {"Toluene", "Toluene (atom order 2)"},
             {"Toluene", "Toluene (atom order 3)"},
             {"P-Xylene", "P-Xylene (atom order 2)"},
             {"Ethyl Acetate", "Ethyl Acetate (atom order 2)"},
             {"Methoxyacetone", "Methoxyacetone (atom order 2)"},
             {"Indole", "Indole (atom order 2)"},
         }) {
        EXPECT_TRUE(same_codes_at_every_radius(named(original), named(renumbered)))
            << original << " vs " << renumbered;
    }
}

TEST(SphereCodes, ExplicitHydrogensCountLikeImplicitOnes) {
    const auto implicit = named("Methane");
    const auto explicit_h =
        arise::chem::parse_smiles(arise::test::syntax_case("explicit hydrogen atoms on methane"));
    ASSERT_TRUE(explicit_h);
    const auto carbon = [](const Molecule& molecule) {
        for (std::size_t atom = 0; atom < molecule.atoms().size(); ++atom) {
            if (molecule.atoms()[atom].element == arise::chem::Element::C) {
                return atom;
            }
        }
        return molecule.atoms().size();
    };
    const auto a = sphere_codes(implicit, kRadius);
    const auto b = sphere_codes(explicit_h.value(), kRadius);
    for (int radius = 0; radius <= kRadius; ++radius) {
        EXPECT_EQ(a.code(carbon(implicit), radius), b.code(carbon(explicit_h.value()), radius))
            << "radius " << radius;
    }
}

// For atoms a and b of `name`: symmetric atoms share every code, and atoms that share a
// code at one radius share it at every smaller radius.
void expect_pair_consistent(const std::string& name, const SphereCodes& codes,
                            const std::vector<std::size_t>& classes, std::size_t a, std::size_t b) {
    for (int radius = 0; radius <= kRadius; ++radius) {
        const bool same = codes.code(a, radius) == codes.code(b, radius);
        EXPECT_TRUE(classes[a] != classes[b] || same)
            << name << " atoms " << a << ", " << b << " radius " << radius;
        EXPECT_TRUE(radius == 0 || !same || codes.code(a, radius - 1) == codes.code(b, radius - 1))
            << name << " atoms " << a << ", " << b << " radius " << radius;
    }
}

TEST(SphereCodes, SymmetricAtomsShareEveryCodeAndEachRadiusRefinesTheLast) {
    for (const auto& name : arise::test::compound_names()) {
        const auto parsed = arise::chem::parse_smiles(compound_smiles(name));
        if (!parsed) {
            continue;  // salts and other test compounds the reader rejects on purpose
        }
        const auto codes = sphere_codes(parsed.value(), kRadius);
        const auto classes = arise::chem::symmetry_classes(parsed.value());
        for (std::size_t a = 0; a < codes.atoms(); ++a) {
            for (std::size_t b = a + 1; b < codes.atoms(); ++b) {
                expect_pair_consistent(name, codes, classes, a, b);
            }
        }
    }
}

// Ring CH2 groups of cyclohexane all look alike out to any radius. In
// 1,1-dimethylcyclohexane, the ring CH2 groups whose neighbours are both ring CH2 look like
// cyclohexane's at radius 1, but every ring atom there is within 3 bonds of the substituted
// carbon, so none matches cyclohexane at radius 3.
TEST(SphereCodes, SameSurroundingsInDifferentMoleculesShareCodesUntilTheyDiffer) {
    const auto plain = sphere_codes(named("Cyclohexane"), kRadius);
    const auto substituted = sphere_codes(named("1,1-Dimethylcyclohexane"), kRadius);
    const auto codes_at = [](const SphereCodes& codes, int radius) {
        const auto all = sorted_codes(codes, radius);
        return std::set<std::uint64_t>(all.begin(), all.end());
    };
    const auto ring_carbon = plain.code(0, 1);  // any carbon of cyclohexane
    EXPECT_TRUE(codes_at(substituted, 1).contains(ring_carbon));
    EXPECT_FALSE(codes_at(substituted, 3).contains(plain.code(0, 3)));
}

TEST(SphereCodes, RingSizeIsPartOfTheAtomItself) {
    // A ring CH2 and an open-chain CH2 with two carbon neighbours differ already at radius 0.
    const auto ring = sphere_codes(named("Cyclohexane"), 0);
    const auto chain = named("Propane");
    const auto chain_codes = sphere_codes(chain, 0);
    for (std::size_t atom = 0; atom < chain.atoms().size(); ++atom) {
        EXPECT_NE(chain_codes.code(atom, 0), ring.code(0, 0)) << "propane atom " << atom;
    }
}

TEST(SphereCodes, RadiusZeroCodesTellAtomsApartByElementHydrogensAndNeighbours) {
#ifdef __EMSCRIPTEN__
    GTEST_SKIP() << "measured natively over the full extract; far slower under wasm checks";
#endif
    const std::string extract = arise::test::join_chunks(arise::test::kNmrshiftdbAllChunks);
    std::map<std::uint64_t, std::tuple<int, int, std::size_t>> seen;
    std::size_t atoms = 0;
    for (const auto& record : arise::tools::parse_shift_extract(extract)) {
        const auto molecule = arise::chem::parse_smiles(record.smiles);
        if (!molecule) {
            continue;
        }
        const auto& m = molecule.value();
        const auto codes = sphere_codes(m, 0);
        for (std::size_t atom = 0; atom < m.atoms().size(); ++atom) {
            std::size_t heavy = 0;
            for (const auto bond : m.bonds_of(atom)) {
                heavy +=
                    m.atoms()[m.neighbor(bond, atom)].element == arise::chem::Element::H ? 0U : 1U;
            }
            const std::tuple key{static_cast<int>(m.atoms()[atom].element), m.hydrogen_count(atom),
                                 heavy};
            const auto [found, added] = seen.emplace(codes.code(atom, 0), key);
            EXPECT_EQ(found->second, key) << record.id << " atom " << atom;
            ++atoms;
        }
    }
    EXPECT_GT(atoms, 300000U);
}

// Whether the finest codes of `molecule` split a symmetry class; fails the test if they
// merge atoms that symmetry_classes splits.
bool codes_split_a_class(const arise::tools::ShiftRecord& record, const Molecule& molecule) {
    const int radius = static_cast<int>(molecule.atoms().size());
    const auto codes = sphere_codes(molecule, radius);
    const auto classes = arise::chem::symmetry_classes(molecule);
    bool splits = false;
    for (std::size_t a = 0; a < codes.atoms(); ++a) {
        for (std::size_t b = a + 1; b < codes.atoms(); ++b) {
            const bool same_code = codes.code(a, radius) == codes.code(b, radius);
            EXPECT_TRUE(!same_code || classes[a] == classes[b])
                << record.id << " " << record.smiles << " atoms " << a << ", " << b;
            splits = splits || (!same_code && classes[a] == classes[b]);
        }
    }
    return splits;
}

// The finest codes never merge atoms that symmetry_classes splits. They may split atoms
// that symmetry_classes merges: the smallest ring size is part of the codes, and atoms with
// different ring sizes cannot be equivalent. In rare highly regular graphs refinement
// without it merges such atoms (perception.hpp says so); RDKit's ranks split them too
// (Reference.SphereCodesSplitAtomsAsRdkitDoes). Those records are printed.
TEST(SphereCodes, LargeRadiusNeverMergesAtomsSymmetryClassesSplit) {
#ifdef __EMSCRIPTEN__
    GTEST_SKIP() << "measured natively over the full extract; far slower under wasm checks";
#endif
    const std::string extract = arise::test::join_chunks(arise::test::kNmrshiftdbAllChunks);
    std::size_t checked = 0;
    std::size_t finer = 0;
    for (const auto& record : arise::tools::parse_shift_extract(extract)) {
        const auto molecule = arise::chem::parse_smiles(record.smiles);
        if (!molecule) {
            continue;
        }
        ++checked;
        if (codes_split_a_class(record, molecule.value())) {
            ++finer;
            std::cout << "  codes split a symmetry class: " << record.id << " " << record.smiles
                      << "\n";
        }
    }
    std::cout << "[ sphere codes ] " << checked << " records; codes finer than symmetry_classes in "
              << finer << "\n";
    EXPECT_GT(checked, 30000U);
}

// nmrshiftdb2 and PubChem write the same molecule with different atom orders and often a
// different Kekulé form; both writings must give the same codes. The matches pair records
// by standard InChI, which treats tautomers as one molecule, so a pair drawn as different
// tautomers (H on O in one, on N in the other, or a C=O and a C-OH swapped) is a different
// bond graph and gets different codes; those pairs are listed here, and a listed pair that
// does match fails the test.
constexpr std::array<long long, 2> kTautomerPairs = {
    20027597,  // a hydroxypyridine in nmrshiftdb2, the pyridone (H on N) in PubChem
    20200026,  // a tropolone: the ring C=O and C-OH swapped between the two
};

// Compares one matches row (record id, PubChem SMILES) with its extract record; false when
// the record is outside the extract.
bool compare_match(const std::string& line, const std::map<long long, std::string_view>& by_id) {
    const auto fields = split(line, '\t');
    EXPECT_EQ(fields.size(), 2U) << line;
    const auto found = fields.size() == 2 ? by_id.find(std::stoll(fields[0])) : by_id.end();
    if (found == by_id.end()) {
        return false;
    }
    const auto ours = arise::chem::parse_smiles(found->second);
    const auto theirs = arise::chem::parse_smiles(fields[1]);
    EXPECT_TRUE(ours && theirs) << line;
    if (!ours || !theirs) {
        return false;
    }
    const bool tautomers = std::find(kTautomerPairs.begin(), kTautomerPairs.end(), found->first) !=
                           kTautomerPairs.end();
    EXPECT_EQ(same_codes_at_every_radius(ours.value(), theirs.value()), !tautomers)
        << line << (tautomers ? " (listed as tautomers)" : "");
    return true;
}

TEST(SphereCodes, SameMoleculeFromNmrshiftdb2AndPubChemGivesTheSameCodes) {
#ifdef __EMSCRIPTEN__
    GTEST_SKIP() << "measured natively over the full extract; far slower under wasm checks";
#endif
    const std::string extract = arise::test::join_chunks(arise::test::kNmrshiftdbAllChunks);
    std::map<long long, std::string_view> by_id;
    for (const auto& record : arise::tools::parse_shift_extract(extract)) {
        by_id.emplace(record.id, record.smiles);
    }
    const std::string matches =
        arise::test::join_chunks(arise::test::kNmrshiftdbPubchemMatchesChunks);
    std::size_t compared = 0;
    for (const auto& line : split(matches, '\n')) {
        if (!line.empty() && line.front() != '#' && compare_match(line, by_id)) {
            ++compared;
        }
    }
    EXPECT_GT(compared, 100U);
}

// The prediction table is built natively and read in wasm, so the codes must be identical
// on every platform. The fingerprint covers every atom and radius 0..6 of the first 500
// extract records; CI runs it on x86-64, arm64 and wasm. Recorded 2026-12-06; regenerate
// only on purpose (the code definition changed), saying why in the commit message.
TEST(SphereCodes, CodesAreTheSameOnEveryPlatform) {
    const std::string extract = arise::test::join_chunks(arise::test::kNmrshiftdbAllChunks);
    const auto records = arise::tools::parse_shift_extract(extract);
    ASSERT_GT(records.size(), 500U);
    std::uint64_t fingerprint = 1469598103934665603ULL;  // FNV-1a offset basis
    for (std::size_t r = 0; r < 500; ++r) {
        const auto molecule = arise::chem::parse_smiles(records[r].smiles);
        ASSERT_TRUE(molecule) << records[r].id;
        const auto codes = sphere_codes(molecule.value(), kRadius);
        for (std::size_t atom = 0; atom < codes.atoms(); ++atom) {
            for (int radius = 0; radius <= kRadius; ++radius) {
                fingerprint = (fingerprint ^ codes.code(atom, radius)) * 1099511628211ULL;
            }
        }
    }
    std::cout << "[ sphere codes ] fingerprint " << std::hex << fingerprint << std::dec << "\n";
    EXPECT_EQ(fingerprint, 0x0501449fa7023196ULL);
}

}  // namespace
