// predict::ShiftTable and predict_carbon_shifts (the engine-2 plan, P1). The shifts in
// these tests are arbitrary numbers that test the bookkeeping (medians, spreads, counting
// each molecule once, falling back to narrower surroundings), not chemistry; accuracy on
// real spectra is measured by shift_holdout_test.cpp. Molecules come by name.

#include "arise/predict/shift_table.hpp"

#include "arise/chem/molecule.hpp"
#include "arise/chem/perception.hpp"
#include "test_molecules.hpp"

#include <gtest/gtest.h>

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <optional>
#include <string_view>
#include <vector>

namespace {

using arise::chem::Element;
using arise::chem::Molecule;
using arise::core::Ppm;
using arise::predict::predict_carbon_shifts;
using arise::predict::PredictOptions;
using arise::predict::ShiftExample;
using arise::predict::ShiftTable;

Molecule named(std::string_view name) {
    auto molecule = arise::chem::parse_smiles(arise::test::compound_smiles(name));
    EXPECT_TRUE(molecule) << name;
    return molecule ? std::move(molecule).value() : Molecule{};
}

// Every carbon of `molecule` at `shift`; other atoms without a shift.
std::vector<std::optional<Ppm>> carbons_at(const Molecule& molecule, double shift) {
    std::vector<std::optional<Ppm>> shifts(molecule.atoms().size());
    for (std::size_t atom = 0; atom < shifts.size(); ++atom) {
        if (molecule.atoms()[atom].element == Element::C) {
            shifts[atom] = Ppm{shift};
        }
    }
    return shifts;
}

std::size_t first_carbon(const Molecule& molecule) {
    for (std::size_t atom = 0; atom < molecule.atoms().size(); ++atom) {
        if (molecule.atoms()[atom].element == Element::C) {
            return atom;
        }
    }
    return molecule.atoms().size();
}

std::uint64_t code_of(const Molecule& molecule, std::size_t atom, int radius) {
    return arise::chem::sphere_codes(molecule, radius).code(atom, radius);
}

TEST(ShiftTable, StoresTheMedianSpreadAndMoleculeCountOfEachSurrounding) {
    const auto benzene = named("Benzene");
    const auto a = carbons_at(benzene, 10.0);
    const auto b = carbons_at(benzene, 20.0);
    const auto c = carbons_at(benzene, 40.0);
    const std::vector<ShiftExample> examples = {
        {.molecule = &benzene, .shifts = a},
        {.molecule = &benzene, .shifts = b},
        {.molecule = &benzene, .shifts = c},
    };
    const auto table = ShiftTable::build(examples, 2);
    for (int radius = 0; radius <= 2; ++radius) {
        EXPECT_EQ(table.find(radius, code_of(benzene, 0, radius)),
                  (arise::predict::CodeStats{
                      .median = Ppm{20.0},
                      .spread = Ppm{10.0},  // median of |10-20|, 0, |40-20|
                      .molecules = 3,       // six carbons each, but three molecules
                  }))
            << radius;
        EXPECT_EQ(table.entries(radius), 1U);
    }
}

TEST(ShiftTable, MedianOfAnEvenCountIsTheMeanOfTheMiddleTwo) {
    const auto benzene = named("Benzene");
    const auto a = carbons_at(benzene, 10.0);
    const auto b = carbons_at(benzene, 13.0);
    const std::vector<ShiftExample> examples = {
        {.molecule = &benzene, .shifts = a},
        {.molecule = &benzene, .shifts = b},
    };
    const auto stats = ShiftTable::build(examples, 0).find(0, code_of(benzene, 0, 0));
    ASSERT_TRUE(stats);
    EXPECT_DOUBLE_EQ(stats->median.value(), 11.5);
    EXPECT_DOUBLE_EQ(stats->spread.value(), 1.5);
}

TEST(ShiftTable, OneMoleculeContributesTheMedianOfItsCarbonsWithACode) {
    // Benzene's six carbons share every code; given 1, 2, 3, 4, 5, 6 the molecule counts once,
    // with the median of its own six values.
    const auto benzene = named("Benzene");
    std::vector<std::optional<Ppm>> shifts(benzene.atoms().size());
    double next = 1.0;
    for (std::size_t atom = 0; atom < shifts.size(); ++atom) {
        if (benzene.atoms()[atom].element == Element::C) {
            shifts[atom] = Ppm{next};
            next += 1.0;
        }
    }
    const std::vector<ShiftExample> examples = {{.molecule = &benzene, .shifts = shifts}};
    const auto stats = ShiftTable::build(examples, 1).find(1, code_of(benzene, 0, 1));
    ASSERT_TRUE(stats);
    EXPECT_DOUBLE_EQ(stats->median.value(), 3.5);
    EXPECT_EQ(stats->molecules, 1U);
}

TEST(ShiftTable, OnlyCarbonsWithAShiftAreStored) {
    const auto ethanol = named("Ethanol");
    auto shifts = carbons_at(ethanol, 30.0);
    const auto first = first_carbon(ethanol);
    shifts[first].reset();  // one carbon without a shift
    const std::vector<ShiftExample> examples = {{.molecule = &ethanol, .shifts = shifts}};
    const auto table = ShiftTable::build(examples, 0);
    EXPECT_EQ(table.entries(0), 1U);  // the other carbon only; never the oxygen
    EXPECT_FALSE(table.find(0, code_of(ethanol, first, 0)));
}

TEST(ShiftTable, SkipsExamplesWithoutAMoleculeOrWithTheWrongNumberOfShifts) {
    const auto ethanol = named("Ethanol");
    const auto shifts = carbons_at(ethanol, 30.0);
    const std::vector<std::optional<Ppm>> short_list(1, Ppm{30.0});
    const std::vector<ShiftExample> examples = {
        {.molecule = nullptr, .shifts = shifts},
        {.molecule = &ethanol, .shifts = short_list},
    };
    const auto table = ShiftTable::build(examples, 1);
    EXPECT_EQ(table.max_radius(), 1);
    EXPECT_EQ(table.entries(0), 0U);
    EXPECT_EQ(table.entries(1), 0U);
    EXPECT_EQ(table.entries(2), 0U);  // outside the table
    EXPECT_EQ(table.entries(-1), 0U);
}

TEST(ShiftTable, StoresShiftsToAThousandthOfAPpm) {
    const auto benzene = named("Benzene");
    const auto shifts = carbons_at(benzene, 12.34449);
    const std::vector<ShiftExample> examples = {{.molecule = &benzene, .shifts = shifts}};
    const auto stats = ShiftTable::build(examples, 0).find(0, code_of(benzene, 0, 0));
    ASSERT_TRUE(stats);
    EXPECT_NEAR(stats->median.value(), 12.344, 1e-12);
}

ShiftTable toluene_table() {
    static const auto toluene = named("Toluene");
    static const auto shifts = carbons_at(toluene, 25.0);
    const std::vector<ShiftExample> examples = {{.molecule = &toluene, .shifts = shifts}};
    return ShiftTable::build(examples, 4);
}

TEST(ShiftTable, WritesAndReadsBackTheSameTable) {
    const auto table = toluene_table();
    const auto bytes = table.write();
    const auto read = ShiftTable::read(bytes);
    ASSERT_TRUE(read) << read.error().message;
    EXPECT_EQ(read.value(), table);
    EXPECT_EQ(read.value().write(), bytes);
}

TEST(ShiftTable, ReadRejectsDamagedBytes) {
    const auto good = toluene_table().write();
    const auto rejects = [](std::vector<std::byte> bytes, std::string_view why) {
        const auto read = ShiftTable::read(bytes);
        EXPECT_FALSE(read) << why;
        if (!read) {
            EXPECT_EQ(read.error().code, arise::core::ErrorCode::ParseError) << why;
        }
    };
    rejects({}, "empty");
    auto magic = good;
    magic[0] = std::byte{'X'};
    rejects(magic, "wrong magic");
    auto version = good;
    version[4] = std::byte{2};
    rejects(version, "unknown version");
    rejects(std::vector<std::byte>(good.begin(), good.end() - 1), "truncated");
    auto overlong = good;
    overlong.push_back(std::byte{0});
    rejects(overlong, "trailing byte");
}

TEST(ShiftTable, ReadRejectsCodesOutOfOrderAndEntriesSeenByNoMolecule) {
    // Two entries at radius 0 written by hand in the documented layout.
    const auto u32 = [](std::vector<std::byte>& out, std::uint32_t v) {
        for (int i = 0; i < 4; ++i) {
            out.push_back(static_cast<std::byte>((v >> (8U * static_cast<unsigned>(i))) & 0xFFU));
        }
    };
    const auto u64 = [&](std::vector<std::byte>& out, std::uint64_t v) {
        u32(out, static_cast<std::uint32_t>(v & 0xFFFFFFFFU));
        u32(out, static_cast<std::uint32_t>(v >> 32U));
    };
    const auto table = [&](std::uint64_t first, std::uint64_t second, std::uint32_t molecules) {
        std::vector<std::byte> out = {
            std::byte{'A'},
            std::byte{'R'},
            std::byte{'S'},
            std::byte{'T'},
        };
        u32(out, 1);  // version
        u32(out, 0);  // max radius
        u32(out, 2);  // entries at radius 0
        for (const auto code : {first, second}) {
            u64(out, code);
            u32(out, 1000);  // median 1 ppm
            u32(out, 0);     // spread
            u32(out, molecules);
        }
        return out;
    };
    EXPECT_TRUE(ShiftTable::read(table(1, 2, 1)));
    EXPECT_FALSE(ShiftTable::read(table(2, 1, 1)));  // descending
    EXPECT_FALSE(ShiftTable::read(table(2, 2, 1)));  // duplicate
    EXPECT_FALSE(ShiftTable::read(table(1, 2, 0)));  // no molecule
}

// A one-radius table holding `codes` (strictly ascending), each with median = its index
// in 0.001 ppm, written in the documented layout and read back.
ShiftTable table_with_codes(const std::vector<std::uint64_t>& codes) {
    std::vector<std::byte> bytes;
    const auto u32 = [&](std::uint32_t v) {
        for (unsigned i = 0; i < 4; ++i) {
            bytes.push_back(static_cast<std::byte>((v >> (8U * i)) & 0xFFU));
        }
    };
    for (const char c : std::string_view{"ARST"}) {
        bytes.push_back(static_cast<std::byte>(c));
    }
    u32(1);  // version
    u32(0);  // max radius
    u32(static_cast<std::uint32_t>(codes.size()));
    for (std::size_t i = 0; i < codes.size(); ++i) {
        u32(static_cast<std::uint32_t>(codes[i] & 0xFFFFFFFFU));
        u32(static_cast<std::uint32_t>(codes[i] >> 32U));
        u32(static_cast<std::uint32_t>(i));  // median
        u32(0);                              // spread
        u32(1);                              // molecules
    }
    auto read = ShiftTable::read(bytes);
    EXPECT_TRUE(read) << (read ? "" : read.error().message);
    return read ? std::move(read).value() : ShiftTable{};
}

// find(probe) agrees with a scan of `codes`: the median of a found code is its index.
void expect_probe(const ShiftTable& table, const std::vector<std::uint64_t>& codes,
                  std::uint64_t probe) {
    const auto at = std::find(codes.begin(), codes.end(), probe);
    const auto found = table.find(0, probe);
    if (at == codes.end()) {
        EXPECT_FALSE(found.has_value()) << probe;
        return;
    }
    const auto index = static_cast<double>(at - codes.begin());
    EXPECT_EQ(found.value_or(arise::predict::CodeStats{}).median, Ppm{index / 1000.0}) << probe;
    EXPECT_TRUE(found.has_value()) << probe;
}

// find() agrees with a scan of `codes` for every code and for each one's neighbours.
void expect_find_matches_a_scan(const std::vector<std::uint64_t>& codes) {
    const auto table = table_with_codes(codes);
    for (const auto code : codes) {
        for (const auto probe : {code - 1, code, code + 1}) {  // wraps at the ends on purpose
            expect_probe(table, codes, probe);
        }
    }
}

// Lookups search only the codes sharing a code's top bits (codes are hashes, spread evenly,
// so each such bucket is small); they must stay exact however the codes are spread, also
// when one bucket holds nearly every code.
TEST(ShiftTable, FindsEveryCodeHoweverTheCodesAreSpread) {
    constexpr std::uint64_t kTop = ~std::uint64_t{0};
    std::vector<std::uint64_t> even;
    even.reserve(5000);
    for (std::uint64_t i = 0; i < 5000; ++i) {
        even.push_back(i * (kTop / 5000));
    }
    expect_find_matches_a_scan(even);
    // A dense cluster at the bottom and a few far codes: the worst case for a guess.
    std::vector<std::uint64_t> clustered;
    clustered.reserve(3003);
    for (std::uint64_t i = 0; i < 3000; ++i) {
        clustered.push_back(i);
    }
    clustered.push_back(kTop / 2);
    clustered.push_back(kTop - 1);
    clustered.push_back(kTop);
    expect_find_matches_a_scan(clustered);
    std::vector<std::uint64_t> top_cluster;
    top_cluster.push_back(5);
    for (std::uint64_t i = 3000; i > 0; --i) {
        top_cluster.push_back(kTop - i + 1);
    }
    expect_find_matches_a_scan(top_cluster);
    expect_find_matches_a_scan({kTop});
    expect_find_matches_a_scan({0});
    expect_find_matches_a_scan({0, kTop});
    EXPECT_FALSE(table_with_codes({}).find(0, 7).has_value());
}

// With the molecule's chem::Perception already worked out (shared with the carbon fit),
// the predictions are the same as without it.
TEST(PredictCarbonShifts, ASharedPerceptionGivesTheSamePredictions) {
    const auto table = toluene_table();
    for (const auto* name : {"Toluene", "Benzene", "P-Xylene", "Acetophenone", "Linalool"}) {
        const auto m = named(name);
        const arise::chem::Perception perception{m};
        EXPECT_EQ(predict_carbon_shifts(m, perception, table), predict_carbon_shifts(m, table))
            << name;
    }
}

TEST(ShiftTable, FilledFromAddsOnlyTheCodesTheTableLacks) {
    // Toluene at 25 ppm fills first; benzene at 10 ppm only fills the gaps. Benzene's ring
    // carbon looks like toluene's at radius 0 (kept at 25), but at radius 4 every toluene ring
    // carbon sees the substituted carbon, so benzene's code there is new (added at 10).
    const auto toluene = toluene_table();
    const auto benzene_molecule = named("Benzene");
    const auto shifts = carbons_at(benzene_molecule, 10.0);
    const std::vector<ShiftExample> examples = {{.molecule = &benzene_molecule, .shifts = shifts}};
    const auto benzene = ShiftTable::build(examples, 6);
    const auto filled = toluene.filled_from(benzene);
    EXPECT_EQ(filled.max_radius(), toluene.max_radius());
    EXPECT_EQ(filled.find(0, code_of(benzene_molecule, 0, 0)),
              toluene.find(0, code_of(benzene_molecule, 0, 0)));
    EXPECT_EQ(filled.find(4, code_of(benzene_molecule, 0, 4)),
              benzene.find(4, code_of(benzene_molecule, 0, 4)));
    EXPECT_FALSE(toluene.find(4, code_of(benzene_molecule, 0, 4)));
    EXPECT_EQ(filled.entries(4), toluene.entries(4) + 1);
    EXPECT_EQ(filled.entries(5), 0U);                    // radii past this table's are not taken
    const auto read = ShiftTable::read(filled.write());  // still strictly ascending
    ASSERT_TRUE(read) << read.error().message;
    EXPECT_EQ(read.value(), filled);
}

TEST(ShiftTable, FilledFromAnEmptyTableChangesNothing) {
    const auto toluene = toluene_table();
    EXPECT_EQ(toluene.filled_from(ShiftTable{}), toluene);
}

TEST(PredictCarbonShifts, ATrainingMoleculeMatchesAtTheWidestRadius) {
    const auto toluene = named("Toluene");
    const auto predictions =
        predict_carbon_shifts(toluene, toluene_table(), PredictOptions{.max_radius = 4});
    ASSERT_EQ(predictions.size(), toluene.atoms().size());
    const arise::predict::ShiftPrediction matched{
        .shift = Ppm{25.0},
        .radius = 4,
        .spread = Ppm{0.0},  // one molecule
        .molecules = 1,
    };
    for (std::size_t atom = 0; atom < predictions.size(); ++atom) {
        const bool carbon = toluene.atoms()[atom].element == Element::C;
        EXPECT_EQ(predictions[atom], carbon ? matched : arise::predict::ShiftPrediction{}) << atom;
    }
}

TEST(PredictCarbonShifts, AnUnseenSurroundingFallsBackToANarrowerRadius) {
    // Ethylbenzene's ring carbons share narrow surroundings with toluene's, not wide ones.
    const auto ethylbenzene = named("Ethylbenzene");
    const auto predictions = predict_carbon_shifts(ethylbenzene, toluene_table());
    bool fell_back = false;
    for (std::size_t atom = 0; atom < predictions.size(); ++atom) {
        if (predictions[atom].shift) {
            EXPECT_LT(predictions[atom].radius, 4) << atom;
            fell_back = true;
        }
    }
    EXPECT_TRUE(fell_back);
}

TEST(PredictCarbonShifts, ASurroundingNeverSeenEvenAloneGivesNoPrediction) {
    const auto methane = named("Methane");
    const auto shifts = carbons_at(methane, 5.0);
    const std::vector<ShiftExample> examples = {{.molecule = &methane, .shifts = shifts}};
    const auto table = ShiftTable::build(examples, 2);
    const auto ethanol = named("Ethanol");
    for (const auto& prediction : predict_carbon_shifts(ethanol, table)) {
        EXPECT_FALSE(prediction.shift);
        EXPECT_EQ(prediction.radius, -1);
    }
}

TEST(PredictCarbonShifts, SurroundingsSeenTooRarelyAreSkipped) {
    // Toluene once at 25 ppm and benzene three times at 10 ppm: toluene's own ring carbons
    // match it at radius 4 with one molecule, but with min_molecules = 2 they fall back to a
    // radius where benzene's three molecules count too.
    const auto toluene = named("Toluene");
    const auto benzene = named("Benzene");
    const auto t = carbons_at(toluene, 25.0);
    const auto b = carbons_at(benzene, 10.0);
    const std::vector<ShiftExample> examples = {
        {.molecule = &toluene, .shifts = t},
        {.molecule = &benzene, .shifts = b},
        {.molecule = &benzene, .shifts = b},
        {.molecule = &benzene, .shifts = b},
    };
    const auto table = ShiftTable::build(examples, 4);
    const auto strict = predict_carbon_shifts(toluene, table, PredictOptions{.min_molecules = 2});
    const auto loose = predict_carbon_shifts(toluene, table, PredictOptions{.min_molecules = 1});
    const auto has_shift = [](const arise::predict::ShiftPrediction& p) {
        return p.shift.has_value();
    };
    EXPECT_TRUE(std::all_of(loose.begin(), loose.end(),
                            [&](const auto& p) { return !has_shift(p) || p.radius == 4; }));
    EXPECT_TRUE(std::all_of(strict.begin(), strict.end(), [&](const auto& p) {
        return !has_shift(p) || (p.molecules >= 2 && p.radius < 4);
    }));
    EXPECT_TRUE(std::any_of(strict.begin(), strict.end(), has_shift));
}

TEST(PredictCarbonShifts, NeverLooksWiderThanTheTableOrTheOptions) {
    const auto toluene = named("Toluene");
    for (const auto& p : predict_carbon_shifts(toluene, toluene_table(), {.max_radius = 2})) {
        EXPECT_LE(p.radius, 2);
    }
    for (const auto& p : predict_carbon_shifts(toluene, toluene_table(), {.max_radius = 9})) {
        EXPECT_LE(p.radius, 4);
    }
}

}  // namespace
