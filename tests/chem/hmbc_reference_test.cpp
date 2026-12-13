// P5 part A (docs/methods/p5_hmbc.md): how many bonds separate the hydrogen and the carbon of
// each assigned HMBC cross peak, in BMRB (bmrb_hmbc.tsv) and nmrshiftdb2 (nmrshiftdb2_hmbc.tsv),
// counted with chem::bond_distances on ARISE's reading of each structure; and, on BMRB, how
// far HMBC coordinates lie from the same sample's 1D 13C peaks and HSQC 1H coordinates.
// The first tests check the data against the files' own headers and the structures; the
// report prints the measurement (results in docs/results.md).

#include "arise/chem/molecule.hpp"
#include "arise/chem/perception.hpp"
#include "arise/hmbc/partners.hpp"
#include "arise/io/carbon_csv.hpp"
#include "arise/io/peak_csv.hpp"
#include "bmrb_cases.hpp"
#include "nmrshiftdb_hmbc.hpp"
#include "reference_fixtures.hpp"

#include <gtest/gtest.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <iomanip>
#include <iostream>
#include <limits>
#include <optional>
#include <sstream>
#include <string>
#include <string_view>
#include <vector>

namespace {

using arise::chem::Element;
using arise::chem::Molecule;

// ---- the files' own counts ------------------------------------------------------

// The number just before `marker` on the header line that contains it (e.g. "653" in
// "# 653 cross peaks; ..."), or empty.
std::optional<std::size_t> header_count(std::string_view text, std::string_view marker) {
    for (const auto line : arise::test::bmrb_detail::split(text, '\n')) {
        if (!line.starts_with('#')) {
            continue;
        }
        const auto at = line.find(marker);
        if (at == std::string_view::npos) {
            continue;
        }
        auto end = at;
        while (end > 0 && line[end - 1] == ' ') {
            --end;
        }
        auto start = end;
        while (start > 0 && line[start - 1] >= '0' && line[start - 1] <= '9') {
            --start;
        }
        if (start == end) {
            return std::nullopt;
        }
        return std::stoul(std::string{line.substr(start, end - start)});
    }
    return std::nullopt;
}

TEST(HmbcReference, BmrbHmbcPeaksAreTheFilesCounts) {
    const std::string text = arise::test::join_chunks(arise::test::kBmrbHmbcChunks);
    const auto lists = header_count(text, " HMBC list read");
    const auto peaks = header_count(text, " cross peaks;");
    ASSERT_TRUE(lists && peaks) << "header counts not found";
    std::size_t with_hmbc = 0;
    std::size_t found = 0;
    for (const auto& one : arise::test::bmrb_cases()) {
        const auto hmbc = one.list("HMBC");
        with_hmbc += hmbc.empty() ? 0U : 1U;
        found += hmbc.size();
    }
    EXPECT_EQ(with_hmbc, *lists);
    EXPECT_EQ(found, *peaks);
}

TEST(HmbcReference, NmrshiftdbHmbcPeaksAreTheFilesCounts) {
    const std::string text = arise::test::join_chunks(arise::test::kNmrshiftdbHmbcChunks);
    const auto records = header_count(text, " give ");
    const auto peaks = header_count(text, " usable cross");
    ASSERT_TRUE(records && peaks) << "header counts not found";
    std::size_t found = 0;
    for (const auto& record : arise::test::nmrshiftdb_hmbc_records()) {
        found += record.peaks.size();
    }
    EXPECT_EQ(arise::test::nmrshiftdb_hmbc_records().size(), *records);
    EXPECT_EQ(found, *peaks);
}

// ---- one cross peak, read against its structure -----------------------------------

enum class Bearer : std::uint8_t { Carbon, Other, Mixed };

struct PeakPath {
    Bearer bearer = Bearer::Carbon;
    int bonds = 0;  // 1 + the shortest path, over every pair of assigned atoms
    bool ambiguous = false;
};

// The peak's bond count, or a reason it cannot be read: an index past the molecule, a 13C
// atom that is not carbon, or a 1H atom without hydrogens.
struct PathOrProblem {
    std::optional<PeakPath> path;
    std::string problem;
};

PathOrProblem peak_path(const Molecule& molecule, const std::vector<std::vector<int>>& rows,
                        const std::vector<std::size_t>& h_atoms,
                        const std::vector<std::size_t>& c_atoms) {
    const auto count = molecule.atoms().size();
    std::size_t carbons = 0;
    for (const auto atom : h_atoms) {
        if (atom >= count || molecule.hydrogen_count(atom) == 0) {
            return {.path = std::nullopt, .problem = "a 1H atom past the molecule or without H"};
        }
        carbons += molecule.atoms()[atom].element == Element::C ? 1U : 0U;
    }
    for (const auto atom : c_atoms) {
        if (atom >= count || molecule.atoms()[atom].element != Element::C) {
            return {.path = std::nullopt, .problem = "a 13C atom past the molecule or not carbon"};
        }
    }
    int shortest = std::numeric_limits<int>::max();
    for (const auto h : h_atoms) {
        for (const auto c : c_atoms) {
            shortest = std::min(shortest, rows[h][c]);
        }
    }
    auto bearer = Bearer::Mixed;
    if (carbons == h_atoms.size()) {
        bearer = Bearer::Carbon;
    } else if (carbons == 0U) {
        bearer = Bearer::Other;
    }
    return {
        .path =
            PeakPath{
                .bearer = bearer,
                .bonds = 1 + shortest,
                .ambiguous = h_atoms.size() > 1 || c_atoms.size() > 1,
            },
        .problem = {},
    };
}

std::vector<std::vector<int>> distance_rows(const Molecule& molecule) {
    std::vector<std::vector<int>> rows;
    rows.reserve(molecule.atoms().size());
    for (std::size_t atom = 0; atom < molecule.atoms().size(); ++atom) {
        auto row = arise::chem::bond_distances(molecule, atom);
        EXPECT_TRUE(row.ok());
        rows.push_back(row.ok() ? std::move(row).value() : std::vector<int>{});
    }
    return rows;
}

// ---- tallies and statistics ---------------------------------------------------------

// Bond counts 1, 2, 3, 4 and 5 or more.
constexpr std::size_t kBins = 5;

struct Tally {
    std::array<std::size_t, kBins> bins{};
    std::size_t ambiguous = 0;
    std::size_t total = 0;

    void add(const PeakPath& path) {
        const auto bin = static_cast<std::size_t>(std::clamp(path.bonds, 1, 5) - 1);
        ++bins[bin];
        ambiguous += path.ambiguous ? 1U : 0U;
        ++total;
    }
};

struct Source {
    Tally on_carbon;
    Tally other;
    Tally mixed;
    std::size_t unassigned = 0;  // a side without atoms
    std::vector<std::string> problems;
    std::size_t spectra = 0;
};

// The 95% Wilson score interval of k successes in n (Wilson 1927, J. Am. Stat. Assoc. 22:209).
std::pair<double, double> wilson(std::size_t k, std::size_t n) {
    constexpr double kZ = 1.959963984540054;
    const auto count = static_cast<double>(n);
    const double p = static_cast<double>(k) / count;
    const double z2 = kZ * kZ;
    const double centre = (p + (z2 / (2 * count))) / (1 + (z2 / count));
    const double half =
        (kZ / (1 + (z2 / count))) * std::sqrt((p * (1 - p) / count) + (z2 / (4 * count * count)));
    return {centre - half, centre + half};
}

std::string percent(double share) {
    std::ostringstream out;
    out << std::fixed << std::setprecision(1) << 100 * share;
    return out.str();
}

void print_tally(std::string_view source, std::string_view bearer, const Tally& tally) {
    std::cout << "[ P5 part A ] " << source << ", H on " << bearer << ": " << tally.total
              << " cross peaks";
    if (tally.total == 0) {
        std::cout << '\n';
        return;
    }
    std::cout << "; " << tally.ambiguous << " with an ambiguous assignment\n";
    constexpr std::array<std::string_view, kBins> kNames{
        "1 bond", "2 bonds", "3 bonds", "4 bonds", "5+ bonds",
    };
    for (std::size_t bin = 0; bin < kBins; ++bin) {
        const auto [low, high] = wilson(tally.bins[bin], tally.total);
        std::cout << "    " << kNames[bin] << ": " << tally.bins[bin] << " ("
                  << percent(static_cast<double>(tally.bins[bin]) /
                             static_cast<double>(tally.total))
                  << "%, 95% interval " << percent(low) << "-" << percent(high) << "%)\n";
    }
}

void add_peak(Source& source, std::string_view id, const Molecule& molecule,
              const std::vector<std::vector<int>>& rows, const std::vector<std::size_t>& h_atoms,
              const std::vector<std::size_t>& c_atoms) {
    if (h_atoms.empty() || c_atoms.empty()) {
        ++source.unassigned;
        return;
    }
    const auto read = peak_path(molecule, rows, h_atoms, c_atoms);
    if (!read.path) {
        source.problems.push_back(std::string{id} + ": " + read.problem);
        return;
    }
    switch (read.path->bearer) {
        case Bearer::Carbon:
            source.on_carbon.add(*read.path);
            break;
        case Bearer::Other:
            source.other.add(*read.path);
            break;
        case Bearer::Mixed:
            source.mixed.add(*read.path);
            break;
    }
}

Source bmrb_source() {
    Source source;
    for (const auto& one : arise::test::bmrb_cases()) {
        const auto hmbc = one.list("HMBC");
        if (hmbc.empty()) {
            continue;
        }
        ++source.spectra;
        const auto molecule = arise::chem::parse_smiles(one.smiles);
        if (!molecule.ok()) {
            source.problems.push_back(one.id() + ": structure not read");
            continue;
        }
        const auto rows = distance_rows(molecule.value());
        for (const auto& peak : hmbc) {
            add_peak(source, one.id(), molecule.value(), rows, peak.h_atoms, peak.c_atoms);
        }
    }
    return source;
}

Source nmrshiftdb_source() {
    Source source;
    for (const auto& record : arise::test::nmrshiftdb_hmbc_records()) {
        ++source.spectra;
        const auto id = std::to_string(record.id);
        const auto molecule = arise::chem::parse_smiles(record.smiles);
        if (!molecule.ok()) {
            source.problems.push_back(id + ": structure not read");
            continue;
        }
        const auto rows = distance_rows(molecule.value());
        for (const auto& peak : record.peaks) {
            add_peak(source, id, molecule.value(), rows, peak.h_atoms, peak.c_atoms);
        }
    }
    return source;
}

const Source& bmrb() {
    static const Source source = bmrb_source();
    return source;
}

const Source& nmrshiftdb() {
    static const Source source = nmrshiftdb_source();
    return source;
}

TEST(HmbcReference, EveryAssignedAtomFitsItsStructure) {
    for (const auto* source : {&bmrb(), &nmrshiftdb()}) {
        std::string listing;
        for (const auto& problem : source->problems) {
            listing += "\n  " + problem;
        }
        EXPECT_TRUE(source->problems.empty()) << listing;
    }
    EXPECT_GT(bmrb().on_carbon.total, 0U);
    EXPECT_GT(nmrshiftdb().on_carbon.total, 0U);
    // nmrshiftdb2's builder keeps only cross peaks with atoms on both sides.
    EXPECT_EQ(nmrshiftdb().unassigned, 0U);
}

// ---- BMRB coordinates against the same sample's 1D 13C and HSQC ----------------------

// Nearest-rank percentile of sorted values (q in (0, 1]).
double nearest_rank(const std::vector<double>& sorted, double q) {
    const auto rank = static_cast<std::size_t>(std::ceil(q * static_cast<double>(sorted.size())));
    return sorted[std::max<std::size_t>(rank, 1) - 1];
}

// The distance from `value` to the nearest of `others`, or empty if there are none.
std::optional<double> nearest(double value, const std::vector<double>& others) {
    std::optional<double> best;
    for (const auto other : others) {
        const double gap = std::abs(value - other);
        if (!best || gap < *best) {
            best = gap;
        }
    }
    return best;
}

// Whether ARISE's readers would accept every coordinate of the list: 1H within
// io::kMinProtonShift..kMaxProtonShift and 13C within io::kMinCarbonShift..kMaxCarbonShift.
// The readers reject a whole file with one value outside, which almost always means a
// swapped or wrong column; such a list is left out of the gap measurement (method, Changes).
bool readable(const std::vector<arise::test::BmrbPeak>& peaks) {
    return std::all_of(peaks.begin(), peaks.end(), [](const arise::test::BmrbPeak& peak) {
        const bool proton = !peak.h_shift || (*peak.h_shift >= arise::io::kMinProtonShift.value() &&
                                              *peak.h_shift <= arise::io::kMaxProtonShift.value());
        const bool carbon = !peak.c_shift || (*peak.c_shift >= arise::io::kMinCarbonShift.value() &&
                                              *peak.c_shift <= arise::io::kMaxCarbonShift.value());
        return proton && carbon;
    });
}

std::vector<double> shifts_of(const std::vector<arise::test::BmrbPeak>& peaks, bool carbon) {
    std::vector<double> found;
    for (const auto& peak : peaks) {
        const auto& value = carbon ? peak.c_shift : peak.h_shift;
        if (value) {
            found.push_back(*value);
        }
    }
    return found;
}

void print_gaps(std::string_view what, std::vector<double> gaps, std::size_t without) {
    std::sort(gaps.begin(), gaps.end());
    std::cout << "[ P5 part A ] BMRB, " << what << ": " << gaps.size() << " cross peaks ("
              << without << " without that list)";
    if (!gaps.empty()) {
        std::cout << "; median " << nearest_rank(gaps, 0.5) << ", p90 " << nearest_rank(gaps, 0.9)
                  << ", p95 " << nearest_rank(gaps, 0.95) << " ppm";
    }
    std::cout << '\n';
}

// The HMBC coordinates' distances to the same sample's 1D 13C peaks and HSQC 1H coordinates,
// with the count of cross peaks that had no such list to compare with.
struct Gaps {
    std::vector<double> carbon;
    std::vector<double> proton;
    std::size_t no_carbon_list = 0;
    std::size_t no_hsqc = 0;
    std::size_t unreadable = 0;
};

// The names of the case's lists ARISE's readers reject ("HMBC 13C HSQC "), or empty.
std::string rejected_lists(const arise::test::BmrbCase& one) {
    std::string names;
    for (const auto* list : {"HMBC", "13C", "HSQC"}) {
        if (!readable(one.list(list))) {
            names += std::string{list} + " ";
        }
    }
    return names;
}

void add_gaps(const arise::test::BmrbCase& one, Gaps& gaps) {
    const auto carbons = shifts_of(one.list("13C"), true);
    const auto protons = shifts_of(one.list("HSQC"), false);
    for (const auto& peak : one.list("HMBC")) {
        const auto c = peak.c_shift ? nearest(*peak.c_shift, carbons) : std::nullopt;
        const auto h = peak.h_shift ? nearest(*peak.h_shift, protons) : std::nullopt;
        if (c) {
            gaps.carbon.push_back(*c);
        } else {
            ++gaps.no_carbon_list;
        }
        if (h) {
            gaps.proton.push_back(*h);
        } else {
            ++gaps.no_hsqc;
        }
    }
}

// The gaps of every BMRB spectrum with an HMBC list, leaving out (and, when `report`,
// naming) those with a list ARISE's readers reject.
Gaps coordinate_gaps(bool report) {
    Gaps gaps;
    for (const auto& one : arise::test::bmrb_cases()) {
        if (one.list("HMBC").empty()) {
            continue;
        }
        const auto rejected = rejected_lists(one);
        if (!rejected.empty()) {
            if (report) {
                std::cout << "[ P5 part A ] BMRB " << one.id()
                          << " left out of the gaps: " << rejected
                          << "list outside ARISE's shift windows (" << one.list("HMBC").size()
                          << " HMBC cross peaks)\n";
            }
            ++gaps.unreadable;
            continue;
        }
        add_gaps(one, gaps);
    }
    return gaps;
}

// The method's tolerance rule (part B): the 95th percentile, rounded up to the next 0.01 ppm.
double tolerance_by_rule(std::vector<double> gaps) {
    std::sort(gaps.begin(), gaps.end());
    return std::ceil(nearest_rank(gaps, 0.95) * 100.0) / 100.0;
}

TEST(HmbcReference, TolerancesAreThePartAPercentiles) {
    const auto gaps = coordinate_gaps(false);
    ASSERT_FALSE(gaps.proton.empty());
    ASSERT_FALSE(gaps.carbon.empty());
    const arise::hmbc::MatchOptions defaults;
    EXPECT_NEAR(defaults.proton_tolerance.value(), tolerance_by_rule(gaps.proton), 1e-12);
    EXPECT_NEAR(defaults.carbon_tolerance.value(), tolerance_by_rule(gaps.carbon), 1e-12);
}

void print_coordinate_gaps() {
    const auto gaps = coordinate_gaps(true);
    std::cout << "[ P5 part A ] BMRB: " << gaps.unreadable
              << " spectra left out of the gaps (a list ARISE's readers reject)\n";
    print_gaps("13C coordinate to the nearest 1D 13C peak", gaps.carbon, gaps.no_carbon_list);
    print_gaps("1H coordinate to the nearest HSQC 1H coordinate", gaps.proton, gaps.no_hsqc);
}

TEST(HmbcReference, PartABondCountsReport) {
    const std::array<std::pair<std::string_view, const Source*>, 2> sources{
        std::pair<std::string_view, const Source*>{"BMRB", &bmrb()},
        std::pair<std::string_view, const Source*>{"nmrshiftdb2", &nmrshiftdb()},
    };
    for (const auto& [name, source] : sources) {
        std::cout << "[ P5 part A ] " << name << ": " << source->spectra << " HMBC spectra; "
                  << source->unassigned << " cross peaks without atoms on one side\n";
        print_tally(name, "carbon", source->on_carbon);
        print_tally(name, "other atoms", source->other);
        print_tally(name, "carbon or other (ambiguous)", source->mixed);
    }
    print_coordinate_gaps();
}

}  // namespace
