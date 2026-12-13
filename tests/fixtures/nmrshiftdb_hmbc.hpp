#pragma once
// Reader for tests/data/reference/nmrshiftdb2_hmbc.tsv (built by
// scripts/build_reference_sets.py --hmbc; P5 part A, docs/methods/p5_hmbc.md): the assigned
// cross peaks of every in-scope nmrshiftdb2 1H-13C HMBC list. A malformed line fails the
// calling test.

#include "bmrb_cases.hpp"
#include "reference_fixtures.hpp"

#include <gtest/gtest.h>

#include <cstddef>
#include <limits>
#include <string>
#include <vector>

namespace arise::test {

// One cross peak. Atoms are indices into the record's SMILES atoms: on the 1H side the atom
// each assigned H is bonded to, on the 13C side the carbon.
struct HmbcPeak {
    double h_shift = 0;
    double c_shift = 0;
    std::vector<std::size_t> h_atoms;
    std::vector<std::size_t> c_atoms;
};

// One nmrshiftdb2 record with its usable HMBC cross peaks, in file order.
struct HmbcRecord {
    long long id = 0;
    std::string smiles;
    std::vector<HmbcPeak> peaks;
};

namespace hmbc_detail {

inline std::vector<HmbcRecord> read_records() {
    std::vector<HmbcRecord> records;
    const std::string text = join_chunks(kNmrshiftdbHmbcChunks);
    for (const auto line : bmrb_detail::data_lines(text)) {
        const auto fields = bmrb_detail::split(line, '\t');
        if (fields.size() != 7) {
            ADD_FAILURE() << "malformed nmrshiftdb2 HMBC line: " << line;
            continue;
        }
        const auto id = std::stoll(std::string{fields[0]});
        if (records.empty() || records.back().id != id) {
            records.push_back({.id = id, .smiles = std::string{fields[1]}, .peaks = {}});
        }
        auto& record = records.back();
        // Indices are range-checked by the tests against ARISE's reading of the SMILES.
        constexpr auto kAnyIndex = std::numeric_limits<std::size_t>::max();
        const auto h = bmrb_detail::shift(fields[3], line);
        const auto c = bmrb_detail::shift(fields[4], line);
        if (!h || !c || fields[1] != record.smiles) {
            ADD_FAILURE() << "nmrshiftdb2 HMBC line without both shifts, or a changed SMILES: "
                          << line;
            continue;
        }
        record.peaks.push_back({
            .h_shift = *h,
            .c_shift = *c,
            .h_atoms = bmrb_detail::atoms(fields[5], kAnyIndex, line),
            .c_atoms = bmrb_detail::atoms(fields[6], kAnyIndex, line),
        });
    }
    return records;
}

}  // namespace hmbc_detail

// Every record, read once per test binary.
inline const std::vector<HmbcRecord>& nmrshiftdb_hmbc_records() {
    static const std::vector<HmbcRecord> records = hmbc_detail::read_records();
    return records;
}

}  // namespace arise::test
