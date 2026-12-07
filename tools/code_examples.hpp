#pragma once
// The molecules behind one row of the 13C shift table (the engine-2 plan, P3, 2026-12-07).
// A row's sphere code is a hash, so a chemist cannot read which carbon it describes; this
// finds training molecules with a carbon of that code. Development-only, for
// tools/explain_code.

#include "group_shifts.hpp"

#include <cstddef>
#include <cstdint>
#include <optional>
#include <span>
#include <string>
#include <string_view>
#include <vector>

namespace arise::tools {

/// One molecule with the code: its first carbon (in atom order) whose code it is.
struct CodeExample {
    long long id = 0;
    std::string smiles;
    std::size_t atom = 0;
    double shift = 0;  // ppm, that carbon's assigned shift
};

/// What find_code found.
struct CodeSearch {
    std::vector<CodeExample> examples;  // at most `limit`, in record order
    /// Molecules with a carbon of the code that has a shift: the table row's molecule count.
    std::size_t molecules = 0;
    /// Per such molecule, the median shift of its carbons with the code (ppm), as the table
    /// takes them; their median and spread are the row's.
    std::vector<double> shifts;
    std::size_t skipped = 0;  // records whose SMILES is unreadable or shifts mismatch atoms
};

/// The records with a carbon whose sphere code at `radius` is `code` and which has a
/// shift, counted as predict::ShiftTable::build counts them. A negative radius finds
/// nothing.
[[nodiscard]] CodeSearch find_code(std::span<const ShiftRecord> records, int radius,
                                   std::uint64_t code, std::size_t limit);

/// Where each atom of `smiles` starts, in the order ARISE's SMILES reader numbers atoms:
/// a bracket atom at its '[', an organic-subset atom at its first letter (Cl and Br are one
/// atom each). Ring-bond digits, bonds, branches and dots are skipped.
[[nodiscard]] std::vector<std::size_t> smiles_atom_offsets(std::string_view smiles);

/// A sphere code written in hexadecimal (1 to 16 digits, optional "0x"), as the table dump
/// prints it.
[[nodiscard]] std::optional<std::uint64_t> parse_code(std::string_view text);

}  // namespace arise::tools
