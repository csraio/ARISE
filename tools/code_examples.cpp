#include "code_examples.hpp"

#include "arise/chem/molecule.hpp"
#include "arise/chem/perception.hpp"

#include <algorithm>
#include <cctype>

namespace arise::tools {

namespace {

// The middle value, or the mean of the middle two (predict::ShiftTable's rule).
double median_of(std::vector<double>& values) {
    std::sort(values.begin(), values.end());
    const std::size_t middle = values.size() / 2;
    return values.size() % 2 == 1 ? values[middle] : (values[middle - 1] + values[middle]) / 2;
}

}  // namespace

CodeSearch find_code(std::span<const ShiftRecord> records, int radius, std::uint64_t code,
                     std::size_t limit) {
    CodeSearch search;
    if (radius < 0) {
        return search;
    }
    for (const auto& record : records) {
        const auto molecule = chem::parse_smiles(record.smiles);
        if (!molecule || molecule.value().atoms().size() != record.shifts.size()) {
            ++search.skipped;
            continue;
        }
        const auto& atoms = molecule.value().atoms();
        const auto codes = chem::sphere_codes(molecule.value(), radius);
        std::vector<double> values;
        std::size_t first = atoms.size();
        for (std::size_t atom = 0; atom < atoms.size(); ++atom) {
            const auto& shift = record.shifts[atom];
            if (shift && atoms[atom].element == chem::Element::C &&
                codes.code(atom, radius) == code) {
                first = values.empty() ? atom : first;
                values.push_back(*shift);
            }
        }
        if (values.empty()) {
            continue;
        }
        ++search.molecules;
        if (search.examples.size() < limit) {
            search.examples.push_back({
                .id = record.id,
                .smiles = std::string{record.smiles},
                .atom = first,
                .shift = values.front(),
            });
        }
        search.shifts.push_back(median_of(values));
    }
    return search;
}

std::vector<std::size_t> smiles_atom_offsets(std::string_view smiles) {
    std::vector<std::size_t> offsets;
    for (std::size_t i = 0; i < smiles.size(); ++i) {
        const char c = smiles[i];
        if (c == '[') {
            offsets.push_back(i);
            const auto close = smiles.find(']', i);
            i = close == std::string_view::npos ? smiles.size() : close;
        } else if (c == '%') {
            i += 2;  // a two-digit ring-bond number
        } else if (std::isalpha(static_cast<unsigned char>(c)) != 0) {
            offsets.push_back(i);
            const bool two_letters = i + 1 < smiles.size() && ((c == 'C' && smiles[i + 1] == 'l') ||
                                                               (c == 'B' && smiles[i + 1] == 'r'));
            i += two_letters ? 1 : 0;
        }
    }
    return offsets;
}

std::optional<std::uint64_t> parse_code(std::string_view text) {
    if (text.starts_with("0x") || text.starts_with("0X")) {
        text.remove_prefix(2);
    }
    if (text.empty() || text.size() > 16) {
        return std::nullopt;
    }
    std::uint64_t value = 0;
    for (const char c : text) {
        const auto u = static_cast<unsigned char>(c);
        if (std::isxdigit(u) == 0) {
            return std::nullopt;
        }
        const int digit = std::isdigit(u) != 0 ? c - '0' : std::tolower(u) - 'a' + 10;
        value = (value << 4U) | static_cast<std::uint64_t>(digit);
    }
    return value;
}

}  // namespace arise::tools
