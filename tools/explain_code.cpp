// Development-only (the engine-2 plan, P3, 2026-12-07): shows which carbon a row of the 13C
// shift table describes. Usage:
//   arise_explain_code <radius> <code> <extract.tsv>... [--limit N]
// <code> is the row's sphere code in hexadecimal, as the table dump prints it. Each file is
// in the 13C extract's format (the nmrshiftdb2 extract, or self-training labels). For each
// file it prints how many molecules have a carbon of that code (the table row's molecule
// count, when the file is what the row was built from), the median and spread of their
// shifts, and up to N examples (default 5) with a '^' under the carbon.
#include "code_examples.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <exception>
#include <fstream>
#include <iostream>
#include <span>
#include <sstream>
#include <string>
#include <vector>

namespace {

std::string read_file(const std::string& path) {
    std::ifstream in(path);
    std::ostringstream text;
    text << in.rdbuf();
    return text.str();
}

double median_of(std::vector<double> values) {
    std::sort(values.begin(), values.end());
    const std::size_t middle = values.size() / 2;
    return values.size() % 2 == 1 ? values[middle] : (values[middle - 1] + values[middle]) / 2;
}

void print_example(const arise::tools::CodeExample& example) {
    std::cout << "  id " << example.id << ", atom " << example.atom << ", " << example.shift
              << " ppm\n    " << example.smiles << "\n";
    const auto offsets = arise::tools::smiles_atom_offsets(example.smiles);
    if (example.atom < offsets.size()) {
        std::cout << "    " << std::string(offsets[example.atom], ' ') << "^\n";
    }
}

void explain(const std::string& path, int radius, std::uint64_t code, std::size_t limit) {
    const std::string text = read_file(path);
    const auto records = arise::tools::parse_shift_extract(text);
    const auto found = arise::tools::find_code(records, radius, code, limit);
    std::cout << path << ": " << found.molecules << " molecules";
    if (!found.shifts.empty()) {
        const double median = median_of(found.shifts);
        std::vector<double> deviations;
        deviations.reserve(found.shifts.size());
        for (const double shift : found.shifts) {
            deviations.push_back(std::abs(shift - median));
        }
        std::cout << ", median " << median << " ppm, spread " << median_of(deviations) << " ppm";
    }
    std::cout << " (" << records.size() << " records, " << found.skipped << " unreadable)\n";
    for (const auto& example : found.examples) {
        print_example(example);
    }
}

int run(std::span<char*> args) {
    std::size_t limit = 5;
    std::vector<std::string> files;
    for (std::size_t i = 3; i < args.size(); ++i) {
        if (std::string{args[i]} == "--limit" && i + 1 < args.size()) {
            limit = static_cast<std::size_t>(std::stoul(args[++i]));
        } else {
            files.emplace_back(args[i]);
        }
    }
    const auto code = args.size() > 2 ? arise::tools::parse_code(args[2]) : std::nullopt;
    if (files.empty() || !code) {
        std::cerr << "usage: arise_explain_code <radius> <code> <extract.tsv>... [--limit N]\n";
        return 2;
    }
    const int radius = std::stoi(args[1]);
    std::cout << "radius " << radius << ", code " << args[2] << "\n";
    for (const auto& file : files) {
        explain(file, radius, *code, limit);
    }
    return 0;
}

}  // namespace

int main(int argc, char** argv) {
    // A development tool: report any exception (a bad number, a failed read) and fail.
    try {
        return run(std::span<char*>{argv, static_cast<std::size_t>(argc)});
    } catch (const std::exception& error) {
        std::cerr << "arise_explain_code: " << error.what() << "\n";
        return 1;
    }
}
