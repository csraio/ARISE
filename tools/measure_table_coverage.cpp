// Development-only (docs/methods/coconut_coverage.md): measures how widely a 13C shift
// table matches the carbons of a structure set.
// Usage:
//   arise_table_coverage <table.arst> <input.tsv> <per_molecule.tsv> <missing.tsv> [--top N]
// <input.tsv>: lines "identifier<TAB>SMILES[<TAB>more columns]"; lines starting with '#'
// are copied into both outputs' headers. Writes, per input line, the identifier, whether
// ARISE's reader accepted the SMILES, the carbon count, the carbons matched at each widest
// radius (-1 = none, then 0 up to the table's widest radius, at most 4), and the input's
// further columns; and the N (default 2000) surroundings missing from the most molecules
// (tools/table_coverage). Exits 1 on unreadable input files, 2 on bad arguments.
#include "arise/chem/molecule.hpp"
#include "arise/predict/shift_table.hpp"
#include "table_coverage.hpp"

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <exception>
#include <fstream>
#include <iostream>
#include <iterator>
#include <span>
#include <sstream>
#include <string>
#include <vector>

namespace {

constexpr int kBadArguments = 2;

bool read_bytes(const std::string& path, std::string& text) {
    std::ifstream in(path, std::ios::binary);
    if (!in) {
        return false;
    }
    text.assign(std::istreambuf_iterator<char>(in), std::istreambuf_iterator<char>());
    return true;
}

std::string hex(std::uint64_t code) {
    std::ostringstream out;
    out << "0x" << std::hex << code;
    return out.str();
}

struct Measurement {
    std::string header;
    std::string body;
    std::size_t lines = 0;
    std::size_t unreadable = 0;
    std::vector<std::size_t> carbons_at;
    arise::tools::MissingTally tally;
};

std::string radius_columns(int widest) {
    std::string columns = "carbons unmatched";
    for (int r = 0; r <= widest; ++r) {
        columns += ", carbons matched at radius " + std::to_string(r);
    }
    return columns;
}

// The table at `path`, or an error message.
arise::core::Result<arise::predict::ShiftTable> load_table(const std::string& path) {
    std::string text;
    if (!read_bytes(path, text)) {
        return arise::core::Error{
            .code = arise::core::ErrorCode::InvalidArgument,
            .message = "cannot read " + path,
        };
    }
    std::vector<std::byte> bytes(text.size());
    std::transform(text.begin(), text.end(), bytes.begin(),
                   [](char c) { return static_cast<std::byte>(c); });
    return arise::predict::ShiftTable::read(bytes);
}

// Measures one input row into `measurement`.
void measure_row(const arise::tools::CoverageInput& row, const arise::predict::ShiftTable& table,
                 Measurement& measurement) {
    ++measurement.lines;
    measurement.body += row.id;
    const auto molecule = arise::chem::parse_smiles(row.smiles);
    if (!molecule) {
        ++measurement.unreadable;
        measurement.body += "\tunreadable\t0";
        for (std::size_t r = 0; r < measurement.carbons_at.size(); ++r) {
            measurement.body += "\t0";
        }
    } else {
        const auto coverage = arise::tools::coverage_of(molecule.value(), table);
        std::size_t carbons = 0;
        for (const auto count : coverage.carbons_at) {
            carbons += count;
        }
        measurement.body += "\tok\t" + std::to_string(carbons);
        for (std::size_t r = 0; r < coverage.carbons_at.size(); ++r) {
            measurement.body += "\t" + std::to_string(coverage.carbons_at[r]);
            measurement.carbons_at[r] += coverage.carbons_at[r];
        }
        measurement.tally.add(row.id, coverage.missing);
    }
    measurement.body += row.rest.empty() ? "\n" : "\t" + row.rest + "\n";
}

// Measures every line of `input`; false (after a message) on a malformed line.
bool measure_all(const std::string& input, const arise::predict::ShiftTable& table,
                 Measurement& measurement) {
    std::istringstream lines(input);
    for (std::string line; std::getline(lines, line);) {
        if (line.empty()) {
            continue;
        }
        if (line.front() == '#') {
            measurement.header += "# input: " + line.substr(1) + "\n";
            continue;
        }
        const auto row = arise::tools::parse_coverage_input(line);
        if (!row) {
            std::cerr << "input line " << (measurement.lines + 1) << ": " << row.error().message
                      << "\n";
            return false;
        }
        measure_row(row.value(), table, measurement);
    }
    return true;
}

std::string summary_line(const Measurement& measurement) {
    std::string summary = "# Lines " + std::to_string(measurement.lines) +
                          ", unreadable by ARISE " + std::to_string(measurement.unreadable) +
                          "; carbons by widest match:";
    for (std::size_t r = 0; r < measurement.carbons_at.size(); ++r) {
        summary += " r" + std::to_string(static_cast<int>(r) - 1) + "=" +
                   std::to_string(measurement.carbons_at[r]);
    }
    return summary;
}

void write_missing(std::ostream& out, const Measurement& measurement, const std::string& summary,
                   std::size_t top) {
    const auto rows = measurement.tally.rows();
    out << measurement.header << summary << "\n"
        << "# The " << std::min(top, rows.size()) << " of " << rows.size()
        << " missing surroundings found in the most molecules: the first radius each\n"
        << "# carbon is not matched at, and its sphere code (decode it with "
           "arise_explain_code).\n"
        << "# Columns: radius, code, molecules, carbons, example identifier, example atom.\n";
    for (std::size_t i = 0; i < rows.size() && i < top; ++i) {
        const auto& row = rows[i];
        out << row.radius << "\t" << hex(row.code) << "\t" << row.molecules << "\t" << row.carbons
            << "\t" << row.example_id << "\t" << row.example_atom << "\n";
    }
}

int run(std::span<char*> args) {
    std::size_t top = 2000;
    std::vector<std::string> paths;
    for (std::size_t i = 1; i < args.size(); ++i) {
        const std::string arg{args[i]};
        if (arg == "--top" && i + 1 < args.size()) {
            top = static_cast<std::size_t>(std::stoul(args[++i]));
        } else {
            paths.push_back(arg);
        }
    }
    if (paths.size() != 4) {
        std::cerr << "usage: arise_table_coverage <table.arst> <input.tsv> <per_molecule.tsv> "
                     "<missing.tsv> [--top N]\n";
        return kBadArguments;
    }
    const auto table = load_table(paths[0]);
    std::string input;
    if (!table || !read_bytes(paths[1], input)) {
        std::cerr << (table ? "cannot read " + paths[1] : paths[0] + ": " + table.error().message)
                  << "\n";
        return 1;
    }
    const int widest =
        std::min(arise::predict::PredictOptions{}.max_radius, table.value().max_radius());
    Measurement measurement;
    measurement.header =
        "# Written by tools/measure_table_coverage.cpp (arise_table_coverage) with the table " +
        paths[0] + " (widest radius tried " + std::to_string(widest) + ").\n";
    measurement.carbons_at.assign(static_cast<std::size_t>(widest) + 2, 0);
    if (!measure_all(input, table.value(), measurement)) {
        return 1;
    }
    const auto summary = summary_line(measurement);
    std::ofstream per_molecule(paths[2]);
    per_molecule << measurement.header << summary << "\n"
                 << "# Columns: identifier, reader status, carbons, " << radius_columns(widest)
                 << ", then the input's further columns.\n"
                 << measurement.body;
    std::ofstream missing(paths[3]);
    write_missing(missing, measurement, summary, top);
    std::cerr << summary.substr(2) << "\n";
    if (!per_molecule || !missing) {
        std::cerr << "cannot write " << paths[2] << " or " << paths[3] << "\n";
        return 1;
    }
    return 0;
}

}  // namespace

int main(int argc, char** argv) {
    try {
        return run(std::span{argv, static_cast<std::size_t>(argc)});
    } catch (const std::exception& error) {
        std::cerr << "arise_table_coverage: " << error.what() << "\n";
    } catch (...) {
        std::cerr << "arise_table_coverage: unknown error\n";
    }
    return 1;
}
