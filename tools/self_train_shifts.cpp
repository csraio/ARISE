// Development-only (the engine-2 plan, P3): self-trains the 13C shift table on NMRexp.
// Usage:
//   arise_self_train_shifts <nmrshiftdb2_13c_all.tsv> <nmrexp_13c.tsv> <even|odd|all> [passes]
// The base table is built from the nmrshiftdb2 extract records with even IDs, odd IDs or all
// of them; build_nmrexp.py's spectra are assigned with it (tools/self_training). The confident
// assignments go to standard output in the extract's format. With an even or odd base, the
// other half of the extract (records whose structure the base did not see) is predicted with
// and without the assignments, and the error is reported on standard error.
#include "arise/chem/perception.hpp"
#include "group_shifts.hpp"
#include "self_training.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <exception>
#include <fstream>
#include <iostream>
#include <set>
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

// A readable extract record with its structure and shifts.
struct Record {
    long long id = 0;
    arise::chem::Molecule molecule;
    std::vector<std::optional<arise::core::Ppm>> shifts;
    std::vector<std::uint64_t> structure;  // sorted sphere codes at the widest radius
};

std::vector<Record> read_records(const std::vector<arise::tools::ShiftRecord>& rows) {
    std::vector<Record> records;
    for (const auto& row : rows) {
        auto molecule = arise::chem::parse_smiles(row.smiles);
        if (!molecule || molecule.value().atoms().size() != row.shifts.size()) {
            continue;
        }
        Record record{
            .id = row.id,
            .molecule = std::move(molecule).value(),
            .shifts = {},
            .structure = {},
        };
        for (const auto& shift : row.shifts) {
            record.shifts.push_back(shift ? std::optional{arise::core::Ppm{*shift}} : std::nullopt);
        }
        const int radius = static_cast<int>(record.molecule.atoms().size());
        const auto codes = arise::chem::sphere_codes(record.molecule, radius);
        for (std::size_t atom = 0; atom < codes.atoms(); ++atom) {
            record.structure.push_back(codes.code(atom, radius));
        }
        std::sort(record.structure.begin(), record.structure.end());
        records.push_back(std::move(record));
    }
    return records;
}

// Mean absolute error, coverage and per-radius errors of `table` on `tests`.
void report(const char* label, const std::vector<const Record*>& tests,
            const arise::predict::ShiftTable& table) {
    std::vector<std::vector<double>> by_radius;
    std::size_t carbons = 0;
    double total = 0;
    std::size_t predicted = 0;
    for (const auto* record : tests) {
        const auto predictions = arise::predict::predict_carbon_shifts(record->molecule, table);
        for (std::size_t atom = 0; atom < predictions.size(); ++atom) {
            const auto& observed = record->shifts[atom];
            const auto& p = predictions[atom].shift;
            if (record->molecule.atoms()[atom].element != arise::chem::Element::C ||
                !observed.has_value()) {
                continue;
            }
            ++carbons;
            if (p.has_value()) {
                const double error = std::abs(p->value() - observed->value());
                total += error;
                ++predicted;
                const auto radius = static_cast<std::size_t>(predictions[atom].radius);
                by_radius.resize(std::max(by_radius.size(), radius + 1));
                by_radius[radius].push_back(error);
            }
        }
    }
    std::cerr << "[ self-training ] " << label << ": predicted " << predicted << "/" << carbons
              << ", MAE " << (predicted > 0 ? total / static_cast<double>(predicted) : 0.0)
              << " ppm; by widest matched radius:";
    for (std::size_t r = 0; r < by_radius.size(); ++r) {
        double sum = 0;
        for (const double e : by_radius[r]) {
            sum += e;
        }
        std::cerr << " " << r << ": " << by_radius[r].size() << " carbons, MAE "
                  << (by_radius[r].empty() ? 0.0 : sum / static_cast<double>(by_radius[r].size()))
                  << ";";
    }
    std::cerr << "\n";
}

}  // namespace

namespace {
int run(std::span<char*> args);
}  // namespace

int main(int argc, char** argv) {
    // A development tool: report any exception (a bad number, a failed read) and fail.
    try {
        return run(std::span<char*>{argv, static_cast<std::size_t>(argc)});
    } catch (const std::exception& error) {
        std::cerr << "arise_self_train_shifts: " << error.what() << "\n";
        return 1;
    }
}

namespace {

int run(std::span<char*> args) {
    if (args.size() < 4 || args.size() > 5) {
        std::cerr << "usage: arise_self_train_shifts <nmrshiftdb2_13c_all.tsv> <nmrexp_13c.tsv> "
                     "<even|odd|all> [passes]\n";
        return 2;
    }
    const std::string base_half = args[3];
    if (base_half != "even" && base_half != "odd" && base_half != "all") {
        std::cerr << "the base must be even, odd or all\n";
        return 2;
    }
    arise::tools::SelfTrainingOptions options;
    if (args.size() == 5) {
        options.passes = std::stoi(args[4]);
    }
    const std::string extract_text = read_file(args[1]);
    const std::string nmrexp_text = read_file(args[2]);
    if (extract_text.empty() || nmrexp_text.empty()) {
        std::cerr << "cannot read the inputs\n";
        return 1;
    }
    const auto records = read_records(arise::tools::parse_shift_extract(extract_text));
    std::size_t malformed = 0;
    const auto spectra = arise::tools::parse_nmrexp(nmrexp_text, malformed);
    std::vector<arise::predict::ShiftExample> base;
    std::set<std::vector<std::uint64_t>> seen;
    for (const auto& record : records) {
        const bool even = record.id % 2 == 0;
        if (base_half == "all" || (base_half == "even") == even) {
            base.push_back({.molecule = &record.molecule, .shifts = record.shifts});
            seen.insert(record.structure);
        }
    }
    std::cerr << "[ self-training ] base " << base_half << ": " << base.size()
              << " records; NMRexp spectra " << spectra.size() << " (" << malformed
              << " malformed lines)\n";
    std::vector<arise::tools::PassStats> stats;
    const auto assigned = arise::tools::self_train(base, spectra, 4, options, stats);
    for (std::size_t pass = 0; pass < stats.size(); ++pass) {
        std::cerr << "[ self-training ] pass " << pass + 1 << ": " << stats[pass].molecules
                  << " of " << stats[pass].records << " spectra kept, " << stats[pass].carbons
                  << " carbons assigned\n";
    }
    std::cout << arise::tools::to_extract_lines(assigned);
    if (base_half == "all") {
        return 0;
    }
    std::vector<const Record*> tests;
    for (const auto& record : records) {
        const bool even = record.id % 2 == 0;
        if ((base_half == "even") != even && !seen.contains(record.structure)) {
            tests.push_back(&record);
        }
    }
    std::vector<std::vector<std::optional<arise::core::Ppm>>> shifts;
    shifts.reserve(assigned.size());
    for (const auto& record : assigned) {
        auto& mine = shifts.emplace_back();
        for (const auto& shift : record.shifts) {
            mine.push_back(shift ? std::optional{arise::core::Ppm{*shift}} : std::nullopt);
        }
    }
    auto augmented = base;
    for (std::size_t i = 0; i < assigned.size(); ++i) {
        augmented.push_back({.molecule = &assigned[i].molecule, .shifts = shifts[i]});
    }
    report("base alone", tests, arise::predict::ShiftTable::build(base, 4));
    report("base + NMRexp", tests, arise::predict::ShiftTable::build(augmented, 4));
    return 0;
}

}  // namespace
