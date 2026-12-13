// Development-only (the engine-2 plan, P3): self-trains the 13C shift table on NMRexp.
// Usage:
//   arise_self_train_shifts <nmrshiftdb2_13c_all.tsv> <nmrexp_13c.tsv> <even|odd|all> [passes]
// The base table is built from the nmrshiftdb2 extract records with even IDs, odd IDs or all
// of them; build_nmrexp.py's spectra are assigned with it (tools/self_training). The confident
// assignments go to standard output in the extract's format, after a header naming their
// sources (tools::labels_header). With an even or odd base, the
// other half of the extract (records whose structure the base did not see) is predicted with
// and without the assignments, and the error is reported on standard error.
//   arise_self_train_shifts --evaluate <nmrshiftdb2_13c_all.tsv> <assigned.tsv> <even|odd>
// compares, on the other half, the base table alone, the base plus every assignment of a
// previous run (its standard output), and the base with only its gaps filled from them.
// Assignments of a molecule whose structure is in the other half are dropped first, so no
// held-out molecule is measured with its own NMRexp spectrum. build_nmrexp.py already leaves
// out every nmrshiftdb2 skeleton (none were dropped from the 2026-12-07 run); this guards
// against labels from another source.
//   arise_self_train_shifts --write-table <nmrshiftdb2_13c_all.tsv> <assigned.tsv>
//       <even|odd|all> <out.arst>
// writes that gap-filled table (the same drop applied) as predict::ShiftTable bytes: from
// a half for the on-demand benchmark report in tests/filter/carbon_fit_reference_test.cpp,
// or from all of nmrshiftdb2 for the shipped table.
//   arise_self_train_shifts --write-extract-table <extract.tsv> <out.arst>
// writes the table of every readable record of an extract alone (no NMRexp), up to radius 4:
// the shipped 1H table from nmrshiftdb2_1h_all.tsv (P4 part A, docs/methods/p4_hsqc.md).
#include "arise/chem/perception.hpp"
#include "group_shifts.hpp"
#include "self_training.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <exception>
#include <fstream>
#include <iostream>
#include <optional>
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

// The readable records of `rows`; their structure fingerprints only when `fingerprint`.
std::vector<Record> read_records(const std::vector<arise::tools::ShiftRecord>& rows,
                                 bool fingerprint = true) {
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
        if (fingerprint) {
            record.structure = arise::tools::structure_key(record.molecule);
        }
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
int evaluate(const std::string& extract_path, const std::string& assigned_path,
             const std::string& base_half);
int write_table(const std::string& extract_path, const std::string& assigned_path,
                const std::string& base_half, const std::string& out_path);
int write_extract_table(const std::string& extract_path, const std::string& out_path);
}  // namespace

int main(int argc, char** argv) {
    // A development tool: report any exception (a bad number, a failed read) and fail.
    try {
        const std::span<char*> args{argv, static_cast<std::size_t>(argc)};
        if (args.size() == 5 && std::string{args[1]} == "--evaluate") {
            return evaluate(args[2], args[3], args[4]);
        }
        if (args.size() == 6 && std::string{args[1]} == "--write-table") {
            return write_table(args[2], args[3], args[4], args[5]);
        }
        if (args.size() == 4 && std::string{args[1]} == "--write-extract-table") {
            return write_extract_table(args[2], args[3]);
        }
        return run(args);
    } catch (const std::exception& error) {
        std::cerr << "arise_self_train_shifts: " << error.what() << "\n";
        return 1;
    }
}

namespace {

// The two halves of the extract for a base of `base_half`, and the NMRexp labels that may
// join that base: none whose structure is in the other (test) half.
struct Halves {
    std::vector<arise::predict::ShiftExample> base;
    std::vector<arise::predict::ShiftExample> extra;
    std::vector<const Record*> tests;  // other half, structure unseen by the base
    std::size_t dropped = 0;           // labels whose structure is in the other half
};

Halves split_halves(const std::vector<Record>& records, const std::vector<Record>& labels,
                    const std::string& base_half) {
    Halves halves;
    std::set<std::vector<std::uint64_t>> seen;
    std::set<std::vector<std::uint64_t>> held_out;
    const auto in_base = [&](const Record& record) {
        return base_half == "all" || (base_half == "even") == (record.id % 2 == 0);
    };
    for (const auto& record : records) {
        if (in_base(record)) {
            halves.base.push_back({.molecule = &record.molecule, .shifts = record.shifts});
            seen.insert(record.structure);
        } else {
            held_out.insert(record.structure);
        }
    }
    for (const auto& record : records) {
        if (!in_base(record) && !seen.contains(record.structure)) {
            halves.tests.push_back(&record);
        }
    }
    for (const auto& label : labels) {
        if (held_out.contains(label.structure)) {
            ++halves.dropped;
        } else {
            halves.extra.push_back({.molecule = &label.molecule, .shifts = label.shifts});
        }
    }
    return halves;
}

// The extract and the assignments of --evaluate and --write-table, read and split.
struct Inputs {
    std::vector<Record> records;
    std::vector<Record> labels;
};

std::optional<Inputs> read_inputs(const std::string& extract_path, const std::string& assigned_path,
                                  const std::string& base_half) {
    const std::string extract_text = read_file(extract_path);
    const std::string assigned_text = read_file(assigned_path);
    if (extract_text.empty() || assigned_text.empty() ||
        (base_half != "even" && base_half != "odd" && base_half != "all")) {
        std::cerr << "cannot read the inputs, or the base is not even, odd or all\n";
        return std::nullopt;
    }
    Inputs inputs{
        .records = read_records(arise::tools::parse_shift_extract(extract_text)),
        .labels = read_records(arise::tools::parse_shift_extract(assigned_text)),
    };
    if (inputs.labels.empty()) {
        std::cerr << "no readable records in " << assigned_path << "\n";
        return std::nullopt;
    }
    return inputs;
}

// --evaluate: three tables on the half the base did not see.
int evaluate(const std::string& extract_path, const std::string& assigned_path,
             const std::string& base_half) {
    if (base_half == "all") {
        std::cerr << "--evaluate needs an even or odd base, so a half is left to test on\n";
        return 2;
    }
    const auto inputs = read_inputs(extract_path, assigned_path, base_half);
    if (!inputs) {
        return 1;
    }
    const auto halves = split_halves(inputs->records, inputs->labels, base_half);
    std::cerr << "[ self-training ] evaluate: base " << base_half << " " << halves.base.size()
              << " records, " << halves.extra.size() << " NMRexp records (" << halves.dropped
              << " dropped: structure in the test half), " << halves.tests.size()
              << " test records\n";
    const auto base_table = arise::predict::ShiftTable::build(halves.base, 4);
    report("base alone", halves.tests, base_table);
    auto both = halves.base;
    both.insert(both.end(), halves.extra.begin(), halves.extra.end());
    report("base + every NMRexp label", halves.tests, arise::predict::ShiftTable::build(both, 4));
    report("base, gaps filled from NMRexp", halves.tests,
           base_table.filled_from(arise::predict::ShiftTable::build(halves.extra, 4)));
    return 0;
}

// Writes `bytes` to `out_path`; false (with a message) when that fails.
bool write_bytes(const std::vector<std::byte>& bytes, const std::string& out_path) {
    std::ofstream out(out_path, std::ios::binary);
    out.write(reinterpret_cast<const char*>(bytes.data()),  // NOLINT(*-reinterpret-cast)
              static_cast<std::streamsize>(bytes.size()));
    out.close();
    if (!out) {
        std::cerr << "cannot write " << out_path << "\n";
        return false;
    }
    return true;
}

// --write-extract-table: every readable record of one extract, up to radius 4, as bytes.
int write_extract_table(const std::string& extract_path, const std::string& out_path) {
    const std::string text = read_file(extract_path);
    if (text.empty()) {
        std::cerr << "cannot read " << extract_path << "\n";
        return 1;
    }
    const auto records = read_records(arise::tools::parse_shift_extract(text), false);
    if (records.empty()) {
        std::cerr << "no readable records in " << extract_path << "\n";
        return 1;
    }
    std::vector<arise::predict::ShiftExample> examples;
    examples.reserve(records.size());
    for (const auto& record : records) {
        examples.push_back({.molecule = &record.molecule, .shifts = record.shifts});
    }
    const auto bytes = arise::predict::ShiftTable::build(examples, 4).write();
    if (!write_bytes(bytes, out_path)) {
        return 1;
    }
    std::cerr << "[ self-training ] wrote " << out_path << ": " << records.size() << " records, "
              << bytes.size() << " bytes\n";
    return 0;
}

// --write-table: the gap-filled table of --evaluate, as bytes.
int write_table(const std::string& extract_path, const std::string& assigned_path,
                const std::string& base_half, const std::string& out_path) {
    const auto inputs = read_inputs(extract_path, assigned_path, base_half);
    if (!inputs) {
        return 1;
    }
    const auto halves = split_halves(inputs->records, inputs->labels, base_half);
    const auto filled = arise::predict::ShiftTable::build(halves.base, 4)
                            .filled_from(arise::predict::ShiftTable::build(halves.extra, 4));
    const auto bytes = filled.write();
    if (!write_bytes(bytes, out_path)) {
        return 1;
    }
    std::cerr << "[ self-training ] wrote " << out_path << ": base " << base_half << " "
              << halves.base.size() << " records filled from " << halves.extra.size()
              << " NMRexp records (" << halves.dropped << " dropped), " << bytes.size()
              << " bytes\n";
    return 0;
}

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
    std::cout << arise::tools::labels_header(nmrexp_text, base_half, options.passes)
              << arise::tools::to_extract_lines(assigned);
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
