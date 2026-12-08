#include "self_training.hpp"

#include "arise/chem/perception.hpp"
#include "arise/io/number.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include <sstream>

namespace arise::tools {
namespace {

std::vector<std::string_view> split(std::string_view text, char separator) {
    std::vector<std::string_view> parts;
    while (true) {
        const auto end = text.find(separator);
        parts.push_back(text.substr(0, end));
        if (end == std::string_view::npos) {
            return parts;
        }
        text = text.substr(end + 1);
    }
}

// One data line, or none if malformed.
std::optional<NmrexpRecord> parse_line(std::string_view line) {
    const auto fields = split(line, '\t');
    if (fields.size() != 4 || fields[3].empty()) {
        return std::nullopt;
    }
    const auto number = io::parse_decimal(fields[0]);
    if (!number || number.value() != std::floor(number.value())) {
        return std::nullopt;
    }
    NmrexpRecord record{
        .number = static_cast<long long>(number.value()),
        .solvent = std::string{fields[1]},
        .smiles = std::string{fields[2]},
        .shifts = {},
    };
    for (const auto item : split(fields[3], ' ')) {
        const auto shift = io::parse_decimal(item);
        if (!shift) {
            return std::nullopt;
        }
        record.shifts.push_back(shift.value());
    }
    return record;
}

// What pairing `peak` with `group` costs, as in predict::score_carbons (NMRexp peaks carry
// no DEPT types).
double pair_cost(double peak, const predict::GroupPairing& group,
                 const predict::ScoreOptions& options) {
    if (!group.predicted.has_value()) {
        return options.unknown;
    }
    const auto index = std::min(static_cast<std::size_t>(std::max(group.radius, 0)),
                                options.expected_error.size() - 1);
    const double error = std::abs(peak - group.predicted->value());
    return std::min(error / options.expected_error[index].value(), options.cap);
}

// Whether group `g`, paired with its peak, is a confident pair among all groups and peaks.
bool confident(std::size_t g, const predict::CarbonScore& score, std::span<const double> peaks,
               const SelfTrainingOptions& options) {
    const auto& group = score.groups[g];
    if (!group.predicted.has_value() || group.cost > options.accept) {
        return false;
    }
    const double needed = group.cost + options.margin;
    for (std::size_t peak = 0; peak < peaks.size(); ++peak) {
        if (peak != group.peak && pair_cost(peaks[peak], group, options.score) < needed) {
            return false;  // another peak fits this group nearly as well
        }
    }
    for (std::size_t other = 0; other < score.groups.size(); ++other) {
        if (other != g &&
            pair_cost(peaks[group.peak], score.groups[other], options.score) < needed) {
            return false;  // another group fits this peak nearly as well
        }
    }
    return true;
}

}  // namespace

std::vector<NmrexpRecord> parse_nmrexp(std::string_view text, std::size_t& malformed) {
    std::vector<NmrexpRecord> records;
    for (const auto line : split(text, '\n')) {
        if (line.empty() || line.front() == '#') {
            continue;
        }
        if (auto record = parse_line(line)) {
            records.push_back(std::move(*record));
        } else {
            ++malformed;
        }
    }
    return records;
}

std::optional<AssignedRecord> assign_confident(const NmrexpRecord& record,
                                               const predict::ShiftTable& table,
                                               const SelfTrainingOptions& options) {
    auto molecule = chem::parse_smiles(record.smiles);
    if (!molecule || record.shifts.empty()) {
        return std::nullopt;
    }
    std::vector<nmr1d::CarbonAssignment> peaks;
    peaks.reserve(record.shifts.size());
    for (const double shift : record.shifts) {
        peaks.push_back({.shift = core::Ppm{shift}, .possible = nmr1d::CarbonTypeSet::all()});
    }
    const auto score = predict::score_carbons(molecule.value(), peaks, table, options.score);
    if (!score || score.value().unexplained != 0 || score.value().overlaps != 0) {
        return std::nullopt;
    }
    AssignedRecord assigned{
        .number = record.number,
        .smiles = record.smiles,
        .molecule = std::move(molecule).value(),
        .shifts = {},
    };
    assigned.shifts.resize(assigned.molecule.atoms().size());
    bool any = false;
    for (std::size_t g = 0; g < score.value().groups.size(); ++g) {
        if (!confident(g, score.value(), record.shifts, options)) {
            continue;
        }
        const auto& group = score.value().groups[g];
        for (const auto atom : group.atoms) {
            assigned.shifts[atom] = record.shifts[group.peak];
        }
        any = true;
    }
    if (!any) {
        return std::nullopt;
    }
    return assigned;
}

std::vector<AssignedRecord> self_train(std::span<const predict::ShiftExample> base,
                                       std::span<const NmrexpRecord> records, int max_radius,
                                       const SelfTrainingOptions& options,
                                       std::vector<PassStats>& stats) {
    std::vector<AssignedRecord> assigned;
    for (int pass = 0; pass < options.passes; ++pass) {
        // The table from the base plus the previous pass's assignments.
        std::vector<std::vector<std::optional<core::Ppm>>> shifts;
        shifts.reserve(assigned.size());
        std::vector<predict::ShiftExample> examples(base.begin(), base.end());
        for (const auto& record : assigned) {
            auto& mine = shifts.emplace_back();
            mine.reserve(record.shifts.size());
            for (const auto& shift : record.shifts) {
                mine.push_back(shift ? std::optional{core::Ppm{*shift}} : std::nullopt);
            }
        }
        for (std::size_t i = 0; i < assigned.size(); ++i) {
            examples.push_back({.molecule = &assigned[i].molecule, .shifts = shifts[i]});
        }
        const auto table = predict::ShiftTable::build(examples, max_radius);
        std::vector<AssignedRecord> next;
        PassStats pass_stats{.records = records.size(), .molecules = 0, .carbons = 0};
        for (const auto& record : records) {
            if (auto confident_record = assign_confident(record, table, options)) {
                ++pass_stats.molecules;
                pass_stats.carbons += static_cast<std::size_t>(
                    std::count_if(confident_record->shifts.begin(), confident_record->shifts.end(),
                                  [](const auto& s) { return s.has_value(); }));
                next.push_back(std::move(*confident_record));
            }
        }
        stats.push_back(pass_stats);
        assigned = std::move(next);
    }
    return assigned;
}

std::string to_extract_lines(std::span<const AssignedRecord> records) {
    std::ostringstream out;
    for (const auto& record : records) {
        out << record.number << '\t' << record.smiles;
        out << '\t';
        for (std::size_t atom = 0; atom < record.shifts.size(); ++atom) {
            const auto& shift = record.shifts[atom];
            if (atom > 0) {
                out << ' ';
            }
            if (record.molecule.atoms()[atom].element != chem::Element::C) {
                out << '.';
            } else if (shift.has_value()) {
                out << *shift;
            } else {
                out << '-';
            }
        }
        out << '\n';
    }
    return out.str();
}

std::string labels_header(std::string_view nmrexp_text, std::string_view base_half, int passes) {
    std::string header = "# Generated by tools/self_train_shifts.cpp (base ";
    header.append(base_half)
        .append(", ")
        .append(std::to_string(passes))
        .append(passes == 1 ? " pass" : " passes")
        .append(
            ") from tests/data/reference/nmrshiftdb2_13c_all.tsv\n"
            "# and the NMRexp extract whose header follows; do not edit.\n"
            "# Contains information from NMRexp (Wang & Zhu, Zenodo 17296666), CC BY 4.0: see\n"
            "# data/NMREXP_NOTICE.md. The assignments were made by ARISE's self-training, not\n"
            "# by NMRexp, using a table built from nmrshiftdb2 (www.nmrshiftdb.org) data under\n"
            "# the nmrshiftdb2 Database License (data/NMRSHIFTDB2_LICENSE.txt).\n"
            "# Columns: NMRexp running number (build_nmrexp.py's), Kekule SMILES, per-atom\n"
            "# assigned 13C shift in ppm ('.' = not carbon, '-' = carbon left unassigned).\n");
    std::size_t start = 0;
    while (start < nmrexp_text.size()) {
        auto end = nmrexp_text.find('\n', start);
        end = end == std::string_view::npos ? nmrexp_text.size() : end;
        const auto line = nmrexp_text.substr(start, end - start);
        if (line.starts_with('#')) {
            auto rest = line.substr(1);
            rest.remove_prefix(rest.starts_with(' ') ? 1 : 0);
            header.append("# NMRexp extract: ").append(rest).append("\n");
        }
        start = end + 1;
    }
    return header;
}

std::vector<std::uint64_t> structure_key(const chem::Molecule& molecule) {
    const int radius = static_cast<int>(molecule.atoms().size());
    const auto codes = chem::sphere_codes(molecule, radius);
    std::vector<std::uint64_t> key;
    key.reserve(codes.atoms());
    for (std::size_t atom = 0; atom < codes.atoms(); ++atom) {
        key.push_back(codes.code(atom, radius));
    }
    std::sort(key.begin(), key.end());
    return key;
}

}  // namespace arise::tools
