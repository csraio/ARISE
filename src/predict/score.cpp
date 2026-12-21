#include "arise/predict/score.hpp"

#include "arise/chem/perception.hpp"
#include "arise/predict/assignment.hpp"

#include <algorithm>
#include <cmath>
#include <string>

namespace arise::predict {
namespace {

core::Error invalid(const std::string& message) {
    return {.code = core::ErrorCode::InvalidArgument, .message = "13C score: " + message};
}

// One carbon group of the candidate with what scoring needs.
struct Group {
    std::size_t equivalence_class = 0;
    std::vector<std::size_t> atoms;
    std::optional<core::Ppm> predicted;
    int radius = -1;
    std::optional<nmr1d::CarbonType> type;
};

// The median of `values` (not empty); reorders them.
double median_of(std::vector<double>& values) {
    std::sort(values.begin(), values.end());
    const std::size_t n = values.size();
    return n % 2 == 1 ? values[n / 2] : (values[(n / 2) - 1] + values[n / 2]) / 2.0;
}

// The candidate's carbon groups (nmr_equivalence's `most` partition), in order of first
// atom, each with the median prediction of its atoms and the narrowest radius they matched.
// A candidate has few groups, so each atom's group is found by a scan.
std::vector<Group> carbon_groups(const chem::Molecule& molecule,
                                 std::span<const std::size_t> classes,
                                 std::span<const ShiftPrediction> predictions) {
    std::vector<Group> groups;
    for (std::size_t atom = 0; atom < molecule.atoms().size(); ++atom) {
        if (molecule.atoms()[atom].element != chem::Element::C) {
            continue;
        }
        auto found = std::find_if(groups.begin(), groups.end(), [&](const Group& group) {
            return group.equivalence_class == classes[atom];
        });
        if (found == groups.end()) {
            groups.push_back({
                .equivalence_class = classes[atom],
                .atoms = {},
                .predicted = std::nullopt,
                .radius = -1,
                .type = chem::carbon_type(molecule, atom),
            });
            found = groups.end() - 1;
        }
        found->atoms.push_back(atom);
    }
    std::vector<double> values;
    for (auto& group : groups) {
        values.clear();
        int radius = -1;
        for (const auto atom : group.atoms) {
            const auto& p = predictions[atom];
            if (p.shift.has_value()) {
                values.push_back(p.shift->value());
                radius = values.size() == 1 ? p.radius : std::min(radius, p.radius);
            }
        }
        if (!values.empty()) {
            group.predicted = core::Ppm{median_of(values)};
            group.radius = radius;
        }
    }
    return groups;
}

// The cost of pairing `peak` with `group`.
double pair_cost(const nmr1d::CarbonAssignment& peak, const Group& group,
                 const ScoreOptions& options) {
    if (group.type.has_value() && !peak.possible.contains(*group.type)) {
        return options.cap;
    }
    if (!group.predicted.has_value()) {
        return options.unknown;
    }
    const auto index = std::min(static_cast<std::size_t>(std::max(group.radius, 0)),
                                options.expected_error.size() - 1);
    const double error = std::abs(peak.shift.value() - group.predicted->value());
    return std::min(error / options.expected_error[index].value(), options.cap);
}

std::optional<core::Error> check(std::span<const nmr1d::CarbonAssignment> peaks,
                                 const ScoreOptions& options) {
    if (peaks.empty()) {
        return invalid("the 13C peak list is empty");
    }
    if (options.expected_error.empty()) {
        return invalid("no expected errors given");
    }
    const bool positive = std::all_of(options.expected_error.begin(), options.expected_error.end(),
                                      [](core::Ppm e) { return e.value() > 0.0; });
    if (!positive || !(options.cap > 0.0) || !(options.unknown > 0.0)) {
        return invalid("expected errors, cap and unknown cost must be positive");
    }
    return std::nullopt;
}

// Pairs the smaller side one-to-one with the larger by smallest total cost, filling in
// each paired group of `result`; returns the total and marks paired groups in `paired`.
double pair_one_to_one(std::span<const nmr1d::CarbonAssignment> peaks,
                       const std::vector<Group>& groups, const ScoreOptions& options,
                       CarbonScore& result, std::vector<bool>& paired) {
    const std::size_t p = peaks.size();
    const std::size_t g = groups.size();
    const bool peaks_are_rows = p <= g;
    const std::size_t rows = peaks_are_rows ? p : g;
    const std::size_t columns = peaks_are_rows ? g : p;
    std::vector<double> cost(rows * columns);
    for (std::size_t r = 0; r < rows; ++r) {
        for (std::size_t c = 0; c < columns; ++c) {
            const std::size_t peak = peaks_are_rows ? r : c;
            const std::size_t group = peaks_are_rows ? c : r;
            cost[(r * columns) + c] = pair_cost(peaks[peak], groups[group], options);
        }
    }
    const auto pairing = min_cost_assignment(cost, rows, columns);
    double total = 0;
    for (std::size_t r = 0; r < pairing.size(); ++r) {
        const std::size_t group = peaks_are_rows ? pairing[r] : r;
        const double c = cost[(r * columns) + pairing[r]];
        result.groups[group].peak = peaks_are_rows ? r : pairing[r];
        result.groups[group].cost = c;
        paired[group] = true;
        total += c;
    }
    return total;
}

// Places each group left unpaired on the peak where it costs least (lowest index on ties)
// as an overlap; returns the added cost.
double place_leftovers(std::span<const nmr1d::CarbonAssignment> peaks,
                       const std::vector<Group>& groups, const ScoreOptions& options,
                       const std::vector<bool>& paired, CarbonScore& result) {
    double total = 0;
    for (std::size_t group = 0; group < groups.size(); ++group) {
        if (paired[group]) {
            continue;
        }
        std::size_t best = 0;
        double best_cost = pair_cost(peaks[0], groups[group], options);
        for (std::size_t peak = 1; peak < peaks.size(); ++peak) {
            const double c = pair_cost(peaks[peak], groups[group], options);
            if (c < best_cost) {
                best = peak;
                best_cost = c;
            }
        }
        result.groups[group].peak = best;
        result.groups[group].cost = best_cost;
        result.groups[group].overlap = true;
        ++result.overlaps;
        total += best_cost;
    }
    return total;
}

}  // namespace

core::Result<CarbonScore> score_carbons(const chem::Molecule& molecule,
                                        std::span<const nmr1d::CarbonAssignment> peaks,
                                        const ShiftTable& table, const ScoreOptions& options) {
    if (const auto problem = check(peaks, options)) {
        return *problem;
    }
    const chem::Perception perception{molecule};
    return score_carbons(molecule, perception, chem::nmr_equivalence(molecule, perception).most,
                         peaks, table, options);
}

core::Result<CarbonScore> score_carbons(const chem::Molecule& molecule,
                                        const chem::Perception& perception,
                                        std::span<const std::size_t> most_classes,
                                        std::span<const nmr1d::CarbonAssignment> peaks,
                                        const ShiftTable& table, const ScoreOptions& options) {
    if (const auto problem = check(peaks, options)) {
        return *problem;
    }
    return score_carbons(molecule, most_classes,
                         predict_carbon_shifts(molecule, perception, table, options.predict), peaks,
                         options);
}

core::Result<CarbonScore> score_carbons(const chem::Molecule& molecule,
                                        std::span<const std::size_t> most_classes,
                                        std::span<const ShiftPrediction> predictions,
                                        std::span<const nmr1d::CarbonAssignment> peaks,
                                        const ScoreOptions& options) {
    if (const auto problem = check(peaks, options)) {
        return *problem;
    }
    if (most_classes.size() != molecule.atoms().size() ||
        predictions.size() != molecule.atoms().size()) {
        return core::Error{
            .code = core::ErrorCode::InvalidArgument,
            .message =
                "score_carbons: the equivalence classes and predictions need one entry "
                "per atom",
        };
    }
    auto groups = carbon_groups(molecule, most_classes, predictions);
    const std::size_t p = peaks.size();
    const std::size_t g = groups.size();
    CarbonScore result;
    result.groups.reserve(g);
    for (auto& group : groups) {
        result.groups.push_back({
            .atoms = std::move(group.atoms),  // groups keep what pairing reads
            .predicted = group.predicted,
            .radius = group.radius,
            .peak = 0,
            .cost = 0,
            .overlap = false,
        });
    }
    std::vector<bool> paired(g, false);
    double total = g > 0 ? pair_one_to_one(peaks, groups, options, result, paired) : 0.0;
    total += place_leftovers(peaks, groups, options, paired, result);
    if (p > g) {
        result.unexplained = static_cast<int>(p - g);
        total += static_cast<double>(p - g) * options.cap;
    }
    result.score = total / static_cast<double>(std::max(p, g));
    return result;
}

}  // namespace arise::predict
