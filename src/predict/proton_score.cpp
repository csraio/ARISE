#include "arise/predict/proton_score.hpp"

#include "arise/chem/perception.hpp"
#include "arise/predict/assignment.hpp"

#include <algorithm>
#include <cmath>
#include <numeric>
#include <string>

namespace arise::predict {
namespace {

core::Error invalid(const std::string& message) {
    return {.code = core::ErrorCode::InvalidArgument, .message = "1H score: " + message};
}

// The median of `values` (not empty); reorders them.
double median_of(std::vector<double>& values) {
    std::sort(values.begin(), values.end());
    const std::size_t n = values.size();
    return n % 2 == 1 ? values[n / 2] : (values[(n / 2) - 1] + values[n / 2]) / 2.0;
}

// A peak's integral as whole hydrogens, if it has one.
std::optional<int> hydrogens_of(const io::ObservedPeak& peak) {
    if (!peak.integral.has_value()) {
        return std::nullopt;
    }
    return static_cast<int>(std::lround(*peak.integral));
}

// The candidate's predicted peaks: each group of carbons with hydrogens (by `classes`, in
// order of first atom), with the median prediction of its atoms and their narrowest radius.
std::vector<ProtonGroup> predicted_groups(const chem::Molecule& molecule,
                                          std::span<const std::size_t> classes,
                                          std::span<const ShiftPrediction> predictions) {
    std::vector<std::size_t> group_class;
    std::vector<ProtonGroup> groups;
    for (std::size_t atom = 0; atom < molecule.atoms().size(); ++atom) {
        if (molecule.atoms()[atom].element != chem::Element::C ||
            molecule.hydrogen_count(atom) == 0) {
            continue;
        }
        const auto index = static_cast<std::size_t>(
            std::find(group_class.begin(), group_class.end(), classes[atom]) - group_class.begin());
        if (index == group_class.size()) {
            group_class.push_back(classes[atom]);
            groups.push_back({});
        }
        auto& group = groups[index];
        group.atoms.push_back(atom);
        group.hydrogens += molecule.hydrogen_count(atom);
    }
    for (auto& group : groups) {
        std::vector<double> values;
        for (const auto atom : group.atoms) {
            const auto& p = predictions[atom];
            if (p.shift.has_value()) {
                values.push_back(p.shift->value());
                group.radius = values.size() == 1 ? p.radius : std::min(group.radius, p.radius);
            }
        }
        if (!values.empty()) {
            group.predicted = core::Ppm{median_of(values)};
        }
    }
    return groups;
}

// The hydrogens on atoms other than carbon (and other than explicit hydrogen atoms): those
// the 1H table cannot predict.
int heteroatom_hydrogens(const chem::Molecule& molecule) {
    int total = 0;
    for (std::size_t atom = 0; atom < molecule.atoms().size(); ++atom) {
        const auto element = molecule.atoms()[atom].element;
        if (element != chem::Element::C && element != chem::Element::H) {
            total += molecule.hydrogen_count(atom);
        }
    }
    return total;
}

double pair_cost(const io::ObservedPeak& peak, double offset, const ProtonGroup& group,
                 const ProtonScoreOptions& o) {
    if (!group.predicted.has_value()) {
        return std::min(o.unknown, o.cap);
    }
    const auto index =
        std::min(static_cast<std::size_t>(std::max(group.radius, 0)), o.expected_error.size() - 1);
    const double error = std::abs(peak.shift.value() - offset - group.predicted->value());
    return std::min(error / o.expected_error[index].value(), o.cap);
}

std::optional<core::Error> check(std::span<const io::ObservedPeak> peaks,
                                 const ProtonScoreOptions& options) {
    if (peaks.empty()) {
        return invalid("the 1H peak list is empty");
    }
    for (const auto& peak : peaks) {
        if (!std::isfinite(peak.shift.value())) {
            return invalid("a peak's shift is not a finite number");
        }
        if (peak.integral.has_value() && (!std::isfinite(*peak.integral) || *peak.integral < 0.0)) {
            return invalid("a peak's integral is negative or not a finite number");
        }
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

// Every pair's cost (row-major: peak, then group), and each group's cheapest peak (the lowest
// index on ties) and its cost.
struct PairCosts {
    std::vector<double> pairs;
    std::vector<double> cheapest;
    std::vector<std::size_t> cheapest_peak;
};

PairCosts pair_costs_of(std::span<const io::ObservedPeak> peaks, double offset,
                        const std::vector<ProtonGroup>& groups, const ProtonScoreOptions& options) {
    const std::size_t p = peaks.size();
    const std::size_t g = groups.size();
    PairCosts costs{
        .pairs = std::vector<double>(p * g),
        .cheapest = std::vector<double>(g, options.cap),
        .cheapest_peak = std::vector<std::size_t>(g, 0),
    };
    for (std::size_t group = 0; group < g; ++group) {
        for (std::size_t peak = 0; peak < p; ++peak) {
            const double c = pair_cost(peaks[peak], offset, groups[group], options);
            costs.pairs[(peak * g) + group] = c;
            if (peak == 0 || c < costs.cheapest[group]) {
                costs.cheapest[group] = c;
                costs.cheapest_peak[group] = peak;
            }
        }
    }
    return costs;
}

// The square cost matrix of size P + G: rows are the P peaks, then one "left empty" row per
// group; columns are the G groups, then one "left over" column per peak. A peak takes a group
// (the pair's cost) or its own left-over column (cap); a group's empty row takes that group
// (its cheapest peak's cost, as an overlap) or any left-over column (0). Every other cell is
// forbidden: larger than any total the all-left-over pairing can reach, so never chosen.
std::vector<double> assignment_matrix(const PairCosts& costs, std::size_t p, std::size_t g,
                                      const ProtonScoreOptions& options) {
    const std::size_t n = p + g;
    std::vector<double> cost(n * n, options.cap * static_cast<double>(n + 1));
    for (std::size_t peak = 0; peak < p; ++peak) {
        for (std::size_t group = 0; group < g; ++group) {
            cost[(peak * n) + group] = costs.pairs[(peak * g) + group];
        }
        cost[(peak * n) + g + peak] = options.cap;
    }
    for (std::size_t group = 0; group < g; ++group) {
        const std::size_t row = p + group;
        cost[(row * n) + group] = costs.cheapest[group];
        for (std::size_t peak = 0; peak < p; ++peak) {
            cost[(row * n) + g + peak] = 0.0;
        }
    }
    return cost;
}

// The left-over peaks the candidate's hydrogens on heteroatoms may account for: fewest
// hydrogens first (its rounded integral, or 1 without one; ties by list order), while their
// total stays within `budget`.
std::vector<bool> unknown_peaks(std::span<const io::ObservedPeak> peaks,
                                const std::vector<std::size_t>& left_over, int budget) {
    std::vector<std::size_t> order = left_over;
    const auto weight = [&](std::size_t peak) { return hydrogens_of(peaks[peak]).value_or(1); };
    std::stable_sort(order.begin(), order.end(),
                     [&](std::size_t a, std::size_t b) { return weight(a) < weight(b); });
    std::vector<bool> unknown(peaks.size(), false);
    int used = 0;
    for (const auto peak : order) {
        if (used + weight(peak) > budget) {
            break;
        }
        used += weight(peak);
        unknown[peak] = true;
    }
    return unknown;
}

// The integral term: the total |integral - hydrogens placed| over the peaks that hold a group
// and have an integral, divided by the total of their integrals (0 when none has one).
double integral_mismatch(std::span<const io::ObservedPeak> peaks,
                         const std::vector<ProtonGroup>& groups) {
    std::vector<int> placed(peaks.size(), 0);
    std::vector<bool> held(peaks.size(), false);
    for (const auto& group : groups) {
        placed[group.peak] += group.hydrogens;
        held[group.peak] = true;
    }
    int observed = 0;
    int mismatch = 0;
    for (std::size_t peak = 0; peak < peaks.size(); ++peak) {
        const auto count = hydrogens_of(peaks[peak]);
        if (held[peak] && count.has_value()) {
            observed += *count;
            mismatch += std::abs(*count - placed[peak]);
        }
    }
    return observed == 0 ? 0.0 : static_cast<double>(mismatch) / static_cast<double>(observed);
}

// Pairs peaks with `groups` (the predicted ones, unpaired) by one square assignment
// (assignment_matrix), sorts the left-over peaks into unknown and unexplained, and sets
// `result`'s groups, counts and score.
void pair(std::span<const io::ObservedPeak> peaks, double offset,
          const std::vector<ProtonGroup>& groups, int budget, const ProtonScoreOptions& options,
          ProtonScore& result) {
    const std::size_t p = peaks.size();
    const std::size_t g = groups.size();
    const auto costs = pair_costs_of(peaks, offset, groups, options);
    const auto columns = min_cost_assignment(assignment_matrix(costs, p, g, options), p + g, p + g);
    std::vector<std::optional<std::size_t>> held(g);
    std::vector<std::size_t> left_over;
    for (std::size_t peak = 0; peak < p; ++peak) {
        if (columns[peak] < g) {
            held[columns[peak]] = peak;
        } else {
            left_over.push_back(peak);
        }
    }
    const auto unknown = unknown_peaks(peaks, left_over, budget);
    result.unknown = static_cast<int>(std::count(unknown.begin(), unknown.end(), true));
    result.unexplained = static_cast<int>(left_over.size()) - result.unknown;
    result.overlaps = 0;
    result.groups.clear();
    double total = static_cast<double>(result.unexplained) * options.cap;
    for (std::size_t group = 0; group < g; ++group) {
        auto entry = groups[group];
        if (const auto peak = held[group]) {
            entry.peak = *peak;
            entry.cost = costs.pairs[(entry.peak * g) + group];
        } else {
            entry.peak = costs.cheapest_peak[group];
            entry.cost = costs.cheapest[group];
            entry.overlap = true;
            ++result.overlaps;
        }
        total += entry.cost;
        result.groups.push_back(std::move(entry));
    }
    result.integral_mismatch = 0.0;
    if (options.use_integrals) {
        result.integral_mismatch = integral_mismatch(peaks, result.groups);
        total += options.cap * result.integral_mismatch / 2.0;
    }
    const std::size_t counted = p - static_cast<std::size_t>(result.unknown);
    result.score = total / static_cast<double>(std::max(counted, g));
}

}  // namespace

core::Result<ProtonScore> score_protons(const chem::Molecule& molecule,
                                        std::span<const io::ObservedPeak> peaks,
                                        const ShiftTable& table,
                                        const ProtonScoreOptions& options) {
    if (const auto problem = check(peaks, options)) {
        return *problem;
    }
    const chem::Perception perception{molecule};
    return score_protons(molecule, perception, chem::nmr_equivalence(molecule, perception).most,
                         peaks, table, options);
}

core::Result<ProtonScore> score_protons(const chem::Molecule& molecule,
                                        const chem::Perception& perception,
                                        std::span<const std::size_t> most_classes,
                                        std::span<const io::ObservedPeak> peaks,
                                        const ShiftTable& table,
                                        const ProtonScoreOptions& options) {
    if (const auto problem = check(peaks, options)) {
        return *problem;
    }
    return score_protons(molecule, most_classes,
                         predict_carbon_shifts(molecule, perception, table, options.predict), peaks,
                         options);
}

core::Result<ProtonScore> score_protons(const chem::Molecule& molecule,
                                        std::span<const std::size_t> most_classes,
                                        std::span<const ShiftPrediction> predictions,
                                        std::span<const io::ObservedPeak> peaks,
                                        const ProtonScoreOptions& options) {
    if (const auto problem = check(peaks, options)) {
        return *problem;
    }
    const std::size_t atoms = molecule.atoms().size();
    if (most_classes.size() != atoms || predictions.size() != atoms) {
        return invalid("the equivalence classes and predictions need one entry per atom");
    }
    const auto groups = predicted_groups(molecule, most_classes, predictions);
    const int budget = heteroatom_hydrogens(molecule);

    ProtonScore result;
    pair(peaks, 0.0, groups, budget, options, result);
    if (options.fit_offset) {
        std::vector<double> differences;
        for (const auto& group : result.groups) {
            if (!group.overlap && group.predicted.has_value()) {
                differences.push_back(peaks[group.peak].shift.value() - group.predicted->value());
            }
        }
        if (!differences.empty()) {
            const double offset = median_of(differences);
            pair(peaks, offset, groups, budget, options, result);
            result.offset = core::Ppm{offset};
        }
    }
    return result;
}

}  // namespace arise::predict
