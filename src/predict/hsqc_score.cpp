#include "arise/predict/hsqc_score.hpp"

#include "arise/chem/perception.hpp"
#include "arise/predict/assignment.hpp"

#include <algorithm>
#include <cmath>
#include <string>

namespace arise::predict {
namespace {

core::Error invalid(const std::string& message) {
    return {.code = core::ErrorCode::InvalidArgument, .message = "HSQC score: " + message};
}

// The median of `values` (not empty); reorders them.
double median_of(std::vector<double>& values) {
    std::sort(values.begin(), values.end());
    const std::size_t n = values.size();
    return n % 2 == 1 ? values[n / 2] : (values[(n / 2) - 1] + values[n / 2]) / 2.0;
}

// The median prediction of `atoms` and the narrowest radius they matched, if any matched.
struct GroupPrediction {
    std::optional<core::Ppm> shift;
    int radius = -1;
};

GroupPrediction group_prediction(const std::vector<std::size_t>& atoms,
                                 std::span<const ShiftPrediction> predictions) {
    std::vector<double> values;
    int radius = -1;
    for (const auto atom : atoms) {
        const auto& p = predictions[atom];
        if (p.shift.has_value()) {
            values.push_back(p.shift->value());
            radius = values.size() == 1 ? p.radius : std::min(radius, p.radius);
        }
    }
    if (values.empty()) {
        return {};
    }
    return {.shift = core::Ppm{median_of(values)}, .radius = radius};
}

// The candidate's predicted slots: each group of carbons with hydrogens (by `classes`, in
// order of first atom) gives a first slot, and a group of CH2 carbons a second one.
std::vector<HsqcSlot> predicted_slots(const chem::Molecule& molecule,
                                      std::span<const std::size_t> classes,
                                      std::span<const ShiftPrediction> carbons,
                                      std::span<const ShiftPrediction> protons) {
    std::vector<std::size_t> group_class;
    std::vector<std::vector<std::size_t>> group_atoms;
    for (std::size_t atom = 0; atom < molecule.atoms().size(); ++atom) {
        if (molecule.atoms()[atom].element != chem::Element::C ||
            molecule.hydrogen_count(atom) == 0) {
            continue;
        }
        const auto found = std::find(group_class.begin(), group_class.end(), classes[atom]);
        if (found == group_class.end()) {
            group_class.push_back(classes[atom]);
            group_atoms.push_back({atom});
        } else {
            group_atoms[static_cast<std::size_t>(found - group_class.begin())].push_back(atom);
        }
    }
    std::vector<HsqcSlot> slots;
    for (auto& atoms : group_atoms) {
        const auto carbon = group_prediction(atoms, carbons);
        const auto proton = group_prediction(atoms, protons);
        HsqcSlot slot{
            .atoms = std::move(atoms),
            .carbon = carbon.shift,
            .proton = proton.shift,
            .carbon_radius = carbon.radius,
            .proton_radius = proton.radius,
            .second = false,
            .peak = 0,
            .cost = 0,
            .overlap = false,
        };
        const bool ch2 = molecule.hydrogen_count(slot.atoms.front()) == 2;
        slots.push_back(slot);
        if (ch2) {
            slot.second = true;
            slots.push_back(std::move(slot));
        }
    }
    return slots;
}

// An axis's error relative to the expected error at the prediction's radius.
double relative_error(double observed, const std::optional<core::Ppm>& predicted, int radius,
                      const std::vector<core::Ppm>& expected, double unknown) {
    if (!predicted.has_value()) {
        return unknown;
    }
    const auto index = std::min(static_cast<std::size_t>(std::max(radius, 0)), expected.size() - 1);
    return std::abs(observed - predicted->value()) / expected[index].value();
}

double pair_cost(const io::CorrelationPeak& peak, double carbon_offset, const HsqcSlot& slot,
                 const HsqcScoreOptions& o) {
    const double zc = relative_error(peak.carbon.value() - carbon_offset, slot.carbon,
                                     slot.carbon_radius, o.carbon_expected_error, o.unknown);
    const double zh = relative_error(peak.proton.value(), slot.proton, slot.proton_radius,
                                     o.proton_expected_error, o.unknown);
    return std::min(std::sqrt((zc * zc) + (zh * zh)), o.cap);
}

std::optional<core::Error> check(std::span<const io::CorrelationPeak> peaks,
                                 const HsqcScoreOptions& options) {
    if (peaks.empty()) {
        return invalid("the HSQC cross-peak list is empty");
    }
    if (options.carbon_expected_error.empty() || options.proton_expected_error.empty()) {
        return invalid("no expected errors given");
    }
    const auto positive = [](const std::vector<core::Ppm>& errors) {
        return std::all_of(errors.begin(), errors.end(),
                           [](core::Ppm e) { return e.value() > 0.0; });
    };
    if (!positive(options.carbon_expected_error) || !positive(options.proton_expected_error) ||
        !(options.cap > 0.0) || !(options.unknown > 0.0)) {
        return invalid("expected errors, cap and unknown cost must be positive");
    }
    return std::nullopt;
}

// Every pair's cost (row-major: cross peak, then slot), and each slot's cheapest cross peak
// (the lowest index on ties) and its cost.
struct PairCosts {
    std::vector<double> pairs;
    std::vector<double> cheapest;
    std::vector<std::size_t> cheapest_peak;
};

PairCosts pair_costs_of(std::span<const io::CorrelationPeak> peaks, double carbon_offset,
                        const std::vector<HsqcSlot>& slots, const HsqcScoreOptions& options) {
    const std::size_t p = peaks.size();
    const std::size_t s = slots.size();
    PairCosts costs{
        .pairs = std::vector<double>(p * s),
        .cheapest = std::vector<double>(s, options.cap),
        .cheapest_peak = std::vector<std::size_t>(s, 0),
    };
    for (std::size_t slot = 0; slot < s; ++slot) {
        for (std::size_t peak = 0; peak < p; ++peak) {
            const double c = pair_cost(peaks[peak], carbon_offset, slots[slot], options);
            costs.pairs[(peak * s) + slot] = c;
            if (peak == 0 || c < costs.cheapest[slot]) {
                costs.cheapest[slot] = c;
                costs.cheapest_peak[slot] = peak;
            }
        }
    }
    return costs;
}

// The square cost matrix of size P + S: rows are the P cross peaks, then one "left empty"
// row per slot; columns are the S slots, then one "unexplained" column per cross peak. A
// cross peak takes a slot (the pair's cost) or its own unexplained column (cap); a slot's
// empty row takes that slot (an empty second slot costs 0, an empty first slot its cheapest
// cross peak, as an overlap) or any unexplained column (0). Every other cell is forbidden:
// larger than any total the all-unexplained pairing can reach, so never chosen.
std::vector<double> assignment_matrix(const PairCosts& costs, const std::vector<HsqcSlot>& slots,
                                      std::size_t p, const HsqcScoreOptions& options) {
    const std::size_t s = slots.size();
    const std::size_t n = p + s;
    std::vector<double> cost(n * n, options.cap * static_cast<double>(n + 1));
    for (std::size_t peak = 0; peak < p; ++peak) {
        for (std::size_t slot = 0; slot < s; ++slot) {
            cost[(peak * n) + slot] = costs.pairs[(peak * s) + slot];
        }
        cost[(peak * n) + s + peak] = options.cap;
    }
    for (std::size_t slot = 0; slot < s; ++slot) {
        const std::size_t row = p + slot;
        cost[(row * n) + slot] = slots[slot].second ? 0.0 : costs.cheapest[slot];
        for (std::size_t peak = 0; peak < p; ++peak) {
            cost[(row * n) + s + peak] = 0.0;
        }
    }
    return cost;
}

// The cross peak each slot holds after the assignment (`columns`, one per row), and the
// number of cross peaks left unexplained. A CH2 group's two slots are interchangeable: when
// only its second slot holds a cross peak, the cross peak moves to the first, so the first
// slot is never reported as an overlap while its own second slot holds one.
std::vector<std::optional<std::size_t>> held_peaks(const std::vector<std::size_t>& columns,
                                                   std::size_t p,
                                                   const std::vector<HsqcSlot>& slots,
                                                   int& unexplained) {
    const std::size_t s = slots.size();
    std::vector<std::optional<std::size_t>> held(s);
    unexplained = 0;
    for (std::size_t peak = 0; peak < p; ++peak) {
        if (columns[peak] < s) {
            held[columns[peak]] = peak;
        } else {
            ++unexplained;
        }
    }
    for (std::size_t slot = 0; slot + 1 < s; ++slot) {
        if (!slots[slot].second && slots[slot + 1].second && !held[slot] && held[slot + 1]) {
            std::swap(held[slot], held[slot + 1]);
        }
    }
    return held;
}

// Pairs cross peaks with `slots` (the predicted ones, unpaired) by one square assignment
// (assignment_matrix). Sets the slots and counts of `result` and returns the total cost.
double pair(std::span<const io::CorrelationPeak> peaks, double carbon_offset,
            const std::vector<HsqcSlot>& slots, const HsqcScoreOptions& options,
            HsqcScore& result) {
    const std::size_t p = peaks.size();
    const std::size_t s = slots.size();
    const auto costs = pair_costs_of(peaks, carbon_offset, slots, options);
    const auto columns =
        min_cost_assignment(assignment_matrix(costs, slots, p, options), p + s, p + s);
    const auto held = held_peaks(columns, p, slots, result.unexplained);
    result.overlaps = 0;
    result.slots.clear();
    double total = static_cast<double>(result.unexplained) * options.cap;
    for (std::size_t slot = 0; slot < s; ++slot) {
        const auto peak = held[slot];
        if (!peak && slots[slot].second) {
            continue;  // an empty second slot is not reported and costs nothing
        }
        auto entry = slots[slot];
        if (peak) {
            entry.peak = *peak;
            entry.cost = costs.pairs[(entry.peak * s) + slot];
        } else {
            entry.peak = costs.cheapest_peak[slot];
            entry.cost = costs.cheapest[slot];
            entry.overlap = true;
            ++result.overlaps;
        }
        total += entry.cost;
        result.slots.push_back(std::move(entry));
    }
    return total;
}

}  // namespace

core::Result<HsqcScore> score_hsqc(const chem::Molecule& molecule,
                                   std::span<const io::CorrelationPeak> peaks,
                                   const ShiftTable& carbon_table, const ShiftTable& proton_table,
                                   const HsqcScoreOptions& options) {
    if (const auto problem = check(peaks, options)) {
        return *problem;
    }
    const chem::Perception perception{molecule};
    return score_hsqc(molecule, perception, chem::nmr_equivalence(molecule, perception).most, peaks,
                      carbon_table, proton_table, options);
}

core::Result<HsqcScore> score_hsqc(const chem::Molecule& molecule,
                                   const chem::Perception& perception,
                                   std::span<const std::size_t> most_classes,
                                   std::span<const io::CorrelationPeak> peaks,
                                   const ShiftTable& carbon_table, const ShiftTable& proton_table,
                                   const HsqcScoreOptions& options) {
    if (const auto problem = check(peaks, options)) {
        return *problem;
    }
    return score_hsqc(
        molecule, most_classes,
        predict_carbon_shifts(molecule, perception, carbon_table, options.carbon_predict),
        predict_carbon_shifts(molecule, perception, proton_table, options.proton_predict), peaks,
        options);
}

core::Result<HsqcScore> score_hsqc(const chem::Molecule& molecule,
                                   std::span<const std::size_t> most_classes,
                                   std::span<const ShiftPrediction> carbon_predictions,
                                   std::span<const ShiftPrediction> proton_predictions,
                                   std::span<const io::CorrelationPeak> peaks,
                                   const HsqcScoreOptions& options) {
    if (const auto problem = check(peaks, options)) {
        return *problem;
    }
    const std::size_t atoms = molecule.atoms().size();
    if (most_classes.size() != atoms || carbon_predictions.size() != atoms ||
        proton_predictions.size() != atoms) {
        return invalid("the equivalence classes and predictions need one entry per atom");
    }
    const auto predicted =
        predicted_slots(molecule, most_classes, carbon_predictions, proton_predictions);
    std::size_t groups = 0;
    for (const auto& slot : predicted) {
        groups += slot.second ? 0 : 1;
    }

    HsqcScore result;
    double total = pair(peaks, 0.0, predicted, options, result);
    if (options.fit_carbon_offset) {
        std::vector<double> differences;
        for (const auto& slot : result.slots) {
            if (!slot.overlap && slot.carbon.has_value()) {
                differences.push_back(peaks[slot.peak].carbon.value() - slot.carbon->value());
            }
        }
        if (!differences.empty()) {
            const double offset = median_of(differences);
            total = pair(peaks, offset, predicted, options, result);
            result.carbon_offset = core::Ppm{offset};
        }
    }
    result.score = total / static_cast<double>(std::max(peaks.size(), groups));
    return result;
}

}  // namespace arise::predict
