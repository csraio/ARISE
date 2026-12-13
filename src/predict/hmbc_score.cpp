#include "arise/predict/hmbc_score.hpp"

#include "arise/chem/perception.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <map>
#include <set>
#include <string>

namespace arise::predict {
namespace {

core::Error invalid(const std::string& message) {
    return {.code = core::ErrorCode::InvalidArgument, .message = "HMBC score: " + message};
}

// Bond counts that explain a cross peak fully, and the one that explains it at a cost.
constexpr int kFewestExplained = 2;
constexpr int kMostExplained = 3;
constexpr int kFourBonds = 4;

// Every atom of an item (group or slot) whose peak is one of `peaks`.
template <typename Item>
std::set<std::size_t> atoms_on(const std::vector<Item>& items,
                               const std::vector<std::size_t>& peaks) {
    std::set<std::size_t> atoms;
    for (const auto& item : items) {
        if (std::find(peaks.begin(), peaks.end(), item.peak) != peaks.end()) {
            atoms.insert(item.atoms.begin(), item.atoms.end());
        }
    }
    return atoms;
}

template <typename Item>
bool atoms_inside(const std::vector<Item>& items, std::size_t count) {
    return std::all_of(items.begin(), items.end(), [count](const Item& item) {
        return std::all_of(item.atoms.begin(), item.atoms.end(),
                           [count](std::size_t atom) { return atom < count; });
    });
}

// The bond distances from each proton-side atom, worked out once per call.
class Distances {
public:
    explicit Distances(const chem::Molecule& molecule) : molecule_{&molecule} {}

    // The smallest bond count (1 + path) between the two sides, or empty without a path.
    std::optional<int> bonds(const std::set<std::size_t>& protons,
                             const std::set<std::size_t>& carbons) {
        std::optional<int> best;
        for (const auto from : protons) {
            const auto& row = row_of(from);
            for (const auto to : carbons) {
                if (row[to] >= 0 && (!best || row[to] + 1 < *best)) {
                    best = row[to] + 1;
                }
            }
        }
        return best;
    }

private:
    const std::vector<int>& row_of(std::size_t atom) {
        auto found = rows_.find(atom);
        if (found == rows_.end()) {
            // The atom was checked to lie inside the molecule, so this cannot fail.
            auto row = chem::bond_distances(*molecule_, atom);
            found =
                rows_.emplace(atom, row.ok() ? std::move(row).value() : std::vector<int>{}).first;
        }
        return found->second;
    }

    const chem::Molecule* molecule_;
    std::map<std::size_t, std::vector<int>> rows_;
};

HmbcVerdict verdict_of(std::optional<int> bonds) {
    if (bonds && *bonds >= kFewestExplained && *bonds <= kMostExplained) {
        return HmbcVerdict::Explained;
    }
    if (bonds && *bonds == kFourBonds) {
        return HmbcVerdict::FourBond;
    }
    return HmbcVerdict::Unexplained;
}

}  // namespace

core::Result<HmbcScore> score_hmbc(const chem::Molecule& molecule, const CarbonScore& carbon,
                                   const HsqcScore& hsqc,
                                   std::span<const hmbc::CrossPeakPartners> partners,
                                   const HmbcScoreOptions& options) {
    if (partners.empty()) {
        return invalid("no HMBC cross peaks");
    }
    if (std::isnan(options.four_bond) || options.four_bond < 0.0 || options.four_bond > 1.0) {
        return invalid("the four-bond cost must lie between 0 and 1");
    }
    if (!(options.cap > 0.0)) {
        return invalid("the cap must be positive");
    }
    const auto count = molecule.atoms().size();
    if (!atoms_inside(carbon.groups, count) || !atoms_inside(hsqc.slots, count)) {
        return invalid("a paired atom lies outside the molecule");
    }
    HmbcScore scored;
    scored.peaks.reserve(partners.size());
    Distances distances{molecule};
    double total = 0;
    for (const auto& peak : partners) {
        const auto protons = atoms_on(hsqc.slots, peak.hsqc);
        const auto carbons = atoms_on(carbon.groups, peak.carbon);
        if (protons.empty() || carbons.empty()) {
            ++scored.unknown;
            scored.peaks.push_back({.verdict = HmbcVerdict::Unknown, .bonds = std::nullopt});
            continue;
        }
        const auto bonds = distances.bonds(protons, carbons);
        const auto verdict = verdict_of(bonds);
        switch (verdict) {
            case HmbcVerdict::Explained:
                ++scored.explained;
                break;
            case HmbcVerdict::FourBond:
                ++scored.four_bond;
                total += options.four_bond * options.cap;
                break;
            case HmbcVerdict::Unexplained:
            case HmbcVerdict::Unknown:
                ++scored.unexplained;
                total += options.cap;
                break;
        }
        scored.peaks.push_back({.verdict = verdict, .bonds = bonds});
    }
    const int counted = scored.explained + scored.four_bond + scored.unexplained;
    if (counted > 0) {
        scored.score = total / static_cast<double>(counted);
    }
    return scored;
}

}  // namespace arise::predict
