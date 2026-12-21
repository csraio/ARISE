#include "arise/predict/hmbc_score.hpp"

#include "arise/chem/molecule.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <span>
#include <string>
#include <vector>

namespace arise::predict {
namespace {

core::Error invalid(const std::string& message) {
    return {.code = core::ErrorCode::InvalidArgument, .message = "HMBC score: " + message};
}

// Bond counts that explain a cross peak fully, and the one that explains it at a cost.
constexpr int kFewestExplained = 2;
constexpr int kMostExplained = 3;
constexpr int kFourBonds = 4;

// Every atom of an item (group or slot) whose peak is one of `peaks`, into `atoms` (cleared
// first, its memory kept). An atom may appear twice; the bond count is a minimum, so that
// does not matter.
template <typename Item>
void atoms_on(const std::vector<Item>& items, const std::vector<std::size_t>& peaks,
              std::vector<std::size_t>& atoms) {
    atoms.clear();
    for (const auto& item : items) {
        if (std::find(peaks.begin(), peaks.end(), item.peak) != peaks.end()) {
            atoms.insert(atoms.end(), item.atoms.begin(), item.atoms.end());
        }
    }
}

template <typename Item>
bool atoms_inside(const std::vector<Item>& items, std::size_t count) {
    return std::all_of(items.begin(), items.end(), [count](const Item& item) {
        return std::all_of(item.atoms.begin(), item.atoms.end(),
                           [count](std::size_t atom) { return atom < count; });
    });
}

// The bond distances from each proton-side atom (chem::bond_distances' breadth-first
// search), worked out once per call into one flat atoms x atoms table.
class Distances {
public:
    explicit Distances(const chem::Molecule& molecule)
        : molecule_{&molecule},
          count_{molecule.atoms().size()},
          table_(count_ * count_, -1),
          done_(count_, false) {
        queue_.reserve(count_);
    }

    // The smallest bond count (1 + path) between the two sides, or empty without a path.
    std::optional<int> bonds(std::span<const std::size_t> protons,
                             std::span<const std::size_t> carbons) {
        std::optional<int> best;
        for (const auto from : protons) {
            const auto row = row_of(from);
            for (const auto to : carbons) {
                if (row[to] >= 0 && (!best || row[to] + 1 < *best)) {
                    best = row[to] + 1;
                }
            }
        }
        return best;
    }

private:
    std::span<const int> row_of(std::size_t atom) {
        const auto row = std::span<int>{table_}.subspan(atom * count_, count_);
        if (!done_[atom]) {
            done_[atom] = true;
            queue_.assign(1, atom);
            row[atom] = 0;
            for (std::size_t next = 0; next < queue_.size(); ++next) {
                const auto at = queue_[next];
                for (const auto bond : molecule_->bonds_of(at)) {
                    const auto neighbor = molecule_->neighbor(bond, at);
                    if (row[neighbor] < 0) {
                        row[neighbor] = row[at] + 1;
                        queue_.push_back(neighbor);
                    }
                }
            }
        }
        return row;
    }

    const chem::Molecule* molecule_;
    std::size_t count_;
    std::vector<int> table_;  // row-major: from, then to; -1 without a path (or not yet worked out)
    std::vector<bool> done_;  // whether each row was worked out
    std::vector<std::size_t> queue_;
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
    std::vector<std::size_t> protons;
    std::vector<std::size_t> carbons;
    double total = 0;
    for (const auto& peak : partners) {
        atoms_on(hsqc.slots, peak.hsqc, protons);
        atoms_on(carbon.groups, peak.carbon, carbons);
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
