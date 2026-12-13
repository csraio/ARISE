#include "arise/chem/perception.hpp"

#include <algorithm>
#include <array>
#include <cstdint>
#include <iterator>
#include <limits>
#include <map>
#include <memory>
#include <set>
#include <span>
#include <string>
#include <utility>

namespace arise::chem {
namespace {

constexpr int kAromaticBondCode = 4;     // distinct from bond orders 1-3
constexpr int kDelocalizedBondCode = 5;  // a bond to a resonance-shared terminal atom
constexpr int kDelocalizedCharge = 100;  // invariant of a resonance-shared terminal atom

// A ring's atoms in walking order.
using Ring = std::vector<std::size_t>;

bool is_ring_element(Element element) noexcept {
    return element == Element::C || element == Element::N || element == Element::O ||
           element == Element::S;
}

// Index into molecule.bonds() of the bond between a and b, if any.
std::optional<std::size_t> find_bond(const Molecule& molecule, std::size_t a,
                                     std::size_t b) noexcept {
    for (const auto bond : molecule.bonds_of(a)) {
        if (molecule.neighbor(bond, a) == b) {
            return bond;
        }
    }
    return std::nullopt;
}

BondOrder order_of(const Molecule& molecule, std::size_t bond) noexcept {
    return molecule.bonds()[bond].order;
}

// Per bond: whether it lies in a ring, i.e. is not a bridge (removing it does not
// disconnect its two atoms). Bridges by depth-first low-links (Tarjan), iterative so a
// long chain cannot overflow the stack; the parent bond is skipped by index.
std::vector<bool> ring_bonds(const Molecule& molecule) {
    const std::size_t n = molecule.atoms().size();
    constexpr auto kUnseen = std::numeric_limits<std::size_t>::max();
    std::vector<std::size_t> entered(n, kUnseen);
    std::vector<std::size_t> low(n, 0);
    std::vector<bool> in_ring(molecule.bonds().size(), true);
    struct Frame {
        std::size_t atom;
        std::size_t parent_bond;
        std::size_t next;  // index into bonds_of(atom)
    };
    std::vector<Frame> stack;
    std::size_t clock = 0;
    for (std::size_t root = 0; root < n; ++root) {
        if (entered[root] != kUnseen) {
            continue;
        }
        entered[root] = low[root] = clock++;
        stack.push_back({.atom = root, .parent_bond = kUnseen, .next = 0});
        while (!stack.empty()) {
            auto& frame = stack.back();
            const auto bonds = molecule.bonds_of(frame.atom);
            if (frame.next < bonds.size()) {
                const auto bond = bonds[frame.next++];
                if (bond == frame.parent_bond) {
                    continue;
                }
                const auto other = molecule.neighbor(bond, frame.atom);
                if (entered[other] == kUnseen) {
                    entered[other] = low[other] = clock++;
                    stack.push_back({.atom = other, .parent_bond = bond, .next = 0});
                } else {
                    low[frame.atom] = std::min(low[frame.atom], entered[other]);
                }
                continue;
            }
            const Frame done = frame;
            stack.pop_back();
            if (!stack.empty()) {
                const auto parent = stack.back().atom;
                low[parent] = std::min(low[parent], low[done.atom]);
                if (low[done.atom] > entered[parent]) {
                    in_ring[done.parent_bond] = false;
                }
            }
        }
    }
    return in_ring;
}

// Per atom: C, N, O or S (is_ring_element).
std::vector<bool> ring_elements(const Molecule& molecule) {
    std::vector<bool> allowed;
    allowed.reserve(molecule.atoms().size());
    for (const auto& atom : molecule.atoms()) {
        allowed.push_back(is_ring_element(atom.element));
    }
    return allowed;
}

// Drops from `allowed` every atom with fewer than two ring bonds to other allowed atoms,
// repeatedly (the 2-core): a cycle through allowed atoms keeps two such bonds at each of
// its atoms, so no cycle is lost. Returns whether any allowed atom is left.
bool keep_cycle_core(const Molecule& molecule, const std::vector<bool>& ring_bonds,
                     std::vector<bool>& allowed) {
    const std::size_t n = allowed.size();
    std::vector<int> degree(n, 0);
    std::vector<std::size_t> drop;
    for (std::size_t atom = 0; atom < n; ++atom) {
        if (!allowed[atom]) {
            continue;
        }
        for (const auto bond : molecule.bonds_of(atom)) {
            degree[atom] += ring_bonds[bond] && allowed[molecule.neighbor(bond, atom)] ? 1 : 0;
        }
        if (degree[atom] < 2) {
            drop.push_back(atom);
        }
    }
    std::size_t left = static_cast<std::size_t>(std::count(allowed.begin(), allowed.end(), true));
    while (!drop.empty()) {
        const auto atom = drop.back();
        drop.pop_back();
        if (!allowed[atom]) {
            continue;
        }
        allowed[atom] = false;
        --left;
        for (const auto bond : molecule.bonds_of(atom)) {
            const auto other = molecule.neighbor(bond, atom);
            if (ring_bonds[bond] && allowed[other] && --degree[other] < 2) {
                drop.push_back(other);
            }
        }
    }
    return left > 0;
}

// Every simple cycle of `min_size` to `max_size` atoms (min_size at least 3) among the
// `allowed` atoms, each listed once in walking order, starting at its smallest atom; one
// list per size, find()[size - min_size]. One walk serves all sizes: each list comes out in
// the order a walk for that size alone would give. Only ring bonds are walked: a cycle
// never uses a bridge, so skipping bridges finds the same cycles in the same order.
class RingFinder {
public:
    RingFinder(const Molecule& molecule, std::size_t min_size, std::size_t max_size,
               const std::vector<bool>& ring_bonds, const std::vector<bool>& allowed)
        : molecule_{&molecule},
          min_size_{min_size},
          max_size_{max_size},
          ring_bonds_{&ring_bonds},
          allowed_{&allowed},
          rings_(max_size - min_size + 1) {}

    std::vector<std::vector<Ring>> find() {
        on_path_.assign(molecule_->atoms().size(), false);
        for (std::size_t start = 0; start < molecule_->atoms().size(); ++start) {
            if ((*allowed_)[start]) {
                measure_from(start);
                path_ = {start};
                on_path_[start] = true;
                extend(start);
                on_path_[start] = false;
            }
        }
        return std::move(rings_);
    }

private:
    // Bonds from `start` to every atom a walk from `start` may visit (allowed atoms above
    // `start`, over ring bonds), searching only as deep as a cycle can reach; kFar beyond.
    void measure_from(std::size_t start) {
        distance_.assign(molecule_->atoms().size(), kFar);
        queue_.clear();
        distance_[start] = 0;
        queue_.push_back(start);
        for (std::size_t head = 0; head < queue_.size(); ++head) {
            const auto atom = queue_[head];
            if (distance_[atom] + 1 >= max_size_) {
                continue;
            }
            for (const auto bond : molecule_->bonds_of(atom)) {
                const auto next = molecule_->neighbor(bond, atom);
                if ((*ring_bonds_)[bond] && next > start && (*allowed_)[next] &&
                    distance_[next] == kFar) {
                    distance_[next] = distance_[atom] + 1;
                    queue_.push_back(next);
                }
            }
        }
    }

    void extend(std::size_t start) {
        const std::size_t last = path_.back();
        for (const auto bond : molecule_->bonds_of(last)) {
            if (!(*ring_bonds_)[bond]) {
                continue;
            }
            const std::size_t next = molecule_->neighbor(bond, last);
            if (next == start && path_.size() >= min_size_) {
                record();
            }
            // A cycle through `next` has at least path_.size() + distance_[next] atoms (the
            // way back avoids the path, so it is no shorter than the distance): a longer one
            // is never recorded, so the walk skips it without changing what it finds.
            if (path_.size() == max_size_ || next <= start || on_path_[next] ||
                !(*allowed_)[next] || path_.size() + distance_[next] > max_size_) {
                continue;
            }
            path_.push_back(next);
            on_path_[next] = true;
            extend(start);
            on_path_[next] = false;
            path_.pop_back();
        }
    }

    // Each cycle is walked in both directions; keep the one whose second atom is smaller.
    void record() {
        if (path_[1] < path_.back()) {
            rings_[path_.size() - min_size_].push_back(path_);
        }
    }

    const Molecule* molecule_;  // not null
    std::size_t min_size_;
    std::size_t max_size_;
    const std::vector<bool>* ring_bonds_;  // not null; per bond, from ring_bonds()
    const std::vector<bool>* allowed_;     // not null; per atom
    static constexpr std::size_t kFar = std::numeric_limits<std::size_t>::max() / 2;

    std::vector<std::size_t> path_;
    std::vector<bool> on_path_;             // per atom: on path_
    std::vector<std::size_t> distance_;     // per atom: measure_from() of the current start
    std::vector<std::size_t> queue_;        // measure_from()'s search queue
    std::vector<std::vector<Ring>> rings_;  // per size
};

// The single double-bond partner of `atom`, or nothing when the atom has no double bond,
// several, or a triple bond.
std::optional<std::size_t> sole_double_partner(const Molecule& molecule, std::size_t atom) {
    std::optional<std::size_t> partner;
    for (const auto bond : molecule.bonds_of(atom)) {
        const auto order = order_of(molecule, bond);
        if (order == BondOrder::Triple || (order == BondOrder::Double && partner.has_value())) {
            return std::nullopt;
        }
        if (order == BondOrder::Double) {
            partner = molecule.neighbor(bond, atom);
        }
    }
    return partner;
}

bool has_only_single_bonds(const Molecule& molecule, std::size_t atom) {
    const auto bonds = molecule.bonds_of(atom);
    return std::all_of(bonds.begin(), bonds.end(), [&](std::size_t bond) {
        return order_of(molecule, bond) == BondOrder::Single;
    });
}

// Whether ring atom `i` has exactly one double bond, lying in the ring or in an aromatic
// ring already found (fused systems).
bool pi_carbon(const Molecule& molecule, const Ring& ring, std::size_t i,
               const std::vector<bool>& aromatic_bonds) {
    const std::size_t atom = ring[i];
    const auto partner = sole_double_partner(molecule, atom);
    if (!partner.has_value()) {
        return false;
    }
    const std::size_t n = ring.size();
    const bool in_ring = *partner == ring[(i + 1) % n] || *partner == ring[(i + n - 1) % n];
    const auto bond = find_bond(molecule, atom, *partner);
    return in_ring || (bond.has_value() && aromatic_bonds[*bond]);
}

// Six-membered: every atom C or N with one pi bond. Five-membered: one lone-pair donor
// (O or S with only its two ring bonds, or N with only single bonds) and four carbons with
// one pi bond each (Huckel 6 pi: furan, thiophene, pyrrole).
bool is_aromatic(const Molecule& molecule, const Ring& ring,
                 const std::vector<bool>& aromatic_bonds) {
    const auto& atoms = molecule.atoms();
    if (ring.size() == 6) {
        for (std::size_t i = 0; i < 6; ++i) {
            const auto element = atoms[ring[i]].element;
            if ((element != Element::C && element != Element::N) ||
                !pi_carbon(molecule, ring, i, aromatic_bonds)) {
                return false;
            }
        }
        return true;
    }
    int donors = 0;
    for (std::size_t i = 0; i < ring.size(); ++i) {
        const auto atom = ring[i];
        const auto element = atoms[atom].element;
        if (element == Element::C) {
            if (!pi_carbon(molecule, ring, i, aromatic_bonds)) {
                return false;
            }
            continue;
        }
        const bool donor = has_only_single_bonds(molecule, atom) &&
                           (element == Element::N || molecule.bonds_of(atom).size() == 2);
        if (!donor || (element != Element::N && element != Element::O && element != Element::S)) {
            return false;
        }
        ++donors;
    }
    return donors == 1;
}

struct Aromaticity {
    std::vector<Ring> rings;       // in walking order
    std::vector<bool> bonds;       // per bond: inside an aromatic ring
    std::vector<bool> atoms;       // per atom: in an aromatic ring
    std::vector<bool> ring_bonds;  // per bond: in any ring (ring_bonds())
};

Aromaticity perceive_aromaticity(const Molecule& molecule) {
    Aromaticity result;
    result.atoms.assign(molecule.atoms().size(), false);
    result.bonds.assign(molecule.bonds().size(), false);
    // Only atoms that can pass is_aromatic(): C or N with one double bond (sole double
    // partner), or a lone-pair donor (N with only single bonds, O or S with only its two
    // single bonds). A ring through any other atom is never aromatic, so leaving such atoms
    // out finds the same aromatic rings in the same order.
    std::vector<bool> allowed;
    allowed.reserve(molecule.atoms().size());
    for (std::size_t atom = 0; atom < molecule.atoms().size(); ++atom) {
        const auto element = molecule.atoms()[atom].element;
        const bool pi = (element == Element::C || element == Element::N) &&
                        sole_double_partner(molecule, atom).has_value();
        const bool donor =
            has_only_single_bonds(molecule, atom) &&
            (element == Element::N || ((element == Element::O || element == Element::S) &&
                                       molecule.bonds_of(atom).size() == 2));
        allowed.push_back(pi || donor);
    }
    result.ring_bonds = ring_bonds(molecule);
    if (!keep_cycle_core(molecule, result.ring_bonds, allowed)) {
        return result;  // no cycle through atoms that can be aromatic
    }
    auto found = RingFinder{molecule, 5, 6, result.ring_bonds, allowed}.find();
    auto pending = std::move(found[1]);  // six-membered first, then five
    const auto& five = found[0];
    pending.insert(pending.end(), five.begin(), five.end());
    bool changed = true;
    while (changed) {
        changed = false;
        for (auto it = pending.begin(); it != pending.end();) {
            if (!is_aromatic(molecule, *it, result.bonds)) {
                ++it;
                continue;
            }
            const std::size_t n = it->size();
            for (std::size_t i = 0; i < n; ++i) {
                if (const auto bond = find_bond(molecule, (*it)[i], (*it)[(i + 1) % n])) {
                    result.bonds[*bond] = true;
                }
                result.atoms[(*it)[i]] = true;
            }
            result.rings.push_back(*it);
            it = pending.erase(it);
            changed = true;
        }
    }
    return result;
}

// Per-atom integer signatures stored end to end: signature i is
// values[offsets[i], offsets[i + 1]).
struct Signatures {
    std::vector<int> values;
    std::vector<std::size_t> offsets{0};

    void clear() {
        values.clear();
        offsets.assign(1, 0);
    }
    void close() { offsets.push_back(values.size()); }
    [[nodiscard]] std::size_t size() const noexcept { return offsets.size() - 1; }
    [[nodiscard]] std::span<const int> operator[](std::size_t i) const noexcept {
        return std::span<const int>{values}.subspan(offsets[i], offsets[i + 1] - offsets[i]);
    }
};

// Dense ranks of `signatures`: equal signatures get equal ranks, ordered by value
// (operator<), so the ranks do not depend on atom order.
template <typename Signature>
std::vector<int> rank(const std::vector<Signature>& signatures) {
    const std::size_t n = signatures.size();
    std::vector<std::size_t> order(n);
    for (std::size_t i = 0; i < n; ++i) {
        order[i] = i;
    }
    std::sort(order.begin(), order.end(),
              [&](std::size_t a, std::size_t b) { return signatures[a] < signatures[b]; });
    std::vector<int> result(n);
    int next = 0;
    for (std::size_t k = 0; k < n; ++k) {
        if (k > 0 && signatures[order[k - 1]] < signatures[order[k]]) {
            ++next;
        }
        result[order[k]] = next;
    }
    return result;
}

// Number of distinct values in `labels` (all non-negative).
std::size_t distinct(const std::vector<int>& labels) {
    if (labels.empty()) {
        return 0;
    }
    std::vector<bool> seen(
        static_cast<std::size_t>(*std::max_element(labels.begin(), labels.end())) + 1, false);
    std::size_t count = 0;
    for (const int label : labels) {
        if (!seen[static_cast<std::size_t>(label)]) {
            seen[static_cast<std::size_t>(label)] = true;
            ++count;
        }
    }
    return count;
}

bool is_carbonyl_carbon(const Molecule& molecule, std::size_t atom) {
    // A neutral C=O: an oxonium C=[O+] (an ylide form PubChem sometimes lists) is not one.
    if (molecule.atoms()[atom].element != Element::C || molecule.atoms()[atom].charge != 0) {
        return false;
    }
    const auto bonds = molecule.bonds_of(atom);
    return std::any_of(bonds.begin(), bonds.end(), [&](std::size_t bond) {
        const auto& other = molecule.atoms()[molecule.neighbor(bond, atom)];
        return order_of(molecule, bond) == BondOrder::Double && other.element == Element::O &&
               other.charge == 0;
    });
}

// ---- Symmetry refinement ----------------------------------------------------------------

bool is_heavy(const Molecule& molecule, std::size_t atom) {
    return molecule.atoms()[atom].element != Element::H;
}

// Bonds from a centre atom to terminal atoms that share a charge by resonance: terminal
// heavy neighbours of one element, without hydrogens, each either double-bonded and
// neutral or single-bonded with charge -1, at least one of each kind (the O of nitro,
// carboxylate and sulfonate groups: [N+](=O)[O-], C(=O)[O-], S(=O)(=O)[O-]).
std::set<std::size_t> delocalized_bonds(const Molecule& molecule) {
    const auto& atoms = molecule.atoms();
    std::set<std::size_t> result;
    // A terminal heavy neighbour without hydrogens: the only atoms the rule looks at.
    const auto terminal = [&](std::size_t end) {
        return atoms[end].element != Element::H && molecule.hydrogen_count(end) == 0 &&
               molecule.bonds_of(end).size() == 1;
    };
    for (std::size_t centre = 0; centre < atoms.size(); ++centre) {
        const auto centre_bonds = molecule.bonds_of(centre);
        const auto terminals = std::count_if(
            centre_bonds.begin(), centre_bonds.end(),
            [&](std::size_t bond) { return terminal(molecule.neighbor(bond, centre)); });
        if (terminals < 2) {
            continue;  // the rule needs one of each kind, so at least two terminals
        }
        std::map<Element, std::vector<std::size_t>> by_element;
        std::map<Element, std::pair<bool, bool>> kinds;  // {double neutral, single anion}
        for (const auto bond : molecule.bonds_of(centre)) {
            const auto end = molecule.neighbor(bond, centre);
            const auto& atom = atoms[end];
            if (atom.element == Element::H || molecule.hydrogen_count(end) != 0 ||
                molecule.bonds_of(end).size() != 1) {
                continue;
            }
            const auto order = order_of(molecule, bond);
            const bool double_neutral = order == BondOrder::Double && atom.charge == 0;
            const bool single_anion = order == BondOrder::Single && atom.charge == -1;
            if (double_neutral || single_anion) {
                by_element[atom.element].push_back(bond);
                kinds[atom.element].first = kinds[atom.element].first || double_neutral;
                kinds[atom.element].second = kinds[atom.element].second || single_anion;
            }
        }
        for (const auto& [element, bonds] : by_element) {
            if (kinds[element].first && kinds[element].second) {
                result.insert(bonds.begin(), bonds.end());
            }
        }
    }
    return result;
}

// Starting invariants: element, isotope, charge, total hydrogens, heavy neighbours. Atoms
// that share a charge by resonance (delocalized_bonds) get one charge invariant.
// Hydrogen atoms enter only through hydrogen_count, never as neighbours, so a methyl
// written with explicit [H] atoms matches one with implicit hydrogens.
// `delocalized` is delocalized_bonds(molecule).
// Each atom's charge as an invariant: its formal charge, except one shared value for a
// terminal atom that shares a charge by resonance (delocalized_bonds), so the two O of a
// nitro group look alike. `delocalized` is delocalized_bonds(molecule).
std::vector<int> charge_invariants(const Molecule& molecule,
                                   const std::set<std::size_t>& delocalized) {
    const auto& atoms = molecule.atoms();
    std::vector<bool> shared(atoms.size(), false);
    for (const auto bond : delocalized) {
        shared[molecule.bonds()[bond].first] = true;
        shared[molecule.bonds()[bond].second] = true;
    }
    std::vector<int> charges(atoms.size());
    for (std::size_t i = 0; i < atoms.size(); ++i) {
        charges[i] =
            shared[i] && molecule.bonds_of(i).size() == 1 ? kDelocalizedCharge : atoms[i].charge;
    }
    return charges;
}

std::vector<int> initial_labels(const Molecule& molecule,
                                const std::set<std::size_t>& delocalized) {
    const auto& atoms = molecule.atoms();
    const auto charges = charge_invariants(molecule, delocalized);
    std::vector<std::array<int, 5>> signatures;
    signatures.reserve(atoms.size());
    for (std::size_t i = 0; i < atoms.size(); ++i) {
        const auto bonds = molecule.bonds_of(i);
        const auto heavy_degree = std::count_if(bonds.begin(), bonds.end(), [&](std::size_t b) {
            return is_heavy(molecule, molecule.neighbor(b, i));
        });
        signatures.push_back({
            static_cast<int>(atoms[i].element),
            atoms[i].isotope,
            charges[i],
            molecule.hydrogen_count(i),
            static_cast<int>(heavy_degree),
        });
    }
    return rank(signatures);
}

// Each atom's heavy neighbours with the code of the bond to them: the bond order, except
// that bonds of aromatic rings count as one kind, so Kekule benzene stays symmetric, and so
// do the bonds to resonance-shared terminal atoms, so the two O of a nitro group stay
// equivalent. Worked out once per molecule; refine() reads it every round.
struct Neighbourhood {
    struct Link {
        int code;
        std::size_t atom;
    };
    std::vector<Link> links;           // all atoms' links, end to end
    std::vector<std::size_t> offsets;  // atom i's links: [offsets[i], offsets[i + 1])

    [[nodiscard]] std::size_t atoms() const noexcept { return offsets.size() - 1; }
    [[nodiscard]] std::span<const Link> of(std::size_t atom) const noexcept {
        return std::span<const Link>{links}.subspan(offsets[atom],
                                                    offsets[atom + 1] - offsets[atom]);
    }
};

// `delocalized` is delocalized_bonds(molecule).
Neighbourhood neighbourhood(const Molecule& molecule, const Aromaticity& aromaticity,
                            const std::set<std::size_t>& delocalized) {
    const std::size_t n = molecule.atoms().size();
    Neighbourhood result;
    result.links.reserve(2 * molecule.bonds().size());
    result.offsets.reserve(n + 1);
    result.offsets.push_back(0);
    for (std::size_t i = 0; i < n; ++i) {
        for (const auto bond : molecule.bonds_of(i)) {
            const auto other = molecule.neighbor(bond, i);
            if (!is_heavy(molecule, other)) {
                continue;
            }
            int code = static_cast<int>(order_of(molecule, bond));
            if (aromaticity.bonds[bond]) {
                code = kAromaticBondCode;
            } else if (delocalized.contains(bond)) {
                code = kDelocalizedBondCode;
            }
            result.links.push_back({.code = code, .atom = other});
        }
        result.offsets.push_back(result.links.size());
    }
    return result;
}

// Work space for refine(), reused across rounds and calls for one molecule.
struct RefineWork {
    std::vector<int> refined;
    Signatures signatures;
    std::vector<std::pair<int, int>> around;
    std::vector<std::size_t> order;
    std::vector<std::size_t> starts;
};

// One refinement round: the dense ranks of the signatures (labels[i], then atom i's sorted
// (bond code, neighbour label) pairs), ordered lexicographically, as rank() would give.
// Atoms are grouped by label with a stable counting pass, so groups come in label order;
// only groups of two or more need their signatures, built and sorted within the group. An
// atom alone in its group keeps its place whatever its neighbours. Labels must be
// non-negative. The ranks go to work.refined; returns how many there are.
std::size_t refine_round(const Neighbourhood& neighbourhood, const std::vector<int>& labels,
                         RefineWork& work) {
    const std::size_t n = labels.size();
    // One slot per label value 0..max, plus one.
    const std::size_t values =
        n == 0 ? 0 : static_cast<std::size_t>(*std::max_element(labels.begin(), labels.end())) + 1;
    auto& starts = work.starts;
    starts.assign(values + 1, 0);
    for (const int label : labels) {
        ++starts[static_cast<std::size_t>(label) + 1];
    }
    // Signatures of atoms that share their label; empty for the others.
    auto& signatures = work.signatures;
    signatures.clear();
    for (std::size_t i = 0; i < n; ++i) {
        if (starts[static_cast<std::size_t>(labels[i]) + 1] > 1) {
            work.around.clear();
            for (const auto& link : neighbourhood.of(i)) {
                work.around.emplace_back(link.code, labels[link.atom]);
            }
            std::sort(work.around.begin(), work.around.end());
            signatures.values.push_back(labels[i]);
            for (const auto& [code, label] : work.around) {
                signatures.values.push_back(code);
                signatures.values.push_back(label);
            }
        }
        signatures.close();
    }
    for (std::size_t k = 1; k < starts.size(); ++k) {
        starts[k] += starts[k - 1];
    }
    auto& order = work.order;
    order.resize(n);
    for (std::size_t i = 0; i < n; ++i) {
        order[starts[static_cast<std::size_t>(labels[i])]++] = i;
    }
    const auto less = [&](std::size_t a, std::size_t b) {
        const auto x = signatures[a];
        const auto y = signatures[b];
        return std::lexicographical_compare(x.begin(), x.end(), y.begin(), y.end());
    };
    // starts[label] is now where the next label's group begins; sort each group of 2+.
    std::size_t begin = 0;
    for (const auto end : starts) {
        if (end - begin > 1) {
            std::sort(order.begin() + static_cast<std::ptrdiff_t>(begin),
                      order.begin() + static_cast<std::ptrdiff_t>(end), less);
        }
        begin = end;
    }
    auto& result = work.refined;
    result.resize(n);
    int next = 0;
    for (std::size_t k = 0; k < n; ++k) {
        if (k > 0 && (labels[order[k - 1]] != labels[order[k]] || less(order[k - 1], order[k]))) {
            ++next;
        }
        result[order[k]] = next;
    }
    return n == 0 ? 0 : static_cast<std::size_t>(next) + 1;
}

// Refines `labels` (all non-negative) on neighbour labels (bond code, label) until the
// number of classes stops growing.
std::vector<int> refine(const Neighbourhood& neighbourhood, std::vector<int> labels,
                        RefineWork& work) {
    const std::size_t n = neighbourhood.atoms();
    std::size_t classes = distinct(labels);
    for (std::size_t round = 0; round <= n; ++round) {
        const std::size_t refined_classes = refine_round(neighbourhood, labels, work);
        const bool stable = refined_classes == classes;
        labels.swap(work.refined);
        classes = refined_classes;
        if (stable) {
            break;
        }
    }
    return labels;
}

std::vector<std::size_t> first_appearance(const std::vector<int>& labels) {
    constexpr auto kUnseen = std::numeric_limits<std::size_t>::max();
    const std::size_t values =
        labels.empty()
            ? 0
            : static_cast<std::size_t>(*std::max_element(labels.begin(), labels.end())) + 1;
    std::vector<std::size_t> first_seen(values, kUnseen);
    std::vector<std::size_t> classes;
    classes.reserve(labels.size());
    std::size_t next = 0;
    for (const int label : labels) {
        auto& seen = first_seen[static_cast<std::size_t>(label)];
        if (seen == kUnseen) {
            seen = next++;
        }
        classes.push_back(seen);
    }
    return classes;
}

// ---- NMR equivalence rules ----------------------------------------------------------------

// An atom to separate from its class. Picks of one class normally share their new label,
// so symmetric copies stay paired; `own_label` gives the atom a label of its own.
struct Pick {
    std::size_t atom;
    bool own_label = false;
};

// Heavy neighbours of `atom`, except `skip`.
std::vector<std::size_t> heavy_neighbors(const Molecule& molecule, std::size_t atom,
                                         std::optional<std::size_t> skip = std::nullopt) {
    std::vector<std::size_t> result;
    for (const auto bond : molecule.bonds_of(atom)) {
        const auto other = molecule.neighbor(bond, atom);
        if (is_heavy(molecule, other) && other != skip) {
            result.push_back(other);
        }
    }
    return result;
}

// Number of heavy neighbours of `atom` (heavy_neighbors(...).size(), without the list).
std::size_t heavy_degree(const Molecule& molecule, std::size_t atom) {
    const auto bonds = molecule.bonds_of(atom);
    return static_cast<std::size_t>(std::count_if(bonds.begin(), bonds.end(), [&](std::size_t b) {
        return is_heavy(molecule, molecule.neighbor(b, atom));
    }));
}

bool has_double_bond_to(const Molecule& molecule, std::size_t atom, Element element) {
    const auto bonds = molecule.bonds_of(atom);
    return std::any_of(bonds.begin(), bonds.end(), [&](std::size_t bond) {
        return order_of(molecule, bond) == BondOrder::Double &&
               molecule.atoms()[molecule.neighbor(bond, atom)].element == element;
    });
}

// The lower-index member of a pair of identical groups, if `groups` is exactly such a pair.
std::optional<std::size_t> identical_pair(const std::vector<std::size_t>& groups,
                                          const std::vector<int>& labels) {
    if (groups.size() != 2 || labels[groups[0]] != labels[groups[1]]) {
        return std::nullopt;
    }
    return std::min(groups[0], groups[1]);
}

// Whether the substituents of `atom` other than `skip` are two *different* groups. A
// nitrogen's lone pair counts as a group (the chemist's rule, 2026-10-31), so a C=N
// nitrogen always qualifies.
bool two_different_groups(const Molecule& molecule, std::size_t atom, std::size_t skip,
                          const std::vector<int>& labels) {
    const auto heavy = heavy_neighbors(molecule, atom, skip);
    const int hydrogens = molecule.hydrogen_count(atom);
    if (molecule.atoms()[atom].element == Element::N) {
        return heavy.size() + static_cast<std::size_t>(hydrogens) == 1;
    }
    if (heavy.size() + static_cast<std::size_t>(hydrogens) != 2) {
        return false;
    }
    if (heavy.size() == 2) {
        return labels[heavy[0]] != labels[heavy[1]];
    }
    return heavy.size() == 1;  // one group and one H; two H are identical
}

// How a split is applied: always (fewest and most), or only in the range (most).
enum class Strength : std::uint8_t { Always, Range };

// Whether `atom` has a single bond to a nitrogen other than `skip`.
bool has_single_bond_to_nitrogen(const Molecule& molecule, std::size_t atom, std::size_t skip) {
    const auto bonds = molecule.bonds_of(atom);
    return std::any_of(bonds.begin(), bonds.end(), [&](std::size_t bond) {
        const auto other = molecule.neighbor(bond, atom);
        return other != skip && order_of(molecule, bond) == BondOrder::Single &&
               molecule.atoms()[other].element == Element::N;
    });
}

// Number of double bonds at `atom`.
std::size_t double_bonds(const Molecule& molecule, std::size_t atom) {
    const auto bonds = molecule.bonds_of(atom);
    return static_cast<std::size_t>(std::count_if(bonds.begin(), bonds.end(), [&](std::size_t b) {
        return order_of(molecule, b) == BondOrder::Double;
    }));
}

// The strength of the E/Z split of the identical pair on `end` across its double bond to
// `other`, or none. The chemist's rules (2026-10-31, revised 2026-11-08 against
// nmrshiftdb2's assigned spectra; Reference.AlwaysSplitCarbonsAreSeparatePeaksWhere-
// Nmrshiftdb2ListsBoth):
// - C=N whose N is charged or carries a second double bond (diazo C=N+=N-): no split;
// - amidine/guanidine C=N (the carbon end also bonded singly to an N) and C=C with an end
//   bonded singly to an N (enamines, enaminones, ketene aminals): a range;
// - any other C=C or C=N: always.
std::optional<Strength> ez_strength(const Molecule& molecule, std::size_t end, std::size_t other) {
    const auto& atoms = molecule.atoms();
    if (atoms[other].element == Element::N) {
        if (atoms[other].charge != 0 || double_bonds(molecule, other) > 1) {
            return std::nullopt;
        }
        return has_single_bond_to_nitrogen(molecule, end, other) ? Strength::Range
                                                                 : Strength::Always;
    }
    const bool amino = has_single_bond_to_nitrogen(molecule, other, end) ||
                       has_single_bond_to_nitrogen(molecule, end, other);
    return amino ? Strength::Range : Strength::Always;
}

// E/Z: identical groups on one end of a non-aromatic C=C or C=N, different on the other,
// of the given strength.
std::vector<Pick> ez_splits(const Molecule& molecule, const Aromaticity& aromaticity,
                            const std::vector<int>& labels, Strength strength) {
    std::vector<Pick> picks;
    const auto& atoms = molecule.atoms();
    for (std::size_t b = 0; b < molecule.bonds().size(); ++b) {
        const auto& bond = molecule.bonds()[b];
        if (bond.order != BondOrder::Double || aromaticity.bonds[b]) {
            continue;
        }
        for (const auto& [end, other] :
             {std::pair{bond.first, bond.second}, std::pair{bond.second, bond.first}}) {
            const auto other_element = atoms[other].element;
            if (atoms[end].element != Element::C ||
                (other_element != Element::C && other_element != Element::N)) {
                continue;
            }
            const auto pair = identical_pair(heavy_neighbors(molecule, end, other), labels);
            if (pair.has_value() && molecule.hydrogen_count(end) == 0 &&
                two_different_groups(molecule, other, end, labels) &&
                ez_strength(molecule, end, other) == strength) {
                picks.push_back(Pick{.atom = *pair});
            }
        }
    }
    return picks;
}

enum class Barrier : std::uint8_t { Slow, Borderline };

// The C=O/C=S (or vinylogous) partner of an amide-type N, with how its identical N-groups
// split: the chemist's rules (2026-10-31): amides and thioamides always (Slow);
// carbamates, ureas and enaminones in the range only (Borderline). Revised 2026-11-08
// against nmrshiftdb2: an N whose two identical groups each carry a double bond (N-acyl
// azoles such as N-acetylpyrrole or an N-acyl triazole) gives a range (rotation_splits).
// Added 2026-11-09: the amino N of a nitrosamine (N-N=O) always splits its identical
// groups. nmrshiftdb2 lists such pairs at different shifts in every case (11 of 11); the
// literature attributes this to rotamers about the N-N bond, measured by 13C NMR (Haky,
// Saavedra, Hilton, Org. Magn. Reson. 1983, 21, 79-82, doi:10.1002/omr.1270210202; Looney,
// Phillips, Reilly, J. Am. Chem. Soc. 1957, 79, 6136-6142, doi:10.1021/ja01580a009,
// "Nuclear Magnetic Resonance and Infrared Study of Hindered Rotation in Nitrosamines").
// Whether carbon `k` starts the C=C-C(=O) of an enaminone N-C=C-C(=O).
bool starts_enaminone(const Molecule& molecule, std::size_t k) {
    const auto& atoms = molecule.atoms();
    for (const auto bond : molecule.bonds_of(k)) {
        const auto c2 = molecule.neighbor(bond, k);
        if (order_of(molecule, bond) != BondOrder::Double || atoms[c2].element != Element::C) {
            continue;
        }
        const auto next = heavy_neighbors(molecule, c2, k);
        if (std::any_of(next.begin(), next.end(), [&](std::size_t c3) {
                return atoms[c3].element == Element::C &&
                       has_double_bond_to(molecule, c3, Element::O);
            })) {
            return true;
        }
    }
    return false;
}

std::optional<std::pair<std::size_t, Barrier>> rotation_partner(const Molecule& molecule,
                                                                std::size_t nitrogen) {
    const auto& atoms = molecule.atoms();
    for (const auto k : heavy_neighbors(molecule, nitrogen)) {
        if (atoms[k].element == Element::N && has_double_bond_to(molecule, k, Element::O)) {
            return std::pair{k, Barrier::Slow};  // nitrosamine N-N=O
        }
        if (atoms[k].element != Element::C) {
            continue;
        }
        if (has_double_bond_to(molecule, k, Element::O) ||
            has_double_bond_to(molecule, k, Element::S)) {
            const auto others = heavy_neighbors(molecule, k, nitrogen);
            const bool hetero = std::any_of(others.begin(), others.end(), [&](std::size_t o) {
                const auto e = atoms[o].element;
                return (e == Element::N || e == Element::O) &&
                       find_bond(molecule, k, o).has_value() &&
                       order_of(molecule, *find_bond(molecule, k, o)) == BondOrder::Single;
            });
            return std::pair{k, hetero ? Barrier::Borderline : Barrier::Slow};
        }
        if (starts_enaminone(molecule, k)) {
            return std::pair{k, Barrier::Borderline};
        }
    }
    return std::nullopt;
}

// Identical groups on an amide-type nitrogen, for the given barrier class.
// The N partner of the amino N of a nitrosamine written charge-separated, [N+](R)(R)=N[O-]
// (the chemist's decision, 2026-11-11: the same rule as the neutral N-N=O form).
std::optional<std::pair<std::size_t, Barrier>> charged_nitrosamine_partner(const Molecule& molecule,
                                                                           std::size_t nitrogen) {
    const auto& atoms = molecule.atoms();
    if (atoms[nitrogen].charge != 1 || molecule.hydrogen_count(nitrogen) != 0 ||
        double_bonds(molecule, nitrogen) != 1) {
        return std::nullopt;
    }
    for (const auto bond : molecule.bonds_of(nitrogen)) {
        const auto k = molecule.neighbor(bond, nitrogen);
        if (order_of(molecule, bond) != BondOrder::Double || atoms[k].element != Element::N) {
            continue;
        }
        for (const auto o : heavy_neighbors(molecule, k, nitrogen)) {
            const auto b = find_bond(molecule, k, o);
            if (atoms[o].element == Element::O && atoms[o].charge == -1 && b.has_value() &&
                order_of(molecule, *b) == BondOrder::Single) {
                return std::pair{k, Barrier::Slow};
            }
        }
    }
    return std::nullopt;
}

std::vector<Pick> rotation_splits(const Molecule& molecule, const std::vector<int>& labels,
                                  Barrier barrier) {
    std::vector<Pick> picks;
    for (std::size_t i = 0; i < molecule.atoms().size(); ++i) {
        if (molecule.atoms()[i].element != Element::N) {
            continue;
        }
        const bool neutral_amino =
            has_only_single_bonds(molecule, i) && molecule.hydrogen_count(i) == 0;
        const auto partner = neutral_amino ? rotation_partner(molecule, i)
                                           : charged_nitrosamine_partner(molecule, i);
        if (!partner.has_value()) {
            continue;
        }
        const auto groups = heavy_neighbors(molecule, i, partner->first);
        const auto pair = identical_pair(groups, labels);
        if (!pair.has_value()) {
            continue;
        }
        const bool conjugated_both = std::all_of(groups.begin(), groups.end(), [&](std::size_t g) {
            return double_bonds(molecule, g) > 0;
        });
        if ((conjugated_both ? Barrier::Borderline : partner->second) == barrier) {
            picks.push_back(Pick{.atom = *pair});
        }
    }
    return picks;
}

// The chemist's range rules of 2026-11-09 (nmrshiftdb2 support in the plan):
// - gem pair on a ring atom: two identical exocyclic groups on an sp3 ring atom (e.g. the
//   methyls of 1,1-dimethylcyclohexane); a ring atom's own ring neighbours are not a pair;
// - allene terminal pair: two identical groups on a terminal C of C=C=C whose far terminal
//   carries two different groups.
// The gem pair on `atom`, when it is an sp3 ring atom with two identical exocyclic groups.
// `in_ring` is ring_bonds(molecule).
std::optional<std::size_t> ring_gem_pair(const Molecule& molecule, std::size_t atom,
                                         const std::vector<int>& labels,
                                         const std::vector<bool>& in_ring) {
    bool ring_atom = false;
    std::vector<std::size_t> exocyclic;
    for (const auto b : molecule.bonds_of(atom)) {
        const auto other = molecule.neighbor(b, atom);
        if (in_ring[b]) {
            ring_atom = true;
        } else if (molecule.atoms()[other].element != Element::H) {
            exocyclic.push_back(other);
        }
    }
    if (!ring_atom) {
        return std::nullopt;
    }
    return identical_pair(exocyclic, labels);
}

// The identical pair on `terminal`, a C without H at one end of an allene C=C=C whose far
// terminal carries two different groups; one pick per such allene.
void allene_terminal_pairs(const Molecule& molecule, std::size_t terminal,
                           const std::vector<int>& labels, std::vector<Pick>& picks) {
    const auto& atoms = molecule.atoms();
    for (const auto b : molecule.bonds_of(terminal)) {
        const auto mid = molecule.neighbor(b, terminal);
        if (order_of(molecule, b) != BondOrder::Double || atoms[mid].element != Element::C ||
            double_bonds(molecule, mid) != 2) {
            continue;
        }
        for (const auto b2 : molecule.bonds_of(mid)) {
            const auto far = molecule.neighbor(b2, mid);
            if (far == terminal || order_of(molecule, b2) != BondOrder::Double ||
                atoms[far].element != Element::C ||
                !two_different_groups(molecule, far, mid, labels)) {
                continue;
            }
            if (const auto pair =
                    identical_pair(heavy_neighbors(molecule, terminal, mid), labels)) {
                picks.push_back(Pick{.atom = *pair});
            }
        }
    }
}

std::vector<Pick> gem_and_allene_splits(const Molecule& molecule, const std::vector<int>& labels,
                                        const std::vector<bool>& in_ring) {
    std::vector<Pick> picks;
    const auto& atoms = molecule.atoms();
    for (std::size_t atom = 0; atom < atoms.size(); ++atom) {
        if (atoms[atom].element == Element::H) {
            continue;
        }
        if (has_only_single_bonds(molecule, atom)) {
            if (const auto pair = ring_gem_pair(molecule, atom, labels, in_ring)) {
                picks.push_back(Pick{.atom = *pair});
            }
        } else if (atoms[atom].element == Element::C && molecule.hydrogen_count(atom) == 0) {
            allene_terminal_pairs(molecule, atom, labels, picks);
        }
    }
    return picks;
}

// Whether all substituent groups of `atom` (heavy neighbours by label, plus each H) differ.
bool all_groups_differ(const Molecule& molecule, std::size_t atom, const std::vector<int>& labels) {
    const auto bonds = molecule.bonds_of(atom);
    for (std::size_t i = 0; i < bonds.size(); ++i) {
        const auto a = molecule.neighbor(bonds[i], atom);
        if (!is_heavy(molecule, a)) {
            continue;
        }
        for (std::size_t j = i + 1; j < bonds.size(); ++j) {
            const auto b = molecule.neighbor(bonds[j], atom);
            if (is_heavy(molecule, b) && labels[a] == labels[b]) {
                return false;
            }
        }
    }
    return molecule.hydrogen_count(atom) <= 1;
}

// Whether `atom` is the central carbon of an allene C=C=C whose two terminals each carry
// two different groups: a chirality element for the "any stereocentre" rule (the chemist's
// decision, 2026-11-11). Judged on the molecule's topological symmetry (`topological`), so a
// range split of a terminal's identical pair does not make the allene chiral.
bool is_chiral_allene_centre(const Molecule& molecule, std::size_t centre,
                             const std::vector<int>& labels) {
    const auto& atoms = molecule.atoms();
    if (double_bonds(molecule, centre) != 2) {
        return false;
    }
    int chiral_ends = 0;
    for (const auto bond : molecule.bonds_of(centre)) {
        const auto terminal = molecule.neighbor(bond, centre);
        if (order_of(molecule, bond) != BondOrder::Double ||
            atoms[terminal].element != Element::C ||
            !two_different_groups(molecule, terminal, centre, labels)) {
            return false;
        }
        ++chiral_ends;
    }
    return chiral_ends == 2;
}

bool is_stereocentre(const Molecule& molecule, std::size_t atom, const std::vector<int>& labels,
                     const std::vector<int>& topological) {
    const auto element = molecule.atoms()[atom].element;
    const auto groups =
        heavy_degree(molecule, atom) + static_cast<std::size_t>(molecule.hydrogen_count(atom));
    if (element == Element::C && is_chiral_allene_centre(molecule, atom, topological)) {
        return true;
    }
    if (element == Element::C) {
        return has_only_single_bonds(molecule, atom) && groups == 4 &&
               all_groups_differ(molecule, atom, labels);
    }
    // Sulfoxide S(=O), and sulfilimine S(=N) (added 2026-11-11), with two different groups.
    if (element == Element::S) {
        const bool double_to_o_or_n = has_double_bond_to(molecule, atom, Element::O) ||
                                      has_double_bond_to(molecule, atom, Element::N);
        return groups == 3 && double_to_o_or_n && molecule.bonds_of(atom).size() == 3 &&
               all_groups_differ(molecule, atom, labels);
    }
    if (element == Element::P) {  // three different groups, with or without P=O/P=S
        return groups >= 3 && all_groups_differ(molecule, atom, labels);
    }
    return false;
}

// Whether `atom` can be a prochiral centre: an sp3 C or Si, or a quaternary N+, with four
// groups (Caabc); or a P, S, Se or I centre with at least three groups (ArI(OAc)2, the two
// O of a sulfone). Neutral amines are left out (the chemist's rule, 2026-10-31).
bool can_be_prochiral(const Molecule& molecule, std::size_t atom, std::size_t groups) {
    const auto& a = molecule.atoms()[atom];
    switch (a.element) {
        case Element::C:
        case Element::Si:
            return has_only_single_bonds(molecule, atom) && groups == 4;
        case Element::N:
            return a.charge == 1 && has_only_single_bonds(molecule, atom) && groups == 4;
        case Element::P:
        case Element::S:
        case Element::Se:
        case Element::I:
            return groups >= 3;
        default:
            return false;
    }
}

// The lower-index member of the identical pair on a prochiral centre (can_be_prochiral):
// two identical groups and the others all different, at most one H.
std::optional<std::size_t> prochiral_pair(const Molecule& molecule, std::size_t atom,
                                          const std::vector<int>& labels) {
    const int hydrogens = molecule.hydrogen_count(atom);
    const auto groups = heavy_degree(molecule, atom) + static_cast<std::size_t>(hydrogens);
    if (!can_be_prochiral(molecule, atom, groups) || hydrogens > 1) {
        return std::nullopt;
    }
    const auto heavy = heavy_neighbors(molecule, atom);
    std::map<int, std::vector<std::size_t>> by_label;
    for (const auto h : heavy) {
        by_label[labels[h]].push_back(h);
    }
    std::optional<std::size_t> pair;
    for (const auto& [label, members] : by_label) {
        if (members.size() > 2 || (members.size() == 2 && pair.has_value())) {
            return std::nullopt;  // three identical groups, or two identical pairs
        }
        if (members.size() == 2) {
            pair = std::min(members[0], members[1]);
        }
    }
    const bool rest_differ = by_label.size() + static_cast<std::size_t>(hydrogens) == groups - 1;
    return rest_differ ? pair : std::nullopt;
}

// Diastereotopic splits, which may or may not show: when the molecule has a stereocentre
// or at least two prochiral centres (these make each other's groups diastereotopic), one
// of each prochiral pair, and every stereocentre on its own (unknown configuration can
// break a symmetry). Over-splitting only widens the range, the safe direction.
std::vector<Pick> stereo_splits(const Molecule& molecule, const std::vector<int>& labels,
                                const std::vector<int>& topological) {
    std::vector<Pick> stereocentres;
    std::vector<Pick> prochiral;
    for (std::size_t i = 0; i < molecule.atoms().size(); ++i) {
        if (is_stereocentre(molecule, i, labels, topological)) {
            stereocentres.push_back(Pick{.atom = i, .own_label = true});
        } else if (const auto pair = prochiral_pair(molecule, i, labels)) {
            prochiral.push_back(Pick{.atom = *pair});
        }
    }
    if (stereocentres.empty() && prochiral.size() < 2) {
        return {};
    }
    stereocentres.insert(stereocentres.end(), prochiral.begin(), prochiral.end());
    return stereocentres;
}

// Gives each class of picked atoms one new label and refines, repeating until the rules
// pick nothing new. Picked atoms of one class share a label, so symmetric copies (both
// "cis" methyls of a symmetric molecule) stay equivalent to each other.
template <typename Rules>
std::vector<int> split_until_stable(const Molecule& molecule, const Neighbourhood& neighbourhood,
                                    std::vector<int> labels, Rules rules, RefineWork& work) {
    for (std::size_t round = 0; round <= molecule.atoms().size(); ++round) {
        const auto picks = rules(labels);
        if (picks.empty()) {
            break;
        }
        const std::size_t before = distinct(labels);
        int next = *std::max_element(labels.begin(), labels.end()) + 1;
        std::map<int, int> new_label;
        for (const auto& pick : picks) {
            if (pick.own_label) {
                labels[pick.atom] = next++;
                continue;
            }
            const auto [it, inserted] = new_label.emplace(labels[pick.atom], next);
            next += inserted ? 1 : 0;
            labels[pick.atom] = it->second;
        }
        labels = refine(neighbourhood, std::move(labels), work);
        if (distinct(labels) == before) {
            break;
        }
    }
    return labels;
}

// ---- Functional groups (docs/chem_group_definitions.md) -----------------------------------

bool is_element(const Molecule& molecule, std::size_t atom, Element element) {
    return molecule.atoms()[atom].element == element;
}

// What a carbonyl carbon's single-bonded neighbours are, to tell its family apart.
struct CarbonylSides {
    std::vector<std::size_t> oxygens;    // single-bonded O
    std::vector<std::size_t> nitrogens;  // single-bonded N
    std::vector<std::size_t> carbons;    // single-bonded C
    bool other = false;                  // single-bonded S, halogen, ...
};

CarbonylSides carbonyl_sides(const Molecule& molecule, std::size_t carbon) {
    CarbonylSides sides;
    for (const auto bond : molecule.bonds_of(carbon)) {
        const auto n = molecule.neighbor(bond, carbon);
        if (order_of(molecule, bond) != BondOrder::Single || !is_heavy(molecule, n)) {
            continue;
        }
        if (is_element(molecule, n, Element::O)) {
            sides.oxygens.push_back(n);
        } else if (is_element(molecule, n, Element::N)) {
            sides.nitrogens.push_back(n);
        } else if (is_element(molecule, n, Element::C)) {
            sides.carbons.push_back(n);
        } else {
            sides.other = true;
        }
    }
    return sides;
}

// An OH, or an O- with a single heavy neighbour, which counts as the OH of its neutral
// parent (carboxylate as acid, alkoxide as alcohol; user decision 2026-11-01).
bool is_hydroxyl_like(const Molecule& molecule, std::size_t oxygen) {
    if (molecule.hydrogen_count(oxygen) > 0) {
        return true;
    }
    return molecule.atoms()[oxygen].charge == -1 && heavy_neighbors(molecule, oxygen).size() == 1;
}

// An O bonded by single bonds to `carbonyl` and to another carbon that is not a carbonyl C.
bool ester_oxygen(const Molecule& molecule, std::size_t oxygen, std::size_t carbonyl) {
    if (molecule.hydrogen_count(oxygen) > 0) {
        return false;
    }
    const auto others = heavy_neighbors(molecule, oxygen, carbonyl);
    return others.size() == 1 && is_element(molecule, others[0], Element::C) &&
           !is_carbonyl_carbon(molecule, others[0]);
}

// A carbamate's O bonded to an oxime N (C=N-O-C(=O)-N: methomyl, aldicarb).
bool oxime_carbamate_oxygen(const Molecule& molecule, std::size_t oxygen, std::size_t carbonyl) {
    const auto others = heavy_neighbors(molecule, oxygen, carbonyl);
    return molecule.hydrogen_count(oxygen) == 0 && others.size() == 1 &&
           is_element(molecule, others[0], Element::N) &&
           has_double_bond_to(molecule, others[0], Element::C);
}

bool carbonyl_is(const Molecule& molecule, std::size_t carbon, Group group) {
    const auto sides = carbonyl_sides(molecule, carbon);
    const std::size_t o = sides.oxygens.size();
    const std::size_t n = sides.nitrogens.size();
    if (sides.other) {
        return false;
    }
    const auto any_ester_o = [&] {
        return std::any_of(sides.oxygens.begin(), sides.oxygens.end(),
                           [&](std::size_t x) { return ester_oxygen(molecule, x, carbon); });
    };
    switch (group) {
        case Group::CarboxylicAcid:
            return o == 1 && n == 0 && is_hydroxyl_like(molecule, sides.oxygens[0]);
        case Group::Aldehyde:
            return o == 0 && n == 0 && molecule.hydrogen_count(carbon) > 0;
        case Group::Ketone:
            return o == 0 && n == 0 && sides.carbons.size() == 2;
        case Group::CarboxylicEster:
            return o == 1 && n == 0 && any_ester_o();
        case Group::CarbonateEster:
            return o == 2 && n == 0 && ester_oxygen(molecule, sides.oxygens[0], carbon) &&
                   ester_oxygen(molecule, sides.oxygens[1], carbon);
        case Group::Carboxamide:
            return o == 0 && n == 1;
        case Group::CarbamateEster:
            return o == 1 && n == 1 &&
                   (any_ester_o() || oxime_carbamate_oxygen(molecule, sides.oxygens[0], carbon));
        case Group::Urea:
            return o == 0 && n == 2;
        default:
            return false;
    }
}

// The single heavy neighbour of a hydroxyl O, if the O is an OH with exactly one. By the
// neutral parent (user decision 2026-11-01), an O- with one heavy neighbour counts as the
// OH it came from: carboxylate, alkoxide, phenoxide.
std::optional<std::size_t> hydroxyl_carbon(const Molecule& molecule, std::size_t oxygen) {
    const auto heavy = heavy_neighbors(molecule, oxygen);
    if (!is_hydroxyl_like(molecule, oxygen) || heavy.size() != 1 ||
        !is_element(molecule, heavy[0], Element::C)) {
        return std::nullopt;
    }
    return heavy[0];
}

bool has_nonaromatic_double_bond(const Molecule& molecule, const Aromaticity& aromaticity,
                                 std::size_t atom, Element partner) {
    const auto bonds = molecule.bonds_of(atom);
    return std::any_of(bonds.begin(), bonds.end(), [&](std::size_t bond) {
        return order_of(molecule, bond) == BondOrder::Double && !aromaticity.bonds[bond] &&
               is_element(molecule, molecule.neighbor(bond, atom), partner);
    });
}

// Carbon atoms in an aromatic ring made only of carbons (benzene rings).
std::vector<bool> carbocyclic_aromatic_atoms(const Molecule& molecule,
                                             const Aromaticity& aromaticity) {
    std::vector<bool> result(molecule.atoms().size(), false);
    for (const auto& ring : aromaticity.rings) {
        const bool all_carbon = std::all_of(ring.begin(), ring.end(), [&](std::size_t a) {
            return is_element(molecule, a, Element::C);
        });
        for (const auto a : ring) {
            result[a] = result[a] || all_carbon;
        }
    }
    return result;
}

// Whether an aromatic ring has `size` atoms, exactly one of them `hetero` (or none when
// `hetero` is C), the rest carbon.
bool ring_is(const Molecule& molecule, const Ring& ring, std::size_t size, Element hetero) {
    if (ring.size() != size) {
        return false;
    }
    const auto count = std::count_if(
        ring.begin(), ring.end(), [&](std::size_t a) { return is_element(molecule, a, hetero); });
    const auto carbons = std::count_if(ring.begin(), ring.end(), [&](std::size_t a) {
        return is_element(molecule, a, Element::C);
    });
    if (hetero == Element::C) {
        return std::cmp_equal(carbons, size);
    }
    return count == 1 && std::cmp_equal(carbons + 1, size);
}

using Occurrences = std::vector<GroupOccurrence>;

// One occurrence whose hallmarks are carried by `atoms` (one list per hallmark), sorted.
GroupOccurrence occurrence(std::vector<std::vector<std::size_t>> atoms) {
    for (auto& list : atoms) {
        std::sort(list.begin(), list.end());
    }
    return GroupOccurrence{.key_atoms = std::move(atoms)};
}

// The ester O-C carbons of an ester carbonyl carbon.
std::vector<std::size_t> ester_carbons(const Molecule& molecule, std::size_t carbonyl) {
    std::vector<std::size_t> carbons;
    for (const auto o : carbonyl_sides(molecule, carbonyl).oxygens) {
        if (ester_oxygen(molecule, o, carbonyl)) {
            const auto others = heavy_neighbors(molecule, o, carbonyl);
            carbons.insert(carbons.end(), others.begin(), others.end());
        }
    }
    return carbons;
}

// Carbonyl-carbon groups (key atom the C=O carbon; an ester also its O-C carbon) and
// anhydrides (one per bridging O; key atoms both C=O carbons).
Occurrences find_carbonyl_group(const Molecule& molecule, Group group) {
    Occurrences found;
    const std::size_t n = molecule.atoms().size();
    if (group == Group::CarboxylicAnhydride) {
        for (std::size_t o = 0; o < n; ++o) {
            const auto heavy = heavy_neighbors(molecule, o);
            if (is_element(molecule, o, Element::O) && heavy.size() == 2 &&
                is_carbonyl_carbon(molecule, heavy[0]) && is_carbonyl_carbon(molecule, heavy[1])) {
                found.push_back(occurrence({heavy}));
            }
        }
        return found;
    }
    for (std::size_t c = 0; c < n; ++c) {
        if (!is_carbonyl_carbon(molecule, c) || !carbonyl_is(molecule, c, group)) {
            continue;
        }
        if (group == Group::CarboxylicEster) {
            found.push_back(occurrence({{c}, ester_carbons(molecule, c)}));
        } else {
            found.push_back(occurrence({{c}}));
        }
    }
    return found;
}

Occurrences find_oxygen_group(const Molecule& molecule, const Aromaticity& aromaticity,
                              Group group) {
    const auto carbocyclic = carbocyclic_aromatic_atoms(molecule, aromaticity);
    Occurrences found;
    for (std::size_t o = 0; o < molecule.atoms().size(); ++o) {
        if (!is_element(molecule, o, Element::O) || aromaticity.atoms[o]) {
            continue;
        }
        const auto carbon = hydroxyl_carbon(molecule, o);
        bool match = false;
        switch (group) {
            case Group::Alcohol:
                match = carbon.has_value() && has_only_single_bonds(molecule, *carbon);
                break;
            case Group::Enol:
                match = carbon.has_value() &&
                        has_nonaromatic_double_bond(molecule, aromaticity, *carbon, Element::C);
                break;
            case Group::Phenol:
                match = carbon.has_value() && carbocyclic[*carbon];
                break;
            case Group::Ether: {
                const auto heavy = heavy_neighbors(molecule, o);
                if (molecule.hydrogen_count(o) == 0 && heavy.size() == 2 &&
                    has_only_single_bonds(molecule, o) &&
                    std::all_of(heavy.begin(), heavy.end(), [&](std::size_t c) {
                        return is_element(molecule, c, Element::C) &&
                               !is_carbonyl_carbon(molecule, c);
                    })) {
                    found.push_back(occurrence({heavy}));
                }
                break;
            }
            default:
                break;
        }
        if (match) {
            found.push_back(occurrence({{*carbon}}));
        }
    }
    return found;
}

// A 2-/4-pyridone ring: five C and one N with only single bonds, a C=O on a ring carbon,
// and two C=C in the ring.
bool is_pyridone_ring(const Molecule& molecule, const Ring& ring) {
    int nitrogens = 0;
    int carbonyls = 0;
    int ring_double = 0;
    for (std::size_t i = 0; i < 6; ++i) {
        const auto a = ring[i];
        nitrogens +=
            is_element(molecule, a, Element::N) && has_only_single_bonds(molecule, a) ? 1 : 0;
        carbonyls += is_carbonyl_carbon(molecule, a) ? 1 : 0;
        const auto bond = find_bond(molecule, a, ring[(i + 1) % 6]);
        ring_double += bond.has_value() && order_of(molecule, *bond) == BondOrder::Double ? 1 : 0;
    }
    const auto carbons = std::count_if(ring.begin(), ring.end(), [&](std::size_t a) {
        return is_element(molecule, a, Element::C);
    });
    return nitrogens == 1 && carbonyls == 1 && ring_double == 2 && carbons == 5;
}

// Pyridone rings (key atom: the ring C=O carbon) plus OH groups on aromatic pyridine
// carbons (the hydroxypyridine tautomer; key atom: the C-OH carbon).
Occurrences find_pyridones(const Molecule& molecule, const Aromaticity& aromaticity) {
    Occurrences found;
    const auto allowed = ring_elements(molecule);
    const auto six = RingFinder{molecule, 6, 6, aromaticity.ring_bonds, allowed}.find();
    for (const auto& ring : six[0]) {
        if (is_pyridone_ring(molecule, ring)) {
            const auto carbonyl = std::find_if(ring.begin(), ring.end(), [&](std::size_t a) {
                return is_carbonyl_carbon(molecule, a);
            });
            found.push_back(occurrence({{*carbonyl}}));
        }
    }
    for (std::size_t o = 0; o < molecule.atoms().size(); ++o) {
        if (!is_element(molecule, o, Element::O)) {
            continue;
        }
        const auto carbon = hydroxyl_carbon(molecule, o);
        if (!carbon.has_value() || !aromaticity.atoms[*carbon]) {
            continue;
        }
        const bool in_pyridine =
            std::any_of(aromaticity.rings.begin(), aromaticity.rings.end(), [&](const Ring& ring) {
                return ring_is(molecule, ring, 6, Element::N) &&
                       std::find(ring.begin(), ring.end(), *carbon) != ring.end();
            });
        if (in_pyridine) {
            found.push_back(occurrence({{*carbon}}));
        }
    }
    return found;
}

bool amine_nitrogen(const Molecule& molecule, const Aromaticity& aromaticity, std::size_t n) {
    if (!is_element(molecule, n, Element::N) || aromaticity.atoms[n] ||
        !has_only_single_bonds(molecule, n)) {
        return false;
    }
    const auto heavy = heavy_neighbors(molecule, n);
    return std::all_of(heavy.begin(), heavy.end(), [&](std::size_t c) {
        return is_element(molecule, c, Element::C) && !is_carbonyl_carbon(molecule, c) &&
               !has_double_bond_to(molecule, c, Element::S);
    });
}

// Sulfonamide S atoms; the hallmark is not on carbon, so no key atoms.
Occurrences find_sulfonamides(const Molecule& molecule) {
    Occurrences found;
    for (std::size_t s = 0; s < molecule.atoms().size(); ++s) {
        if (!is_element(molecule, s, Element::S)) {
            continue;
        }
        int oxo = 0;
        bool nitrogen = false;
        for (const auto bond : molecule.bonds_of(s)) {
            const auto other = molecule.neighbor(bond, s);
            oxo += order_of(molecule, bond) == BondOrder::Double &&
                           is_element(molecule, other, Element::O)
                       ? 1
                       : 0;
            nitrogen = nitrogen || (order_of(molecule, bond) == BondOrder::Single &&
                                    is_element(molecule, other, Element::N));
        }
        if (oxo == 2 && nitrogen) {
            found.push_back(occurrence({}));
        }
    }
    return found;
}

// Bonds between `a` and `b` atoms of `order`, outside aromatic rings, passing `accept`,
// as (the `a` atom, the `b` atom).
template <typename Accept>
std::vector<std::pair<std::size_t, std::size_t>> find_bonds(const Molecule& molecule,
                                                            const Aromaticity& aromaticity,
                                                            BondOrder order, Element a, Element b,
                                                            Accept accept) {
    std::vector<std::pair<std::size_t, std::size_t>> found;
    for (std::size_t i = 0; i < molecule.bonds().size(); ++i) {
        const auto& bond = molecule.bonds()[i];
        if (bond.order != order || aromaticity.bonds[i]) {
            continue;
        }
        const auto ea = molecule.atoms()[bond.first].element;
        const auto eb = molecule.atoms()[bond.second].element;
        if (ea == a && eb == b && accept(bond.first, bond.second)) {
            found.emplace_back(bond.first, bond.second);
        } else if (ea == b && eb == a && accept(bond.second, bond.first)) {
            found.emplace_back(bond.second, bond.first);
        }
    }
    return found;
}

// For a C=N nitrogen: whether it carries a single-bonded O (oxime) or N (hydrazone).
bool nitrogen_has_single(const Molecule& molecule, std::size_t n, Element element,
                         bool with_hydrogen) {
    const auto bonds = molecule.bonds_of(n);
    return std::any_of(bonds.begin(), bonds.end(), [&](std::size_t bond) {
        const auto other = molecule.neighbor(bond, n);
        return order_of(molecule, bond) == BondOrder::Single &&
               is_element(molecule, other, element) &&
               (!with_hydrogen || molecule.hydrogen_count(other) > 0);
    });
}

std::vector<std::pair<std::size_t, std::size_t>> nitrogen_bond_group_bonds(
    const Molecule& molecule, const Aromaticity& aromaticity, Group group) {
    const auto always = [](std::size_t, std::size_t) { return true; };
    switch (group) {
        case Group::Hydrazine:
            return find_bonds(molecule, aromaticity, BondOrder::Single, Element::N, Element::N,
                              [&](std::size_t a, std::size_t b) {
                                  return !aromaticity.atoms[a] && !aromaticity.atoms[b];
                              });
        case Group::Hydroxylamine:
            return find_bonds(molecule, aromaticity, BondOrder::Single, Element::N, Element::O,
                              [&](std::size_t n, std::size_t o) {
                                  // An N-oxide's N+-O- is not a hydroxylamine (user
                                  // decision 2026-11-01).
                                  const bool n_oxide = molecule.atoms()[n].charge == 1 &&
                                                       molecule.atoms()[o].charge == -1;
                                  return has_only_single_bonds(molecule, n) && !n_oxide &&
                                         !aromaticity.atoms[n] && !aromaticity.atoms[o];
                              });
        case Group::Imine:
            return find_bonds(molecule, aromaticity, BondOrder::Double, Element::C, Element::N,
                              [&](std::size_t, std::size_t n) {
                                  return molecule.atoms()[n].charge == 0 &&
                                         !nitrogen_has_single(molecule, n, Element::O, false) &&
                                         !nitrogen_has_single(molecule, n, Element::N, false);
                              });
        case Group::Oxime:
            return find_bonds(molecule, aromaticity, BondOrder::Double, Element::C, Element::N,
                              [&](std::size_t, std::size_t n) {
                                  return molecule.atoms()[n].charge == 0 &&
                                         nitrogen_has_single(molecule, n, Element::O, true);
                              });
        case Group::Nitrile:  // not an isocyanide, [C-]#[N+]
            return find_bonds(molecule, aromaticity, BondOrder::Triple, Element::C, Element::N,
                              [&](std::size_t c, std::size_t n) {
                                  return molecule.atoms()[c].charge == 0 &&
                                         molecule.atoms()[n].charge == 0;
                              });
        case Group::Alkene:
            return find_bonds(molecule, aromaticity, BondOrder::Double, Element::C, Element::C,
                              always);
        default:
            return {};
    }
}

// The bond groups: key atom the C of C=N and C#N, both C of C=C, none for N-N and N-O.
Occurrences find_nitrogen_bond_group(const Molecule& molecule, const Aromaticity& aromaticity,
                                     Group group) {
    Occurrences found;
    for (const auto& [a, b] : nitrogen_bond_group_bonds(molecule, aromaticity, group)) {
        if (group == Group::Hydrazine || group == Group::Hydroxylamine) {
            found.push_back(occurrence({}));
        } else if (group == Group::Alkene) {
            found.push_back(occurrence({{a, b}}));
        } else {
            found.push_back(occurrence({{a}}));  // the carbon of C=N or C#N
        }
    }
    return found;
}

// Aromatic rings of `size` with `hetero` (C for all-carbon); key atoms the ring carbons.
// Methoxy (the chemist's definition, 2026-11-22): a neutral CH3 whose one heavy neighbour is
// a neutral O without H, single-bonded to it and to exactly one other carbon (aliphatic,
// aryl or carbonyl). One occurrence per CH3; its key atom is that CH3.
Occurrences find_methoxy(const Molecule& molecule) {
    const auto& atoms = molecule.atoms();
    const auto single_to = [&](std::size_t from, std::size_t to) {
        const auto bond = find_bond(molecule, from, to);
        return bond.has_value() && order_of(molecule, *bond) == BondOrder::Single;
    };
    Occurrences found;
    for (std::size_t c = 0; c < atoms.size(); ++c) {
        if (!is_element(molecule, c, Element::C) || atoms[c].charge != 0 ||
            molecule.hydrogen_count(c) != 3) {
            continue;
        }
        const auto oxygens = heavy_neighbors(molecule, c);
        if (oxygens.size() != 1 || !is_element(molecule, oxygens[0], Element::O)) {
            continue;
        }
        const auto o = oxygens[0];
        if (atoms[o].charge != 0 || molecule.hydrogen_count(o) != 0 || !single_to(c, o)) {
            continue;
        }
        const auto others = heavy_neighbors(molecule, o, c);
        if (others.size() == 1 && is_element(molecule, others[0], Element::C) &&
            single_to(o, others[0])) {
            found.push_back(occurrence({{c}}));
        }
    }
    return found;
}

Occurrences find_rings(const Molecule& molecule, const Aromaticity& aromaticity, std::size_t size,
                       Element hetero) {
    Occurrences found;
    for (const auto& ring : aromaticity.rings) {
        if (ring_is(molecule, ring, size, hetero)) {
            std::vector<std::size_t> carbons;
            std::copy_if(ring.begin(), ring.end(), std::back_inserter(carbons),
                         [&](std::size_t a) { return is_element(molecule, a, Element::C); });
            found.push_back(occurrence({carbons}));
        }
    }
    return found;
}

// ---- Sphere codes ----------------------------------------------------------------------

// A 64-bit mixing step (the finalizer of the splitmix64 generator): spreads every input bit
// over the whole result, with unsigned arithmetic that is identical on every platform.
std::uint64_t mix(std::uint64_t x) noexcept {
    x ^= x >> 30U;
    x *= 0xbf58476d1ce4e5b9ULL;
    x ^= x >> 27U;
    x *= 0x94d049bb133111ebULL;
    x ^= x >> 31U;
    return x;
}

// Folds `value` into the running hash `seed`; the order of values matters.
std::uint64_t combine(std::uint64_t seed, std::uint64_t value) noexcept {
    return mix(seed ^ (value + 0x9e3779b97f4a7c15ULL + (seed << 6U) + (seed >> 2U)));
}

std::uint64_t as_code(int value) noexcept {
    return static_cast<std::uint64_t>(static_cast<std::int64_t>(value));
}

// Bonds from `from` to `to` on the shortest path that avoids bond `skip`, or 0 if `to`
// cannot be reached that way.
std::size_t path_avoiding(const Molecule& molecule, std::size_t from, std::size_t to,
                          std::size_t skip, std::vector<std::size_t>& distance,
                          std::vector<std::size_t>& queue) {
    constexpr auto kUnseen = std::numeric_limits<std::size_t>::max();
    distance.assign(molecule.atoms().size(), kUnseen);
    queue.clear();
    distance[from] = 0;
    queue.push_back(from);
    for (std::size_t head = 0; head < queue.size(); ++head) {
        const auto atom = queue[head];
        for (const auto bond : molecule.bonds_of(atom)) {
            const auto next = molecule.neighbor(bond, atom);
            if (bond == skip || distance[next] != kUnseen) {
                continue;
            }
            distance[next] = distance[atom] + 1;
            if (next == to) {
                return distance[next];
            }
            queue.push_back(next);
        }
    }
    return 0;
}

// The size of the smallest ring through each atom (0 if none): the smallest over its ring
// bonds of the shortest way round through that bond, found once per bond (one search from
// either end gives the same length). `in_ring` is ring_bonds(molecule).
std::vector<int> smallest_rings(const Molecule& molecule, const std::vector<bool>& in_ring) {
    std::vector<int> sizes(molecule.atoms().size(), 0);
    std::vector<std::size_t> distance;
    std::vector<std::size_t> queue;
    const auto bonds = molecule.bonds();
    for (std::size_t bond = 0; bond < bonds.size(); ++bond) {
        if (!in_ring[bond]) {
            continue;
        }
        const auto first = bonds[bond].first;
        const auto second = bonds[bond].second;
        const auto back = path_avoiding(molecule, first, second, bond, distance, queue);
        if (back == 0) {
            continue;
        }
        const int size = static_cast<int>(back) + 1;
        for (const auto end : {first, second}) {
            if (sizes[end] == 0 || size < sizes[end]) {
                sizes[end] = size;
            }
        }
    }
    return sizes;
}

}  // namespace

int exchangeable_hydrogens(const Molecule& molecule) noexcept {
    int total = 0;
    for (std::size_t atom = 0; atom < molecule.atoms().size(); ++atom) {
        switch (molecule.atoms()[atom].element) {
            case Element::O:
            case Element::N:
            case Element::S:
            case Element::Se:
                total += molecule.hydrogen_count(atom);
                break;
            default:
                break;
        }
    }
    return total;
}

std::string_view to_string(Hybridization hybridization) noexcept {
    switch (hybridization) {
        case Hybridization::Sp:
            return "sp";
        case Hybridization::Sp2:
            return "sp2";
        case Hybridization::Sp3:
            return "sp3";
    }
    return "";
}

std::optional<Hybridization> carbon_hybridization(const Molecule& molecule,
                                                  std::size_t atom) noexcept {
    const auto& carbon = molecule.atoms()[atom];
    if (carbon.element != Element::C || carbon.charge != 0) {
        return std::nullopt;
    }
    int doubles = 0;
    for (const auto bond : molecule.bonds_of(atom)) {
        const auto order = order_of(molecule, bond);
        if (order == BondOrder::Triple) {
            return Hybridization::Sp;
        }
        if (order == BondOrder::Double) {
            ++doubles;
        }
    }
    if (doubles >= 2) {
        return Hybridization::Sp;
    }
    return doubles == 1 ? Hybridization::Sp2 : Hybridization::Sp3;
}

std::optional<nmr1d::CarbonType> carbon_type(const Molecule& molecule, std::size_t atom) noexcept {
    if (molecule.atoms()[atom].element != Element::C) {
        return std::nullopt;
    }
    switch (molecule.hydrogen_count(atom)) {
        case 0:
            return nmr1d::CarbonType::C;
        case 1:
            return nmr1d::CarbonType::CH;
        case 2:
            return nmr1d::CarbonType::CH2;
        case 3:
            return nmr1d::CarbonType::CH3;
        default:
            return std::nullopt;
    }
}

std::vector<std::vector<std::size_t>> aromatic_rings(const Molecule& molecule) {
    auto rings = perceive_aromaticity(molecule).rings;
    for (auto& ring : rings) {
        std::sort(ring.begin(), ring.end());
    }
    std::sort(rings.begin(), rings.end());
    return rings;
}

std::vector<std::size_t> symmetry_classes(const Molecule& molecule) {
    const auto aromaticity = perceive_aromaticity(molecule);
    const auto delocalized = delocalized_bonds(molecule);
    RefineWork work;
    return first_appearance(refine(neighbourhood(molecule, aromaticity, delocalized),
                                   initial_labels(molecule, delocalized), work));
}

struct Perception::Parts {
    std::size_t atoms = 0;
    std::size_t bonds = 0;
    Aromaticity aromaticity;
    std::set<std::size_t> delocalized;
    Neighbourhood links;

    static Parts of(const Molecule& molecule) {
        Parts parts;
        parts.atoms = molecule.atoms().size();
        parts.bonds = molecule.bonds().size();
        parts.aromaticity = perceive_aromaticity(molecule);
        parts.delocalized = delocalized_bonds(molecule);
        parts.links = neighbourhood(molecule, parts.aromaticity, parts.delocalized);
        return parts;
    }
};

Perception::Perception(const Molecule& molecule)
    : parts_(std::make_unique<const Parts>(Parts::of(molecule))) {}
Perception::Perception(Perception&&) noexcept = default;
Perception& Perception::operator=(Perception&&) noexcept = default;
Perception::~Perception() = default;

const Perception::Parts& Perception::for_molecule(const Molecule& molecule,
                                                  std::unique_ptr<const Parts>& fresh) const {
    if (parts_ != nullptr && parts_->atoms == molecule.atoms().size() &&
        parts_->bonds == molecule.bonds().size()) {
        return *parts_;
    }
    fresh = std::make_unique<const Parts>(Parts::of(molecule));
    return *fresh;
}

NmrEquivalence nmr_equivalence(const Molecule& molecule) {
    return nmr_equivalence(molecule, Perception{molecule});
}

NmrEquivalence nmr_equivalence(const Molecule& molecule, const Perception& perception) {
    std::unique_ptr<const Perception::Parts> fresh;
    const auto& parts = perception.for_molecule(molecule, fresh);
    const auto& aromaticity = parts.aromaticity;
    const auto& delocalized = parts.delocalized;
    const auto& links = parts.links;
    const auto& in_ring = aromaticity.ring_bonds;
    RefineWork work;
    const auto topological = refine(links, initial_labels(molecule, delocalized), work);
    const auto hard = [&](const std::vector<int>& labels) {
        auto picks = ez_splits(molecule, aromaticity, labels, Strength::Always);
        auto rotation = rotation_splits(molecule, labels, Barrier::Slow);
        picks.insert(picks.end(), rotation.begin(), rotation.end());
        return picks;
    };
    const auto all = [&](const std::vector<int>& labels) {
        auto picks = hard(labels);
        auto borderline = rotation_splits(molecule, labels, Barrier::Borderline);
        picks.insert(picks.end(), borderline.begin(), borderline.end());
        auto weak_ez = ez_splits(molecule, aromaticity, labels, Strength::Range);
        picks.insert(picks.end(), weak_ez.begin(), weak_ez.end());
        auto stereo = stereo_splits(molecule, labels, topological);
        picks.insert(picks.end(), stereo.begin(), stereo.end());
        auto gem = gem_and_allene_splits(molecule, labels, in_ring);
        picks.insert(picks.end(), gem.begin(), gem.end());
        return picks;
    };
    const auto fewest = split_until_stable(molecule, links, topological, hard, work);
    const auto most = split_until_stable(molecule, links, fewest, all, work);
    return NmrEquivalence{.fewest = first_appearance(fewest), .most = first_appearance(most)};
}

int carbon_environments(const Molecule& molecule, const std::vector<std::size_t>& classes) {
    std::vector<std::size_t> carbon_classes;
    for (std::size_t i = 0; i < molecule.atoms().size(); ++i) {
        if (molecule.atoms()[i].element == Element::C) {
            carbon_classes.push_back(classes[i]);
        }
    }
    std::sort(carbon_classes.begin(), carbon_classes.end());
    return static_cast<int>(std::distance(
        carbon_classes.begin(), std::unique(carbon_classes.begin(), carbon_classes.end())));
}

SphereCodes::SphereCodes(std::size_t atoms, int max_radius)
    : max_radius_(std::max(max_radius, 0)),
      codes_(atoms * static_cast<std::size_t>(max_radius_ + 1), 0) {}

std::size_t SphereCodes::atoms() const noexcept {
    return codes_.size() / static_cast<std::size_t>(max_radius_ + 1);
}

std::uint64_t SphereCodes::code(std::size_t atom, int radius) const noexcept {
    return codes_[(atom * static_cast<std::size_t>(max_radius_ + 1)) +
                  static_cast<std::size_t>(radius)];
}

void SphereCodes::set(std::size_t atom, int radius, std::uint64_t code) noexcept {
    codes_[(atom * static_cast<std::size_t>(max_radius_ + 1)) + static_cast<std::size_t>(radius)] =
        code;
}

SphereCodes sphere_codes(const Molecule& molecule, int max_radius) {
    if (molecule.atoms().empty()) {
        return {0, max_radius};
    }
    return sphere_codes(molecule, Perception{molecule}, max_radius);
}

SphereCodes sphere_codes(const Molecule& molecule, const Perception& perception, int max_radius) {
    const std::size_t n = molecule.atoms().size();
    SphereCodes codes(n, max_radius);
    if (n == 0) {
        return codes;
    }
    std::unique_ptr<const Perception::Parts> fresh;
    const auto& parts = perception.for_molecule(molecule, fresh);
    const auto& aromaticity = parts.aromaticity;
    const auto& delocalized = parts.delocalized;
    const auto& links = parts.links;
    const auto charges = charge_invariants(molecule, delocalized);
    const auto rings = smallest_rings(molecule, aromaticity.ring_bonds);
    for (std::size_t i = 0; i < n; ++i) {
        const auto& atom = molecule.atoms()[i];
        std::uint64_t code = combine(0, as_code(static_cast<int>(atom.element)));
        code = combine(code, as_code(atom.isotope));
        code = combine(code, as_code(charges[i]));
        code = combine(code, as_code(molecule.hydrogen_count(i)));
        code = combine(code, static_cast<std::uint64_t>(links.of(i).size()));
        code = combine(code, as_code(rings[i]));
        codes.set(i, 0, code);
    }
    // Radius r + 1 from radius r, one layer at a time: `previous` holds every atom's radius-r
    // code, `around` one atom's (bond kind, neighbour code) pairs, sorted by insertion (few
    // neighbours; equal pairs are interchangeable, so the order is std::sort's).
    std::vector<std::uint64_t> previous(n);
    std::vector<std::uint64_t> current(n);
    for (std::size_t i = 0; i < n; ++i) {
        previous[i] = codes.code(i, 0);
    }
    std::vector<std::pair<int, std::uint64_t>> around;
    for (int radius = 1; radius <= codes.max_radius(); ++radius) {
        for (std::size_t i = 0; i < n; ++i) {
            around.clear();
            for (const auto& link : links.of(i)) {
                const std::pair<int, std::uint64_t> next{link.code, previous[link.atom]};
                around.push_back(next);
                auto at = around.end() - 1;
                for (; at != around.begin() && next < *(at - 1); --at) {
                    *at = *(at - 1);
                }
                *at = next;
            }
            std::uint64_t code = combine(0, previous[i]);
            for (const auto& [kind, neighbour] : around) {
                code = combine(code, as_code(kind));
                code = combine(code, neighbour);
            }
            current[i] = code;
            codes.set(i, radius, code);
        }
        previous.swap(current);
    }
    return codes;
}

std::string_view to_string(Group group) noexcept {
    switch (group) {
        case Group::CarboxylicAcid:
            return "carboxylic acid";
        case Group::Aldehyde:
            return "aldehyde";
        case Group::Ketone:
            return "ketone";
        case Group::CarboxylicEster:
            return "carboxylic ester";
        case Group::CarbonateEster:
            return "carbonate ester";
        case Group::CarboxylicAnhydride:
            return "carboxylic anhydride";
        case Group::Carboxamide:
            return "carboxamide";
        case Group::CarbamateEster:
            return "carbamate ester";
        case Group::Urea:
            return "urea";
        case Group::Alcohol:
            return "alcohol";
        case Group::Enol:
            return "enol";
        case Group::Phenol:
            return "phenol";
        case Group::Pyridone:
            return "pyridone";
        case Group::Ether:
            return "ether";
        case Group::Amine:
            return "amine";
        case Group::Sulfonamide:
            return "sulfonamide";
        case Group::Hydrazine:
            return "hydrazine";
        case Group::Hydroxylamine:
            return "hydroxylamine";
        case Group::Imine:
            return "imine";
        case Group::Oxime:
            return "oxime";
        case Group::Nitrile:
            return "nitrile";
        case Group::Alkene:
            return "alkene";
        case Group::BenzeneRing:
            return "benzene ring";
        case Group::PyridineRing:
            return "pyridine ring";
        case Group::FuranRing:
            return "furan ring";
        case Group::PyrroleRing:
            return "pyrrole ring";
        case Group::ThiopheneRing:
            return "thiophene ring";
        case Group::Methoxy:
            return "methoxy";
    }
    return "?";
}

std::span<const std::string_view> hallmarks(Group group) noexcept {
    static constexpr std::array<std::string_view, 1> kCarbonyl{"C=O carbon"};
    static constexpr std::array<std::string_view, 2> kEster{"C=O carbon", "O-C carbon"};
    static constexpr std::array<std::string_view, 1> kHydroxyl{"C-OH carbon"};
    static constexpr std::array<std::string_view, 1> kPyridone{"C=O or C-OH carbon"};
    static constexpr std::array<std::string_view, 1> kEther{"O-C carbon"};
    static constexpr std::array<std::string_view, 1> kAmine{"N-C carbon"};
    static constexpr std::array<std::string_view, 1> kImine{"C=N carbon"};
    static constexpr std::array<std::string_view, 1> kNitrile{"C#N carbon"};
    static constexpr std::array<std::string_view, 1> kAlkene{"C=C carbon"};
    static constexpr std::array<std::string_view, 1> kRing{"ring carbons"};
    static constexpr std::array<std::string_view, 1> kMethoxy{"O-CH3 carbon"};
    switch (group) {
        case Group::CarboxylicAcid:
        case Group::Aldehyde:
        case Group::Ketone:
        case Group::CarbonateEster:
        case Group::CarboxylicAnhydride:
        case Group::Carboxamide:
        case Group::CarbamateEster:
        case Group::Urea:
            return kCarbonyl;
        case Group::CarboxylicEster:
            return kEster;
        case Group::Alcohol:
        case Group::Enol:
        case Group::Phenol:
            return kHydroxyl;
        case Group::Pyridone:
            return kPyridone;
        case Group::Ether:
            return kEther;
        case Group::Amine:
            return kAmine;
        case Group::Imine:
        case Group::Oxime:
            return kImine;
        case Group::Nitrile:
            return kNitrile;
        case Group::Alkene:
            return kAlkene;
        case Group::BenzeneRing:
        case Group::PyridineRing:
        case Group::FuranRing:
        case Group::PyrroleRing:
        case Group::ThiopheneRing:
            return kRing;
        case Group::Methoxy:
            return kMethoxy;
        case Group::Sulfonamide:
        case Group::Hydrazine:
        case Group::Hydroxylamine:
            return {};
    }
    return {};
}

std::vector<GroupOccurrence> find_group(const Molecule& molecule, Group group) {
    const auto aromaticity = perceive_aromaticity(molecule);
    switch (group) {
        case Group::CarboxylicAcid:
        case Group::Aldehyde:
        case Group::Ketone:
        case Group::CarboxylicEster:
        case Group::CarbonateEster:
        case Group::CarboxylicAnhydride:
        case Group::Carboxamide:
        case Group::CarbamateEster:
        case Group::Urea:
            return find_carbonyl_group(molecule, group);
        case Group::Alcohol:
        case Group::Enol:
        case Group::Phenol:
        case Group::Ether:
            return find_oxygen_group(molecule, aromaticity, group);
        case Group::Pyridone:
            return find_pyridones(molecule, aromaticity);
        case Group::Amine: {
            Occurrences found;
            for (std::size_t a = 0; a < molecule.atoms().size(); ++a) {
                if (amine_nitrogen(molecule, aromaticity, a)) {
                    found.push_back(occurrence({heavy_neighbors(molecule, a)}));
                }
            }
            return found;
        }
        case Group::Sulfonamide:
            return find_sulfonamides(molecule);
        case Group::Hydrazine:
        case Group::Hydroxylamine:
        case Group::Imine:
        case Group::Oxime:
        case Group::Nitrile:
        case Group::Alkene:
            return find_nitrogen_bond_group(molecule, aromaticity, group);
        case Group::BenzeneRing:
            return find_rings(molecule, aromaticity, 6, Element::C);
        case Group::PyridineRing:
            return find_rings(molecule, aromaticity, 6, Element::N);
        case Group::FuranRing:
            return find_rings(molecule, aromaticity, 5, Element::O);
        case Group::PyrroleRing:
            return find_rings(molecule, aromaticity, 5, Element::N);
        case Group::ThiopheneRing:
            return find_rings(molecule, aromaticity, 5, Element::S);
        case Group::Methoxy:
            return find_methoxy(molecule);
    }
    return {};
}

int count_group(const Molecule& molecule, Group group) {
    return static_cast<int>(find_group(molecule, group).size());
}

core::Result<std::vector<int>> bond_distances(const Molecule& molecule, std::size_t from) {
    const auto count = molecule.atoms().size();
    if (from >= count) {
        return core::Error{
            .code = core::ErrorCode::InvalidArgument,
            .message = "bond distances: atom " + std::to_string(from) +
                       " is not one of the molecule's " + std::to_string(count) + " atoms",
        };
    }
    std::vector<int> distances(count, -1);
    std::vector<std::size_t> queue{from};
    distances[from] = 0;
    for (std::size_t next = 0; next < queue.size(); ++next) {
        const auto atom = queue[next];
        for (const auto bond : molecule.bonds_of(atom)) {
            const auto neighbor = molecule.neighbor(bond, atom);
            if (distances[neighbor] < 0) {
                distances[neighbor] = distances[atom] + 1;
                queue.push_back(neighbor);
            }
        }
    }
    return distances;
}

}  // namespace arise::chem
