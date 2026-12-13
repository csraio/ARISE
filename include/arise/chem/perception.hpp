#pragma once

#include "arise/chem/molecule.hpp"
#include "arise/nmr1d/dept.hpp"

#include <array>
#include <cstddef>
#include <cstdint>
#include <memory>
#include <optional>
#include <span>
#include <string_view>
#include <vector>

namespace arise::chem {

/// The DEPT type of carbon atom `atom` (C, CH, CH2, CH3, by attached hydrogens);
/// empty for non-carbon atoms and for a carbon with four hydrogens (methane).
[[nodiscard]] std::optional<nmr1d::CarbonType> carbon_type(const Molecule& molecule,
                                                           std::size_t atom) noexcept;

/// Hybridization of a carbon atom; the value is the number of p orbitals mixed in (sp = 1).
enum class Hybridization : std::uint8_t { Sp = 1, Sp2 = 2, Sp3 = 3 };

/// "sp", "sp2", "sp3".
[[nodiscard]] std::string_view to_string(Hybridization hybridization) noexcept;

/// The hybridization of carbon atom `atom`, counted from its bonds in the Kekulé structure
/// (the chemist's rule, 2026-11-21): a triple bond or two double bonds give sp, one double
/// bond gives sp2, single bonds only give sp3. Empty for non-carbon atoms and for charged
/// carbons, the only carbons where the count disagrees with RDKit's hybridization
/// (Reference.CarbonHybridizationsMatchRdkit); an unassigned carbon may count as any type.
[[nodiscard]] std::optional<Hybridization> carbon_hybridization(const Molecule& molecule,
                                                                std::size_t atom) noexcept;

/// Hydrogens on O, N, S and Se (Molecule::hydrogen_count of each): what ARISE counts as
/// exchangeable, by the chemist's definition (2026-11-07); H on any other atom is not
/// counted. The count a chemist confirms (from a D2O shake, or from 1H peaks without an
/// HSQC partner, hsqc::suggest_exchangeable_count) is compared with it.
[[nodiscard]] int exchangeable_hydrogens(const Molecule& molecule) noexcept;

/// Aromatic rings, read from Kekulé SMILES:
/// - six-membered rings of C/N where every ring atom has one double bond (benzene,
///   pyridine);
/// - five-membered rings of four C plus one lone-pair donor (furan, thiophene, pyrrole):
///   O or S with only its two ring bonds, or N with only single bonds; the four carbons
///   each have one double bond (Hückel 6 pi).
/// A ring atom's double bond may lie in an already aromatic fused ring (naphthalene,
/// indole). Each ring lists its atoms in ascending order; rings are sorted, so the result
/// does not depend on how the SMILES was written.
[[nodiscard]] std::vector<std::vector<std::size_t>> aromatic_rings(const Molecule& molecule);

/// Topological equivalence class of every atom: equal numbers mean equivalent atoms
/// (for carbons, the same expected 13C environment). Classes are numbered from 0 in
/// order of first appearance. Computed by iterative refinement of atom invariants
/// (element, isotope, charge, total hydrogens, heavy neighbours) with bonds of aromatic
/// rings treated as equivalent, so Kekulé benzene stays symmetric. Explicit [H] atoms count
/// only toward their neighbour's hydrogens, so isotope labels on H (D) are not
/// distinguished. Refinement finds true equivalence
/// in ordinary organic molecules; in rare highly regular graphs it can merge atoms that
/// are not equivalent.
[[nodiscard]] std::vector<std::size_t> symmetry_classes(const Molecule& molecule);

/// Which atoms ARISE expects to give one NMR signal: topological symmetry
/// (symmetry_classes) split further by the chemist's rules (2026-10-31, revised 2026-11-08).
/// Because ARISE must never make an "expert" call that could rule out the true structure,
/// a split the chemist is unsure of goes only into `most`, giving a range between two
/// partitions. The `fewest` rules are checked against nmrshiftdb2's assigned spectra
/// (Reference.AlwaysSplitCarbonsAreSeparatePeaksWhereNmrshiftdb2ListsBoth); the `most`
/// partition must never merge carbons nmrshiftdb2 lists at different shifts
/// (Reference.EquivalentCarbonsNeverHaveDifferentExperimentalShifts).
/// Classes are numbered from 0 in order of first appearance, as in symmetry_classes.
struct NmrEquivalence {
    /// The fewest signals: splits the rules always apply.
    /// - E/Z: two identical groups on one end of a non-aromatic C=C or C=N whose other end
    ///   carries two different groups (a nitrogen lone pair counts as a group), e.g. the
    ///   =C(CH3)2 methyls of linalool, the alpha-CH2 groups of an oxime; except the cases
    ///   listed under `most`, and no split across a C=N whose N is charged or carries a
    ///   second double bond (diazo C=N+=N-);
    /// - the two identical N-groups of an amide or thioamide (DMF);
    /// - the two identical groups on the amino N of a nitrosamine (N-nitrosodimethylamine),
    ///   neutral N-N=O or charge-separated [N+]=N-[O-] (2026-11-11):
    ///   rotamers about the N-N bond measured by 13C NMR (Haky, Saavedra, Hilton, Org. Magn.
    ///   Reson. 1983, 21, 79-82, doi:10.1002/omr.1270210202; Looney, Phillips, Reilly,
    ///   J. Am. Chem. Soc. 1957, 79, 6136-6142, doi:10.1021/ja01580a009); added 2026-11-09.
    std::vector<std::size_t> fewest;
    /// The most signals: additionally, splits the rules leave open.
    /// - identical N-groups of carbamates, ureas and enaminones;
    /// - E/Z across an amidine/guanidine C=N, or across a C=C with an amino N on either end
    ///   (enamines, enaminones, ketene aminals);
    /// - identical groups on an amide-type N that each carry a double bond (N-acyl azoles);
    /// - two identical exocyclic groups on an sp3 ring atom (1,1-dimethylcyclohexane's
    ///   methyls), and two identical groups on a terminal C of an allene whose far terminal
    ///   carries two different groups (both added 2026-11-09);
    /// - when any stereocentre exists (sp3 C with four different groups, sulfoxide S(=O) or
    ///   sulfilimine S(=N) with two different groups, P with three different groups, or an
    ///   allene whose two terminals each carry two different groups; the last two added
    ///   2026-11-11) or at least two prochiral centres:
    ///   diastereotopic pairs (an sp3 C or Si, or a quaternary N+, carrying two identical
    ///   groups and two other different ones, e.g. valine's isopropyl; a P, S, Se or I
    ///   centre with one identical pair among three or more groups, e.g. ArI(OAc)2), and
    ///   every stereocentre on its own (relative configuration is not known, so a symmetry
    ///   that depends on it is not assumed). Over-splitting only widens the range.
    std::vector<std::size_t> most;
};

[[nodiscard]] NmrEquivalence nmr_equivalence(const Molecule& molecule);

class SphereCodes;

/// The ring, aromaticity and resonance work that nmr_equivalence and sphere_codes both start
/// from, done once for callers that need both (13C scoring after the carbon fit; ADR 0004's
/// 0.3 s budget). It belongs to the molecule it was made from: pass that molecule with it.
/// One made from a molecule with another number of atoms or bonds is ignored and the work
/// is done afresh, so the results never depend on whether a Perception was shared.
class Perception {
public:
    explicit Perception(const Molecule& molecule);
    Perception(Perception&&) noexcept;
    Perception& operator=(Perception&&) noexcept;
    Perception(const Perception&) = delete;
    Perception& operator=(const Perception&) = delete;
    ~Perception();

private:
    struct Parts;  // defined in perception.cpp
    friend NmrEquivalence nmr_equivalence(const Molecule& molecule, const Perception& perception);
    friend SphereCodes sphere_codes(const Molecule& molecule, const Perception& perception,
                                    int max_radius);

    // The parts for `molecule`: these, or freshly worked out ones (kept in `fresh`) when this
    // perception was made from a molecule of another size.
    [[nodiscard]] const Parts& for_molecule(const Molecule& molecule,
                                            std::unique_ptr<const Parts>& fresh) const;

    std::unique_ptr<const Parts> parts_;  // null only after a move
};

/// nmr_equivalence with the molecule's perception already done.
[[nodiscard]] NmrEquivalence nmr_equivalence(const Molecule& molecule,
                                             const Perception& perception);

/// Number of distinct classes among the carbon atoms of `classes` (one entry per atom).
[[nodiscard]] int carbon_environments(const Molecule& molecule,
                                      const std::vector<std::size_t>& classes);

/// One code per atom and radius describing the atom's surroundings out to that many bonds
/// (the engine-2 plan's HOSE-style "spheres", 2026-12-06): equal codes mean equal
/// surroundings as far as the code sees, in any molecule, however the SMILES was written.
/// - Radius 0 codes the atom alone: element, isotope, charge (one shared value for atoms
///   that share a charge by resonance, as in symmetry_classes), total hydrogens, heavy
///   neighbours, and the size of the smallest ring through the atom (0 if none).
/// - Radius r + 1 codes the atom's radius-r code with the sorted radius-r codes of its heavy
///   neighbours, each paired with its bond kind: the bond order, with bonds of aromatic
///   rings (aromatic_rings) as one kind and bonds to resonance-shared terminal atoms as
///   another, so the Kekulé form chosen does not matter.
/// Codes are 64-bit hashes computed the same way on every platform; two different
/// surroundings sharing a code is possible but very unlikely. Explicit [H] atoms count only
/// toward their neighbour's hydrogens; their own codes are computed like any atom's.
class SphereCodes {
public:
    SphereCodes() = default;
    SphereCodes(std::size_t atoms, int max_radius);

    /// The largest radius coded.
    [[nodiscard]] int max_radius() const noexcept { return max_radius_; }
    /// The number of atoms coded.
    [[nodiscard]] std::size_t atoms() const noexcept;
    /// The code of `atom` at `radius` (0 <= radius <= max_radius()).
    [[nodiscard]] std::uint64_t code(std::size_t atom, int radius) const noexcept;
    void set(std::size_t atom, int radius, std::uint64_t code) noexcept;

private:
    int max_radius_ = 0;
    std::vector<std::uint64_t> codes_;  // atom-major: atom * (max_radius_ + 1) + radius
};

/// The sphere codes of every atom of `molecule`, radius 0 to `max_radius` (a negative
/// radius counts as 0).
[[nodiscard]] SphereCodes sphere_codes(const Molecule& molecule, int max_radius);

/// sphere_codes with the molecule's perception already done.
[[nodiscard]] SphereCodes sphere_codes(const Molecule& molecule, const Perception& perception,
                                       int max_radius);

/// Functional groups a chemist can confirm or rule out: fine-grained motifs that NMR can
/// tell apart, as signed off in docs/chem_group_definitions.md (each maps to a ChEBI
/// class). Counts are per carbonyl carbon, per OH, per N, per bond or per ring.
enum class Group : std::uint8_t {
    CarboxylicAcid,       // C(=O)OH, acyl side C or H
    Aldehyde,             // C(=O)H, carbonyl C with no single bond to O, N or S
    Ketone,               // C(=O) single-bonded to exactly two carbons
    CarboxylicEster,      // C(=O)-O-C, acyl side C or H; lactones, formates
    CarbonateEster,       // C-O-C(=O)-O-C
    CarboxylicAnhydride,  // C(=O)-O-C(=O), counted per bridging O
    Carboxamide,          // C(=O)-N, acyl side C or H; lactams, formamides
    CarbamateEster,       // C-O-C(=O)-N, or C=N-O-C(=O)-N (O-carbamoyl oximes)
    Urea,                 // N-C(=O)-N
    Alcohol,              // OH on an sp3 carbon
    Enol,                 // OH on a non-aromatic C=C carbon
    Phenol,               // OH on a carbon of an all-carbon aromatic ring
    Pyridone,             // 2-/4-pyridone ring, or OH on a pyridine carbon
    Ether,                // C-O-C, neither carbon a carbonyl C, O not in an aromatic ring
    Amine,                // N with single bonds to C/H only, not to C=O/C=S, not aromatic
    Sulfonamide,          // S(=O)2-N, counted per S
    Hydrazine,            // N-N single bond outside aromatic rings
    Hydroxylamine,        // N-O single bond, N with only single bonds
    Imine,                // C=N, N bonded to no O or N
    Oxime,                // C=N-OH
    Nitrile,              // C#N
    Alkene,               // C=C outside aromatic rings
    BenzeneRing,          // aromatic six-membered all-carbon ring
    PyridineRing,         // aromatic six-membered ring with one N
    FuranRing,            // aromatic five-membered ring with one O
    PyrroleRing,          // aromatic five-membered ring with one N
    ThiopheneRing,        // aromatic five-membered ring with one S
    Methoxy,              // CH3-O bonded to one other carbon, per OCH3 (2026-11-22)
};

/// All groups, in enum order.
inline constexpr std::array kAllGroups{
    Group::CarboxylicAcid,  Group::Aldehyde,       Group::Ketone,
    Group::CarboxylicEster, Group::CarbonateEster, Group::CarboxylicAnhydride,
    Group::Carboxamide,     Group::CarbamateEster, Group::Urea,
    Group::Alcohol,         Group::Enol,           Group::Phenol,
    Group::Pyridone,        Group::Ether,          Group::Amine,
    Group::Sulfonamide,     Group::Hydrazine,      Group::Hydroxylamine,
    Group::Imine,           Group::Oxime,          Group::Nitrile,
    Group::Alkene,          Group::BenzeneRing,    Group::PyridineRing,
    Group::FuranRing,       Group::PyrroleRing,    Group::ThiopheneRing,
    Group::Methoxy,
};

/// "carboxylic acid", "aldehyde", ...
[[nodiscard]] std::string_view to_string(Group group) noexcept;

/// The atoms carrying each NMR hallmark of `group`, as named in the "Key atom" column of
/// docs/chem_group_definitions.md: "C=O carbon"; an ester also "O-C carbon"; "C-OH
/// carbon", "ring carbons", ... Empty for groups whose hallmark is not on carbon
/// (sulfonamide, hydrazine, hydroxylamine).
[[nodiscard]] std::span<const std::string_view> hallmarks(Group group) noexcept;

/// One occurrence of a group (one unit of count_group) and, per hallmark of
/// hallmarks(group), the atoms carrying it, in ascending order (e.g. a ketone: {{the C=O
/// carbon}}; an ester: {{C=O carbon}, {O-C carbon}}; a benzene ring: {{its six carbons}}).
struct GroupOccurrence {
    std::vector<std::vector<std::size_t>> key_atoms;
};

/// Every occurrence of `group`, with its key atoms.
[[nodiscard]] std::vector<GroupOccurrence> find_group(const Molecule& molecule, Group group);

/// How many times `group` occurs in the molecule (per carbonyl carbon, per OH, per C=C,
/// per ring, ...): find_group(molecule, group).size().
[[nodiscard]] int count_group(const Molecule& molecule, Group group);

/// The number of bonds on the shortest path from atom `from` to every atom, in atom order:
/// 0 for `from` itself. Found by breadth-first search over the molecule's bonds; bond orders
/// do not matter. parse_smiles reads one connected molecule, so every atom is reached; an atom
/// no path reaches would get -1.
/// InvalidArgument if `from` is not an atom of the molecule.
[[nodiscard]] core::Result<std::vector<int>> bond_distances(const Molecule& molecule,
                                                            std::size_t from);

}  // namespace arise::chem
