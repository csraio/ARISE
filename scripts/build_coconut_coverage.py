"""Prepares and summarises the measurement of how well ARISE's 13C shift table covers
natural products (dev-time only; the chemist's plan, 2026-12-10). The method, its
reasoning and its limits are written up in docs/methods/coconut_coverage.md; this
docstring only says what each step does.

  inputs   reads COCONUT's CSV export (the zip from Zenodo, checked against Zenodo's
           MD5) and the committed nmrshiftdb2 13C extract and NMRexp labels, and writes:
             coconut.tsv   one line per distinct structure as ARISE sees it (see below):
                           identifier, Kekule SMILES, heavy atoms, rings, stereocentres,
                           where the structure already appears ("nmrshiftdb2",
                           "nmrexp" or "none"), and how many COCONUT entries collapsed into
                           it
             heldout.tsv   every odd-ID extract record whose structure no even-ID record
                           has, in the same columns ("none" as its source)
           A structure as ARISE sees it: RDKit reads COCONUT's canonical SMILES, keeps
           molecules in ARISE's scope (build_reference_sets.in_scope), and writes them
           without stereo marks as Kekule SMILES, exactly as the extract was written.
           Entries that give the same text are one structure; the first identifier is
           kept. "Already appears" compares InChI skeletons
           (build_reference_sets.inchi_skeleton), as build_nmrexp.py does.
  summary  reads arise_table_coverage's per-molecule outputs and writes summary.tsv:
           for each measured set and subset, the molecules, the carbons, the share of
           carbons at each widest matched radius, the share matched at radius 2 or less,
           and the share of molecules with at least one such carbon, each share with a
           95% bootstrap interval over molecules (Poisson weights, fixed seed).
  gaps     reads arise_table_coverage's list of missing surroundings and coconut.tsv,
           keeps the surroundings behind weak carbons (missing at radius 3 or less) and
           writes the first N as text: how many molecules and carbons lack each, and the
           example atom's surroundings out to that radius as a SMILES fragment (RDKit's
           atom environment), so a reader can see which structures they are.

Run on GitHub Actions (.github/workflows/coconut-coverage.yml), never on the chemist's
laptop, with the pinned venv from scripts/install_reference_tools.sh:
    python -I scripts/build_coconut_coverage.py inputs --coconut coconut.csv.zip \\
        --labels nmrexp_13c_labels.tsv --out work/
    python -I scripts/build_coconut_coverage.py summary --set NAME=per_molecule.tsv ... \\
        --out summary.tsv
--limit N (inputs) reads only the first N COCONUT rows, and --md5 accepts another file
(a slice), for a dry run; the measurement itself uses neither.
ARISE never imports this script.
"""

import argparse
import csv
import datetime
import hashlib
import importlib.util
import io
import sys
import zipfile
from pathlib import Path

import numpy as np
from rdkit import Chem, RDLogger, rdBase
from rdkit.Chem import rdMolDescriptors

RDLogger.DisableLog("rdApp.*")
csv.field_size_limit(1 << 30)

REPO = Path(__file__).resolve().parent.parent
EXTRACT = REPO / "tests" / "data" / "reference" / "nmrshiftdb2_13c_all.tsv"
RECORD = "https://zenodo.org/records/13897048"
COCONUT_FILE = "coconut-10-2024.csv.zip"
COCONUT_MD5 = "1d49f92a26f20eeabe449980b8c17307"  # Zenodo's checksum of that file
BOOTSTRAP = 1000
SEED = 20261210
WEAK = 2  # widest matched radius counted as weak: the chemist's "1-2 bond" match or less
RINGS = [(0, 0), (1, 1), (2, 2), (3, 3), (4, 4), (5, 5), (6, 7), (8, 10), (11, None)]
STEREO = [(0, 0), (1, 2), (3, 5), (6, 10), (11, None)]
HEAVY = [(1, 25), (26, 40), (41, 60), (61, None)]


def load_builder():
    spec = importlib.util.spec_from_file_location(
        "build_reference_sets", REPO / "scripts" / "build_reference_sets.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def md5_file(path):
    digest = hashlib.md5()
    with open(path, "rb") as handle:
        for block in iter(lambda: handle.read(1 << 22), b""):
            digest.update(block)
    return digest.hexdigest()


def sha256_file(path):
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for block in iter(lambda: handle.read(1 << 22), b""):
            digest.update(block)
    return digest.hexdigest()


def kekule(mol):
    heavy = Chem.RemoveHs(mol)
    Chem.Kekulize(heavy, clearAromaticFlags=True)
    return Chem.MolToSmiles(heavy, kekuleSmiles=True, isomericSmiles=False, canonical=True)


def describe(mol):
    """Heavy atoms, rings (RDKit's smallest set) and stereocentres (assigned or not)."""
    # FindPotentialStereo finds the possible centres without CIP labelling, which
    # FindMolChiralCenters adds and which fails on some very large COCONUT entries.
    centres = sum(1 for item in Chem.FindPotentialStereo(mol)
                  if item.type == Chem.StereoType.Atom_Tetrahedral)
    return (mol.GetNumHeavyAtoms(), rdMolDescriptors.CalcNumRings(mol), centres)


def skeleton(builder, mol):
    return builder.inchi_skeleton(Chem.MolToInchi(mol))


def table_lines(path):
    for line in Path(path).read_text().splitlines():
        if line and not line.startswith("#"):
            yield line.split("\t")


def write_inputs(coconut_zip, labels_path, limit, md5, out):
    if md5_file(coconut_zip) != md5:
        sys.exit(f"{coconut_zip}: MD5 is not {md5}")
    builder = load_builder()
    out.mkdir(parents=True, exist_ok=True)

    even, odd = {}, []
    for fields in table_lines(EXTRACT):
        mol = Chem.MolFromSmiles(fields[1])
        key = skeleton(builder, mol)
        if int(fields[0]) % 2 == 0:
            even.setdefault(key, fields[0])
        else:
            odd.append((fields[0], fields[1], mol, key))
    nmrshiftdb = set(even) | {key for *_, key in odd}
    heldout, kept = [], set()
    for record, smiles, mol, key in odd:
        if key not in even and key not in kept:  # one line per structure
            kept.add(key)
            heldout.append(f"{record}\t{smiles}\t" + "\t".join(map(str, describe(mol))) +
                           "\tnone\t1")
    nmrexp = set()
    for fields in table_lines(labels_path):
        mol = Chem.MolFromSmiles(fields[1])
        if mol is not None:
            nmrexp.add(skeleton(builder, mol))

    counts = {"rows": 0, "unreadable by RDKit": 0, "out of scope": 0, "stereo or duplicate "
              "entries collapsed": 0, "structures": 0, "in nmrshiftdb2": 0, "in nmrexp": 0}
    structures = {}
    with zipfile.ZipFile(coconut_zip) as archive:
        name = archive.namelist()[0]
        with archive.open(name) as raw:
            reader = csv.DictReader(io.TextIOWrapper(raw, encoding="utf-8", newline=""))
            for row in reader:
                if limit and counts["rows"] >= limit:
                    break
                counts["rows"] += 1
                mol = Chem.MolFromSmiles(row["canonical_smiles"] or "")
                if mol is None:
                    counts["unreadable by RDKit"] += 1
                    continue
                if not builder.in_scope(mol):
                    counts["out of scope"] += 1
                    continue
                text = kekule(mol)
                if text in structures:
                    structures[text][-1] += 1
                    counts["stereo or duplicate entries collapsed"] += 1
                    continue
                key = skeleton(builder, mol)
                seen = ("nmrshiftdb2" if key in nmrshiftdb else
                        "nmrexp" if key in nmrexp else "none")
                structures[text] = [row["identifier"], *describe(mol), seen, 1]
    lines = []
    for text, (ident, heavy, rings, stereo, seen, entries) in structures.items():
        counts["structures"] += 1
        counts["in nmrshiftdb2"] += seen == "nmrshiftdb2"
        counts["in nmrexp"] += seen == "nmrexp"
        lines.append(f"{ident}\t{text}\t{heavy}\t{rings}\t{stereo}\t{seen}\t{entries}")
    lines.sort()
    today = datetime.date.today().isoformat()
    columns = ("# Columns: identifier, Kekule SMILES, heavy atoms, rings, stereocentres, "
               "already in, entries.")
    common = [f"# Generated by scripts/build_coconut_coverage.py on {today}; do not edit.",
              f"# RDKit {rdBase.rdkitVersion}."]
    (out / "coconut.tsv").write_text("\n".join(common + [
        f"# Source: COCONUT 2.0 (Chandrasekhar et al., Nucleic Acids Res. 2024,",
        f"# doi:10.1093/nar/gkae1063), {RECORD}, file {COCONUT_FILE} (MD5 {md5})"
        f"{f', first {limit} rows' if limit else ''}.",
        "# Counts: " + ", ".join(f"{k} {v}" for k, v in counts.items()) + ".",
        columns] + lines) + "\n")
    (out / "heldout.tsv").write_text("\n".join(common + [
        f"# Odd-ID records of {EXTRACT.relative_to(REPO)} (sha256 {sha256_file(EXTRACT)})",
        f"# whose structure no even-ID record has, one line per structure: {len(heldout)}",
        f"# structures from {len(odd)} odd-ID lines.",
        columns] + heldout) + "\n")
    print(", ".join(f"{k} {v}" for k, v in counts.items()), file=sys.stderr)


def read_measured(path):
    """Per molecule: carbons at each widest radius (from -1) and the input's columns."""
    molecules = []
    for fields in table_lines(path):
        if fields[1] != "ok":
            continue
        width = len(fields) - 3 - 5  # identifier, status, carbons ... five input columns
        at = [int(x) for x in fields[3:3 + width]]
        heavy, rings, stereo, seen, _entries = fields[3 + width:]
        molecules.append((at, int(heavy), int(rings), int(stereo), seen))
    return molecules


def bin_label(value, bins):
    for low, high in bins:
        if value >= low and (high is None or value <= high):
            return f"{low}" if low == high else f"{low}+" if high is None else f"{low}-{high}"
    return "other"


def shares(at, rng):
    """Shares of carbons at each radius, of carbons at radius WEAK or less, and of molecules
    with such a carbon; each (value, low, high) with a 95% Poisson-bootstrap interval."""
    at = np.asarray(at, dtype=np.float64)
    carbons = at.sum(axis=1)
    keep = carbons > 0
    at, carbons = at[keep], carbons[keep]
    weak = at[:, :WEAK + 2].sum(axis=1)
    has_weak = (weak > 0).astype(np.float64)
    columns = [at[:, r] for r in range(at.shape[1])] + [weak]
    point = [c.sum() / carbons.sum() for c in columns] + [has_weak.mean()]
    draws = []
    for _ in range(BOOTSTRAP):
        w = rng.poisson(1.0, len(carbons)).astype(np.float64)
        if w.sum() == 0:  # possible only for a group of a few molecules: no draw
            continue
        total = w @ carbons
        draws.append([(w @ c) / total for c in columns] + [(w @ has_weak) / w.sum()])
    draws = np.asarray(draws)
    low, high = np.percentile(draws, [2.5, 97.5], axis=0)
    return int(len(carbons)), int(carbons.sum()), list(zip(point, low, high))


def write_summary(sets, out):
    rng = np.random.default_rng(SEED)
    lines, width = [], None
    for name, path in sets:
        molecules = read_measured(path)
        width = width or len(molecules[0][0])
        groups = {("all", "all"): molecules}
        for seen in sorted({m[4] for m in molecules}):
            groups[("already in", seen)] = [m for m in molecules if m[4] == seen]
        unseen = groups.get(("already in", "none"), [])
        for label, index, bins in (("rings", 2, RINGS), ("stereocentres", 3, STEREO),
                                   ("heavy atoms", 1, HEAVY)):
            for low, high in bins:
                text = bin_label(low, bins)
                groups[(f"unseen, {label}", text)] = [
                    m for m in unseen if bin_label(m[index], bins) == text]
        for heavy_low, heavy_high in HEAVY:
            for low, high in STEREO:
                h, s = bin_label(heavy_low, HEAVY), bin_label(low, STEREO)
                groups[("unseen, heavy atoms x stereocentres", f"{h} x {s}")] = [
                    m for m in unseen if bin_label(m[1], HEAVY) == h
                    and bin_label(m[3], STEREO) == s]
        for (kind, value), members in groups.items():
            if not members:
                continue
            count, carbons, values = shares([m[0] for m in members], rng)
            cells = "\t".join(f"{100 * v:.2f} [{100 * lo:.2f}, {100 * hi:.2f}]"
                              for v, lo, hi in values)
            lines.append(f"{name}\t{kind}\t{value}\t{count}\t{carbons}\t{cells}")
    # Heavy atoms x rings was added after the first full results (method, "Changes"). It
    # draws from its own seed, after every other group, so the rows above stay as first
    # reported.
    rng = np.random.default_rng(SEED + 1)
    for name, path in sets:
        unseen = [m for m in read_measured(path) if m[4] == "none"]
        for heavy_low, _ in HEAVY:
            for low, _ in RINGS:
                h, r = bin_label(heavy_low, HEAVY), bin_label(low, RINGS)
                members = [m for m in unseen if bin_label(m[1], HEAVY) == h
                           and bin_label(m[2], RINGS) == r]
                if not members:
                    continue
                count, carbons, values = shares([m[0] for m in members], rng)
                cells = "\t".join(f"{100 * v:.2f} [{100 * lo:.2f}, {100 * hi:.2f}]"
                                  for v, lo, hi in values)
                lines.append(f"{name}\tunseen, heavy atoms x rings\t{h} x {r}\t{count}"
                             f"\t{carbons}\t{cells}")
    radii = ", ".join(["% carbons unmatched"] +
                      [f"% at radius {r}" for r in range(width - 1)])
    out.write_text("\n".join([
        f"# Generated by scripts/build_coconut_coverage.py on "
        f"{datetime.date.today().isoformat()}; do not edit.",
        "# Inputs: " + ", ".join(f"{n}={p} (sha256 {sha256_file(p)})" for n, p in sets) + ".",
        f"# Shares in percent with 95% intervals from {BOOTSTRAP} Poisson-bootstrap resamples",
        f"# of molecules (seed {SEED}); molecules ARISE could not read or with no carbon are",
        "# left out. 'Weak' = widest matched radius at most "
        f"{WEAK} (or none). 'unseen' = structures in neither nmrshiftdb2 nor NMRexp.",
        f"# Columns: set, grouping, group, molecules, carbons, {radii}, % carbons weak,",
        "# % molecules with a weak carbon.",
        *lines,
    ]) + "\n")


def write_gaps(missing, structures, top, out):
    weak, molecules, rows = 0, 0, []
    for line in Path(missing).read_text().splitlines():
        if line.startswith("# Lines "):
            counts = line.split(";")[0].split()
            molecules = int(counts[2].rstrip(",")) - int(counts[-1])
        if "carbons by widest match:" in line:
            for item in line.split(":")[-1].split():
                radius, count = item.split("=")
                if int(radius[1:]) <= WEAK:
                    weak += int(count)
        elif line and not line.startswith("#"):
            fields = line.split("\t")
            if int(fields[0]) <= WEAK + 1:
                rows.append(fields)
    listed = sum(int(f[3]) for f in rows)
    rows = rows[:top]
    wanted = {f[4] for f in rows}
    smiles = {f[0]: f[1] for f in table_lines(structures) if f[0] in wanted}
    lines = [
        f"# Generated by scripts/build_coconut_coverage.py on "
        f"{datetime.date.today().isoformat()}; do not edit.",
        f"# Inputs: {missing} (sha256 {sha256_file(missing)}), "
        f"{structures} (sha256 {sha256_file(structures)}).",
        f"# Weak carbons: {weak}; the {len(rows)} listed here lack "
        f"{100 * sum(int(f[3]) for f in rows) / weak:.1f}% of them as their first missing "
        f"surrounding, all weak gaps in the input list {100 * listed / weak:.1f}%.",
        "# Columns: radius of the missing code, code, molecules, % of molecules, carbons, "
        "% of weak carbons, example identifier:atom, example surroundings (SMILES).",
    ]
    for radius, code, count, carbons, ident, atom in rows:
        mol = Chem.MolFromSmiles(smiles[ident])
        index, reach = int(atom), int(radius)
        if mol.GetAtomWithIdx(index).GetSymbol() != "C":
            raise SystemExit(f"{ident}:{atom} is not a carbon in RDKit's atom order")
        bonds = Chem.FindAtomEnvironmentOfRadiusN(mol, reach, index) if reach > 0 else []
        if bonds:
            mapping = {}
            part = Chem.PathToSubmol(mol, bonds, atomMap=mapping)
            text = Chem.MolToSmiles(part, rootedAtAtom=mapping[index])
        else:
            text = "C"
        lines.append(f"{radius}\t{code}\t{count}\t{100 * int(count) / molecules:.1f}\t"
                     f"{carbons}\t{100 * int(carbons) / weak:.2f}\t{ident}:{atom}\t{text}")
    out.write_text("\n".join(lines) + "\n")


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    steps = parser.add_subparsers(dest="step", required=True)
    one = steps.add_parser("inputs")
    one.add_argument("--coconut", type=Path, required=True)
    one.add_argument("--labels", type=Path, required=True)
    one.add_argument("--limit", type=int, default=0)
    one.add_argument("--md5", default=COCONUT_MD5,
                     help="expected MD5 (default: Zenodo's); only for a dry run on a slice")
    one.add_argument("--out", type=Path, required=True)
    two = steps.add_parser("summary")
    two.add_argument("--set", action="append", required=True, metavar="NAME=PATH")
    two.add_argument("--out", type=Path, required=True)
    three = steps.add_parser("gaps")
    three.add_argument("--missing", type=Path, required=True)
    three.add_argument("--structures", type=Path, required=True)
    three.add_argument("--top", type=int, default=20)
    three.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    if args.step == "inputs":
        write_inputs(args.coconut, args.labels, args.limit, args.md5, args.out)
    elif args.step == "gaps":
        write_gaps(args.missing, args.structures, args.top, args.out)
    else:
        sets = [(text.split("=", 1)[0], Path(text.split("=", 1)[1])) for text in args.set]
        write_summary(sets, args.out)


if __name__ == "__main__":
    main()
