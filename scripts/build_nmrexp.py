"""Prepares NMRexp 13C spectra for ARISE's self-training (the engine-2 plan, P3; dev-time only).

NMRexp (Wang & Zhu, Sci. Data 2025; https://zenodo.org/records/17296666; CC BY 4.0) lists
about 3.37 million experimental NMR spectra extracted from Supporting Information files, as
molecules with peak lists that are not assigned to atoms. This script keeps the 13C spectra
ARISE can use and writes them as plain text for the C++ self-training tool
(tools/self_train_shifts). Run on GitHub Actions by .github/workflows/build-nmrexp.yml, never
on the chemist's laptop; with --csv it reads a local copy (a slice, for a dry run).

Kept: "13C NMR" rows whose SMILES RDKit reads, in ARISE's scope (the builder's in_scope: its
elements, net charge 0, no radicals, one fragment) with at most MAX_HEAVY_ATOMS heavy atoms,
whose peak list parses to at least one number, and whose structure is NOT any record of the
committed nmrshiftdb2 13C extract (same InChI skeleton), so no test molecule reaches training
through NMRexp. Exact repeats (same structure, solvent and peak list) are kept once.

Output columns: running number, solvent as NMRexp writes it, Kekule SMILES (heavy atoms,
no stereo), the 13C peak shifts in ppm separated by spaces, in NMRexp's order.
ARISE never imports this script or RDKit.
"""

import argparse
import ast
import csv
import datetime
import hashlib
import importlib.util
import sys
import urllib.request
from pathlib import Path

from rdkit import Chem, RDLogger, rdBase

RDLogger.DisableLog("rdApp.*")
csv.field_size_limit(1 << 30)

REPO = Path(__file__).resolve().parent.parent
EXTRACT = REPO / "tests" / "data" / "reference" / "nmrshiftdb2_13c_all.tsv"
RECORD = "https://zenodo.org/records/17296666"
CSV_URL = "https://zenodo.org/api/records/17296666/files/NMRexp_10to24_1_1004.csv/content"
CSV_MD5 = "4e77af655abf917fdc9a07ff97ad6b55"  # Zenodo's checksum of that file
MAX_HEAVY_ATOMS = 25  # as the nmrshiftdb2 extract (build_reference_sets.py)


def load_builder():
    spec = importlib.util.spec_from_file_location(
        "build_reference_sets", REPO / "scripts" / "build_reference_sets.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def download_checked(path):
    """NMRexp's CSV, downloaded once and checked against Zenodo's MD5."""
    if not path.exists():
        print(f"downloading {CSV_URL}", file=sys.stderr)
        with urllib.request.urlopen(CSV_URL, timeout=3600) as response, open(path, "wb") as out:
            while block := response.read(1 << 22):
                out.write(block)
    digest = hashlib.md5()
    with open(path, "rb") as handle:
        for block in iter(lambda: handle.read(1 << 22), b""):
            digest.update(block)
    if digest.hexdigest() != CSV_MD5:
        sys.exit(f"{path}: MD5 {digest.hexdigest()} is not Zenodo's {CSV_MD5}")


def nmrshiftdb_skeletons(builder):
    """InChI skeletons of every record of the committed nmrshiftdb2 13C extract."""
    skeletons = set()
    for line in EXTRACT.read_text().splitlines():
        if line and not line.startswith("#"):
            mol = Chem.MolFromSmiles(line.split("\t")[1])
            skeletons.add(builder.inchi_skeleton(Chem.MolToInchi(mol)))
    return skeletons


def peak_shifts(processed):
    """The numbers of NMRexp's parsed peak list, e.g. "[(180.0, 'd', 300.8), (133.7, None,
    None)]" gives [180.0, 133.7]; None if it does not parse as such a list."""
    try:
        peaks = ast.literal_eval(processed)
    except (ValueError, SyntaxError, MemoryError, RecursionError):
        return None
    shifts = []
    for peak in peaks if isinstance(peaks, list) else []:
        value = peak[0] if isinstance(peak, tuple) and peak else None
        if isinstance(value, (int, float)) and not isinstance(value, bool):
            shifts.append(float(value))
    return shifts or None


def kekule(mol):
    heavy = Chem.RemoveHs(mol)
    Chem.Kekulize(heavy, clearAromaticFlags=True)
    return Chem.MolToSmiles(heavy, kekuleSmiles=True, isomericSmiles=False, canonical=True)


def extract(csv_path, out_path):
    builder = load_builder()
    known = nmrshiftdb_skeletons(builder)
    counts = {"13C rows": 0, "unreadable SMILES": 0, "out of scope": 0, "too large": 0,
              "no peaks": 0, "in nmrshiftdb2": 0, "repeats": 0, "kept": 0}
    seen = set()
    lines = []
    with open(csv_path, newline="", encoding="utf-8", errors="replace") as handle:
        reader = csv.DictReader(handle)
        try:
            for row in reader:
                if row.get("NMR_type") != "13C NMR":
                    continue
                counts["13C rows"] += 1
                mol = Chem.MolFromSmiles(row.get("SMILES") or "")
                if mol is None:
                    counts["unreadable SMILES"] += 1
                    continue
                if not builder.in_scope(mol):
                    counts["out of scope"] += 1
                    continue
                if mol.GetNumHeavyAtoms() > MAX_HEAVY_ATOMS:
                    counts["too large"] += 1
                    continue
                shifts = peak_shifts(row.get("NMR_processed") or "")
                if shifts is None:
                    counts["no peaks"] += 1
                    continue
                if builder.inchi_skeleton(Chem.MolToInchi(mol)) in known:
                    counts["in nmrshiftdb2"] += 1
                    continue
                smiles = kekule(mol)
                text = " ".join(f"{s:g}" for s in shifts)
                key = (smiles, row.get("NMR_solvent", ""), text)
                if key in seen:
                    counts["repeats"] += 1
                    continue
                seen.add(key)
                counts["kept"] += 1
                solvent = (row.get("NMR_solvent") or "-").replace("\t", " ")
                lines.append(f"{counts['kept']}\t{solvent}\t{smiles}\t{text}")
        except csv.Error as error:  # a dry-run slice ends mid-row
            print(f"stopped reading: {error}", file=sys.stderr)
    today = datetime.date.today().isoformat()
    head = [f"# Generated by scripts/build_nmrexp.py on {today}; do not edit.",
            f"# RDKit {rdBase.rdkitVersion}.",
            f"# Source: NMRexp (Wang & Zhu, Sci. Data 2025), {RECORD}, file",
            f"# NMRexp_10to24_1_1004.csv (MD5 {CSV_MD5}), licensed CC BY 4.0.",
            "# Counts: " + ", ".join(f"{k} {v}" for k, v in counts.items()) + ".",
            "# Columns: number, solvent, Kekule SMILES, 13C shifts (ppm) separated by spaces."]
    out_path.write_text("\n".join(head + lines) + "\n")
    print(", ".join(f"{k} {v}" for k, v in counts.items()), file=sys.stderr)


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--csv", type=Path, help="a local copy or slice of NMRexp's CSV")
    parser.add_argument("--download", type=Path,
                        help="where to download NMRexp's CSV (checked against Zenodo's MD5)")
    parser.add_argument("--out", type=Path, required=True, help="the TSV to write")
    args = parser.parse_args()
    if args.download:
        download_checked(args.download)
        source = args.download
    elif args.csv:
        source = args.csv
    else:
        sys.exit("give --download PATH (the full file) or --csv PATH (a local copy or slice)")
    extract(source, args.out)


if __name__ == "__main__":
    main()
