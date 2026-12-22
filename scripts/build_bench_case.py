"""Picks the full-scoring benchmark's real case from BMRB (dev-time only).

The rule is docs/methods/benchmark_real_case.md (the chemist's decision, 2026-12-22), fixed
before any case was picked:
  - eligible: every BMRB case (tests/data/reference/bmrb_cases.tsv) whose own sample has a
    13C, a DEPT-135, a DEPT-90 and an HSQC list (bmrb_peaks.tsv) and at least one HMBC cross
    peak assigned on both axes (bmrb_hmbc.tsv);
  - order: most assigned HMBC cross peaks first; ties by entry, then sample (as a number);
  - pick (the `fetch` step, run on GitHub Actions): walk that order and take the first case
    whose PubChem formula search has MIN_ROWS to MAX_ROWS rows and holds the case's
    structure among its cleaned candidates (same InChI skeleton). A charged structure is
    recorded and not searched. BMRB only: if no case is taken, the walk ends there and the
    chemist decides what comes next.

Run with the pinned venv from scripts/install_reference_tools.sh:
    ~/.local/share/arise-reference/bin/python -I scripts/build_bench_case.py order
    ~/.local/share/arise-reference/bin/python -I scripts/build_bench_case.py fetch

`order` writes tests/data/benchmark_case/case_order.tsv. `fetch` (run on GitHub Actions by
.github/workflows/build-bench-case.yml, never on the chemist's laptop) writes walked.tsv
(every case walked, its formula, PubChem rows and verdict) and, when a case is taken, its
PubChem search as pubchem_<formula>.csv. ARISE never imports this script or RDKit.
"""

import argparse
import collections
import datetime
import importlib.util
import shutil
import sys
from pathlib import Path
from typing import NamedTuple, Optional

from rdkit import Chem, RDLogger, rdBase
from rdkit.Chem.rdMolDescriptors import CalcMolFormula

RDLogger.DisableLog("rdApp.*")

REPO = Path(__file__).resolve().parent.parent
REFERENCE = REPO / "tests" / "data" / "reference"
OUT = REPO / "tests" / "data" / "benchmark_case"

# The chemist's rule (2026-12-22).
MIN_ROWS = 10000
MAX_ROWS = 15000
NEEDED = ("13C", "DEPT135", "DEPT90", "HSQC")
KNOWN = NEEDED + ("1H",)


class Case(NamedTuple):
    entry: str
    sample: str
    hmbc: int  # HMBC cross peaks assigned on both axes
    smiles: str


class Walked(NamedTuple):
    case: Case
    formula: str
    rows: Optional[int]  # None when the case was not searched
    verdict: str


def data_lines(text):
    return [line.split("\t") for line in text.splitlines() if line and not line.startswith("#")]


def eligible_cases(cases_text, peaks_text, hmbc_text):
    """The eligible cases, in file order."""
    kinds = collections.defaultdict(set)
    for fields in data_lines(peaks_text):
        if fields[2] not in KNOWN:
            sys.exit(f"bmrb_peaks.tsv has a list kind the method does not know: {fields[2]}")
        kinds[(fields[0], fields[1])].add(fields[2])
    assigned = collections.Counter()
    for fields in data_lines(hmbc_text):
        if fields[2] != "HMBC":
            sys.exit(f"bmrb_hmbc.tsv has a list kind other than HMBC: {fields[2]}")
        if fields[8] != "-" and fields[9] != "-":
            assigned[(fields[0], fields[1])] += 1
    found = []
    for fields in data_lines(cases_text):
        key = (fields[0], fields[1])
        if assigned[key] and all(kind in kinds[key] for kind in NEEDED):
            found.append(Case(fields[0], fields[1], assigned[key], fields[4]))
    return found


def ordered(cases):
    return sorted(cases, key=lambda c: (-c.hmbc, c.entry, int(c.sample)))


def verdict(rows, structure_found):
    if rows < MIN_ROWS:
        return "too few rows"
    if rows > MAX_ROWS:
        return "too many rows"
    if not structure_found:
        return "structure not among the cleaned candidates"
    return "taken"


def formula_of(smiles):
    """RDKit's formula of a case's structure (with a charge suffix when charged), and
    whether it carries a net charge."""
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        sys.exit(f"RDKit cannot read a case's structure: {smiles}")
    return CalcMolFormula(mol), Chem.GetFormalCharge(mol) != 0


def walk(order, formula_of, search, found, limit=None):
    """Walks `order` until a case is taken (or `limit` cases are walked). `search(formula)`
    gives a formula's PubChem row count; `found(smiles, formula)` says whether the structure
    is among that search's cleaned candidates. Returns (every case walked, the one taken or
    None)."""
    rows_of = {}
    walked = []
    for case in order:
        if limit is not None and len(walked) == limit:
            break
        formula, charged = formula_of(case.smiles)
        if charged:
            walked.append(Walked(case, formula, None, "charged"))
            continue
        if formula not in rows_of:
            rows_of[formula] = search(formula)
        rows = rows_of[formula]
        in_size = MIN_ROWS <= rows <= MAX_ROWS
        result = Walked(case, formula, rows, verdict(rows, in_size and found(case.smiles, formula)))
        walked.append(result)
        if result.verdict == "taken":
            return walked, result
    return walked, None


def read(name):
    return (REFERENCE / name).read_text()


def write_order():
    cases = ordered(eligible_cases(read("bmrb_cases.tsv"), read("bmrb_peaks.tsv"),
                                   read("bmrb_hmbc.tsv")))
    today = datetime.date.today().isoformat()
    lines = [
        f"# Generated by scripts/build_bench_case.py on {today}; do not edit.",
        f"# RDKit {rdBase.rdkitVersion}.",
        "# Source: the committed BMRB extract (tests/data/reference/bmrb_cases.tsv,",
        "# bmrb_peaks.tsv, bmrb_hmbc.tsv; see BMRB_NOTICE.md).",
        "# The real benchmark case's walk order (docs/methods/benchmark_real_case.md): every",
        "# case whose own sample has 13C, DEPT-135, DEPT-90 and HSQC lists and an HMBC cross",
        "# peak assigned on both axes, by assigned HMBC cross peaks (most first), then entry,",
        "# then sample. The fetch step takes the first neutral case whose PubChem formula",
        f"# search has {MIN_ROWS} to {MAX_ROWS} rows and holds its structure.",
        f"# rule\tmin_rows={MIN_ROWS}\tmax_rows={MAX_ROWS}\tneeded={','.join(NEEDED)}",
        "# Columns: position (1-based), entry, sample, assigned HMBC cross peaks, RDKit formula.",
    ]
    lines += [f"{i}\t{c.entry}\t{c.sample}\t{c.hmbc}\t{formula_of(c.smiles)[0]}"
              for i, c in enumerate(cases, start=1)]
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / "case_order.tsv").write_text("\n".join(lines) + "\n")
    print(f"{len(cases)} eligible cases", file=sys.stderr)


def read_order():
    """The committed order as Cases. The rule line must match this script's constants, and
    each line must still be an eligible case of the committed extract."""
    text = (OUT / "case_order.tsv").read_text()
    rule = f"# rule\tmin_rows={MIN_ROWS}\tmax_rows={MAX_ROWS}\tneeded={','.join(NEEDED)}"
    if rule not in text.splitlines():
        sys.exit("case_order.tsv was written with another rule; rerun the order step")
    current = {(c.entry, c.sample): c for c in eligible_cases(
        read("bmrb_cases.tsv"), read("bmrb_peaks.tsv"), read("bmrb_hmbc.tsv"))}
    order = []
    for fields in data_lines(text):
        case = current.get((fields[1], fields[2]))
        if case is None or case.hmbc != int(fields[3]):
            sys.exit(f"case_order.tsv line {fields[0]} no longer matches the BMRB extract")
        order.append(case)
    if len(order) != len(current):
        sys.exit("case_order.tsv does not list every eligible case; rerun the order step")
    return order


def load_builder():
    """scripts/build_reference_sets.py, for its PubChem fetch (retried; the build stops
    rather than skip on repeated failures), its cleaning verdict and its InChI comparison."""
    spec = importlib.util.spec_from_file_location(
        "build_reference_sets", REPO / "scripts" / "build_reference_sets.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def fetch(out, limit):
    builder = load_builder()
    today = datetime.date.today().isoformat()

    def search(formula):
        rows = len(builder.pubchem_rows(builder.pubchem_formula_csv(formula)))
        print(f"{formula}: {rows} rows", file=sys.stderr)
        return rows

    def found(smiles, formula):
        wanted = builder.inchi_skeleton(Chem.MolToInchi(Chem.MolFromSmiles(smiles)))
        for _, candidate in builder.pubchem_rows(builder.pubchem_formula_csv(formula)):
            mol = Chem.MolFromSmiles(candidate)
            if (mol is not None and builder.cleaning_verdict(candidate) == "kept"
                    and builder.inchi_skeleton(Chem.MolToInchi(mol)) == wanted):
                return True
        return False

    walked, taken = walk(read_order(), formula_of, search, found, limit)
    out.mkdir(parents=True, exist_ok=True)
    result = (f"# result: taken {taken.case.entry} sample {taken.case.sample} "
              f"({taken.formula}, {taken.rows} rows)" if taken else
              "# result: no case taken; the chemist decides what comes next")
    lines = [f"# Generated by scripts/build_bench_case.py fetch on {today}; do not edit.",
             f"# RDKit {rdBase.rdkitVersion}.",
             f"# Source: {builder.PUBCHEM_URL.format('<formula>')} (queried {today})",
             "# Every case walked in case_order.tsv's order until one was taken",
             "# (docs/methods/benchmark_real_case.md).",
             result,
             "# Columns: position, entry, sample, assigned HMBC cross peaks, formula, PubChem",
             "# rows ('-' when not searched), verdict."]
    lines += [f"{i}\t{w.case.entry}\t{w.case.sample}\t{w.case.hmbc}\t{w.formula}\t"
              f"{'-' if w.rows is None else w.rows}\t{w.verdict}"
              for i, w in enumerate(walked, start=1)]
    (out / "walked.tsv").write_text("\n".join(lines) + "\n")
    if taken:
        shutil.copyfile(builder.pubchem_formula_csv(taken.formula),
                        out / f"pubchem_{taken.formula}.csv")
    print(result.removeprefix("# result: "), file=sys.stderr)


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("step", choices=["order", "fetch"], help="which step to run")
    parser.add_argument("--out", type=Path, default=OUT,
                        help="fetch: where to write (default tests/data/benchmark_case)")
    parser.add_argument("--limit", type=int, default=None,
                        help="fetch: cases to walk at most; a dry run only, outside the default --out")
    args = parser.parse_args()
    if args.step == "order":
        write_order()
        return
    if args.limit is not None and args.out.resolve() == OUT.resolve():
        sys.exit("--limit is for dry runs: give --out outside tests/data/benchmark_case")
    fetch(args.out, args.limit)


if __name__ == "__main__":
    main()
