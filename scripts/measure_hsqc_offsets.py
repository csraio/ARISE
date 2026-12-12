"""Measures how far an HSQC cross peak's coordinates lie from the same atoms' peaks in the
1D 1H and 13C spectra of the same sample (dev-time only; P4's first measurement, the
chemist's request, 2026-12-11). The method, its reasoning and its limits are written up in
docs/methods/hsqc_offsets.md; this docstring only says what the script does.

Reads the committed BMRB reference lists (tests/data/reference/bmrb_peaks.tsv and
bmrb_cases.tsv, built by scripts/build_bmrb_reference.py) and writes one TSV of results:

  axis       13C or 1H
  group      all, D2O, CDCl3 or other (the sample's solvent)
  measure    gap        |HSQC - 1D| for every matched cross peak
             gross      the share of matched cross peaks beyond the gross-gap limit
             offset     |a sample's constant shift|, the median signed gap of a sample
                        with at least three gaps within the limit
             signed     a sample's constant shift with its sign (HSQC minus 1D)
             residual   |gap - its sample's constant shift|, within the limit
  statistic  median, p90, p95, p99 (nearest rank) or within_<x> (share of gaps <= x ppm)
  value, ci_low, ci_high   the statistic and its 95% bootstrap interval (samples drawn
             with replacement, fixed seed)
  peaks, samples           how many gaps (or samples, for offset and signed) and samples

    python3 -I scripts/measure_hsqc_offsets.py --peaks tests/data/reference/bmrb_peaks.tsv \\
        --cases tests/data/reference/bmrb_cases.tsv --out docs/data/hsqc_offsets/summary.tsv

Standard library only. ARISE never imports this script.
"""

import argparse
import math
import random
import statistics
import sys
from collections import defaultdict
from dataclasses import dataclass, field
from fractions import Fraction

SEED = 20261211
REPS = 2000
# Gaps beyond these are counted as gross (a mislabelled or mis-assigned peak) and left out
# of the constant-shift split; docs/methods/hsqc_offsets.md says why and when they were set.
GROSS_LIMIT = {"13C": 5.0, "1H": 0.5}
MIN_GAPS_FOR_OFFSET = 3
WITHIN = {"13C": [0.05, 0.1, 0.2, 0.5, 1.0], "1H": [0.005, 0.01, 0.02, 0.05, 0.1]}
GROUPS = ["all", "D2O", "CDCl3", "other"]

# Column positions in bmrb_peaks.tsv (its header names them).
ENTRY, SAMPLE, LIST, H_SHIFT, C_SHIFT, H_ATOMS, C_ATOMS = 0, 1, 2, 4, 5, 8, 9
# For each axis: its 1D list, its shift column and its assignment column.
AXES = {"13C": ("13C", C_SHIFT, C_ATOMS), "1H": ("1H", H_SHIFT, H_ATOMS)}


@dataclass
class Sample:
    solvent: str = ""
    lists: dict = field(default_factory=lambda: defaultdict(list))


def atoms_key(text):
    """An assignment's atoms as a sorted tuple, or None when unassigned ('-')."""
    if text == "-":
        return None
    return tuple(sorted(int(a) for a in text.split(",")))


def read_samples(peaks_file, cases_file):
    """{(entry, sample): Sample} from open bmrb_peaks.tsv and bmrb_cases.tsv files."""
    samples = defaultdict(Sample)
    for line in cases_file:
        if line.startswith("#") or not line.strip():
            continue
        f = line.rstrip("\n").split("\t")
        samples[(f[0], f[1])].solvent = f[2]
    for line in peaks_file:
        if line.startswith("#") or not line.strip():
            continue
        f = line.rstrip("\n").split("\t")
        samples[(f[ENTRY], f[SAMPLE])].lists[f[LIST]].append(f)
    return dict(samples)


def partners(sample, axis):
    """{atoms: [1D shifts]} for one axis's 1D list."""
    kind, shift, atoms = AXES[axis]
    found = defaultdict(list)
    for f in sample.lists.get(kind, []):
        key = atoms_key(f[atoms])
        if key is not None and f[shift] != "-":
            found[key].append(float(f[shift]))
    return found


def matched_gaps(sample):
    """{axis: [HSQC minus the nearest 1D peak assigned to the same atoms]}, in HSQC order."""
    gaps = {}
    for axis, (_, shift, atoms) in AXES.items():
        found = partners(sample, axis)
        gaps[axis] = []
        for f in sample.lists.get("HSQC", []):
            key = atoms_key(f[atoms])
            if key in found:
                value = float(f[shift])
                gaps[axis].append(value - min(found[key], key=lambda x: abs(value - x)))
    return gaps


def unmatched(sample):
    """{axis: HSQC peaks with no 1D peak assigned to the same atoms (or no assignment)}."""
    gaps = matched_gaps(sample)
    total = len(sample.lists.get("HSQC", []))
    return {axis: total - len(gaps[axis]) for axis in AXES}


def is_gross(axis, gap):
    return abs(gap) > GROSS_LIMIT[axis]


def split_offset(gaps):
    """(the sample's constant shift, [|gap - shift|]) or None with fewer than three gaps.
    `gaps` are one sample's gaps within the gross limit."""
    if len(gaps) < MIN_GAPS_FOR_OFFSET:
        return None
    offset = statistics.median(gaps)
    return offset, [abs(g - offset) for g in gaps]


def solvent_group(solvent):
    return solvent if solvent in ("D2O", "CDCl3") else "other"


def quantile(values, p):
    """Nearest-rank quantile: the smallest value with at least a share p at or below it."""
    if not values:
        return None
    ordered = sorted(values)
    # ceil(p n) in exact arithmetic, so 0.95 x 20 is 19, not 19.000000000000004.
    rank = max(1, math.ceil(Fraction(str(p)) * len(ordered)))
    return ordered[min(rank, len(ordered)) - 1]


def bootstrap(groups, stat, seed, reps):
    """95% percentile interval of stat over `reps` resamples of the groups (each a list of
    values from one sample) drawn with replacement."""
    rng = random.Random(seed)
    values = []
    for _ in range(reps):
        drawn = rng.choices(groups, k=len(groups))
        values.append(stat([v for g in drawn for v in g]))
    return quantile(values, 0.025), quantile(values, 0.975)


def statistics_for(axis, measure):
    """[(name, function of a list of values)] reported for one measure."""
    quantiles = [("median", 0.5), ("p90", 0.9), ("p95", 0.95), ("p99", 0.99)]
    stats = [(name, lambda v, p=p: quantile(v, p)) for name, p in quantiles]
    if measure == "gap":
        stats += [
            (f"within_{x:g}", lambda v, x=x: sum(g <= x for g in v) / len(v))
            for x in WITHIN[axis]
        ]
    if measure == "gross":
        stats = [("share", lambda v: sum(v) / len(v))]
    if measure == "signed":
        stats = [("median", lambda v: quantile(v, 0.5))]
    return stats


def measure_groups(samples, axis):
    """{measure: [per-sample lists of values]} for one axis and one set of samples."""
    out = defaultdict(list)
    for sample in samples:
        gaps = matched_gaps(sample)[axis]
        if not gaps:
            continue
        out["gap"].append([abs(g) for g in gaps])
        out["gross"].append([1.0 if is_gross(axis, g) else 0.0 for g in gaps])
        split = split_offset([g for g in gaps if not is_gross(axis, g)])
        if split is not None:
            offset, residuals = split
            out["offset"].append([abs(offset)])
            out["signed"].append([offset])
            out["residual"].append(residuals)
    return out


def summarise(samples, seed=SEED, reps=REPS):
    """The result rows (lists of strings), in a fixed order."""
    rows = []
    for axis in AXES:
        for group in GROUPS:
            chosen = [
                s for _, s in sorted(samples.items())
                if group == "all" or solvent_group(s.solvent) == group
            ]
            measures = measure_groups(chosen, axis)
            for measure in ("gap", "gross", "offset", "signed", "residual"):
                groups = measures.get(measure, [])
                values = [v for g in groups for v in g]
                if not values:
                    continue
                for name, stat in statistics_for(axis, measure):
                    low, high = bootstrap(groups, stat, seed, reps)
                    rows.append([axis, group, measure, name, f"{stat(values):.4f}",
                                 f"{low:.4f}", f"{high:.4f}", str(len(values)), str(len(groups))])
    return rows


def main(argv):
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--peaks", required=True)
    parser.add_argument("--cases", required=True)
    parser.add_argument("--out", required=True)
    args = parser.parse_args(argv)
    with open(args.peaks, encoding="utf-8") as peaks, open(args.cases, encoding="utf-8") as cases:
        samples = read_samples(peaks, cases)
    hsqc = sum(len(s.lists.get("HSQC", [])) for s in samples.values())
    missing = defaultdict(int)
    for s in samples.values():
        for axis, n in unmatched(s).items():
            missing[axis] += n
    rows = summarise(samples)
    with open(args.out, "w", encoding="utf-8") as out:
        out.write(f"# Written by scripts/measure_hsqc_offsets.py (seed {SEED}, {REPS} resamples)"
                  " from tests/data/reference/bmrb_peaks.tsv and bmrb_cases.tsv;"
                  " method in docs/methods/hsqc_offsets.md.\n")
        out.write(f"# {len(samples)} samples, {hsqc} HSQC cross peaks; with no 1D partner:"
                  f" 13C {missing['13C']}, 1H {missing['1H']}.\n")
        out.write("axis\tgroup\tmeasure\tstatistic\tvalue\tci_low\tci_high\tpeaks\tsamples\n")
        for r in rows:
            out.write("\t".join(r) + "\n")
    print(f"{len(samples)} samples, {hsqc} HSQC cross peaks; with no 1D partner:"
          f" 13C {missing['13C']}, 1H {missing['1H']}; wrote {len(rows)} rows to {args.out}")


if __name__ == "__main__":
    main(sys.argv[1:])
