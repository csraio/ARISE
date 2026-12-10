"""Builds PubChem snapshots: ready-made formula search answers, shipped as release files so
the CLI (and later the page) need not wait for PubChem's live search (dev-time only; the
chemist's plan, 2026-12-09).

Which formulas: every formula with at least MIN_RECORDS records in the nmrshiftdb2 13C
extract (the chemist's decision, 2026-12-10, from the survey in docs/results.md), read
from the committed survey table docs/data/pubchem_survey/counts.tsv. The script checks
that the extract named in that table's header is the one in the repository.

  fetch    asks PubChem's live formula search (the same address the engine builds,
           src/io/pubchem.cpp) for every formula of one part (formulas in sorted order,
           every PARTS-th one starting at PART), and saves each answer byte for byte as
           <out>/csv/<formula>.csv, plus <out>/fetched.tsv (formula, UTC time, rows,
           bytes, sha256). Stops with exit 1 if any formula still fails after its retries.
  package  checks that the parts hold every chosen formula exactly once, with the bytes
           fetched.tsv recorded, then writes the release files to <out>:
             pubchem-snapshots-XX.tar   for XX = 00..ff, the first two hex digits of
                                        sha256(formula); each holds <formula>.csv.gz
                                        (gzip -9) for its formulas, in sorted order
             pubchem-snapshots-manifest.tsv   one line per formula: tar file, rows,
                                        bytes, sha256 of the CSV, query time, URL
             SHA256SUMS                 sha256 of every file above
           The output is the same bytes for the same answers (fixed times and owners in
           the tar and gzip headers). Bundling is needed because a GitHub release holds
           at most 1,000 files.

Run on GitHub Actions (.github/workflows/build-pubchem-snapshots.yml), never on the
chemist's laptop:
    python -I scripts/build_pubchem_snapshots.py fetch --part 0 --parts 4 --out part0/
    python -I scripts/build_pubchem_snapshots.py package --parts-dir parts/ --out release/
--limit N (both steps, same value) keeps only the first N chosen formulas, for a dry run.
ARISE never imports this script.
"""

import argparse
import datetime
import gzip
import hashlib
import io
import os
import re
import sys
import tarfile
import time
import urllib.error
import urllib.request
from pathlib import Path

REPO = Path(__file__).resolve().parent.parent
COUNTS = REPO / "docs" / "data" / "pubchem_survey" / "counts.tsv"
PUBCHEM_URL = (
    "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/fastformula/{}/property/"
    "ConnectivitySMILES/CSV"
)
HEADER = b'"CID","ConnectivitySMILES"'
MIN_RECORDS = 2
TRIES = 6
PAUSE_SECONDS = 0.5  # between requests of one part; parts run side by side
FORMULA = re.compile(r"[A-Z][A-Za-z0-9]*")
PREFIX = "pubchem-snapshots"


def sha256_bytes(data):
    return hashlib.sha256(data).hexdigest()


def sha256_file(path):
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def chosen_formulas(limit):
    """The chosen formulas, sorted, after checking counts.tsv names the repository's extract."""
    formulas = []
    extract_line = None
    for line in COUNTS.read_text().splitlines():
        if line.startswith("# Extract: "):
            extract_line = line
        elif line and not line.startswith("#"):
            formula, records, _ = line.split("\t")
            if int(records) >= MIN_RECORDS:
                formulas.append(formula)
    if extract_line is None:
        sys.exit(f"{COUNTS}: no '# Extract:' line")
    name, recorded = extract_line[len("# Extract: "):].rstrip(".").split(" sha256=")
    actual = sha256_file(REPO / name)
    if actual != recorded:
        sys.exit(f"{COUNTS} was made from {name} sha256={recorded}, but it is now {actual}")
    for formula in formulas:
        if not FORMULA.fullmatch(formula):
            sys.exit(f"{COUNTS}: unexpected formula text {formula!r}")
    formulas.sort()
    return formulas[:limit] if limit else formulas


def shard_of(formula):
    return sha256_bytes(formula.encode())[:2]


def search(formula):
    """PubChem's answer for `formula`, retried with growing pauses; None if it keeps failing."""
    url = PUBCHEM_URL.format(formula)
    for attempt in range(TRIES):
        if attempt:
            time.sleep(10 * attempt)
        try:
            with urllib.request.urlopen(url, timeout=900) as response:
                body = response.read()
        except (urllib.error.URLError, TimeoutError, OSError) as error:
            print(f"{formula} try {attempt + 1}: {error}", file=sys.stderr)
            continue
        if body.startswith(HEADER):
            return body
        print(f"{formula} try {attempt + 1}: answer does not start with the CSV header",
              file=sys.stderr)
    return None


def csv_rows(body):
    return max(0, len([line for line in body.split(b"\n") if line.strip()]) - 1)


def fetch(part, parts, limit, out):
    if not 0 <= part < parts:
        sys.exit(f"--part must be from 0 to {parts - 1}")
    mine = chosen_formulas(limit)[part::parts]
    (out / "csv").mkdir(parents=True, exist_ok=True)
    lines, failed = [], []
    for index, formula in enumerate(mine, 1):
        time.sleep(PAUSE_SECONDS)
        when = datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
        body = search(formula)
        if body is None:
            failed.append(formula)
            continue
        (out / "csv" / f"{formula}.csv").write_bytes(body)
        rows = csv_rows(body)
        lines.append(f"{formula}\t{when}\t{rows}\t{len(body)}\t{sha256_bytes(body)}")
        print(f"[{index}/{len(mine)}] {formula}: {rows} rows", file=sys.stderr)
    (out / "fetched.tsv").write_text("\n".join([
        f"# Part {part} of {parts} (limit {limit or 'none'}), from {PUBCHEM_URL}.",
        "# Columns: formula, query time (UTC), rows, bytes, sha256.",
        *lines,
    ]) + "\n")
    if failed:
        sys.exit(f"PubChem kept failing for {len(failed)} formulas: {' '.join(failed)}")


def read_parts(parts_dir):
    """formula -> (query time, rows, bytes, sha256, csv path), from every part under parts_dir."""
    found = {}
    for fetched in sorted(parts_dir.rglob("fetched.tsv")):
        for line in fetched.read_text().splitlines():
            if not line or line.startswith("#"):
                continue
            formula, when, rows, size, digest = line.split("\t")
            if formula in found:
                sys.exit(f"{formula} appears in more than one part")
            found[formula] = (when, int(rows), int(size), digest,
                              fetched.parent / "csv" / f"{formula}.csv")
    return found


def tar_member(tar, name, data):
    info = tarfile.TarInfo(name)
    info.size = len(data)
    info.mtime = 0
    info.mode = 0o644
    info.uid = info.gid = 0
    info.uname = info.gname = ""
    tar.addfile(info, io.BytesIO(data))


def package(parts_dir, limit, out):
    formulas = chosen_formulas(limit)
    found = read_parts(parts_dir)
    missing = [f for f in formulas if f not in found]
    extra = sorted(set(found) - set(formulas))
    if missing or extra:
        sys.exit(f"parts do not match the chosen formulas: missing {missing[:10]} "
                 f"({len(missing)}), unexpected {extra[:10]} ({len(extra)})")
    out.mkdir(parents=True, exist_ok=True)
    by_shard = {}
    for formula in formulas:
        by_shard.setdefault(shard_of(formula), []).append(formula)
    manifest = []
    for shard in (f"{i:02x}" for i in range(256)):
        name = f"{PREFIX}-{shard}.tar"
        buffer = io.BytesIO()
        with tarfile.open(fileobj=buffer, mode="w", format=tarfile.USTAR_FORMAT) as tar:
            for formula in by_shard.get(shard, []):
                when, rows, size, digest, path = found[formula]
                body = path.read_bytes()
                if len(body) != size or sha256_bytes(body) != digest:
                    sys.exit(f"{path} does not match its fetched.tsv line")
                tar_member(tar, f"{formula}.csv.gz",
                           gzip.compress(body, compresslevel=9, mtime=0))
                manifest.append(f"{formula}\t{name}\t{rows}\t{size}\t{digest}\t{when}\t"
                                f"{PUBCHEM_URL.format(formula)}")
        (out / name).write_bytes(buffer.getvalue())
    manifest.sort()
    run = os.environ.get("GITHUB_RUN_ID", "none")
    commit = os.environ.get("GITHUB_SHA", "none")
    (out / f"{PREFIX}-manifest.tsv").write_text("\n".join([
        "# Generated by scripts/build_pubchem_snapshots.py; do not edit.",
        f"# GitHub Actions run {run}, commit {commit}.",
        f"# Formulas: at least {MIN_RECORDS} records in the nmrshiftdb2 13C extract, from "
        f"docs/data/pubchem_survey/counts.tsv sha256={sha256_file(COUNTS)}"
        f"{f', first {limit}' if limit else ''}.",
        f"# Each answer is PubChem's live formula search, saved byte for byte and stored as",
        f"# <formula>.csv.gz inside the tar file named on its line. {len(formulas)} formulas.",
        "# Columns: formula, tar file, rows, bytes, sha256 of the CSV, query time (UTC), URL.",
        *manifest,
    ]) + "\n")
    names = sorted(p.name for p in out.iterdir() if p.name != "SHA256SUMS")
    (out / "SHA256SUMS").write_text(
        "".join(f"{sha256_file(out / n)}  {n}\n" for n in names))
    total = sum(found[f][1] for f in formulas)
    size = sum((out / n).stat().st_size for n in names)
    print(f"{len(formulas)} formulas, {total} rows, {size} bytes in {len(names)} files",
          file=sys.stderr)


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    steps = parser.add_subparsers(dest="step", required=True)
    one = steps.add_parser("fetch")
    one.add_argument("--part", type=int, required=True)
    one.add_argument("--parts", type=int, required=True)
    one.add_argument("--limit", type=int, default=0)
    one.add_argument("--out", type=Path, required=True)
    two = steps.add_parser("package")
    two.add_argument("--parts-dir", type=Path, required=True)
    two.add_argument("--limit", type=int, default=0)
    two.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    if args.step == "fetch":
        fetch(args.part, args.parts, args.limit, args.out)
    else:
        package(args.parts_dir, args.limit, args.out)


if __name__ == "__main__":
    main()
