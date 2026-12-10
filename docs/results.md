# ARISE measured results

This is a log of every reported measurement: what it was, when, on which data, and how to
reproduce it. Entries are added as each milestone lands, never reconstructed later. The
design behind engine 2 is ADR 0004 (`docs/adr/0004-predict-then-compare.md`).

**Where each number comes from.** Every number here was first recorded in the test or
commit named beside it. That record is authoritative: if the two disagree, this file is
wrong.

**How to read the ranks.** A rank is the true structure's worst-case position among its
formula's PubChem candidates, so a tie counts against it. A rank of 1 means first.

**How to run the on-demand reports.** Tests named `DISABLED_…` are reports, not checks.
They run only on request, in the release build:

    cmake --preset release && cmake --build --preset release
    build/release/tests/filter/arise_filter_tests --gtest_also_run_disabled_tests \
        --gtest_filter='<pattern>'

## Data

| Data | Version | Where |
|---|---|---|
| nmrshiftdb2 13C extract | nmredata SD file, sha256 `831a31e7…720` (built 2026-11-21, RDKit 2025.09.3) | `tests/data/reference/nmrshiftdb2_13c_all.tsv` (header records the source) |
| BMRB 13C/HSQC cases | built 2026-11-05 from api.bmrb.io, 694 cases | `tests/data/reference/bmrb_*.tsv`, `BMRB_NOTICE.md` |
| P2 tuning candidates | 114 records, 8 formulas (PR #43) | `tests/data/reference/nmrshiftdb2_pubchem_matches.tsv` and fixtures |
| P2b confirmation benchmark | 50 formulas, PubChem fetched 2026-12-07 by workflow run 47744531742 | `tests/data/benchmark/` |
| PubChem formula survey | `CID-Mass.gz` MD5 `3b6e00ee…3efc` (125,074,497 compounds), live searches 2026-12-10, workflow run 48473040797 | `docs/data/pubchem_survey/` |
| NMRexp | Zenodo 17296666, CSV MD5 `4e77af655abf917fdc9a07ff97ad6b55`; CC BY 4.0 | not committed; extracted and self-trained by workflow run 47758269096 |

## Benchmark protocol (P2b)

The rule was fixed by the chemist on 2026-12-06, before any result was seen:

1. Draw 50 formulas, with a fixed seed, from the nmrshiftdb2 formulas that have at least
   10 records, leaving out the 8 tuning formulas. The draw order is
   `tests/data/benchmark/formula_order.tsv`, and the test
   `Provenance.BenchmarkFormulaOrderListsEveryEligibleFormula` checks it.
2. Skip any formula whose PubChem search has more than 15,000 rows. Three were skipped.
3. Clean the candidates as the web page cleans them (`io::import_pubchem_csv`).
4. Leave out a record when:
   - a carbon has no assigned shift;
   - its structure is in the training half of the scoring table;
   - cleaning removed its true structure.
5. Score once, with the defaults frozen (`ScoreOptions{}`).

The 8 formulas of the P2 benchmark are the tuning set. These 50 are the confirmation set.

## Engine 1: carbon fit (milestone 3c)

The PubChem rank of the true structure by the carbon fit alone, on the 114 tuning
records, as a median (measured 2026-11-22):

| Evidence | Median rank |
|---|---|
| Full DEPT | 38 |
| No DEPT | 340 |
| No DEPT, with the chemist's sp2/sp3 counts | 120 |

Source: `DISABLED_PubChemRanksWithoutDeptWithAndWithoutAcceptedCounts`, pattern
`'*PubChemRanksWithoutDept*'` (about 5 minutes).

## P1: 13C shift table (2026-12-06)

The table was trained on even IDs and tested on odd IDs, with structures seen in training
removed. Defaults: widest radius 4, and a match from 1 molecule counts.

**Overall:** 156,639 of 156,678 test carbons predicted, mean absolute error (MAE)
**2.99905 ppm**. For comparison, the literature HOSE figure is 2.85 ppm with 80% of the
data used for training (Jonas & Kuhn 2019, doi:10.1186/s13321-019-0374-3); here half the
data trains.

**MAE by the widest radius that matched:**

| Radius | MAE (ppm) |
|---|---|
| 4 | 0.761 |
| 3 | 1.705 |
| 2 | 2.541 |
| 1 | 6.090 |
| 0 | 19.21 |

These are the expected errors in `ScoreOptions`.

**Other settings tried:**
- A wider radius gains under 0.01 ppm and doubles the table.
- Requiring 2 or 3 molecules per match raises the MAE to 3.51 and 3.87 ppm.

Source: `tests/predict/shift_holdout_test.cpp`, test `CarbonShiftHoldout.*`.

## P2: ranking by predicted 13C, 114 tuning records (2026-12-06)

Ranked two-fold, ordered by carbon-fit tier then score, with cap 12:

| Typing | Median / p90 / worst | Ranked first | Top 10 |
|---|---|---|---|
| Carbon fit alone, full DEPT | 38 / 203 / 282 | | |
| Full DEPT | 1 / 6 / 21 | 67 | 108 |
| Edited HSQC (no cross peak = unknown) | 1 / 14 / 95 | 61 | 98 |
| No types | 4 / 57 / 637 | 35 | 76 |

The cap was tuned on these records:
- caps 3, 5 and 8 rank worse (first 63, 66 and 67);
- cap 20 ranks the same as cap 12.

Source: `DISABLED_PubChemRanksWithPredictedShifts`, pattern `'*PubChemRanksWithPredictedShifts*'`.

## P2b: confirmation on the fresh benchmark, 894 records (2026-12-07)

Run once, with the defaults frozen.
- **Left out:** 147 records with a carbon without a shift, and 28 whose structure was in
  the scoring table's training half.

| Typing | Median / p90 / worst | Ranked first | Top 10 |
|---|---|---|---|
| Carbon fit alone, full DEPT | 45 / 230 / 955 | 12 | 163 |
| Full DEPT | 1 / 8 / 262 | 495 (55%) | 826 (92%) |
| Edited HSQC (no cross peak = unknown) | 2 / 26 / 1326 | 408 | 706 |
| No types | 6 / 108 / 2376 | 229 | 517 |

The tuning set gave 59% first and 95% top 10 with full DEPT, so the defaults hold up on
new formulas.

Source: `DISABLED_FreshBenchmarkRanksWithPredictedShifts`, pattern
`'*FreshBenchmarkRanksWithPredictedShifts*'` (about 7 minutes).

## HSQC realism (2026-12-07)

**On BMRB's real 13C and HSQC lists**, aligned blind (no assignments used), at 0.1, 0.2,
0.3 and 0.5 ppm:

| Effect | 0.1 ppm | 0.2 ppm | 0.3 ppm | 0.5 ppm | Total peaks |
|---|---|---|---|---|---|
| Protonated peaks with no cross peak | 25.8% | 13.3% | 6.5% | 2.2% | 3,928 |
| Quaternary peaks that pick up a cross peak | 0.9% | 1.6% | 2.3% | 3.3% | 1,415 |

Crowding alone accounts for 3/13, 16/23, 24/33 and 40/47 of the pick-ups.

Source: `DISABLED_HsqcRealismOnBmrb`.

**On the P2b benchmark, with those errors in**, ordered by tier then score. Shown as
median / p90 / worst, then ranked first, then top 10:

| Tolerance | Sign right | Sign flipped | Sign chosen by ARISE |
|---|---|---|---|
| 0.1 ppm | 3 / 43 / 479; 341; 647 | 657 / 3536 / 10507; 5; 29 | right in 847: 3 / 72 / 6334; 328; 609 |
| 0.3 ppm | 2 / 36 / 1241; 392; 680 | 747 / 3947 / 11644; 4; 23 | right in 855: 2 / 53 / 5599; 380; 647 |

Source: `DISABLED_FreshBenchmarkRanksWithRealisticHsqc` (about 8 minutes).

**Decision (the chemist, 2026-12-07).** No separate HSQC typing route; P4 handles HSQC as
a whole (ADR 0004).

## P3: NMRexp self-training (2026-12-07)

**Workflow run 47758269096** (`.github/workflows/build-nmrexp.yml`, commit `0ebe57a`):
- 924,040 spectra kept;
- about 670,000 self-trained, giving 2.6 million carbon labels;
- `scripts/build_nmrexp.py` leaves out every molecule whose InChI skeleton is in the
  nmrshiftdb2 extract. As a result, no label had to be dropped by structure in any
  measurement below.

**Shift error on the held-out half:**

| Table | Odd half, base on even IDs (ppm) | Even half, base on odd IDs (ppm) |
|---|---|---|
| Base alone | 2.999 | 2.971 |
| Base plus every NMRexp label | 2.945 | 2.928 |
| Base with only its gaps filled from NMRexp | **2.906** | **2.879** |

Run with:

    arise_self_train_shifts --evaluate <extract> <assigned_even.tsv> even

and the same with `odd` for the second column.

**Ranking on the P2b benchmark, 894 records**, ordered by tier then score:

| Typing | Ranked first | Top 10 | Worst | Better / same / worse |
|---|---|---|---|---|
| Full DEPT | 495 → **516** | 826 → 825 | 262 → **190** | 206 / 609 / 79 |
| Edited HSQC | 408 → **417** | 706 → **721** | 1326 → **920** | 311 / 484 / 99 |
| No types | 229 → **237** | 517 → **542** | 2376 → **982** | 459 / 285 / 150 |

How to run it:
1. Build each filled table with
   `arise_self_train_shifts --write-table <extract> <assigned_even.tsv> even <even.arst>`,
   and the same for odd.
2. Run the report with `ARISE_FILLED_TABLES=<even.arst>:<odd.arst>` set, pattern
   `'*NmrexpFilledTables*'` (about 14 minutes).

Source: PR #53.

**Size:** each filled table is 27.7 MB, or 16.3 MB gzip-compressed. That is inside the
40 MB budget.

**The shipped labels (2026-12-08):**
- **The run:** workflow run 48103500917 (commit `1a27625`), base "all" (33,789 nmrshiftdb2
  records), 2 passes. It kept 677,851 of 924,040 spectra and assigned 2,740,001 carbons.
- **Determinism:** the labels' data lines are identical to those of run 47758269096.
- **The committed file:** `data/nmrexp_13c_labels.tar.gz`, sha256 `af902506…c18d4b`,
  14.4 MB (63.9 MB unpacked).
- **The shipped table** (all of nmrshiftdb2, gaps filled from these labels): 32.2 MB,
  inside the 40 MB budget.
- **Checks:** no labelled molecule is an nmrshiftdb2 record, by ARISE's own whole-structure
  fingerprint (`NmrexpLabels.*`, `tests/predict/nmrexp_labels_test.cpp`).

**Scoring speed (2026-12-08):**
- **The case:** the benchmark case (C15H20O3, 9,989 cleaned candidates), run with
  `build/release/bench/arise_bench`; add `--table <file>` to score with the shipped table.
  Times are on the chemist's Mac (CI's runners are about 1.6 times faster).
- **Worst case (nothing confirmed but DEPT, every candidate scored):**
  - with `ShiftTable::find` by binary search and `nmr_equivalence` recomputed: 529 ms;
  - with lookups guided by the code's value: 522 ms;
  - with the carbon fit's equivalence classes reused: **331 ms**, or **353 ms** with the
    shipped 32 MB table.
- **Typical case (the true structure's groups confirmed, 461 survivors):** 16 ms (19 ms
  with the shipped table).
- **Result:** every score is unchanged.

**Scoring speed, second pass (2026-12-09).** CI measured the worst case above at 219 ms
native and **393 ms in wasm** (GitHub Actions run 48234934164, `benchmark` job), over the
0.3 s budget; the `--budget-ms 300` guard checks only the pruning total, so it passed.
- **Changes, all with unchanged results:**
  - the ring and aromaticity work is done once per candidate and shared by the carbon fit
    and the scoring (`chem::Perception`);
  - `ShiftTable::find` searches one bucket of about 8 codes;
  - smallest ring sizes take one search per ring bond;
  - the ring search stops walks that cannot close a ring in time;
  - fewer memory allocations.
- **Checks:** a fingerprint of every sphere code (radius 0 to 6) of all 9,989 candidates,
  recorded before the change (`BenchmarkReference.SphereCodesOfEveryCandidateMatchTheRecordedFingerprint`),
  plus the equivalence snapshot and the score tests.
- **Worst case, the chemist's Mac:** native 331 → **178 ms** (186 ms with the shipped table);
  wasm under Node **190 ms** (it was about 1.4 times native before the sharing). The
  benchmark's pruning stage now keeps every kept candidate's perception for the scoring
  stage, which adds about 15 ms to its native pruning total; the pipeline keeps one at a
  time.
- **CI (GitHub Actions run 48241402457, `benchmark` job, medians of 5 runs):** worst case
  native 219 → **132 ms**, wasm 393 → **163 ms** (no-DEPT case 134 ms native, 177 ms wasm),
  inside the 0.3 s budget. Pruning totals stay inside the 300 ms guard (157 ms native,
  197 ms wasm).
- **Guard (the chemist's decision, 2026-12-09):** CI's `benchmark (300 ms guard)` job now
  also runs `--score-budget-ms 300`, so it fails when the slowest scenario's median scoring
  time is over 0.3 s, natively or in wasm.

**Decision (the chemist, 2026-12-08).** P3 ships: the shipped 13C table is nmrshiftdb2
with its gaps filled from NMRexp. P3b, a small neural network trained by ARISE, is shelved
(ADR 0004, Amendments); P4 is next.

## PubChem snapshots: survey (2026-12-10)

**Why.** Future CLI users need PubChem candidate lists without waiting for a live search
each time (the chemist's plan, 2026-12-09). Snapshots are to be stored as release assets,
not in git. This survey measures what they would cost and save, before choosing which
formulas get one.

**How.** Workflow run 48473040797 (`.github/workflows/survey-pubchem.yml`, commit `a525210`,
35 minutes on GitHub Actions) ran `scripts/survey_pubchem.py`:
- `counts`: every formula of the nmrshiftdb2 13C extract (11,124 formulas, 33,789
  records), with its compound count in PubChem's bulk `CID-Mass.gz`;
- `timing`: 200 formulas with at least 10 extract records, picked by a fixed hash of the
  formula, each searched live 3 times (1 s apart) with the same search the web page uses.

The three tables are in `docs/data/pubchem_survey/`, each with its source in its header.

**Live search speed (600 searches, 200 formulas):**
- Median **2.0 s** per search, 90th percentile 3.7 s; 13 of 600 took over 5 s, the slowest
  16.6 s.
- Bigger answers take longer: median 1.3 s under 1,000 rows, 1.9 s for 1,000–5,000,
  3.0 s for 5,000–20,000, 5.7 s above 20,000.
- Every search answered, and each formula gave the same number of rows on all 3 tries.
- The live answer had a few more rows than the bulk file for 171 of the 200 formulas
  (median 3 more), so the bulk counts are a slightly older picture of PubChem.

**Snapshot size.** The live answers average 38.9 bytes per row, and 9.8 bytes per row after
`gzip -9` (4.0 times smaller). The largest sampled answer is 325 KB gzipped, the median
28 KB. Estimated total size of the gzipped snapshots, by how many extract records a formula
needs (compound counts from `CID-Mass.gz`, times 9.8 bytes; formulas with fewer than 10
records were not sampled, so their bytes per row are assumed to be the same):

| Rule: formulas with at least | Formulas | Extract records covered | PubChem compounds | Gzipped size |
|---|---|---|---|---|
| 1 record (every formula) | 11,124 | 33,789 (100%) | 20.6 million | about 201 MB |
| 2 records | 4,787 | 27,452 (81%) | 13.6 million | about 133 MB |
| 3 records | 2,924 | 23,726 (70%) | 9.9 million | about 97 MB |
| 5 records | 1,600 | 19,227 (57%) | 6.4 million | about 63 MB |
| 10 records | 673 | 13,303 (39%) | 3.1 million | about 30 MB |
| 20 records | 226 | 7,438 (22%) | 1.0 million | about 10 MB |

**Not measured in the survey:** how long a snapshot takes to download from a GitHub
release, which is the other half of the speed-up. It was measured once the release existed;
see "Release and download" below.

**Decision (the chemist, 2026-12-10).** Snapshots cover every formula with at least 2
records in the extract: 4,787 formulas, 81% of its records. They are built by
`.github/workflows/build-pubchem-snapshots.yml` (`scripts/build_pubchem_snapshots.py`) and
published as release files. A GitHub release holds at most 1,000 files, so the answers are
bundled into 256 tar files by the first two hex digits of sha256(formula), with a manifest
naming each formula's tar file, rows, sha256, query time and URL.

**Snapshot build (2026-12-10).** Workflow run 48489502968
(`.github/workflows/build-pubchem-snapshots.yml`, commit `8d8c86a`) fetched PubChem's live
formula search for all 4,787 chosen formulas in 4 parts side by side. It took 55 minutes in
all: 48–53 minutes per part, plus 2 minutes of packing. The queries ran from 06:42 to
07:35 UTC.
- **Output:** 256 tar files (143.5 MB in all; 0.11–1.47 MB each, median 0.50 MB), plus a
  1.1 MB manifest and `SHA256SUMS`. That is 258 files, inside a release's limit of 1,000.
- **Rows:** 13,618,635 in all; median 842 per formula, largest 49,780.
- **Checks on the downloaded artifact** (by hand, apart from the build's own checks):
  - every checksum in `SHA256SUMS` matches;
  - the manifest lists exactly the 4,787 chosen formulas, each once;
  - every snapshot unpacks to the bytes and sha256 its manifest line records;
  - every answer starts with PubChem's CSV header and has at least one row.
- **Against the bulk file:** every formula has at least as many rows as `CID-Mass.gz` has
  compounds (median 1 more, at most 93 more). The live search is newer than the bulk file.

**Release and download (2026-12-10).** The 258 files are published as the release
`pubchem-snapshots-2026-12-10`
(https://github.com/csraio/ARISE/releases/tag/pubchem-snapshots-2026-12-10; release notes
state the contents, query window, build run and PubChem's terms).
- **Upload:** uploading all files at once hit GitHub's secondary rate limit, and GitHub
  discarded the half-made release. Uploading one file at a time into a draft, 2 s apart,
  succeeded with no retries. Each file's sha256 as GitHub records it matches the verified
  artifact, for all 258 files.
- **Download time:** each file was fetched 3 times without logging in, with
  `curl -sS -L -o <file> -w '%{size_download} %{time_total}\n' <release URL>/<file>`, from the
  chemist's computer (one network, one afternoon; another network will differ).
  Every download matched the local copy byte for byte.

  | File | Size | Times (s) |
  |---|---|---|
  | manifest | 1.12 MB | 1.22, 0.46, 0.58 |
  | largest tar (`3d`) | 1.47 MB | 0.74, 0.56, 0.57 |
  | median-size tar (`da`) | 0.50 MB | 0.50, 0.32, 0.32 |
  | smallest tar (`22`) | 0.11 MB | 0.42, 0.25, 0.35 |

  One tar file holds a formula's whole answer, so a covered formula needs one download of
  0.25–0.74 s, against a median of 2.0 s (90th percentile 3.7 s) for the live search in the
  survey above. The manifest is needed only to look up rows and checksums; the tar file's
  name follows from sha256(formula) alone.
- **Not usable from the web page as is:** neither `github.com`'s redirect nor the file
  server it points to (`release-assets.githubusercontent.com`) sends an
  `Access-Control-Allow-Origin` header (checked with `curl -I -L -H 'Origin: …'`), so a
  browser page on another site may not read the files. The CLI and other programs can.
  Serving snapshots to the web client needs another host; that choice is left for B2.

