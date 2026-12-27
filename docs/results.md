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
| BMRB 13C/HSQC cases | built 2026-11-05 from api.bmrb.io, 694 cases | `tests/data/reference/bmrb_*.tsv`, `BMRB_NOTICE.md`; HSQC-vs-1D results in `docs/data/hsqc_offsets/`; P4 ranking per case in `docs/data/p4_ranking/`; P5 HMBC ranking per case in `docs/data/p5_hmbc/` |
| P2 tuning candidates | 114 records, 8 formulas (PR #43) | `tests/data/reference/nmrshiftdb2_pubchem_matches.tsv` and fixtures |
| COCONUT 2.0 natural products | Zenodo record 13897048 v3 (2024-10), `coconut-10-2024.csv.zip`, MD5 `1d49f92a…7307` | downloaded by `.github/workflows/coconut-coverage.yml`; results in `docs/data/coconut_coverage/` |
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

## COCONUT coverage: where the 13C table is weak for natural products (2026-12-10)

The method, the hypotheses and their decision rules were written down before any result
(`docs/methods/coconut_coverage.md`); two additions made after the first results are
listed in its "Changes" log. Run 48608312634 (`.github/workflows/coconut-coverage.yml` on
branch `fix/coconut-stereo-count`, commit `a1ea097`, 27 minutes); its summary, gap list and
the tables' sha256 are in `docs/data/coconut_coverage/`. An earlier run (48600841018) gave
the same pre-stated rows byte for byte; the first attempt (48598026881) stopped before any
result (see the method's "Changes").

**Inputs.** COCONUT's 695,133 rows gave 472,526 distinct structures as ARISE sees them:
- 4 unreadable by RDKit;
- 15,403 out of ARISE's scope (charged, several fragments or radicals);
- 207,200 stereoisomers or duplicates merged into another structure.

ARISE read every structure. 6,654 are already in the nmrshiftdb2 extract and 5,708 among
the NMRexp-labelled molecules; 460,071 unseen structures have carbons. The held-out
comparison set (`heldout-even`) has 14,172 nmrshiftdb2 structures, all of 1–25 heavy atoms.

**Measure.** A carbon is *weak* when the table matches its surroundings only out to 2 bonds
or less, or not at all. On nmrshiftdb2 molecules such carbons were predicted with mean
errors of 2.5 ppm (2 bonds) to 19 ppm (none), against 0.76 ppm at 4 bonds (P1 above).
Shares are of carbons, with 95% bootstrap intervals over molecules.

**Positive control.** For the COCONUT structures already in nmrshiftdb2, the shipped table
matches 96.95% [96.60, 97.27] of carbons out to 4 bonds, and only 2.14% [1.91, 2.40] are
weak: the measurement sees the coverage that is there.

**H1, supported.** Natural products have more weak carbons than new molecules like the
training data, measured with the same even-half table:

| Unseen structures, even-half table | Molecules | Weak carbons, % [95% CI] |
|---|---|---|
| COCONUT, all sizes | 460,071 | 53.71 [53.60, 53.82] |
| COCONUT, 1–25 heavy atoms | 142,200 | 55.23 [55.09, 55.37] |
| nmrshiftdb2 held out (1–25 heavy atoms) | 14,172 | 41.08 [40.61, 41.52] |

The intervals do not overlap, also at matched size: H1's rule is met.

**H2, supported.** Within each heavy-atom stratum, the weak share rises with ring count
and with stereocentre count (COCONUT, unseen, even-half table; lowest → highest bin):

| Heavy atoms | Rings 0 | Most rings | Stereocentres 0 | 11+ stereocentres |
|---|---|---|---|---|
| 1–25 | 29.2 [28.7, 29.6] | 6–7: 77.9 [76.9, 78.9] | 42.3 [42.1, 42.4] | 86.5 [83.0, 90.2] |
| 26–40 | 18.4 [17.9, 19.0] | 8–10: 82.3 [81.5, 83.0] | 42.5 [42.3, 42.6] | 82.3 [82.0, 82.6] |
| 41–60 | 9.1 [8.9, 9.3] | 11+: 86.1 [85.3, 86.8] | 44.4 [43.3, 45.5] | 75.7 [75.4, 75.9] |
| 61+ | 10.3 [10.2, 10.5] | 11+: 83.2 [82.9, 83.4] | 37.2 [34.3, 39.9] | 74.1 [73.9, 74.4] |

(For 1–25 heavy atoms the "most rings" column shows 6–7 rings: the 8–10 bin has 83
molecules, 95.0% [92.8, 96.9], and 11+ has one; for 26–40 heavy atoms, 11+ has 10 molecules,
81.0% [70.1, 91.6].) Across consecutive bins the share rises
in 28 of 32 ring steps and 14 of 16 stereocentre steps, and the end bins' intervals never
overlap: H2's rule is met. The exceptions are dips with 1–2 stereocentres at 41+ heavy
atoms (20.4% and 10.2% weak; 18,460 and 18,718 molecules) and small dips at 4–5 rings for
41+ heavy atoms. Stereocentres stand for whatever comes with them; the codes do not see
stereochemistry (method, section 8).

**Two findings the hypotheses did not anticipate.**
- **Rings alone do not explain it.** In the held-out nmrshiftdb2 set, the weak share hardly
  changes with ring count (39.1–44.6% for 0–4 rings, 1–25 heavy atoms), while in COCONUT it
  climbs from 29% to 78% over the same sizes. So rings themselves are not the problem: the
  table lacks the ring systems natural products have.
- **Ring-free natural products are covered better** than held-out molecules: 29.2%
  [28.7, 29.6] weak against 42.2% [40.7, 43.6] for ring-free held-out molecules at 1–25
  heavy atoms.

**What users get.** With the shipped table (all of nmrshiftdb2, gaps filled from NMRexp),
51.74% [51.64, 51.84] of carbons in unseen COCONUT structures are weak, and 98.1% of those
molecules have at least one weak carbon. Training on all records instead of half lowers
the weak share by only 2 points.

**The gaps are a long tail.** Each weak carbon has one first missing surrounding (the code
one bond wider than its match). The 20 most widespread account for 3.5% of the 6,744,408
weak carbons, and all 1,672 weak gaps among the 2,000 most widespread missing surroundings
for 23.0% (`gaps_shipped.tsv`, which shows each with an example fragment). No small set of
additions would close them.

**What this means (a stated limitation).** For natural products, and above all those with
several rings or stereocentres, ARISE's 13C predictions rest on narrower matches than for
the molecules it was trained on, so its ranking should be trusted less there. This is
coverage, not accuracy: the error at each radius was measured on nmrshiftdb2 molecules,
not natural products. It motivates two next steps:
1. a natural-product benchmark with measured spectra, to measure accuracy and ranking
   there directly;
2. more natural-product training data: the long tail means broad spectra are needed, not
   a few targeted additions.

## P4: HSQC coordinates vs 1D peaks (2026-12-11)

**How far an HSQC cross peak's coordinates lie from the same atoms' 1D 1H and 13C peaks**,
in the same sample, matched by BMRB's own assignments (no shift is used to match). Data: the
BMRB reference lists (built 2026-11-05; 694 samples, 4,798 cross peaks; 4,375 matched on the
13C axis and 3,948 on the 1H axis). Method: `docs/methods/hsqc_offsets.md`. Descriptive: the
headline numbers were first seen in an exploratory pass the same day, and the method was then
fixed (it says so). 95% intervals are a bootstrap over samples (seed 20261211, 2,000
resamples).

**|HSQC − 1D|, all matched cross peaks:**

| Axis | Median | 90th pct | 95th pct | Within | Within | Gross |
|---|---|---|---|---|---|---|
| 13C | 0.085 [0.074, 0.096] | 0.454 [0.423, 0.505] | 0.579 [0.531, 0.852] | 0.1 ppm: 54.7% | 0.5 ppm: 92.0% | > 5 ppm: 0.8% |
| 1H | 0.006 [0.005, 0.007] | 0.078 [0.054, 0.100] | 0.180 [0.132, 0.244] | 0.01 ppm: 59.8% | 0.1 ppm: 91.8% | > 0.5 ppm: 1.5% |

**Much of the 13C gap is one constant shift per sample.** Per sample (at least 3 gaps within
the gross limits), the constant shift is the median of its signed gaps:

| Axis | Samples | Typical constant shift, median [90th pct] | Signed median (HSQC − 1D) | Left after removing it: median [90th pct] |
|---|---|---|---|---|
| 13C | 559 | 0.089 [0.372] | −0.046 [−0.060, −0.033] | 0.031 [0.197] |
| 1H | 541 | 0.004 [0.027] | +0.0015 [+0.0010, +0.0025] | 0.002 [0.042] |

The residual is biased low for samples with few peaks (the method's limitation 3).

**By solvent (13C):** the CDCl3 samples, the closest here to typical organic work, have about
twice the gap of the D2O samples.

| Solvent | Samples | Median gap | 90th pct | Typical constant shift | Left after removing it (median) |
|---|---|---|---|---|---|
| D2O | 461 | 0.057 [0.050, 0.067] | 0.398 | 0.066 | 0.019 |
| CDCl3 | 135 | 0.162 [0.135, 0.200] | 0.520 | 0.139 | 0.065 |
| other | 82 | 0.091 [0.070, 0.123] | 0.488 | 0.073 | 0.044 |

On the 1H axis the solvents differ little (median gap 0.004–0.007 ppm).

**What this means for P4.** HSQC pairing should allow roughly 0.5 ppm on the 13C axis and
0.1–0.2 ppm on the 1H axis to keep about 90–95% of real cross peaks. Estimating one constant
13C shift per sample would cut the typical 13C gap by about two thirds (0.085 → 0.031 ppm);
whether that improves ranking is for P4 to measure. Limits: mostly metabolites in D2O, and
the lists cannot say why a gap arises (`docs/methods/hsqc_offsets.md`, section 6).

Source: `scripts/measure_hsqc_offsets.py`, all values in `docs/data/hsqc_offsets/summary.tsv`
(152 rows, every group and statistic with its interval). Reproduce with the commands in the
method's section 7 (about a minute, standard-library Python).

## P4 part A: the 1H shift table (2026-12-11)

**The 13C table machinery, trained on assigned 1H shifts** (each carbon labelled with the
mean 1H shift of its hydrogens; `tests/data/reference/nmrshiftdb2_1h_all.tsv`, 12,720
records). Method and hypotheses fixed beforehand: `docs/methods/p4_hsqc.md`, part A. Trained
on the even-ID records (6,408), tested on the odd-ID records whose structure no even-ID
record shares (6,134; 178 left out).

| | Carbons predicted | MAE (ppm) | Median | 90th pct |
|---|---|---|---|---|
| Table, defaults (radius 4, min molecules 1) | 32,643 / 32,656 | 0.260 | 0.115 | 0.668 |
| Baseline: radius 0 only | 32,643 / 32,656 | 0.785 | 0.62 | 1.84 |

The defaults are the method's rule applied to the grid (radius 3–8 × minimum molecules 1–3):
radius 3 was 0.263 ppm and radius 5–8 within 0.0002 ppm of radius 4. Requiring 2 or 3
molecules raised the MAE to 0.291 and 0.309 ppm, as for 13C.

**By widest matched radius** (part B's expected 1H errors):

| Radius | 0 | 1 | 2 | 3 | 4 |
|---|---|---|---|---|---|
| Carbons | 1,078 | 6,571 | 8,688 | 6,585 | 9,721 |
| MAE (ppm) | 1.055 | 0.497 | 0.240 | 0.170 | 0.090 |

**Hypotheses.** A-H1 (the table beats the radius-0 baseline): holds, 0.260 vs 0.785 ppm.
A-H2 (the error falls with each wider radius): holds.

**Size.** Built from all 12,720 records up to radius 4: 1,943,992 bytes. With the shipped
13C table (32,165,812 bytes) that is 34.1 MB, within the 40 MB download budget.

Limits (the method's A6): half the records train; the extract mixes solvents; a carbon's
label is the mean over its hydrogens.

Source: `ProtonShiftHoldout.PredictsTheOddIdsAndBeatsTheRadiusZeroBaseline`
(`tests/predict/proton_holdout_test.cpp`; about 4 s in the release build):

    build/release/tests/predict/arise_predict_tests --gtest_filter='ProtonShiftHoldout.*'

## P4 part C: ranking with 13C and HSQC together (2026-12-12)

Method, hypotheses and every detail of the run fixed beforehand: `docs/methods/p4_hsqc.md`,
part C (before the real run the report was run only in a mode that prints counts, never a
rank). Workflow run 49026599493 (`.github/workflows/p4-hsqc-ranking.yml`, started by the
`run-p4-ranking` label on PR #69, merge commit `6ba9713`; the report took 82 s). Candidates:
the snapshot release `pubchem-snapshots-2026-12-10`, every file checked against its sha256.
The report and every case's ranks are in `docs/data/p4_ranking/`.

**Cases.** Of BMRB's 694 cases, 551 were ranked: 292 tuning (odd entries) and 259 held out
(even entries). Not ranked: 131 whose formula has no snapshot, 6 without a 13C list, 6
whose true structure is not among the cleaned candidates. The tables leave out the 1,299
13C and 793 1H extract records that have a BMRB structure. 13C peaks carry no DEPT types.

Every rank below is the true structure's worst-case rank among its formula's candidates,
ordered by the carbon-fit tier, then the score. Shown as median / 90th percentile / worst;
ranked first; in the top 10.

**Tuning half (292 cases).** w and the variant are chosen here by the method's rule:

| Ordering | B1 (no 13C offset) | B2 (13C offset fitted) |
|---|---|---|
| Tier alone | 712 / 3843 / 14099; 0; 4 | |
| 13C alone | 28 / 291 / 3478; 29; 111 | |
| HSQC alone | 21 / 271 / 3211; 39; 109 | 16 / 192 / 3208; 58; 131 |
| 13C + 0.5 × HSQC | 21 / 209 / 3065; 40; 117 | 20 / 190 / 2426; 36; 123 |
| 13C + 1 × HSQC | 21 / 183 / 3024; 42; 118 | 16 / 157 / 2149; 47; 123 |
| 13C + 2 × HSQC | 20 / 197 / 3045; 44; 114 | **15 / 146 / 1982; 57; 132** |

Chosen: **13C + 2 × HSQC, B2** (lowest median rank).

**Held-out half (259 cases), scored once with that choice:**

| Ordering | Median / p90 / worst | First | Top 10 |
|---|---|---|---|
| Tier alone (no prediction) | 552 / 3255 / 7872 | 0 | 6 |
| 13C alone | 29 / 471 / 4891 | 25 | 97 |
| HSQC alone, B2 | 15 / 260 / 4890 | 40 | 110 |
| **13C + 2 × HSQC, B2** | **15 / 208 / 4890** | **35** | **110** |

**Hypotheses.**
- **C-H1** (13C plus HSQC beats 13C alone): **holds**. The median rank falls from 29 to 15, and
  10 more cases are ranked first (35 against 25). Case by case: 158 better, 28 the same, 73
  worse.
- **C-H2** (the HSQC alone carries information of its own): **holds**. Case by case against the
  tier alone: 258 better, 1 the same, 0 worse.

A two-sided exact sign test on the paired counts (ties dropped) was not stated beforehand and
is given only as a description: p = 2.3 × 10⁻⁸ for C-H1 and 4 × 10⁻⁷⁸ for C-H2.

**C-H2 re-analysed with mid-ranks (2026-12-13, after the results were seen).** The C-H2
count above could not show a single "worse": with worst-case ranks a second sort key can only
lift the true structure, so its 0 worse was guaranteed by construction (found while writing
P5's method; `docs/methods/p4_hsqc.md`, Changes). The figures above stay as they were run. As a
corrected description, not a confirmation (the held-out half had been seen), both orderings
were re-ranked with **mid-ranks**, where tied candidates share the middle place:
- **BMRB held-out half (259), tier alone → HSQC alone, B2: 249 better, 0 the same, 10 worse**
  (two-sided exact sign test p = 7 × 10⁻⁶¹; the worst-case count was 258, 1, 0).
- **Secondary set (217), the same comparison: 212 better, 0 the same, 5 worse** (p = 4 × 10⁻⁵⁶;
  the worst-case count, never reported above, was 217, 0, 0).

So the HSQC alone does carry information of its own: the true structure lands above the
middle of its carbon-fit tier in 96% of BMRB cases. The 10 cases where it lands below are
the honest "worse" the original count could not show. Reruns: workflow runs 49192082636
(part C) and 49192104407 (C2), PR #79. Every worst-case rank they wrote is identical to the
published files; `docs/data/p4_ranking*/cases.tsv` now carry three mid-rank columns at the
end, and each folder's `report_ch2_reanalysis.txt` is the rerun's report.

**Seen in the results, not tested by the method:**
- **B2 (fitting one 13C offset per sample) helps at every w,** as `hsqc_offsets.md` led to
  expect: BMRB's samples are mostly in D2O, where HSQC and 1D 13C coordinates differ by a
  near-constant shift.
- **w = 2 is the edge of the grid** the method fixed, so a larger weight might rank better.
  Trying one now would tune on results already seen; it is left as a question for new data.
- **On the held-out half, the HSQC alone ranks about as well as the combination:** the same
  median and top 10, with 5 more ranked first. The combination has the shorter tail (90th
  percentile 208 against 260).
- **The worst cases barely move** (4,891 to 4,890): when 13C fails badly, the HSQC fails with it.

**Secondary set: P2b with HSQC rebuilt from assignments** (217 of 894 records ranked; 628 have
no 1H record, 49 lack a 1H shift on a carbon with hydrogens). Two-fold tables, 13C peaks
without types, scored with the BMRB choice (13C + 2 × HSQC, B2):

| Ordering | Median / p90 / worst | First | Top 10 |
|---|---|---|---|
| Tier alone | 917 / 3327 / 10062 | 0 | 2 |
| 13C alone | 12 / 161 / 452 | 42 | 100 |
| HSQC alone, B2 | 13 / 150 / 2308 | 43 | 97 |
| 13C + 2 × HSQC, B2 | 9 / 120 / 1535 | 62 | 115 |

Case by case, 13C alone → combined: 112 better, 30 the same, 75 worse (sign test, described
only: p = 0.008). Rebuilt HSQC has none of the real gaps, so this is an upper bound. Its worst
case gets worse (452 to 1535), and the per-record count of worse rankings is large in both
sets. So the HSQC sometimes misleads, and its weight is not free.

**Limits** (the method's): BMRB is mostly metabolites in D2O; only formulas with snapshots
were scored; the 13C peaks carry no DEPT types, which a chemist with DEPT would add.

Source: `CarbonFitReference.DISABLED_HsqcRankingPartC`
(`tests/filter/carbon_fit_reference_test.cpp`); to rerun, start the workflow, or locally with
the release unpacked:

    ARISE_SNAPSHOT_DIR=<dir> build/release/tests/filter/arise_filter_tests \
      --gtest_also_run_disabled_tests --gtest_filter='*HsqcRankingPartC*'

**In the engine (2026-12-12).** `pipeline::rank` with a 13C and a 1H table orders candidates
by tier, then 13C score + 2 × HSQC score with variant B2 (`pipeline::kHsqcWeight`,
`pipeline::hsqc_options`), whenever the chemist enters an HSQC. The page takes the HSQC as a pasted list, a CSV file
or a table, and shows each candidate's HSQC score and its cross-peak pairing next to the 13C
one; a saved record (version 4) keeps the HSQC and the 1H table's fingerprint. The web build ships the 1H
table as `data/proton_shifts.arst`, written by `arise_self_train_shifts
--write-extract-table` from all 12,720 records up to radius 4: 1,943,992 bytes, the size
measured above (sha256 `1b02bb6b…3bb43`). With the 13C table that is 34.1 MB, inside the
40 MB budget.

The page's 13C table is nmrshiftdb2 with its gaps filled from NMRexp (P3), while part C used
nmrshiftdb2 alone. Part C2 (next section) measures the page's own configuration: the tuning
half chooses the same weight and variant with the filled table.

## P4 part C2: part C with the shipped 13C table (2026-12-13)

Method fixed beforehand: `docs/methods/p4_hsqc.md`, part C2 (committed in `812bb23` before any
C2 result; before the real run the report was run only in the counts-only mode, on Actions
and locally). Part C's results had been seen, so the held-out numbers here **describe** what
the page does; they do not confirm the weight. Workflow run 49074678413
(`.github/workflows/p4-hsqc-ranking.yml`, dispatched with `report=part-c2` on branch
`feat/p4-filled-table-ranking`, commit `4f7433f`; the report took 101 s). Same snapshot release,
cases, split and grid as part C. The report and every case's ranks are in
`docs/data/p4_ranking_shipped/`.

**The 13C table** is built like the shipped one: the nmrshiftdb2 extract, its gaps filled
from the 677,851 NMRexp labels. Left out: 1,299 extract records and 58 NMRexp labels whose
structure is a BMRB case's. The 1H table is part C's. The same 551 cases were ranked (292
tuning, 259 held out), with the same cases left out as in part C.

**Tuning half (292 cases)**, median / 90th percentile / worst; first; top 10:

| Ordering | B1 (no 13C offset) | B2 (13C offset fitted) |
|---|---|---|
| 13C alone | 23 / 278 / 3208; 40; 115 | (no HSQC) |
| HSQC alone | 20 / 240 / 3208; 42; 113 | 14 / 195 / 3208; 65; 134 |
| 13C + 0.5 × HSQC | 20 / 168 / 1906; 48; 122 | 16 / 150 / 1252; 47; 132 |
| 13C + 1 × HSQC | 18 / 163 / 1796; 47; 123 | 13 / 138 / 1143; 51; 134 |
| **13C + 2 × HSQC** | 19 / 159 / 1892; 45; 121 | **13 / 138 / 1117; 57; 138** |

The rule chooses **13C + 2 × HSQC, B2**, as in part C.

**Held-out half (259 cases)**, with part C's figures beside them:

| Ordering | C2 (filled table) | Part C (nmrshiftdb2 only) |
|---|---|---|
| Tier alone | 552 / 3255 / 7872; 0; 6 | 552 / 3255 / 7872; 0; 6 |
| 13C alone | 21 / 407 / 4890; 30; 103 | 29 / 471 / 4891; 25; 97 |
| HSQC alone, B2 | 13 / 206 / 4890; 42; 112 | 15 / 260 / 4890; 40; 110 |
| **13C + 2 × HSQC, B2** | **15 / 164 / 4890; 36; 113** | 15 / 208 / 4890; 35; 110 |

Case by case, C2 against part C on the held-out half:
- 13C + 2 × HSQC, B2: **143 better, 90 the same, 26 worse**;
- 13C alone: 170 better, 64 the same, 25 worse.

Within C2, 13C alone → combined: 150 better, 30 the same, 79 worse (part C: 158, 28, 73).

C-H2 with mid-ranks (the re-analysis under part C, after the results were seen): tier alone →
HSQC alone, B2, 249 better, 0 the same, 10 worse (p = 7 × 10⁻⁶¹). The counts match part C's;
the cases' mid-ranks do not (155 of the 259 differ). All but two cases fall on the same side
of the middle in both; those two swap sides in opposite directions, so the counts are equal.

**Expectations.**
- **C2-E1** (the tuning half chooses 13C + 2 × HSQC, B2 again): **as expected.** 1 × HSQC with
  B2 has the same median (13); the rule's tie-break, more cases ranked first, picks 2 × (57
  against 51).
- **C2-E2** (on the held-out half, 13C alone and the combination rank at least as well as with
  part C's table): **as expected.** 13C alone improves throughout (median 29 → 21). The
  combination keeps its median (15) and gains in the tail (90th percentile 208 → 164) and at
  the top (first 35 → 36, top 10 110 → 113).

Two-sided exact sign tests on the paired counts (ties dropped), not stated beforehand and given
only as a description: p = 9 × 10⁻²¹ (combined, C2 against part C), 1 × 10⁻²⁷ (13C alone, C2
against part C), 3 × 10⁻⁶ (within C2, 13C alone → combined).

**What this means for the page.** The page's configuration (the filled 13C table, w = 2, B2)
ranks the held-out cases at least as well as part C's, and better in the tail. These cases
were seen before, so this is a description; a new weight would still need new data
(`docs/future_work.md`). The worst case is unchanged (4,890): when 13C fails badly the HSQC
fails with it.

**Limits:** part C's (BMRB is mostly metabolites in D2O; only formulas with snapshots; 13C
peaks without DEPT types), and part C's secondary set was not repeated.

Source: `CarbonFitReference.DISABLED_HsqcRankingShippedTable`
(`tests/filter/carbon_fit_reference_test.cpp`); to rerun, dispatch the workflow with
`report=part-c2` (or add the `run-p4-shipped-table` label to a PR), or locally with the release
unpacked:

    ARISE_SNAPSHOT_DIR=<dir> build/release/tests/filter/arise_filter_tests \
      --gtest_also_run_disabled_tests --gtest_filter='*HsqcRankingShippedTable*'

## P5 part A: how many bonds real HMBC cross peaks span (2026-12-13)

Method fixed beforehand: `docs/methods/p5_hmbc.md`, part A (committed in `7e95d72` before any
HMBC list was extracted; its two later changes are listed under "Changes" there). Data:
- **BMRB:** the HMBC lists of the current BMRB cases, `tests/data/reference/bmrb_hmbc.tsv`
  (`scripts/build_bmrb_reference.py --hmbc`, from the builder's cache of the same entries; every
  rebuilt case row equals `bmrb_cases.tsv`). 180 of the 694 cases have one: 653 cross peaks,
  149 of them without assigned atoms.
- **nmrshiftdb2:** `tests/data/reference/nmrshiftdb2_hmbc.tsv`
  (`scripts/build_reference_sets.py --hmbc`, nmredata file sha256 `831a31e7…`). 102 records
  have a 1H-13C HMBC block; 42 in scope give 883 cross peaks with atoms on both sides (603
  cross peaks were left out for a label without atoms, 23 records were out of scope).

Bonds are counted by `chem::bond_distances` (new; it agrees with RDKit on every atom pair of
the 5,513 oracle molecules, `Reference.BondDistancesMatchRdkit`). A cross peak's bond count is
1 + the shortest path from the atom its H sits on to its carbon, the smallest over the atoms
of an ambiguous assignment. Shares with 95% Wilson intervals:

| Bonds | BMRB, H on carbon (504) | nmrshiftdb2, H on carbon (862) | nmrshiftdb2, H on O or N (21) |
|---|---|---|---|
| 1 | 6 (1.2%, 0.5–2.6) | 20 (2.3%, 1.5–3.6) | 0 (0–15.5) |
| 2 | 151 (30.0%, 26.1–34.1) | 317 (36.8%, 33.6–40.0) | 8 (38.1%, 20.8–59.1) |
| 3 | 333 (66.1%, 61.8–70.1) | 497 (57.7%, 54.3–60.9) | 12 (57.1%, 36.5–75.5) |
| 4 | 11 (2.2%, 1.2–3.9) | 23 (2.7%, 1.8–4.0) | 1 (4.8%, 0.8–22.7) |
| 5 or more | 3 (0.6%, 0.2–1.7) | 5 (0.6%, 0.2–1.4) | 0 (0–15.5) |

Ambiguous assignments (an axis assigned to several atoms): 94 BMRB and 90 nmrshiftdb2 cross
peaks. BMRB has no cross peak from H on O or N (its samples are mostly in D2O).

**Expectations.**
- **A-E1** (at least 90% of BMRB's cross peaks with H on carbon span 2 or 3 bonds): **as
  expected**, 96.0% (484 of 504); nmrshiftdb2 94.4% (814 of 862).
- **A-E2** (4-bond peaks under 10%, 5 or more under 1%): **as expected** in both sources,
  though the upper 95% bound for 5 or more bonds reaches 1.7% on BMRB.

**What part B takes from this, by the method's rules:**
- **One-bond peaks stay unexplained:** they are 1.2% of BMRB's peaks, not over the method's 2%.
- **Tolerances** (each the 95th percentile below, rounded up to the next 0.01 ppm):
  **tol_C = 0.72 ppm**, **tol_H = 0.12 ppm**.

| BMRB HMBC coordinate to the nearest… | Cross peaks | Median | p90 | p95 |
|---|---|---|---|---|
| 1D 13C peak of the same sample | 501 | 0.105 | 0.501 | 0.714 |
| HSQC 1H coordinate of the same sample | 502 | 0.006 | 0.064 | 0.119 |

The gaps leave out 2 spectra (151 cross peaks) with a list ARISE's readers reject: folate
(bmse000299), whose HSQC list has its 1H and 13C columns swapped, and bmse000494, whose HMBC
list has a 1H coordinate of 989 ppm. That rule was added after the first run showed a 1H p95
of 29 ppm (the method's "Changes").

**Found on the way: swapped HSQC lists in the BMRB reference.** Nine BMRB cases have an HSQC
list whose 1H coordinates lie outside ARISE's 1H window; in the three checked (bmse000227,
bmse000247, bmse000262) every cross peak has its 1H and 13C values swapped. The page would
refuse these lists, but P4 part C and C2 ranked those three cases with them (two tuning, one
held out).

**P4 without them (the chemist's request, 2026-12-13).** A case's rank depends only on its own
spectra and its formula's candidates, so leaving cases out changes no other case's rank. Both
reports were recomputed from their saved ranks (`docs/data/p4_ranking/cases.tsv` and
`docs/data/p4_ranking_shipped/cases.tsv`) with the reports' own definitions; with all cases
the recomputation reproduces the published figures exactly. Without the three cases (290
tuning, 258 held out):
- **The choice is unchanged:** the tuning half again picks 13C + 2 × HSQC, B2, in part C and C2.
- **Held out, the medians, ranked-first and top-10 counts are unchanged.** Only the 90th
  percentiles move: part C 13C alone 471 → 466, HSQC alone 260 → 251, combined 208 → 203; C2
  13C alone 407 → 406, HSQC alone 206 → 192, combined 164 → 162.
- **C-H1 is unchanged:** 158 better, 73 worse (part C) and 150 better, 79 worse (C2), the same
  sign-test p-values; the removed held-out case had tied.

So P4's conclusions stand. P5 part C applies the readers' rule to every list it reads.

**Limits.** One spectrum dominates BMRB: folate gives 148 of its 504 assigned cross peaks.
These are assigned peaks, which may leave out artefacts a chemist's raw peak pick would
include.

Source: `HmbcReference.PartABondCountsReport` (`tests/chem/hmbc_reference_test.cpp`), which
runs with the normal tests:

    build/dev/tests/chem/arise_chem_tests --gtest_filter='HmbcReference.*'

## P5 part C: ranking with 13C, HSQC and HMBC (2026-12-13)

Method fixed beforehand: `docs/methods/p5_hmbc.md`, part C (committed in `7e95d72` and
`37246ea`, before any HMBC result). Its last change, how C-H2 is tested and three smaller details,
was committed in `c2a0e12` before any part C result; before the real run the report was run only
in the counts-only mode (run 49166359051). Workflow run **49168161269**
(`.github/workflows/p5-hmbc-ranking.yml`, label `run-p5-ranking` on PR #78, branch
`feat/p5-hmbc-ranking`, commit `c2a0e12`; the report took 104 s). Snapshot release
`pubchem-snapshots-2026-12-10`. The report and every case's ranks are in `docs/data/p5_hmbc/`.

**Cases.**
- **BMRB:** 143 of the 694 cases ranked (73 tuning, 70 held out). Left out: 514 with no HMBC
  list, 34 with a formula without a snapshot, 2 whose true structure is not among the cleaned
  candidates, 1 without a 13C or HSQC list. Tables as shipped (P4 part C2), without BMRB
  structures.
- **nmrshiftdb2:** 34 of the 42 in-scope HMBC records ranked (19 tuning, 15 held out). Left
  out: 3 partly assigned, 2 without a matching 13C or 1H record, 2 with a formula without a
  snapshot, 1 whose true structure is not among the candidates. Two-fold tables, each without
  the set's structures; HSQC rebuilt from the assigned shifts; 13C peaks without types.

Ranks are worst case except in C-H2, which uses mid-ranks (method, "Changes").
Median / 90th percentile / worst; first; top 10.

**Tuning halves.** The base is 13C + 2 × HSQC with B2; v is the weight on HMBC, λ the cost of a
four-bond cross peak as a share of the cap.

| Ordering | BMRB (73) | nmrshiftdb2 (19) |
|---|---|---|
| Base | 19 / 179 / 1053; 15; 30 | 2 / 385 / 407; 9; 13 |
| HMBC alone, λ 0 | 22 / 473 / 1808; 17; 32 | 13 / 407 / 431; 3; 8 |
| HMBC alone, λ ½ | 35 / 476 / 1808; 14; 26 | 13 / 186 / 407; 4; 9 |
| HMBC alone, λ 1 | 35 / 460 / 1394; 14; 26 | 7 / 91 / 407; 7; 13 |
| Base + ½ HMBC, λ 0 | 21 / 178 / 840; 17; 32 | 3 / 156 / 407; 8; 14 |
| Base + ½ HMBC, λ ½ | **16 / 148 / 746; 16; 31** | 2 / 161 / 407; 9; 14 |
| Base + ½ HMBC, λ 1 | 23 / 147 / 732; 14; 32 | 1 / 167 / 407; 10; 15 |
| Base + 1 HMBC, λ 0 | 21 / 248 / 924; 17; 32 | 1 / 78 / 407; 10; 14 |
| Base + 1 HMBC, λ ½ | 25 / 221 / 783; 16; 30 | 1 / 81 / 407; 10; 15 |
| Base + 1 HMBC, λ 1 | 26 / 227 / 971; 15; 28 | **1 / 81 / 407; 11; 16** |
| Base + 2 HMBC, λ 0 | 22 / 460 / 1780; 17; 32 | 3 / 81 / 407; 7; 13 |
| Base + 2 HMBC, λ ½ | 26 / 313 / 1396; 15; 28 | 1 / 34 / 407; 10; 15 |
| Base + 2 HMBC, λ 1 | 33 / 323 / 1232; 14; 28 | 1 / 35 / 407; 11; 15 |

The rule (lowest median, then more ranked first, then smaller v, then smaller λ) chooses
**base + ½ × HMBC, λ ½** on BMRB and **base + 1 × HMBC, λ 1** on nmrshiftdb2.

**Held-out halves, scored once:**

| Ordering | BMRB (70) | nmrshiftdb2 (15) |
|---|---|---|
| Tier alone | 1075 / 4257 / 7872; 0; 0 | 2057 / 6078 / 6972; 0; 0 |
| Base | 20 / 203 / 498; 13; 29 | 4 / 152 / 170; 4; 10 |
| HMBC alone (chosen λ, ties by the base) | 20 / 856 / 3568; 13; 28 | 12 / 187 / 234; 3; 7 |
| **Base + chosen HMBC** | **11 / 224 / 913; 14; 34** | **2 / 35 / 56; 5; 10** |

**Hypotheses.** Two-sided exact sign tests on the paired counts (ties dropped), as the method
states.
- **C-H1** (base + HMBC ranks better than the base: a lower median, or the same median with
  more ranked first): **holds on both sets.**
  - BMRB: median 20 → 11, first 13 → 14, top 10 29 → 34. Case by case 35 better, 23 the same,
    12 worse (p = 0.0011).
  - nmrshiftdb2: median 4 → 2, first 4 → 5, 90th percentile 152 → 35. Case by case 7 better,
    4 the same, 4 worse (p = 0.55): the median rule is met, but 15 cases cannot show the
    case-by-case gain is more than chance.
- **C-H2** (HMBC alone carries information of its own; mid-ranks, tier alone → HMBC alone at
  the chosen λ): **holds on both sets.** BMRB 50 better, 11 the same, 9 worse
  (p = 5.3 × 10⁻⁸); nmrshiftdb2 13 better, 0 the same, 2 worse (p = 0.0074).

**Seen in the results, not tested by the method:**
- **The BMRB tail gets worse.** The median improves, but the 90th percentile rises from 203 to
  224 and the worst from 498 to 913: in a few cases HMBC pushes the true structure down. A
  likely reason, not checked here: with about 3 cross peaks per BMRB spectrum, the HMBC score
  is a mean over very few peaks, so one cross peak the true structure fails to explain (for
  example through a wrong 13C or HSQC pairing) moves it by a large share of the cap.
- **11 of BMRB's 70 held-out cases have no cross peak with both an HSQC and a 13C partner**, so
  HMBC cannot move them; they are among the 23 the same. nmrshiftdb2 has none.
- **The two sets prefer different settings.** BMRB's short lists favour a light weight
  (½, λ ½); nmrshiftdb2's longer lists (about 21 cross peaks each) favour more weight and a full
  cost for four-bond peaks. On nmrshiftdb2's tuning half, BMRB's choice ranks at median 2 (first
  9) against 1 (first 11) for its own.

**For the page (part D), by the method's rule:** C-H1 holds on both sets and their choices
differ, so the page uses **BMRB's: base + ½ × HMBC, λ ½**, since BMRB's HSQC is real.

**Limits:**
- **Small sets.** There are 70 and 15 held-out cases, so differences of a few ranks are not
  resolved, and nmrshiftdb2's case-by-case result is not significant.
- **BMRB's lists are short and its samples are mostly metabolites in D2O.** NH and OH
  correlations of natural products in CDCl3 or DMSO are not represented.
- **nmrshiftdb2's HSQC is rebuilt from assignments**, so its base is stronger than real data
  would give.
- **The cross peaks are assigned ones**, which may leave out artefacts that a raw peak pick
  would include.

Source: `CarbonFitReference.DISABLED_HmbcRankingPartC`
(`tests/filter/carbon_fit_reference_test.cpp`). To rerun, dispatch
`p5-hmbc-ranking.yml` (or add the `run-p5-ranking` label to a PR), or locally with the release
unpacked:

    ARISE_SNAPSHOT_DIR=<dir> ARISE_P5_OUT_DIR=<dir> build/release/tests/filter/arise_filter_tests \
      --gtest_also_run_disabled_tests --gtest_filter='*HmbcRankingPartC'

**In the engine (2026-12-13, part D).** `pipeline::rank` now reads an HMBC list
(`pipeline::read_hmbc`; pasted or CSV, one 1H and one 13C shift per cross peak) and orders
candidates by tier, then 13C score + 2 × HSQC score + ½ × HMBC score (`pipeline::kHmbcWeight`;
four-bond cost ½ of the cap, `pipeline::hmbc_options`). As in part C, an HMBC is used only with
an HSQC, since its cross peaks find their atoms through the HSQC's pairings; without one it is
not read. A candidate with no countable cross peak gets no HMBC score and its combined score is
the 13C + HSQC one. The per-candidate HMBC verdicts are in the page's JSON (`"hmbc"`). Nothing
was re-measured for this step.

**On the page (2026-12-13, part D2).** The page has an HMBC panel next to the HSQC one, entered
the same way, with a note when no HSQC is entered. The ranking gains an "HMBC check" column: its
verdict counts, and per cross peak the verdict and bond count. Saved results become version 5,
which keeps the HMBC, and the CSV gains the HMBC score and counts.

## Full scoring time: 13C, HSQC and HMBC on the benchmark case (2026-12-20)

A timing trial: is scoring every surviving candidate against a 13C list, an HSQC and an HMBC,
as the page ranks them, within ADR 0004's 0.3 s budget? Method, and why the HSQC and HMBC are
derived from ARISE for now: `docs/methods/benchmark_full_scoring.md`.

- **Data:** the pruning benchmark's case, nmrshiftdb2 record 2337 (C15H20O3; 9,989
  candidates). It has no assigned 1H or HMBC, so the HSQC (10 cross peaks) and HMBC (50) are
  derived from its assigned 13C shifts and ARISE's 1H table. They time the code but do not
  judge ARISE.
- **Command:** `build/release/bench/arise_bench --runs 5 --budget-ms 300 --score-budget-ms 300`
  (release build; medians of 5 runs after one warm-up).
- **Before the speed work, the chemist's Mac (native, median, worst scenario):** 13C 171 ms,
  HSQC 705 ms, HMBC 254 ms, **full scoring 1,142 ms** (no-DEPT 1,106 ms; typical, 461
  candidates, 53 ms).
- **Speed work, every result unchanged.** The checks were the new scoring snapshot
  (`tests/golden/scoring_snapshot.tsv`: all 29,967 13C, HSQC and HMBC results, to the bit) and
  the equivalence snapshot. The changes:
  - the HSQC step reuses the 13C predictions;
  - the HMBC check keeps one flat table of bond distances per candidate;
  - the pairing algorithm's inner loop has less overhead.
- **After, the chemist's Mac:**

  | Scenario | 13C | HSQC | HMBC | Full scoring |
  |---|---|---|---|---|
  | worst | 167 ms | 576 ms | 92 ms | **834 ms** |
  | no-DEPT | 176 ms | 576 ms | 91 ms | **844 ms** |
  | typical | 8 ms | 28 ms | 4 ms | **40 ms** |

  Pruning totals stayed within 300 ms (slowest 242 ms).
- **CI (GitHub Actions run 50721860474, `benchmark` job, ubuntu-24.04 x86_64, medians of 5
  runs), after the speed work:**

  | Scenario | Build | 13C | HSQC | HMBC | Full scoring |
  |---|---|---|---|---|---|
  | worst | native | 84 ms | 251 ms | 62 ms | **394 ms** |
  | worst | wasm | 109 ms | 347 ms | 104 ms | **558 ms** |
  | no-DEPT | native | 86 ms | 252 ms | 62 ms | **401 ms** |
  | no-DEPT | wasm | 126 ms | 351 ms | 103 ms | **574 ms** |
  | typical | native | 5 ms | 13 ms | 3 ms | **20 ms** |
  | typical | wasm | 6 ms | 17 ms | 5 ms | **28 ms** |

  Pruning totals: slowest 95 ms native, 117 ms wasm.
- **Rejected:** a smaller but equivalent HSQC pairing table. The best total is the same, but
  it breaks exact ties (which of two slots sharing a cross peak counts as the overlap)
  differently. That moves variant B2's 13C offset, so HSQC scores changed. See the methods
  file, "Changes".
- **Result:** with all 9,989 candidates scored, the full scoring is over the 0.3 s budget:
  about 1.3 times it natively and 1.9 times it in wasm on CI, 2.8 times on the chemist's Mac. With 461 candidates it is well inside it. Of the remaining time, about 70% is the
  HSQC pairing (two optimal-matching runs per candidate, because of B2).
- **Guard (the chemist's decision, 2026-12-20):** CI's benchmark job keeps guarding the 13C
  scoring time (`--score-budget-ms 300`). `--full-score-budget-ms` guards the full time; CI
  will use it once HSQC and HMBC are scored only on the 13C top N, which is planned next with
  N chosen by measurement.

## Full scoring time on a real case: BMRB bmse000050 (2026-12-22)

The same timing as the previous section, but on a case whose spectra are all measured, so its
HSQC and HMBC are not made by ARISE. How the case was chosen (rule fixed before any case was
looked up): `docs/methods/benchmark_real_case.md`.

- **The walk (GitHub Actions run 51114738279, `build-bench-case.yml`, 2026-12-22):** 158 BMRB
  cases were eligible (13C, DEPT-135, DEPT-90, HSQC and assigned HMBC on one sample), ordered by
  assigned HMBC cross peaks. The first 9 had PubChem searches of 60 to 8,404 rows, all under
  10,000. The 10th was taken: **bmse000050 sample 1, which BMRB names L-tryptophan, C11H12N2O2,
  in D2O; 12,317 PubChem rows** (11,056 candidates after cleaning). Every case walked, with its
  row count: `tests/data/benchmark_case/walked.tsv`; the search, queried 2026-12-22:
  `tests/data/benchmark_case/pubchem_C11H12N2O2.csv`.
- **Its spectra (BMRB, measured):** 11 13C peaks, typed by ARISE's own DEPT reading
  (`nmr1d::classify_carbons`) from 7 DEPT-135 and 6 DEPT-90 peaks; 13 HSQC and 7 HMBC cross
  peaks. Checks (`tests/bench/real_case_test.cpp`): the types allow the hydrogen count BMRB
  gives every assigned carbon, and the true structure is exactly one candidate and stays active
  in all three scenarios.
- **Command:** `build/release/bench/arise_bench --runs 5` (release build; medians of 5 runs
  after one warm-up). The benchmark now runs both cases; `--budget-ms` and `--score-budget-ms`
  still judge C15H20O3, as before, and `--full-score-budget-ms` judges the real case.
- **The chemist's Mac (native, median):**

  | Scenario | Scored | 13C | HSQC | HMBC | Full scoring |
  |---|---|---|---|---|---|
  | worst | 11,056 | 157 ms | 494 ms | 32 ms | **686 ms** |
  | no-DEPT | 11,056 | 163 ms | 491 ms | 32 ms | **686 ms** |
  | typical | 85 | 1 ms | 3 ms | 0.3 ms | **5 ms** |

  For comparison, the same run gave the trial case (C15H20O3, 9,989 candidates, derived HSQC and
  HMBC) 825 ms (worst) and 830 ms (no-DEPT). The real case's pruning totals: slowest 240 ms.
- **Result:** with real spectra, the full scoring is still well over the 0.3 s budget when
  every candidate is scored: about 2.3 times it on the chemist's Mac. The HMBC step is about a
  third of the trial's, as expected with 7 cross peaks instead of 50, and the HSQC pairing is
  now about 72% of the time. In the typical scenario, the confirmed groups leave 85 candidates
  and scoring takes 5 ms.
- **CI (GitHub Actions run 51125402641, `benchmark` job, ubuntu-24.04 x86_64, medians of 5
  runs):**

  | Case | Scenario | Build | 13C | HSQC | HMBC | Full scoring |
  |---|---|---|---|---|---|---|
  | real | worst | native | 80 ms | 239 ms | 21 ms | **339 ms** |
  | real | worst | wasm | 109 ms | 334 ms | 28 ms | **472 ms** |
  | real | no-DEPT | native | 86 ms | 237 ms | 21 ms | **350 ms** |
  | real | no-DEPT | wasm | 116 ms | 329 ms | 28 ms | **473 ms** |
  | real | typical | native | 0.8 ms | 1.6 ms | 0.2 ms | **2.6 ms** |
  | real | typical | wasm | 1.1 ms | 2.2 ms | 0.2 ms | **3.5 ms** |
  | trial (C15H20O3) | worst | native | 92 ms | 277 ms | 67 ms | **436 ms** |
  | trial (C15H20O3) | worst | wasm | 129 ms | 392 ms | 112 ms | **649 ms** |

  On CI the real case's full scoring is about 1.2 times the budget natively and 1.6 times it
  in wasm. Pruning totals: slowest 96 ms native and 124 ms wasm on the real case, 102 ms and
  126 ms on C15H20O3. Both CI guards passed (C15H20O3: total 102 ms, 13C 95.5 ms native; 126 ms
  and 139 ms wasm).
- **Snapshot:** `tests/golden/scoring_snapshot.tsv` was regenerated on purpose to add the real
  case's 33,168 results; the C15H20O3 part is byte-for-byte unchanged.

## A failure case from the chemist: p-coumaric acid, C9H8O3 (2026-12-26)

Not a planned measurement: a diagnosis of one case where ARISE did badly, to choose what to
build next. One case shows what can go wrong; it says nothing about how often.

- **The case.** The chemist ran the page on their own spectra of trans-p-coumaric acid in
  CD3OD: 7 13C peaks (171.0, 161.1, 146.6, 131.1, 127.2, 116.8, 115.5 ppm) and 4 1H peaks
  with integrals (7.59/1, 7.43/2, 6.79/1.95, 6.27/1). There was no DEPT, HSQC or HMBC, and no
  groups were confirmed. The PubChem search (queried 2026-12-26) had 1,389 rows, and 1,087
  candidates after cleaning. The chemist identified the compound by hand: Wikipedia lists only
  the coumaric acids for C9H8O3, and NMRium predictions picked out the matching one.
- **Rerun.** The page's downloaded record was run through the web build's engine
  (`build/web`, built 2026-12-26) under Node, with the shipped 13C table, as the page ranks.
  It reproduced the page's result exactly.

| Input | Rank of p-coumaric acid | Candidates active / back-burnered |
|---|---|---|
| As entered (13C and 1H) | 56 of 1,087 | 1,059 / 28 |
| The same without the 1H list | 56 of 1,087 | 1,059 / 28 |
| With DEPT-135 and DEPT-90 added | **2 of 1,087** | 511 / 576 |

- **The DEPT lists added** follow from the true structure: each 13C peak gets the hydrogen count
  of the carbon ARISE paired with it in p-coumaric acid's own 13C score (CH at 146.6, 131.1,
  116.8 and 115.5; no hydrogen at 171.0, 161.1 and 127.2). So it is an ideal DEPT, like the
  benchmark's, and an upper bound on what a real DEPT would give.
- **Stereo.** PubChem's connectivity SMILES has no stereo, so trans (CID 637542), cis and
  unspecified p-coumaric acid are one structure here (CID 322 is kept). ARISE cannot tell cis
  from trans on these inputs.

**What it shows:**
- **The 1H list was not used for ranking.** Removing it changes nothing: ARISE reads a 1D 1H
  only for group suggestions.
- **Without DEPT, many structures fit 7 peaks.** With DEPT, 576 candidates go to the back
  burner and p-coumaric acid moves to 2nd. The one left above it is CID 139242667
  (`C1=CC(=CO)C=CC(=C1)C(=O)O`), with a 13C score of 1.04 against its 1.91.
- **Its 13C fit is middling.** The largest gaps between observed and predicted shifts:
  - the C=O, +2.8 ppm;
  - the CH= next to the ring, +2.6 ppm;
  - the ring carbon carrying the side chain, +1.8 ppm.

  Whether the CD3OD solvent explains part of this is not measured.
- **None of the 55 candidates ranked above it as entered is a long-known compound.** All have
  PubChem CIDs above 14 million; p-coumaric acid is CID 322. A low CID is not a measure of how
  well known a compound is. The CIDs only hint that a "known compound" signal could help.

**Next, per the chemist's plan (2026-12-26):**
- scoring the 1D 1H list itself;
- multiplicity as input, used as a per-candidate check;
- known-compound evidence, starting with COCONUT.

## The 1D 1H score: ranking with 13C and the 1D 1H spectrum (2026-12-26)

The method was fixed beforehand: `docs/methods/p1h_scoring.md`. Its rules were committed in
`e5a7493` (PR #88) before any 1D 1H score was computed. The details settled while building are
listed in its Changes section, committed with the code before any rank.

**The runs.** Before the real run, the report ran only in counts-only mode (run 51985758600).
The real run is **51987210081** (`.github/workflows/p1h-ranking.yml`, label `run-p1h-ranking`
on PR #89, branch `feat/1h-score`, commit `5e1433d`; the report took 118 s). It used snapshot
release `pubchem-snapshots-2026-12-10`. The report and every case's ranks are in
`docs/data/p1h_scoring/`.

**Cases.**
- **Ranked:** 548 BMRB cases, 290 tuning (odd entries) and 258 held out (even entries).
- **Left out:**
  - 131 whose formula has no snapshot;
  - 6 without a 13C list;
  - 6 whose true structure is not among the cleaned candidates;
  - 3 with a list outside the reader windows. P4 C2 ranked these 3, but this method leaves them
    out, as P5 did.
- **Tables:** as shipped (P4 C2), built without BMRB structures.
- **13C peaks:** without types.
- **The 1H lists:** every BMRB 1D 1H list as listed, with integrals rounded.

**Reading the tables below.** Ranks are worst case. Each cell gives the median, 90th percentile
and worst rank; then how many were ranked first; then how many were in the top 10. The variants
are I1 (integrals ignored) or I2 (integrals used), and O1 (no offset) or O2 (a fitted per-sample
1H offset).

**Tuning half (290 cases):**

| Ordering | I1 O1 | I1 O2 | I2 O1 | I2 O2 |
|---|---|---|---|---|
| 1H alone | 22 / 364 / 4503; 25; 107 | 33 / 427 / 5245; 13; 84 | 15 / 328 / 4758; 38; 127 | 21 / 420 / 5504; 24; 108 |
| 13C + 0.5 × 1H | 17 / 199 / 3366; 41; 124 | 17 / 196 / 3550; 34; 125 | 16 / 198 / 3445; 44; 135 | 16 / 195 / 3630; 37; 131 |
| 13C + 1 × 1H | 16 / 223 / 3545; 44; 130 | 16 / 195 / 3880; 36; 126 | 13 / 206 / 3667; 46; 135 | 14 / 197 / 3997; 40; 135 |
| 13C + 2 × 1H | 14 / 257 / 3823; 44; 134 | 17 / 193 / 4332; 34; 126 | **11 / 241 / 3982; 52; 142** | 13 / 201 / 4501; 38; 139 |

For comparison, on the same tuning half 13C alone gives 23 / 278 / 3208; 40; 115, and the
carbon-fit tier alone 712 / 3931 / 14099; 0; 4.

**The choice.** The rule (lowest median, then more ranked first) chooses **13C + 2 × 1H, I2 O1**:
integrals used, no offset. v = 2 is the largest weight the grid allowed, so a larger weight
was not tried. This is the same situation as the HSQC weight in P4 (`docs/future_work.md`,
item 1).

**Held-out half (258 cases), scored once with that choice:**

| Ordering | Median / 90th pct / worst; first; top 10 |
|---|---|
| Carbon-fit tier alone | 552 / 3255 / 7872; 0; 7 |
| 13C alone | 21 / 406 / 4890; 30; 103 |
| 1H alone, I2 O1 | 16 / 260 / 4894; 35; 108 |
| **13C + 2 × 1H, I2 O1** | **15 / 181 / 4891; 45; 118** |
| *Described:* 13C + 2 × HSQC, B2 (the page today, without HMBC) | 15 / 162 / 4890; 36; 113 |
| *Described:* 13C + 2 × HSQC, B2 + 2 × 1H, I2 O1 | 13 / 120 / 4890; 37; 112 |

**Hypotheses.** Each is tested with a two-sided exact sign test on the paired counts, ties
dropped.
- **H1** (13C + 1H ranks better than 13C alone): **holds.**
  - The median goes from 21 to 15, ranked first from 30 to 45, the top 10 from 103 to 118, and
    the 90th percentile from 406 to 181.
  - Case by case: 156 better, 26 the same, 76 worse (p = 1.6 × 10⁻⁷).
- **H2** (the 1H score alone carries information of its own, with mid-ranks): **holds.** Tier
  alone → 1H alone: 236 better, 0 the same, 22 worse (p = 1.9 × 10⁻⁴⁶).

**Described, not tested by the method:**
- **With an HSQC as well, the 1D 1H still adds something.** 13C + 2 × HSQC → plus 2 × 1H gives
  median 15 → 13 and 90th percentile 162 → 120, with first and top 10 about the same.
  Case by case: 126 better, 41 the same, 91 worse (p = 0.021).
- **The secondary set: 217 P2b records with a 1H list rebuilt from their assignments.** Of the
  894 records, 628 have no 1H record and 49 have a carbon with hydrogens but no 1H shift. Tables
  are two-fold, nmrshiftdb2 only, with BMRB's choice.
  - 13C alone: 12 / 161 / 452; 42; 100.
  - 1H alone: 14 / 254 / 1276; 29; 90.
  - 13C + 2 × 1H: 6 / 92 / 786; 56; 131.
  - 13C alone → combined: 122 better, 32 the same, 63 worse (p = 1.7 × 10⁻⁵).
  - A rebuilt list has no overlaps or impurities, so this is an upper bound.

**Seen in the results, not tested by the method:**
- **The integrals help.** I2 beats I1 at every weight on the tuning half. The 1H-alone median
  falls from 22 to 15, and ranked first rises from 25 to 38.
- **The per-sample offset does not help.** O2 is worse than O1 throughout, most clearly for 1H
  alone (median 33 against 22). One likely reason, not checked here: a 1H list has few peaks, so
  the median of its pairs' differences is noisy and can move a correct candidate away from its
  own peaks.
- **On these cases, a 1D 1H with integrals does about as much as an HSQC.** 13C + 1H has the
  same median as 13C + HSQC (15), more ranked first (45 against 36) and a slightly longer tail
  (90th percentile 181 against 162). A 1D 1H is the spectrum a chemist almost always has.
- **The tail.** The worst case stays near 4,890 in every ordering: a case that 13C and 1H both
  rank badly.

**Limits** (the method's section 8):
- BMRB's samples are mostly metabolites in D2O.
- The held-out half was seen in P4 and P5, though never with this score.
- v = 2 is the grid edge.
- BMRB's 1H lists are assigned peak lists, not a chemist's raw peak pick.

**Source:** `CarbonFitReference.DISABLED_ProtonScoreRanking`
(`tests/filter/carbon_fit_reference_test.cpp`). To rerun it, dispatch `p1h-ranking.yml`, or add
the `run-p1h-ranking` label to a PR. Locally, with the release unpacked:

    ARISE_SNAPSHOT_DIR=<dir> ARISE_P1H_OUT_DIR=<dir> build/release/tests/filter/arise_filter_tests \
      --gtest_also_run_disabled_tests --gtest_filter='*ProtonScoreRanking'

## The 1D 1H score on top of the page's full key (2026-12-26)

The method was fixed beforehand: `docs/methods/p1h_full_key.md` (PR #90). Its Changes 1 and 2
were committed with the code (PR #91, commit `22e2633`) before any rank was computed.

**No confirmation set.** On 2026-12-26 BMRB had no metabolomics entry with a 1D 1H and an HSQC
list that the extract (2026-11-05) lacks (method Changes 1). So, as fixed beforehand, the
held-out half is reported below as a **description, not a confirmation**. That half's ranks
with 13C + 2 × HSQC + 2 × 1H had already been published (the section above).

**The runs.**
- Counts only: run 52032065940.
- The real run: **52033340725** (`.github/workflows/p1h-ranking.yml`, label
  `run-p1h-full-ranking` on PR #91, branch `feat/p1h-full-key`, commit `22e2633`). It used
  snapshot release `pubchem-snapshots-2026-12-10`.
- The report and every case's ranks are in `docs/data/p1h_full_key/`.

**Cases.** The same 548 BMRB cases as the section above: 290 tuning (73 of them with an HMBC
list) and 258 held out (70 with one). No HMBC list was dropped for the reader windows. The tables
and every other rule are also as above.

**Orderings.**
- **The base** is the page's key: 13C + 2 × HSQC (B2) + ½ × HMBC (four-bond cost ½).
- **The candidates** are the base + v × 1H (integrals used, no offset), for v = 0.5, 1, 2 and 4.
- Ranks are worst case. Each cell gives the median, 90th percentile and worst rank; then how
  many were ranked first; then how many were in the top 10.

**Tuning half (290 cases):**

| Ordering | Median / 90th pct / worst; first; top 10 |
|---|---|
| Base | 13 / 131 / 1117; 58; 139 |
| Base + 0.5 × 1H | 12 / 128 / 987; 63; 136 |
| Base + 1 × 1H | 12 / 137 / 1044; 62; 141 |
| Base + 2 × 1H | 13 / 141 / 1122; 60; 136 |
| **Base + 4 × 1H** | **11 / 169 / 1554; 57; 141** |

**The choice.** The rule (lowest median, then more ranked first, then the smaller v) chooses
**v = 4**, the largest weight in the grid. Its median is lowest, but its 90th percentile and
worst rank are the worst of the five, and it ranks fewer cases first than the base. On the tuning
half, base → base + 4 × 1H is 129 better, 56 the same, 105 worse (p = 0.13).

**Held-out half (258 cases), scored once with v = 4.** All three rows compare the base with the
base + 4 × 1H. Each paired test is a two-sided exact sign test, ties dropped.

| Cases | Base | Base + 4 × 1H | Better / same / worse (p) |
|---|---|---|---|
| All 258 | 14 / 162 / 4890; 37; 118 | 13 / 139 / 4890; 43; 119 | 119 / 38 / 101 (p = 0.25) |
| 70 with an HMBC list | 11 / 224 / 913; 14; 34 | 13 / 139 / 927; 14; 31 | 26 / 11 / 33 (p = 0.43) |
| 188 without one | 15 / 152 / 4890; 23; 84 | 12 / 157 / 4890; 29; 88 | 93 / 27 / 68 (p = 0.058) |

**H3 (the base + v × 1H ranks better than the base), as a description: not supported.**
- The median moves from 14 to 13, the 90th percentile from 162 to 139, and ranked first from
  37 to 43.
- Case by case the change is not significant (p = 0.25). That is weaker than the earlier
  description without HMBC and with v = 2 (126 better, 91 worse, p = 0.021, the section above).
- **Where there is an HMBC list,** the 1H adds nothing visible: the median goes from 11 to 13,
  with 26 cases better and 33 worse.
- **Where there is no HMBC list,** the trend favours the 1H (median 15 → 12, 93 better, 68 worse),
  but it does not reach the 5% level (p = 0.058).

**Seen in the results, not tested by the method:**
- **The weight is not well determined.** On the tuning half the five orderings are close (medians
  11 to 13). v = 4 wins on the median alone, while v = 0.5 has the best 90th percentile, worst
  rank and ranked-first count. The rule was fixed beforehand and is kept, but a different
  tie-break would have chosen differently.
- **Once HSQC and HMBC are in the key, a 1D 1H adds little on these cases.** Without an HSQC,
  13C + 1H clearly beats 13C alone (the section above, H1, p = 1.6 × 10⁻⁷). The 1H list and the
  HSQC largely carry the same information: the 1H shifts of carbons with hydrogens.

**What follows (the method's section 5).** The page waits for the chemist's decision. Nothing in
the engine or the page changes in this PR.

**Limits:** as in the section above. In addition:
- the held-out half is not blind;
- only about a quarter of the cases have an HMBC list;
- v = 4 is again the grid edge.

**Source:** `CarbonFitReference.DISABLED_ProtonScoreFullKey`
(`tests/filter/carbon_fit_reference_test.cpp`). To rerun it, add the `run-p1h-full-ranking`
label to a PR, or dispatch `p1h-ranking.yml` with `report: full-key`. Locally, with the release
unpacked:

    ARISE_SNAPSHOT_DIR=<dir> ARISE_P1H_OUT_DIR=<dir> build/release/tests/filter/arise_filter_tests \
      --gtest_also_run_disabled_tests --gtest_filter='*ProtonScoreFullKey'

## Scoring time with the 1D 1H: BMRB bmse000050 (2026-12-26)

The method is `docs/methods/p1h_full_key.md` section 6, with `benchmark_real_case.md`
Changes 1.
- **The case:** the real benchmark case (C11H12N2O2, BMRB bmse000050 sample 1). Its search has
  12,317 PubChem rows and 11,056 candidates. Its lists have 13 HSQC and 7 HMBC cross peaks, and
  7 1D 1H peaks.
- **The run:** CI run **52032059188**, job "benchmark (300 ms guard)", PR #91, commit `22e2633`
  (merge ref `1661505`). There were 5 runs after one warm-up.
- **The numbers:** medians in ms, native, then WebAssembly under Node.
- **The scenarios:** "worst" scores every candidate (DEPT types only), "typical" adds the true
  structure's confirmed groups, and "no-dept" uses no DEPT types.

| Scenario (candidates scored) | 13C + HSQC + HMBC | 1H alone | 13C + HSQC + HMBC + 1H |
|---|---|---|---|
| worst (11,056) | 463.4 / 606.3 | 115.4 / 145.0 | 578.1 / 752.1 |
| typical (85) | 3.5 / 4.4 | 0.9 / 1.1 | 4.4 / 5.6 |
| no-dept (11,056) | 469.7 / 621.6 | 114.3 / 142.8 | 584.1 / 764.5 |

- **The 1H score adds about a quarter** to the full scoring time: about 115 ms natively and
  145 ms in WebAssembly with 11,056 candidates. That is a third of the HSQC stage's time.
- **The full time was already over the 0.3 s budget** with every candidate scored, and the 1H
  makes the gap larger. That question stays with the parked two-level scoring
  (`docs/future_work.md`, item 3). No guard was added.
- **In the typical scenario,** all four scores together take under 6 ms.
