# Method: P4, a 1H shift table and HSQC scoring

Status: written on 2026-12-11, **before any P4 result was seen**: no 1H table had been built
and no HSQC score computed. The one measurement that came first, how far HSQC coordinates lie
from 1D peaks (`docs/methods/hsqc_offsets.md`), informs the choices below and is named where
it does. Results go to `docs/results.md` as each part runs; any change to this method after a
result is seen is listed under "Changes" at the end, with its reason.

P4 has three parts, each its own PR: **A**, the 1H shift table and its hold-out accuracy;
**B**, scoring a candidate against an HSQC; **C**, ranking with 13C and HSQC together.
This file fixes all three now, so that B and C cannot be tuned to the results of A or B.

## Part A: the 1H shift table

### A1. Question

> How accurately does ARISE's shift table, trained on assigned 1H shifts, predict the 1H
> shift of the hydrogens on each carbon of molecules it has not seen?

The HSQC score (part B) needs a predicted 1H shift for each carbon carrying hydrogen, and an
expected error for it, as the 13C score has (P1).

### A2. Data

`tests/data/reference/nmrshiftdb2_1h_all.tsv` (built 2026-11-22 by
`scripts/build_reference_sets.py` from the nmrshiftdb2 nmredata file, sha256 `831a31e7…720`):
12,720 records with an assigned 1H spectrum. For each carbon it holds the mean shift of the
hydrogens on that carbon, or nothing when none is assigned. Only hydrogens on carbon are
kept, which is what an HSQC shows. Licence: the nmrshiftdb2 Database License, as for 13C.

### A3. The table and the prediction

Exactly the 13C machinery (`predict::ShiftTable`, `predict::predict_carbon_shifts`; P1),
trained on the 1H labels instead of the 13C ones: each carbon is described by its
surroundings (`chem::sphere_codes`, radius 0 to 4), the table stores per surrounding the
median of the training molecules' values, and a carbon is predicted from its widest
surrounding the table holds. No new format and no chemistry is written in.

A carbon whose hydrogens show several peaks (for example the two hydrogens of a CH2 in a
ring) has their mean as its label (the extract's rule). So the table predicts one 1H value
per carbon; part B allows a CH2 two cross peaks around it.

### A4. Split and measures

As P1 (`tests/predict/shift_holdout_test.cpp`): the table is trained on the even-ID records;
it predicts every carbon with a label in the odd-ID records whose structure no even-ID record
shares. Reported:
- carbons predicted, of those with a label (coverage);
- mean absolute error (MAE), median and 90th percentile of the absolute error;
- the same per widest matched radius, the numbers part B uses as expected errors;
- the grid of widest radius 3 to 8 and minimum molecules 1 to 3, as P1 reports.

**Baseline.** The same table restricted to radius 0 (a carbon's own description alone:
element, hydrogens, neighbours, smallest ring). It is the simplest prediction the data
allow, so the table must beat it to be worth using.

**Defaults, fixed by rule.** The widest radius and minimum molecule count are the grid's
pair with the lowest MAE; a pair within 0.002 ppm of the lowest MAE with a smaller radius,
then a smaller minimum, is preferred (a smaller table, fewer rare matches). The shipped 1H
table is built from all records with those defaults.

### A5. Hypotheses, stated before the results

- **A-H1.** At the defaults, the table's hold-out MAE is lower than the radius-0 baseline's.
- **A-H2.** The MAE falls as the widest matched radius rises, as it does for 13C (P1).

No published 1H figure is used as a bar: none was checked against this extract and split.

### A6. Limitations

- Half the 12,720 records train the hold-out table (P1 had 2.4 times as many 13C records),
  so the 1H table sees fewer surroundings and falls back to narrower ones more often.
- 1H shifts depend on solvent more than 13C shifts; the extract mixes solvents, so part of
  the error is solvent, not structure.
- The label is the mean over a carbon's hydrogens; where they differ, the error measured is
  against that mean.

## Part B: scoring a candidate against an HSQC

Fixed now; built and tested in its own PR.

**Predicted cross peaks.** Carbons are grouped as for the 13C score
(`chem::nmr_equivalence(...).most`). Every group whose carbons carry hydrogens gives one
predicted cross peak: the median 13C prediction (13C table) and the median 1H prediction
(1H table) of its carbons, each with its widest matched radius. A group of carbons with two
hydrogens each (CH2) gets a second, optional slot, so it can explain two cross peaks.

**The cost of pairing an observed cross peak with a predicted one** is
`min(cap, sqrt(z13C² + z1H²))`, where each z is the error on that axis divided by the
expected error of a prediction at that radius (13C: P1's per-radius MAE, as the 13C score
uses; 1H: part A's). An axis without a prediction counts z = 1 (unknown: neither helps nor
sinks). `cap` is the 13C score's, 12.

**Pairing.** Observed cross peaks and predicted slots are paired one-to-one by smallest
total cost (`predict::min_cost_assignment`). An unused optional slot costs nothing. A group
left without a cross peak goes to the cross peak where it costs least (an overlap, as the
13C score does). A cross peak left over is unexplained and costs `cap`. A missing cross peak
never counts against a candidate beyond that: a group may always overlap.

**The HSQC score** is the total cost divided by the larger of the number of observed cross
peaks and the number of groups with hydrogens. Lower is better; it only orders candidates.

**A per-sample 13C shift (variant B2).** `hsqc_offsets.md` found that much of the gap
between HSQC and 1D 13C coordinates is one constant shift per sample. Variant B2 first
shifts all observed 13C coordinates by the median of (observed − predicted) over the first
pairing's pairs, then pairs again. B1 (no shift) is the default unless part C shows B2
ranks better.

## Part C: ranking with 13C and HSQC together

**Evaluation sets, fixed now.**
- **Primary: BMRB.** The BMRB reference cases (`tests/data/reference/bmrb_cases.tsv`) whose
  structure's formula has a candidate list in the PubChem snapshot release
  (`pubchem-snapshots-2026-12-10`), using the cases' own 13C list and HSQC list. Cases whose
  structure appears in the nmrshiftdb2 extract are scored with tables that leave that
  structure out, or dropped if that is impractical (the count is reported either way).
  Split by entry number: odd entries tune (part C's weight and B1 vs B2), even entries are
  scored once with everything frozen.
- **Secondary: P2b with rebuilt HSQC.** P2b benchmark records that have an assigned 1H
  spectrum, with an HSQC built from their assigned 1H and 13C shifts, and tables trained on
  the other ID half, as P2b. Rebuilt HSQC has none of the real gaps, so it is an upper
  bound.

**Combined score.** `13C score + w × HSQC score`, with w from {0.5, 1, 2}, chosen on the
tuning half by the median rank of the true structure (ties broken by more ranked first,
then the smaller w).

**Measures.** As P2/P2b: the true structure's worst-case rank among its formula's
candidates, ordered by tier then score: median, 90th percentile, worst, ranked first, top 10.

**Hypotheses, stated before the results.**
- **C-H1.** On the held-out BMRB half, 13C plus HSQC gives a lower median rank, or more
  ranked first, than 13C alone, with the same candidates and tiers.
- **C-H2.** HSQC alone (no 13C) ranks better than no prediction at all, so it carries
  information of its own.

**Details fixed on 2026-12-12, before any part C result.** The points above left these
open; they were settled while building the report, before it had run on any case.
- **Tables for BMRB.** One 13C table and one 1H table, each trained with the defaults on
  every extract record whose structure is not the structure of any BMRB case. A
  structure is compared by `structure_of`, the sorted sphere codes of all its atoms at full
  radius, as P2 and P2b compare them. The number of records left out is reported.
- **Candidates.** The formula's snapshot answer, cleaned as the web page cleans it
  (`io::import_pubchem_csv`) and read by ARISE's SMILES reader. A case's formula is its
  structure's Hill formula.
- **The true structure** is every candidate with the case's structure. A case where no
  candidate has it is dropped and counted. Candidates that share a structure get the same
  predictions, so the worst-case rank counts them as ties.
- **13C peaks.** Every peak of the case's 13C list, with every carbon type possible (no
  DEPT): most BMRB cases have no DEPT list, and without types the comparison shows what the
  HSQC adds. Cases without a 13C list or without an HSQC list are dropped and counted.
- **HSQC peaks.** Every row of the case's HSQC list, as listed. No assignment is used.
- **Tuning half.** An entry's number is the digits of its BMRB ID (`bmse000123` is 123).
  The six choices (w of 0.5, 1 or 2; B1 or B2) are compared by median rank, then more
  ranked first, then B1 before B2, then the smaller w.
- **Reported on the held-out half:**
  - the carbon-fit tier alone (no prediction);
  - 13C alone;
  - the HSQC alone (with the chosen variant);
  - 13C plus HSQC with the chosen w and variant.

  Each is ordered by tier, then score. For C-H1 and C-H2, the paired count of cases ranked
  better, the same and worse is also given.
- **Secondary set.**
  - **Records:** P2b records that have a 1H extract record of the same ID, in which every
    carbon carrying hydrogen has a 1H shift.
  - **HSQC:** one cross peak per distinct (1H, 13C) pair of those carbons.
  - **Tables:** both nuclei two-fold by ID parity. A record is dropped if its structure is
    in either of its scoring tables' training half.
  - **Scoring:** the same 13C peaks without types, with the w and variant chosen on the
    BMRB tuning half.
- **Where it runs.** On GitHub Actions: a hand-started workflow downloads the snapshot
  release, checks every file against `SHA256SUMS`, unpacks the answers, and runs the
  report test.

**Limitations known now.** BMRB's samples are mostly metabolites in D2O
(`hsqc_offsets.md`), and the PubChem snapshots cover only formulas with at least two records,
so the cases scored are not a random draw of organic structures.

## Part C2: part C with the shipped 13C table

Status: written on 2026-12-13, **before any C2 result was seen**. Part C's results were
seen (2026-12-12), so this is not a fresh test.

**Why.** The page scores 13C with the shipped table: nmrshiftdb2 with its gaps filled from
the NMRexp labels (P3). Part C chose w = 2 and B2 with nmrshiftdb2 alone. C2 measures the
page's own configuration.

**What it can and cannot show.** The held-out BMRB half has already been scored under part
C, so its C2 numbers are a **description** of what the page does, not a confirmation. Only
new cases could confirm a weight (`docs/future_work.md`).

**Fixed now.**
- **Everything as part C** except the 13C table: the same BMRB cases, snapshots, candidates,
  true structures, peaks, split, grid (w of 0.5, 1 or 2; B1 or B2), choice rule and
  measures. The 1H table is part C's.
- **The 13C table:** built as the shipped one (`arise_self_train_shifts --write-table`, base
  "all"), from every extract record and every NMRexp label whose structure is not the
  structure of any BMRB case (by `structure_of`). The NMRexp labels were built leaving out
  nmrshiftdb2 structures only, so BMRB structures could be among them. The number left out is
  reported.
- **Only the BMRB set.** Part C's secondary set needs two-fold filled tables; it is not
  repeated.
- **Reported:** the tuning-half choice; on the held-out half, the same four orderings as part
  C (tier alone, 13C alone, HSQC alone with the chosen variant, the chosen combination); and,
  case by case, the chosen combination against part C's chosen combination
  (`docs/data/p4_ranking/cases.tsv`), as better, the same and worse.

**Expectations, stated before the results** (descriptions, not tests):
- **C2-E1.** The tuning half chooses 13C + 2 × HSQC, B2 again.
- **C2-E2.** On the held-out half, 13C alone ranks at least as well as with part C's table
  (P3 lowered the 13C error), and the chosen combination does too.

If the tuning half chooses differently, the page keeps w = 2 and B2 until new cases decide:
a choice made on these cases a second time would be tuned on seen data.

## Reproducing

- **Part A:** the hold-out test `ProtonShiftHoldout` in the release build (see
  `docs/results.md` for the command and the results).
- **Part B:** the tests `ScoreHsqc.*` (`tests/predict/hsqc_score_test.cpp`).
- **Part C:** the report `CarbonFitReference.DISABLED_HsqcRankingPartC`
  (`tests/filter/carbon_fit_reference_test.cpp`), run by the hand-started workflow
  `.github/workflows/p4-hsqc-ranking.yml`. The workflow:
  1. downloads the snapshot release and checks every file against `SHA256SUMS`;
  2. checks every unpacked answer against the manifest's sha256;
  3. runs the report and uploads it with every case's ranks.

  Locally, with the release unpacked into `<dir>` (`pubchem-snapshots-manifest.tsv` and
  `csv/<formula>.csv`):

      ARISE_SNAPSHOT_DIR=<dir> build/release/tests/filter/arise_filter_tests \
        --gtest_also_run_disabled_tests --gtest_filter='*HsqcRankingPartC*'

  Before the real run, the report was run only in its dry mode (`ARISE_PART_C_DRY_FORMULAS`),
  on the first 3 BMRB formulas and on the whole secondary set. That mode prints only how many
  cases were ranked or left out, never a rank, so the method was settled without seeing any
  part C result.

## Changes

- **Part C (2026-12-12), after the results:** nothing in the method changed. The results
  section adds a two-sided exact sign test on the paired counts. It was not stated
  beforehand, so it is given only as a description.
- **Part C2 (2026-12-13), after the results:** nothing in the method changed. The first
  counts-only run on Actions crashed on a test bug (the NMRexp label text was freed while
  its records still pointed into it); the fix (`4f7433f`) does not touch what is measured,
  and the counts-only run was repeated cleanly (locally, under asan) before the real run.
  The results section adds, as in part C, two-sided exact sign tests given only as a
  description, and the within-C2 count of 13C alone against the combination.
- **C-H2 re-analysis (2026-12-13), made after the results were seen.** Writing P5's method
  showed that C-H2 as tested here could not fail. It compares "tier, then the HSQC alone" with
  "tier alone" using worst-case ranks, where every candidate tied with the true structure counts
  ahead of it. Adding a second sort key can then only lift the true structure, so "worse" was
  impossible: part C's 258 better, 1 the same, 0 worse had its 0 by construction, and so did
  the secondary set's count. The chemist asked for the re-analysis P5 uses: **mid-ranks** for
  both orderings, where tied candidates share the middle place, 1 + (candidates ahead) +
  (candidates tied) / 2. If the HSQC carried no information, the true structure would land
  above and below the middle of its tier about equally often, so the sign test has a real
  null. The HSQC-alone ordering keeps the variant part C chose (B2) and has no tie-break, as
  before. This is a **re-analysis, not a new test**: the held-out halves had been seen, so its
  numbers are a corrected description, reported beside the original figures, which stay in
  place with the flaw noted. Nothing else in part C or C2 changes; their reports rerun with
  the same code paths, so every other figure must come out unchanged.
