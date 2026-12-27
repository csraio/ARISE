# Method: choosing a benchmark case with real HSQC and HMBC

Status: written on 2026-12-22, **before any candidate case was picked or timed**. Only counts of
what exists were looked at first, from the committed reference files:
- 178 BMRB cases have at least one HMBC cross peak assigned on both axes
  (`tests/data/reference/bmrb_hmbc.tsv`);
- of those, 158 also have a 13C, a DEPT-135, a DEPT-90 and an HSQC list on the same sample
  (`tests/data/reference/bmrb_peaks.tsv`).

No PubChem search was run for any of them, and no case's formula was looked up. Any change to
this method after a result is seen is listed under "Changes" at the end, with its reason.

## 1. Question

> How long does ARISE take to score about 10,000 candidates on 13C, HSQC and HMBC when
> all of those spectra are real measurements?

The current full-scoring benchmark (`benchmark_full_scoring.md`) uses nmrshiftdb2 record 2337
(C15H20O3). That record has no assigned 1H and no HMBC, so its HSQC and HMBC were derived
from ARISE's own predictions. Those derived spectra fit ARISE perfectly: every HMBC cross peak
spans two or three bonds, and nothing is missing or extra. Real spectra are noisier, and they
have different numbers of cross peaks. This method picks one real case to time instead.

The benchmark measures time only. It does not judge ranking quality, and no score parameter
is chosen from it. So the case does not need to be typical; it needs to be real and large.

## 2. Source: BMRB only

The case comes from the BMRB metabolomics cases that ARISE already extracts
(`tests/data/reference/bmrb_cases.tsv`, `bmrb_peaks.tsv`, `bmrb_hmbc.tsv`; terms in
`BMRB_NOTICE.md`). BMRB gives the 1D and 2D lists of one sample, each peak assigned to atoms
of the structure.

nmrshiftdb2 is **not** a fallback (the chemist's decision, 2026-12-22). If no BMRB case
qualifies, the work stops and the chemist decides what to do next (section 6).

Using a BMRB case here does not break the odd/even split of P4 and P5. That split protects
the choice of score weights, and the benchmark chooses none.

## 3. Which cases are eligible

A case is eligible when, on the case's own sample (the one in `bmrb_cases.tsv`), it has:
1. a 13C list;
2. a DEPT-135 and a DEPT-90 list. Both are needed: DEPT-135 alone cannot separate CH from
   CH3, and the benchmark's "worst" scenario uses full DEPT types;
3. an HSQC list;
4. an HMBC list with at least one cross peak assigned on both axes.

## 4. The order

Eligible cases are walked in a fixed order:
1. by the number of HMBC cross peaks assigned on both axes, **most first**. The HMBC step's
   time grows with the number of cross peaks, so this favours the hardest real case;
2. ties by BMRB entry ID, then sample number.

## 5. The pick

For each case in that order:
1. its molecular formula is computed from its structure (RDKit, as the other builders do);
2. PubChem's formula search for it is fetched: `fastformula/<formula>/property/ConnectivitySMILES/CSV`,
   the same query as the current benchmark case. A formula already fetched is not fetched again;
3. the case is **taken** when both of these hold:
   - the search has **10,000 to 15,000 rows**. 10,000 is ADR 0002's target and the current
     case's bar; 15,000 is the P2b cap, which keeps the committed candidate file a reasonable
     size;
   - the case's structure is one of the search's cleaned candidates (same InChI skeleton),
     tested the way the current benchmark case is (`scripts/build_reference_sets.py`,
     `benchmark_case`).

The walk stops at the first case taken. Every case walked is recorded with its formula, row
count and verdict (taken, too few rows, too many rows, or structure not among the cleaned
candidates). The searches run on GitHub Actions, in a workflow started by hand, and each keeps
its query date and URL (golden rule 4). The files reach `main` only through a normal pull
request.

A case whose structure carries a net charge is recorded as "charged" and not searched:
PubChem's formula search takes a neutral formula, and the pruning that the benchmark times
assumes a neutral molecule. (Decided before any case's formula was looked at.)

### The builder

`scripts/build_bench_case.py` does this in two steps. Its rules are tested in
`scripts/test_build_bench_case.py` on small synthetic peak lists, so no network is needed:

1. **`order`** (on any machine with the pinned RDKit venv, `scripts/install_reference_tools.sh`)
   reads the three committed BMRB files, keeps the eligible cases (section 3), sorts them
   (section 4) and writes `tests/data/benchmark_case/case_order.tsv`. Each line has the
   position, entry, sample, number of assigned HMBC cross peaks and RDKit's formula. The
   file is committed, so the order is fixed before any PubChem search runs.
2. **`fetch`** (on GitHub Actions only, `.github/workflows/build-bench-case.yml`, started by
   hand) walks that order (section 5) and writes:
   - `walked.tsv`: every case walked, with its formula, PubChem row count and verdict. It
     is written whether or not a case is taken, so the rundown of section 6 comes from it;
   - when a case is taken, its PubChem search as PubChem returned it,
     `pubchem_<formula>.csv`, with the query date and URL in `walked.tsv`.

   The run's files are uploaded as an artifact. They reach `main` only through a pull
   request, with the run ID in `docs/results.md`.

The case's spectra are not copied: the benchmark reads them from the committed
`bmrb_peaks.tsv` and `bmrb_hmbc.tsv` by entry and sample.

## 6. If no BMRB case qualifies

The work stops there. The chemist gets a rundown before anything else is done:
- every eligible case walked, with its formula, row count and verdict;
- how close the nearest cases came (the largest searches under 10,000 rows, the smallest over
  15,000);
- the options, for example nmrshiftdb2 HMBC records, or a different size bar, each with what
  it would change.

## 7. What the benchmark then uses

- **The pruning benchmark keeps C15H20O3,** and so do its CI guard and the equivalence
  snapshot. Its history stays comparable.
- **The full-scoring benchmark moves to the real case.** This is the case the 300 ms full-
  scoring budget is judged on, and the case two-level scoring's time(N) is measured on.
- The case's spectra are used as measured:
  - the 13C peaks from its 13C list;
  - DEPT types read from its DEPT-135 and DEPT-90 lists by ARISE's own DEPT reading, as the
    page would read them;
  - its HSQC and HMBC lists as they are.
- The scenarios stay the same:
  - **worst:** DEPT types only; every candidate is scored;
  - **typical:** DEPT types plus the confirmed groups of the true structure;
  - **no-dept:** no DEPT types.
- Timing follows `benchmark_full_scoring.md` sections 4 and 5 unchanged.
- The scoring snapshot (`tests/golden/scoring_snapshot.tsv`) gains the real case, regenerated
  on purpose and said so in the commit message.
- The trial numbers on C15H20O3 stay in `docs/results.md`, labelled as derived spectra.
- The taken case's search is committed as `tests/data/benchmark_case/pubchem_<formula>.csv`,
  beside `walked.tsv`. It is kept out of `tests/data/` because the tests that glob
  `tests/data/pubchem_*.csv` (the equivalence snapshot, the P2b tuning formulas) would
  otherwise pick it up.
- Matching the true structure to its candidate: ARISE has no canonical SMILES, so the test
  compares every atom's radius-6 sphere codes, sorted, and requires exactly one candidate to
  match.

## 8. Limits

- **One case.** It shows the time for one real spectrum set, not the spread over many.
- **Metabolites.** BMRB cases are metabolites, mostly in D2O, and most are small. Only the
  larger ones are likely to reach a 10,000-row search, so the case that qualifies may be
  unusual among BMRB cases.
- **Few HMBC peaks.** BMRB HMBC lists have few peaks per spectrum (P5, `p5_hmbc.md`). The real
  case may have fewer HMBC cross peaks than the trial's 50, so its HMBC step may be faster.
  That is the honest real-data time, and the trial's time stays reported beside it.
- **PubChem changes.** A later search may return a different number of rows. The committed
  search, with its query date, is the benchmark's input.

## Changes

1. **The real case's 1D 1H list is also timed** (2026-12-26, `p1h_full_key.md` section 6,
   before any time was seen). The sample's 1D 1H list (7 peaks, with their listed integrals)
   is read with its other lists. `arise_bench` times a fourth scoring stage, the 1D 1H score
   (integrals used, no offset), on every candidate the 13C stage scored.
   - It prints the stage's time, and 13C + HSQC + HMBC + 1H together, beside the existing rows.
   - The guarded full-scoring time (`--full-score-budget-ms`) stays 13C + HSQC + HMBC, so the
     guard and its history are unchanged.
   - The scoring snapshot does not record 1H scores. The page does not score 1H yet, so there
     is no engine output for speed work to keep unchanged.
