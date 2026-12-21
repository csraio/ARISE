# Method: timing the full scoring (13C, HSQC and HMBC) on the benchmark case

Status: a trial, requested by the chemist on 2026-12-20, to see whether scoring every
surviving candidate against a 13C list, an HSQC and an HMBC fits ADR 0004's 0.3 s budget. **It
is a timing measurement, not a test of a hypothesis about chemistry.** The HSQC and HMBC are
derived from ARISE itself (section 3), because the benchmark record has neither. A later
benchmark case with real assigned 1H and HMBC data replaces this trial (the chemist's
decision, 2026-12-20). Any later change is listed under "Changes" at the end, with its
reason.

## 1. Question

> How long does ARISE take to score every candidate that survives pruning against a 13C
> list, an HSQC and an HMBC, the way the page ranks them, natively and in WebAssembly?

And, for the speed work that followed: which parts of that time can be removed without
changing any candidate's result?

## 2. Benchmark case and scenarios

The case is the one the pruning benchmark already uses (plan 3d): nmrshiftdb2 record 2337,
formula C15H20O3, whose committed PubChem search (`tests/data/pubchem_C15H20O3.csv`) has
13,040 rows and 9,989 readable, de-duplicated candidates. Its 13C peaks and DEPT types are
`tests/data/reference/benchmark_spectrum.tsv`.

The three scenarios are the pruning benchmark's (`bench::evidence_for`):
- **worst:** DEPT types, nothing else confirmed; all 9,989 candidates survive and are scored;
- **typical:** DEPT types plus the confirmed groups of the true structure; 461 are scored;
- **no-dept:** no DEPT, only the hybridisation minimums; all 9,989 are scored.

The budget applies to the slowest scenario's median.

## 3. The derived HSQC and HMBC

Record 2337, like all 57 nmrshiftdb2 records of formula C15H20O3, has an assigned 13C list but
no assigned 1H list and no HMBC. So both spectra are derived (`bench::derive_correlations`,
tested in `tests/bench/prune_pipeline_test.cpp`):
- a carbon takes part when it carries hydrogens, has an assigned 13C shift and ARISE's 1H
  table predicts the 1H shift on it;
- **HSQC:** one cross peak per such carbon: (its predicted 1H, its assigned 13C);
- **HMBC:** for each such carbon `a` and each carbon `b` with an assigned 13C shift one or two
  bonds from `a` (so two or three bonds from a's hydrogens): (a's predicted 1H, b's assigned
  13C);
- a cross peak equal to an earlier one (equivalent atoms) is kept once.

For record 2337 this gives 10 HSQC and 50 HMBC cross peaks.

These are inputs to time, not data to judge ARISE by: they agree with ARISE's own predictions
by construction, every HMBC cross peak spans two or three bonds, and nothing is missing or
extra. Real spectra are noisier.

## 4. What is timed

`arise_bench` (`bench/arise_bench.cpp`) times, per scenario, after the pruning stages:
1. **13C:** `predict::score_carbons` on every survivor, reusing the carbon fit's equivalence
   classes and the perception pruning kept, as `pipeline::rank` does;
2. **HSQC:** `predict::score_hsqc` with `pipeline::hsqc_options()` (variant B2, a fitted 13C
   offset), reusing step 1's 13C predictions and predicting 1H;
3. **HMBC:** `hmbc::find_partners` once for the spectra, then `predict::score_hmbc` with
   `pipeline::hmbc_options()` (λ ½) on every candidate with a 13C and an HSQC score.

The full scoring time is the sum of the three, per run. `BenchmarkChain` tests check that
the benchmark's stages give exactly the pipeline's scores.

Setup is not timed: building the 13C and 1H tables from the compiled-in nmrshiftdb2 extracts,
and deriving the spectra.

## 5. Protocol

- Optimised builds only: the `release` preset natively, `wasm-release` under Node.
- One warm-up run, then N timed runs (5 here); per stage the minimum, median and maximum.
- Local runs on the chemist's Mac (Intel, macOS 12) and CI runs on GitHub Actions'
  ubuntu-24.04 x86_64 runners; each reported number says which.
- Command:

      cmake --preset release && cmake --build --preset release
      build/release/bench/arise_bench --runs 5 --budget-ms 300 --score-budget-ms 300

## 6. Checking that speed work changes no result

Speed work on the scoring must leave every candidate's result unchanged.
`tests/golden/scoring_snapshot.tsv` (written by `arise_snapshot --scoring` before the speed
work) holds, per scenario and candidate, a 64-bit FNV-1a fingerprint of a line holding:
- the 13C score with every group's pairing;
- the HSQC score with every slot, the overlaps and the fitted offset;
- the HMBC score with every cross peak's verdict and bond count.

Every double is written as its IEEE-754 bits, so a change in the last bit is caught. The test
`BenchmarkReference.ScoresMatchTheScoringSnapshot` recomputes all 29,967 lines and compares
them. The older `equivalence_snapshot.tsv` (symmetry and the carbon fit) is checked as well.

## 7. Limits

- One case, one formula, and derived spectra (section 3). The HSQC pairing's cost grows with
  the number of cross peaks and predicted slots, so a molecule with more CH groups, or a real
  HSQC with extra or missing peaks, may take longer. The replacement case with real data
  measures that.
- Times depend on the machine. The budget is checked in CI on fixed runners, natively and in
  wasm; local numbers are for comparison between versions on one machine.
- The worst scenario scores every candidate. With confirmed groups (the typical scenario)
  far fewer survive.

## Changes

- **2026-12-20, the speed work, every result unchanged (section 6):**
  - the HSQC step reuses the 13C step's predictions instead of predicting 13C again;
  - the HMBC check works out each candidate's bond distances once, into one flat table;
  - the pairing algorithm's inner loop does the same arithmetic with less overhead.
- **2026-12-20, rejected because it changed results:** solving the HSQC pairing on a smaller,
  equivalent table (one row per cross peak, instead of one per cross peak and one per slot).
  The best total is the same, but exact ties are common. When two slots share the same
  cheapest cross peak, which one counts as the overlap is a tie, and the two tables break it
  differently. Variant B2's offset is computed only from slots that are not overlaps, so the
  final HSQC score changed (the snapshot caught it on the second candidate). Using it would
  need an explicit tie rule, a method change for the chemist to decide.
- **2026-12-20, the CI guard (the chemist's decision):** the full scoring time is over 0.3 s
  in the worst scenario, so until scoring HSQC and HMBC only on the 13C top N (planned next)
  lands, CI keeps guarding the 13C scoring time with `--score-budget-ms 300`. The full time is
  reported and can be guarded with `--full-score-budget-ms`.
