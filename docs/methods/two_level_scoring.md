# Method: two-level scoring, and choosing how many candidates get HSQC and HMBC

Status: **parked draft.** Written on 2026-12-22, before any two-level ranking or timing was
computed. Parked by the chemist on 2026-12-26, with its open points (end of file) still
undecided (`docs/future_work.md`, item 3).
Two things were already known when it was written, and they shape it:
- **The time.** Scoring every candidate on the real benchmark case (BMRB bmse000050) takes
  339 ms natively and 472 ms in WebAssembly, against a 300 ms budget (CI run 51125402641,
  `docs/results.md`).
- **The 13C-alone ranks of the BMRB cases.** P4 part C2 published them case by case
  (`docs/data/p4_ranking_shipped/cases.tsv`). On the tuning half, the true structure's 13C-alone
  rank has a 90th percentile of 278 and a worst of 3,208. On the held-out half they are 407 and
  4,890.

The 13C-alone ranks largely decide section 4's miss counts, so those counts **describe data
already seen; they are not a blind test.** Section 9 states what follows from that. Any change
after a result is seen is listed under "Changes" at the end, with its reason.

## 1. Question

> If HSQC and HMBC are scored only on the candidates the 13C score ranks highest, how many
> candidates (N) must get them so that the true structure is almost never left out? And does
> scoring that many fit the 0.3 s budget?

**Why.**
- ADR 0004 sets a 0.3 s budget for scoring every surviving candidate in the browser.
- Scoring 13C, HSQC and HMBC on all of them is over that budget on the real case
  (`docs/methods/benchmark_full_scoring.md`, `benchmark_real_case.md`). HSQC takes about 70%
  of the time.
- Published structure-elucidation tools rank everyone quickly by 13C and rescore only the
  leaders in more detail (the plan's survey: Elyashberg et al. 2009; the DP4-AI code). This
  measures whether that works for ARISE, and with what N.

## 2. The two levels

- **Level 1, every candidate.** The 13C score (`predict::score_carbons`), as today. Candidates
  are put in the Level 1 order: carbon-fit tier first, then the 13C score, then the order the
  cleaned search lists them in. That is the order the page shows when it has no HSQC.
- **Level 2, the first N candidates of the Level 1 order.** The HSQC and HMBC scores, as today
  (`pipeline::hsqc_options()`, B2; `pipeline::hmbc_options()`, λ ½). Their key is the page's
  combined score: 13C + 2 × HSQC + ½ × HMBC.
- **The final order:**
  1. carbon-fit tier;
  2. within a tier, Level 2 candidates before Level 1 candidates;
  3. then the key: the combined score for Level 2, the 13C score for Level 1;
  4. then the cleaned order.

  Point 2 is needed because the two keys are on different scales. The combined score adds
  terms that are never negative to the 13C score, so a Level 1 candidate compared by key alone
  would jump ahead of Level 2 candidates it may well be worse than.
- **Nothing is removed.** A candidate outside the first N keeps its 13C score and its place in
  the list (the "rank, don't delete" rule).
- **The cut is exact.** The first N are taken by position, ties included. Which of two tied
  candidates falls inside the cut follows the cleaned order. The cut is therefore deterministic
  and the same in native and WebAssembly builds.
- **N = all is today's page.** With N at least the number of candidates, every candidate is in
  Level 2, and the order is today's. A test checks this against `tests/golden/scoring_snapshot.tsv`.

**The one risk.** If the true structure is outside the first N, it never gets the HSQC and HMBC
lift, and it sits below all N Level 2 candidates of its tier. It cannot be ranked better than it
would be under full scoring, only the same or worse.

## 3. Cases

**Primary: the P4 BMRB cases.** These are the 551 cases P4 part C2 ranked: 292 tuning (odd
entries) and 259 held out (even entries). They have the same snapshot release
(`pubchem-snapshots-2026-12-10`), the same cleaned candidates, the same true structures, and the
same tables: the shipped 13C table and the 1H table, both built without BMRB structures. Their
13C peaks have no DEPT types, as in P4. Each case is scored as the page would score it:
- the HSQC list always;
- the HMBC list as well, when the case has one in `tests/data/reference/bmrb_hmbc.tsv` (143 of
  them in P5).

**Secondary: the P5 nmrshiftdb2 cases.** These are the 34 records P5 part C ranked (19 tuning,
15 held out), with their rebuilt HSQC, their HMBC and their two-fold tables. They give a
description only: 15 held-out cases cannot confirm anything.

## 4. Measures

For each N in the grid, on each half of each set:

- **Misses.** The number of cases whose true structure is not among the first N of the Level 1
  order, out of all cases. Given as a share, with a 95% Wilson interval. When several
  candidates share the true structure, the case counts as a miss only if none of them is in
  the first N.
- **What is lost.** The true structure's worst-case rank under two-level scoring, against its
  rank under full scoring (N = all), case by case: how many are worse and how many are the same.
  As in P4 and P5, these ranks are also summarised: median, 90th percentile, worst, ranked
  first, and top 10.
- **By search size.** Misses split by the number of cleaned candidates: under 1,000;
  1,000–4,999; 5,000 and more. The benchmark case has 11,056, while most BMRB searches are much
  smaller. A case whose search has no more than N candidates cannot be missed.

**The grid, fixed now:** N = 25, 50, 100, 200, 500, 1,000, 2,000, 5,000, and all. The plan's
grid stopped at 1,000. Section 6 explains why 2,000 and 5,000 are added.

**An alternative rule, reported beside it but not chosen.** Instead of a fixed N, Level 2
rescores every candidate whose 13C score is within Δ of the best 13C score in the top tier, for
Δ = 0.5, 1, 2 and 4, in the 13C score's own units (the mean cost per peak, cap 12). The same
measures are reported, plus how many candidates each Δ sends to Level 2. Δ adapts to how
crowded a search is, but it gives no fixed bound on time. It is reported so the chemist can see
whether it would have done better. Choosing it would be a later decision.

## 5. Time

- **New option.** `arise_bench` gains `--top <N>`. It times the worst, no-DEPT and typical
  scenarios on the real case with Level 2 on the first N candidates. The Level 1 ordering step
  is included in the time.
- **When.** Each grid value is timed natively and in WebAssembly in the CI benchmark job.
- **Medians.** As in `benchmark_full_scoring.md`: one warm-up run, then 5 timed runs, and the
  median of each.
- **Which number counts.** The worst scenario's WebAssembly median on CI is the one that counts,
  because that is the page.

**What can be estimated now** (an extrapolation, not a measurement). This uses the CI medians on
the real case: Level 1 costs about 109 ms in WebAssembly, and HSQC plus HMBC cost about 0.033 ms
per candidate. Under that estimate, N = 5,000 would take about 270 ms, and N = 2,000 about
175 ms. Section 5's measurement replaces these numbers.

## 6. Decision rule (a proposal for the chemist; see "Open points")

1. **The tuning half chooses N.** It is the smallest N in the grid that meets both conditions:
   - on the primary tuning half (292 cases), no case is missed;
   - its worst-scenario WebAssembly median on the real case fits 300 ms.
2. **The held-out half (259 cases) is scored once with that N.** Its misses and its
   case-by-case changes are reported, whatever they show.
3. **If no N in the grid meets both conditions,** that is reported and the chemist decides. The
   rule is not loosened quietly.
4. **The page does not change until the chemist chooses N.** Then CI guards the full scoring
   time with `--full-score-budget-ms 300`.

**Why "no case missed" rather than the plan's "upper 95% bound at most 1%".** The 1% bound
cannot be met with these cases. Even with no miss at all, the Wilson upper bound for 292
cases is 3.84 / (292 + 3.84), which is 1.3%. Proving a bound of 1% needs at least 381 cases
with no miss. So the rule asks for what these cases can show (no miss), and the Wilson
interval is reported to say how much that is worth.

**Why the grid goes past 1,000.** The tuning half's 13C-alone ranks were published in P4 C2.
Their worst is 3,208, so no N up to 1,000 can leave every tuning case in. Without 2,000 and
5,000, the rule would have no N to choose. Those two values are added because the time
estimate suggests they may fit, not because of any two-level result.

## 7. Tests

These are written first:

**Ordering** (pipeline):
- N = all gives today's ranking, checked against the scoring snapshot.
- N = 0 gives the Level 1 order.
- A Level 1 candidate never sits above a Level 2 candidate of the same tier.
- Ties at the cut follow the cleaned order.
- N above the number of candidates is the same as N = all.
- Without an HSQC there is no Level 2.

**Scores unchanged.** The HSQC and HMBC scores of a Level 2 candidate are bit-identical to
full scoring.

**Benchmark.** `--top` with an invalid value fails with a message, as the other options do.

**Report** (counts by hand):
- a case in the first N is not a miss;
- a case outside it is;
- several copies of the true structure count once;
- Wilson intervals are checked against hand-computed values.

## 8. Running it

- **Where.** The report is a disabled test beside P4's and P5's
  (`tests/filter/carbon_fit_reference_test.cpp`). It runs on GitHub Actions through a
  hand-started workflow over the snapshot release, like `p5-hmbc-ranking.yml`.
- **Counts-only first.** The first run prints how many cases were ranked or left out, never a
  rank. The real run follows.
- **Output.** The report, and every case's Level 1 rank and final rank at each N, go into
  `docs/data/two_level/`. The timings go into `docs/results.md` with their run IDs.

## 9. Limits, stated now

- **Seen data.** The 13C-alone ranks of both BMRB halves were published in P4 C2, and they
  largely decide the miss counts. The held-out half has been seen, so it describes rather than
  confirms. Only new cases could confirm N, as for the HSQC weight (`docs/future_work.md`).
- **No DEPT.** The BMRB cases are scored without carbon types, as in P4. With DEPT types, which
  the page usually has, 13C ranks the true structure higher, so misses would be fewer. The
  measured N is cautious on that count.
- **Small searches.** Most BMRB searches have far fewer candidates than the 11,056 of the
  benchmark case. For a case with fewer candidates than N, two-level and full scoring are the
  same. The split by search size shows how many cases actually test a given N.
- **Mostly metabolites.** BMRB's samples are mostly metabolites in D2O, as stated in P4 and P5.
- **Time varies.** The time depends on the case's number of peaks and candidates. It is
  measured on one real case.

## Open points for the chemist, before anything runs

1. **The rule's target:** "no tuning case missed", or the plan's 1% upper bound. The 1% bound
   cannot be met with these 292 cases (section 6).
2. **The two added grid values,** 2,000 and 5,000 (section 6).
3. **The Δ alternative:** reported beside the fixed N but never chosen by this method, or
   dropped (section 4).

## Changes

None yet.
