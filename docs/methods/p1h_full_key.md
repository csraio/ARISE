# Method: does the 1D 1H score improve the page's full ranking?

Status: written on 2026-12-26 at the chemist's request, **before anything in it was computed**.
The chemist settled its two open points the same day (see "Decisions"). It follows `docs/methods/p1h_scoring.md`, and what that measurement already showed
decides how much this one can prove (section 2). Any change after a result is seen is listed
under "Changes" at the end, with its reason.

## 1. Question

> When a chemist gives 13C, HSQC (and HMBC, when there is one) and a 1D 1H with integrals,
> does adding v × the 1H score to the page's current ranking key put the true structure higher?

**The page's current key** is 13C + 2 × HSQC (B2) + ½ × HMBC (λ ½). The HMBC term is added only
when the candidate has an HMBC score.

**The 1H score** is the variant chosen in `p1h_scoring.md`: integrals used (I2), no offset (O1).
It is not chosen again here.

**Why a separate test.**
- `p1h_scoring.md` tested 13C + 1H against 13C alone (H1, which holds).
- It also described 13C + 2 × HSQC against the same plus 2 × 1H on the held-out half. That gave
  a median of 15 → 13, with 126 better and 91 worse (p = 0.021).
- But it never tested the whole key with HMBC included. The description was not a pre-stated
  hypothesis, and its weight was carried over from a choice made without an HSQC.
- The chemist decided (2026-12-26) that the page uses 1H with an HSQC only if a test written for
  that purpose supports it.

## 2. What has already been seen

- **The held-out BMRB half.** Its ranks for 13C + 2 × HSQC and for 13C + 2 × HSQC + 2 × 1H
  (I2 O1) were printed and published (`docs/results.md`, 2026-12-26).
  - A test of the full key on the same half is therefore **not blind**. The HMBC term changes
    only the cases with an HMBC list, and the weight v may differ, but the 2 × 1H result is known.
- **The tuning half.** Its ranks for 13C + 2 × HSQC + v × 1H at every v and variant were computed
  and written to `docs/data/p1h_scoring/bmrb_cases.tsv`. They were **not looked at**: the report
  printed only the held-out counterpart.
  - The weight can still be chosen on the tuning half in the usual way.
  - That file's HSQC columns stay unread until this method is fixed.

So only new cases can **confirm** the result. Section 3 sets out how to find them.

## 3. Cases (the chemist's decision, 2026-12-26)

**Tuning: the BMRB tuning half.** These are the 290 odd-entry cases of `p1h_scoring.md`, with
their 13C, HSQC, 1D 1H and, where present, HMBC lists. Everything else is as there: the tables,
the reader windows, 13C without types, and integrals rounded.

**Confirmation: one of two options.**
- **(a) Fresh cases (chosen).** These are BMRB metabolomics entries released after the
  extract was built (2026-11-05), chosen by the existing builder's rule
  (`scripts/build_bmrb_reference.py`): 1D 1H and HSQC on one sample, one solute, one of ARISE's
  solvents.
  - A counts-only step first reports how many there are, and how many have a snapshot formula or
    an HMBC. It shows no rank.
  - If at least 50 fresh cases can be ranked, they are the confirmation set. 50 is a floor fixed
    now so that a sign test can detect a clear effect. It is not tuned.
  - New formulas would need new PubChem snapshots, fetched by the existing workflow and recorded
    with their date.
- **(b) The held-out BMRB half again (258 cases).** Its result would be reported as a
  **description**, not a confirmation, for the reason in section 2.

If (a) gives fewer than 50 cases, it falls back to (b) and says so. The page then waits for the
chemist's decision.

## 4. Orderings and the choice

Each ordering is by carbon-fit tier first, then:
- **the base:** the page's key, 13C + 2 × HSQC + ½ × HMBC (HMBC only where scored);
- **the base + v × 1H (I2 O1)**, for v ∈ {0.5, 1, 2, 4}.

v = 4 is added because 2 was the edge of the earlier grid. The grid is fixed now.

**The choice.** On the tuning half, the lowest median rank wins. Ties are broken by more cases
ranked first, then the smaller v. Then the confirmation set is scored once with that v.

**Measures**, as before:
- the worst-case rank;
- median, 90th percentile, worst, ranked first and top 10;
- case by case: better, the same, worse.

Cases with and without an HMBC list are also reported separately.

## 5. Hypothesis

- **H3.** On the confirmation set, base + v × 1H ranks the true structure better than the base:
  a lower median rank, or the same median with more cases ranked first. It is tested with a
  two-sided exact sign test on the paired counts (ties dropped), at the 5% level.

**What happens next:**
- **If H3 holds on fresh cases:** the page adds v × 1H to its key whenever a 1H list is given.
- **If it fails, or only the description of option (b) is available:** the chemist decides.
- **Without an HSQC (all cases):** `p1h_scoring.md`'s H1 already supports 13C + 2 × 1H. Whether
  the page uses that is the chemist's decision. This method does not test it again.

## 6. Speed

The 1H score is added to `arise_bench` on the real benchmark case. bmse000050 sample 1 has a 1D
1H list in the BMRB extract. Its time is reported natively and in WebAssembly beside 13C, HSQC
and HMBC, in this measurement's PR. No new CI guard is added; the 0.3 s budget question stays
with the parked two-level scoring.

## 7. Limits

- **Few HMBC cases.** BMRB's HMBC lists are short and fewer than half the cases have one, so
  the HMBC term changes few ranks.
- **Mostly metabolites in D2O**, as in P4, P5 and `p1h_scoring.md`.
- **Fresh BMRB entries** come from the same kind of samples, so they confirm within that kind,
  not for natural products in organic solvents.

## Decisions (the chemist, 2026-12-26, before anything ran)

1. **Confirmation set: (a), fresh BMRB entries.** There is a floor of 50 ranked cases. Below
   that, it falls back to (b), the seen held-out half, as a description only.
2. **The weight grid is {0.5, 1, 2, 4}.**

## Changes

1. **Option (a) gives no cases, so the method falls back to (b)** (counted 2026-12-26, before
   any ranking).
   - **What "fresh" was to mean.** An entry is fresh if BMRB's `Original_release_date` (in
     the entry's `entry_information` frame) is after 2026-11-05, the day the extract was built.
     It must also pass the builder's rule.
   - **The count.** The builder's first filter is the API query
     `https://api.bmrb.io/v2/search/get_all_values_for_tag/Spectral_peak_list.Experiment_name?database=metabolomics`.
     Of its entries, those that list a "1D 1H" and an HSQC are the builder's candidates. On
     2026-12-26 they were 1,009 entries, the same set, entry for entry, as the extract's 1,009.
     So no fresh entry can pass the rule, whatever its release date.
   - **The newest candidates.** In the extract, the newest candidate was first released on
     2020-04-13. The 1,682 metabolomics entries with peak lists added since then (bmse011001
     onward, first released from 2020-09-15) all list only a "1D 1H" spectrum. Entry bmse011001
     is titled "NMR quality control of fragment libraries for screening".
   - **What follows.** The full-key result on the held-out half is reported as a
     **description, not a confirmation**, as section 3 says. H3 is reported with its sign test,
     but the test is on cases already seen by `p1h_scoring.md`'s held-out step. The page then
     waits for the chemist's decision. An independent confirmation needs new data with 13C,
     HSQC and 1D 1H, for example from NP-MRD, under its own method file.
2. **How the ranking is run** (fixed 2026-12-26, before any rank was computed).
   - **Cases.** These are `p1h_scoring.md`'s BMRB cases, with the same rules and tables. A case
     uses its HMBC list when it has one and every cross peak lies inside the reader windows. A
     case whose HMBC list falls outside them is still ranked, without the HMBC term, and is
     counted in the report. That is what a chemist would see after removing the list.
   - **The page's key** is computed as the page computes it (`key_of` in
     `src/pipeline/pipeline.cpp`): 13C + 2 × HSQC (B2) + ½ × the HMBC score (four-bond cost
     ½), the HMBC term only when the candidate has an HMBC score. A candidate whose 13C or HSQC
     score fails gets the cap for both and the test fails, as in P5 part C.
   - **Code and run.** The report is the test `CarbonFitReference.DISABLED_ProtonScoreFullKey`
     in `tests/filter/carbon_fit_reference_test.cpp`. It runs on GitHub Actions in
     `.github/workflows/p1h-ranking.yml` with the PR labels `run-p1h-full-counts` (counts only)
     and `run-p1h-full-ranking`. It writes every case's ranks to `full_key_cases.tsv`.
   - **Output order.** The report prints the tuning half (all five orderings and the choice),
     then the held-out half. Each half shows all cases, then those with and without an HMBC
     list: the base, the base + v × 1H, and the paired better/same/worse counts with the sign
     test.
