# Method: P5, checking each candidate against the HMBC

Status: written on 2026-12-13, **before any P5 result was seen**: no HMBC list had been
extracted and no bond distance or HMBC score computed. The only things looked at first were
counts of what exists: 198 BMRB metabolomics entries have a peak list named
"2D [1H,13C]-HMBC" (all of them also have a 1D 1H and an HSQC list; 180 are entries of the
current BMRB cases), and one entry's list was opened to see that its peaks are assigned to
atoms. The nmrshiftdb2 nmredata file (sha256 `831a31e7…720`) holds 104 2D lists marked
`CorType=HMBC`. Results go to `docs/results.md` as each part runs; any change to this method
after a result is seen is listed under "Changes" at the end, with its reason.

P5 has three parts, each its own PR: **A**, how many bonds real HMBC cross peaks span; **B**,
scoring a candidate against an HMBC; **C**, ranking with 13C, HSQC and HMBC together. A
fourth step, putting HMBC on the page, follows only if part C's first hypothesis holds.
This file fixes A to C now, so that B and C cannot be tuned to the results of A or B.

**Why HMBC is used this way** (ADR 0004 and the plan's survey of published tools): an HMBC
cross peak links a hydrogen with a carbon a few bonds away. A candidate explains a cross peak
when it has a hydrogen and a carbon at the right shifts that few bonds apart. A cross peak
the candidate cannot explain counts against it; a correlation the candidate would allow but
the spectrum does not show counts for nothing, because absent HMBC peaks are common. HMBC
never removes a candidate; it only adds to the ranking score.

## Part A: how many bonds real HMBC cross peaks span

### A1. Question

> In assigned experimental HMBC lists, how many bonds separate each cross peak's hydrogen
> from its carbon?

Part B must decide which distances count as explained. Part A gives the measured shares
instead of a rule typed from memory, and the distances of the HMBC coordinates from the 1D
13C and HSQC peaks, which set part B's matching tolerances.

### A2. Data

Both sources are primary (the chemist's decision, 2026-12-13; see "Changes"): BMRB is the
realistic one, with real HSQC lists but few HMBC peaks per spectrum; nmrshiftdb2 has many
more peaks per spectrum but no real HSQC.

- **BMRB.** For every current BMRB case (`tests/data/reference/bmrb_cases.tsv`), the
  HMBC list recorded on the case's sample, if any, with each peak's 1H and 13C coordinates
  and the atoms they are assigned to, mapped to the case's structure exactly as the HSQC
  lists are (`scripts/build_bmrb_reference.py`). Written to a new file,
  `tests/data/reference/bmrb_hmbc.tsv`, by a new mode of that script that reads only the
  HMBC lists of the listed cases, so the existing reference files do not change. Peaks
  without an assignment on both axes are counted and left out.
- **nmrshiftdb2.** Every `CorType=HMBC` list of a record in scope (as the 13C extract), its
  signal labels resolved to atoms through the record's assignment block, into
  `tests/data/reference/nmrshiftdb2_hmbc.tsv` by `scripts/build_reference_sets.py`. Its peaks
  come from contributors' assignments rather than a curated metabolomics pipeline.

Licences: BMRB's terms (`BMRB_NOTICE.md`) and the nmrshiftdb2 Database License, as for the
existing reference files.

### A3. The distance

For a cross peak whose hydrogen sits on heavy atom X and whose carbon is atom Y, the bond
count is n = 1 + (bonds on the shortest path from X to Y in the molecule graph), so n = 1 when
X is Y (a one-bond peak that came through), 2 when X is bonded to Y, and so on. The path is
computed by a new `chem` helper on ARISE's own molecule graph (tested first against
hand-counted paths in molecules fetched from PubChem by name). When an axis is assigned to
several atoms (equivalent or ambiguous), the smallest n over the choices is used, and how
often that happens is reported.

### A4. Measures

Per source, for hydrogens on carbon and hydrogens on other atoms separately:
- the number of cross peaks, and of entries or records;
- the share at n = 1, 2, 3, 4 and 5 or more, with 95% Wilson intervals;
- the share of peaks with an ambiguous assignment.

For part B's tolerances, on BMRB only (the same samples as the 1D lists):
- each cross peak's 13C coordinate's distance to the nearest 1D 13C peak, and its 1H
  coordinate's distance to the nearest HSQC 1H coordinate; median, 90th and 95th percentile.

**Expectations, stated before the results** (descriptions, not tests):
- **A-E1.** On BMRB, at least 90% of cross peaks with a hydrogen on carbon span 2 or 3 bonds.
- **A-E2.** 4-bond peaks occur but are under 10%; 5 or more bonds are under 1%.

## Part B: scoring a candidate against an HMBC

### B1. Matching cross peaks to the candidate's atoms

Two steps, so that spectrum-only code stays apart from molecules (ADR 0003):
1. **`hmbc` module (spectra only).** For each HMBC cross peak (h, c): the HSQC cross peaks
   whose 1H coordinate is within `tol_H` of h, and the 1D 13C peaks within `tol_C` of c.
2. **`predict::score_hmbc` (with the molecule).** The 13C score and the HSQC score have
   already paired each 1D 13C peak and each HSQC cross peak with groups of the candidate's
   atoms (`CarbonScore::groups`, `HsqcScore::slots`). The cross peak's hydrogen side is the
   set of carbons paired with its matching HSQC cross peaks; its carbon side, the set of
   carbons paired with its matching 13C peaks. Its distance is the smallest n over every
   pair from the two sets.

**Tolerances, by rule:** `tol_H` and `tol_C` are the 95th percentiles part A measures on BMRB
(A4), rounded up to the next 0.01 ppm. They are not tuned further.

### B2. Counting

- **Not counted (unknown):** a cross peak with no matching HSQC cross peak (its hydrogen may
  sit on O or N, or be hidden in the HSQC) or with no matching 13C peak. Like "no cross peak =
  unknown" in P4, a gap in the data is never held against a candidate.
- **Explained:** n = 2 or 3.
- **Four-bond:** n = 4, at a cost λ, a share of a full miss.
- **Unexplained:** n = 1 or 5 or more, or no path.

The HMBC score is the mean cost over the counted cross peaks, with an explained peak costing
0, a four-bond peak λ × cap and an unexplained one cap (the 13C score's cap, so that the three
scores share a scale). With no counted cross peak a candidate has no HMBC score, and its
ranking falls back to 13C and HSQC.

Whether n = 1 is explained is decided by part A: if A finds that one-bond peaks make up
more than 2% of BMRB's assigned cross peaks, n = 1 is treated as explained, since the
spectra then show them routinely. Otherwise it stays unexplained.

### B3. Tests

`hmbc` and `score_hmbc` get unit tests first: hand-made peak lists with known matches;
candidates from PubChem by name with hand-counted paths; every counting case above,
including the empty and the all-unknown lists; invalid input (empty lists, non-positive
tolerances, λ outside 0 to 1).

## Part C: ranking with 13C, HSQC and HMBC

### C1. Question

> Does adding the HMBC score to the shipped 13C + 2 × HSQC ranking put the true structure
> higher among its formula's PubChem candidates?

### C2. Cases and split

Each source is its own set, with its own split, choice and hypotheses; neither set's results
inform the other's choice.

**BMRB.** The BMRB cases with an HMBC list that P4 part C ranked (formula in the snapshot release
`pubchem-snapshots-2026-12-10`, true structure among the cleaned candidates). The split is P4's:
odd entries tune, even entries are scored once. The even half was used to describe P4's
HSQC ranking but never with HMBC, and nothing in P4 was chosen on it, so its HMBC numbers
are a first test of HMBC. That is reported with the results.

Tables and base ranking: the shipped configuration that P4 part C2 measured: the 13C table
filled from NMRexp, the 1H table, 13C + 2 × HSQC with B2, all built without BMRB structures.

**nmrshiftdb2.** The records with an HMBC list (part A's file) whose formula is in the snapshot
release and whose structure is among the cleaned candidates, with an HSQC rebuilt from their
assigned 1H and 13C shifts and 13C peaks without types, as P4 part C's secondary set. Tables
are two-fold, as there: records with odd IDs are scored with tables built from the even-ID
records, and the other way round; the NMRexp filling is applied to both folds as in the
shipped table, leaving out every structure of the set. Odd-ID records tune; even-ID records
are scored once. Base ranking: 13C + 2 × HSQC with B2, the shipped choice. Since its HSQC has
none of a real spectrum's gaps, the base is stronger here than on real data.

### C3. Orderings and the choice

Each ordered by the carbon-fit tier, then:
- the base score (13C + 2 × HSQC, B2);
- HMBC alone (ties broken by the base score);
- base + v × HMBC score, for the grid v ∈ {0.5, 1, 2} × λ ∈ {0, 0.5, 1}.

On each set's tuning half, v and λ are chosen by the lowest median rank of the true structure, ties
broken by more ranked first, then the smaller v, then the smaller λ. The set's other half is
scored once with that choice.

**For the page (part D):** if C-H1 holds on one set only, that set's choice is used; if it
holds on both and the choices differ, BMRB's is used, since its HSQC is real.

Every rank is the true structure's worst-case rank (ties count against it), reported as
median, 90th percentile, worst, ranked first and in the top 10.

### C4. Hypotheses (tested on each set's held-out half)

- **C-H1.** Base + HMBC ranks the true structure better than the base: a lower median rank, or
  the same median with more ranked first. Also reported case by case (better, same, worse).
- **C-H2.** HMBC alone carries information of its own: case by case against the tier alone,
  more cases better than worse. Ranked with mid-ranks, without a base tie-break (see Changes,
  "how C-H2 is tested").

A two-sided exact sign test on the paired counts (ties dropped) is reported for each, per
set.

### C5. Limits, stated now

- **Small, and BMRB's lists are short:** 180 BMRB cases have an HMBC list, but with 653 cross
  peaks in all (73 lists hold one peak), and fewer cases have a snapshot formula, so each
  BMRB half holds perhaps 60 to 80 cases with a few peaks each. nmrshiftdb2 has 104 HMBC lists
  (2,580 cross peaks, median 19 per list) before its formulas and 1H records are checked.
  Differences of a few ranks are not resolved.
- **nmrshiftdb2's HSQC is rebuilt** from assignments, so its base ranking is better than real
  data would give, which may leave HMBC less to add there.
- **Metabolites in D2O:** BMRB is mostly small polar metabolites, where hydrogens on O and N
  exchange away. Natural products in CDCl3 or DMSO, with NH and OH correlations, are not
  represented.
- **Assigned lists:** BMRB and nmrshiftdb2 list the peaks someone assigned, which may leave
  out unassignable artefacts that a chemist's raw peak pick would include.

### C6. Running it

As P4 part C: a hand-started GitHub Actions workflow over the snapshot release, first in a
counts-only mode (cases ranked and left out, no ranks), then once for real. The report and
every case's ranks go into `docs/data/p5_hmbc/`.

## Changes

- **Part C, two primary sets (2026-12-13), before any HMBC result.** The method first made
  nmrshiftdb2 a secondary set. Building part A's BMRB file showed BMRB's HMBC lists are short:
  653 cross peaks over 180 cases, 149 of them without assigned atoms, and 73 lists of one
  peak. With so few peaks, BMRB alone could hardly show whether HMBC helps. Counting
  nmrshiftdb2's lists (2,580 cross peaks over 104 lists) showed it far richer per spectrum.
  (After its scope rules, nmrshiftdb2 keeps 883 assigned cross peaks from 42 records, about 21
  per spectrum, against BMRB's 504 assigned peaks over 180 spectra, about 3 per spectrum; the
  decision did not depend on the larger figure.)
  The chemist decided both sources are primary, each with its own split, choice and
  hypotheses. Only these counts had been seen: no bond distance, HMBC score or rank had been
  computed.
- **Part A, the coordinate gaps (2026-12-13), after seeing them.** The first run gave a 1H gap
  p95 of 29 ppm. Every BMRB list behind it is one ARISE's own readers reject: folate's
  (bmse000299) HSQC list has its 1H and 13C columns swapped, and bmse000494's HMBC list has a
  1H coordinate of 989. The gap measurement now leaves out a spectrum whose HMBC, 1D 13C or
  HSQC list has a coordinate outside io's shift windows (`io::kMinProtonShift` to
  `kMaxProtonShift`, `io::kMinCarbonShift` to `kMaxCarbonShift`), as the page would refuse
  such a list. This rule existed before P5 and was not tuned. It leaves out 2 spectra (151
  cross peaks). The bond counts use assignments, not coordinates, and are unchanged. Part C
  applies the same rule to every list it reads.
- **Part C, how C-H2 is tested (2026-12-13), before any part C result.** As stated, C-H2
  compares the tier then HMBC (ties broken by the base score) against the tier alone, with
  worst-case ranks. Under worst-case ranks a further sort key can only lift the true structure,
  so "worse" cannot occur and the sign test passes whatever HMBC contains; the base tie-break
  would also bring in 13C and HSQC information. (P4's C-H2 had the same property: it reported
  0 worse by construction.) The chemist decided that C-H2 alone uses **mid-ranks**: candidates
  tied with the true structure share the middle place, 1 + (candidates ahead) + (candidates
  tied) / 2, and HMBC alone has no base tie-break. Both orderings of C-H2 (tier alone; tier,
  then the HMBC score with the λ chosen on the tuning half) are ranked this way. If HMBC carried
  no information, the true structure would fall above and below the middle of its tier about
  equally often, so the sign test has a real null. Everything else in part C, C-H1 included,
  keeps worst-case ranks. Two details the method left open are fixed here, also before any
  result: a candidate with no HMBC score (no counted cross peak) gets an HMBC term of 0 in every
  ordering, as B2's fall-back says; and the base is computed from the same 13C and HSQC (B2)
  scores whose pairings `score_hmbc` reads. For nmrshiftdb2, every table (both 13C folds, the
  NMRexp filling and both 1H folds) leaves out every structure of the set, so a record whose
  structure appears under another ID of the other parity is still scored without it, where P4
  instead dropped such records. The run's counts-only mode ranks every formula but prints only
  how many cases were ranked and left out, by reason.
