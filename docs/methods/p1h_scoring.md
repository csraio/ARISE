# Method: scoring each candidate against the 1D 1H spectrum

Status: written on 2026-12-26, **before any 1D 1H score was computed**. What was
looked at first:
- **The p-coumaric acid case** (`docs/results.md`, 2026-12-26). The chemist's 1H list, with its
  integrals, did not change the ranking, because ARISE reads a 1D 1H only for group
  suggestions.
- **Counts of the BMRB data.** All 694 BMRB cases have a 1D 1H list (3,847 peaks in all).
  - 2,287 peaks have a whole-number integral;
  - 553 have a fractional integral;
  - 1,007 have none.

No rank or score has been computed. Any change after a result is seen is listed under "Changes"
at the end, with its reason. The three open points of the draft were settled by the chemist on
2026-12-26, before anything ran (see "Decisions" at the end).

## 1. Question

> Does scoring each candidate's predicted 1H shifts against the observed 1D 1H peaks, with
> their integrals, put the true structure higher among its formula's PubChem candidates than
> 13C alone?

**Why.** A 1D 1H spectrum is the spectrum a chemist almost always has, often without an HSQC.
ARISE already predicts 1H shifts (the P4 table: hold-out MAE 0.260 ppm). It uses those
predictions only against an HSQC. A 1D 1H score brings that evidence to every case that has a
1H list, and it is the natural place for multiplicity later (the plan's steps 3 and 5).

## 2. The score

It is built like the 13C score (`predict::score_carbons`) and the HSQC score, so that the three
share a scale.

**Predicted peaks.**
- Carbons are grouped as for the 13C score: `chem::nmr_equivalence(...).most`.
- Every group whose carbons carry hydrogens gives one predicted 1H peak:
  - its shift is the median 1H prediction of its carbons (1H table, P4 part A);
  - its widest matched radius is kept;
  - its proton count is the total number of hydrogens on the group's carbons.
- Hydrogens on O, N and other heteroatoms are not predicted. The 1H table holds only hydrogens
  on carbon. They are handled in section 2.3.

### 2.1 Pairing by shift
Observed peaks are paired one-to-one with predicted peaks by smallest total cost
(`predict::min_cost_assignment`).
- **The cost of a pair** is `min(cap, |observed − predicted| / expected error)`.
- **The expected error** is P4 part A's 1H MAE at the prediction's widest matched radius:
  1.055, 0.497, 0.240, 0.170 and 0.090 ppm for radius 0 to 4.
- **cap** is the 13C score's, 12.
- **A predicted peak left without a partner** goes to the observed peak where it costs least.
  This is an overlap, as in the 13C score: two groups under one peak is common in 1H.

### 2.2 Integrals
**Read as the page reads them:** rounded to the nearest whole number of protons. A peak
without an integral has no count.

**Variant I1 (shifts only):** integrals are ignored.

**Variant I2 (shifts and integrals):**
- For every observed peak with a count, compare the count with the protons the candidate puts
  under it: the sum over the predicted peaks paired or overlapped onto it.
- The integral term is the total absolute difference, divided by the total observed count.
- It is added as `cap × term / 2`. A candidate that puts every proton exactly where the
  integrals say pays nothing. One that misplaces half of them pays a quarter of the cap.

The term is fixed now, not tuned. Which variant is used is chosen on the tuning half
(section 4).

### 2.3 Peaks the candidate cannot predict (the chemist's decision, 2026-12-26)
An observed peak left over after the pairing may be an OH or NH, which the table cannot
predict.

**The rule:**
- A leftover peak counts as **unknown**, not as unexplained, as long as the candidate has
  enough hydrogens on heteroatoms to account for it. Each leftover peak, taken in order of
  cost, uses up its proton count, or 1 without an integral.
- Any leftover peak beyond that is unexplained and costs `cap`.

So a candidate with an OH is not punished for a peak that may be its OH. A candidate with no
OH or NH is.

No shift for OH or NH is assumed. Where those protons appear depends strongly on the solvent
and the sample.

### 2.4 The score
The total cost (pairs, overlaps, unexplained peaks, and the integral term under I2) is divided
by the larger of the number of observed peaks counted and the number of predicted peaks.
Lower is better. Like every ARISE score, it only orders candidates and never removes one.

### 2.5 A per-sample 1H offset (the chemist's decision, 2026-12-26)
`hsqc_offsets.md` found that much of the gap between HSQC and 1D 13C coordinates is one
constant per sample, and variant B2 corrects it for the HSQC.

**The rule:** test the 1H analogue on the tuning half, as P4 tested B1 against B2.
- **O1:** no offset.
- **O2:** shift every observed 1H peak by the median of (observed − predicted) over the first
  pairing's pairs, then pair again.

Referencing and solvent both move a whole 1H spectrum, so O2 may help. Whether it does is
measured, not assumed.

## 3. Cases

**Primary: BMRB.**
- **The cases** are the same as P4 part C2: the 551 cases with a snapshot formula and the true
  structure among the cleaned candidates. The split is the same: 292 tuning (odd entries) and
  259 held out (even entries).
- **The tables** are the same: the shipped 13C table and the 1H table, both built without BMRB
  structures.
- **The peaks:**
  - the 13C peaks have no DEPT types, as in P4;
  - every row of the case's 1D 1H list is used, with its integral, as listed;
  - no assignment is used.
- **Lists left out:** a list with a coordinate outside io's shift windows is left out, as in P5.
- **Integrals:** rounded to whole protons, fractional ones included, as the page reads them
  (the chemist's decision, 2026-12-26).

**Why the held-out half can still test this.** It was seen in P4 and P5, but never with a 1D 1H
score, and nothing here is chosen on it. So its 1D 1H numbers are a first test, as P5 argued for
HMBC.

**Secondary: nmrshiftdb2.**
- These are the P2b records with a 1H extract record, as in P4's secondary set.
- Each record gets a 1D 1H list rebuilt from its assigned shifts: one peak per carbon group,
  with its proton count as the integral.
- The tables are two-fold, by ID parity.
- A rebuilt list has none of a real spectrum's overlaps or impurities, so this is an upper
  bound. It is a description only.

## 4. Orderings and the choice

Each ordering is by carbon-fit tier first, then:
- 13C alone (the baseline);
- the 1H score alone;
- 13C + v × 1H, for v ∈ {0.5, 1, 2}.

**The grid:** v ∈ {0.5, 1, 2}, integrals I1 or I2, offset O1 or O2: 12 combinations.

**The choice.** On the tuning half, the lowest median rank of the true structure wins. Ties are
broken by:
1. more cases ranked first;
2. then I2 before I1;
3. then O1 before O2;
4. then the smaller v.

The held-out half is scored once with that choice.

**Reported beside it, as a description:** when the case also has an HSQC (all BMRB cases do),
13C + 2 × HSQC against 13C + 2 × HSQC + v × 1H, with the chosen settings. This shows whether
the 1D 1H still adds something once an HSQC is given.

**Measures, as in P4 and P5:**
- the true structure's worst-case rank (ties count against it);
- median, 90th percentile, worst, ranked first, and top 10;
- case by case: better, the same, worse.

## 5. Hypotheses (tested on the held-out BMRB half)

- **H1.** 13C + 1H ranks the true structure better than 13C alone: a lower median rank, or the
  same median with more cases ranked first. Also reported case by case.
- **H2.** The 1H score alone carries information of its own. This is tested with mid-ranks,
  tier alone against tier then the 1H score, as P5's C-H2 was, so that "worse" is possible.

A two-sided exact sign test on the paired counts (ties dropped) is reported for each.

## 6. Tests, written first

**Unit tests for the new score** (`predict`), on hand-made predictions and peaks, covering:
- every case of section 2: pairs, overlaps, unknown and unexplained leftover peaks, and the
  integral term with and without counts;
- the offset;
- invalid input: an empty list, a non-finite shift, a negative integral.

**Tests on whole molecules.** Molecules come from PubChem by name, never typed by hand. Their
proton counts per group are checked against RDKit's hydrogen counts.

**The ranking report** is a disabled test beside P4's and P5's. It runs on GitHub Actions over
the snapshot release:
1. a counts-only run first (cases ranked and left out, never a rank);
2. then the real run.

## 7. Speed

The 1H score is timed in `arise_bench` beside 13C, HSQC and HMBC, on the real case. It pairs one
axis with fewer predicted peaks than the HSQC, so it is expected to cost less than the HSQC. That
is measured, not assumed.

## 8. Limits, stated now

- **Mostly metabolites in D2O.** BMRB is mostly metabolites in D2O, where OH and NH protons
  exchange away. Natural products in CDCl3 or DMSO, where they show, are under-represented.
- **The 1H table's labels.** Its label is the mean over a carbon's hydrogens. The two hydrogens
  of a ring CH2 that show two peaks are predicted as one.
- **Solvents are mixed.** The 1H table mixes solvents, and so do the cases.
- **No multiplicity yet.** That is the plan's later step, which this score is built to take.
- **The held-out half has been seen** in P4 and P5, though never with this score.

## Decisions (the chemist, 2026-12-26, before anything ran)

1. **BMRB's fractional integrals (553 peaks)** are rounded to whole protons, as the page does.
   The I1/I2 grid shows whether integrals help on these data.
2. **Leftover peaks** are unknown, up to the candidate's count of hydrogens on heteroatoms
   (section 2.3).
3. **The per-sample 1H offset** is in the grid: O1 against O2 (section 2.5).

## Changes

**Details fixed while building the score and the report (2026-12-26), before any score or rank
was computed.** The method left these points open. None was chosen by looking at a result.

- **Which leftover peaks are unknown.** Section 2.3 says "in order of cost", but every leftover
  peak costs the same, `cap`. So the order is fewest hydrogens first: the rounded integral, or 1
  without one. Ties go by list order. This lets the candidate's heteroatom hydrogens cover as
  many peaks as they can.
- **The integral term counts only peaks that hold a group.** A leftover peak is already counted
  as unknown or unexplained, so it is left out of the term rather than counted twice.
- **A group without a 1H prediction costs one expected error** (`unknown`, 1), as in the HSQC
  score. It neither helps nor sinks the candidate.
- **Hydrogen counts.** A group's hydrogens are ARISE's own counts on its carbons.
  `tests/chem/reference_test.cpp` checks these against RDKit (section 6).
  `ScoreProtons.TheGroupsCarryEveryHydrogenOnCarbon` checks that the groups carry every hydrogen
  on carbon.
- **The reader-window rule (section 3) covers the 1D 1H list too.** A list with a shift outside
  `io::kMinProtonShift` to `kMaxProtonShift` is left out, as the page would refuse it.
- **The HSQC description (section 4).** The tuning half's choice of v and variant is carried
  over unchanged to the HSQC base: 13C + 2 × HSQC (B2) against the same plus v × 1H.
- **The secondary set's rebuilt 1H list** has one peak per distinct 1H shift, not one per carbon
  group. Its integral is the number of hydrogens on the carbons at that shift.
  - Equivalent carbons share a shift, so this is one peak per group, except where two groups
    have the same listed shift. A real spectrum would show those as one peak.
  - Its tables are P4's secondary tables: two-fold, nmrshiftdb2 only.
  - A record whose structure is in its 1H table's training half is dropped, as in P4.
  - It is ranked with BMRB's chosen v and variant.
