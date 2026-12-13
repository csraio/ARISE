# Future measurements and future work

Ideas that are worth doing but not started, with why they matter and the rules for doing
them fairly. Each one gets its own method file in `docs/methods/`, with hypotheses written
down before any result, when it starts. Measured results belong in `docs/results.md`, not
here.

## 1. A larger HSQC weight (from P4 part C)

**Where it comes from.** P4 part C (2026-12-12, run 49026599493) chose
13C + 2 × HSQC (variant B2) on the BMRB tuning half. 2 was the largest weight the method
allowed ({0.5, 1, 2}), so a larger weight might rank better. `docs/results.md` reports
w = 2 as "the edge of the grid, not re-tuned" and leaves the question open.

**Why it was not simply re-tuned.** Picking a new weight after seeing the results is like
fitting a calibration curve with the unknowns you are about to report, and then quoting
how accurately you measured them: the fit looks excellent, but the accuracy is circular.
The held-out BMRB half has now been scored and cannot be used again to choose or confirm a
weight.

**What is allowed.**
- **Exploring:** try w > 2 on the BMRB tuning half only. Report it in the Changes log of
  `docs/methods/p4_hsqc.md` as decided after the results, with no claim that it is
  confirmed.
- **Confirming:** settle the new weight first, in a method file, then score it once on
  cases nobody has looked at, for example a later BMRB release, NP-MRD, or HSQC lists
  from another source. Only that result can fairly say "a larger weight is better".

## 2. Filling the 1H table's gaps from NMRexp (a 1H version of P3)

**The idea.** P3 filled the 13C table's gaps with NMRexp spectra matched to atoms, and
shipped (2026-12-08). The 1H table (P4 part A) is trained on nmrshiftdb2 alone, about
6,000 records per half, so its gaps are proportionally larger than the 13C table's were.
NMRexp (CC BY 4.0, already credited) also has 1H spectra.

**A first look (2026-12-12; a quick check, not a result).** The first 40 MB of NMRexp's
file, about 33,000 1H spectra (22,574 with at most 25 heavy atoms), was read with RDKit.
The slice is the start of the file, a few papers, so it is not a random sample.
- **In favour:**
  - every peak lists how many hydrogens it holds ("2H", "3H");
  - in 99.9% of spectra these add up to the molecule's hydrogens (93% to all of them, the
    rest to those on carbon);
  - so a peak can be matched to a carbon with that many hydrogens, which the 13C lists
    cannot offer.
- **Against:**
  - **Ranges:** 32% of peaks are given as ranges (multiplets); 11% are wider than 0.1 ppm
    and can hold several carbons' hydrogens.
  - **Peak counts:** only 30% of spectra have one peak per distinct carbon with hydrogens.
    44% have fewer (overlaps) and 26% more (the two hydrogens of a CH2; OH and NH peaks).
  - **Solvent:** 89% is CDCl3, while the BMRB cases P4 is judged on are mostly in D2O, and
    1H shifts depend on solvent more than 13C shifts.

**What it would take.**
- **Matching:** a 1H self-training step that matches peaks to carbons using the hydrogen
  counts, sets rules for ranges, and leaves out OH and NH peaks. P3's tool matches by shift
  alone.
- **Leaving out test molecules:** every nmrshiftdb2 structure and every BMRB case
  structure.
- **Where it runs:** on GitHub Actions, as P3 did.

**How it would be judged.**
- **1H hold-out error:** the same split and measures as P4 part A.
- **BMRB ranking:** only on fresh cases. The held-out BMRB half has been scored and could
  serve only as a description.
