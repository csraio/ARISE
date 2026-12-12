# Method: how far HSQC coordinates lie from the same atoms' 1D peaks (BMRB)

Status: P4's first measurement, requested by the chemist on 2026-12-11. **It is descriptive,
not a test of a hypothesis stated in advance.** Its headline numbers (the median and 90th
percentile gaps, and the size of the per-sample constant shift) were first seen in an
exploratory pass on 2026-12-11, using the same matching rule. This file then fixed the method
as written below, adding the confidence intervals and the split by solvent; the committed
results come from this method. Any later change is listed under "Changes" at the end, with
its reason.

## 1. Question

P4 scores a candidate by pairing each observed HSQC cross peak with the candidate's predicted
(1H, 13C) pairs (ADR 0004). Each predicted pair comes from shift tables trained on 1D shifts.
So the pairing needs to know:

> How far does an HSQC cross peak's 1H and 13C coordinate lie from the same atoms' peaks in
> the 1D 1H and 13C spectra of the same sample, and how much of that gap is one constant
> shift per sample rather than scatter between peaks?

The answers set how much room the HSQC pairing allows on each axis, and whether ARISE should
estimate a constant shift per sample. This measurement does not try to explain where the
gaps come from.

## 2. Data

The BMRB reference lists already committed for ARISE's tests (`tests/data/reference/`,
built 2026-11-05 by `scripts/build_bmrb_reference.py` from BMRB metabolomics entries via
api.bmrb.io; terms in `BMRB_NOTICE.md`):
- `bmrb_cases.tsv`: 694 samples, each with its solvent and structure;
- `bmrb_peaks.tsv`: each sample's peak lists (1D 1H, 1D 13C when deposited, DEPT, HSQC),
  with BMRB's assignments mapped to the structure's atoms. A 1H or HSQC 1H coordinate is
  assigned to the atom carrying the hydrogen; a 13C coordinate to the carbon.

Solvents: D2O 476 samples, CDCl3 135, other 83 ((CD3)2SO 39, CD3OD 19, C6D6 13, (CD3)2CO 12).
The 1D lists and the HSQC list of one sample come from the same BMRB entry and sample.

## 3. Matching an HSQC coordinate to a 1D peak

For each HSQC cross peak and each axis separately:
1. Take the cross peak's assignment on that axis: a set of atoms (BMRB assigns one peak to
   several atoms when they are equivalent, e.g. "1,3"). A cross peak with no assignment on
   that axis is *unmatched*.
2. Take the sample's 1D peaks on that axis (1D 13C for the 13C axis, 1D 1H for the 1H axis)
   whose assignment is exactly the same set of atoms, in any order.
3. If there are none, the cross peak is *unmatched* on that axis. If there are several (a
   multiplet listed as separate peaks, for example), the nearest one is used.
4. The *gap* is the HSQC coordinate minus that 1D peak's shift, in ppm.

No shift is used to decide a match; only BMRB's assignments are. So the gaps are not biased
towards small values by the matching itself.

## 4. What is measured

For each axis (13C, 1H), over all samples and separately for D2O, CDCl3 and the other
solvents:
- **gap**: |gap| for every matched cross peak: median, 90th, 95th and 99th percentiles, and
  the share of gaps at or below fixed values (13C: 0.05, 0.1, 0.2, 0.5, 1 ppm; 1H: 0.005,
  0.01, 0.02, 0.05, 0.1 ppm).
- **gross**: the share of matched gaps beyond 5 ppm (13C) or 0.5 ppm (1H). Gaps that large
  are taken to be a mislabelled or mis-assigned peak, not a measurement difference. These
  limits were set after the exploratory pass showed gaps up to 118 ppm (13C) and 7.7 ppm
  (1H); they are reported so a reader can judge them.
- **offset**: for each sample with at least 3 gaps within the gross limits on that axis, its
  *constant shift*: the median of its signed gaps. Reported as |constant shift| over samples,
  and its median with sign (**signed**), which says whether HSQC coordinates sit higher or
  lower than the 1D peaks.
- **residual**: for those samples, |gap − the sample's constant shift| for each gap within
  the gross limits: what is left after removing one constant shift per sample.

Percentiles are nearest-rank: the smallest value with at least that share of values at or
below it.

## 5. Statistics

Cross peaks of one sample are not independent (one referencing choice affects them all), so
the 95% intervals come from a bootstrap over samples: samples are drawn with replacement, all
of a drawn sample's values are kept, and the statistic is recomputed; 2,000 resamples, seed
20261211, interval = the 2.5th and 97.5th percentiles (nearest-rank) of the resampled
statistic. The same seed is used for every statistic, so each is reproducible on its own.

## 6. Limitations

- **The samples are mostly metabolites in D2O.** Small polar molecules, measured by
  metabolomics groups. Typical organic samples (larger, less polar, in CDCl3) may differ; the
  CDCl3 group (135 samples) is the closest to them here and is reported separately.
- **Whether a gap is "real" cannot be told from the lists.** BMRB deposits picked peaks, not
  spectra. A gap may come from referencing, digital resolution, how a multiplet's centre was
  picked, or a deposition error; this measurement does not separate them.
- **The residual is biased low for samples with few peaks.** The constant shift is the median
  of the sample's own gaps, so with 3 gaps the middle one has a residual of exactly 0. The
  residual therefore understates the scatter that remains in small samples.
- **The gross limits were set after seeing the data** (section 4). They affect only the
  offset and residual measures; the gap measures use every matched cross peak.
- **Unmatched cross peaks are left out.** A cross peak whose atoms have no 1D peak on an axis
  (13C 1D lists are missing for some samples) does not contribute on that axis.

## 7. Reproducing

Standard library Python only, a minute on a laptop:

    python3 -I -m unittest discover -s scripts -p 'test_measure_hsqc_offsets.py'
    python3 -I scripts/measure_hsqc_offsets.py \
        --peaks tests/data/reference/bmrb_peaks.tsv \
        --cases tests/data/reference/bmrb_cases.tsv \
        --out docs/data/hsqc_offsets/summary.tsv

The output's header records the seed, the number of resamples and the unmatched counts. The
results are in `docs/results.md` ("HSQC coordinates vs 1D peaks").

## Changes

None yet.
