# ADR 0004: Engine 2 ranks candidates by predicting their spectra ("predict, then compare")

Date: 2026-12-07 · Status: accepted (decided by the chemist on 2026-12-06)

## Context
Engine 1 narrows a PubChem formula search with cheap, hard evidence: DEPT carbon types and
peak counts, symmetry, and the functional groups the chemist confirms (ADR 0002). It
cannot answer the chemist's next question about each remaining candidate: would this
molecule give *my* spectra? Many candidates survive pruning. On the 114 tuning records
of the P2 benchmark, the true structure's median rank with full DEPT was 38 (see
`docs/results.md`).

There are two ways to use 13C, HSQC and HMBC data against a candidate list:

1. **Rebuild:** assemble the molecule from the spectra, as structure-generation programs
   do. A computer must try a very large number of ways of joining fragments, so it is
   slow, and it is only needed when the right molecule is not in PubChem.
2. **Verify:** predict each candidate's spectra and measure how well they match. Each
   check is one fast prediction plus one matching step.

PubChem already supplies the candidates (ADR 0002), so verifying is the fast and natural
choice. Measuring whether HSQC peaks could be turned into carbon-type suggestions (PR #43)
showed a gain, but the chemist judged it not worth a separate code path. HSQC and HMBC
should instead be used the way a chemist uses them: as a picture that each candidate must
match.

The chemist set these requirements on 2026-12-06:
- **Speed and accuracy together.** Scoring every surviving candidate takes at most about
  0.3 s in the browser.
- **Download size.** The prediction data the page downloads once is at most about 40 MB.
  It was 20 MB at first; the chemist raised it on 2026-12-07.
- **Open data may be used**, since ARISE is free and open source.
- **No chemistry from memory.** Every number the engine uses is measured from data, and
  every claim is tested against outside data.

## Decision
**Engine 2 ranks candidates by predicted spectra; it never eliminates.** For each
candidate that survives pruning:

1. **Predict its 13C shifts** with a 2D lookup table (module `predict`):
   - each carbon's surroundings are coded out to 4 bonds (`chem::sphere_codes`, a
     HOSE-like code);
   - the table holds the median and spread of the shifts seen for each code;
   - a carbon is looked up at its widest radius first, falling back to narrower ones.
     A carbon the table has never seen at any radius is "unknown", never evidence
     against the candidate.
2. **Pair the observed peaks with the predicted carbons** by optimal matching (the
   Hungarian algorithm, `predict::min_cost_assignment`):
   - each pair's cost is the error divided by the measured error expected at that
     radius, capped;
   - DEPT types, when known, only allow pairs of the right type.
3. **Rank by the remaining cost** (`predict::score_carbons`), after engine 1's tier. The
   chemist sees the ranked list and each candidate's peak-to-carbon pairing.

**Later steps follow the same pattern.** Each is added only if it improves held-out
ranking:
- HSQC (1H and 13C pairs);
- HMBC (bond-path checks on the molecule graph);
- 3D refinement of the top ~10 candidates (PubChem's precomputed conformers, fetched by
  the page).

The milestones are P1–P6 in `docs/results.md`.

**HSQC is handled in one place.** The chemist decided on 2026-12-07 that P4 builds HSQC as
a whole: scoring, the chemist's choice of edited-HSQC sign, a warning when the other sign
fits clearly better, and "no cross peak = unknown". It is not built as a separate
carbon-typing route first.

**Training data:**
- **nmrshiftdb2** gives the assigned 13C shifts. Tables are trained on even IDs and
  tested on odd IDs, and the reverse, so no record is scored by a table that saw its
  structure.
- **NMRexp** gives millions of unassigned spectra (Wang & Zhu, Sci. Data 2025;
  Zenodo 17296666; CC BY 4.0). They are used through self-training: the table assigns
  NMRexp peaks, and only confident, one-to-one pairs are kept. Those labels fill only
  codes nmrshiftdb2 never showed (`ShiftTable::filled_from`).
- **No neural network for now.** The plan had a small 2D graph network trained the way
  arXiv 2601.18524 trains on NMRexp (P3b), compared head-to-head with the table. The
  chemist shelved it on 2026-12-08 (see Amendments).
- **DFT shift sets** are not used as training data or as a judge. They are kept only as a
  possible filler for gaps that testing shows.

**Where the work runs:**
- Heavy development computing (NMRexp self-training, network training, benchmark
  fetches) runs on hand-started GitHub Actions workflows, never on a developer's
  machine. The results come back as an artifact and enter `main` only through a normal,
  tested pull request.
- The engine stays offline (golden rule 5): the page fetches tables and conformers and
  hands them to the engine as data.

## Consequences
- **Prediction only reorders.** The "rank, don't delete" rule holds: a poor score never
  removes a candidate, and a missing prediction never counts against one.
- **Every default is measured on held-out data.** The radius, the expected errors per
  radius and the cap were tuned on the 114 P2 records. They were then confirmed, frozen,
  on a fresh 894-record benchmark of 50 formulas chosen by a fixed-seed rule set before
  any result was seen. Any later re-tuning is reported as such.
- **New sources must improve the benchmark.** A new data source or model is kept only if
  it improves ranking on that confirmation benchmark, and only within the speed and size
  budgets.
- **Results get written down as they land.** Every reported number carries its data
  version, command, date and, where used, its GitHub Actions run ID; they are collected
  in `docs/results.md`.
- **Structure elucidation without PubChem** (the rebuild route) is out of scope until a
  "compound not in PubChem" feature is planned.

## Amendments
- **2026-12-08: P3b shelved (the chemist's decision).** The gap-filled table ships as the
  13C predictor. A network ARISE trains itself would bring a PyTorch training pipeline,
  exported weights, C++ inference code and wasm speed checks, for a gain that is plausible
  but unproven on top of P3. With full DEPT the true structure already ranks first in 55%
  and in the top 10 in 92% of the confirmation benchmark (58% and 92% with the gap-filled
  table), so the larger remaining gains are
  expected from new evidence (P4 HSQC with 1H, P5 HMBC). If a network is revisited, an
  existing published model is tested against the table on the same benchmark, after its
  licence and any overlap between its training data and the benchmark are checked, rather
  than ARISE designing its own.

## References
- Jonas & Kuhn 2019, HOSE codes and graph networks on nmrshiftdb2,
  doi:10.1186/s13321-019-0374-3 (2.85 ppm HOSE baseline, cited in
  `tests/predict/shift_holdout_test.cpp`).
- Wang & Zhu, NMRexp, Sci. Data 2025; https://zenodo.org/records/17296666 (CC BY 4.0).
- arXiv 2601.18524: training on NMRexp with a sorted-set loss.
- Bolton et al. 2011, PubChem3D conformers, doi:10.1186/1758-2946-3-4.
