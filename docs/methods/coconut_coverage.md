# Method: coverage of natural products by the 13C shift table (COCONUT)

Status: method fixed 2026-12-10, before any full-scale result was seen. Results go to
`docs/results.md` when the measurement has run; any change to this method after that is
listed under "Changes" at the end, with its reason.

## 1. Question

ARISE predicts a carbon's 13C shift by looking up its surroundings in a table built from
measured spectra (ADR 0004; `predict::ShiftTable`). A carbon whose surroundings the table
has seen only in a narrow form gets a less reliable prediction. The question is:

> For natural products, what share of carbons does the shipped table match only weakly,
> and which surroundings are missing?

The chemist's hypothesis (2026-12-10) is that natural products are covered poorly: they
have dense ring systems and many stereocentres, and the table was built mostly from
simpler molecules. This measurement tests that. It diagnoses gaps; it does not fill them.

## 2. What is measured

**Sphere codes.** For every atom, ARISE computes one 64-bit code per radius r = 0…4
(`chem::sphere_codes`, documented in `include/arise/chem/perception.hpp`):
- radius 0 describes the atom alone: element, isotope, charge, hydrogens, heavy neighbours
  and the size of the smallest ring through it;
- radius r + 1 adds the radius-r codes of its heavy neighbours, each paired with its bond
  kind.

So the radius-r code describes everything up to r bonds away. Two atoms with equal codes
have equal surroundings as far as the code sees. The code does not encode stereochemistry.

**Widest matched radius.** The predictor (`predict::predict_carbon_shifts`) tries each
carbon's radius-4 code first, then narrower ones, until the table holds the code. The
radius it stops at is the carbon's *widest matched radius*: 4 is the best, 0 means only
the atom itself was recognised, and −1 means nothing matched. This measurement counts the
carbons at each widest matched radius (`tools/table_coverage`).

**Why the radius matters.** ARISE's own hold-out measurement (P1 in `docs/results.md`,
`CarbonShiftHoldout`) shows how the prediction error depends on the radius:

| Widest matched radius | Mean absolute error (ppm) |
|---|---|
| 4 | 0.761 |
| 3 | 1.705 |
| 2 | 2.541 |
| 1 | 6.090 |
| 0 | 19.21 |

That measurement used nmrshiftdb2 molecules, not natural products, so for natural products
the radius is a proxy for reliability, not a measured error.

**Weak match.** A carbon is *weakly matched* when its widest matched radius is 2 or less,
or it has no match. This follows the chemist's wording, "a weak 1–2 bond match": radius 2
covers atoms up to 2 bonds away. Every radius is also reported on its own, so the
conclusions do not hang on this one cut-off.

**Missing surroundings.** For each carbon matched below radius 4, the tool records the code
one radius wider than its match: the first surrounding the table lacks. Summed over
molecules, these show which surroundings are missing most often. Each comes with an
example molecule and atom, and `arise_explain_code` decodes it.

## 3. Data

| Data | Version | Use |
|---|---|---|
| COCONUT 2.0 (natural products) | Zenodo record 13897048 (doi:10.5281/zenodo.13897048), "Version v3", published 2024-10-04; file `coconut-10-2024.csv.zip`, MD5 `1d49f92a26f20eeabe449980b8c17307` (Zenodo's listing; checked by the script) | the structures measured |
| nmrshiftdb2 13C extract | `tests/data/reference/nmrshiftdb2_13c_all.tsv` (its header records the source) | the table's base; the reference set |
| NMRexp self-trained labels | `data/nmrexp_13c_labels.tar.gz` (P3; workflow run 48103500917) | fill the table's gaps, as shipped |

**Why this COCONUT version.** COCONUT publishes a new release every month. The October 2024
release is the newest with a DOI and published checksums, so anyone can fetch the same
bytes. The newer releases on the COCONUT website (December 2026 at the time of writing)
have neither.

**Licence.** The Zenodo record lists Creative Commons Attribution 4.0. The COCONUT download
page says COCONUT data is released under CC0. ARISE redistributes no COCONUT structures:
only counts, plus COCONUT identifiers as examples. Either licence allows that, and COCONUT
is cited (section 10).

## 4. Preparing the structures

`scripts/build_coconut_coverage.py inputs`, with the pinned RDKit (2025.09.3):
1. **Read.** RDKit reads each entry's `canonical_smiles`. Entries RDKit cannot read are
   counted and left out.
2. **Scope.** Only molecules in ARISE's scope are kept: net-neutral, one fragment, no
   radicals, and only ARISE's elements (`build_reference_sets.in_scope`, the same rule used
   for every ARISE data set). Entries out of scope are counted.
3. **Structure as ARISE sees it.** Each molecule is written as a Kekulé SMILES without
   stereo marks, exactly as the nmrshiftdb2 extract was written. Since sphere codes ignore
   stereochemistry, stereoisomers are the same structure to ARISE. Entries that give the
   same text are merged into one structure, and the first identifier is kept. The number
   merged is reported, and each structure counts once.
4. **Already known?** Each structure is marked by whether its InChI skeleton (formula,
   connections and hydrogens; `build_reference_sets.inchi_skeleton`) appears in the
   nmrshiftdb2 extract or among the NMRexp-labelled molecules. A known structure is matched
   by its own training data, so it says nothing about gaps. The main results use
   *unseen* structures (in neither source).
5. **Descriptors.** Each structure gets three counts from RDKit: heavy atoms; rings
   (`CalcNumRings`, the smallest set of smallest rings); and stereocentres
   (tetrahedral centres from `FindPotentialStereo`, assigned or not). The stereocentres
   come from the original entry, before the stereo marks are dropped.

ARISE's own SMILES reader then reads each structure. Any it rejects are counted (reader
status "unreadable") and left out of the shares.

## 5. Tables and comparison sets

Natural products could look poorly covered simply because the table is incomplete for
*any* new molecule. So the measurement compares them with a reference set measured the
same way, using the same table:

| Set | Table | Answers |
|---|---|---|
| `heldout-even`: nmrshiftdb2 odd-ID records whose structure no even-ID record has, one per structure | even-half table | coverage of new molecules *like* the training data |
| `coconut-even`: COCONUT structures | even-half table | coverage of natural products, same table |
| `coconut-shipped`: COCONUT structures | shipped table | the coverage users actually get |

The even-half table is built from even-ID nmrshiftdb2 records, with its gaps filled from
the NMRexp labels. The shipped table is built the same way from all records. Both are
written by `arise_self_train_shifts --write-table`, and the workflow records their sha256.

The evidence for the hypothesis is the gap between `heldout-even` and the unseen part of
`coconut-even`. The shipped table on unseen COCONUT structures is the coverage ARISE offers
natural-product chemists today.

## 6. Statistics

- **Unit.** A share is carbons at a radius divided by all carbons in the group, counting
  every carbon atom, including symmetry-equivalent ones. Molecules without carbons are left
  out. A molecule-level share is also reported: molecules with at least one weak carbon.
- **Intervals.** Carbons of one molecule are not independent, so 95% intervals come from a
  bootstrap over molecules: 1,000 resamples with Poisson(1) weights, seed 20261210,
  percentile intervals.
- **Strata.** Shares are reported for unseen structures by:
  - ring count (0, 1, 2, 3, 4, 5, 6–7, 8–10, 11+);
  - stereocentres (0, 1–2, 3–5, 6–10, 11+);
  - heavy atoms (1–25, 26–40, 41–60, 61+);
  - heavy atoms × stereocentres;
  - heavy atoms × rings (added after the first full results; see "Changes").

  The nmrshiftdb2 extract only holds molecules up to 25 heavy atoms, and larger molecules
  have more of everything. So the size-matched comparison (both sets at 1–25 heavy atoms)
  and the within-size strata keep molecule size from posing as a ring or stereocentre
  effect.

## 7. Hypotheses, stated before the results

- **H1.** Among unseen structures measured with the even-half table, COCONUT has a larger
  share of weakly matched carbons than `heldout-even`, also when both are limited to 1–25
  heavy atoms.
- **H2.** Within a heavy-atom stratum, the weak share rises with ring count and with
  stereocentre count.

H1 is supported if the 95% intervals do not overlap in the stated direction. H2 is
supported if the weak share rises across most strata, with non-overlapping intervals at the
ends. The results are reported whichever way they fall.

## 8. Limitations

- **Coverage is not accuracy.** A wide match can still mispredict, and a narrow one can be
  right. The error-by-radius table (section 2) was measured on nmrshiftdb2 molecules.
  Measured natural-product spectra would be needed to check it for natural products.
- **Stereochemistry is invisible to the codes.** Any rise of the weak share with
  stereocentres reflects whatever comes with them (ring fusion, size, substitution), not
  stereochemistry itself. Stereo-aware codes were planned in ADR 0004 and are not built.
- **NMRexp labels are not fully independent of the odd half.** They were self-trained
  with a base table built from all nmrshiftdb2 records. NMRexp molecules exclude every
  nmrshiftdb2 skeleton, so no odd-ID structure is in the labels. But which NMRexp carbons
  received a label depended on the whole extract. This can only raise the even-half
  table's coverage of `heldout-even`, which makes H1 harder to support, not easier.
- **Scope and readers.** Charged, multi-fragment and radical entries are out of ARISE's
  scope and not measured. The counts left out at each step are reported.
- **One structure, one vote.** Merging stereoisomers and duplicates weights each structure
  once, however many COCONUT entries it has.
- **Hash collisions.** Two different surroundings could share a 64-bit code. That is
  possible but very unlikely, and a collision would only make coverage look better.
- **COCONUT's own content.** COCONUT gathers structures from many sources, and its curation
  is its own (Chandrasekhar et al. 2024). This measurement takes its structures as given.

## 9. Reproducing

On GitHub Actions, never on the chemist's laptop: `.github/workflows/coconut-coverage.yml`,
started by hand (`gh workflow run coconut-coverage.yml`). The steps are:

    python -I scripts/build_coconut_coverage.py inputs --coconut coconut-10-2024.csv.zip \
        --labels nmrexp_13c_labels.tsv --out work
    arise_self_train_shifts --write-table <extract> <labels> all  table_all.arst
    arise_self_train_shifts --write-table <extract> <labels> even table_even.arst
    arise_table_coverage table_all.arst  coconut.tsv coconut_all.tsv  coconut_all_missing.tsv
    arise_table_coverage table_even.arst coconut.tsv coconut_even.tsv coconut_even_missing.tsv
    arise_table_coverage table_even.arst heldout.tsv heldout_even.tsv heldout_even_missing.tsv
    python -I scripts/build_coconut_coverage.py summary --set coconut-shipped=coconut_all.tsv \
        --set coconut-even=coconut_even.tsv --set heldout-even=heldout_even.tsv --out summary.tsv
    python -I scripts/build_coconut_coverage.py gaps --missing coconut_all_missing.tsv \
        --structures coconut.tsv --top 20 --out gaps_shipped.tsv

The artifact `coconut-coverage` holds:
- the prepared sets;
- the per-molecule counts;
- the missing surroundings;
- the tables' sha256;
- `summary.tsv` and `gaps_shipped.tsv`.

The results are in `docs/results.md` ("COCONUT coverage"), and `summary.tsv`,
`gaps_shipped.tsv` and the tables' sha256 are committed in `docs/data/coconut_coverage/`.

Every file records its inputs in its header. The tools' behaviour is tested in
`tests/predict/table_coverage_test.cpp`: the counts agree with the predictor and the sphere
codes, a table built from a molecule covers that molecule fully, and the tally and input
rules hold.

## 10. References

- Chandrasekhar V., Rajan K., Kanakam S. R. S., Sharma N., Weißenborn V., Schaub J.,
  Steinbeck C. COCONUT 2.0: a comprehensive overhaul and curation of the collection of open
  natural products database. *Nucleic Acids Research* 2024, gkae1063.
  doi:10.1093/nar/gkae1063.
- Sorokina M., Merseburger P., Rajan K., et al. COCONUT online: Collection of Open Natural
  Products database. *Journal of Cheminformatics* 2021, 13, 2.
  doi:10.1186/s13321-020-00478-9.
- COCONUT 2.0 complete database, version v3 (2024-10-04). Zenodo.
  doi:10.5281/zenodo.13897048.
- ARISE P1 hold-out measurement: `docs/results.md`, section "P1: 13C shift table".

## Changes

- **2026-12-10, before any full result.** The first full run (GitHub Actions run
  48598026881) stopped while preparing the structures: `FindMolChiralCenters` also assigns
  R/S labels, and RDKit's labeller gave up on one very large COCONUT entry ("more than
  100000 nodes"). The stereocentre count now comes from `FindPotentialStereo` (tetrahedral
  centres, assigned or not), which finds the same centres without labelling them. On the
  dry-run structures (211 COCONUT, 14,172 held-out) the two counts agreed for every
  molecule. No coverage number had been computed, so no hypothesis or rule changed.
- **2026-12-10, after the first full results (run 48600841018).** H2 states a rise with
  ring count *within a heavy-atom stratum*, but the strata in section 6 split size only by
  stereocentres, so the ring half of H2 could not be judged as stated. The heavy atoms ×
  rings stratum was added to make it judgeable. Its resamples draw from their own seed
  (20261211), after every other group, so every row reported before it is unchanged byte
  for byte (checked by comparing the two summaries). No hypothesis, rule or other stratum
  changed.
- **2026-12-10, after the first full results.** Added the `gaps` step: it lists the
  surroundings behind weak carbons (missing at radius 3 or less) with an example fragment
  for each, and the share of weak carbons they account for. It is descriptive only and
  judges no hypothesis.
