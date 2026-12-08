# NMRexp attribution (CC BY 4.0)

`data/nmrexp_13c_labels.tar.gz` contains information derived from:

> Wang, Jun-Jie; Zhu, Rong. *NMRexp: A database of 3.37 million experimental NMR spectra.*
> Zenodo, 2025-10-09. doi:10.5281/zenodo.17296666. https://zenodo.org/records/17296666

The dataset is licensed under the Creative Commons Attribution 4.0 International licence
(CC BY 4.0, https://creativecommons.org/licenses/by/4.0/). The title, creators, date, DOI
and licence above are as Zenodo's record gives them (`https://zenodo.org/api/records/17296666`,
read 2026-12-08).

## What ARISE used and changed
- **Source file:** `NMRexp_10to24_1_1004.csv`, checked against Zenodo's MD5
  `4e77af655abf917fdc9a07ff97ad6b55` by `scripts/build_nmrexp.py`.
- **Extraction** (`scripts/build_nmrexp.py`): only the 13C spectra were kept. Each
  molecule was rewritten as a heavy-atom Kekulé SMILES by RDKit. These were left out:
  - molecules outside ARISE's scope;
  - molecules with more than 25 heavy atoms;
  - molecules whose InChI skeleton is in ARISE's nmrshiftdb2 extract.

  Exact repeats (same structure, solvent and peaks) were kept once.
- **Assignment** (`tools/self_train_shifts.cpp`, `tools/self_training.cpp`): NMRexp's
  peaks are not assigned to atoms. ARISE assigned them itself, keeping only confident
  one-to-one pairs between each spectrum's peaks and the carbons of its molecule. These
  assignments are ARISE's, not NMRexp's, and may contain errors that the original data do
  not.
- **Use:** the assignments fill only the surroundings that nmrshiftdb2 never showed in
  ARISE's 13C shift table (`predict::ShiftTable::filled_from`).

The labels file's header records the GitHub Actions run that made it, the extraction date
and the source checksum.

NMRexp's licensors do not endorse ARISE or this use of the data.
