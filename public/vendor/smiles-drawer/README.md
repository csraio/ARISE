# SmilesDrawer (vendored)

`smiles-drawer.min.mjs` is SmilesDrawer version 2.4.2 (Probst & Reymond, J. Chem. Inf. Model.
2018, doi:10.1021/acs.jcim.7b00425), unchanged: the file `dist/smiles-drawer.min.mjs` of the npm
package `smiles-drawer@2.4.2` (https://registry.npmjs.org/smiles-drawer/-/smiles-drawer-2.4.2.tgz,
integrity sha512-EfnEfH05BWJkI4OXJd8g+l0VRsm0Xgrfasr+cVrD14pCfRMg6mBTvxBLPVh66QJl9/JOZQI/jVqGEg1aEB+4gA==).
The file's sha256 608a49ee4a8fecc5bebb3b138475dc28430035e115285ec3c39b482afc335f0e is checked
by `public/tests/structure.test.js`. Do not edit it; to update, replace it with a newer release's
file and record the new version and sha256 here.

Licence: MIT (`LICENSE.md`). The file bundles chroma-js, whose BSD licence is kept in the
file's own comments.

The page uses it to draw a scored candidate (`public/js/structure.js`). The chemist approved it
on 2026-12-10 after a trial: on all 165,346 benchmark candidates ARISE reads, SmilesDrawer
numbered the atoms exactly as ARISE does, which the marks of paired carbons depend on (the
guard test checks it on the benchmark search's scored candidates).
