// public/js/structure.js and the vendored SmilesDrawer (public/vendor/smiles-drawer): the
// page draws a scored candidate and marks the carbons paired with a peak by ARISE's atom
// numbers, at the drawing's own atom positions. That is right only if SmilesDrawer numbers
// atoms as ARISE does, so the guard below checks it on the benchmark search's candidates.
import assert from "node:assert/strict";
import { createHash } from "node:crypto";
import { readFileSync } from "node:fs";
import { resolve } from "node:path";
import { before, test } from "node:test";

import { layoutAtoms, readAtoms } from "../js/structure.js";
import {
  benchmarkCase,
  benchmarkSearch,
  builtEngine,
  pastedSpectra,
  repoRoot,
  repoText,
  siteFile,
} from "./fixtures.js";

const vendored = "public/vendor/smiles-drawer/smiles-drawer.min.mjs";

let SmilesDrawer;
let engine;
let benchmark;
before(async () => {
  SmilesDrawer = (await import(`../vendor/smiles-drawer/smiles-drawer.min.mjs`)).default;
  engine = await builtEngine();
  benchmark = benchmarkCase();
});

test("the vendored SmilesDrawer is the pinned release, byte for byte", () => {
  // README.md beside it records the version and the file's sha256.
  const readme = repoText("public/vendor/smiles-drawer/README.md");
  const pinned = readme.match(/sha256 ([0-9a-f]{64})/)?.[1];
  assert.ok(pinned, "README.md names no sha256");
  const digest = createHash("sha256").update(readFileSync(resolve(repoRoot, vendored))).digest("hex");
  assert.equal(digest, pinned);
  assert.match(readme, new RegExp(`version ${SmilesDrawer.Version.replaceAll(".", "\\.")}\\b`));
});

test("layoutAtoms gives every atom an element and a finite position", () => {
  const atoms = layoutAtoms(SmilesDrawer, benchmark.structure);
  assert.ok(atoms.length > 0);
  for (const atom of atoms) {
    assert.equal(typeof atom.element, "string");
    assert.ok(Number.isFinite(atom.x) && Number.isFinite(atom.y), JSON.stringify(atom));
  }
});

test("layoutAtoms and readAtoms throw on text that is not SMILES", () => {
  assert.throws(() => layoutAtoms(SmilesDrawer, "(("));
  assert.throws(() => readAtoms(SmilesDrawer, "(("));
});

test("SmilesDrawer numbers every scored candidate's carbons as ARISE does", () => {
  // Every carbon of a scored candidate is in exactly one of its prediction groups, by
  // ARISE's atom number. So SmilesDrawer's carbons must sit at exactly those numbers.
  const table = engine.readShiftTable(siteFile("data/carbon_shifts.arst"));
  try {
    const ranking = engine.rank({
      formula: benchmark.formula,
      pubchemCsv: benchmarkSearch(benchmark),
      spectra: pastedSpectra(benchmark),
      present: [],
      absent: [],
      likely: [],
      useDept: true,
      table,
    });
    const scored = ranking.candidates.filter((c) => c.prediction !== null);
    assert.ok(scored.length > 0);
    const wrong = [];
    const relaid = [];
    scored.forEach((candidate, i) => {
      const arise = candidate.prediction.groups.flatMap((g) => g.atoms).sort((a, b) => a - b);
      const elements = readAtoms(SmilesDrawer, candidate.smiles);
      const drawn = elements.map((e, atom) => (e === "C" ? atom : -1)).filter((atom) => atom >= 0);
      if (JSON.stringify(arise) !== JSON.stringify(drawn)) wrong.push(candidate.cid);
      // The page draws with the layout: it must keep the order read (checked on the first 100).
      if (i < 100) {
        const laid = layoutAtoms(SmilesDrawer, candidate.smiles).map((atom) => atom.element);
        if (JSON.stringify(laid) !== JSON.stringify(elements)) relaid.push(candidate.cid);
      }
    });
    assert.deepEqual(wrong, [], `${wrong.length} of ${scored.length} candidates`);
    assert.deepEqual(relaid, []);
  } finally {
    table.delete();
  }
});
