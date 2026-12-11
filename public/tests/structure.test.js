// public/js/structure.js and the vendored SmilesDrawer (public/vendor/smiles-drawer): the
// page draws a scored candidate and marks the carbons paired with a peak by ARISE's atom
// numbers, at the drawing's own atom positions. That is right only if SmilesDrawer numbers
// atoms as ARISE does and bonds them as ARISE does, so the guards below check both on the
// benchmark search's candidates.
import assert from "node:assert/strict";
import { createHash } from "node:crypto";
import { readFileSync } from "node:fs";
import { resolve } from "node:path";
import { before, test } from "node:test";

import { layoutGraph, readGraph } from "../js/structure.js";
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

// A graph's bonds in one fixed order, each written smaller atom first, so two lists of the
// same bonds compare equal whatever order they were listed in.
function sortedBonds(bonds) {
  return bonds
    .map(([first, second, order]) => [Math.min(first, second), Math.max(first, second), order])
    .sort((x, y) => x[0] - y[0] || x[1] - y[1]);
}

test("layoutGraph gives every atom an element and a finite position", () => {
  const graph = layoutGraph(SmilesDrawer, benchmark.structure);
  assert.ok(graph.atoms.length > 0);
  assert.equal(graph.positions.length, graph.atoms.length);
  for (const atom of graph.atoms) assert.equal(typeof atom, "string");
  for (const p of graph.positions) {
    assert.ok(Number.isFinite(p.x) && Number.isFinite(p.y), JSON.stringify(p));
  }
});

test("layoutGraph and readGraph throw on text that is not SMILES", () => {
  assert.throws(() => layoutGraph(SmilesDrawer, "(("));
  assert.throws(() => readGraph(SmilesDrawer, "(("));
});

test("sortedBonds orders bonds and their ends", () => {
  assert.deepEqual(
    sortedBonds([
      [3, 1, 2],
      [0, 2, 1],
      [1, 0, 1],
    ]),
    [
      [0, 1, 1],
      [0, 2, 1],
      [1, 3, 2],
    ],
  );
});

test("SmilesDrawer numbers and bonds every scored candidate's atoms as ARISE does", () => {
  // The page rings atoms by ARISE's numbers at SmilesDrawer's positions, so both programs
  // must give every atom the same number and element, and join the same pairs of atoms with
  // bonds of the same order (single, double, triple). Every carbon of a scored candidate is
  // also in exactly one of its prediction groups, so those groups' atom numbers must be
  // exactly the carbons of the drawing.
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
    const atomsDiffer = [];
    const bondsDiffer = [];
    const carbonsDiffer = [];
    const relaid = [];
    scored.forEach((candidate, i) => {
      const arise = engine.readStructure(candidate.smiles);
      const drawn = readGraph(SmilesDrawer, candidate.smiles);
      if (JSON.stringify(drawn.atoms) !== JSON.stringify(arise.atoms)) atomsDiffer.push(candidate.cid);
      const drawnBonds = JSON.stringify(sortedBonds(drawn.bonds));
      if (drawnBonds !== JSON.stringify(sortedBonds(arise.bonds))) bondsDiffer.push(candidate.cid);
      const grouped = candidate.prediction.groups.flatMap((g) => g.atoms).sort((a, b) => a - b);
      const carbons = drawn.atoms.map((e, atom) => (e === "C" ? atom : -1)).filter((a) => a >= 0);
      if (JSON.stringify(grouped) !== JSON.stringify(carbons)) carbonsDiffer.push(candidate.cid);
      // The page draws with the layout: it must keep the graph read (checked on the first 100).
      if (i < 100) {
        const laid = layoutGraph(SmilesDrawer, candidate.smiles);
        if (
          JSON.stringify(laid.atoms) !== JSON.stringify(drawn.atoms) ||
          JSON.stringify(sortedBonds(laid.bonds)) !== drawnBonds
        ) {
          relaid.push(candidate.cid);
        }
      }
    });
    const of = `of ${scored.length} candidates`;
    assert.deepEqual(atomsDiffer, [], `atoms differ in ${atomsDiffer.length} ${of}`);
    assert.deepEqual(bondsDiffer, [], `bonds differ in ${bondsDiffer.length} ${of}`);
    assert.deepEqual(carbonsDiffer, [], `carbons differ in ${carbonsDiffer.length} ${of}`);
    assert.deepEqual(relaid, []);
  } finally {
    table.delete();
  }
});
