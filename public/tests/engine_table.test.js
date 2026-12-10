// The 13C shift table the web build ships (build/web/site/data, made by apps/wasm's build
// with tools/self_train_shifts.cpp compiled to WebAssembly) and the engine calls that use it:
// readShiftTable and rank with a table. What the scores mean is tested in C++
// (tests/predict, tests/pipeline); these tests check the built files and the wiring.
import assert from "node:assert/strict";
import { createHash } from "node:crypto";
import { after, before, test } from "node:test";

import { EngineError } from "../js/engine.js";
import { benchmarkCase, benchmarkSearch, builtEngine, pastedSpectra, siteFile } from "./fixtures.js";

const tablePath = "data/carbon_shifts.arst";

// The shipped table's sha256 as the native Linux release build writes it: recorded by
// .github/workflows/coconut-coverage.yml (run 48600841018, tables.sha256, table_all.arst)
// from the same tool, extract and labels. The web build compiles that tool to WebAssembly,
// and golden rule 4 says it must write the same bytes.
const shippedTableSha256 = "a26365f5b31f71fa403370073bb9daa07f5bae2fd743f78659885dfb8ef23e9c";
// The chemist's download budget for the predictor (2026-12-07), as in
// tests/predict/nmrexp_labels_test.cpp.
const budgetBytes = 40 * 1000 * 1000;

let engine;
let benchmark;
let tableBytes;
let table;
before(async () => {
  engine = await builtEngine();
  benchmark = benchmarkCase();
  tableBytes = siteFile(tablePath);
  table = engine.readShiftTable(tableBytes);
});
after(() => table?.delete());

function rankBenchmark(overrides = {}) {
  return engine.rank({
    formula: benchmark.formula,
    pubchemCsv: benchmarkSearch(benchmark),
    spectra: pastedSpectra(benchmark),
    present: [],
    absent: [],
    likely: [],
    useDept: true,
    ...overrides,
  });
}

function assertEngineError(call, code) {
  assert.throws(call, (error) => error instanceof EngineError && error.code === code);
}

test("the site's table is the shipped table, byte for byte", () => {
  const digest = createHash("sha256").update(tableBytes).digest("hex");
  assert.equal(digest, shippedTableSha256);
});

test("the site's table fits the download budget", () => {
  assert.ok(tableBytes.length <= budgetBytes, `${tableBytes.length} bytes`);
});

test("the table's sources' licence and notice sit beside it", () => {
  for (const path of ["data/NMRSHIFTDB2_LICENSE.txt", "data/NMREXP_NOTICE.md"]) {
    assert.ok(siteFile(path).length > 0, path);
  }
});

test("readShiftTable rejects anything but bytes", () => {
  for (const value of ["text", 3, null, undefined, {}, [1, 2]]) {
    assertEngineError(() => engine.readShiftTable(value), "InvalidArgument");
  }
});

test("readShiftTable rejects bytes that are not a whole table", () => {
  assertEngineError(() => engine.readShiftTable(new Uint8Array()), "ParseError");
  assertEngineError(() => engine.readShiftTable(tableBytes.subarray(0, tableBytes.length - 1)), "ParseError");
  const wrongMagic = tableBytes.slice(0, 64);
  wrongMagic[0] ^= 0xff;
  assertEngineError(() => engine.readShiftTable(wrongMagic), "ParseError");
});

test("rank without a table predicts nothing", () => {
  const ranking = rankBenchmark();
  assert.ok(ranking.candidates.length > 0);
  assert.ok(ranking.candidates.every((c) => c.prediction === null));
});

test("rank with the table scores every candidate not eliminated, and only those", () => {
  const ranking = rankBenchmark({ table });
  const kept = ranking.candidates.filter((c) => c.tier !== "eliminated");
  assert.ok(kept.length > 0);
  for (const c of ranking.candidates) {
    if (c.tier === "eliminated") {
      assert.equal(c.prediction, null, `CID ${c.cid}`);
    } else {
      assert.equal(typeof c.prediction.score, "number", `CID ${c.cid}`);
      assert.ok(c.prediction.groups.length > 0, `CID ${c.cid}`);
    }
  }
});

test("rank with the table puts the benchmark's own structure first", () => {
  // In-sample: the shipped table holds this nmrshiftdb2 record, so this checks the wiring
  // (the table reaches the scoring), not the predictor's accuracy (docs/results.md, P2b).
  const ranking = rankBenchmark({ table });
  assert.equal(ranking.candidates[0].smiles, benchmark.structure);
});

test("the table can be used for many rankings", () => {
  const first = JSON.stringify(rankBenchmark({ table }));
  assert.equal(JSON.stringify(rankBenchmark({ table })), first);
});

test("rank rejects a table that is not one from readShiftTable", () => {
  for (const value of [{}, "table", 3, tableBytes]) {
    assertEngineError(() => rankBenchmark({ table: value }), "InvalidArgument");
  }
});
