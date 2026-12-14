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
const protonTablePath = "data/proton_shifts.arst";

// The shipped table's sha256 as the native Linux release build writes it: recorded by
// .github/workflows/coconut-coverage.yml (run 48600841018, tables.sha256, table_all.arst)
// from the same tool, extract and labels. The web build compiles that tool to WebAssembly,
// and golden rule 4 says it must write the same bytes.
const shippedTableSha256 = "a26365f5b31f71fa403370073bb9daa07f5bae2fd743f78659885dfb8ef23e9c";
// The shipped 1H table (P4 part A): every nmrshiftdb2 1H record up to radius 4, written by
// the native macOS release build of the same tool (`arise_self_train_shifts
// --write-extract-table tests/data/reference/nmrshiftdb2_1h_all.tsv`, 2026-12-12). Its size
// is the one docs/results.md recorded for that table on 2026-12-11 (ProtonShiftHoldout).
const shippedProtonTableSha256 = "1b02bb6ba098953b4b3700f898df57b6ae5726f0f312d3a694a702d32083bb43";
const shippedProtonTableBytes = 1943992;
// The chemist's download budget for the predictor (2026-12-07), as in
// tests/predict/nmrexp_labels_test.cpp.
const budgetBytes = 40 * 1000 * 1000;

let engine;
let benchmark;
let tableBytes;
let table;
let protonTableBytes;
let protonTable;
before(async () => {
  engine = await builtEngine();
  benchmark = benchmarkCase();
  tableBytes = siteFile(tablePath);
  table = engine.readShiftTable(tableBytes);
  protonTableBytes = siteFile(protonTablePath);
  protonTable = engine.readShiftTable(protonTableBytes);
});
after(() => {
  table?.delete();
  protonTable?.delete();
});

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

// ---- the 1H table and the HSQC score (P4) ---------------------------------------------

// Illustrative cross peaks, not measured data: 1H shift, then 13C shift.
const someHsqc = "7.3\t128\n3.7\t55\n2.5\t40\n1.2\t22\n0.9\t14\n";

function withHsqc(text = someHsqc) {
  return { ...pastedSpectra(benchmark), hsqc: { format: "pasted", text } };
}

test("the site's 1H table is the shipped 1H table, byte for byte", () => {
  assert.equal(protonTableBytes.length, shippedProtonTableBytes);
  const digest = createHash("sha256").update(protonTableBytes).digest("hex");
  assert.equal(digest, shippedProtonTableSha256);
});

test("both tables together fit the download budget", () => {
  const total = tableBytes.length + protonTableBytes.length;
  assert.ok(total <= budgetBytes, `${total} bytes`);
});

test("rank with both tables and an HSQC scores every candidate not eliminated against it", () => {
  const ranking = rankBenchmark({ table, protonTable, spectra: withHsqc() });
  const kept = ranking.candidates.filter((c) => c.tier !== "eliminated");
  assert.ok(kept.length > 0);
  for (const c of ranking.candidates) {
    if (c.tier === "eliminated") {
      assert.equal(c.hsqc, null, `CID ${c.cid}`);
      assert.equal(c.combined, null, `CID ${c.cid}`);
    } else {
      assert.equal(typeof c.hsqc.score, "number", `CID ${c.cid}`);
      assert.equal(typeof c.hsqc.carbon_offset, "number", `CID ${c.cid}`);
      assert.ok(c.hsqc.slots.length > 0, `CID ${c.cid}`);
      // The JSON rounds scores to three decimals, so the sum is checked to that.
      assert.ok(Math.abs(c.combined - (c.prediction.score + 2 * c.hsqc.score)) <= 0.002, `CID ${c.cid}`);
    }
  }
});

test("rank with an HSQC orders by tier, then combined score", () => {
  const ranking = rankBenchmark({ table, protonTable, spectra: withHsqc() });
  const tierOrder = { active: 0, "back-burner": 1, eliminated: 2 };
  for (let i = 1; i < ranking.candidates.length; i++) {
    const a = ranking.candidates[i - 1];
    const b = ranking.candidates[i];
    assert.ok(tierOrder[a.tier] <= tierOrder[b.tier], `${a.cid} ${b.cid}`);
    if (a.tier === b.tier && a.combined !== null && b.combined !== null) {
      assert.ok(a.combined <= b.combined, `${a.cid} ${b.cid}`);
    }
  }
});

test("rank without an HSQC is the same with or without the 1H table", () => {
  assert.equal(
    JSON.stringify(rankBenchmark({ table, protonTable })),
    JSON.stringify(rankBenchmark({ table })),
  );
});

test("rank rejects a 1H table without a 13C table, or one that is not a table", () => {
  assertEngineError(() => rankBenchmark({ protonTable, spectra: withHsqc() }), "InvalidArgument");
  for (const value of [{}, "table", 3, protonTableBytes]) {
    assertEngineError(() => rankBenchmark({ table, protonTable: value }), "InvalidArgument");
  }
});

// ---- the HMBC score (P5) ----------------------------------------------------------------

// Illustrative cross peaks, not measured data: two of someHsqc's 1H shifts against each of
// the first four 13C peaks, so every cross peak has an HSQC and a 13C partner.
function someHmbc() {
  const carbons = engine.readSpectra(pastedSpectra(benchmark)).slice(0, 4);
  return carbons.flatMap((peak) => ["3.7", "1.2"].map((h) => `${h}\t${peak.shift}\n`)).join("");
}

function withHmbc(spectra, text = someHmbc()) {
  return { ...spectra, hmbc: { format: "pasted", text } };
}

test("rank with an HSQC and an HMBC scores every candidate not eliminated against both", () => {
  const ranking = rankBenchmark({ table, protonTable, spectra: withHmbc(withHsqc()) });
  const crossPeaks = engine.readHmbc(withHmbc(withHsqc())).length;
  let scored = 0;
  for (const c of ranking.candidates) {
    if (c.tier === "eliminated") {
      assert.equal(c.hmbc, null, `CID ${c.cid}`);
      continue;
    }
    assert.equal(c.hmbc.peaks.length, crossPeaks, `CID ${c.cid}`);
    const counted = c.hmbc.explained + c.hmbc.four_bond + c.hmbc.unexplained;
    assert.equal(counted + c.hmbc.unknown, crossPeaks, `CID ${c.cid}`);
    scored += c.hmbc.score === null ? 0 : 1;
    // 13C + 2 x HSQC + 0.5 x HMBC (no HMBC score adds nothing), to the JSON's three decimals.
    const expected = c.prediction.score + 2 * c.hsqc.score + 0.5 * (c.hmbc.score ?? 0);
    assert.ok(Math.abs(c.combined - expected) <= 0.003, `CID ${c.cid}`);
  }
  assert.ok(scored > 0);
});

test("rank ignores an HMBC without an HSQC, and without an HMBC nothing changes", () => {
  assert.equal(
    JSON.stringify(rankBenchmark({ table, protonTable, spectra: withHmbc(pastedSpectra(benchmark), "7,3 bad\n") })),
    JSON.stringify(rankBenchmark({ table, protonTable })),
  );
  for (const c of rankBenchmark({ table, protonTable, spectra: withHsqc() }).candidates) {
    assert.equal(c.hmbc, null, `CID ${c.cid}`);
  }
});

test("rank passes an HMBC that does not read on as an error naming it", () => {
  assert.throws(
    () => rankBenchmark({ table, protonTable, spectra: withHmbc(withHsqc(), "7,3 128\n") }),
    (error) => error instanceof EngineError && error.code === "ParseError" && error.message.startsWith("HMBC spectrum"),
  );
});

test("rank passes an HSQC that does not read on as an error naming it", () => {
  assert.throws(
    () => rankBenchmark({ table, protonTable, spectra: withHsqc("7,3 128\n") }),
    (error) => error instanceof EngineError && error.code === "ParseError" && error.message.startsWith("HSQC spectrum"),
  );
});
