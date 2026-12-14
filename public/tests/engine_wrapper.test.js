// public/js/engine.js with a stand-in engine module: answers are parsed, and error answers
// become EngineError. The real engine is tested in engine_wasm.test.js.
import assert from "node:assert/strict";
import { test } from "node:test";

import { EngineError, parseAnswer, wrapEngine } from "../js/engine.js";

test("parseAnswer returns the parsed value", () => {
  assert.deepEqual(parseAnswer('{"url":"u"}'), { url: "u" });
  assert.deepEqual(parseAnswer('["a","b"]'), ["a", "b"]);
  assert.deepEqual(parseAnswer("[]"), []);
});

test("parseAnswer throws EngineError for an error answer", () => {
  assert.throws(
    () => parseAnswer('{"error":{"code":"ParseError","message":"line 2: bad"}}'),
    (error) =>
      error instanceof EngineError &&
      error.code === "ParseError" &&
      error.message === "line 2: bad" &&
      error.name === "EngineError",
  );
});

test("parseAnswer passes malformed text on as a SyntaxError", () => {
  assert.throws(() => parseAnswer("not json"), SyntaxError);
});

test("wrapEngine passes every argument through in order", () => {
  const calls = [];
  const module = {
    searchUrl: (...args) => (calls.push(["searchUrl", args]), '{"url":"https://x"}'),
    groupNames: (...args) => (calls.push(["groupNames", args]), '["ketone"]'),
    readSpectra: (...args) => (calls.push(["readSpectra", args]), "[]"),
    suggest: (...args) => (calls.push(["suggest", args]), "[]"),
    rank: (...args) => (calls.push(["rank", args]), '{"candidates":[]}'),
    readProtons: (...args) => (calls.push(["readProtons", args]), "null"),
    readHsqc: (...args) => (calls.push(["readHsqc", args]), "null"),
    readHmbc: (...args) => (calls.push(["readHmbc", args]), "null"),
    readStructure: (...args) => (calls.push(["readStructure", args]), '{"atoms":[],"bonds":[]}'),
  };
  const engine = wrapEngine(module);
  const spectra = { carbon: { format: "pasted", text: "1" }, dept135: null, dept90: null };
  assert.equal(engine.searchUrl("F"), "https://x");
  assert.deepEqual(engine.groupNames(), ["ketone"]);
  assert.deepEqual(engine.readSpectra(spectra), []);
  assert.deepEqual(engine.suggest(spectra, false), []);
  assert.deepEqual(
    engine.rank({
      formula: "F",
      pubchemCsv: "csv",
      spectra,
      present: ["p"],
      absent: ["a"],
      likely: ["l"],
      useDept: true,
    }),
    { candidates: [] },
  );
  assert.equal(engine.readProtons(spectra), null);
  assert.equal(engine.readHsqc(spectra), null);
  assert.equal(engine.readHmbc(spectra), null);
  assert.deepEqual(engine.readStructure("S"), { atoms: [], bonds: [] });
  assert.deepEqual(calls, [
    ["searchUrl", ["F"]],
    ["groupNames", []],
    ["readSpectra", [spectra]],
    ["suggest", [spectra, false]],
    ["rank", ["F", "csv", spectra, ["p"], ["a"], ["l"], true, null, null]],
    ["readProtons", [spectra]],
    ["readHsqc", [spectra]],
    ["readHmbc", [spectra]],
    ["readStructure", ["S"]],
  ]);
});

test("wrapEngine passes no likely groups when none are given", () => {
  const calls = [];
  const engine = wrapEngine({ rank: (...args) => (calls.push(args), '{"candidates":[]}') });
  engine.rank({ formula: "F", pubchemCsv: "csv", spectra: {}, present: [], absent: [], useDept: false });
  assert.deepEqual(calls[0][5], []);
});

test("wrapEngine passes the 13C and 1H shift tables to rank as its last two arguments", () => {
  const calls = [];
  const table = { kind: "a 13C table object from readShiftTable" };
  const protonTable = { kind: "a 1H table object from readShiftTable" };
  const engine = wrapEngine({ rank: (...args) => (calls.push(args), '{"candidates":[]}') });
  const request = { formula: "F", pubchemCsv: "csv", spectra: {}, present: [], absent: [], useDept: false };
  engine.rank({ ...request, table });
  engine.rank({ ...request, table, protonTable });
  assert.equal(calls[0].length, 9);
  assert.equal(calls[0][7], table);
  assert.equal(calls[0][8], null);
  assert.equal(calls[1][7], table);
  assert.equal(calls[1][8], protonTable);
});

test("wrapEngine's readShiftTable returns the engine's table object", () => {
  const table = { delete() {} };
  const bytes = new Uint8Array([1, 2, 3]);
  const seen = [];
  const engine = wrapEngine({ readShiftTable: (b) => (seen.push(b), table) });
  assert.equal(engine.readShiftTable(bytes), table);
  assert.deepEqual(seen, [bytes]);
});

test("wrapEngine's readShiftTable throws the engine's error answer", () => {
  const engine = wrapEngine({
    readShiftTable: () => '{"error":{"code":"ParseError","message":"shift table: too short"}}',
  });
  assert.throws(() => engine.readShiftTable(new Uint8Array()), { name: "EngineError", code: "ParseError" });
});

test("wrapEngine's readShiftTable rejects a text answer that is not an error", () => {
  const engine = wrapEngine({ readShiftTable: () => "{}" });
  assert.throws(() => engine.readShiftTable(new Uint8Array()), /neither a table nor an error/);
});

test("wrapEngine throws the engine's errors", () => {
  const failing = '{"error":{"code":"InvalidArgument","message":"no"}}';
  const engine = wrapEngine({ searchUrl: () => failing });
  assert.throws(() => engine.searchUrl("F"), { name: "EngineError", code: "InvalidArgument" });
});
