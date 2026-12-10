// public/js/record.js: the downloadable record of a search (formula, query date, the list
// PubChem returned, the spectra and the chemist's choices) and its re-import.
import assert from "node:assert/strict";
import { test } from "node:test";

import { RecordError, makeRecord, readRecord, recordFileName, recordJson, sameRanking } from "../js/record.js";

const inputs = {
  formula: "C3H6O",
  queryDate: "2026-11-22T18:30:00.000Z",
  pubchemUrl: "https://pubchem.example/x",
  pubchemCsv: '"CID","ConnectivitySMILES"\n',
  spectra: {
    carbon: { format: "pasted", text: "29\n" },
    dept135: { format: "csv", text: "shift_ppm,intensity\n29,-1\n" },
    dept90: null,
    proton: { format: "pasted", text: "3.81\t3\n" },
  },
  present: ["ketone"],
  absent: [],
  likely: ["methoxy"],
  useDept: true,
  ranking: { formula: "C3H6O", rows: 0, removed: [], candidates: [] },
  shiftTable: { sha256: "a".repeat(64) },
};

test("a record reads back as written", () => {
  const record = makeRecord(inputs);
  assert.equal(record.format, "arise-record");
  assert.equal(record.version, 3);
  assert.deepEqual(readRecord(recordJson(record)), record);
});

test("a record ranked without a shift table records none", () => {
  const record = makeRecord({ ...inputs, shiftTable: undefined });
  assert.equal(record.shiftTable, null);
  assert.deepEqual(readRecord(recordJson(record)), record);
});

test("a version 2 record still opens, with no shift table", () => {
  const { shiftTable, ...v2 } = makeRecord(inputs);
  const read = readRecord(JSON.stringify({ ...v2, version: 2 }));
  assert.equal(read.version, 3);
  assert.equal(read.shiftTable, null);
  assert.deepEqual(read.likely, ["methoxy"]);
});

test("a record without a ranking is valid", () => {
  const record = makeRecord({ ...inputs, ranking: null });
  assert.deepEqual(readRecord(recordJson(record)), record);
});

test("a version 1 record still opens, without 1H and likely groups", () => {
  const { likely, shiftTable, ...v1 } = makeRecord(inputs);
  const { proton, ...spectra } = v1.spectra;
  const text = JSON.stringify({ ...v1, version: 1, spectra });
  const read = readRecord(text);
  assert.equal(read.version, 3);
  assert.equal(read.spectra.proton, null);
  assert.equal(read.shiftTable, null);
  assert.deepEqual(read.likely, []);
  assert.deepEqual(read.present, ["ketone"]);
});

test("the file name carries the formula and the query day", () => {
  assert.equal(recordFileName("C3H6O", "2026-11-22T18:30:00.000Z"), "arise-C3H6O-2026-11-22.json");
});

function rejects(text, pattern) {
  assert.throws(() => readRecord(text), (error) => error instanceof RecordError && pattern.test(error.message));
}

test("text that is not a record is refused with a reason", () => {
  rejects("not json", /not an ARISE record/);
  rejects("[]", /not an ARISE record/);
  rejects(JSON.stringify({ format: "something else", version: 1 }), /not an ARISE record/);
  rejects(JSON.stringify({ ...makeRecord(inputs), version: 4 }), /version 4/);
});

test("a record with a missing or wrong field is refused, naming the field", () => {
  const record = makeRecord(inputs);
  for (const [field, value] of [
    ["formula", 7],
    ["queryDate", null],
    ["pubchemUrl", undefined],
    ["pubchemCsv", 5],
    ["useDept", "yes"],
    ["present", "ketone"],
    ["absent", [3]],
    ["likely", "methoxy"],
    ["spectra", null],
  ]) {
    const broken = { ...record, [field]: value };
    rejects(JSON.stringify(broken), new RegExp(field));
  }
  rejects(JSON.stringify({ ...record, spectra: { ...record.spectra, carbon: null } }), /carbon/);
  rejects(
    JSON.stringify({ ...record, spectra: { ...record.spectra, dept90: { format: "xml", text: "" } } }),
    /dept90/,
  );
  rejects(
    JSON.stringify({ ...record, spectra: { ...record.spectra, proton: { format: "pasted", text: 4 } } }),
    /proton/,
  );
  for (const shiftTable of ["abc", { sha256: 5 }, { sha256: "not hex" }, { sha256: "a".repeat(63) }]) {
    rejects(JSON.stringify({ ...record, shiftTable }), /shiftTable/);
  }
});

test("sameRanking compares whole rankings", () => {
  const a = { formula: "F", rows: 1, removed: [], candidates: [{ cid: 1, tier: "active" }] };
  assert.ok(sameRanking(a, structuredClone(a)));
  assert.ok(!sameRanking(a, { ...a, rows: 2 }));
  assert.ok(!sameRanking(a, { ...a, candidates: [{ cid: 1, tier: "eliminated" }] }));
});
