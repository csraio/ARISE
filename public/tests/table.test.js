// public/js/table.js: downloading the site's 13C shift table with progress, and its
// fingerprint for the record.
import assert from "node:assert/strict";
import { createHash } from "node:crypto";
import { test } from "node:test";

import { ShiftTableError, fetchShiftTable, kProtonTablePath, kShiftTablePath, tableFingerprint } from "../js/table.js";

/** A fake fetch answering with `chunks` (Uint8Arrays), or with `status`. */
function fakeFetch(chunks, { status = 200, length = true } = {}) {
  const total = chunks.reduce((sum, chunk) => sum + chunk.length, 0);
  const asked = [];
  const fetchImpl = async (url) => {
    asked.push(url);
    const headers = new Headers(length ? { "Content-Length": String(total) } : {});
    const body = new ReadableStream({
      start(controller) {
        for (const chunk of chunks) controller.enqueue(chunk);
        controller.close();
      },
    });
    return new Response(status === 200 ? body : null, { status, headers });
  };
  return { fetchImpl, asked };
}

test("the tables live in the site's data folder", () => {
  assert.equal(kShiftTablePath, "data/carbon_shifts.arst");
  assert.equal(kProtonTablePath, "data/proton_shifts.arst");
});

test("fetchShiftTable joins every chunk and reports progress", async () => {
  const { fetchImpl, asked } = fakeFetch([new Uint8Array([1, 2]), new Uint8Array([3, 4, 5])]);
  const progress = [];
  const bytes = await fetchShiftTable({ fetchImpl, url: "u", onProgress: (p) => progress.push(p) });
  assert.deepEqual(asked, ["u"]);
  assert.deepEqual([...bytes], [1, 2, 3, 4, 5]);
  assert.deepEqual(progress, [
    { received: 2, total: 5 },
    { received: 5, total: 5 },
  ]);
});

test("fetchShiftTable reports an unknown total when the server gives no length", async () => {
  const { fetchImpl } = fakeFetch([new Uint8Array([7])], { length: false });
  const progress = [];
  const bytes = await fetchShiftTable({ fetchImpl, url: "u", onProgress: (p) => progress.push(p) });
  assert.deepEqual([...bytes], [7]);
  assert.deepEqual(progress, [{ received: 1, total: null }]);
});

test("fetchShiftTable needs no progress callback", async () => {
  const { fetchImpl } = fakeFetch([new Uint8Array([9])]);
  assert.deepEqual([...(await fetchShiftTable({ fetchImpl, url: "u" }))], [9]);
});

test("fetchShiftTable refuses an error answer, naming the status", async () => {
  const { fetchImpl } = fakeFetch([], { status: 404 });
  await assert.rejects(fetchShiftTable({ fetchImpl, url: "u" }), (error) => {
    return error instanceof ShiftTableError && /404/.test(error.message);
  });
});

test("fetchShiftTable turns a network failure into a ShiftTableError", async () => {
  const fetchImpl = async () => {
    throw new TypeError("network down");
  };
  await assert.rejects(fetchShiftTable({ fetchImpl, url: "u" }), (error) => {
    return error instanceof ShiftTableError && /network down/.test(error.message);
  });
});

test("fetchShiftTable refuses a download shorter than the length the server announced", async () => {
  const fetchImpl = async () =>
    new Response(new Uint8Array([1]), { status: 200, headers: { "Content-Length": "3" } });
  await assert.rejects(fetchShiftTable({ fetchImpl, url: "u" }), ShiftTableError);
});

test("tableFingerprint is the bytes' sha256 in lower-case hex", async () => {
  const bytes = new Uint8Array([0, 1, 2, 250, 255]);
  const expected = createHash("sha256").update(bytes).digest("hex");
  assert.equal(await tableFingerprint(bytes), expected);
  assert.match(await tableFingerprint(new Uint8Array()), /^[0-9a-f]{64}$/);
});
