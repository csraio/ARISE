// The site's shift tables (written by the web build next to the page, apps/wasm), 13C and
// 1H: the page downloads each once with progress, hands the bytes to the engine
// (engine.readShiftTable), and keeps its fingerprint so a record names the tables its ranking
// was scored with.

/** The 13C table's path, relative to the page. */
export const kShiftTablePath = "data/carbon_shifts.arst";

/** The 1H table's path, relative to the page (the HSQC score's 1H predictions). */
export const kProtonTablePath = "data/proton_shifts.arst";

/** A table download that failed, with the reason. */
export class ShiftTableError extends Error {
  constructor(message) {
    super(message);
    this.name = "ShiftTableError";
  }
}

/**
 * Downloads the table at `url` with `fetchImpl` (the browser's fetch, or a test's) and
 * resolves to its bytes (a Uint8Array). `onProgress({received, total})` is called after each
 * piece arrives; `total` is null when the server does not say how long the file is.
 */
export async function fetchShiftTable({ fetchImpl, url, onProgress = () => {} }) {
  let response;
  try {
    response = await fetchImpl(url);
  } catch (error) {
    throw new ShiftTableError(`could not download the shift table: ${error.message}`);
  }
  if (!response.ok) {
    throw new ShiftTableError(`could not download the shift table: the server answered ${response.status}`);
  }
  const length = response.headers.get("Content-Length");
  const total = length === null ? null : Number(length);
  // A compressed transfer announces its compressed length; the stream gives the whole bytes.
  const compressed = response.headers.get("Content-Encoding") !== null;
  const pieces = [];
  let received = 0;
  const reader = response.body.getReader();
  for (;;) {
    const { done, value } = await reader.read();
    if (done) break;
    pieces.push(value);
    received += value.length;
    onProgress({ received, total });
  }
  if (total !== null && !compressed && received !== total) {
    throw new ShiftTableError(`the shift table download stopped early: ${received} of ${total} bytes`);
  }
  const bytes = new Uint8Array(received);
  let at = 0;
  for (const piece of pieces) {
    bytes.set(piece, at);
    at += piece.length;
  }
  return bytes;
}

/** The sha256 of `bytes` in lower-case hex, as `sha256sum` prints it. */
export async function tableFingerprint(bytes) {
  const digest = new Uint8Array(await crypto.subtle.digest("SHA-256", bytes));
  return [...digest].map((octet) => octet.toString(16).padStart(2, "0")).join("");
}
