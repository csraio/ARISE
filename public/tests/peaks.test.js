// public/js/peaks.js: the three ways to enter a spectrum (paste, upload, table) become the
// {format, text} the engine reads. Numbers are checked by the engine, not here.
import assert from "node:assert/strict";
import { test } from "node:test";

import { PeakEntryError, hsqcTableToCsv, spectrumFrom, tableToCsv } from "../js/peaks.js";

const row = (shift, intensity = "") => ({ shift, intensity });

test("a 13C table without intensities is a shift-only CSV", () => {
  assert.equal(tableToCsv([row("170.5"), row("29")], "carbon"), "shift_ppm\n170.5\n29\n");
});

test("a 13C table with every intensity keeps them", () => {
  assert.equal(
    tableToCsv([row("170.5", "1200"), row("29", "-3")], "carbon"),
    "shift_ppm,intensity\n170.5,1200\n29,-3\n",
  );
});

test("a 13C table with some intensities missing is refused, naming the row", () => {
  assert.throws(
    () => tableToCsv([row("170.5", "1200"), row("29")], "carbon"),
    (error) => error instanceof PeakEntryError && /row 2/.test(error.message),
  );
});

test("a DEPT table needs every intensity", () => {
  assert.equal(
    tableToCsv([row("29", "-850"), row("128", "100")], "dept"),
    "shift_ppm,intensity\n29,-850\n128,100\n",
  );
  assert.throws(() => tableToCsv([row("29", "-850"), row("128")], "dept"), /row 2/);
});

test("empty rows are skipped and cells are trimmed", () => {
  assert.equal(
    tableToCsv([row(" 170.5 "), row(""), row("  ", " "), row("29")], "carbon"),
    "shift_ppm\n170.5\n29\n",
  );
});

test("an intensity without a shift is refused", () => {
  assert.throws(() => tableToCsv([row("170.5"), row("", "40")], "carbon"), /row 2/);
});

test("a comma in a cell is refused (decimals take a point)", () => {
  assert.throws(() => tableToCsv([row("29,5")], "carbon"), /row 1.*point/);
  assert.throws(() => tableToCsv([row("29", "1,000")], "dept"), /row 1/);
});

test("a table without peaks is a header only: the engine decides if that is allowed", () => {
  assert.equal(tableToCsv([], "dept"), "shift_ppm,intensity\n");
  assert.equal(tableToCsv([row("")], "carbon"), "shift_ppm\n");
});

test("spectrumFrom: paste, upload and table", () => {
  assert.deepEqual(spectrumFrom({ mode: "paste", text: "29\n" }, "carbon"), {
    format: "pasted",
    text: "29\n",
  });
  assert.deepEqual(spectrumFrom({ mode: "upload", fileText: "shift_ppm\n29\n" }, "carbon"), {
    format: "csv",
    text: "shift_ppm\n29\n",
  });
  assert.deepEqual(spectrumFrom({ mode: "table", rows: [row("29", "-1")] }, "dept"), {
    format: "csv",
    text: "shift_ppm,intensity\n29,-1\n",
  });
});

test("a 1H table gives an integral column only when every row has one", () => {
  assert.equal(tableToCsv([row("3.81", "3"), row("7.26", "5")], "proton"), "shift_ppm,integral\n3.81,3\n7.26,5\n");
  assert.equal(tableToCsv([row("3.81"), row("7.26")], "proton"), "shift_ppm\n3.81\n7.26\n");
  assert.throws(() => tableToCsv([row("3.81", "3"), row("7.26")], "proton"), /row 2/);
});

test("spectrumFrom: a DEPT or 1H spectrum may be not recorded; 13C may not", () => {
  assert.equal(spectrumFrom({ mode: "none" }, "dept"), null);
  assert.equal(spectrumFrom({ mode: "none" }, "proton"), null);
  assert.throws(() => spectrumFrom({ mode: "none" }, "carbon"), PeakEntryError);
});

const cross = (proton, carbon, intensity = "") => ({ proton, carbon, intensity });

test("an HSQC table gives the 1H and 13C columns, and an intensity only when every row has one", () => {
  assert.equal(
    hsqcTableToCsv([cross("7.28", "128.4"), cross(" 2.65 ", "29")]),
    "h_ppm,c_ppm\n7.28,128.4\n2.65,29\n",
  );
  assert.equal(
    hsqcTableToCsv([cross("7.28", "128.4", "1"), cross("2.65", "29", "-0.8")]),
    "h_ppm,c_ppm,intensity\n7.28,128.4,1\n2.65,29,-0.8\n",
  );
  assert.throws(() => hsqcTableToCsv([cross("7.28", "128.4", "1"), cross("2.65", "29")]), /row 2/);
});

test("an HSQC table skips empty rows and refuses a row missing a shift or with a comma", () => {
  assert.equal(hsqcTableToCsv([cross("", ""), cross("7.28", "128.4")]), "h_ppm,c_ppm\n7.28,128.4\n");
  assert.throws(
    () => hsqcTableToCsv([cross("7.28", "")]),
    (error) => error instanceof PeakEntryError && /row 1/.test(error.message) && /13C/.test(error.message),
  );
  assert.throws(
    () => hsqcTableToCsv([cross("", "128.4")]),
    (error) => error instanceof PeakEntryError && /row 1/.test(error.message) && /1H/.test(error.message),
  );
  assert.throws(() => hsqcTableToCsv([cross("", "", "5")]), /row 1/);
  assert.throws(() => hsqcTableToCsv([cross("7,28", "128.4")]), /point/);
});

test("spectrumFrom: an HSQC may be not recorded, pasted, uploaded or typed into its table", () => {
  assert.equal(spectrumFrom({ mode: "none" }, "hsqc"), null);
  assert.deepEqual(spectrumFrom({ mode: "paste", text: "7.28 128.4\n" }, "hsqc"), {
    format: "pasted",
    text: "7.28 128.4\n",
  });
  assert.deepEqual(spectrumFrom({ mode: "table", rows: [cross("7.28", "128.4")] }, "hsqc"), {
    format: "csv",
    text: "h_ppm,c_ppm\n7.28,128.4\n",
  });
});

test("spectrumFrom: an HMBC takes the HSQC's layout, and may be not recorded", () => {
  assert.equal(spectrumFrom({ mode: "none" }, "hmbc"), null);
  assert.deepEqual(spectrumFrom({ mode: "paste", text: "2.05 170.9\n" }, "hmbc"), {
    format: "pasted",
    text: "2.05 170.9\n",
  });
  assert.deepEqual(spectrumFrom({ mode: "upload", fileText: "h_ppm,c_ppm\n2.05,170.9\n" }, "hmbc"), {
    format: "csv",
    text: "h_ppm,c_ppm\n2.05,170.9\n",
  });
  assert.deepEqual(spectrumFrom({ mode: "table", rows: [cross("2.05", "170.9"), cross("", "")] }, "hmbc"), {
    format: "csv",
    text: "h_ppm,c_ppm\n2.05,170.9\n",
  });
  assert.throws(() => spectrumFrom({ mode: "table", rows: [cross("2.05", "")] }, "hmbc"), /13C/);
});

test("spectrumFrom: an upload without a file is refused", () => {
  assert.throws(() => spectrumFrom({ mode: "upload", fileText: null }, "carbon"), /file/);
});

test("spectrumFrom: an unknown mode is a programming error", () => {
  assert.throws(() => spectrumFrom({ mode: "fax" }, "carbon"), /unknown/);
});
