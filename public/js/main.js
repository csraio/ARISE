// The page: connects the controls to the engine and to the tested modules (engine.js,
// peaks.js, pubchem.js, groups.js, results.js, record.js). Everything chemical happens in the
// engine; this file only moves values between the page and those modules.

import createAriseEngine from "../engine/arise_engine.js";
import { EngineError, loadEngine } from "./engine.js";
import { confirmedFrom, groupChoices } from "./groups.js";
import { PeakEntryError, isCorrelation, spectrumFrom } from "./peaks.js";
import { PubChemError, countRows, fetchSearch } from "./pubchem.js";
import { RecordError, makeRecord, readRecord, recordFileName, recordJson, sameRanking } from "./record.js";
import {
  hmbcRows,
  hmbcText,
  hsqcPairingRows,
  hsqcText,
  pairingRows,
  predictionText,
  pubchemLink,
  rankingCsv,
  removalCounts,
  tierCounts,
} from "./results.js";
import { drawStructure } from "./structure.js";
import { fetchShiftTable, kProtonTablePath, kShiftTablePath, tableFingerprint } from "./table.js";
import SmilesDrawer from "../vendor/smiles-drawer/smiles-drawer.min.mjs";

const kPageSize = 100;
const kTableRows = 6;

const $ = (id) => document.getElementById(id);

const state = {
  engine: null,
  groupNames: [],
  search: null, // {formula, queryDate, pubchemUrl, pubchemCsv}
  suggestions: [],
  ticks: {},
  ranking: null,
  shown: 0,
  table: null, // the engine's 13C ShiftTable object, once downloaded and read
  tableSha256: null,
  protonTable: null, // the engine's 1H ShiftTable object (the HSQC score), once read
  protonTableSha256: null,
  tableReady: null, // a promise that settles when both tables are loaded or have failed
  rankedPeaks: [], // the 13C peaks the shown ranking was scored against
  rankedCrossPeaks: [], // the HSQC cross peaks it was scored against (none without an HSQC)
  rankedHmbc: [], // the HMBC cross peaks it was checked against (none without an HMBC)
  rankedWith: null, // {sha256} of the 13C table the shown ranking was scored with, or null
  rankedWithProtons: null, // {sha256} of the 1H table it was scored with, or null
};

// ---- messages ----------------------------------------------------------------------

function showError(id, error) {
  const box = $(id);
  if (error === null) {
    box.hidden = true;
    box.textContent = "";
    return;
  }
  const known = [EngineError, PeakEntryError, PubChemError, RecordError].some((type) => error instanceof type);
  box.textContent = known ? error.message : `Unexpected problem: ${error.message}`;
  box.hidden = false;
  if (!known) console.error(error);
}

function setStatus(id, text) {
  $(id).textContent = text;
}

// ---- 1. candidates -----------------------------------------------------------------

function useSearch(search, source) {
  state.search = search;
  state.ranking = null;
  $("ranking").hidden = true;
  setStatus("ranking-note", "");
  const rows = countRows(search.pubchemCsv);
  const day = new Date(search.queryDate).toLocaleString();
  setStatus("candidates-status", `${search.formula}: ${rows} PubChem records (${source}, ${day}).`);
}

async function searchPubChem(event) {
  event.preventDefault();
  showError("candidates-error", null);
  const formula = $("formula").value.trim();
  const button = $("search-button");
  button.disabled = true;
  setStatus("candidates-status", "Asking PubChem…");
  try {
    const pubchemUrl = state.engine.searchUrl(formula);
    const pubchemCsv = await fetchSearch(pubchemUrl);
    useSearch({ formula, queryDate: new Date().toISOString(), pubchemUrl, pubchemCsv }, "PubChem");
  } catch (error) {
    setStatus("candidates-status", "");
    showError("candidates-error", error);
  } finally {
    button.disabled = false;
  }
}

async function loadPubChemFile(event) {
  showError("candidates-error", null);
  const file = event.target.files[0];
  if (file === undefined) return;
  try {
    const formula = $("formula").value.trim();
    if (formula === "") throw new PeakEntryError("type the molecular formula the file was searched for first");
    // Checks the formula; the address records where such a list comes from.
    const pubchemUrl = state.engine.searchUrl(formula);
    const pubchemCsv = await file.text();
    // The query date of a saved list is not known; the file's date is the closest.
    const queryDate = new Date(file.lastModified).toISOString();
    useSearch({ formula, queryDate, pubchemUrl, pubchemCsv }, `file ${file.name}`);
  } catch (error) {
    showError("candidates-error", error);
  } finally {
    event.target.value = "";
  }
}

// ---- 2. spectra --------------------------------------------------------------------

const spectra = {}; // name -> {root, kind, fileText}

// The fields of a table row, with their labels: an HSQC or HMBC row has two shifts.
const kRowFields = {
  plain: [
    ["shift", "Shift (ppm)"],
    ["intensity", "Intensity"],
  ],
  hsqc: [
    ["proton", "1H shift (ppm)"],
    ["carbon", "13C shift (ppm)"],
    ["intensity", "Intensity"],
  ],
};

function rowFields(kind) {
  return isCorrelation(kind) ? kRowFields.hsqc : kRowFields.plain;
}

function addTableRow(tbody, kind) {
  const tr = document.createElement("tr");
  for (const [field, label] of rowFields(kind)) {
    const td = document.createElement("td");
    const input = document.createElement("input");
    input.inputMode = "decimal";
    input.dataset.field = field;
    input.setAttribute("aria-label", label);
    td.append(input);
    tr.append(td);
  }
  tbody.append(tr);
}

function showMode(spectrum) {
  const mode = spectrum.root.querySelector(".mode-select").value;
  for (const entry of spectrum.root.querySelectorAll(".entry")) entry.hidden = entry.dataset.mode !== mode;
}

function buildSpectrumPanels() {
  const template = $("spectrum-template");
  for (const holder of document.querySelectorAll("[data-spectrum]")) {
    const root = template.content.firstElementChild.cloneNode(true);
    const name = holder.dataset.spectrum;
    const kind = holder.dataset.kind;
    root.querySelector("legend").textContent = holder.dataset.title;
    const select = root.querySelector(".mode-select");
    if (kind === "proton") {
      // The table's second column is the integral, as a number of protons.
      root.querySelectorAll(".entry-table th")[1].textContent = "Protons (integral)";
    }
    if (isCorrelation(kind)) {
      // An HSQC or HMBC row has a 1H shift, a 13C shift and an optional intensity.
      const head = root.querySelector(".entry-table thead tr");
      head.replaceChildren(
        ...["1H (ppm)", "13C (ppm)", "Intensity"].map((title) => {
          const th = document.createElement("th");
          th.scope = "col";
          th.textContent = title;
          return th;
        }),
      );
    }
    if (kind === "carbon") {
      select.querySelector('option[value="none"]').remove();
      select.value = "paste";
    }
    const tbody = root.querySelector(".entry-table tbody");
    for (let i = 0; i < kTableRows; i++) addTableRow(tbody, kind);
    root.querySelector(".add-row").addEventListener("click", () => addTableRow(tbody, kind));
    const spectrum = { root, kind, fileText: null };
    root.querySelector('.entry[data-mode="upload"] input').addEventListener("change", async (event) => {
      const file = event.target.files[0];
      spectrum.fileText = file === undefined ? null : await file.text();
      root.querySelector(".file-status").textContent = file === undefined ? "" : `Loaded ${file.name}`;
    });
    select.addEventListener("change", () => showMode(spectrum));
    holder.append(root);
    spectra[name] = spectrum;
    showMode(spectrum);
  }
}

function entryOf(spectrum) {
  const root = spectrum.root;
  return {
    mode: root.querySelector(".mode-select").value,
    text: root.querySelector("textarea").value,
    fileText: spectrum.fileText,
    rows: [...root.querySelectorAll(".entry-table tbody tr")].map((tr) =>
      Object.fromEntries(
        rowFields(spectrum.kind).map(([field]) => [field, tr.querySelector(`[data-field="${field}"]`).value]),
      ),
    ),
  };
}

/** The engine's spectra from the panels; throws PeakEntryError naming the panel. */
function currentSpectra() {
  const result = {};
  for (const [name, spectrum] of Object.entries(spectra)) {
    try {
      result[name] = spectrumFrom(entryOf(spectrum), spectrum.kind);
    } catch (error) {
      if (error instanceof PeakEntryError) {
        throw new PeakEntryError(`${spectrum.root.querySelector("legend").textContent}: ${error.message}`);
      }
      throw error;
    }
  }
  return result;
}

/** Puts a saved spectrum back into its panel (pasted text, or CSV as an upload). */
function restoreSpectrum(name, saved) {
  const spectrum = spectra[name];
  const select = spectrum.root.querySelector(".mode-select");
  spectrum.fileText = null;
  spectrum.root.querySelector(".file-status").textContent = "";
  if (saved === null) {
    select.value = "none";
  } else if (saved.format === "pasted") {
    select.value = "paste";
    spectrum.root.querySelector("textarea").value = saved.text;
  } else {
    select.value = "upload";
    spectrum.fileText = saved.text;
    spectrum.root.querySelector(".file-status").textContent = "Loaded from the saved results";
  }
  showMode(spectrum);
}

function showPeaks(peaks) {
  const tbody = $("peaks-table").querySelector("tbody");
  tbody.replaceChildren(
    ...peaks.map((peak, i) => {
      const tr = document.createElement("tr");
      for (const [text, className] of [
        [String(i + 1), "number"],
        [String(peak.shift), "number"],
        [peak.types.join(", "), ""],
      ]) {
        const td = document.createElement("td");
        td.textContent = text;
        if (className !== "") td.className = className;
        tr.append(td);
      }
      return tr;
    }),
  );
  $("peaks").hidden = false;
}

function showProtons(protons) {
  const box = $("protons");
  if (protons === null) {
    box.hidden = true;
    return;
  }
  const tbody = $("protons-table").querySelector("tbody");
  tbody.replaceChildren(
    ...protons.map((peak, i) => {
      const tr = document.createElement("tr");
      for (const text of [String(i + 1), String(peak.shift), peak.protons === null ? "–" : `${peak.protons}H`]) {
        const td = document.createElement("td");
        td.textContent = text;
        td.className = "number";
        tr.append(td);
      }
      return tr;
    }),
  );
  box.hidden = false;
}

// Lists cross peaks in the box `boxId` (its table `${boxId}-table`), hidden when there are none.
function showCrossPeaks(crossPeaks, boxId = "cross-peaks") {
  const box = $(boxId);
  if (crossPeaks === null) {
    box.hidden = true;
    return;
  }
  const tbody = $(`${boxId}-table`).querySelector("tbody");
  tbody.replaceChildren(
    ...crossPeaks.map((peak, i) => {
      const tr = document.createElement("tr");
      for (const text of [String(i + 1), String(peak.proton), String(peak.carbon)]) {
        const td = document.createElement("td");
        td.textContent = text;
        td.className = "number";
        tr.append(td);
      }
      return tr;
    }),
  );
  box.hidden = false;
}

function readSpectra() {
  showError("spectra-error", null);
  try {
    const current = currentSpectra();
    showPeaks(state.engine.readSpectra(current));
    showProtons(state.engine.readProtons(current));
    showCrossPeaks(state.engine.readHsqc(current));
    showCrossPeaks(state.engine.readHmbc(current), "hmbc-peaks");
    setStatus(
      "hmbc-note",
      current.hmbc !== null && current.hsqc === null ? "Without an HSQC, the HMBC is not used in the ranking." : "",
    );
    suggestGroups(current);
  } catch (error) {
    $("peaks").hidden = true;
    $("protons").hidden = true;
    $("cross-peaks").hidden = true;
    $("hmbc-peaks").hidden = true;
    showError("spectra-error", error);
  }
}

// ---- 3. groups ---------------------------------------------------------------------

const percent = (rate) => `${Math.round(rate * 100)}%`;

function evidenceText(e) {
  const where = `${e.low}–${e.high} ppm`;
  if (e.spectrum === "1H") {
    const protons = e.protons === null ? "" : ` (${e.protons}H)`;
    return (
      `1H peak ${e.peak + 1} at ${e.shift} ppm${protons}: H on the ${e.hallmark} (${e.h_count}) window ${where}; ` +
      `${percent(e.precision)} of nmrshiftdb2 molecules with such a peak have the group ` +
      `(${percent(e.base_rate)} of all molecules do)`
    );
  }
  const basis = e.source === "lab" ? "your lab's window" : `${e.molecules} molecules, ${e.source}`;
  return `13C peak ${e.peak + 1} at ${e.shift} ppm: ${e.hallmark} window ${where} (${basis})`;
}

function groupItem(choice) {
  const item = document.createElement("div");
  item.className = choice.suggested ? "group suggested" : "group";
  const head = document.createElement("div");
  head.className = "group-head";
  const name = document.createElement("span");
  name.className = "group-name";
  name.textContent = choice.group;
  const choices = document.createElement("fieldset");
  choices.className = "choices";
  choices.setAttribute("aria-label", choice.group);
  // "likely" only for groups with 1H evidence (candidates without them are back-burnered), or
  // when it is already chosen (a reopened record), so the choice in effect is always shown.
  const offerLikely = choice.fromProton || state.ticks[choice.group] === "likely";
  const values = offerLikely ? ["unsure", "likely", "present", "absent"] : ["unsure", "present", "absent"];
  for (const value of values) {
    const label = document.createElement("label");
    const radio = document.createElement("input");
    radio.type = "radio";
    radio.name = `group-${choice.group}`;
    radio.value = value;
    radio.checked = (state.ticks[choice.group] ?? "unsure") === value;
    radio.addEventListener("change", () => {
      state.ticks[choice.group] = value;
    });
    label.append(radio, ` ${value}`);
    choices.append(label);
  }
  head.append(name, choices);
  item.append(head);
  if (choice.evidence.length > 0) {
    const list = document.createElement("ul");
    list.className = "evidence";
    for (const e of choice.evidence) {
      const li = document.createElement("li");
      li.textContent = evidenceText(e);
      list.append(li);
    }
    item.append(list);
  }
  return item;
}

function showGroups() {
  const choices = groupChoices(state.groupNames, state.suggestions);
  const suggested = choices.filter((c) => c.suggested);
  const others = choices.filter((c) => !c.suggested);
  const box = $("groups");
  const intro = document.createElement("p");
  intro.className = "hint";
  intro.textContent =
    suggested.length === 0
      ? "The spectra suggest no group. You can still mark any group below."
      : `The spectra suggest ${suggested.length} group${suggested.length === 1 ? "" : "s"}:`;
  const more = document.createElement("details");
  more.className = "more-groups";
  const summary = document.createElement("summary");
  summary.textContent = `Other groups (${others.length})`;
  more.append(summary, ...others.map(groupItem));
  more.open = others.some((c) => (state.ticks[c.group] ?? "unsure") !== "unsure");
  box.replaceChildren(intro, ...suggested.map(groupItem), more);
}

function suggestGroups(current) {
  showError("groups-error", null);
  try {
    state.suggestions = state.engine.suggest(current, $("use-dept").checked);
    showGroups();
  } catch (error) {
    showError("groups-error", error);
  }
}

// ---- 4. ranking --------------------------------------------------------------------

function showSummary(ranking) {
  const tiers = tierCounts(ranking);
  const removed = removalCounts(ranking);
  const items = [
    ["PubChem records", ranking.rows],
    ["Distinct candidates", ranking.candidates.length],
    ["Active", tiers.active],
    ["Back-burner", tiers["back-burner"]],
    ["Eliminated", tiers.eliminated],
    ...Object.entries(removed).map(([reason, n]) => [`Removed: ${reason}`, n]),
  ];
  $("ranking-summary").replaceChildren(
    ...items.map(([label, value]) => {
      const div = document.createElement("div");
      const dt = document.createElement("dt");
      dt.textContent = label;
      const dd = document.createElement("dd");
      dd.textContent = String(value);
      div.append(dt, dd);
      return div;
    }),
  );
}

function candidateRow(candidate, rank) {
  const tr = document.createElement("tr");
  const cell = (className = "") => {
    const td = document.createElement("td");
    if (className !== "") td.className = className;
    tr.append(td);
    return td;
  };
  cell("number").textContent = String(rank);
  const link = document.createElement("a");
  link.href = pubchemLink(candidate.cid);
  link.target = "_blank";
  link.rel = "noopener";
  link.textContent = String(candidate.cid);
  cell("number").append(link);
  const tier = cell(`tier tier-${candidate.tier}`);
  tier.textContent = candidate.tier;
  cell().textContent =
    candidate.environments_most === 0
      ? "–"
      : candidate.environments_fewest === candidate.environments_most
        ? String(candidate.environments_most)
        : `${candidate.environments_fewest}–${candidate.environments_most}`;
  const fit = (candidate.prediction ?? null) === null ? null : (mark) => pairingTable(candidate, mark);
  scoreCell(cell(), predictionText(candidate), fit, candidate);
  const hsqcFit = (candidate.hsqc ?? null) === null ? null : (mark) => hsqcPairingTable(candidate, mark);
  scoreCell(cell(), hsqcText(candidate), hsqcFit, candidate);
  const hmbcCheck = (candidate.hmbc ?? null) === null ? null : () => hmbcTable(candidate);
  scoreCell(cell(), hmbcText(candidate), hmbcCheck, candidate);
  const notes = [...candidate.reasons, ...candidate.notes];
  const reasons = cell();
  if (notes.length > 0) {
    const list = document.createElement("ul");
    for (const note of notes) {
      const li = document.createElement("li");
      li.textContent = note;
      list.append(li);
    }
    reasons.append(list);
  }
  cell("smiles").textContent = candidate.smiles;
  return tr;
}

// Fills `td` with a score's `text`; when `makeTable(mark)` is given, the text opens the
// candidate's structure and that pairing table, drawn when first opened (a ranking can hold
// thousands of candidates).
function scoreCell(td, text, makeTable, candidate) {
  if (makeTable === null) {
    td.textContent = text;
    return;
  }
  const details = document.createElement("details");
  const summary = document.createElement("summary");
  summary.textContent = text;
  details.append(summary);
  details.addEventListener(
    "toggle",
    () => {
      const view = document.createElement("div");
      view.className = "pairing-view";
      const svg = document.createElementNS("http://www.w3.org/2000/svg", "svg");
      svg.setAttribute("class", "structure");
      view.append(svg);
      let mark = () => {};
      try {
        // The page is always black on white, so the drawing is too.
        mark = drawStructure(SmilesDrawer, candidate.smiles, svg, "light");
      } catch {
        svg.remove();
      }
      view.append(makeTable(mark));
      details.append(view);
    },
    { once: true },
  );
  td.append(details);
}

// A pairing table with `titles` and one row of cell texts per entry of `rows`; hovering over
// or focusing a row rings its carbons (`row.atoms`) on the drawing, through `mark(atoms)`.
function markedTable(titles, rows, cellsOf, mark) {
  const table = document.createElement("table");
  table.className = "pairing";
  const head = document.createElement("tr");
  for (const title of titles) {
    const th = document.createElement("th");
    th.scope = "col";
    th.textContent = title;
    head.append(th);
  }
  const thead = document.createElement("thead");
  thead.append(head);
  const tbody = document.createElement("tbody");
  for (const row of rows) {
    const tr = document.createElement("tr");
    tr.tabIndex = 0;
    tr.addEventListener("mouseenter", () => mark(row.atoms));
    tr.addEventListener("focus", () => mark(row.atoms));
    tr.addEventListener("mouseleave", () => mark([]));
    tr.addEventListener("blur", () => mark([]));
    for (const text of cellsOf(row)) {
      const td = document.createElement("td");
      td.textContent = text;
      tr.append(td);
    }
    tbody.append(tr);
  }
  table.append(thead, tbody);
  return table;
}

const dash = (value) => (value === null ? "–" : String(value));
const bondsOut = (bonds) => (bonds === null ? "no match" : `${bonds} bond${bonds === 1 ? "" : "s"} out`);

function hsqcPairingTable(candidate, mark) {
  return markedTable(
    ["Observed 1H / 13C (ppm)", "Predicted 1H / 13C (ppm)", "Difference 1H / 13C (13C after the shift)", "Matched 1H / 13C", "Carbons"],
    hsqcPairingRows(candidate, state.rankedCrossPeaks),
    (row) => [
      `${row.observedProton} / ${row.observedCarbon}`,
      `${dash(row.predictedProton)} / ${dash(row.predictedCarbon)}`,
      `${dash(row.protonDifference)} / ${dash(row.carbonDifference)}`,
      `${bondsOut(row.protonBonds)} / ${bondsOut(row.carbonBonds)}`,
      `${row.carbons}${row.second ? ", second H of a CH2" : ""}${row.overlap ? ", shares the cross peak" : ""}`,
    ],
    mark,
  );
}

const kVerdictText = {
  explained: "explained",
  "four-bond": "four bonds (half cost)",
  unexplained: "unexplained",
  unknown: "unknown (ends not paired; not counted)",
};

// The candidate's verdict on each HMBC cross peak. The engine does not say which atoms a cross
// peak was put on, so no row marks the drawing.
function hmbcTable(candidate) {
  return markedTable(
    ["Observed 1H / 13C (ppm)", "Verdict", "Bonds"],
    hmbcRows(candidate, state.rankedHmbc),
    (row) => [`${row.observedProton} / ${row.observedCarbon}`, kVerdictText[row.verdict] ?? row.verdict, dash(row.bonds)],
    () => {},
  );
}

// `mark(atoms)` rings those carbons on the drawn structure; hovering over or focusing a row
// marks the row's carbons.
function pairingTable(candidate, mark) {
  return markedTable(
    ["Observed (ppm)", "Predicted (ppm)", "Difference", "Matched", "Carbons"],
    pairingRows(candidate, state.rankedPeaks),
    (row) => [
      String(row.observed),
      dash(row.predicted),
      dash(row.difference),
      bondsOut(row.bonds),
      `${row.carbons}${row.overlap ? ", shares the peak" : ""}`,
    ],
    mark,
  );
}

function filteredCandidates() {
  const tier = $("tier-filter").value;
  return state.ranking.candidates
    .map((candidate, i) => ({ candidate, rank: i + 1 }))
    .filter(({ candidate }) => tier === "all" || candidate.tier === tier);
}

function showRows(reset) {
  const tbody = $("ranking-table").querySelector("tbody");
  if (reset) {
    tbody.replaceChildren();
    state.shown = 0;
  }
  const rows = filteredCandidates();
  const next = rows.slice(state.shown, state.shown + kPageSize);
  tbody.append(...next.map(({ candidate, rank }) => candidateRow(candidate, rank)));
  state.shown += next.length;
  const more = $("more-button");
  more.hidden = state.shown >= rows.length;
  more.textContent = `Show more (${rows.length - state.shown} left)`;
}

function showRanking(ranking) {
  state.ranking = ranking;
  showSummary(ranking);
  showRows(true);
  $("ranking").hidden = false;
}

function rankCandidates() {
  showError("ranking-error", null);
  setStatus("ranking-note", "");
  try {
    if (state.search === null) throw new PeakEntryError("search PubChem or load a list first (step 1)");
    const current = currentSpectra();
    const ranking = state.engine.rank({
      formula: state.search.formula,
      pubchemCsv: state.search.pubchemCsv,
      spectra: current,
      ...confirmedFrom(state.groupNames, state.ticks),
      useDept: $("use-dept").checked,
      table: state.table,
      // The 1H table only joins a 13C table: the HSQC score needs both.
      protonTable: state.table === null ? null : state.protonTable,
    });
    state.rankedPeaks = state.engine.readSpectra(current);
    state.rankedCrossPeaks = state.engine.readHsqc(current) ?? [];
    // The engine uses an HMBC only with an HSQC (and reads it only then).
    state.rankedHmbc = current.hsqc === null ? [] : (state.engine.readHmbc(current) ?? []);
    state.rankedWith = state.table === null ? null : { sha256: state.tableSha256 };
    const usedProtons = state.table !== null && state.protonTable !== null && current.hsqc !== null;
    state.rankedWithProtons = usedProtons ? { sha256: state.protonTableSha256 } : null;
    showRanking(ranking);
  } catch (error) {
    showError("ranking-error", error);
  }
}

// ---- downloads and re-import -------------------------------------------------------

function download(name, text, type) {
  const url = URL.createObjectURL(new Blob([text], { type }));
  const a = document.createElement("a");
  a.href = url;
  a.download = name;
  document.body.append(a);
  a.click();
  a.remove();
  URL.revokeObjectURL(url);
}

function downloadRecord() {
  showError("ranking-error", null);
  try {
    const record = makeRecord({
      ...state.search,
      spectra: currentSpectra(),
      ...confirmedFrom(state.groupNames, state.ticks),
      useDept: $("use-dept").checked,
      ranking: state.ranking,
      shiftTable: state.ranking === null ? null : state.rankedWith,
      protonTable: state.ranking === null ? null : state.rankedWithProtons,
    });
    download(recordFileName(record.formula, record.queryDate), recordJson(record), "application/json");
  } catch (error) {
    showError("ranking-error", error);
  }
}

function downloadCsv() {
  const name = recordFileName(state.search.formula, state.search.queryDate).replace(/\.json$/, "-ranking.csv");
  download(name, rankingCsv(state.ranking), "text/csv");
}

// How a re-ranked record compares with the ranking it saved.
function reRankNote(record) {
  if (sameRanking(record.ranking, state.ranking)) return "Re-ranked: the same result as the saved one.";
  const savedTable = record.shiftTable?.sha256 ?? null;
  const tableNow = state.rankedWith?.sha256 ?? null;
  if (savedTable !== tableNow) {
    return (
      "Re-ranked: the result differs from the saved one, which was scored " +
      (savedTable === null ? "without a 13C shift table." : "with a different 13C shift table.")
    );
  }
  const savedProtons = record.protonTable?.sha256 ?? null;
  const protonsNow = state.rankedWithProtons?.sha256 ?? null;
  if (savedProtons !== protonsNow) {
    return (
      "Re-ranked: the result differs from the saved one, which was scored " +
      (savedProtons === null ? "without the HSQC's 1H shift table." : "with a different 1H shift table.")
    );
  }
  return "Re-ranked: the result differs from the saved one (this version of ARISE ranks differently).";
}

async function openRecord(event) {
  showError("candidates-error", null);
  const file = event.target.files[0];
  if (file === undefined) return;
  try {
    const record = readRecord(await file.text());
    $("formula").value = record.formula;
    useSearch(
      { formula: record.formula, queryDate: record.queryDate, pubchemUrl: record.pubchemUrl, pubchemCsv: record.pubchemCsv },
      `saved results ${file.name}`,
    );
    for (const name of Object.keys(spectra)) restoreSpectrum(name, record.spectra[name]);
    $("use-dept").checked = record.useDept;
    state.ticks = {};
    for (const group of record.present) state.ticks[group] = "present";
    for (const group of record.absent) state.ticks[group] = "absent";
    for (const group of record.likely) state.ticks[group] = "likely";
    readSpectra();
    await state.tableReady; // rank with the tables when they are still downloading
    rankCandidates();
    if (record.ranking !== null && state.ranking !== null) {
      setStatus("ranking-note", reRankNote(record));
    }
  } catch (error) {
    showError("candidates-error", error);
  } finally {
    event.target.value = "";
  }
}

// ---- the shift tables ---------------------------------------------------------------

function megabytes(bytes) {
  return (bytes / 1e6).toFixed(1);
}

// Downloads one table at `url` and reads it into the engine: {table, sha256}. `name` ("13C",
// "1H") is for the progress messages.
async function loadTable(url, name) {
  const bytes = await fetchShiftTable({
    fetchImpl: (address) => fetch(address),
    url,
    onProgress: ({ received, total }) => {
      setStatus(
        "table-status",
        total === null
          ? `Downloading the ${name} shift table: ${megabytes(received)} MB…`
          : `Downloading the ${name} shift table: ${megabytes(received)} of ${megabytes(total)} MB…`,
      );
    },
  });
  const sha256 = await tableFingerprint(bytes);
  return { table: state.engine.readShiftTable(bytes), sha256 };
}

/**
 * Downloads and reads the shift tables, 13C first; candidates are ranked without predicted
 * shifts until the 13C table is ready, and without the HSQC until the 1H table is too.
 */
async function loadShiftTables() {
  try {
    const carbon = await loadTable(kShiftTablePath, "13C");
    state.table = carbon.table;
    state.tableSha256 = carbon.sha256;
    if (state.ranking !== null) rankCandidates();
  } catch (error) {
    setStatus(
      "table-status",
      `The 13C shift table did not load (${error.message}): candidates are ranked without predicted shifts.`,
    );
    return;
  }
  try {
    const proton = await loadTable(kProtonTablePath, "1H");
    state.protonTable = proton.table;
    state.protonTableSha256 = proton.sha256;
    setStatus(
      "table-status",
      "Shift tables ready: candidates are also scored by predicted 13C shifts, and by the HSQC (and an HMBC with it) when you enter one.",
    );
    if (state.ranking !== null) rankCandidates();
  } catch (error) {
    setStatus(
      "table-status",
      `13C shift table ready. The 1H shift table did not load (${error.message}): an HSQC or HMBC is not used.`,
    );
  }
}

// ---- start -------------------------------------------------------------------------

async function start() {
  buildSpectrumPanels();
  try {
    state.engine = await loadEngine(createAriseEngine);
    state.groupNames = state.engine.groupNames();
    setStatus("engine-status", "");
    state.tableReady = loadShiftTables();
  } catch (error) {
    setStatus("engine-status", `The engine did not load: ${error.message}`);
    for (const button of document.querySelectorAll("button")) button.disabled = true;
    return;
  }
  $("search-form").addEventListener("submit", searchPubChem);
  $("pubchem-file").addEventListener("change", loadPubChemFile);
  $("record-file").addEventListener("change", openRecord);
  $("check-button").addEventListener("click", readSpectra);
  $("use-dept").addEventListener("change", () => {
    try {
      suggestGroups(currentSpectra());
    } catch {
      // The spectra are not readable yet; suggestions come with "Read spectra".
    }
  });
  $("rank-button").addEventListener("click", rankCandidates);
  $("tier-filter").addEventListener("change", () => showRows(true));
  $("more-button").addEventListener("click", () => showRows(false));
  $("download-record").addEventListener("click", downloadRecord);
  $("download-csv").addEventListener("click", downloadCsv);
}

start();
