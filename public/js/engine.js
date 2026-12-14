// The ARISE engine as the page uses it. The engine (apps/wasm) answers every call with JSON
// text; this module parses it and turns an {"error": {code, message}} answer into a thrown
// EngineError, so the page handles failures in one place.
//
// The engine module is passed in (`createAriseEngine` from arise_engine.js), so the page and
// the Node tests load it from their own locations.

/** A failure reported by the engine, with its code ("ParseError", "InvalidArgument", ...). */
export class EngineError extends Error {
  constructor(code, message) {
    super(message);
    this.name = "EngineError";
    this.code = code;
  }
}

/** Parses one engine answer; throws EngineError for an error answer. */
export function parseAnswer(text) {
  const answer = JSON.parse(text);
  if (answer !== null && typeof answer === "object" && "error" in answer) {
    throw new EngineError(answer.error.code, answer.error.message);
  }
  return answer;
}

/**
 * Wraps an instantiated engine module (the object createAriseEngine resolves to).
 *
 * Spectra are {carbon, dept135, dept90, proton, hsqc, hmbc}; each spectrum is {format: "csv" |
 * "pasted", text}, and dept135/dept90/proton/hsqc/hmbc are null when not recorded. A pasted
 * HSQC or HMBC has a 1H shift, then a 13C shift, then optionally an intensity on each line.
 */
export function wrapEngine(module) {
  return {
    /** The PubChem address listing every compound with `formula`. */
    searchUrl(formula) {
      return parseAnswer(module.searchUrl(formula)).url;
    },
    /** Every functional group's name, in the engine's order. */
    groupNames() {
      return parseAnswer(module.groupNames());
    },
    /**
     * A SMILES string as ARISE reads it: {atoms, bonds}, atoms as element symbols in ARISE's
     * atom numbering, bonds as [first atom, second atom, order 1-3].
     */
    readStructure(smiles) {
      return parseAnswer(module.readStructure(smiles));
    },
    /** The 13C peaks with their possible DEPT types: [{shift, types}]. */
    readSpectra(spectra) {
      return parseAnswer(module.readSpectra(spectra));
    },
    /** The 1H peaks as read: [{shift, protons}], or null without a 1H spectrum. */
    readProtons(spectra) {
      return parseAnswer(module.readProtons(spectra));
    },
    /** The HSQC cross peaks as read: [{proton, carbon, intensity}], or null without an HSQC. */
    readHsqc(spectra) {
      return parseAnswer(module.readHsqc(spectra));
    },
    /** The HMBC cross peaks as read: [{proton, carbon, intensity}], or null without an HMBC. */
    readHmbc(spectra) {
      return parseAnswer(module.readHmbc(spectra));
    },
    /** Group suggestions with their 13C and 1H evidence: [{group, evidence: [...]}]. */
    suggest(spectra, useDept) {
      return parseAnswer(module.suggest(spectra, useDept));
    },
    /**
     * Reads a shift table's bytes (a Uint8Array: the site's data/carbon_shifts.arst for 13C,
     * data/proton_shifts.arst for 1H) into an engine object to pass to rank as `table` or
     * `protonTable`. Free it with its delete() method.
     */
    readShiftTable(bytes) {
      const answer = module.readShiftTable(bytes);
      if (typeof answer === "string") {
        parseAnswer(answer); // throws the engine's EngineError
        throw new Error(`readShiftTable answered neither a table nor an error: ${answer}`);
      }
      return answer;
    },
    /**
     * The cleaned PubChem list, ranked: {formula, rows, removed, candidates}. `likely` are
     * groups confirmed from 1H evidence only: candidates without them are back-burnered.
     * With a `table` from readShiftTable, every candidate not eliminated is also scored by its
     * predicted 13C shifts (its `prediction`); without one, `prediction` is null. With a
     * `protonTable` too and an HSQC in the spectra, each is also scored against the HSQC (its
     * `hsqc`), and candidates are ordered by tier, then `combined` (13C score + 2 x HSQC score).
     * With an HMBC as well, each is also checked against the HMBC cross peaks (its `hmbc`: counts
     * and, per cross peak, a verdict and bond count), and `combined` adds 0.5 x the HMBC score
     * when it has one. An HMBC without an HSQC is not used.
     */
    rank({
      formula,
      pubchemCsv,
      spectra,
      present,
      absent,
      likely = [],
      useDept,
      table = null,
      protonTable = null,
    }) {
      return parseAnswer(
        module.rank(formula, pubchemCsv, spectra, present, absent, likely, useDept, table, protonTable),
      );
    },
  };
}

/** Instantiates the engine module and wraps it. */
export async function loadEngine(createAriseEngine) {
  return wrapEngine(await createAriseEngine());
}
