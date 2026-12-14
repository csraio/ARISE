// Summaries of the engine's ranking, and the ranking as CSV for a spreadsheet.

/** How many candidates each tier holds. */
export function tierCounts(ranking) {
  const counts = { active: 0, "back-burner": 0, eliminated: 0 };
  for (const candidate of ranking.candidates) counts[candidate.tier] += 1;
  return counts;
}

/** How many PubChem records cleaning removed, by reason. */
export function removalCounts(ranking) {
  const counts = {};
  for (const removal of ranking.removed) counts[removal.reason] = (counts[removal.reason] ?? 0) + 1;
  return counts;
}

function csvField(value) {
  const text = String(value);
  return /[",\n\r]/.test(text) ? `"${text.replaceAll('"', '""')}"` : text;
}

/**
 * The ranking as CSV, one row per candidate in rank order; reasons and notes joined by "; ".
 * The score columns are empty for a candidate not scored by predicted 13C shifts, the HSQC
 * columns for one not scored against an HSQC, and the HMBC ones for one not checked against an
 * HMBC (the HMBC score alone when no cross peak was counted).
 */
export function rankingCsv(ranking) {
  const header =
    "rank,cid,smiles,tier,assumed_overlaps,environments_fewest,environments_most,score," +
    "unexplained_peaks,overlapping_groups,hsqc_score,unexplained_cross_peaks," +
    "hsqc_carbon_offset,hmbc_score,hmbc_explained,hmbc_four_bond,hmbc_unexplained,hmbc_unknown," +
    "combined_score,reasons,notes\n";
  return (
    header +
    ranking.candidates
      .map((c, i) =>
        [
          i + 1,
          c.cid,
          c.smiles,
          c.tier,
          c.assumed_overlaps,
          c.environments_fewest,
          c.environments_most,
          c.prediction?.score ?? "",
          c.prediction?.unexplained ?? "",
          c.prediction?.overlaps ?? "",
          c.hsqc?.score ?? "",
          c.hsqc?.unexplained ?? "",
          c.hsqc?.carbon_offset ?? "",
          c.hmbc?.score ?? "",
          c.hmbc?.explained ?? "",
          c.hmbc?.four_bond ?? "",
          c.hmbc?.unexplained ?? "",
          c.hmbc?.unknown ?? "",
          c.combined ?? "",
          c.reasons.join("; "),
          c.notes.join("; "),
        ]
          .map(csvField)
          .join(",") + "\n",
      )
      .join("")
  );
}

function counted(count, one, many) {
  return `${count} ${count === 1 ? one : many}`;
}

/**
 * How well a candidate's predicted 13C shifts fit the peaks (lower scores fit better), or
 * "not scored" when it was not scored (eliminated, or ranked without a shift table).
 */
export function predictionText(candidate) {
  const p = candidate.prediction;
  if (p === null || p === undefined) return "not scored";
  const parts = [`score ${p.score}`];
  if (p.unexplained > 0) parts.push(`${counted(p.unexplained, "peak", "peaks")} unexplained`);
  if (p.overlaps > 0) parts.push(`${counted(p.overlaps, "group shares", "groups share")} a peak`);
  return parts.join(" · ");
}

/**
 * The scoring's pairing of observed peaks with the candidate's carbons, one row per group of
 * equivalent carbons, in the order of the peaks they were paired with. `peaks` is the 13C
 * list as the engine read it (readSpectra): a pairing's `peak` indexes it. Each row: the
 * observed and predicted shift (ppm), observed minus predicted (rounded to 0.001 ppm), how
 * many bonds out the table matched the carbons' surroundings (null if not at all), how many
 * equivalent carbons the group has, whether the group shares its peak with another, and the
 * carbons' atom numbers (their order in the candidate's SMILES).
 */
export function pairingRows(candidate, peaks) {
  const groups = candidate.prediction?.groups ?? [];
  return [...groups]
    .sort((a, b) => a.peak - b.peak)
    .map((g) => {
      const observed = peaks[g.peak].shift;
      const predicted = g.predicted;
      return {
        observed,
        predicted,
        difference: predicted === null ? null : Math.round((observed - predicted) * 1000) / 1000,
        bonds: g.radius < 0 ? null : g.radius,
        carbons: g.atoms.length,
        overlap: g.overlap,
        atoms: g.atoms,
      };
    });
}

/**
 * How well a candidate's predicted HSQC fits the cross peaks (lower scores fit better), with
 * the 13C shift taken off every cross peak first, or "not scored".
 */
export function hsqcText(candidate) {
  const h = candidate.hsqc;
  if (h === null || h === undefined) return "not scored";
  const parts = [`score ${h.score}`];
  if (h.carbon_offset !== 0) parts.push(`13C shifted by ${h.carbon_offset} ppm`);
  if (h.unexplained > 0) parts.push(`${counted(h.unexplained, "cross peak", "cross peaks")} unexplained`);
  if (h.overlaps > 0) parts.push(`${counted(h.overlaps, "group shares", "groups share")} a cross peak`);
  return parts.join(" · ");
}

function rounded(value) {
  return Math.round(value * 1000) / 1000;
}

/**
 * The HSQC score's pairing of cross peaks with the candidate's carbons, one row per predicted
 * cross peak (a CH2 group's second one only when it was paired), in the order of the cross
 * peaks. `crossPeaks` is the HSQC as the engine read it (readHsqc): a slot's `peak` indexes
 * it. Differences are observed minus predicted, rounded to 0.001 ppm; the 13C one is taken
 * after the score's 13C shift (carbon_offset) is removed from the observed shift. Bonds out
 * are how far the tables matched the carbons' surroundings, per nucleus (null if not at all).
 */
export function hsqcPairingRows(candidate, crossPeaks) {
  const h = candidate.hsqc;
  if (h === null || h === undefined) return [];
  return [...h.slots]
    .sort((a, b) => a.peak - b.peak)
    .map((s) => {
      const observed = crossPeaks[s.peak];
      return {
        observedProton: observed.proton,
        observedCarbon: observed.carbon,
        predictedProton: s.proton,
        predictedCarbon: s.carbon,
        protonDifference: s.proton === null ? null : rounded(observed.proton - s.proton),
        carbonDifference: s.carbon === null ? null : rounded(observed.carbon - h.carbon_offset - s.carbon),
        protonBonds: s.proton_radius < 0 ? null : s.proton_radius,
        carbonBonds: s.carbon_radius < 0 ? null : s.carbon_radius,
        carbons: s.atoms.length,
        second: s.second,
        overlap: s.overlap,
        atoms: s.atoms,
      };
    });
}

/**
 * How a candidate explains the HMBC cross peaks: its score (lower is better; none when no
 * cross peak could be counted) and how many cross peaks got each verdict, or "not scored".
 */
export function hmbcText(candidate) {
  const h = candidate.hmbc;
  if (h === null || h === undefined) return "not scored";
  const parts = [h.score === null ? "no cross peak counted" : `score ${h.score}`];
  for (const [count, name] of [
    [h.explained, "explained"],
    [h.four_bond, "four-bond"],
    [h.unexplained, "unexplained"],
    [h.unknown, "unknown"],
  ]) {
    if (count > 0) parts.push(`${count} ${name}`);
  }
  return parts.join(" · ");
}

/**
 * One row per HMBC cross peak, in their order: its shifts, the candidate's verdict on it
 * ("explained", "four-bond", "unexplained" or "unknown") and the bond count behind it (null
 * when unknown or without a path). `crossPeaks` is the HMBC as the engine read it (readHmbc).
 * The engine does not say which atoms a cross peak was put on, so `atoms` is empty.
 */
export function hmbcRows(candidate, crossPeaks) {
  const h = candidate.hmbc;
  if (h === null || h === undefined) return [];
  return h.peaks.map((p, i) => ({
    observedProton: crossPeaks[i].proton,
    observedCarbon: crossPeaks[i].carbon,
    verdict: p.verdict,
    bonds: p.bonds,
    atoms: [],
  }));
}

/** The PubChem page of a compound. */
export function pubchemLink(cid) {
  return `https://pubchem.ncbi.nlm.nih.gov/compound/${cid}`;
}
