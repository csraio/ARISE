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
 * The score columns are empty for a candidate not scored by predicted 13C shifts.
 */
export function rankingCsv(ranking) {
  const header =
    "rank,cid,smiles,tier,assumed_overlaps,environments_fewest,environments_most,score," +
    "unexplained_peaks,overlapping_groups,reasons,notes\n";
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

/** The PubChem page of a compound. */
export function pubchemLink(cid) {
  return `https://pubchem.ncbi.nlm.nih.gov/compound/${cid}`;
}
