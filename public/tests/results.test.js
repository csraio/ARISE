// public/js/results.js: summaries of a ranking and its CSV for spreadsheets.
import assert from "node:assert/strict";
import { test } from "node:test";

import {
  pairingRows,
  predictionText,
  pubchemLink,
  rankingCsv,
  removalCounts,
  tierCounts,
} from "../js/results.js";

const ranking = {
  formula: "F",
  rows: 5,
  removed: [
    { cid: 9, smiles: "x", reason: "mixture" },
    { cid: 8, smiles: "y", reason: "mixture" },
    { cid: 7, smiles: "z", reason: "charged" },
  ],
  candidates: [
    {
      cid: 1,
      smiles: "first-structure",
      tier: "active",
      reasons: [],
      notes: ["assumes 1 overlapping peak"],
      assumed_overlaps: 1,
      environments_fewest: 3,
      environments_most: 4,
      prediction: {
        score: 0.42,
        unexplained: 1,
        overlaps: 0,
        groups: [
          { atoms: [0], predicted: 30.5, radius: 4, peak: 1, cost: 0.2, overlap: false },
          { atoms: [1, 2], predicted: 128.25, radius: 2, peak: 0, cost: 0.9, overlap: false },
          { atoms: [3], predicted: null, radius: -1, peak: 2, cost: 1, overlap: true },
        ],
      },
    },
    {
      cid: 2,
      smiles: "second-structure",
      tier: "eliminated",
      reasons: ['lacks "ketone"', "second, reason"],
      notes: [],
      assumed_overlaps: 0,
      environments_fewest: 0,
      environments_most: 0,
      prediction: null,
    },
  ],
};

test("tierCounts counts every tier, zero included", () => {
  assert.deepEqual(tierCounts(ranking), { active: 1, "back-burner": 0, eliminated: 1 });
});

test("removalCounts counts each reason", () => {
  assert.deepEqual(removalCounts(ranking), { mixture: 2, charged: 1 });
  assert.deepEqual(removalCounts({ ...ranking, removed: [] }), {});
});

test("rankingCsv has one row per candidate in rank order, quoted where needed", () => {
  assert.equal(
    rankingCsv(ranking),
    "rank,cid,smiles,tier,assumed_overlaps,environments_fewest,environments_most,score," +
      "unexplained_peaks,overlapping_groups,reasons,notes\n" +
      "1,1,first-structure,active,1,3,4,0.42,1,0,,assumes 1 overlapping peak\n" +
      '2,2,second-structure,eliminated,0,0,0,,,,"lacks ""ketone""; second, reason",\n',
  );
});

test("predictionText says how well the predicted 13C shifts fit, or that none were made", () => {
  assert.equal(predictionText(ranking.candidates[0]), "score 0.42 · 1 peak unexplained");
  assert.equal(predictionText(ranking.candidates[1]), "not scored");
  const plain = { prediction: { score: 0, unexplained: 0, overlaps: 0, groups: [] } };
  assert.equal(predictionText(plain), "score 0");
  const many = { prediction: { score: 1.5, unexplained: 2, overlaps: 3, groups: [] } };
  assert.equal(predictionText(many), "score 1.5 · 2 peaks unexplained · 3 groups share a peak");
  const one = { prediction: { score: 1, unexplained: 0, overlaps: 1, groups: [] } };
  assert.equal(predictionText(one), "score 1 · 1 group shares a peak");
});

test("pairingRows pairs each observed peak with its predicted carbons, by peak order", () => {
  const peaks = [{ shift: 128.4 }, { shift: 30.1 }, { shift: 77 }];
  assert.deepEqual(pairingRows(ranking.candidates[0], peaks), [
    { observed: 128.4, predicted: 128.25, difference: 0.15, bonds: 2, carbons: 2, overlap: false, atoms: [1, 2] },
    { observed: 30.1, predicted: 30.5, difference: -0.4, bonds: 4, carbons: 1, overlap: false, atoms: [0] },
    { observed: 77, predicted: null, difference: null, bonds: null, carbons: 1, overlap: true, atoms: [3] },
  ]);
  assert.deepEqual(pairingRows(ranking.candidates[1], peaks), []);
});

test("pubchemLink points at the compound page", () => {
  assert.equal(pubchemLink(2244), "https://pubchem.ncbi.nlm.nih.gov/compound/2244");
});
