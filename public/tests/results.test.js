// public/js/results.js: summaries of a ranking and its CSV for spreadsheets.
import assert from "node:assert/strict";
import { test } from "node:test";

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
      hsqc: {
        score: 0.25,
        unexplained: 1,
        overlaps: 1,
        carbon_offset: -1.5,
        slots: [
          // prettier-ignore
          { atoms: [0], carbon: 30.5, proton: 2.1, carbon_radius: 4, proton_radius: 3, second: false, peak: 1, cost: 0.3, overlap: false },
          // prettier-ignore
          { atoms: [1, 2], carbon: 128.25, proton: null, carbon_radius: 2, proton_radius: -1, second: false, peak: 0, cost: 1, overlap: false },
          // prettier-ignore
          { atoms: [1, 2], carbon: 128.25, proton: 7.0, carbon_radius: 2, proton_radius: 1, second: true, peak: 0, cost: 2, overlap: true },
        ],
      },
      hmbc: {
        score: 3.5,
        explained: 2,
        four_bond: 1,
        unexplained: 1,
        unknown: 1,
        peaks: [
          { verdict: "explained", bonds: 2 },
          { verdict: "four-bond", bonds: 4 },
          { verdict: "unknown", bonds: null },
          { verdict: "unexplained", bonds: 5 },
          { verdict: "explained", bonds: 3 },
        ],
      },
      combined: 0.92,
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
      hsqc: null,
      hmbc: null,
      combined: null,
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

test("rankingCsv leaves the HMBC score empty when no cross peak was counted", () => {
  const hmbc = { score: null, explained: 0, four_bond: 0, unexplained: 0, unknown: 2, peaks: [] };
  const one = { ...ranking, candidates: [{ ...ranking.candidates[0], hmbc }] };
  assert.match(rankingCsv(one).split("\n")[1], /,-1\.5,,0,0,0,2,0\.92,/);
});

test("rankingCsv has one row per candidate in rank order, quoted where needed", () => {
  assert.equal(
    rankingCsv(ranking),
    "rank,cid,smiles,tier,assumed_overlaps,environments_fewest,environments_most,score," +
      "unexplained_peaks,overlapping_groups,hsqc_score,unexplained_cross_peaks," +
      "hsqc_carbon_offset,hmbc_score,hmbc_explained,hmbc_four_bond,hmbc_unexplained,hmbc_unknown," +
      "combined_score,reasons,notes\n" +
      "1,1,first-structure,active,1,3,4,0.42,1,0,0.25,1,-1.5,3.5,2,1,1,1,0.92,,assumes 1 overlapping peak\n" +
      '2,2,second-structure,eliminated,0,0,0,,,,,,,,,,,,,"lacks ""ketone""; second, reason",\n',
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

test("hsqcText says how well the predicted HSQC fits, or that it was not scored", () => {
  assert.equal(
    hsqcText(ranking.candidates[0]),
    "score 0.25 · 13C shifted by -1.5 ppm · 1 cross peak unexplained · 1 group shares a cross peak",
  );
  assert.equal(hsqcText(ranking.candidates[1]), "not scored");
  assert.equal(hsqcText({}), "not scored");
  const plain = { hsqc: { score: 0, unexplained: 0, overlaps: 0, carbon_offset: 0, slots: [] } };
  assert.equal(hsqcText(plain), "score 0");
});

test("hsqcPairingRows pairs each cross peak with its predicted carbons, by cross peak order", () => {
  const crossPeaks = [
    { proton: 7.2, carbon: 127.9, intensity: null },
    { proton: 2.0, carbon: 29.4, intensity: null },
  ];
  assert.deepEqual(hsqcPairingRows(ranking.candidates[0], crossPeaks), [
    {
      observedProton: 7.2,
      observedCarbon: 127.9,
      predictedProton: null,
      predictedCarbon: 128.25,
      protonDifference: null,
      // 127.9 - (-1.5) - 128.25: the 13C offset is taken off before comparing.
      carbonDifference: 1.15,
      protonBonds: null,
      carbonBonds: 2,
      carbons: 2,
      second: false,
      overlap: false,
      atoms: [1, 2],
    },
    {
      observedProton: 7.2,
      observedCarbon: 127.9,
      predictedProton: 7.0,
      predictedCarbon: 128.25,
      protonDifference: 0.2,
      carbonDifference: 1.15,
      protonBonds: 1,
      carbonBonds: 2,
      carbons: 2,
      second: true,
      overlap: true,
      atoms: [1, 2],
    },
    {
      observedProton: 2.0,
      observedCarbon: 29.4,
      predictedProton: 2.1,
      predictedCarbon: 30.5,
      protonDifference: -0.1,
      carbonDifference: 0.4,
      protonBonds: 3,
      carbonBonds: 4,
      carbons: 1,
      second: false,
      overlap: false,
      atoms: [0],
    },
  ]);
  assert.deepEqual(hsqcPairingRows(ranking.candidates[1], crossPeaks), []);
});

test("hmbcText counts the cross peaks by verdict, or says it was not scored", () => {
  assert.equal(
    hmbcText(ranking.candidates[0]),
    "score 3.5 · 2 explained · 1 four-bond · 1 unexplained · 1 unknown",
  );
  assert.equal(hmbcText(ranking.candidates[1]), "not scored");
  assert.equal(hmbcText({}), "not scored");
  const fits = { hmbc: { score: 0, explained: 3, four_bond: 0, unexplained: 0, unknown: 0, peaks: [] } };
  assert.equal(hmbcText(fits), "score 0 · 3 explained");
  // No cross peak could be counted: the candidate is ranked by its other scores alone.
  const none = { hmbc: { score: null, explained: 0, four_bond: 0, unexplained: 0, unknown: 2, peaks: [] } };
  assert.equal(hmbcText(none), "no cross peak counted · 2 unknown");
});

test("hmbcRows gives each cross peak its verdict and bond count, in cross peak order", () => {
  const crossPeaks = [
    { proton: 2.1, carbon: 170.2, intensity: null },
    { proton: 2.1, carbon: 60.5, intensity: null },
    { proton: 4.1, carbon: 99.9, intensity: null },
    { proton: 1.2, carbon: 170.2, intensity: null },
    { proton: 4.1, carbon: 14.2, intensity: null },
  ];
  assert.deepEqual(hmbcRows(ranking.candidates[0], crossPeaks), [
    { observedProton: 2.1, observedCarbon: 170.2, verdict: "explained", bonds: 2, atoms: [] },
    { observedProton: 2.1, observedCarbon: 60.5, verdict: "four-bond", bonds: 4, atoms: [] },
    { observedProton: 4.1, observedCarbon: 99.9, verdict: "unknown", bonds: null, atoms: [] },
    { observedProton: 1.2, observedCarbon: 170.2, verdict: "unexplained", bonds: 5, atoms: [] },
    { observedProton: 4.1, observedCarbon: 14.2, verdict: "explained", bonds: 3, atoms: [] },
  ]);
  assert.deepEqual(hmbcRows(ranking.candidates[1], crossPeaks), []);
});

test("pubchemLink points at the compound page", () => {
  assert.equal(pubchemLink(2244), "https://pubchem.ncbi.nlm.nih.gov/compound/2244");
});
