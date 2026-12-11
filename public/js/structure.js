// A candidate's structure, drawn with SmilesDrawer (public/vendor/smiles-drawer), with marks on
// atoms chosen by ARISE's atom numbers: an atom's number is its order in the SMILES, and
// SmilesDrawer numbers its layout's atoms the same way, with the same bonds between them
// (public/tests/structure.test.js checks both on the benchmark search). SmilesDrawer's own highlighting picks atoms by SMILES atom
// class instead, so the marks are drawn here, at the layout's positions.
//
// SmilesDrawer is passed in (its module's default export), so the page and the Node tests
// load it from their own locations.

const kSvgNamespace = "http://www.w3.org/2000/svg";

const kBondOrders = { "-": 1, "=": 2, "#": 3 };

// The graph of a SmilesDrawer preprocessor that has read a SMILES string, in the shape of the
// engine's readStructure: atoms as element symbols, bonds as [first atom, second atom, order
// 1-3] (any other SmilesDrawer bond type is passed on as its own symbol).
function graphOf(preprocessor) {
  return {
    atoms: preprocessor.graph.vertices.map((v) => v.value.element),
    bonds: preprocessor.graph.edges.map((e) => [
      e.sourceId,
      e.targetId,
      kBondOrders[e.bondType] ?? e.bondType,
    ]),
  };
}

/**
 * `smiles` as SmilesDrawer reads it, without a layout (about 30 times faster than
 * layoutGraph): {atoms, bonds} in SmilesDrawer's numbering, shaped like the engine's
 * readStructure. Throws when SmilesDrawer cannot read the SMILES.
 */
export function readGraph(SmilesDrawer, smiles) {
  const preprocessor = new SmilesDrawer.SvgDrawer({}).preprocessor;
  preprocessor.initDraw(SmilesDrawer.Parser.parse(smiles), "light", true, []);
  return graphOf(preprocessor);
}

/**
 * The graph SmilesDrawer draws for `smiles`, after its 2D layout: readGraph's {atoms, bonds}
 * plus `positions`, one {x, y} per atom. Throws when SmilesDrawer cannot read the SMILES.
 */
export function layoutGraph(SmilesDrawer, smiles) {
  const preprocessor = new SmilesDrawer.SvgDrawer({}).preprocessor;
  preprocessor.initDraw(SmilesDrawer.Parser.parse(smiles), "light", true, []);
  preprocessor.processGraph();
  return {
    ...graphOf(preprocessor),
    positions: preprocessor.graph.vertices.map((v) => ({ x: v.position.x, y: v.position.y })),
  };
}

/**
 * Draws `smiles` into the <svg> element `svg` (its theme "dark" or "light") and returns
 * mark(atoms): marks those atom numbers with a ring each, replacing any earlier marks
 * (an empty list clears them).
 */
export function drawStructure(SmilesDrawer, smiles, svg, theme) {
  const drawer = new SmilesDrawer.SvgDrawer({ width: 260, height: 220 });
  drawer.draw(SmilesDrawer.Parser.parse(smiles), svg, theme);
  const positions = drawer.preprocessor.graph.vertices.map((v) => v.position);
  const radius = drawer.preprocessor.opts.bondLength / 3;
  const marks = document.createElementNS(kSvgNamespace, "g");
  marks.setAttribute("class", "atom-marks");
  svg.append(marks);
  return function mark(atoms) {
    marks.replaceChildren(
      ...atoms.map((atom) => {
        const ring = document.createElementNS(kSvgNamespace, "circle");
        ring.setAttribute("cx", String(positions[atom].x));
        ring.setAttribute("cy", String(positions[atom].y));
        ring.setAttribute("r", String(radius));
        return ring;
      }),
    );
  };
}
