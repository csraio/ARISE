// A candidate's structure, drawn with SmilesDrawer (public/vendor/smiles-drawer), with marks on
// atoms chosen by ARISE's atom numbers: an atom's number is its order in the SMILES, and
// SmilesDrawer numbers its layout's atoms the same way (public/tests/structure.test.js checks
// that on the benchmark search). SmilesDrawer's own highlighting picks atoms by SMILES atom
// class instead, so the marks are drawn here, at the layout's positions.
//
// SmilesDrawer is passed in (its module's default export), so the page and the Node tests
// load it from their own locations.

const kSvgNamespace = "http://www.w3.org/2000/svg";

/**
 * The elements of `smiles`'s atoms in SmilesDrawer's order, read without a layout (about 30
 * times faster than layoutAtoms; the layout keeps the order, as the chemist's trial found on
 * 165,346 benchmark candidates). Throws when SmilesDrawer cannot read the SMILES.
 */
export function readAtoms(SmilesDrawer, smiles) {
  const preprocessor = new SmilesDrawer.SvgDrawer({}).preprocessor;
  preprocessor.initDraw(SmilesDrawer.Parser.parse(smiles), "light", true, []);
  return preprocessor.graph.vertices.map((v) => v.value.element);
}

/**
 * The 2D layout of `smiles`, without drawing: one {element, x, y} per atom, in ARISE's atom
 * order. Throws when SmilesDrawer cannot read the SMILES.
 */
export function layoutAtoms(SmilesDrawer, smiles) {
  const drawer = new SmilesDrawer.SvgDrawer({});
  const preprocessor = drawer.preprocessor;
  preprocessor.initDraw(SmilesDrawer.Parser.parse(smiles), "light", true, []);
  preprocessor.processGraph();
  return preprocessor.graph.vertices.map((v) => ({
    element: v.value.element,
    x: v.position.x,
    y: v.position.y,
  }));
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
