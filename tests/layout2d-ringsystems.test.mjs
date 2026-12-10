import test from 'node:test';
import assert from 'node:assert/strict';
import { createDrawing } from '../src/modules/layout2d/component.js';
import { analyzeMolecule } from '../src/modules/layout2d/molecule.js';
import { insidePolygon, segmentsCross } from '../src/modules/layout2d/plane.js';
import { findRingSystems } from '../src/modules/layout2d/ringsystems.js';
import { findRings } from '../src/modules/graph.js';
import { layoutMolecule } from './support/geometry-snapshot.mjs';

function ringSystemsOf(smiles) {
  const { graph } = layoutMolecule(smiles);
  const molecule = analyzeMolecule(graph.atoms, graph.bonds);
  return findRingSystems(createDrawing(molecule, molecule.components[0])).systems;
}

function crossings(graph, points) {
  let count = 0;
  graph.bonds.forEach(({ a, b }, i) =>
    graph.bonds.slice(i + 1).forEach(({ a: c, b: d }) => {
      if (new Set([a, b, c, d]).size === 4 && segmentsCross(points[a], points[b], points[c], points[d]))
        count++;
    })
  );
  return count;
}

test('ring systems group fused, spiro and bridged rings, and keep linked rings apart', () => {
  assert.deepEqual(
    ringSystemsOf('c1ccc(cc1)-c1ccccc1').map(s => s.atoms.length),
    [6, 6]
  );
  assert.deepEqual(
    ringSystemsOf('C1CCC2(CC1)CCCC2').map(s => s.atoms.length),
    [10]
  );
  assert.deepEqual(
    ringSystemsOf('c1ccc2ccccc2c1').map(s => s.atoms.length),
    [10]
  );
  assert.deepEqual(
    ringSystemsOf('C1CC2CCC1C2').map(s => s.atoms.length),
    [7]
  );
});

// Átomos fora de anel desenhados dentro de algum anel.
function substituentsInsideRings(graph, points) {
  const rings = findRings(
    graph.atoms.length,
    graph.bonds.map(({ a, b }) => [a, b])
  );
  const ringAtoms = new Set(rings.flat());
  let count = 0;
  for (const ring of rings)
    for (let i = 0; i < graph.atoms.length; i++)
      if (
        !ringAtoms.has(i) &&
        insidePolygon(
          points[i],
          ring.map(k => points[k])
        )
      )
        count++;
  return count;
}

test('bridged systems avoid crossings and substituents inside rings when a drawing allows it', () => {
  // Tropano (biciclo[3.2.1]): sem cruzamento e com a metila do N fora dos anéis.
  // Gaiolas: o cubano como quadrado dentro de quadrado, o prismano como triângulo
  // dentro de triângulo e o adamantano sem cruzamentos.
  for (const smiles of ['CN1C2CCC1CC(C2)O', 'C12C3C4C1C5C2C3C45', 'C12C3C1C1C2C31', 'C1C2CC3CC1CC(C2)C3']) {
    const { graph, points } = layoutMolecule(smiles);
    assert.equal(crossings(graph, points), 0, `${smiles}: cruzamentos`);
    assert.equal(substituentsInsideRings(graph, points), 0, `${smiles}: substituintes dentro de anel`);
  }
});

test('camphor keeps its gem-dimethyl bridge and carbonyl outside the cage, without crossings', () => {
  const { graph, points } = layoutMolecule('CC1(C)C2CCC1(C)C(=O)C2');
  assert.equal(crossings(graph, points), 0);
  const rings = [
    [1, 3, 4, 5, 6],
    [1, 3, 10, 8, 6],
    [3, 4, 5, 6, 8, 10]
  ];
  for (const substituent of [0, 2, 7, 9])
    for (const ring of rings)
      assert.ok(
        !insidePolygon(
          points[substituent],
          ring.map(i => points[i])
        ),
        `o átomo ${substituent} não deve ficar dentro do anel ${ring}`
      );
});

test('the 2D layout is deterministic', () => {
  const smiles = 'COc1ccc2nccc(C(O)C3CC4CCN3CC4C=C)c2c1';
  assert.deepEqual(layoutMolecule(smiles).points, layoutMolecule(smiles).points);
});

test('chains attached to rings follow the zigzag', () => {
  // α-tocoferol: a cadeia lateral inteira em zigue-zague, sem dobrar sobre os anéis.
  const smiles = 'Cc1c(C)c2O[C@](C)(CCC[C@H](C)CCC[C@H](C)CCCC(C)C)CCc2c(C)c1O';
  const { graph, points } = layoutMolecule(smiles);
  const molecule = analyzeMolecule(graph.atoms, graph.bonds);
  const drawing = createDrawing(molecule, molecule.components[0]);
  const side = (b, c, x) =>
    (points[c].x - points[b].x) * (points[x].y - points[b].y) -
    (points[c].y - points[b].y) * (points[x].x - points[b].x);
  const main = drawing.chains.reduce((longest, path) => (path.length > longest.length ? path : longest));
  assert.ok(main.length >= 12, 'a cadeia lateral deve ser uma única cadeia');
  for (let k = 0; k + 3 < main.length; k++) {
    const [a, b, c, d] = main.slice(k, k + 4);
    assert.ok(side(b, c, a) * side(b, c, d) < 0, `átomos ${a} e ${d} devem ficar em lados opostos`);
  }
  assert.equal(crossings(graph, points), 0);
});
