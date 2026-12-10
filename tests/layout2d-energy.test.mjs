import test from 'node:test';
import assert from 'node:assert/strict';
import { createSeededRandom } from '../src/modules/graph.js';
import { createDrawing } from '../src/modules/layout2d/component.js';
import { continuousEnergy, continuousTerms, evaluateEnergy } from '../src/modules/layout2d/energy.js';
import { analyzeMolecule } from '../src/modules/layout2d/molecule.js';
import { ENERGY } from '../src/modules/layout2d/parameters.js';
import { layoutMolecule } from './support/geometry-snapshot.mjs';

// Desenho de uma molécula com as posições do layout, em comprimentos de ligação,
// opcionalmente perturbadas para ativar todos os termos.
function drawingOf(smiles, jitter = 0) {
  const { graph, points } = layoutMolecule(smiles);
  const drawing = createDrawing(analyzeMolecule(graph.atoms, graph.bonds), [...graph.atoms.keys()]);
  const random = createSeededRandom(7);
  points.forEach((q, i) => {
    drawing.p[i] = { x: q.x / 40 + (random() - 0.5) * jitter, y: q.y / 40 + (random() - 0.5) * jitter };
  });
  return drawing;
}

test('layout forces are the exact negative gradient of the continuous energy', () => {
  const molecules = [
    'CN1C2CCC1CC(C2)O', // ponte, átomos fora de anel com dois e três vizinhos
    'CCC(C)(C)CC(=O)O', // carbono quaternário da cadeia principal
    'CC1(C)S[C@@H]2[C@H](NC(=O)Cc3ccccc3)C(=O)N2[C@H]1C(=O)O', // anéis fundidos e contatos
    'C1CCCCCCCCCCC1C' // macrociclo
  ];
  for (const smiles of molecules) {
    const drawing = drawingOf(smiles, 0.4);
    const { p, n } = drawing;
    const terms = continuousTerms(drawing.energy, new Set(drawing.component), p);
    const forces = { fx: new Float64Array(n), fy: new Float64Array(n), k: new Float64Array(n) };
    continuousEnergy(terms, p, forces);
    const h = 1e-6;
    for (const i of drawing.component)
      for (const axis of ['x', 'y']) {
        const original = p[i];
        p[i] = { ...original, [axis]: original[axis] + h };
        const up = continuousEnergy(terms, p);
        p[i] = { ...original, [axis]: original[axis] - h };
        const down = continuousEnergy(terms, p);
        p[i] = original;
        const numeric = -(up - down) / (2 * h),
          analytic = axis === 'x' ? forces.fx[i] : forces.fy[i];
        assert.ok(
          Math.abs(numeric - analytic) < 1e-5 * Math.max(1, Math.abs(numeric)),
          `${smiles}, átomo ${i}, ${axis}: ${analytic} ≠ ${numeric}`
        );
      }
  }
});

test('the energy ranks defects by severity: overlapping atoms above a crossing, a crossing above a bent bond', () => {
  // Dois átomos coincidentes custam mais que um cruzamento.
  const overlap = ENERGY.contact.overlap * ENERGY.contact.overlapDistance ** 2;
  assert.ok(overlap > ENERGY.crossing, `sobreposição ${overlap} ≤ cruzamento ${ENERGY.crossing}`);
  // Um substituinte encostado a 60° de outra ligação (dois setores desviados de 60°)
  // custa menos que um cruzamento, mesmo num carbono insaturado.
  const bent = 2 * (2 * ENERGY.sector.unsaturatedCarbonWeight * (1 - Math.cos(Math.PI / 3)));
  assert.ok(bent < ENERGY.crossing, `ângulo torto ${bent} ≥ cruzamento ${ENERGY.crossing}`);
});

test('evaluating only the freshly placed atoms gives the same energy difference as a full evaluation', () => {
  const drawing = drawingOf('CC(C)(C)c1ccc(cc1)C(=O)OCC', 0.2);
  const { p } = drawing;
  const total = evaluateEnergy(drawing.energy, p);
  for (const removed of [[0], [5, 6], [12, 13, 14]]) {
    const saved = removed.map(i => p[i]);
    removed.forEach(i => (p[i] = null));
    const without = evaluateEnergy(drawing.energy, p);
    removed.forEach((i, k) => (p[i] = saved[k]));
    const local = evaluateEnergy(drawing.energy, p, new Set(removed));
    assert.ok(Math.abs(total - without - local) < 1e-9, `átomos ${removed}: ${total - without} ≠ ${local}`);
  }
});
