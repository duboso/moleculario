import test from 'node:test';
import assert from 'node:assert/strict';
import { layoutMolecule } from './support/geometry-snapshot.mjs';

// Desvio de cada ligação entre átomos pesados em relação à rede 30° + k·60°.
function latticeDeviations(graph, points) {
  return graph.bonds
    .filter(({ a, b }) => graph.atoms[a].el !== 'H' && graph.atoms[b].el !== 'H')
    .map(({ a, b }) => {
      const angle = (Math.atan2(points[b].y - points[a].y, points[b].x - points[a].x) * 180) / Math.PI;
      const offset = (((angle - 30) % 60) + 60) % 60;
      return Math.min(offset, 60 - offset);
    });
}

test('each component of a mixture is aligned to the hexagonal lattice on its own', () => {
  const { graph, points } = layoutMolecule('c1ccccc1.CCO.CC(=O)O');
  for (const deviation of latticeDeviations(graph, points))
    assert.ok(deviation < 1, `desvio de ${deviation}°`);
});

test('straight molecules without bond angles lie horizontal', () => {
  for (const smiles of ['CC', 'C#C', 'O=C=O']) {
    const { points } = layoutMolecule(smiles);
    const ys = points.map(q => q.y);
    assert.ok(Math.max(...ys) - Math.min(...ys) < 1e-6, `${smiles} deve ficar na horizontal`);
  }
});

test('the reference carbonyl points right and its oxygen up', () => {
  // Ácido benzoico: o carbono carbonílico à direita do anel e o C=O para cima.
  const { points } = layoutMolecule('OC(=O)c1ccccc1');
  const [hydroxyl, carbon, oxygen, ipso] = [0, 1, 2, 3].map(i => points[i]);
  assert.ok(carbon.x > ipso.x, 'o carbono carbonílico deve ficar à direita do anel');
  assert.ok(oxygen.y < carbon.y, 'o oxigênio carbonílico deve ficar acima do carbono');
  assert.ok(hydroxyl.y >= oxygen.y);
});
