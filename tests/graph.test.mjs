import test from 'node:test';
import assert from 'node:assert/strict';
import {
  buildBondAngleTriplets,
  findRings,
  moleculeGraphSignature,
  moleculeSeed,
  validateGraph
} from '../src/modules/graph.js';

test('the graph signature ignores coordinates and keeps chemical changes', () => {
  const graph = {
    atoms: [
      { id: 1, el: 'C', q: 0, x: 0, y: 0 },
      { id: 2, el: 'O', q: 0, x: 1, y: 0 }
    ],
    bonds: [{ a: 1, b: 2, o: 1 }]
  };
  const moved = structuredClone(graph);
  moved.atoms[0].x = 50;
  moved.atoms[1].y = -10;
  assert.equal(moleculeGraphSignature(moved), moleculeGraphSignature(graph));

  moved.bonds[0].o = 2;
  assert.notEqual(moleculeGraphSignature(moved), moleculeGraphSignature(graph));
});

test('the molecule seed is repeatable and includes coordinates only on request', () => {
  const atoms = [
    { id: 1, el: 'C', x: 0, y: 0 },
    { id: 2, el: 'O', x: 1, y: 0 }
  ];
  const bonds = [{ a: 1, b: 2, o: 1 }];
  assert.equal(moleculeSeed(atoms, bonds), moleculeSeed(atoms, bonds));
  assert.equal(
    moleculeSeed(atoms, bonds),
    moleculeSeed(
      atoms.map(a => ({ ...a, x: a.x + 4 })),
      bonds
    )
  );
  assert.notEqual(
    moleculeSeed(atoms, bonds, true),
    moleculeSeed(
      atoms.map(a => ({ ...a, x: a.x + 4 })),
      bonds,
      true
    )
  );
});

test('ring finding and angle triplets use atom indices', () => {
  assert.equal(
    findRings(3, [
      [0, 1],
      [1, 2],
      [2, 0]
    ])[0].length,
    3
  );
  assert.deepEqual(
    buildBondAngleTriplets(Array(3), [
      { a: 0, b: 1 },
      { a: 1, b: 2 }
    ]),
    [[0, 1, 2]]
  );
});

test('graph validation rejects unsupported elements and invalid bonds', () => {
  assert.throws(() => validateGraph({ atoms: [{ el: 'Xx', x: 0, y: 0 }], bonds: [] }), /Elemento químico/);
  assert.throws(
    () => validateGraph({ atoms: [{ el: 'C', x: 0, y: 0 }], bonds: [{ a: 0, b: 1, o: 1 }] }),
    /Ligação aponta/
  );
});
