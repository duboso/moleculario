import test from 'node:test';
import assert from 'node:assert/strict';
import { ChargeModel, implicitH } from '../src/modules/chemistry.js';
import { MAX_BONDS, MAX_LAYOUT_ATOMS, MAX_SEARCH_CHARS, norm } from '../src/modules/constants.js';
import { findRings, validateGraph } from '../src/modules/graph.js';
import { createNomenclature } from '../src/modules/nomenclature.js';
import { parseSMILES } from '../src/modules/smiles.js';

let nomenclature;
const MoleculeIO = {
  validateGraph,
  parseSMILES: value => parseSMILES(value, nomenclature.normalizeNonStereogenicTetrahedralMarks)
};
nomenclature = createNomenclature({ ChargeModel, MoleculeIO });

function namingGraphFromSmiles(smiles) {
  const graph = MoleculeIO.parseSMILES(smiles);
  graph.atoms.forEach((atom, id) => {
    atom.id = id;
    atom.x = 0;
    atom.y = 0;
  });
  return graph;
}

function primaryAmine(carbonCount, attachmentLocant = 1) {
  const atoms = Array.from({ length: carbonCount }, (_, i) => ({ id: 10 + i, el: 'C', q: 0 }));
  atoms.push({ id: 90, el: 'N', q: 0 });
  const bonds = Array.from({ length: carbonCount - 1 }, (_, i) => ({ a: 10 + i, b: 11 + i, o: 1 }));
  bonds.push({ a: 90, b: 10 + attachmentLocant - 1, o: 1 });
  return { atoms, bonds };
}

test('primary amines keep the carbon count and suffix locant', () => {
  assert.equal(nomenclature.nameSimplePrimaryAmine(primaryAmine(3)), 'propan-1-amina');
  assert.equal(nomenclature.nameSimplePrimaryAmine(primaryAmine(4)), 'butan-1-amina');
  assert.equal(nomenclature.nameSimplePrimaryAmine(primaryAmine(4, 2)), 'butan-2-amina');
});

test('the amine canonicalizer repairs the former amino-prefix form', () => {
  assert.equal(nomenclature.canonicalizePrincipalAmineName('1-aminobutano'), 'butan-1-amina');
  assert.equal(nomenclature.canonicalizePrincipalAmineName('2-aminobutano'), 'butan-2-amina');
});

test('the simple primary-amine rule declines branched carbon skeletons', () => {
  const graph = primaryAmine(4);
  graph.bonds[1] = { a: 11, b: 13, o: 1 };
  graph.bonds.push({ a: 10, b: 12, o: 1 });
  assert.equal(nomenclature.nameSimplePrimaryAmine(graph), null);
});

test('the full naming module parses and names a simple amine graph', () => {
  const graph = nomenclature.parseIUPACName('butan-1-amina');
  assert.ok(graph);
  assert.equal(nomenclature.nameMoleculeIUPAC(graph), 'butan-1-amina');
});

test('branched N-alkyl groups prioritize the attachment locant and round-trip', () => {
  const expected = 'N,3-dimetil-N-(3-metilbutil)pentan-1-amina';
  const first = namingGraphFromSmiles('C(C)C(C)CCN(C)CCC(C)C');
  const equivalent = namingGraphFromSmiles('N(C)(CCC(C)C)CCC(C)CC');
  assert.equal(nomenclature.nameMoleculeIUPAC(first), expected);
  assert.equal(nomenclature.nameMoleculeIUPAC(equivalent), expected);
});

test('identical branched N-substituents use bis and round-trip', () => {
  const expected = '3-metil-N,N-bis(3-metilbutil)pentan-1-amina';
  const graph = namingGraphFromSmiles('C(C)C(C)CCN(CCC(C)C)CCC(C)C');
  assert.equal(nomenclature.nameMoleculeIUPAC(graph), expected);
  const reconstructed = nomenclature.parseIUPACName(expected);
  assert.ok(reconstructed);
  assert.equal(reconstructed.atoms.filter(atom => atom.el === 'C').length, 16);
  reconstructed.atoms.forEach((atom, id) => { atom.id = id; });
  assert.equal(nomenclature.nameMoleculeIUPAC(reconstructed), expected);
});

test('the SMILES parser and naming module share chemistry helpers', () => {
  const graph = MoleculeIO.parseSMILES('CCCN');
  assert.equal(graph.atoms.filter(atom => atom.el === 'C').length, 3);
  assert.equal(implicitH('C', 0, 1), 3);
  assert.equal(MAX_LAYOUT_ATOMS, 300);
  assert.equal(MAX_BONDS, 999);
  assert.equal(MAX_SEARCH_CHARS, 2000);
  assert.equal(norm('Amina'), 'amina');
  assert.deepEqual(findRings(2, [[0, 1]]), []);
});
