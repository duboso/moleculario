import test from 'node:test';
import assert from 'node:assert/strict';
import { doubleBondMarkAt } from '../src/modules/bond-stereo.js';
import { parseSMILES } from '../src/modules/smiles.js';

const parse = smiles => parseSMILES(smiles, () => {});
const doubleBonds = graph => graph.bonds.filter(bond => bond.o === 2).length;
// Each aromatic atom of a Kekulé structure has at most one double bond.
const isKekule = graph =>
  graph.atoms.every((atom, i) => graph.bonds.filter(b => b.o === 2 && (b.a === i || b.b === i)).length <= 1);

test('atoms, charges, explicit hydrogens and components', () => {
  const salt = parse('OC(=O)[O-].[Na+]');
  assert.deepEqual(
    salt.atoms.map(atom => [atom.el, atom.q]),
    [
      ['O', 0],
      ['C', 0],
      ['O', 0],
      ['O', -1],
      ['Na', 1]
    ]
  );
  assert.equal(salt.bonds.length, 3);
  const ammonium = parse('[NH4+]');
  assert.equal(ammonium.atoms[0].hx, 4);
  assert.equal(ammonium.atoms[0].q, 1);
  assert.equal(parse('[Fe+2]').atoms[0].q, 2);
  assert.equal(
    parse('ClCBr')
      .atoms.map(atom => atom.el)
      .join(','),
    'Cl,C,Br'
  );
});

test('ring closures, including two-digit labels and closures across branches', () => {
  assert.equal(parse('C1CCCCC1').bonds.length, 6);
  assert.equal(parse('C%12CC%12').bonds.length, 3);
  const spiro = parse('C1CC%10CC1.C%10');
  assert.ok(spiro.bonds.some(bond => bond.a === 2 && bond.b === 5));
});

test('aromatic systems are kekulized', () => {
  for (const [smiles, doubles] of [
    ['c1ccccc1', 3],
    ['c1ccncc1', 3],
    ['c1cc[nH]c1', 2],
    ['c1ccoc1', 2],
    ['c1ccc2ccccc2c1', 5],
    ['[O-][n+]1ccccc1', 3]
  ]) {
    const graph = parse(smiles);
    assert.ok(
      graph.bonds.every(bond => bond.o !== 1.5),
      smiles
    );
    assert.equal(doubleBonds(graph), doubles, smiles);
    assert.ok(isKekule(graph), smiles);
  }
  assert.throws(() => parse('c1cccc1'), /Kekulé/);
});

test('stereo marks: double bond directions and tetrahedral centers', () => {
  const butene = parse('C/C=C/C');
  assert.deepEqual(
    butene.bonds.filter(bond => bond.dir).map(bond => [bond.dir, bond.dirFrom]),
    [
      ['/', 0],
      ['/', 2]
    ]
  );
  // The implicit hydrogen of [C@H] takes its place in the neighbour order (null).
  assert.deepEqual(parse('C[C@H](N)O').atoms[1].stereo, { parity: 1, refs: [0, null, 2, 3] });
  assert.equal(parse('N[C@@H](C)C(=O)O').atoms[1].stereo.parity, -1);
  assert.throws(() => parse('C[C@H]C'), /quatro vizinhos/);
});

test('invalid SMILES are rejected with a message', () => {
  for (const [smiles, message] of [
    ['', /vazio/],
    ['C C', /espaços/],
    ['C..C', /Separador/],
    ['((C))', /Ramo inválido/],
    ['C(', /"\("/],
    ['C)', /"\)"/],
    ['C1CC', /sem fechamento/],
    ['C==C', /Operador de ligação/],
    ['Xx', /caractere "X"/],
    ['[2H]C', /Isótopos/],
    ['[CH5]', /valência/],
    ['C11', /si mesmo/],
    ['C12CC12', /repete/]
  ])
    assert.throws(() => parse(smiles), message, JSON.stringify(smiles));
});

test('direction marks give the side of each double bond substituent', () => {
  const sides = smiles => {
    const { bonds } = parse(smiles);
    return [doubleBondMarkAt(bonds, 1, 2, 1).sign, doubleBondMarkAt(bonds, 2, 1, 1).sign];
  };
  const [transLeft, transRight] = sides('F/C=C/F'),
    [cisLeft, cisRight] = sides('F/C=C\\F');
  assert.equal(transLeft, transRight);
  assert.notEqual(cisLeft, cisRight);
  assert.deepEqual(
    sides('F\\C=C\\F'),
    sides('F/C=C/F').map(sign => -sign)
  );
});
