import test from 'node:test';
import assert from 'node:assert/strict';
import { implicitH } from '../src/modules/chemistry.js';
import { molecularFormula } from '../src/modules/formula.js';
import { parseSMILES } from '../src/modules/smiles.js';

// The structure as the editor holds it: atoms with ids and implicit hydrogens (_h), bonds by id.
function editorGraph(smiles) {
  const graph = parseSMILES(smiles, () => {});
  const bondSums = graph.atoms.map(() => 0);
  for (const bond of graph.bonds) {
    bondSums[bond.a] += bond.o;
    bondSums[bond.b] += bond.o;
  }
  const atoms = graph.atoms.map((atom, i) => ({
    id: i,
    el: atom.el,
    q: atom.q || 0,
    _h: Number.isInteger(atom.hx) ? atom.hx : implicitH(atom.el, atom.q || 0, bondSums[i])
  }));
  return { atoms, bonds: graph.bonds };
}
const formulaText = smiles => {
  const { atoms, bonds } = editorGraph(smiles);
  return molecularFormula(atoms, bonds)
    .parts.map(([el, n]) => el + (n > 1 ? n : ''))
    .join('');
};

test('organic compounds follow the Hill order', () => {
  assert.equal(formulaText('CCO'), 'C2H6O');
  assert.equal(formulaText('C'), 'CH4');
  assert.equal(formulaText('ClC(Cl)(Cl)Cl'), 'CCl4');
  assert.equal(formulaText('c1ccccc1Br'), 'C6H5Br');
});

test('inorganic compounds are written in the usual order', () => {
  assert.equal(formulaText('O'), 'H2O');
  assert.equal(formulaText('N'), 'NH3');
  assert.equal(formulaText('OS(=O)(=O)O'), 'H2SO4');
  assert.equal(formulaText('[Na+].[Cl-]'), 'NaCl');
  assert.equal(formulaText('[Na+].[OH-]'), 'NaOH');
  assert.equal(formulaText('[NH4+].[Cl-]'), 'NH4Cl');
  assert.equal(formulaText('O=C=O'), 'CO2');
  assert.equal(formulaText('C#N'), 'HCN');
});

test('charge and molar mass', () => {
  const { atoms, bonds } = editorGraph('CC(=O)[O-]');
  const { charge, mass } = molecularFormula(atoms, bonds);
  assert.equal(charge, -1);
  assert.ok(Math.abs(mass - 59.044) < 0.01, String(mass));
});
