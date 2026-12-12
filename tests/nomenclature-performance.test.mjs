import test from 'node:test';
import assert from 'node:assert/strict';
import { createNomenclature } from '../src/modules/nomenclature.js';
import { parseSMILES } from '../src/modules/smiles.js';

// The name is computed in the browser while the structure is drawn, so its cost must grow
// polynomially with the structure. These structures took from 1 s to 18 s when the cost grew
// exponentially (with the chain length, the branching or the nesting of acyl groups); the budget is
// generous so that slow machines pass, but far below those times.
const BUDGET_MS = 2000;
const nomenclature = createNomenclature();

const CASES = [
  ['icosano', 'C'.repeat(20), 'icosano'],
  ['alcano muito ramificado', 'CC(C)CC(C)CC(C)CC(C)CC(C)CC(C)C', '2,4,6,8,10,12-hexametiltridecano'],
  ['tri-terc-butilmetano', 'CC(C)(C)C(C(C)(C)C)C(C)(C)C', '2,2,4,4-tetrametil-3-(2-metilpropan-2-il)pentano'],
  ['decaglicina', 'NCC(=O)'.repeat(10) + 'O', null],
  [
    'éster ramificado longo',
    'CC(C)(C)C(C(C)(C)C)C(C(C)(C)C)C(C(C)(C)C)CCCCC(=O)OCC(O)CO',
    '9,9-dimetil-6,7,8-tris(2-metilpropan-2-il)decanoato de 2,3-di-hidroxipropila'
  ],
  // The read-back check built the CIP digraphs of every C=O bond (14 s).
  [
    'diácido simétrico com C=O',
    'OC(=O)c1ccc(cc1)N1CCN(CC1)c1ccc(cc1)C(=O)O',
    'ácido 4,4′-(piperazina-1,4-di-il)dibenzoico'
  ]
];

for (const [label, smiles, expected] of CASES)
  test(`naming stays fast: ${label}`, () => {
    const graph = parseSMILES(smiles, nomenclature.normalizeNonStereogenicTetrahedralMarks);
    const start = performance.now(),
      name = nomenclature.nameMoleculeIUPAC(graph),
      elapsed = performance.now() - start;
    assert.equal(name, expected);
    assert.ok(elapsed < BUDGET_MS, `${label}: ${Math.round(elapsed)} ms`);
  });
