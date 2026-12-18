// A biblioteca interna guarda só o que a nomenclatura ainda não faz sozinha: estruturas que o app não
// nomeia (LIB) e nomes alternativos que o leitor não entende (LIB_ALIASES), apontando para o nome IUPAC
// que o próprio app dá à estrutura.
import test from 'node:test';
import assert from 'node:assert/strict';
import { createNomenclature } from '../src/modules/nomenclature.js';
import { LIB, LIB_ALIASES } from '../src/modules/library.js';
import { parseSMILES } from '../src/modules/smiles.js';

const nomenclature = createNomenclature();
const nameOf = graph => {
  try {
    return graph ? nomenclature.nameMoleculeIUPAC(graph) : null;
  } catch {
    return null;
  }
};
const readBack = name => {
  try {
    return nameOf(nomenclature.parseIUPACName(name));
  } catch {
    return null;
  }
};
const graphFromSmiles = value => {
  const graph = parseSMILES(value, nomenclature.normalizeNonStereogenicTetrahedralMarks);
  graph.atoms.forEach((atom, id) => Object.assign(atom, { id, x: 0, y: 0 }));
  return graph;
};

test('LIB só guarda estruturas que o app ainda não nomeia', () => {
  const named = LIB.filter(([, smiles]) => nameOf(graphFromSmiles(smiles))).map(([names]) => names[0]);
  assert.deepEqual(named, [], 'passe estas entradas para LIB_ALIASES');
});

test('cada sinônimo aponta para o nome que o app dá à estrutura e não é lido pelo leitor', () => {
  for (const [aliases, iupac] of LIB_ALIASES) {
    assert.equal(readBack(iupac), iupac, iupac);
    for (const alias of aliases) assert.notEqual(readBack(alias), iupac, alias + ' já é lido pelo leitor');
  }
});
