// Snapshot of the nomenclature module's behaviour: the name generated for each structure of a
// corpus, and the name obtained by reading each name back. Used as a change detector while the
// module is reorganized: an intended change of behaviour is recorded by updating the snapshot.
import { readFileSync } from 'node:fs';
import { createNomenclature } from '../../src/modules/nomenclature.js';
import { parseSMILES } from '../../src/modules/smiles.js';

const root = new URL('../../', import.meta.url);
const nomenclature = createNomenclature();

const ENDS = [
  'O',
  'N',
  'Cl',
  'C',
  'OC',
  'NC',
  'N(C)C',
  'SC',
  'C(=O)O',
  'C(=O)OC',
  'OC(=O)C',
  'C(=O)N',
  'C#N',
  'C=O',
  'c1ccccc1',
  'C1CCCCC1',
  'C(C)=O'
];
// The same groups written to attach through their last atom, for the left end of a SMILES string.
const LEFT = {
  O: 'O',
  N: 'N',
  Cl: 'Cl',
  C: 'C',
  OC: 'CO',
  NC: 'CN',
  'N(C)C': 'CN(C)',
  SC: 'CS',
  'C(=O)O': 'OC(=O)',
  'C(=O)OC': 'COC(=O)',
  'OC(=O)C': 'CC(=O)O',
  'C(=O)N': 'NC(=O)',
  'C#N': 'N#C',
  'C=O': 'O=C',
  c1ccccc1: 'c1ccccc1',
  C1CCCCC1: 'C1CCCCC1',
  'C(C)=O': 'CC(=O)'
};
const BRIDGES = ['O', 'S', 'N', 'N(C)', 'C(=O)', 'OC(=O)', 'C(=O)O', 'C(=O)N', 'NC(=O)'];
const CHAINS = ['C', 'CC', 'C(C)'];
const SHORT_CHAINS = ['CC', 'CCC', 'C(C)C', 'C=CC', 'C#CC', 'CC(C)(C)C'];

function libraryEntries() {
  const source = readFileSync(new URL('src/app.js', root), 'utf8');
  const grab = (start, end) => {
    const at = source.indexOf(start);
    return source.slice(at, source.indexOf(end, at)) + end;
  };
  return new Function(
    grab('const LIB=[', '\n];') +
      grab('const IUPAC_NAMES=Object.freeze({', '\n});') +
      ';return{LIB,IUPAC_NAMES};'
  )();
}

/* The corpus: { smiles: Set, names: Set }. `full` adds the two-chain combinations (~25 000). */
export function snapshotCorpus({ full = false } = {}) {
  const smiles = new Set(),
    names = new Set();
  for (const a of ENDS)
    for (const chain of SHORT_CHAINS) for (const e of ENDS) smiles.add(LEFT[a] + chain + e);
  if (full)
    for (const a of ENDS)
      for (const c1 of CHAINS)
        for (const b of BRIDGES)
          for (const c2 of CHAINS) for (const e of ENDS) smiles.add(LEFT[a] + c1 + b + c2 + e);
  const { LIB, IUPAC_NAMES } = libraryEntries();
  for (const [labels, structure] of LIB) {
    smiles.add(structure);
    for (const label of labels) names.add(label);
  }
  for (const name of Object.values(IUPAC_NAMES)) names.add(name);
  const tests = readFileSync(new URL('tests/nomenclature.test.mjs', root), 'utf8');
  for (const match of tests.matchAll(/'([^'\n]{1,120})'/g)) {
    smiles.add(match[1]);
    names.add(match[1]);
  }
  const extra = readFileSync(new URL('tests/fixtures/nomenclature-extra-structures.txt', root), 'utf8');
  for (const line of extra.split('\n').map(item => item.trim()))
    if (line && !line.startsWith('#')) {
      smiles.add(line);
      names.add(line);
    }
  return { smiles, names };
}

function attempt(action) {
  try {
    return action();
  } catch (error) {
    return 'ERR ' + error.message;
  }
}

function graphFromSmiles(value) {
  const graph = parseSMILES(value, nomenclature.normalizeNonStereogenicTetrahedralMarks);
  graph.atoms.forEach((atom, id) => Object.assign(atom, { id, x: 0, y: 0 }));
  return graph;
}

/* Current behaviour on the corpus: { smiles: {structure: name}, names: {name: name read back} }. */
export function takeSnapshot(corpus) {
  const snapshot = { smiles: {}, names: {} };
  const names = new Set(corpus.names);
  for (const value of corpus.smiles) {
    let graph;
    try {
      graph = graphFromSmiles(value);
    } catch {
      continue; // not a SMILES string
    }
    const name = attempt(() => nomenclature.nameMoleculeIUPAC(graph));
    snapshot.smiles[value] = name;
    if (name && !name.startsWith('ERR ')) names.add(name);
  }
  for (const name of names)
    snapshot.names[name] = attempt(() => {
      const graph = nomenclature.parseIUPACName(name);
      return graph ? nomenclature.nameMoleculeIUPAC(graph) : null;
    });
  return snapshot;
}

/* Entries whose value differs between two snapshots (entries missing from either are ignored). */
export function compareSnapshots(expected, actual) {
  const differences = [];
  for (const section of ['smiles', 'names'])
    for (const [key, value] of Object.entries(actual[section]))
      if (key in expected[section] && expected[section][key] !== value)
        differences.push({ section, key, expected: expected[section][key], actual: value });
  return differences;
}
