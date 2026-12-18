// Snapshot of the nomenclature module's behaviour: the name generated for each structure of a
// corpus, and the name obtained by reading each name back. Used as a change detector while the
// module is reorganized: an intended change of behaviour is recorded by updating the snapshot.
import { readFileSync } from 'node:fs';
import { createNomenclature } from '../../src/modules/nomenclature.js';
import { LIB, LIB_ALIASES, NAME_TO_IUPAC } from '../../src/modules/library.js';
import { parseSMILES } from '../../src/modules/smiles.js';
import { benchStructures, bluebookExamples } from './nomenclature-corpus.mjs';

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
const SHORT_CHAINS = ['CC', 'CCC', 'C(C)C', 'C=CC', 'C#CC', 'CC(C)(C)C'];

/* The corpus: {smiles: Set, names: Set, bench: Map (smiles → {family, group, section})}. `full`
   adds the bench of nomenclature-corpus.mjs (the Blue Book examples, and groups on skeletons of
   every kind, fixed), whose counts are summarized, and the names of the Blue Book examples, read
   back. */
export function snapshotCorpus({ full = false } = {}) {
  const smiles = new Set(),
    names = new Set();
  for (const a of ENDS)
    for (const chain of SHORT_CHAINS) for (const e of ENDS) smiles.add(LEFT[a] + chain + e);
  for (const [labels, structure] of LIB) {
    smiles.add(structure);
    for (const label of labels) names.add(label);
  }
  for (const [labels] of LIB_ALIASES) for (const label of labels) names.add(label);
  for (const name of Object.values(NAME_TO_IUPAC)) names.add(name);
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
  const bench = new Map();
  if (full) {
    for (const { smiles: value, family, group, section } of benchStructures(
      nomenclature.normalizeNonStereogenicTetrahedralMarks
    )) {
      bench.set(value, { family, group, section });
      smiles.add(value);
    }
    for (const { name } of bluebookExamples()) names.add(name);
  }
  return { smiles, names, bench };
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

/* Current behaviour on the corpus: {smiles: {structure: name}, names: {name: name read back},
   summary (summarize)}. */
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
  if (corpus.bench?.size) snapshot.summary = summarize(snapshot, corpus.bench);
  return snapshot;
}

const isName = value => Boolean(value) && !value.startsWith('ERR ');
/* The counts of the bench: {total, named, families, groups, sections}, the last three as {label:
   [total, named]} (sections: the subchapters of the Blue Book examples). A name is given only when
   reading it back gives the same structure (naming.js), so `named` counts names checked both
   ways. */
export function summarize(snapshot, bench) {
  const summary = { total: 0, named: 0, families: {}, groups: {}, sections: {} };
  for (const [value, { family, group, section }] of bench) {
    if (!(value in snapshot.smiles)) continue;
    const named = Number(isName(snapshot.smiles[value]));
    summary.total++;
    summary.named += named;
    for (const [table, label] of [
      [summary.families, family],
      [summary.groups, group],
      [summary.sections, section]
    ]) {
      if (!label) continue;
      const counts = (table[label] ??= [0, 0]);
      counts[0]++;
      counts[1] += named;
    }
  }
  return summary;
}
/* The kind of a difference in the name of a structure: 'ganhou nome', 'perdeu nome' or 'mudou'. */
export function differenceKind({ expected, actual }) {
  return isName(expected) === isName(actual) ? 'mudou' : isName(actual) ? 'ganhou nome' : 'perdeu nome';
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
