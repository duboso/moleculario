// The bench of the full nomenclature snapshot: the examples of the Blue Book
// (tests/fixtures/nomenclature-bluebook.tsv, scripts/bluebook-examples.mjs), then a fixed set of
// structures built from characteristic groups placed on skeletons of every kind, chosen to cover
// each group on each skeleton and each pair of groups rather than every combination. Structures
// that are the same molecule written differently are kept once (moleculeKey). Being fixed, it
// measures progress (how many structures are named) as well as changes.
import { readFileSync } from 'node:fs';
import { parseSMILES } from '../../src/modules/smiles.js';

/* Characteristic groups and substituents, with the label the summary gives them, written as a
   branch attached through its first atom;
   `tail` is a counterion appended to the whole SMILES. Ring closures use %9x so as not to clash
   with those of the skeletons. */
const GROUPS = [
  // Classes expressed as suffixes, in the order of P-41.
  { label: 'ácido carboxílico', smiles: 'C(=O)O' },
  { label: 'peroxiácido', smiles: 'C(=O)OO' },
  { label: 'ácido sulfônico', smiles: 'S(=O)(=O)O' },
  { label: 'ácido sulfínico', smiles: 'S(=O)O' },
  { label: 'ácido fosfônico', smiles: 'P(=O)(O)O' },
  { label: 'anidrido', smiles: 'C(=O)OC(=O)C' },
  { label: 'éster metílico', smiles: 'C(=O)OC' },
  { label: 'éster etílico', smiles: 'C(=O)OCC' },
  { label: 'haleto de acila', smiles: 'C(=O)Cl' },
  { label: 'amida', smiles: 'C(=O)N' },
  { label: 'amida N-substituída', smiles: 'C(=O)NC' },
  { label: 'sulfonamida', smiles: 'S(=O)(=O)N' },
  { label: 'sulfinamida', smiles: 'S(=O)N' },
  { label: 'hidrazida', smiles: 'C(=O)NN' },
  { label: 'imida', smiles: 'C(=O)NC(=O)C' },
  { label: 'nitrila', smiles: 'C#N' },
  { label: 'aldeído', smiles: 'C=O' },
  { label: 'cetona', smiles: 'C(=O)C' },
  { label: 'álcool', smiles: 'O' },
  { label: 'tiol', smiles: 'S' },
  { label: 'hidroperóxido', smiles: 'OO' },
  { label: 'amina primária', smiles: 'N' },
  { label: 'amina secundária', smiles: 'NC' },
  { label: 'amina terciária', smiles: 'N(C)C' },
  { label: 'imina', smiles: 'C=N' },
  // Ions and salts.
  { label: 'carboxilato (sal)', smiles: 'C(=O)[O-]', tail: '.[Na+]' },
  { label: 'amônio (sal)', smiles: '[NH3+]', tail: '.[Cl-]' },
  { label: 'alcóxido (sal)', smiles: '[O-]', tail: '.[K+]' },
  // Expressed only as prefixes.
  { label: 'éter', smiles: 'OC' },
  { label: 'aciloxi', smiles: 'OC(=O)C' },
  { label: 'acilamino', smiles: 'NC(=O)C' },
  { label: 'sulfeto', smiles: 'SC' },
  { label: 'flúor', smiles: 'F' },
  { label: 'cloro', smiles: 'Cl' },
  { label: 'bromo', smiles: 'Br' },
  { label: 'iodo', smiles: 'I' },
  { label: 'nitro', smiles: '[N+](=O)[O-]' },
  { label: 'nitroso', smiles: 'N=O' },
  { label: 'azido', smiles: 'N=[N+]=[N-]' },
  { label: 'isocianato', smiles: 'N=C=O' },
  { label: 'metil', smiles: 'C' },
  { label: 'vinil', smiles: 'C=C' },
  { label: 'etinil', smiles: 'C#C' },
  { label: 'trifluorometil', smiles: 'C(F)(F)F' },
  { label: 'ciclopropil', smiles: 'C%91CC%91' },
  { label: 'fenil', smiles: 'c%91ccccc%91' },
  { label: 'piridil', smiles: 'c%91ccncc%91' }
];

/* Skeletons with one place for a group ({1}), by family: chains (branched, unsaturated, E/Z, R/S),
   monocycles, heteromonocycles, fused systems, von Baeyer and spiro systems, ring assemblies,
   bridged fused systems, and the families of the stages still open (auditoria): spiro systems with
   a polycyclic component, stereoisomers, other heteroatoms and ions (smiles.js reads no radicals). Text after the
   skeleton (a counterion) stays at the end. */
const ONE_SITE = {
  cadeia: [
    'C({1})',
    'CC({1})',
    'CCCC({1})',
    'CC(C)C({1})',
    'CC({1})C',
    'CCC({1})CC',
    'CC(C)(C)C({1})',
    'CCCCCCCCCC({1})',
    'C=CC({1})',
    'C#CC({1})',
    'C=C({1})C',
    'C/C=C/C({1})',
    'C/C=C\\C({1})',
    'C=CC=CC({1})',
    'C[C@H]({1})CC',
    'C[C@@H]({1})CC',
    'COCCOCCOCC({1})',
    'CCC(CC)C(C)C({1})',
    'CC(C)CC(C)(C)C({1})',
    'C=C=CC({1})',
    'C#CC#CC({1})',
    'C=CC(=C)C({1})',
    'CCCCCCCCCCCCCCCCC({1})'
  ],
  monociclo: [
    'C1CC1({1})',
    'C1CCC1({1})',
    'C1CCCC1({1})',
    'C1CCCCC1({1})',
    'C1CCCCCC1({1})',
    'C1CCCCCCCCCCC1({1})',
    'C1CC=CCC1({1})',
    'C1=CC=CC1({1})',
    'C1=CCC=CC1({1})',
    'C1=CC=CC=CC({1})=C1',
    'c1ccccc1({1})'
  ],
  heteromonociclo: [
    'n1ccccc1({1})',
    'c1ncccc1({1})',
    'c1cnccc1({1})',
    'o1cccc1({1})',
    'c1occc1({1})',
    's1cccc1({1})',
    '[nH]1cccc1({1})',
    'n1({1})cccc1',
    'n1cc[nH]c1({1})',
    's1ccnc1({1})',
    'n1cccnc1({1})',
    'N1({1})CCCCC1',
    'C1CNCCC1({1})',
    'N1({1})CCOCC1',
    'O1CCCC1({1})',
    'O1CCOC1({1})',
    'C1CN1({1})',
    'C1COC1({1})',
    'C1CCSCC1({1})',
    'N1({1})CCCCCC1',
    'N1CCN({1})CC1',
    'C1COCC({1})O1',
    'O1C=CC=CC1({1})',
    'n1ccncc1({1})',
    'n1ncccc1({1})',
    'n1cncnc1({1})',
    'o1ccnc1({1})',
    'o1nccc1({1})',
    'c1({1})nn[nH]c1',
    'c1({1})nnn[nH]1',
    '[nH]1nccc1({1})',
    's1cncc1({1})',
    'C1COCCOC1({1})',
    'C1CSC(=O)N1({1})'
  ],
  fundido: [
    'c1ccc2ccccc2c1({1})',
    'c1({1})ccc2ccccc2c1',
    'c1ccc2c(c1)c({1})c[nH]2',
    'c1ccc2c(c1)ccn2({1})',
    'c1ccc2nc({1})ccc2c1',
    'c1ccc2c(c1)c({1})ccn2',
    'c1ccc2oc({1})cc2c1',
    'c1ccc2c(c1)c({1})cs2',
    'C1({1})C=Cc2ccccc21',
    'c1ccc2cc3ccccc3c({1})c2c1',
    'c1ccc2c(c1)cc({1})c1ccccc12',
    'c1nc({1})c2[nH]cnc2n1',
    'C1CCc2ccccc2C1({1})',
    'c1ccc2c(c1)c1ccccc1n2({1})',
    'c1ccc2ccc3cccc4ccc1c2c34({1})',
    'c1ccc2c(c1)ccc1ccccc12({1})',
    'c1ccc2cc({1})cc2cc1',
    'c1({1})ccc2cccc2cc1',
    'c1ccc2nc({1})cnc2c1',
    'c1ccc2ncnc({1})c2c1',
    'c1ccc2[nH]c({1})nc2c1',
    'c1ccc2sc({1})nc2c1',
    'c1ccc2nc3ccccc3c({1})c2c1',
    'c1ccc2c(c1)oc1ccc({1})cc12',
    'C1=Cc2ccccc2OC1({1})',
    'C1Cc2ccccc2N1({1})',
    'C1CNc2ccccc2C1({1})',
    'c1cnc2nc({1})cnc2n1',
    'c1ccc2c(c1)Sc1ccccc1N2({1})',
    'C1c2ccccc2-c2ccc({1})cc12',
    'c1ccc2c(c1)c1ccccc1c1ccc({1})cc21',
    'c1ccn2ccc({1})c2c1',
    'C1({1})=Cc2cccc3cccc1c23'
  ],
  'espiro policíclico': [
    'C1CCC2(CC1)C=Cc1ccc({1})cc21',
    'C1CCC2(CC1)C({1})=Cc1ccccc21',
    'C1CC({1})CC2(C1)CCc1ccccc21',
    'C1CNCCC12c1ccccc1Oc1ccc({1})cc21',
    'C1=Cc2ccccc2C11C=Cc2cc({1})ccc21',
    'O1CCOC12CCc1ccc({1})cc12',
    'C1CN({1})CC12c1ccccc1NC2=O',
    'C1CCC2(C1)c1ccccc1-c1ccc({1})cc21'
  ],
  'von Baeyer e espiro': [
    'C1CC2CC1CC2({1})',
    'C12({1})CC3CC(CC(C3)C1)C2',
    'C1CC2CCC1CC2({1})',
    'C1CCC2(C1)CCCCC2({1})',
    'C1CC2CC1C2({1})',
    'C1CC2CCC1C2({1})',
    'C1CC2CCCC(C1)C2({1})',
    'C1CC2CC1C1CC({1})CC21',
    'C1CC2CCC1N2({1})',
    'CN1C2CCC1CC({1})C2',
    'C1CN2CCC1C({1})C2',
    'O1C2CCC1CC2({1})',
    'C1CC2(C1)CCC({1})CC2',
    'C1CCC2(CC1)OCC({1})O2',
    'C1CC2(CCN1({1}))CC2',
    'C1CCC2(CC1)CCC1(CC2)CCC({1})CC1',
    'C1CC2(CC1)CC1(C2)CCC({1})C1'
  ],
  'conjunto de anéis': [
    'c1ccc(cc1)-c1ccc({1})cc1',
    'c1ccnc(c1)-c1ccc({1})cn1',
    'c1ccc(cc1)-c1ccccc1({1})',
    'c1ccc(cc1)-c1ccc(cc1)-c1ccc({1})cc1',
    'C1CCC(CC1)C1CCC({1})CC1',
    'c1ccc2ccccc2c1-c1c({1})ccc2ccccc12',
    'c1ccncc1-c1cccnc1({1})',
    'c1cc[nH]c1-c1ccc({1})[nH]1'
  ],
  'fundido com ponte': [
    'C1CC2c3ccccc3C1c1ccc({1})cc12',
    'C1=CC2c3ccccc3C1c1ccc({1})cc12',
    'C1C2CCC1c1ccc({1})cc12',
    'C1CC2CCC1c1cc({1})ccc12',
    'O1C2C=CC1c1ccc({1})cc12',
    'C1C2c3ccccc3C1c1ccc({1})cc12'
  ],
  estereoisômero: [
    'C[C@@H]1CCC[C@H]1({1})',
    'C[C@H]1CCC[C@H]1({1})',
    'C[C@H]1CC[C@H]({1})CC1',
    'C[C@H]1CC[C@@H]({1})CC1',
    'C/C=C/C=C\\C({1})',
    'O[C@@H](C)[C@H](C)C({1})',
    'C/C=C/[C@H](C)C({1})',
    'F[C@](Cl)(Br)C({1})',
    'C/C(Cl)=C(/F)C({1})'
  ],
  'outros heteroátomos': [
    'C[Si](C)(C)C({1})',
    '[SiH3]CC({1})',
    'C1CC[SiH2]CC1({1})',
    'CP(C)CC({1})',
    'c1ccc(cc1)P(c1ccccc1)c1ccc({1})cc1',
    'OB(O)c1ccc({1})cc1',
    'C[Se]CC({1})',
    'c1cc[se]c1({1})',
    'C[Si](C)(C)OC({1})',
    'COP(=O)(OC)C({1})',
    'CS(=O)(=O)CC({1})',
    'B1(C({1}))OCCO1'
  ],
  íons: [
    'C[N+](C)(C)CC({1}).[Cl-]',
    'C[n+]1ccc({1})cc1.[I-]',
    '[O-][n+]1ccc({1})cc1',
    'C[S+](C)CC({1}).[Br-]',
    'c1ccc(cc1)[P+](c1ccccc1)(c1ccccc1)CC({1}).[Br-]',
    '[O-][N+](C)(C)CC({1})',
    'C[N+]1(C)CCC({1})CC1.[I-]',
    'C[C+](C)C({1})',
    'C[C-](C)C({1})'
  ]
};
/* Skeletons with two places ({1}, {2}): positions on chains, rings and fused systems. */
const TWO_SITE = [
  'C({1})CCC({2})',
  'C({1})C({2})CC',
  'CC({1})CC({2})C',
  'C({1})/C=C/C({2})',
  'C({1})[C@H](C)C({2})',
  'c1cccc({2})c1({1})',
  'c1ccc({2})cc1({1})',
  'c1cc({2})ccc1({1})',
  'C1CC({2})CCC1({1})',
  'n1cc({2})ccc1({1})',
  'o1c({2})ccc1({1})',
  'N1({1})CCC({2})CC1',
  'c1ccc2c(c1)c({2})ccc2({1})',
  'c1ccc2c(c1)c({2})cn2({1})',
  'C1C[C@H]({2})[C@@H]({1})C1',
  'C1C[C@H]({2})CC[C@@H]1({1})',
  'C({1})/C=C\\C({2})',
  'n1c({2})cccc1({1})',
  'c1nc({2})sc1({1})',
  'N1({1})CCN({2})CC1',
  'c1ccc2cc({2})ccc2c1({1})',
  'c1cc2ccc({2})cc2nc1({1})',
  'c1ccc2[nH]c({2})c({1})c2c1',
  'C1CC2CC1CC2({1})C({2})',
  'C1CCC2(CC1)CCC({2})C2({1})',
  'C1CCC2(CC1)C({1})=Cc1cc({2})ccc21',
  'c1cc(ccc1({1}))-c1ccc({2})cc1',
  'C1CC2c3ccc({2})cc3C1c1ccc({1})cc12',
  'C(C({1}))CCC({2})C'
];
/* Skeletons with three places. */
const THREE_SITE = [
  'c1c({3})cc({2})cc1({1})',
  'C({1})C({2})C({3})',
  'c1cc({3})c({2})cc1({1})',
  'C1C({3})CC({2})CC1({1})',
  'n1c({3})cc({2})cc1({1})',
  'c1cc2cc({3})ccc2c({2})c1({1})',
  'C({1})/C({2})=C/C({3})'
];
/* Groups between two identical units (multiplicative names, P-15.3). */
const LINKS = ['O', 'S', 'C', 'N', 'C(=O)', 'OCCO', 'CC'];

// Chains joined by a group, as in the first full corpus.
const ENDS = ['O', 'N', 'Cl', 'C', 'OC', 'NC', 'N(C)C', 'SC', 'C(=O)O', 'C(=O)OC', 'OC(=O)C', 'C(=O)N'];
const MORE_ENDS = ['C#N', 'C=O', 'c1ccccc1', 'C1CCCCC1', 'C(C)=O'];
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

/* A deterministic pseudo-random sequence (mulberry32). */
function random(seed) {
  return () => {
    seed = (seed + 0x6d2b79f5) | 0;
    let t = Math.imul(seed ^ (seed >>> 15), 1 | seed);
    t = (t + Math.imul(t ^ (t >>> 7), 61 | t)) ^ t;
    return ((t ^ (t >>> 14)) >>> 0) / 4294967296;
  };
}
const fill = (skeleton, groups) =>
  skeleton.replace(/\{(\d)\}/g, (_, k) => groups[k - 1].smiles) +
  groups.map(group => group.tail ?? '').join('');

/* A 53-bit hash of a string (cyrb53), short enough for the labels below. */
function hash(text) {
  let h1 = 0xdeadbeef,
    h2 = 0x41c6ce57;
  for (let k = 0; k < text.length; k++) {
    const c = text.charCodeAt(k);
    h1 = Math.imul(h1 ^ c, 2654435761);
    h2 = Math.imul(h2 ^ c, 1597334677);
  }
  h1 = Math.imul(h1 ^ (h1 >>> 16), 2246822507) ^ Math.imul(h2 ^ (h2 >>> 13), 3266489909);
  h2 = Math.imul(h2 ^ (h2 >>> 16), 2246822507) ^ Math.imul(h1 ^ (h1 >>> 13), 3266489909);
  return (4294967296 * (2097151 & h2) + (h1 >>> 0)).toString(36);
}
/* A key equal for the same molecule however it is written: the labels of the atoms (element,
   charge, aromaticity, hydrogens) refined by those of their neighbours, as in the Morgan
   algorithm, until they tell apart no more atoms. Different molecules may share a key only in
   rare cases (regular graphs), which costs a structure, not a check. Structures with stereo marks
   keep their own SMILES, as the labels do not see configurations. Null when the SMILES cannot be
   read. */
export function moleculeKey(smiles, normalize) {
  let graph;
  try {
    graph = parseSMILES(smiles, normalize);
  } catch {
    return null;
  }
  if (/[@/\\]/.test(smiles)) return smiles;
  const { atoms, bonds } = graph,
    neighbors = atoms.map(() => []);
  for (const bond of bonds) {
    const order = atoms[bond.a].arom && atoms[bond.b].arom ? 'a' : bond.o;
    neighbors[bond.a].push([bond.b, order]);
    neighbors[bond.b].push([bond.a, order]);
  }
  let labels = atoms.map(atom => hash(`${atom.el}${atom.q}${atom.arom ? 'a' : ''}${atom.hx ?? ''}`)),
    classes = new Set(labels).size;
  for (let round = 0; round < atoms.length; round++) {
    labels = labels.map((label, k) =>
      hash(
        label +
          '(' +
          neighbors[k]
            .map(([other, order]) => order + labels[other])
            .sort()
            .join(',') +
          ')'
      )
    );
    const count = new Set(labels).size;
    if (count === classes && round) break;
    classes = count;
  }
  return hash(labels.sort().join(' ')) + ':' + atoms.length;
}

// Size of the bench: fixed, so that counts from one version to another compare.
export const BENCH_SIZE = 20000;

/* The examples of the Blue Book with their structures: [{smiles, section, name, pin}]. */
export function bluebookExamples() {
  const text = readFileSync(new URL('../fixtures/nomenclature-bluebook.tsv', import.meta.url), 'utf8');
  return text
    .split('\n')
    .filter(line => line && !line.startsWith('#'))
    .map(line => {
      const [smiles, section, name, pin] = line.split('\t');
      return { smiles, section, name, pin: pin === '1' };
    });
}
/* The part of the Blue Book a section belongs to: the chapter (P-2) and the subchapter (P-24). */
function bluebookPlace(section) {
  const number = /^P-(\d+)/.exec(section)[1],
    chapter = number.length === 3 ? number.slice(0, 2) : number[0];
  return { family: `Blue Book P-${chapter}`, subchapter: `P-${number}` };
}

/* The bench: BENCH_SIZE structures, none the same molecule as another, as [{smiles, family, group,
   section}] (the family of the skeleton or the Blue Book chapter, the label of the first group, and
   for a Blue Book example its subchapter and name). It depends on nothing but this file and the
   Blue Book fixture: a change in them changes the bench, and the counts recorded before no longer
   compare. The examples come first; the generated structures fill the rest, in the order below, and
   the last stage (random pairs and triples of groups) runs until the bench is full. */
export function benchStructures(normalize) {
  const keys = new Set(),
    out = [];
  const add = (smiles, family, group, extra = {}) => {
    if (out.length >= BENCH_SIZE) return false;
    const key = moleculeKey(smiles, normalize);
    if (key === null || keys.has(key)) return false;
    keys.add(key);
    out.push({ smiles, family, group: group.label, ...extra });
    return true;
  };
  for (const { smiles, section, name } of bluebookExamples()) {
    const { family, subchapter } = bluebookPlace(section);
    add(smiles, family, { label: null }, { section: subchapter, name });
  }
  const next = random(20261214);
  // Each group on each skeleton with one place.
  for (const [family, skeletons] of Object.entries(ONE_SITE))
    for (const skeleton of skeletons) for (const group of GROUPS) add(fill(skeleton, [group]), family, group);
  // Each ordered pair of groups on skeletons with two places, in turn.
  let turn = 0;
  for (const first of GROUPS)
    for (const second of GROUPS)
      for (let k = 0; k < 2; k++)
        add(fill(TWO_SITE[turn++ % TWO_SITE.length], [first, second]), 'dois grupos', first);
  // Identical units joined by a group (multiplicative names), each with the group para or at the
  // end of the chain.
  for (const group of GROUPS)
    for (const link of LINKS) {
      const tail = (group.tail ?? '').repeat(2);
      add(`c1cc(${group.smiles})ccc1${link}c1ccc(${group.smiles})cc1${tail}`, 'unidades idênticas', group);
      add(`C(${group.smiles})C${link}CC(${group.smiles})${tail}`, 'unidades idênticas', group);
    }
  // Three groups at random on skeletons with three places.
  for (let k = 0; k < 1500; k++) {
    const picked = [0, 1, 2].map(() => GROUPS[Math.floor(next() * GROUPS.length)]);
    add(fill(THREE_SITE[k % THREE_SITE.length], picked), 'três grupos', picked[0]);
  }
  // Chains joined by a group: each (end, group, end) triple, once, with chains in turn.
  const ends = [...ENDS, ...MORE_ENDS];
  turn = 0;
  for (const a of ends)
    for (const bridge of BRIDGES)
      for (const e of ends) {
        const c1 = CHAINS[turn % 3],
          c2 = CHAINS[Math.floor(turn / 3) % 3];
        turn++;
        add(LEFT[a] + c1 + bridge + c2 + e, 'cadeias unidas', { label: 'cadeias unidas' });
      }
  // Until the bench is full: random pairs and triples of groups on skeletons with two and three
  // places (a bounded number of draws, should repeats be many).
  for (let k = 0; out.length < BENCH_SIZE && k < 200000; k++) {
    const three = next() < 0.3,
      skeletons = three ? THREE_SITE : TWO_SITE,
      skeleton = skeletons[Math.floor(next() * skeletons.length)],
      picked = [0, 1, 2].map(() => GROUPS[Math.floor(next() * GROUPS.length)]);
    add(fill(skeleton, picked), three ? 'três grupos' : 'dois grupos', picked[0]);
  }
  return out;
}
