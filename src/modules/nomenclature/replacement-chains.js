/* Acyclic parent hydrides named by skeletal replacement (P-15.4.3, P-51.4.1): an unbranched chain
   with at least one carbon atom and four or more heterounits (3,6,9,12-tetraoxatetradecano). Its
   heteroatoms fix its numbering (P-51.4.1.2), so it is described like a ring system with a
   numbering of its own ({size, stem, replacement, elements, bonds, numberings},
   ring-system-hydrides.js), with `acyclic` set, and takes endings, suffixes, prefixes and free
   valences in the same way. Depends on no naming operation. */
import { heavyEdges } from './perception.js';
import { CHALCOGENS } from '../elements.js';
import { baseElement, bondingSymbol } from './bonding-numbers.js';
import { heterounitCount } from './hetero-chains.js';
import { HANTZSCH_ELEMENTS, HANTZSCH_PREFIXES } from './heteromonocycles.js';
import { IUPAC_MAX_STEM_LENGTH, IUPAC_ROOTS, IUPAC_STEMS } from './lexicon.js';

const HETEROUNITS = 4;
/* P-51.4.1.4: the elements that may end a chain. */
const CHAIN_ENDS = ['C', 'P', 'Si', 'B'];
/* P-44.3 (c). */
const CHAIN_SENIORITY = ['O', 'S', 'Se', 'Te', 'N', 'P', 'Si', 'B'];

/* P-51.4.1.1: whether a chain of these elements is named by skeletal replacement. */
export function isReplacementChain(symbols) {
  const elements = symbols.map(baseElement);
  if (!elements.includes('C') || ![elements[0], elements.at(-1)].every(el => CHAIN_ENDS.includes(el)))
    return false;
  let units = 0,
    run = [];
  for (const element of [...elements, 'C'])
    if (element === 'C') {
      units += heterounitCount(run);
      run = [];
    } else run.push(element);
  return units >= HETEROUNITS;
}
/* Whether a heteroatom may be a skeletal atom of such a chain: neutral, with its standard bonding
   number and more than one neighbour unless it may end a chain. Hydrazines, and boron with oxygen or
   nitrogen, make classes of their own (P-68.1, P-68.3) and are not provided. Phosphorus with
   them is a skeletal atom only with `phosphates`: below a senior principal group. */
const BONDING = Object.freeze({ O: 2, S: 2, Se: 2, Te: 2, N: 3, P: 3, B: 3, Si: 4 });
export function isChainHeteroatom(atom, atoms, adj, phosphates = false) {
  const { el, q } = atoms[atom],
    heavy = heavyEdges(atom, adj, atoms),
    bonds = adj[atom].reduce((sum, edge) => sum + edge.o, 0),
    beside = elements => heavy.some(edge => elements.includes(atoms[edge.i].el));
  if (el === 'P' && phosphates && !q && isPhosphateCenter(atom, atoms, adj)) return true;
  if (!BONDING[el] || q || bonds > BONDING[el]) return false;
  if (!CHAIN_ENDS.includes(el) && heavy.length < 2) return false;
  if (el === 'N') return !beside(['N']) && heavy.every(edge => edge.o === 1 || atoms[edge.i].el === 'C');
  if (heavy.some(edge => edge.o !== 1)) return false;
  return !(['P', 'B'].includes(el) && beside(['O', 'N', 'S', 'Se', 'Te']));
}
/* The phosphorus atom of a phosphate, phosphonate or phosphite: single bonds, and one more double bond to a
   chalcogen when it has five (4-hidroxi-4-oxo-3,5-dioxa-4λ⁵-fosfa…). */
function isPhosphateCenter(atom, atoms, adj) {
  const heavy = heavyEdges(atom, adj, atoms),
    double = heavy.filter(edge => edge.o !== 1),
    symbol = bondingSymbol(atom, adj, atoms);
  return (
    (symbol === 'P' && !double.length) ||
    (symbol === 'P^5' &&
      double.length === 1 &&
      double[0].o === 2 &&
      CHALCOGENS.includes(atoms[double[0].i].el))
  );
}
/* The symbol of an atom of a chain, with the bonding number of phosphorus (P-15.4.3.2.5). */
export const chainSymbol = (atom, atoms, adj) =>
  atoms[atom].el === 'P' ? bondingSymbol(atom, adj, atoms) : atoms[atom].el;
/* P-51.4.1.1: the phosphorus atoms of phosphates count as heterounits unless they are of the parent or
   of the principal group. General nomenclature may cite them by prefixes (fosfono-oxi), as the names made
   by `withPhosphatePrefixes` do. */
let phosphatesInChains = true;
export const countsPhosphates = () => phosphatesInChains;
export function withPhosphatePrefixes(makeName) {
  phosphatesInChains = false;
  try {
    return makeName();
  } finally {
    phosphatesInChains = true;
  }
}
/* P-51.4.1.1: the heteroatoms of the principal characteristic groups of a structure, which belong to no
   such chain; kept for its atoms (principal-group.js) so that its substituents respect them too. */
const PRINCIPAL_HETEROATOMS = new WeakMap();
const WITH_PHOSPHATES = new WeakSet();
export function setPrincipalHeteroatoms(atoms, heteroatoms, phosphates = false) {
  PRINCIPAL_HETEROATOMS.set(atoms, heteroatoms);
  if (phosphates) WITH_PHOSPHATES.add(atoms);
  else WITH_PHOSPHATES.delete(atoms);
}
export const principalHeteroatomsOf = atoms => PRINCIPAL_HETEROATOMS.get(atoms);
/* A carbon atom with two double bonds to heteroatoms (isocyanates) belongs to a prefix. */
export const isCumulated = (atom, atoms, adj) =>
  adj[atom].filter(edge => edge.o === 2 && atoms[edge.i].el !== 'C').length > 1;
/* The chains of a structure named by skeletal replacement, among the atoms `admits` accepts (which
   must form a forest): [{path, elements}], as long as they can be made. */
export function replacementChainPaths(atoms, adj, admits) {
  const reserved = PRINCIPAL_HETEROATOMS.get(atoms),
    inChain = atoms.map((atom, i) =>
      atom.el === 'C'
        ? !atom.q && !isCumulated(i, atoms, adj) && admits(i)
        : isChainHeteroatom(i, atoms, adj, WITH_PHOSPHATES.has(atoms)) && !reserved?.has(i) && admits(i)
    ),
    neighbors = i => adj[i].filter(edge => inChain[edge.i]).map(edge => edge.i),
    found = new Map(),
    seen = new Set();
  for (const start of atoms.keys()) {
    if (!inChain[start] || seen.has(start)) continue;
    const tree = [start];
    seen.add(start);
    for (const atom of tree)
      for (const next of neighbors(atom))
        if (!seen.has(next)) {
          seen.add(next);
          tree.push(next);
        }
    if (tree.filter(atom => atoms[atom].el !== 'C').length < HETEROUNITS) continue;
    const leaves = tree.filter(atom => neighbors(atom).length <= 1);
    for (const from of leaves) {
      const previous = new Map([[from, -1]]),
        todo = [from];
      for (const atom of todo)
        for (const next of neighbors(atom))
          if (!previous.has(next)) {
            previous.set(next, atom);
            todo.push(next);
          }
      for (const to of leaves) {
        if (to <= from) continue;
        let path = [];
        for (let atom = to; atom !== -1; atom = previous.get(atom)) path.push(atom);
        // P-51.4.1.4: a heteroatom that cannot end the chain is left to a prefix (oxy, amino).
        const ends = path.flatMap((atom, k) => (CHAIN_ENDS.includes(atoms[atom].el) ? [k] : []));
        path = path.slice(ends[0] ?? 0, (ends.at(-1) ?? -1) + 1);
        if (path.length > IUPAC_MAX_STEM_LENGTH || !isReplacementChain(path.map(i => atoms[i].el))) continue;
        if (path[0] > path.at(-1)) path.reverse();
        found.set(path.join(','), { path, elements: path.map(i => chainSymbol(i, atoms, adj)) });
      }
    }
  }
  return [...found.values()];
}
/* P-44.3, P-44.4.1 (a), (b), P-46.1: the seniority of a chain, lowest first: more heteroatoms, more
   skeletal atoms, more of each heteroatom in order, more multiple bonds, more double bonds. */
export function replacementChainKey({ path, elements }, adj) {
  const orders = path.slice(1).map((atom, k) => adj[atom].find(edge => edge.i === path[k]).o);
  return [
    [-elements.filter(element => element !== 'C').length],
    [-elements.length],
    CHAIN_SENIORITY.map(el => -elements.filter(element => baseElement(element) === el).length),
    [-orders.filter(order => order > 1).length],
    [-orders.filter(order => order === 2).length]
  ];
}
/* The skeleton of a chain of `size` atoms, as readVonBaeyerSkeletons gives one. */
export const chainSkeleton = size => ({
  size,
  stem: IUPAC_STEMS[size],
  bonds: Array.from({ length: size - 1 }, (_, k) => [k, k + 1]),
  acyclic: true
});
/* The chain stems in `text` right after an "a" prefix: [{at, end, size, stem, bonds, acyclic}]. */
const STEM_SIZES = new Map(IUPAC_ROOTS),
  AFTER_REPLACEMENT = new RegExp(
    `(?<=${HANTZSCH_ELEMENTS.map(el => HANTZSCH_PREFIXES[el]).join('|')})(${[...STEM_SIZES.keys()].join('|')})`,
    'g'
  );
export function readChainSkeletons(text) {
  return [...text.matchAll(AFTER_REPLACEMENT)].map(match => ({
    at: match.index,
    end: match.index + match[0].length,
    ...chainSkeleton(STEM_SIZES.get(match[1]))
  }));
}
