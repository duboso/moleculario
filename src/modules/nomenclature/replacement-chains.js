/* Acyclic parent hydrides named by skeletal replacement (P-15.4.3, P-51.4.1): an unbranched chain
   with at least one carbon atom and four or more heterounits (3,6,9,12-tetraoxatetradecano). Its
   heteroatoms fix its numbering (P-51.4.1.2), so it is described like a ring system with a
   numbering of its own ({size, stem, replacement, elements, bonds, numberings},
   ring-system-hydrides.js), with `acyclic` set, and takes endings, suffixes, prefixes and free
   valences in the same way. Depends on no naming operation. */
import { heavyEdges } from './perception.js';
import { CHALCOGENS } from '../elements.js';
import { hydrogensOf } from '../chemistry.js';
import {
  LAMBDA_ELEMENTS,
  STANDARD_BONDING_NUMBERS,
  baseElement,
  bondingSymbol,
  hasHigherBondingNumber,
  lambdaOf,
  lambdaSeniority
} from './bonding-numbers.js';
import { heterounitCount, isDisulfiteCenter } from './hetero-chains.js';
import { HANTZSCH_ELEMENTS, HANTZSCH_PREFIXES } from './heteromonocycles.js';
import { IUPAC_MAX_STEM_LENGTH, IUPAC_ROOTS, IUPAC_STEMS } from './lexicon.js';

const HETEROUNITS = 4;
/* P-51.4.1.4: the elements that may end a chain. */
const CHAIN_ENDS = ['C', 'P', 'As', 'Sb', 'Bi', 'Si', 'Ge', 'Sn', 'Pb', 'B'];
/* P-44.3 (c): the heteroatoms of such chains, in order of seniority. */
const CHAIN_SENIORITY = [...CHALCOGENS, 'N', ...CHAIN_ENDS.slice(1)];

/* P-51.4.1.1: whether a chain of these elements is named by skeletal replacement. */
export function isReplacementChain(symbols) {
  const elements = symbols.map(baseElement);
  if (!elements.includes('C') || ![elements[0], elements.at(-1)].every(el => CHAIN_ENDS.includes(el)))
    return false;
  let units = 0,
    run = [];
  for (const symbol of [...symbols, 'C'])
    if (symbol === 'C') {
      // P-67.2.6: the atoms of a run with the center of a sulfur acid count one by one (tetraoxa-tritia,
      // pentatia).
      units += run.some(isChalcogenCenter) ? run.length : heterounitCount(run.map(baseElement));
      run = [];
    } else run.push(symbol);
  return units >= HETEROUNITS;
}
const isChalcogenCenter = (symbol, k, run) =>
  lambdaOf(symbol) !== null &&
  [symbol, run[k - 1], run[k + 1]].every(other => other && CHALCOGENS.includes(baseElement(other)));
/* Whether a heteroatom may be a skeletal atom of such a chain: neutral, with more than one neighbour
   unless it may end a chain, and with its standard bonding number or, where its element has one, a higher
   one (P-15.4.3.2.5). Hydrazines, and the elements of acids with oxygen or nitrogen, make classes of their
   own (P-67.1, P-68.1, P-68.3) and are not provided. Phosphorus and sulfur with them are skeletal atoms
   only with `acidCenters`: below a senior principal group. */
const ACID_ELEMENTS = ['P', 'As', 'Sb', 'B'];
export function isChainHeteroatom(atom, atoms, adj, acidCenters = false) {
  const { el, q } = atoms[atom],
    heavy = heavyEdges(atom, adj, atoms),
    bonds = adj[atom].reduce((sum, edge) => sum + edge.o, 0),
    beside = elements => heavy.some(edge => elements.includes(atoms[edge.i].el));
  if (!CHAIN_SENIORITY.includes(el) || q) return false;
  if (acidCenters && (isPhosphateCenter(atom, atoms, adj) || isSulfurAcidCenter(atom, atoms, adj)))
    return true;
  const higher = LAMBDA_ELEMENTS.includes(el) && hasHigherBondingNumber(bondingSymbol(atom, adj, atoms));
  if (bonds > STANDARD_BONDING_NUMBERS[el] && !higher) return false;
  if (!CHAIN_ENDS.includes(el) && heavy.length < 2) return false;
  if (el === 'N' && beside(['N'])) return false;
  // A double bond to another heteroatom makes a group of another class (oxo, imino).
  if (heavy.some(edge => edge.o !== 1 && ((el !== 'N' && !higher) || atoms[edge.i].el !== 'C'))) return false;
  return !(ACID_ELEMENTS.includes(el) && beside([...CHALCOGENS, 'N']));
}
/* P-73.4: a heteroatom of such a chain that has gained a hydron or an organyl group, cited by "-io"
   (…-8-tia-…-tetradecan-8-io): a cation with one bond more than its standard number, all single. Those of
   nitrogen are aminium groups (P-73.1.2). */
function isChainCation(atom, atoms, adj) {
  const { el, q } = atoms[atom],
    bonds = adj[atom].reduce((sum, edge) => sum + edge.o, 0);
  return (
    q === 1 &&
    LAMBDA_ELEMENTS.includes(el) &&
    adj[atom].every(edge => edge.o === 1) &&
    heavyEdges(atom, adj, atoms).length > 1 &&
    bonds + hydrogensOf(atoms[atom], bonds) === STANDARD_BONDING_NUMBERS[el] + 1
  );
}
/* The phosphorus atom of a phosphate, phosphonate or phosphite: single bonds, and one more double bond to a
   chalcogen when it has five (4-hidroxi-4-oxo-3,5-dioxa-4λ⁵-fosfa…). */
function isPhosphateCenter(atom, atoms, adj) {
  const { double, symbol } = bondsOfCenter(atom, atoms, adj);
  return (
    (symbol === 'P' && !double.length) ||
    (symbol === 'P^5' &&
      double.length === 1 &&
      double[0].o === 2 &&
      CHALCOGENS.includes(atoms[double[0].i].el))
  );
}
/* The sulfur atom of a sulfite or a sulfate, or of its analogues with other chalcogens: two single bonds to
   chalcogens, the others double, to chalcogens too (3,5,7-trioxo-2,4,6,8-tetraoxa-3λ⁴,5λ⁴,7λ⁴-tritia…, P-67.2.6). */
function isSulfurAcidCenter(atom, atoms, adj) {
  const { single, double, symbol } = bondsOfCenter(atom, atoms, adj);
  return (
    ['S^4', 'S^6'].includes(symbol) &&
    !isDisulfiteCenter(atom, { atoms, adj }) &&
    single.length === 2 &&
    double.length > 0 &&
    double.every(edge => edge.o === 2) &&
    [...single, ...double].every(edge => CHALCOGENS.includes(atoms[edge.i].el))
  );
}
function bondsOfCenter(atom, atoms, adj) {
  const heavy = heavyEdges(atom, adj, atoms);
  return {
    single: heavy.filter(edge => edge.o === 1),
    double: heavy.filter(edge => edge.o !== 1),
    symbol: bondingSymbol(atom, adj, atoms)
  };
}
/* The symbol of an atom of a chain, with its bonding number when it is a higher one (P-15.4.3.2.5). */
export function chainSymbol(atom, atoms, adj) {
  const symbol = bondingSymbol(atom, adj, atoms);
  return hasHigherBondingNumber(symbol) ? symbol : atoms[atom].el;
}
/* P-51.4.1.1, P-67.2.6: the centers of phosphates, sulfates and the like count as heterounits unless they are
   of the parent or of the principal group. General nomenclature may cite them by prefixes (fosfono-oxi), as the names made
   by `withAcidPrefixes` do. */
let acidCentersInChains = true;
export const countsAcidCenters = () => acidCentersInChains;
export function withAcidPrefixes(makeName) {
  acidCentersInChains = false;
  try {
    return makeName();
  } finally {
    acidCentersInChains = true;
  }
}
/* P-51.4.1.1: the heteroatoms of the principal characteristic groups of a structure, which belong to no
   such chain; kept for its atoms (principal-group.js) so that its substituents respect them too. */
const PRINCIPAL_HETEROATOMS = new WeakMap();
const WITH_ACID_CENTERS = new WeakSet();
export function setPrincipalHeteroatoms(atoms, heteroatoms, acidCenters = false) {
  PRINCIPAL_HETEROATOMS.set(atoms, heteroatoms);
  if (acidCenters) WITH_ACID_CENTERS.add(atoms);
  else WITH_ACID_CENTERS.delete(atoms);
}
export const principalHeteroatomsOf = atoms => PRINCIPAL_HETEROATOMS.get(atoms);
/* A carbon atom with two double bonds to heteroatoms (isocyanates) belongs to a prefix. */
export const isCumulated = (atom, atoms, adj) =>
  adj[atom].filter(edge => edge.o === 2 && atoms[edge.i].el !== 'C').length > 1;
/* The chains of a structure named by skeletal replacement, among the atoms `admits` accepts (which
   must form a forest): [{path, elements}], as long as they can be made. `cations` are the charged atoms that the
   suffix "-io" of the parent can express. */
export function replacementChainPaths(atoms, adj, admits, cations = []) {
  const reserved = PRINCIPAL_HETEROATOMS.get(atoms),
    inChain = atoms.map((atom, i) =>
      atom.el === 'C'
        ? !atom.q && !isCumulated(i, atoms, adj) && admits(i)
        : (isChainHeteroatom(i, atoms, adj, WITH_ACID_CENTERS.has(atoms)) ||
            (cations.includes(i) && isChainCation(i, atoms, adj))) &&
          !reserved?.has(i) &&
          admits(i)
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
        if (path[0] > path.at(-1)) path.reverse();
        const elements = path.map(i => chainSymbol(i, atoms, adj));
        if (path.length <= IUPAC_MAX_STEM_LENGTH && isReplacementChain(elements))
          found.set(path.join(','), { path, elements });
      }
    }
  }
  return [...found.values()];
}
/* P-44.3, P-44.4.1 (a), (b), P-46.1: the seniority of a chain, lowest first: more heteroatoms, more
   skeletal atoms, more of each heteroatom in order, more multiple bonds, more double bonds, more atoms with a
   nonstandard bonding number, then with the highest one (P-44.4.1.3.1, P-46.1.5). */
export function replacementChainKey({ path, elements }, adj) {
  const orders = path.slice(1).map((atom, k) => adj[atom].find(edge => edge.i === path[k]).o);
  return [
    [-elements.filter(element => element !== 'C').length],
    [-elements.length],
    CHAIN_SENIORITY.map(el => -elements.filter(element => baseElement(element) === el).length),
    [-orders.filter(order => order > 1).length],
    [-orders.filter(order => order === 2).length],
    ...lambdaSeniority(elements)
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
