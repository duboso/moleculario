/* P-68.4.2: compounds of one chain of three or more chalcogen atoms that is not of one element throughout:
     R-(chalcogen)x-H   a hydride of identical atoms beside R with the suffix of the atoms at the end:
                        metildissulfanol, metildioxidanotiol, metiloxidano-SO-tioperoxol (P-68.4.2.2);
     a[ba]              ditioxano with one or two organyl groups: metil(fenil)ditioxano (P-68.4.2.1).
   Longer hydrides of identical atoms have these suffixes too (feniltrissulfanol, P-68.4.1.1). The organyl
   groups are cited without locants. Other chains, and compounds with a senior class, are not provided. */
import { heavyEdges } from './perception.js';
import { CHALCOGENS, HALOGENS } from '../elements.js';
import { norm } from '../constants.js';
import { hydrogensOf } from '../chemistry.js';
import {
  addNameAtom,
  addNameBond,
  addPrefix,
  completePrefixStereodescriptors,
  validateNamedGraph
} from './graph-builder.js';
import {
  IUPAC_MULTIPLIERS,
  internalSpelling,
  normalizeEnclosingMarks,
  protectStereodescriptors
} from './lexicon.js';
import { functionalName } from './name-composition.js';
import { citePrefixGroups, groupPrefixLocants } from './name-tree.js';
import { seniorSuffixClass } from './principal-group.js';
import { isRingAtom } from './ring-perception.js';
import { describeGroup } from './substituents.js';
import { perceiveCharacteristicGroups } from './characteristic-groups.js';
import { parsePrefixNames } from './prefixes.js';

const HYDRIDES = Object.freeze({ O: 'oxidano', S: 'sulfano', Se: 'selano', Te: 'telano' }),
  MOST_ATOMS = 10,
  // P-21.2.3.1: the hydrides a[ba], by their ends.
  ALTERNATING = Object.freeze({ S: 'ditioxano', Se: 'diselenoxano', Te: 'diteluroxano' }),
  // The suffixes by the elements of the end of the chain, from the parent (Table 6.1, P-63.4.2).
  SUFFIXES = new Map([
    ['O', 'ol'],
    ['S', 'tiol'],
    ['Se', 'selenol'],
    ['Te', 'telurol'],
    ['OO', 'peroxol'],
    ['SS', 'ditioperoxol'],
    ['SeSe', 'diselenoperoxol'],
    ['TeTe', 'diteluroperoxol'],
    ['OS', '-os-tioperoxol'],
    ['SO', '-so-tioperoxol'],
    ['OSe', '-ose-selenoperoxol'],
    ['SeO', '-seo-selenoperoxol']
  ]);
const hydrideName = (element, count) => (count > 1 ? IUPAC_MULTIPLIERS[count] : '') + HYDRIDES[element];
const joined = (hydride, suffix) => (suffix === 'ol' ? hydride.slice(0, -1) : hydride) + suffix;
const isAlternating = ([a, b, c, ...rest]) => !rest.length && a === c && b === 'O' && Boolean(ALTERNATING[a]);
/* The parent of a chain of elements that ends in a hydrogen atom: the hydride, of identical atoms, with the
   suffix that leaves the longest one; null when the chain has other atoms. */
function parentOf(elements) {
  for (const size of [1, 2]) {
    const run = elements.slice(0, -size),
      suffix = SUFFIXES.get(elements.slice(-size).join(''));
    if (suffix && run.length && run.every(el => el === run[0]) && !(size === 1 && run[0] === elements.at(-1)))
      return joined(hydrideName(run[0], run.length), suffix);
  }
  return null;
}
/* The name of such a compound; undefined for another structure. */
export function nameChalcogenChain(view, namer) {
  const { atoms, adj, heavy } = view,
    isLink = atom => CHALCOGENS.includes(atoms[atom].el) && !atoms[atom].q && !isRingAtom(atom, adj, atoms),
    linked = atom => heavyEdges(atom, adj, atoms),
    inside = atom => linked(atom).filter(edge => isLink(edge.i)),
    ends = heavy.filter(atom => isLink(atom) && inside(atom).length === 1);
  for (const start of ends) {
    const chain = [start];
    for (let next = inside(start)[0]?.i; next !== undefined;) {
      chain.push(next);
      next = inside(next).find(edge => !chain.includes(edge.i))?.i;
    }
    const elements = chain.map(atom => atoms[atom].el);
    if (chain.length < 3 || chain.length > MOST_ATOMS || new Set(elements).size < 2) continue;
    if (chain.some(atom => linked(atom).some(edge => edge.o !== 1) || linked(atom).length > 2)) continue;
    const groups = chain.flatMap(atom =>
        linked(atom)
          .filter(edge => !chain.includes(edge.i))
          .map(edge => ({ atom, root: edge.i }))
      ),
      last = chain.at(-1);
    if (!groups.length || groups.some(({ root }) => atoms[root].el !== 'C' || isAcyl(root))) continue;
    const alternating = isAlternating(elements);
    // The chain from the organyl group to the hydrogen atom.
    if (!alternating && (groups.length !== 1 || groups[0].atom !== start || !bearsHydrogen(last))) continue;
    const parent = alternating ? ALTERNATING[elements[0]] : parentOf(elements);
    if (!parent) continue;
    const covered = new Set(chain);
    // Nothing else in the compound may be senior: only the chain and hydrocarbon groups with prefixes.
    if (seniorSuffixClass(view, perceiveCharacteristicGroups(view)) && !onlyOwnGroups(covered)) continue;
    const prefixes = groups.map(({ atom, root }) =>
      describeGroup(root, atom, new Set([atom]), adj, atoms, namer)
    );
    if (!prefixes.every(prefix => prefix?.text)) continue;
    const cited = citePrefixGroups(groupPrefixLocants(prefixes.map(prefix => ({ prefix, loc: 1 }))), true);
    if (cited !== null) return cited + parent;
  }
  return undefined;

  function bearsHydrogen(atom) {
    const sum = adj[atom].reduce((total, edge) => total + edge.o, 0);
    return hydrogensOf(atoms[atom], sum) + adj[atom].filter(edge => atoms[edge.i].el === 'H').length === 1;
  }
  function isAcyl(root) {
    return adj[root].some(edge => edge.o > 1 && atoms[edge.i].el !== 'C');
  }
  function onlyOwnGroups(covered) {
    return heavy.every(
      atom => covered.has(atom) || atoms[atom].el === 'C' || HALOGENS.includes(atoms[atom].el)
    );
  }
}

/* ---------------------------------------------------------------- reading */

/* The elements of each parent name, by its spelling. */
const PARENTS = new Map(Object.entries(ALTERNATING).map(([el, name]) => [name, [el, 'O', el]]));
for (const element of CHALCOGENS)
  for (let count = 1; count < MOST_ATOMS; count++)
    for (const end of SUFFIXES.keys()) {
      const elements = [...Array(count).fill(element), ...end.match(/[A-Z][a-z]?/g)],
        name = elements.length > 2 && parentOf(elements);
      if (name) PARENTS.set(name, elements);
    }
const NAME = new RegExp(`^(.+?)(${[...PARENTS.keys()].sort((a, b) => b.length - a.length).join('|')})$`);
/* Name reader; undefined for another name. */
export function readChalcogenChain(source, parseName) {
  const text = normalizeEnclosingMarks(internalSpelling(norm(protectStereodescriptors(source.trim())))),
    [, groups, parent] = NAME.exec(text) ?? [],
    prefixes = groups && parsePrefixNames(groups, parseName, true),
    elements = PARENTS.get(parent);
  if (!prefixes?.length || prefixes.length > (parent?.endsWith('oxano') ? 2 : 1)) return undefined;
  const graph = { atoms: [], bonds: [] },
    chain = elements.map(el => addNameAtom(graph, el));
  for (let k = 1; k < chain.length; k++) addNameBond(graph, chain[k - 1], chain[k]);
  prefixes.forEach(({ prefix }, k) => addPrefix(graph, k ? chain.at(-1) : chain[0], prefix, parseName));
  const size = [2, 1].find(count => parent.endsWith(SUFFIXES.get(elements.slice(-count).join('')) ?? '-'));
  return functionalName(
    completePrefixStereodescriptors(validateNamedGraph(graph)),
    [],
    size ? { text: SUFFIXES.get(elements.slice(-size).join('')), atoms: chain.slice(-size) } : null
  );
}
