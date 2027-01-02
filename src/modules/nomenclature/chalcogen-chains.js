/* P-68.4.2.2: the compounds R-(chalcogen)x-H with three or more chalcogen atoms: the hydride of the last identical
   atoms with the suffix of the atoms at the end, and what is beyond it as a prefix: metildissulfanol, metildioxidanotiol,
   metiloxidano-SO-tioperoxol, metoxissulfanodisselenoperoxol, [(metilsulfanil)oxi]sulfanol, feniltrissulfanol (P-68.4.1.1).
   Compounds with a senior class are not provided. */
import { heavyEdges } from './perception.js';
import { CHALCOGENS, HALOGENS } from '../elements.js';
import { norm } from '../constants.js';
import {
  addNameAtom,
  addNameBond,
  addPrefix,
  completePrefixStereodescriptors,
  validateNamedGraph
} from './graph-builder.js';
import { IUPAC_MULTIPLIERS, internalSpelling, normalizeEnclosingMarks } from './lexicon.js';
import { protectStereodescriptors } from './stereodescriptors.js';
import { heteroChainOf } from './hetero-chains.js';
import { functionalName } from './name-composition.js';
import { chalcogenOfPrefix, citePrefixGroups, groupPrefixLocants } from './name-tree.js';
import { seniorSuffixClass } from './principal-group.js';
import { isRingAtom } from './ring-perception.js';
import { describeGroup } from './substituents.js';
import { perceiveCharacteristicGroups } from './characteristic-groups.js';
import { parsePrefixNames } from './prefixes.js';

const HYDRIDES = Object.freeze({ O: 'oxidano', S: 'sulfano', Se: 'selano', Te: 'telano' }),
  MOST_ATOMS = 10,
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
/* The ways of naming a chain of elements that ends in a hydrogen atom: [{parent, rest}], the hydride of identical atoms with a
   suffix, and the number of atoms before it. Identical atoms bonded to each other are not parted. P-68.4.2.2: the
   parent takes the whole chain when it can; else the senior suffix is chosen, that of one atom. */
function parentsOf(elements) {
  const found = [];
  // P-68.4.2.1: metilditioxano, not metilsulfano-OS-tioperoxol.
  if (heteroChainOf(elements)) return found;
  for (const size of [1, 2]) {
    const suffix = SUFFIXES.get(elements.slice(-size).join('')),
      body = elements.slice(0, -size),
      element = body.at(-1);
    if (!suffix || !element || element === elements.at(-size)) continue;
    const rest = body.findLastIndex(el => el !== element) + 1;
    found.push({ parent: joined(hydrideName(element, body.length - rest), suffix), rest });
  }
  return found.sort((a, b) => (a.rest ? 1 : 0) - (b.rest ? 1 : 0));
}
/* The name of such a compound; undefined for another structure. */
export function nameChalcogenChain(view, namer) {
  const { atoms, adj, heavy } = view,
    isLink = atom => CHALCOGENS.includes(atoms[atom].el) && !atoms[atom].q && !isRingAtom(atom, adj, atoms),
    linked = atom => heavyEdges(atom, adj, atoms);
  for (const end of heavy) {
    if (!isLink(end) || linked(end).length !== 1) continue;
    const chain = [end];
    let beyond = linked(end)[0];
    while (beyond && beyond.o === 1 && isLink(beyond.i) && linked(beyond.i).length === 2) {
      chain.unshift(beyond.i);
      beyond = linked(beyond.i).find(edge => edge.i !== chain[1]);
    }
    if (chain.length < 3 || chain.length > MOST_ATOMS || beyond.o !== 1 || isLink(beyond.i)) continue;
    const isAcyl = adj[beyond.i].some(edge => edge.o > 1 && atoms[edge.i].el !== 'C');
    if (atoms[beyond.i].el !== 'C' || isAcyl) continue;
    // Nothing else in the compound may be senior: only the chain and hydrocarbon groups with prefixes.
    if (seniorSuffixClass(view, perceiveCharacteristicGroups(view)) && !onlyOwnGroups(new Set(chain)))
      continue;
    for (const { parent, rest } of parentsOf(chain.map(atom => atoms[atom].el))) {
      // The group on the first atom of the parent, with the chalcogen atoms before it.
      const from = chain[rest],
        root = rest ? chain[rest - 1] : beyond.i,
        prefix = describeGroup(root, from, new Set(chain.slice(rest)), adj, atoms, namer),
        cited = prefix?.text && citePrefixGroups(groupPrefixLocants([{ prefix, loc: 1 }]), true);
      if (cited) return cited + parent;
    }
  }
  return undefined;

  function onlyOwnGroups(covered) {
    return heavy.every(
      atom => covered.has(atom) || atoms[atom].el === 'C' || HALOGENS.includes(atoms[atom].el)
    );
  }
}

/* ---------------------------------------------------------------- reading */

/* The elements of each parent name, by its spelling. */
const PARENTS = new Map();
for (const element of CHALCOGENS)
  for (let count = 1; count < MOST_ATOMS; count++)
    for (const end of SUFFIXES.keys()) {
      const elements = [...Array(count).fill(element), ...end.match(/[A-Z][a-z]?/g)];
      for (const { parent, rest } of parentsOf(elements)) if (!rest) PARENTS.set(parent, elements);
    }
const NAME = new RegExp(`^(.+?)(${[...PARENTS.keys()].sort((a, b) => b.length - a.length).join('|')})$`);
/* Name reader; undefined for another name. */
export function readChalcogenChain(source, parseName) {
  const text = normalizeEnclosingMarks(internalSpelling(norm(protectStereodescriptors(source.trim())))),
    [, groups, parent] = NAME.exec(text) ?? [],
    prefixes = groups && parsePrefixNames(groups, parseName, true),
    elements = PARENTS.get(parent);
  if (prefixes?.length !== 1) return undefined;
  // Two atoms only, and a group of other elements on them, have names of their own (metanoperoxol).
  const [{ prefix }] = prefixes;
  if (elements.length < 3 && !chalcogenOfPrefix(prefix)) return undefined;
  const graph = { atoms: [], bonds: [] },
    chain = elements.map(el => addNameAtom(graph, el));
  for (let k = 1; k < chain.length; k++) addNameBond(graph, chain[k - 1], chain[k]);
  addPrefix(graph, chain[0], prefix, parseName);
  const size = [2, 1].find(count => parent.endsWith(SUFFIXES.get(elements.slice(-count).join('')) ?? '-'));
  return functionalName(completePrefixStereodescriptors(validateNamedGraph(graph)), [], {
    text: SUFFIXES.get(elements.slice(-size).join('')),
    atoms: chain.slice(-size)
  });
}
