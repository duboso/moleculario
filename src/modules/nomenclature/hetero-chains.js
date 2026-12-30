import { heavyEdges } from './perception.js';
import { CHALCOGENS } from '../elements.js';
import {
  LAMBDA_PATTERN,
  baseElement,
  bondingNumberOf,
  bondingSymbol,
  lambdaLocants,
  lambdaMark,
  lambdaOf,
  markedElement
} from './bonding-numbers.js';
import { IUPAC_MULTIPLIERS } from './lexicon.js';
import { compareNumberingKeys } from './locants.js';
/* Acyclic parent hydrides made of heteroatoms only (P-21.2), numbered from one end:
     - hydrazine and diazene (P-68.3.1.2.1, P-68.3.1.3.1): hydrazine is the preselected name of
       H2N–NH2 (not diazane), HN=NH is diazene; their atoms are 1 and 2, not N and N′;
     - homogeneous chains of the elements of groups 14 to 16 (P-21.2.2): dissilano, trifosfano,
       trissulfano, 1λ⁶,2λ⁶-dissulfano;
     - chains of silicon and its group alternating with a chalcogen (P-21.2.3.1, a(ba)n):
       dissiloxano, trissilatiano. Also of boron (diboroxano). With nitrogen the amine name is used
       (N-sililsilanamina), and phosphorus on oxygen belongs to an acid, so neither is here.
   Each is {name, elements, bond (between its first atoms), room (the bonds each atom has left for
   substituents), base, vowel, doubles (the locants of its double bonds)}. Depends on no naming operation. */
const nitrogenChainOf = (base, vowel, elements, doubles) =>
  Object.freeze({
    name: base + vowel,
    elements,
    bond: doubles.includes(1) ? 2 : 1,
    room: elements.map((element, k) => {
      const inner = [k, k + 1]
        .filter(loc => loc >= 1 && loc < elements.length)
        .reduce((sum, loc) => sum + (doubles.includes(loc) ? 2 : 1), 0);
      return (element === 'C' ? 4 : 3) - inner;
    }),
    base,
    vowel,
    doubles: Object.freeze(doubles)
  });
const NITROGEN_CHAINS = Object.freeze({
  hidrazina: nitrogenChainOf('hidrazin', 'a', ['N', 'N'], []),
  diazeno: nitrogenChainOf('diazen', 'o', ['N', 'N'], [1]),
  // P-68.3.1.4.1, P-68.3.1.4.2: 1-metiltriazano, 1,3-difeniltriaz-1-eno.
  triazano: nitrogenChainOf('triazan', 'o', ['N', 'N', 'N'], []),
  'triaz-1-eno': nitrogenChainOf('triaz-1-en', 'o', ['N', 'N', 'N'], [1]),
  tetraazano: nitrogenChainOf('tetraazan', 'o', ['N', 'N', 'N', 'N'], []),
  'tetraaz-1-eno': nitrogenChainOf('tetraaz-1-en', 'o', ['N', 'N', 'N', 'N'], [1]),
  'tetraaz-2-eno': nitrogenChainOf('tetraaz-2-en', 'o', ['N', 'N', 'N', 'N'], [2]),
  // P-68.3.1.3.5: HN=N-CH=N-NH2, numbered from the diazene end.
  formazano: nitrogenChainOf('formazan', 'o', ['N', 'N', 'C', 'N', 'N'], [1, 3])
});
/* The chains that only a group has, numbered from its free valence (P-68.3.1.4.1: triaz-2-en-1-il). */
const NITROGEN_GROUP_CHAINS = Object.freeze({
  'triaz-2-eno': nitrogenChainOf('triaz-2-en', 'o', ['N', 'N', 'N'], [2]),
  'tetraaz-3-eno': nitrogenChainOf('tetraaz-3-en', 'o', ['N', 'N', 'N', 'N'], [3])
});
/* The elements of homogeneous chains, by the least number of atoms with the standard bonding number:
   P-68.4.1.1: three chalcogen atoms or more (dimetiltrissulfano); two make a peroxide, a disulfide or
   a prefix, unless one of them has a nonstandard bonding number (P-68.4.3.2: disulfones). */
const HOMOGENEOUS = Object.freeze({
  Si: ['silan', 2],
  Ge: ['german', 2],
  Sn: ['estanan', 2],
  Pb: ['plumban', 2],
  P: ['fosfan', 2],
  As: ['arsan', 2],
  Sb: ['estiban', 2],
  Bi: ['bismutan', 2],
  O: ['oxidan', 3],
  S: ['sulfan', 3],
  Se: ['selan', 3],
  Te: ['telan', 3]
});
/* The atoms at the ends of alternating chains, with their "a" prefix, and the atoms between them. */
const ALTERNATING_ENDS = Object.freeze({ Si: 'sil', Ge: 'germ', Sn: 'estan', Pb: 'plumb', B: 'bor' });
const ALTERNATING_LINKS = Object.freeze({ O: 'oxan', S: 'atian', Se: 'aselenan', Te: 'ateluran' });
const STEMS = new Map([
  ...Object.entries(HOMOGENEOUS).map(([element, [stem]]) => [stem, { end: element, link: null }]),
  ...Object.entries(ALTERNATING_ENDS).flatMap(([end, prefix]) =>
    Object.entries(ALTERNATING_LINKS).map(([link, stem]) => [prefix + stem, { end, link }])
  )
]);
const COUNTS = new Map(Object.entries(IUPAC_MULTIPLIERS).map(([count, word]) => [word, +count]));
const LAMBDA_LOCANTS = `(?:((?:\\d+${LAMBDA_PATTERN},)*\\d+${LAMBDA_PATTERN})-)?`,
  CHAIN_BASE = `${LAMBDA_LOCANTS}(${longestFirst(COUNTS.keys())})(${longestFirst(STEMS.keys())})`;
const CHAIN_NAME = new RegExp(CHAIN_BASE + 'o$'),
  CHAIN_BASES = new RegExp(CHAIN_BASE, 'g');
function longestFirst(words) {
  return [...words].sort((a, b) => b.length - a.length).join('|');
}

/* The chain whose atoms are `symbols` (elements, with a bonding number when it is not the standard one,
   P-14.1.3), joined by single bonds, or null. */
export function heteroChainOf(symbols) {
  const elements = symbols.map(baseElement),
    [end, link] = elements,
    count = elements.filter(element => element === end).length,
    multiplier = IUPAC_MULTIPLIERS[count],
    marks = symbols.flatMap((symbol, k) => (lambdaOf(symbol) === null ? [] : [k + 1 + lambdaMark(symbol)]));
  if (!multiplier) return null;
  let stem = null;
  if (count === elements.length) {
    const [homogeneous, least] = HOMOGENEOUS[end] ?? [];
    if (homogeneous && count >= (marks.length ? 2 : least)) stem = homogeneous;
  } else if (
    ALTERNATING_ENDS[end] &&
    ALTERNATING_LINKS[link] &&
    elements.length === 2 * count - 1 &&
    elements.every((element, k) => element === (k % 2 ? link : end))
  )
    stem = ALTERNATING_ENDS[end] + ALTERNATING_LINKS[link];
  if (!stem) return null;
  const base = (marks.length ? marks.join(',') + '-' : '') + multiplier + stem,
    last = elements.length - 1;
  return Object.freeze({
    name: base + 'o',
    elements: symbols,
    bond: 1,
    room: symbols.map((symbol, k) => bondingNumberOf(symbol) - (k ? 1 : 0) - (k < last ? 1 : 0)),
    base,
    vowel: 'o',
    doubles: Object.freeze([])
  });
}
const sameChain = (chain, orders) =>
  chain.elements.length === orders.length + 1 &&
  orders.every((order, k) => order === (chain.doubles.includes(k + 1) ? 2 : 1));
/* The chain of nitrogen atoms with bonds of these orders, from its first atom to its last, or null; with
   `group`, also those that only a group has. */
export const nitrogenChain = (orders, { group = false } = {}) =>
  [...Object.values(NITROGEN_CHAINS), ...(group ? Object.values(NITROGEN_GROUP_CHAINS) : [])].find(
    chain => !chain.elements.includes('C') && sameChain(chain, orders)
  ) ?? null;
/* The chain with this name (internal spelling), or null. */
export function heteroChainNamed(name) {
  if (Object.hasOwn(NITROGEN_CHAINS, name)) return NITROGEN_CHAINS[name];
  if (Object.hasOwn(NITROGEN_GROUP_CHAINS, name)) return NITROGEN_GROUP_CHAINS[name];
  const match = CHAIN_NAME.exec(name);
  if (!match || match.index !== 0) return null;
  const count = COUNTS.get(match[2]),
    { end, link } = STEMS.get(match[3]),
    symbols = link
      ? Array.from({ length: 2 * count - 1 }, (_, k) => (k % 2 ? link : end))
      : Array(count).fill(end);
  for (const mark of match[1]?.split(',') ?? []) {
    const at = parseInt(mark, 10) - 1;
    if (!symbols[at]) return null;
    symbols[at] = markedElement(symbols[at], mark.replace(/^\d+/, ''));
  }
  return heteroChainOf(symbols);
}
/* The chains whose name, without its final vowel, is somewhere in `text`. */
export function heteroChainsIn(text) {
  return [...text.matchAll(CHAIN_BASES)].map(match => heteroChainNamed(match[0] + 'o')).filter(Boolean);
}
/* The chains whose name ends `text`. */
export function heteroChainsEnding(text) {
  const match = CHAIN_NAME.exec(text);
  return [
    ...[...Object.values(NITROGEN_CHAINS), ...Object.values(NITROGEN_GROUP_CHAINS)].filter(chain =>
      text.endsWith(chain.name)
    ),
    ...(match ? [heteroChainNamed(match[0])].filter(Boolean) : [])
  ];
}
/* The paths of a structure that are such chains, among the atoms that `free` admits:
   [{chain, path}], each path once. `symbolOf` gives the symbol of an atom, or null when it cannot be in
   one; an atom of oxygen, sulfur, selenium or tellurium in a chain of its own is one only where its
   groups are not expressed otherwise (parent-hydride.js). P-31.1.4.2.4: the higher bonding numbers have the
   lowest locants. */
export function heteroChainPaths(
  atoms,
  adj,
  free = () => true,
  symbolOf = i => chainAtomSymbol(i, adj, atoms)
) {
  const found = [],
    symbols = new Map(),
    symbol = i => symbols.get(i) ?? symbols.set(i, symbolOf(i) ?? '').get(i),
    extend = path => {
      const chain = path.length > 1 && path[0] < path.at(-1) && heteroChainOf(path.map(symbol));
      if (chain) {
        const reversed = path.slice().reverse(),
          order = compareNumberingKeys(lambdaLocants(path.map(symbol)), lambdaLocants(reversed.map(symbol)));
        found.push(
          order > 0 ? { chain: heteroChainOf(reversed.map(symbol)), path: reversed } : { chain, path }
        );
      }
      for (const edge of adj[path.at(-1)]) {
        if (path.includes(edge.i) || edge.o !== 1 || ['H', 'C'].includes(atoms[edge.i].el)) continue;
        if (!free(edge.i) || !symbol(edge.i)) continue;
        const next = [...path, edge.i],
          elements = next.map(i => atoms[i].el);
        // Every beginning of a chain is one, or one with links still to be closed.
        if (isChainBeginning(elements)) extend(next);
      }
    };
  atoms.forEach((atom, i) => {
    if ((HOMOGENEOUS[atom.el] || ALTERNATING_ENDS[atom.el]) && free(i) && symbol(i)) extend([i]);
  });
  return found;
}
/* The symbol of a neutral atom without double bonds to other heteroatoms, whose groups would be those of
   an acid, a sulfoxide or a heterone; else null. */
export function chainAtomSymbol(atom, adj, atoms) {
  if (atoms[atom].q || lambdaOf(atoms[atom].el) !== null) return null;
  return adj[atom].some(edge => edge.o > 1 && atoms[edge.i].el !== 'C')
    ? null
    : bondingSymbol(atom, adj, atoms);
}
function isChainBeginning([end, link, ...rest]) {
  if (link === end) return rest.every(element => element === end);
  return (
    Boolean(ALTERNATING_ENDS[end] && ALTERNATING_LINKS[link]) &&
    rest.every((element, k) => element === (k % 2 ? link : end))
  );
}
/* P-44.3: the longer chain first, then the one with more of the senior atoms. */
const CHAIN_ATOMS = ['O', 'S', 'Se', 'Te', 'P', 'As', 'Sb', 'Bi', 'Si', 'Ge', 'Sn', 'Pb', 'B'];
/* P-44.4.1.3: then more atoms with nonstandard bonding numbers, higher ones, at the lowest locants. */
export const heteroChainKey = symbols => [
  [-symbols.length],
  CHAIN_ATOMS.map(el => -symbols.filter(symbol => baseElement(symbol) === el).length),
  [-symbols.filter(symbol => lambdaOf(symbol) !== null).length],
  lambdaLocants(symbols).map(locants => -locants.length),
  ...lambdaLocants(symbols)
];
export const NITROGEN_CHAIN_LIST = Object.freeze(Object.values(NITROGEN_CHAINS));
/* The positions of a chain that can bear substituents, when they are two equivalent ones: those of
   hydrazine, dissilano and dissiloxano; else null. A chain with a locant in its name (tetraaz-2-eno) cites
   those of its prefixes too. */
export function chainEndPair(chain) {
  if (/\d/.test(chain.base) && chain.doubles.length) return null;
  const free = chain.room.flatMap((room, k) => (room ? [k] : []));
  return free.length === 2 && chain.room[free[0]] === chain.room[free[1]] ? free : null;
}

/* P-51.4.1.1: the heterounits of a run of bonded heteroatoms: a set of atoms with a name of its
   own counts as one, -S-S-, -SiH2-O-SiH2- and -S-O-S-, but -O-SiH2-O- is three (its ends are not
   the junior element, P-21.2.3.1). */
const CITATION_ORDER = [...['O', 'S', 'Se', 'Te', 'N', 'P', 'As', 'Sb', 'Bi', 'Si', 'Ge', 'Sn', 'Pb', 'B']];
export function heterounitCount(elements) {
  let units = 0;
  for (let k = 0; k < elements.length; units++) {
    const [a, b] = [elements[k], elements[k + 1]];
    let end = k + 1;
    if (a === b) while (elements[end] === a) end++;
    else if (CITATION_ORDER.indexOf(a) > CITATION_ORDER.indexOf(b) && b)
      while (elements[end] === b && elements[end + 1] === a) end += 2;
    k = end;
  }
  return units;
}
/* Whether a carbon or sulfur atom is the center of an acyl group. */
export const isAcylAtom = (center, { atoms, adj }) =>
  ['C', 'S'].includes(atoms[center].el) &&
  adj[center].some(edge => edge.o === 2 && CHALCOGENS.includes(atoms[edge.i].el));
/* P-73.1.1.2: the cationic nitrogen atom of an acyclic hydrazine with carbon groups only, none of them an
   acyl group (P-73.1.2.1: those are cations of hydrazides): 1,1,1-trimetilhidrazin-1-io. */
export function isHydraziniumCenter(center, view, { cyclicAtoms }) {
  const { atoms, adj } = view,
    others = atom => heavyEdges(atom, adj, atoms),
    link = others(center).filter(edge => atoms[edge.i].el === 'N');
  if (atoms[center].el !== 'N' || atoms[center].q !== 1 || link.length !== 1) return false;
  const pair = [center, link[0].i];
  return (
    link[0].o === 1 &&
    !atoms[pair[1]].q &&
    !cyclicAtoms.has(pair[1]) &&
    pair.every(atom =>
      others(atom).every(
        edge =>
          pair.includes(edge.i) || (edge.o === 1 && atoms[edge.i].el === 'C' && !isAcylAtom(edge.i, view))
      )
    )
  );
}
