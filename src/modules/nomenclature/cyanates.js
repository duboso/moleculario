import {
  addNameAtom,
  addNameBond,
  addPrefix,
  completePrefixStereodescriptors,
  validateNamedGraph
} from './graph-builder.js';
import {
  internalSpelling,
  normalizeEnclosingMarks,
  organylWord,
  protectStereodescriptors
} from './lexicon.js';
import { IUPAC_FUNCTIONAL_GROUP_SENIORITY } from './suffixes.js';
import { groupPrefixLocants } from './name-tree.js';
import { citeNamePrefixes } from './render.js';
import { composedOf } from './name-composition.js';
import { perceiveRings } from './ring-perception.js';
import { seniorSuffixClass } from './principal-group.js';
import { collectSubstituentAtoms } from './perception.js';
import { describeGroup } from './substituents.js';
import { norm } from '../constants.js';
import { perceiveCharacteristicGroups } from './characteristic-groups.js';
import { parsePrefixNames } from './prefixes.js';
import { readEsterWords } from './located-prefixes.js';
import { namedGraphsEquivalent } from './verification.js';
/* P-65.2.2: the esters of cyanic acid and its analogues: cianato de fenila, tiocianato de benzila. Provided
   for one such group, on a carbon atom, in a structure without a class senior to esters or another ester;
   elsewhere it is a prefix (tiocianato, name-tree.js). */
const ANIONS = Object.freeze({ O: 'cianato', S: 'tiocianato', Se: 'selenocianato', Te: 'telurocianato' });
/* P-65.5.3.3, P-65.2.2, P-66.3.1.2.1: the compounds X-C≡N of the other acids and derivatives of cyanic acid:
   [name, elements of X from its end to the carbon atom, with the charges of the azide]. */
const DERIVATIVES = Object.freeze([
  ...[
    ['F', 'fluoreto'],
    ['Cl', 'cloreto'],
    ['Br', 'brometo'],
    ['I', 'iodeto']
  ].map(([element, word]) => [word + ' carbononitridico', [[element]]]),
  [
    'azida carbononitridica',
    [
      ['N', -1, 2],
      ['N', 1, 2],
      ['N', 0, 1]
    ]
  ],
  ['ácido peroxicianico', [['O'], ['O']]],
  ['ácido ditioperoxicianico', [['S'], ['S']]],
  ['cianohidrazida', [['N'], ['N']]]
]);
/* The structure of one of them: the atoms of X, C and N. */
function derivativeGraph(links) {
  const graph = { atoms: [], bonds: [] };
  let previous = null,
    order = 1;
  for (const [element, q = 0, next = 1] of links) {
    const atom = addNameAtom(graph, element);
    if (q) graph.atoms[atom].q = q;
    if (previous !== null) addNameBond(graph, previous, atom, order);
    [previous, order] = [atom, next];
  }
  const carbon = addNameAtom(graph, 'C');
  addNameBond(graph, previous, carbon);
  addNameBond(graph, carbon, addNameAtom(graph, 'N'), 3);
  return validateNamedGraph(graph);
}
/* The name of such a compound; undefined for another structure. */
export function nameCyanicDerivative(input, { heavy }) {
  if (heavy.length < 3 || heavy.length > 5) return undefined;
  return DERIVATIVES.find(([, links]) => namedGraphsEquivalent(input, derivativeGraph(links)))?.[0];
}
/* Reads them, and the usual names of the halides: cloreto de cianogênio. */
export function readCyanicDerivative(source) {
  const word = internalSpelling(norm(source.trim())).replace(/ de cianogenio$/, ' carbononitridico'),
    [name, links] = DERIVATIVES.find(([own]) => internalSpelling(norm(own)) === word) ?? [];
  if (!name) return undefined;
  const graph = derivativeGraph(links);
  return composedOf(graph, [{ text: source.trim(), atoms: graph.atoms.map((_, i) => i) }]);
}
const rankOf = kind => IUPAC_FUNCTIONAL_GROUP_SENIORITY.indexOf(kind);
const ACIDS = Object.freeze(
  Object.fromEntries(Object.entries(ANIONS).map(([element, anion]) => [element, acidOf(anion)]))
);
function acidOf(anion) {
  return 'ácido ' + anion.replace(/ato$/, 'ico');
}
/* P-65.2.2: cyanic acid itself, HO-C≡N, and its analogues; undefined for another structure. */
export function nameCyanicAcid({ atoms, adj, heavy }) {
  if (heavy.length !== 3 || heavy.some(atom => atoms[atom].q)) return undefined;
  const acid = heavy.find(atom => ANIONS[atoms[atom].el]),
    carbon = heavy.find(atom => atoms[atom].el === 'C'),
    bonded = (el, order) => adj[carbon].some(({ i, o }) => atoms[i].el === el && o === order);
  return acid !== undefined && carbon !== undefined && bonded(atoms[acid].el, 1) && bonded('N', 3)
    ? ACIDS[atoms[acid].el]
    : undefined;
}
export function readCyanicAcid(source) {
  const word = internalSpelling(norm(source.trim())),
    element = Object.keys(ACIDS).find(key => internalSpelling(norm(ACIDS[key])) === word);
  return element && composedOf(validateNamedGraph(cyanateGraph(element).graph), null);
}
/* X-C≡N, with the place of the chalcogen atom. */
function cyanateGraph(element) {
  const graph = { atoms: [], bonds: [] },
    chalcogen = addNameAtom(graph, element),
    carbon = addNameAtom(graph, 'C');
  addNameBond(graph, chalcogen, carbon);
  addNameBond(graph, carbon, addNameAtom(graph, 'N'), 3);
  return { graph, chalcogen };
}
/* The groups R-X-C≡N of a structure: [{chalcogen, carbon, nitrogen, root}]. */
function cyanateGroups({ atoms, adj, heavy }) {
  const others = (atom, from) => adj[atom].filter(edge => edge.i !== from && atoms[edge.i].el !== 'H');
  return heavy.flatMap(chalcogen => {
    if (!ANIONS[atoms[chalcogen].el] || atoms[chalcogen].q) return [];
    return adj[chalcogen].flatMap(({ i: carbon, o }) => {
      const [nitrogen, ...more] = o === 1 && atoms[carbon].el === 'C' ? others(carbon, chalcogen) : [],
        roots = others(chalcogen, carbon);
      return nitrogen?.o === 3 && atoms[nitrogen.i].el === 'N' && !more.length && roots.length === 1
        ? [{ chalcogen, carbon, nitrogen: nitrogen.i, root: roots[0].i }]
        : [];
    });
  });
}
/* P-66.1.6.2: the N-substituted cyanamides, R(R′)N-C≡N: cianamida, dietilcianamida; undefined for another
   structure. */
export function nameCyanamide(view, namer) {
  const { atoms, adj, heavy } = view,
    others = (atom, from) => adj[atom].filter(edge => edge.i !== from && atoms[edge.i].el !== 'H'),
    { ringAtoms } = perceiveRings(new Set(heavy), adj),
    found = heavy.flatMap(carbon => {
      const [nitrile] = adj[carbon].filter(edge => edge.o === 3 && atoms[edge.i].el === 'N'),
        [link, ...more] = nitrile && atoms[carbon].el === 'C' ? others(carbon, nitrile.i) : [];
      return link?.o === 1 && !more.length && atoms[link.i].el === 'N' && !ringAtoms.has(link.i)
        ? [{ carbon, nitrogen: link.i, roots: others(link.i, carbon) }]
        : [];
    });
  if (found.length !== 1 || atoms.some(atom => atom.q)) return undefined;
  const [{ carbon, nitrogen, roots }] = found;
  // An acyl or amidine carbon is of a senior amide or guanidine (N-cianoguanidina).
  const isPlain = ({ i, o }) =>
    o === 1 && atoms[i].el === 'C' && adj[i].every(edge => edge.o === 1 || atoms[edge.i].el === 'C');
  if (!roots.every(isPlain)) return undefined;
  const senior = seniorSuffixClass(view, perceiveCharacteristicGroups(view));
  if (senior === null || (senior && rankOf(senior) <= rankOf('amide'))) return undefined;
  const groups = roots.map(edge =>
    describeGroup(edge.i, nitrogen, new Set([nitrogen, carbon]), adj, atoms, namer)
  );
  if (!groups.every(Boolean)) return undefined;
  const cited = citeNamePrefixes(
    new Map([...groupPrefixLocants(groups.map(prefix => ({ prefix, loc: 1 })))]),
    [],
    true
  );
  return cited === null ? undefined : cited + 'cianamida';
}
/* The structure with its two words, the class with the first three atoms and the groups with the others
   (name-composition.js). */
function divided(graph, groups, word) {
  const atoms = graph.atoms.map((_, i) => i),
    pieces = [{ text: word, atoms: atoms.slice(0, 3) }];
  if (groups) pieces.push({ text: groups, atoms: atoms.slice(3) });
  return composedOf(
    completePrefixStereodescriptors(validateNamedGraph(graph)),
    word === 'cianamida' ? pieces.reverse() : pieces
  );
}
export function readCyanamide(source, parseName) {
  const [, prefixText] =
    /^(\S*)cianamida$/.exec(
      normalizeEnclosingMarks(internalSpelling(norm(protectStereodescriptors(source.trim()))))
    ) ?? [];
  if (prefixText === undefined) return undefined;
  const prefixes = prefixText ? parsePrefixNames(prefixText, parseName, true) : [];
  if (!prefixes || prefixes.length > 2 || !prefixes.every(entry => entry.unlocated)) return undefined;
  const graph = { atoms: [], bonds: [] },
    nitrogen = addNameAtom(graph, 'N'),
    carbon = addNameAtom(graph, 'C');
  addNameBond(graph, nitrogen, carbon);
  addNameBond(graph, carbon, addNameAtom(graph, 'N'), 3);
  for (const { prefix } of prefixes) addPrefix(graph, nitrogen, prefix, parseName);
  return divided(graph, prefixText, 'cianamida');
}
/* The name of such an ester; undefined for another structure. */
export function nameCyanate(view, namer) {
  const { atoms, adj, heavy } = view,
    [group, ...others] = cyanateGroups(view);
  if (!group || others.length || atoms[group.root].el !== 'C' || atoms.some(atom => atom.q)) return undefined;
  const senior = seniorSuffixClass(view, perceiveCharacteristicGroups(view));
  if (senior === null || (senior && rankOf(senior) <= rankOf('carbonicEster'))) return undefined;
  const from = new Set([group.chalcogen]),
    side = collectSubstituentAtoms(group.root, from, adj, atoms);
  if (side.includes(group.carbon) || side.length + 3 !== heavy.length) return undefined;
  const organyl = describeGroup(group.root, group.chalcogen, from, adj, atoms, namer);
  return organyl ? ANIONS[atoms[group.chalcogen].el] + ' de ' + organylWord(organyl.text) : undefined;
}
/* Name reader; undefined for another name. */
export function readCyanate(source, parseName) {
  const word = internalSpelling(norm(/^(\S+)\s+de\s/i.exec(source.trim())?.[1] ?? '')),
    element = Object.keys(ANIONS).find(key => ANIONS[key] === word);
  if (!element) return undefined;
  const organyls = readEsterWords(source, parseName)?.organyls;
  if (organyls?.length !== 1 || organyls[0].loc !== null) return undefined;
  const { graph, chalcogen } = cyanateGraph(element);
  addPrefix(graph, chalcogen, organyls[0].prefix, parseName);
  const organyl = internalSpelling(norm(source.trim())).replace(/^\S+\s+de\s+/i, '');
  return divided(graph, organyl, word);
}
