import { nitrogenLocant, readLocant } from './lexicon.js';
import { IUPAC_MULTIPLIERS } from './lexicon.js';
import { isPeroxyPair } from './peroxy-groups.js';
import { infixOf, infixedAdjective, readInfixes } from './replacement-infixes.js';
/* The names of the mononuclear acids of the elements other than carbon (P-67.1): their stems, the infixes of
   functional replacement and their adjectives, written and read. Depends on no naming operation. */

/* P-67.1.1.1: [element, stem, ending, =O groups, -OH groups, substitutable hydrogen atoms]. */
export const ACIDS = Object.freeze(
  [
    ...[
      ['P', 'fosf'],
      ['As', 'ars'],
      ['Sb', 'estib']
    ].flatMap(([el, stem]) =>
      ['ico', 'oso'].flatMap((ending, k) =>
        ['or', 'on', 'in'].map((middle, hydrogens) => [
          el,
          stem + middle,
          ending,
          1 - k,
          3 - hydrogens,
          hydrogens
        ])
      )
    ),
    ...['or', 'oron', 'orin'].map((middle, hydrogens) => [
      'B',
      'b' + middle,
      'ico',
      0,
      3 - hydrogens,
      hydrogens
    ]),
    ...[
      ['S', 'sulfur'],
      ['Se', 'selen'],
      ['Te', 'telur']
    ].flatMap(([el, stem]) => [
      [el, stem, 'ico', 2, 2, 0],
      [el, stem, 'oso', 1, 2, 0]
    ]),
    // P-67.1.2.2: these are modified by prefixes, provided for sulfur, selenium or tellurium in place of the oxygen
    // atoms of -OH, but in the acids of the halogens other than the hypohalous ones (tio-hipocloroso, tionitroso).
    ['Si', 'silic', 'ico', 0, 4, 0, true],
    ['N', 'nitr', 'ico', 2, 1, 0, true],
    ['N', 'nitr', 'oso', 1, 1, 0, true],
    // P-67.1.1.1, P-67.1.6: the acids of nitrogen on organyl groups, and those of the aci-nitro compounds, with an
    // -ylidene group (ácido etilidenoazínico).
    ['N', 'azon', 'ico', 1, 2, 1],
    ['N', 'azon', 'oso', 0, 2, 1],
    ['N', 'azin', 'ico', 1, 1, 2],
    ...[
      ['F', 'fluor'],
      ['Cl', 'clor'],
      ['Br', 'brom'],
      ['I', 'iod']
    ].flatMap(([el, stem]) => [
      [el, 'hipo' + stem, 'oso', 0, 1, 0, true],
      [el, stem, 'oso', 1, 1, 0, true],
      [el, stem, 'ico', 2, 1, 0, true],
      [el, 'per' + stem, 'ico', 3, 1, 0, true]
    ])
  ].map(([element, stem, ending, doubles, groups, hydrogens, plain = false]) =>
    Object.freeze({ element, stem, ending, doubles, groups, hydrogens, plain })
  )
);
export const CENTERS = new Set(ACIDS.map(acid => acid.element));
/* P-67.1.2.4.1.1: sulfamic acid is the contracted name of sulfuramidic acid. */
export const SULFAMIC = Object.freeze({
  ...ACIDS.find(acid => acid.stem === 'sulfur' && acid.ending === 'ico'),
  stem: 'sulfam',
  amido: true
});
/* P-67.1.2.5.1: the acyl groups that name the halides of these acids when they are all alike. */
export const ACYL_STEMS = Object.freeze({
  fosfor: 'fosforil',
  sulfur: 'sulfuril',
  selen: 'selenonil',
  telur: 'teluronil'
});
/* The prefix of a group in place of -OH in the acids that are modified by prefixes (P-67.1.2.3.3, P-67.1.2.3.4). */
const replacementWord = key => (key === 'cyanate' ? 'cianato' : infixOf(key));

/* P-67.1.2.2: the acids whose oxygen atoms are replaced by prefixes: tio-hipocloroso, tionitroso, tritiossilícico. */
export const takesPrefixes = stem => stem.startsWith('hipo') || stem === 'nitr' || stem === 'silic';
function replacementPrefix(keys) {
  const counts = new Map();
  for (const infix of keys.map(replacementWord).sort()) counts.set(infix, (counts.get(infix) ?? 0) + 1);
  return [...counts].map(([infix, count]) => (count > 1 ? IUPAC_MULTIPLIERS[count] : '') + infix).join('');
}
/* The replacement prefixes at the end of a text, one element: {keys, length}. */
function readReplacementPrefix(text) {
  const [, word, infix] = /((?:di|tri|tetra)?(tio|seleno|teluro|(?<!iso|tio)cianato))$/.exec(text) ?? [];
  if (!word) return null;
  const key = ['S', 'Se', 'Te', 'cyanate'].find(own => replacementWord(own) === infix),
    count = { di: 2, tri: 3, tetra: 4 }[word.slice(0, -infix.length)] ?? 1;
  return { keys: Array(count).fill(key), length: word.length };
}
/* P-67.1.2.3.5: the adjective of an acid: its infixes in alphabetical order before the ending, an "o"
   before those that begin with a consonant, and their final "o" elided but for tio, seleno,
   teluro and peroxo. The ending is inside the marks of an enclosed infix. */
export function acidAdjective(stem, keys, ending) {
  if (takesPrefixes(stem)) return replacementPrefix(keys) + stem + ending;
  return infixedAdjective(stem, keys, ending);
}
/* The parts of an adjective: {acid, prefixText, infixes (keys)}; null when it is none of these. */
export function readAdjective(text) {
  for (const acid of [SULFAMIC, ...ACIDS].sort((a, b) => b.stem.length - a.stem.length)) {
    const enclosed = text.endsWith(')') ? ')' : '';
    if (!text.endsWith(acid.ending + enclosed)) continue;
    const body = text.slice(0, -(acid.ending + enclosed).length);
    for (let at = body.lastIndexOf(acid.stem); at >= 0; at = at ? body.lastIndexOf(acid.stem, at - 1) : -1) {
      const infixes = readInfixes(body.slice(at + acid.stem.length));
      if (!infixes || (acid.plain && infixes.length)) continue;
      const replaced = takesPrefixes(acid.stem) && readReplacementPrefix(body.slice(0, at));
      if (replaced) return { acid, prefixText: body.slice(0, at - replaced.length), infixes: replaced.keys };
      // The name is written back so that only one spelling is read.
      if (acidAdjective(acid.stem, infixes, acid.ending) !== text.slice(at)) continue;
      return { acid, prefixText: body.slice(0, at), infixes: acid.amido ? [...infixes, 'amide'] : infixes };
    }
  }
  return null;
}
/* P-67.1.2.3.1: -OOH, -OSH… in place of -OH: ácido fosforoperoxoico. */
export const isPeroxy = ({ key }) => isPeroxyPair(key);
/* P-67.1.4.1.1.2, P-67.1.4.1.1.4: the acyl groups of the acids of phosphorus, arsenic and antimony with a
   double bond, without their hydroxy groups: -ico → -oil, but fosforil, arsoril, estiboril (fosforotioil,
   fosfonoil, fosforodicloridoil). The infixes are those of the acid. */
export function oxoacylName(stem, infixes) {
  if (!infixes.length && stem.endsWith('or')) return stem + 'il';
  const [, own, closing] = /^(.*)ico(\)?)$/.exec(acidAdjective(stem, infixes, 'ico'));
  return own + (own.endsWith('o') ? 'il' : 'oil') + closing;
}
/* The infixes of what is double-bonded to the central atom, in place of =O. */
const DOUBLE_INFIXES = Object.freeze(['S', 'Se', 'Te', 'imide', 'hydrazone']);
/* The infixes of a group in place of an -OH group, among those of an acyl group: ≡N is in place of both
   (fosforonitridoil). */
export const singleInfixes = infixes => infixes.filter(key => !DOUBLE_INFIXES.includes(key));
const OXOACYL_ACIDS = ACIDS.filter(acid => ['P', 'As', 'Sb'].includes(acid.element) && acid.ending === 'ico');
/* The acid of an element that has `groups` hydroxy groups. */
export const oxoacylAcid = (element, groups) =>
  OXOACYL_ACIDS.find(acid => acid.element === element && acid.groups === groups);
/* The end of a prefix name that is such an acyl group: {acid, infixes, start}, or null. */
export function readOxoacylName(text) {
  for (const acid of OXOACYL_ACIDS)
    for (let at = text.lastIndexOf(acid.stem); at >= 0; at = at ? text.lastIndexOf(acid.stem, at - 1) : -1) {
      const own = text.slice(at),
        infixes =
          own === oxoacylName(acid.stem, [])
            ? []
            : readInfixes(own.slice(acid.stem.length).replace(/(oi|i)l\)?$/, ''));
      if (infixes && oxoacylName(acid.stem, infixes) === own) return { acid, infixes, start: at };
    }
  return null;
}
/* P-67.1.2.6.1, P-67.1.2.6.3: the locants of the nitrogen atoms of the hydrazide `k`, the proximal one (0) and the
   terminal one (1): 1 and 2, 1′ and 2′…, but N and N′ in those of nitric and nitrous acids, which have one. */
export const hydrazideLocant = (acid, k, end) =>
  acid.element === 'N' ? nitrogenLocant(null, end) : readLocant(1 + end + '′'.repeat(k));
/* P-67.1.3.2: -ico → -ato, -oso → -ito; phosphoric, sulfuric and their -ous acids contract (fosfato,
   sulfito). */
const CONTRACTED = Object.freeze([
  ['fosforico', 'fosfato'],
  ['fosforoso', 'fosfito'],
  ['sulfurico', 'sulfato'],
  ['sulfuroso', 'sulfito']
]);
export function oxoacidAnion(adjective) {
  for (const [acid, anion] of CONTRACTED)
    if (adjective.endsWith(acid)) return adjective.slice(0, -acid.length) + anion;
  // The "o" of an infix comes back before "-ito": fosfinotioso, fosfinotioito. The ending of an enclosed infix is
  // inside its marks: fosforo(tioperoxoato).
  return adjective
    .replace(/ico(\)?)$/, 'ato$1')
    .replace(/(?<=[oi(])(ti|selen|telur|(?:ti|selen|telur)?o?perox)oso(\)?)$/, '$1oito$2')
    .replace(/oso(\)?)$/, 'ito$1');
}
export function oxoacidOfAnion(anion) {
  for (const [acid, own] of CONTRACTED) if (anion.endsWith(own)) return anion.slice(0, -own.length) + acid;
  return anion.replace(/ato(\)?)$/, 'ico$1').replace(/o?ito(\)?)$/, 'oso$1');
}
