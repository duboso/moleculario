/* P-14.1.2, P-14.1.3: standard and nonstandard bonding numbers. A leaf module.

   A heteroatom of a parent hydride with a nonstandard bonding number (a sulfur atom of four or six
   bonds, a phosphorus atom of five) is told by the λ-convention: 1λ⁴-tiofeno, λ⁵-fosfano. In the
   working view of a structure and in the descriptions of names its element is a symbol of its
   own, the element with its bonding number: "S^4", "P^5". Code that looks for an element of the standard
   bonding number ("S") does not take it for one, and the rules on rings and chains, which go by
   the element, ask for it (baseElement). The structures themselves keep the plain element, with
   the hydrogen atoms of the bonding number in `hx`. */
import { hydrogensOf } from '../chemistry.js';
export const STANDARD_BONDING_NUMBERS = Object.freeze({
  F: 1,
  Cl: 1,
  Br: 1,
  I: 1,
  O: 2,
  S: 2,
  Se: 2,
  Te: 2,
  N: 3,
  P: 3,
  As: 3,
  Sb: 3,
  Bi: 3,
  C: 4,
  Si: 4,
  Ge: 4,
  Sn: 4,
  Pb: 4,
  B: 3
});
/* The bonds of the neutral metals that organometallic names have (organometallics.js). */
export const METAL_BONDS = Object.freeze({
  ...{ Li: 1, Na: 1, K: 1, Rb: 1, Cs: 1 },
  ...{ Be: 2, Mg: 2, Ca: 2, Sr: 2, Ba: 2, Zn: 2, Cd: 2, Hg: 2 },
  ...{ Al: 3, Ga: 3, In: 3, Tl: 3 }
});
/* The elements that have parent hydrides of a higher bonding number than the standard one (P-21.1.1.2, P-22.2.7). */
export const LAMBDA_ELEMENTS = Object.freeze(['S', 'Se', 'Te', 'P', 'As', 'Sb', 'Bi']);
const MARK = '^';
export const lambdaElement = (element, bonds) => element + MARK + bonds;
/* The element of a symbol, with or without a bonding number. */
export const baseElement = symbol => {
  const at = symbol.indexOf(MARK);
  return at < 0 ? symbol : symbol.slice(0, at);
};
/* The nonstandard bonding number of a symbol, or null. */
export const lambdaOf = symbol => {
  const at = symbol.indexOf(MARK);
  return at < 0 ? null : Number(symbol.slice(at + 1));
};
export const bondingNumberOf = symbol => lambdaOf(symbol) ?? STANDARD_BONDING_NUMBERS[symbol] ?? null;
/* Whether an atom with `bonds` skeletal bonds still takes a double one in its ring beside `groups` double-bonded
   suffixes: the sulfur of 4,5-di-hidro-3H-1λ⁶,2-tiazol-1-ona, and never a carbon atom. */
const keepsRingDouble = (symbol, bonds, groups) => bondingNumberOf(symbol) > bonds + 2 * groups;
/* The ring forms of a mancude parent with double-bonded suffixes at `locants`, those with fewer ring double bonds
   first. `atomAt(loc)` gives {element, bonds} of a position; `formWithout(locants)`, the form in which those positions
   have no ring double bond, or null. The name does not say whether a λ atom keeps its own (1-metil-1λ⁶,2-tiazin-1-ona)
   or not (1-hidroxi-4-metil-1λ⁵,4λ⁵-benzodifosfinina-1,4-diona): the prefixes that fit tell. */
export function ringFormsOfDoubledSuffixes(locants, atomAt, formWithout) {
  const mayKeep = [...new Set(locants)].filter(loc => {
      const { element, bonds } = atomAt(loc);
      return keepsRingDouble(element, bonds, locants.filter(other => other === loc).length);
    }),
    kept = mayKeep.reduce((sets, loc) => [...sets, ...sets.map(set => [...set, loc])], [[]]);
  return kept
    .sort((a, b) => a.length - b.length)
    .map(set => formWithout(locants.filter(loc => !set.includes(loc))))
    .filter(Boolean);
}
const SUPERSCRIPTS = '⁰¹²³⁴⁵⁶⁷⁸⁹';
/* The mark of a symbol in a name, "λ⁴", or '' for the standard bonding number. */
export const lambdaMark = symbol => {
  const bonds = lambdaOf(symbol);
  return bonds === null ? '' : 'λ' + SUPERSCRIPTS[bonds];
};
/* A mark as it may stand in a name, for regular expressions. */
export const LAMBDA_PATTERN = '(?:λ[0-9⁰¹²³⁴⁵⁶⁷⁸⁹])';
/* P-25.7.2: the mark of an atom with `count` double bonds in its mancude ring system, "δ²", cited after that of its
   bonding number; '' for one or none. */
export const deltaMark = count => (count > 1 ? 'δ' + SUPERSCRIPTS[count] : '');
const DELTA_PATTERN = '(?:δ[0-9⁰¹²³⁴⁵⁶⁷⁸⁹])';
/* What may follow the locant of a skeletal atom: either mark, or both (2λ⁴δ²). */
export const SKELETAL_MARK_PATTERN = `(?:${LAMBDA_PATTERN}${DELTA_PATTERN}?|${DELTA_PATTERN})`;
/* The marks in that order: {lambda, delta}, the written mark of the bonding number, or '', and the number of double
   bonds, or null. */
export function readSkeletalMark(text) {
  const [, lambda = '', delta] = new RegExp(`^(${LAMBDA_PATTERN})?(${DELTA_PATTERN})?$`).exec(text);
  return { lambda, delta: delta ? readMarkNumber(delta) : null };
}
/* The bonding number of a written mark ("λ⁴"), or null when there is none. */
export const readLambda = mark => (mark ? readMarkNumber(mark) : null);
function readMarkNumber(mark) {
  const digit = mark.at(-1);
  return /\d/.test(digit) ? Number(digit) : SUPERSCRIPTS.indexOf(digit);
}
/* The symbol of an element with a written mark; the standard number may be written too. */
export function markedElement(element, mark) {
  const bonds = readLambda(mark);
  return bonds === null || bonds === STANDARD_BONDING_NUMBERS[element]
    ? element
    : lambdaElement(element, bonds);
}
/* P-14.4 (h), P-44.4.1.3.2, P-46.1.10: the positions (locants) of the atoms with nonstandard bonding
   numbers, all together, then those of the highest number first: criteria of a numbering key. */
export function lambdaLocants(elements, locantAt = k => k + 1) {
  const numbers = elements.map(lambdaOf),
    locantsOf = admits =>
      numbers.flatMap((number, k) => (admits(number) ? [locantAt(k)] : [])).sort((a, b) => a - b);
  return [
    locantsOf(number => number !== null),
    ...[7, 6, 5, 4, 3, 2, 1].map(bonds => locantsOf(number => number === bonds))
  ];
}
/* P-44.4.1.3.1, P-46.1.5: the atoms with nonstandard bonding numbers of a parent, more of them first,
   then more of the highest number: criteria of a seniority key. */
export function lambdaSeniority(elements) {
  const numbers = elements.map(lambdaOf).filter(number => number !== null);
  return [[-numbers.length], numbers.map(number => -number).sort((a, b) => a - b)];
}
/* Whether a symbol has a bonding number higher than the standard one by pairs of bonds: a lower one, or one
   more bond, is that of a radical (P-71). */
export function hasHigherBondingNumber(symbol) {
  const excess = bondingNumberOf(symbol) - STANDARD_BONDING_NUMBERS[baseElement(symbol)];
  return excess > 0 && excess % 2 === 0;
}
export const hasLambda = elements => elements.some(element => element.includes(MARK));
/* The symbol of an acyclic atom, whose element a working view does not mark: the element, or the
   element with its bonding number (its bonds and hydrogen atoms) when that is not the standard one. */
export function bondingSymbol(index, adj, atoms) {
  const atom = atoms[index],
    standard = STANDARD_BONDING_NUMBERS[atom.el];
  if (!standard || atom.q) return atom.el;
  const bonds = adj[index].reduce((sum, edge) => sum + edge.o, 0),
    number = bonds + hydrogensOf(atom, bonds);
  return number === standard || !Number.isInteger(number) ? atom.el : lambdaElement(atom.el, number);
}

/* P-45.3: what tells apart the parents that bear the prefixes `names`: more prefixes with the higher
   bonding number on the parent itself (3-(λ⁵-fosfanil)-2-(fosfanilmetil)propanoico), then lower
   locants for it (1λ⁵-difosfan-1-il before 2λ⁵-). */
export function lambdaPrefixKey(names) {
  const marks = names
    .filter(name => name.includes('λ'))
    .flatMap(name => {
      // The marks within enclosing marks belong to the prefixes of the prefix.
      let own = name,
        outer = null;
      while (outer !== own) [outer, own] = [own, own.replace(/[([{][^()[\]{}]*[)\]}]/g, '')];
      return [...own.matchAll(/(\d*)λ([⁰¹²³⁴⁵⁶⁷⁸⁹])/g)].map(([, locant, digit]) => ({
        bonds: SUPERSCRIPTS.indexOf(digit),
        locant: Number(locant)
      }));
    })
    .sort((a, b) => b.bonds - a.bonds || a.locant - b.locant);
  return [marks.map(({ bonds }) => -bonds), marks.map(({ locant }) => locant)];
}
