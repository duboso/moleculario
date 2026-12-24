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
const SUPERSCRIPTS = '⁰¹²³⁴⁵⁶⁷⁸⁹';
/* The mark of a symbol in a name, "λ⁴", or '' for the standard bonding number. */
export const lambdaMark = symbol => {
  const bonds = lambdaOf(symbol);
  return bonds === null ? '' : 'λ' + SUPERSCRIPTS[bonds];
};
/* A mark as it may stand in a name, for regular expressions. */
export const LAMBDA_PATTERN = '(?:λ[0-9⁰¹²³⁴⁵⁶⁷⁸⁹])';
/* The bonding number of a written mark ("λ⁴"), or null when there is none. */
export function readLambda(mark) {
  if (!mark) return null;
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
/* P-22.2.7.2, P-44.4.1.3.2: the positions (locants) of the atoms with nonstandard bonding
   numbers, those of the highest number first: criteria of a numbering key. */
export function lambdaLocants(elements, locantAt = k => k + 1) {
  const numbers = elements.map(lambdaOf);
  return [6, 5, 4, 3, 2, 1, 7].map(bonds =>
    numbers.flatMap((number, k) => (number === bonds ? [locantAt(k)] : [])).sort((a, b) => a - b)
  );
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
