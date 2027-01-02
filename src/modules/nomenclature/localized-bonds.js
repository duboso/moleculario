import { bondShiftParts, localizedPairs, pairKey } from './bond-shift.js';
import { subsetsOf } from './heteromonocycles.js';
import { kekuleSystem, namedGraphsEquivalent } from './verification.js';
import { readLocantSuperscript, SUPERSCRIPT_DIGITS, locantSuperscript } from './lexicon.js';
/* P-25.7.1.2: the symbol Δ of a mancude ring system with localized double bonds, Δ¹-heptaleno or Δ¹⁽¹⁰ᵃ⁾-heptaleno,
   cited with the locants of one of them just before the name of the parent hydride, after its indicated hydrogen.
   The book gives it "if it is necessary to identify isomers": when the structure has a bond-shift isomer with as many
   Kekulé structures or more, the name without the symbol being that of the one with most. The examples of parent
   hydrides that bear nothing (as-indaceno, 1H-ciclopenta[8]anuleno) have no symbol. */

/* The bonds that tell a structure from its bond-shift isomers: [{atoms (those of the alternating bonds of a part),
   choices (the least lists of its localized double bonds no isomer has together)}], of the parts that need the symbol.
   `graph` is {atoms, bonds: [{a, b, o}]} by indices, and `ringBonds`, for each ring system, those of them in it. */
export function neededLocalizedBonds(graph, ringBonds) {
  return ringBonds.flatMap(bonds =>
    bondShiftParts(kekuleSystem(graph.atoms, bonds)).flatMap(part => {
      const { pairs, classes, drawn } = part,
        others = classes.filter(structures => structures !== drawn);
      if (
        !others.some(
          structures =>
            structures.length >= drawn.length &&
            !namedGraphsEquivalent(graph, withDoubleBonds(graph, pairs, structures[0]))
        )
      )
        return [];
      return [{ atoms: new Set(pairs.flat()), choices: identifyingBonds(part, others) }];
    })
  );
}
/* The structure with the double bonds of `form` among the bonds `pairs`. */
function withDoubleBonds({ atoms, bonds }, pairs, form) {
  const shifted = new Set(pairs.map(pair => pairKey(...pair)));
  return {
    atoms,
    bonds: bonds.map(bond => {
      const key = pairKey(bond.a, bond.b);
      return shifted.has(key) ? { ...bond, o: form.has(key) ? 2 : 1 } : bond;
    })
  };
}
/* The least lists of localized double bonds of a part that none of the other classes has together. */
function identifyingBonds({ pairs, drawn }, others) {
  const isIn = form => pair => form.has(pairKey(...pair)),
    doubles = localizedPairs(pairs, drawn).filter(isIn(drawn[0])),
    identify = bonds => !others.some(structures => structures.some(form => bonds.every(isIn(form))));
  for (let count = 1; count <= MAX_CITED; count++) {
    const choices = subsetsOf(doubles, count).filter(identify);
    if (choices.length) return choices;
  }
  return [];
}
// The most double bonds cited for a part.
const MAX_CITED = 3;
/* The bonds cited for a ring system numbered by `locantOf(atom)`, in pairs of locants, the lowest ones for each of the
   parts `needed` within it; null when a part has none that identify it. */
export function citedLocalizedBonds(needed, atoms, locantOf) {
  const cited = [];
  for (const { atoms: own, choices } of needed) {
    if (!atoms.some(atom => own.has(atom))) continue;
    const located = choices
      .map(bonds => bonds.map(pair => pair.map(locantOf).sort((a, b) => a - b)).sort(compareBonds))
      .sort((left, right) => {
        for (const [k, bond] of left.entries())
          if (compareBonds(bond, right[k])) return compareBonds(bond, right[k]);
        return 0;
      });
    if (!located.length) return null;
    cited.push(...located[0]);
  }
  return cited.sort(compareBonds);
}
const compareBonds = ([a, b], [c, d]) => a - c || b - d;
/* The symbol with its bonds, Δ¹ or Δ¹⁽¹⁰ᵃ⁾: a bond to the next whole locant has the first one alone (P-31.1.4.1.1). */
export const citeLocalizedBonds = bonds =>
  bonds
    .map(([a, b]) => 'Δ' + locantSuperscript(a) + (b === a + 1 ? '' : '⁽' + locantSuperscript(b) + '⁾'))
    .join(',');
const DIGIT = `[0-9${SUPERSCRIPT_DIGITS}]`,
  LETTER = '[a-nᵃᵇᶜᵈᵉᶠᵍʰⁱʲᵏˡᵐⁿ]',
  POSITION = `${DIGIT}+(?:${LETTER}${DIGIT}*)?′*`,
  SYMBOL = `[Δδ]${POSITION}(?:[(⁽]${POSITION}[)⁾])?`;
/* The symbols as they stand before a name, for regular expressions: never after a locant, where the letter δ, which Δ
   becomes in lower case, is the mark of contiguous double bonds. */
export const LOCALIZED_BONDS_PATTERN = `(?<![0-9a-z′${SUPERSCRIPT_DIGITS}])${SYMBOL}(?:,${SYMBOL})*-`;
export const readLocalizedBonds = text =>
  text
    .slice(0, -1)
    .split(',')
    .map(symbol => {
      const [first, second] = symbol
        .slice(1)
        .split(/[(⁽)⁾]/)
        .map(item => (item ? readLocantSuperscript(item) : null));
      return [first, second ?? first + 1];
    });
