import { infixedAdjective } from './replacement-infixes.js';
import { REPLACEMENT_CHALCOGENS } from './replacement-chalcogens.js';
/* P-65.3.2.3: the divalent acyl groups of the acids of sulfur, selenium and tellurium, to which the prefixes of
   characteristic groups are attached: sulfonil, sulfinil, selenonil, and with other atoms in place of their oxygen atoms
   sulfonotioil, sulfinimidoil, selenono-hidrazonoil. Depends on no naming operation. */
const STEMS = Object.freeze({
  S: { 1: 'sulfin', 2: 'sulfon' },
  Se: { 1: 'selenin', 2: 'selenon' },
  Te: { 1: 'telurin', 2: 'teluron' }
});
/* What is double-bonded to the central atom: a chalcogen atom, =NH or =N-NH2. */
const DOUBLES = ['O', ...Object.keys(REPLACEMENT_CHALCOGENS), 'imide', 'hydrazone'];
/* The name of the group of `element` with these atoms on its double bonds: one or two of DOUBLES. */
export function chalcogenAcylName(element, doubles) {
  const replaced = doubles.filter(key => key !== 'O');
  return infixedAdjective(STEMS[element][doubles.length], replaced, replaced.length ? 'oil' : 'il');
}
/* {name: {element, doubles}}, the longest names first. */
export const CHALCOGEN_ACYLS = Object.freeze(
  Object.fromEntries(
    Object.keys(STEMS)
      .flatMap(element =>
        DOUBLES.flatMap((first, k) =>
          [[first], ...DOUBLES.slice(k).map(second => [first, second])].map(doubles => [
            chalcogenAcylName(element, doubles),
            Object.freeze({ element, doubles: Object.freeze(doubles) })
          ])
        )
      )
      .sort(([a], [b]) => b.length - a.length)
  )
);
/* The atoms of such a group, in the format of IUPAC_SUFFIX_STRUCTURES. */
export function chalcogenAcylAtoms({ element, doubles }) {
  const atoms = [[element, -1, 1]];
  for (const key of doubles) {
    atoms.push([key === 'imide' || key === 'hydrazone' ? 'N' : key, 0, 2]);
    if (key === 'hydrazone') atoms.push(['N', atoms.length - 1, 1]);
  }
  return atoms;
}
/* P-65.3.0: the acid groups of sulfur, selenium and tellurium as prefixes, by the number of =O. */
export const CHALCOGEN_ACID_PREFIXES = Object.freeze({
  S: { 2: 'sulfo', 1: 'sulfino' },
  Se: { 2: 'selenono', 1: 'selenino' },
  Te: { 2: 'telurono', 1: 'telurino' }
});
/* P-65.3.2.1: the acid groups with one element in place of every oxygen atom, {name: atoms}: tritiossulfo is -S(S)2-SH. */
export const REPLACED_ACID_PREFIXES = Object.freeze(
  Object.fromEntries(
    Object.entries(CHALCOGEN_ACID_PREFIXES).flatMap(([element, names]) =>
      Object.entries(names).flatMap(([count, name]) =>
        Object.entries(REPLACEMENT_CHALCOGENS).map(([replacing, { infix }]) => [
          (count === '2' ? 'tri' : 'di') + infix + name,
          [...chalcogenAcylAtoms({ element, doubles: Array(+count).fill(replacing) }), [replacing, 0, 1]]
        ])
      )
    )
  )
);
