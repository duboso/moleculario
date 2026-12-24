/* P-14.2.1: basic numerical terms. A composite term cites its digits from the units up, with no
   hyphen (486 = hexaoctacontatetracta); 1 is "hen" and 2 is "do" in composite terms, except in
   undeca, dicta and dilia; the "i" of icosa is elided after a vowel (docosa, tricosa). */
const UNIT_TERMS = Object.freeze(['', 'hen', 'do', 'tri', 'tetra', 'penta', 'hexa', 'hepta', 'octa', 'nona']);
const SIMPLE_TERMS = Object.freeze(['', 'mono', 'di', ...UNIT_TERMS.slice(3), 'deca']);
const TENS_TERMS = Object.freeze([
  '',
  'deca',
  'icosa',
  'triaconta',
  'tetraconta',
  'pentaconta',
  'hexaconta',
  'heptaconta',
  'octaconta',
  'nonaconta'
]);
const HUNDREDS_TERMS = Object.freeze([
  '',
  'hecta',
  'dicta',
  ...UNIT_TERMS.slice(3).map(term => term + 'cta')
]);
export function numericalTerm(count) {
  if (!Number.isInteger(count) || count < 1 || count > 999) return null;
  if (count <= 10) return SIMPLE_TERMS[count];
  const units = count % 10,
    tens = Math.floor(count / 10) % 10,
    hundreds = Math.floor(count / 100);
  let term = tens === 1 && units === 1 ? 'un' : UNIT_TERMS[units];
  const tensTerm = TENS_TERMS[tens];
  term += /[aeiou]$/.test(term) && tensTerm.startsWith('i') ? tensTerm.slice(1) : tensTerm;
  return term + HUNDREDS_TERMS[hundreds];
}
/* The terms are tabulated up to the size of the largest structure named (IUPAC_MAX_NAMED_ATOMS):
   readers and generated prefix tables enumerate them. */
export const IUPAC_TABULATED_COUNT = 100;
export const tabulate = term =>
  Object.freeze(
    Object.fromEntries(
      Array.from({ length: IUPAC_TABULATED_COUNT }, (_, index) => [index + 1, term(index + 1)]).filter(
        ([, text]) => text
      )
    )
  );
/* Di, tri, tetra… before a simple term. */
export const IUPAC_MULTIPLIERS = tabulate(count => (count >= 2 ? numericalTerm(count) : null));
