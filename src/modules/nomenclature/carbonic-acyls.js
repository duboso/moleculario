import { HALIDE_WORDS } from './acyl-halide-groups.js';
import { infixedAdjective } from './replacement-infixes.js';
import { REPLACEMENT_CHALCOGENS } from './replacement-chalcogens.js';
/* P-65.2.1.5: the acyl groups of the acids of carbon with a halogen atom or a pseudohalogen group in place of an -OH
   group: carbonocloridoil (Cl-CO-), carbonocianidotioil (NC-CS-), carbonocloridimidoil (Cl-C(=NH)-). Depends on no
   naming operation. */
const adjective = (halide, double, ending) =>
  // P-65.2.1.4: no parentheses mark an infix of a halide here.
  infixedAdjective('carbon', [halide, ...(double === 'O' ? [] : [double])], ending, () => false);
/* The name of the group, by its halide (HALIDE_WORDS) and what is double-bonded to the carbon atom: a chalcogen atom,
   =NH ('imide') or =N-NH2 ('hydrazone'). */
export const carbonicAcylName = (halide, double) => adjective(halide, double, 'oil');
/* {acyl name: the name of its acid, without the class word}. */
export const ACIDS_OF_CARBONIC_ACYLS = Object.freeze(
  Object.fromEntries(
    Object.keys(HALIDE_WORDS).flatMap(halide =>
      ['O', ...Object.keys(REPLACEMENT_CHALCOGENS), 'imide', 'hydrazone'].map(double => [
        carbonicAcylName(halide, double),
        adjective(halide, double, 'ico')
      ])
    )
  )
);
export const CARBONIC_ACYLS_OF_ACIDS = Object.freeze(
  Object.fromEntries(Object.entries(ACIDS_OF_CARBONIC_ACYLS).map(([acyl, acid]) => [acid, acyl]))
);
