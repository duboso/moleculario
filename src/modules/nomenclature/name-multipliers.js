import { HANTZSCH_PREFIXES } from './heteromonocycles.js';
import { IUPAC_MULTIPLIERS, IUPAC_STEMS } from './lexicon.js';
/* P-16.3.6: the names before which di, tri… would say something else, and that take bis, tris… in their place. The
   mononuclear groups of (a) and (b) are of the modules that cite them. */
const oneOf = words => '(?:' + [...words].sort((a, b) => b.length - a.length).join('|') + ')';
const REPLACEMENT = Object.values(HANTZSCH_PREFIXES),
  MULTIPLIED = oneOf(Object.values(IUPAC_MULTIPLIERS)) + '?',
  // The heteroatoms of a Hantzsch–Widman name, each with the "a" of its prefix before a consonant.
  HETEROATOM = oneOf(REPLACEMENT.map(prefix => prefix.slice(0, -1))) + 'a?',
  // The stems of P-22.2.2.1.6 (Table 2.5).
  RING_STEM = oneOf([
    ...['iren', 'iran', 'irin', 'iridin', 'et', 'etan', 'etidin', 'ol', 'olan', 'olidin', 'in', 'an', 'inan'],
    ...['epin', 'epan', 'ocin', 'ocan', 'onin', 'onan', 'ecin', 'ecan']
  ]),
  CARBON_PARENT = oneOf(['ciclo', 'biciclo', 'triciclo', 'espiro', ...Object.values(IUPAC_STEMS)]);
const AMBIGUOUS_NAMES = Object.freeze([
  // (c) A Hantzsch–Widman name: bis(1,2-oxazol-3-il), bis(oxirano).
  new RegExp(`^${HETEROATOM}(?:${MULTIPLIED}${HETEROATOM})*${RING_STEM}(?:[aoe]|il|-|$)`),
  // (c) One of skeletal replacement: bis(1-azaciclododecano).
  new RegExp(`^${oneOf(REPLACEMENT)}(?:-|${MULTIPLIED}${oneOf(REPLACEMENT)}|${CARBON_PARENT})`),
  // (d) One that begins with the attached component of a fused system: bis(benzo[a]antracen-1-il).
  /^(?!espiro|[a-z]*ciclo\[)[a-z]+\[[^\]]*[a-z]/,
  // (e) One that begins with "di": bis(dissulfanil), bis(1,3-dioxolan-2-il).
  /^di/
]);
// The locants, indicated hydrogen and λ that come before the letters of a name: 1,3-, 4aH-, [1,2,5], 1λ⁴-.
const LEADING_LOCANTS = /^(?:[^a-z]|[a-z](?=[,H-]))*/;
export function takesComplexMultiplier(name) {
  const letters = name.replace(LEADING_LOCANTS, '');
  return AMBIGUOUS_NAMES.some(pattern => pattern.test(letters));
}
