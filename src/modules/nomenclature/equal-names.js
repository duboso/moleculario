// The names one structure gets from the drawings or the parents that no rule on the structure tells apart: those of an ion
// whose charge may be on several atoms, or of two groups alike. They differ in their locants, which decide.
import { compareNumberingKeys } from './locants.js';
const ONE = String.raw`(?:\d+[a-z]?|N)′*`,
  LOCANTS = new RegExp(String.raw`(?<![\p{L}\d′^])${ONE}(?:,${ONE})*(?=-)`, 'gu'),
  INDICATED = /(\d+[a-z]?′*)H(?![\p{L}])/gu,
  VALENCE = /(?<=io-)[\d,]+(?=-(?:di-?|tri)?il)/gu,
  CATION = /(?<=-)[\d,]+(?=-(?:di|tri|tetra|bis|tris)?\(?io(?![\p{L}]))/gu,
  HYDRO = /[\d,a-z]+(?=-(?:di|tetra|hexa|octa|deca)-?hidro)/gu,
  DESCRIPTORS = /\((?:(?:\d+[a-z]?′*)?[RSrsEZ],?)+\)-?/g;
/* A locant as a number: the letters before the numerals (P-14.3.5), 4 before 4a before 5, 3 before 3′. */
function valueOf(locant) {
  const primes = (locant.match(/′/g) ?? []).length / 1000,
    [, digits, letter] = /^(\d*)([a-z]?)/.exec(locant);
  return digits ? +digits + (letter ? (letter.charCodeAt(0) - 96) / 100 : 0) + primes : primes - 1;
}
const listed = (name, pattern) => (name.match(pattern) ?? []).flatMap(set => set.split(',').map(valueOf)),
  sorted = list => list.slice().sort((a, b) => a - b);
/* P-31.1.4: indicated hydrogen, the free valence of a cationic prefix (P-73.6), the cationic centers, hydro prefixes, then
   all the locants together and in the order of citation. */
function locantKey(name) {
  const text = name.replace(DESCRIPTORS, ''),
    all = listed(text, LOCANTS);
  return [
    sorted((text.match(INDICATED) ?? []).map(found => valueOf(found.slice(0, -1)))),
    sorted(listed(text, VALENCE)),
    sorted(listed(text, CATION)),
    sorted(listed(text, HYDRO)),
    sorted(all),
    all
  ];
}
/* The name with the lowest locants, or null without any. A cation "-ílio" of the lambda convention (P-73.3), on a fusion
   atom, comes after those of "-io"; the first is kept when all of them are such. */
export function lowestName(names) {
  const found = [...new Set(names.filter(Boolean))],
    plain = found.filter(name => !/λ.*ilio/.test(name));
  if (!plain.length) return found[0] ?? null;
  const [first] = plain
    .map(name => ({ name, key: locantKey(name) }))
    .sort((a, b) => compareNumberingKeys(a.key, b.key) || (a.name < b.name ? -1 : 1));
  return first.name;
}
