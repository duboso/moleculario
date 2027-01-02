import { IUPAC_COMPLEX_MULTIPLIERS, IUPAC_MULTIPLIERS } from './lexicon.js';
import { isLetteredPair, isPeroxyPair, PEROXY_PAIRS, peroxyInfix } from './peroxy-groups.js';
import { REPLACEMENT_CHALCOGENS } from './replacement-chalcogens.js';
/* Functional replacement (P-15.5, P-67.1.2.3): the infixes of the atoms and groups in place of the oxygen atoms and
   hydroxy groups of an acid, in its adjective, for the acids of carbon and of the other elements. Depends on no
   naming operation. */

/* The infixes, by the element, group or pair of chalcogen atoms in place of the oxygen atom or hydroxy group. */
const INFIXES = Object.freeze({
  ...{ F: 'fluorido', Cl: 'clorido', Br: 'bromido', I: 'iodido', azide: 'azido', cyanide: 'cianido' },
  ...{ isocyanide: 'isocianido', isocyanate: 'isocianatido', isothiocyanate: 'isotiocianatido' },
  ...{ isoselenocyanate: 'isoselenocianatido', isotellurocyanate: 'isotelurocianatido' },
  ...{ cyanate: 'cianatido', thiocyanate: 'tiocianatido' },
  ...{ selenocyanate: 'selenocianatido', tellurocyanate: 'telurocianatido' },
  ...{ amide: 'amido', hydrazide: 'hidrazido', nitride: 'nitrido', imide: 'imido', hydrazone: 'hidrazono' },
  ...Object.fromEntries(PEROXY_PAIRS.map(pair => [pair, peroxyInfix(pair)])),
  ...Object.fromEntries(Object.entries(REPLACEMENT_CHALCOGENS).map(([el, { infix }]) => [el, infix]))
});
const INFIX_KEYS = Object.keys(INFIXES);
/* P-67.1.2.4.1: parentheses enclose an infix modified by a chalcogen prefix: fosforo(tioperoxoico),
   sulfur(isotiocianatídico). */
const ENCLOSED_INFIX = /^(?:iso)?(?:di)?(?:tio|seleno|teluro)(?:.*peroxo|cianatido)$/;
export const infixOf = key => INFIXES[key];
const encloses = key => ENCLOSED_INFIX.test(INFIXES[key]);
/* P-67.1.2.3.5: the adjective of an acid: its infixes in alphabetical order before the ending, an "o"
   before those that begin with a consonant, and their final "o" elided but for tio, seleno,
   teluro and peroxo. The ending is inside the marks of an enclosed infix; `isEnclosed` tells which are. */
export function infixedAdjective(stem, keys, ending, isEnclosed = encloses) {
  const counts = new Map(),
    enclosed = new Set(keys.filter(isEnclosed).map(infixOf));
  for (const infix of keys.map(key => infixOf(key)).sort()) counts.set(infix, (counts.get(infix) ?? 0) + 1);
  if (!counts.size) return stem + ending;
  let name = stem;
  for (const [infix, count] of counts)
    name = enclosed.has(infix)
      ? joined(name, '(' + infix + ')', count > 1 ? IUPAC_COMPLEX_MULTIPLIERS[count] : '')
      : joined(name, infix, count > 1 ? IUPAC_MULTIPLIERS[count] : '');
  const open = name.replace(/\)$/, ''),
    closing = name.slice(open.length);
  // Two "o" do not meet: fosfonotioso (phosphonothious), but fosfonotioico.
  const kept = /(?:tio|seleno|teluro|peroxo)$/.test(open) && !ending.startsWith('o');
  return (kept ? open : open.replace(/o$/, '')) + ending + closing;
}
/* A stem and what follows it: "fosfor" + "amido", "fosfor" + "o" + "clorido", "fosforamido" + "tio",
   "sulfur" + "(isotiocianatido)". */
function joined(name, infix, multiplier) {
  const word = multiplier + infix;
  if (/^\(?[aeiou]/.test(word)) return name.replace(/o$/, '') + word;
  return /[o)]$/.test(name) ? name + word : name + 'o' + word;
}
/* The infixes at the end of a stem, without the vowel of the last one: keys, or null. Their marks are checked by
   writing the name back. */
export function readInfixes(text, isEnclosed = encloses) {
  const read = rest => {
    if (rest === '' || rest === 'o') return [];
    const own = rest.replace(/^\)?o?/, '');
    for (const key of INFIX_KEYS) {
      const enclosed = isEnclosed(key),
        multipliers = enclosed ? IUPAC_COMPLEX_MULTIPLIERS : IUPAC_MULTIPLIERS;
      for (const count of [1, 2, 3]) {
        const word =
          (count > 1 ? multipliers[count] : '') + (enclosed ? '(' : '') + INFIXES[key].slice(0, -1);
        if (!own.startsWith(word)) continue;
        const others = read(own.slice(word.length).replace(/^o\)/, ''));
        if (others) return [...Array(count).fill(key), ...others];
      }
    }
    return null;
  };
  return read(text);
}
/* The atoms of an acid by the chalcogen atoms and peroxy pairs of its infixes: {bearers (the keys of its `places` -OH
   groups and their analogues), atDoubles (the elements of its `doubles` =O groups)}; null when the letters `cited` by the
   name do not tell them. In an ion the atoms without a group are equivalent: the double bonds take the infixes first,
   or the charged atoms when `chargeFirst`. */
export function assignChalcogens(keys, { places, doubles, cited = [], isIon = false, chargeFirst = false }) {
  const pairs = keys.filter(isPeroxyPair),
    chalcogens = keys.filter(key => !isPeroxyPair(key)),
    lettered = cited.filter(isPeroxyPair),
    paired = pairs.map(pair => {
      const at = lettered.findIndex(other => peroxyInfix(other) === peroxyInfix(pair));
      return at < 0 ? (isLetteredPair(pair) ? null : pair) : lettered.splice(at, 1)[0];
    });
  if (doubles < 0 || places < pairs.length || !paired.every(Boolean) || lettered.length) return null;
  const plain = plainBearers(
    cited.filter(key => !isPeroxyPair(key)),
    places - pairs.length
  );
  if (!plain) return null;
  const left = without(chalcogens, plain);
  if (!left || left.length > doubles) return null;
  return {
    bearers: [...paired, ...plain],
    atDoubles: Array.from({ length: doubles }, (_, k) => left[k] ?? 'O')
  };

  function plainBearers(own, count) {
    if (!chalcogens.length) return Array(count).fill('O');
    if (chalcogens.length === count + doubles && new Set(chalcogens).size === 1)
      return Array(count).fill(chalcogens[0]);
    if (own.length === count) return own.slice();
    const rest = without(chalcogens, own),
      untold = count - own.length;
    if (!rest || untold < 0) return null;
    // Every replaced atom is told, or none can be on a double bond.
    if ((own.length && !rest.length) || (!doubles && rest.length <= untold)) return filled(own, rest, untold);
    if (!isIon || !doubles) return null;
    const single = chargeFirst ? rest.slice(0, untold) : rest.slice(doubles);
    return single.length <= untold ? filled(own, single, untold) : null;
  }
}
const filled = (own, rest, count) => [...own, ...rest, ...Array(count - rest.length).fill('O')];
/* The replaced atoms of a list but those of another; null when they are not all there. */
function without(list, others) {
  const rest = list.slice();
  for (const key of others) {
    if (key === 'O') continue;
    const at = rest.indexOf(key);
    if (at < 0) return null;
    rest.splice(at, 1);
  }
  return rest;
}
