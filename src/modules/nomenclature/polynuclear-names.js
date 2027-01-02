import { superscriptDigits, IUPAC_COMPLEX_MULTIPLIERS, IUPAC_MULTIPLIERS } from './lexicon.js';
import { comparePrefixNames } from './name-tree.js';
import { compareGroupLetters, isPeroxyPair, peroxyLetters } from './peroxy-groups.js';
import { infixOf } from './replacement-infixes.js';
import { HALIDE_WORDS } from './acyl-halide-groups.js';
import { CYANATES } from './oxoacid-centers.js';
/* P-67.1.2.3.3, P-67.1.2.3.4, P-67.2.2: the replacement prefixes of the polynuclear acids, and the words of the halides,
   amides and hydrazides, with their locants, written and read. Depends on no naming operation. */

/* The prefix of a group or atom: cloro, ciano, isocianato, amido, imido, tio, ditioperoxi. */
const prefixOf = key =>
  isPeroxyPair(key)
    ? infixOf(key).replace(/o$/, 'i')
    : key === 'amide' || key === 'hydrazide' || key === 'imide' || key === 'azide'
      ? infixOf(key)
      : infixOf(key).replace(/ido$/, 'o');
const CHALCOGEN_KEYS = ['S', 'Se', 'Te'],
  WORDS = new Map(
    [
      ...['O-O', 'O-S', 'O-Se', 'O-Te', 'S-S', 'S-Se', 'S-Te', 'Se-Se', 'Se-Te', 'Te-Te', ...CHALCOGEN_KEYS],
      ...[
        ...Object.keys(HALIDE_WORDS),
        ...Object.values(CYANATES),
        'amide',
        'hydrazide',
        'imide',
        'hydrazone'
      ]
    ].map(key => [prefixOf(key), key])
  ),
  LONGEST_FIRST = [...WORDS.keys()].sort((a, b) => b.length - a.length),
  // P-67.1.2.4.1: parentheses enclose what a chalcogen prefix modifies.
  isEnclosed = word => /^(?:di)?(?:tio|seleno|teluro|iso(?:tio|seleno|teluro))./.test(word);
/* The replacement prefixes [{key, loc}] in alphabetical order, with their locants when they have them:
   2-seleno-1,1,3-tritio, diimido. */
export function writeReplacements(replaced) {
  const groups = new Map();
  for (const { key, loc } of replaced) {
    const word = prefixOf(key);
    groups.set(word, [...(groups.get(word) ?? []), loc]);
  }
  return [...groups]
    .sort(([a], [b]) => comparePrefixNames(a, b))
    .map(([word, locants]) => {
      const cited = locants.filter(loc => loc !== null).sort((a, b) => a - b),
        multiplier = (isEnclosed(word) ? IUPAC_COMPLEX_MULTIPLIERS : IUPAC_MULTIPLIERS)[locants.length] ?? '';
      return (
        (cited.length ? cited.join(',') + '-' : '') +
        (locants.length > 1 ? multiplier : '') +
        (isEnclosed(word) ? '(' + word + ')' : word)
      );
    })
    .reduce((text, part) => text + (text && /^\d/.test(part) ? '-' : '') + part, '');
}
/* The replacement prefixes at the end of a text: {replaced: [{key, loc}], rest}. */
export function readReplacements(text) {
  const replaced = [];
  let rest = text;
  for (let part; (part = lastPart(rest));) {
    replaced.unshift(...part.replaced);
    rest = part.rest;
  }
  const written = writeReplacements(replaced);
  // The prefixes are written back so that only one spelling is read.
  return text === rest + written || text === rest + '-' + written ? { replaced, rest } : null;
}
function lastPart(text) {
  for (const word of LONGEST_FIRST) {
    const own = isEnclosed(word) ? '(' + word + ')' : word;
    if (!text.endsWith(own)) continue;
    const before = text.slice(0, -own.length),
      multipliers = Object.entries(isEnclosed(word) ? IUPAC_COMPLEX_MULTIPLIERS : IUPAC_MULTIPLIERS)
        .filter(([count, multiplier]) => +count > 1 && before.endsWith(multiplier))
        .sort(([, a], [, b]) => b.length - a.length);
    for (const [count, multiplier] of [...multipliers, [1, '']]) {
      const head = before.slice(0, before.length - multiplier.length),
        [, rest = head, cited] = /^(|.*-)((?:\d+,)*\d+)-$/.exec(head) ?? [],
        locants = cited?.split(',').map(Number);
      if (locants && locants.length !== +count) continue;
      return {
        replaced: Array.from({ length: +count }, (_, k) => ({
          key: WORDS.get(word),
          loc: locants?.[k] ?? null
        })),
        rest: cited ? rest.replace(/-$/, '') : head
      };
    }
  }
  return null;
}
/* P-67.2.2.2: the letters of acid groups with the locants of their central atoms as superscripts: O¹,S³. */
export const writeLocatedLetters = letters =>
  letters
    .slice()
    .sort((a, b) => compareGroupLetters(a.key, b.key) || a.loc - b.loc)
    .map(({ key, loc }) => peroxyLetters(key) + (loc === null ? '' : superscriptDigits(loc)))
    .join(',');
