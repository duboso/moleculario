/* Comparison of locant sets (P-14.3.5, P-14.4): the rule of first point of difference. Every stage of
   nomenclature compares locants, so this module depends only on how they are spelled (lexicon.js). */
import { readNitrogenLocant } from './lexicon.js';
/* P-14.3.5: two sets of locants are compared term by term in increasing order of numerical value;
   the first point of difference decides. A missing term ranks after any present one. */
export function compareLocantLists(a, b) {
  for (let i = 0; i < Math.max(a.length, b.length); i++) {
    const d = (a[i] ?? Infinity) - (b[i] ?? Infinity);
    if (d) return d;
  }
  return 0;
}
/* A numbering key is the list of the criteria of a rule, in order of precedence, each a locant list
   (or a list of descriptor ranks); the first criterion that differs decides (P-31.1.4). */
/* A numbering key without its last members, those of the stereodescriptors (numbering.js), and these members; a key
   of one member marks a numbering that is not possible. */
const STEREO_MEMBERS = 3;
export const constitutionKey = key => (key.length > STEREO_MEMBERS ? key.slice(0, -STEREO_MEMBERS) : key),
  configurationKey = key => key.slice(-STEREO_MEMBERS);
export function compareNumberingKeys(a, b) {
  for (let i = 0; i < Math.max(a.length, b.length); i++) {
    const d = compareLocantLists(a[i] ?? [], b[i] ?? []);
    if (d) return d;
  }
  return 0;
}
/* The ways to place groups of `counts` items on the positions 0 to size − 1, each as the positions
   of every group, the lowest positions of the first groups first. */
export function placesOf(counts, size) {
  const choose = (free, count) =>
    count === 0
      ? [[]]
      : free.flatMap((at, k) => choose(free.slice(k + 1), count - 1).map(rest => [at, ...rest]));
  const place = (free, [count, ...others]) =>
    count === undefined
      ? [[]]
      : choose(free, count).flatMap(own =>
          place(
            free.filter(at => !own.includes(at)),
            others
          ).map(rest => [own, ...rest])
        );
  return place(
    Array.from({ length: size }, (_, k) => k),
    counts
  );
}
/* P-14.3.5: italic letter locants are lower than numerals. Nitrogen locants (N, N′, N1, N′3) are
   ordered by their superscript, then their primes (N1, N1, N′1, N2…); other letter locants come
   next, then numerals. */
function comparePrefixLocantTokens(a, b) {
  const key = locant => {
    if (typeof locant === 'number') return { rank: 3, value: locant };
    const text = String(locant).trim(),
      nitrogen = readNitrogenLocant(text);
    if (nitrogen) return { rank: 1, value: (nitrogen.at ?? 0) * 1e6 + nitrogen.primes };
    if (/^[a-z]$/i.test(text)) return { rank: 2, value: text.toUpperCase() };
    if (/^\d+$/.test(text)) return { rank: 3, value: Number(text) };
    return { rank: 2, value: text };
  };
  const left = key(a),
    right = key(b),
    rankDifference = left.rank - right.rank;
  if (rankDifference) return rankDifference;
  if (left.value === right.value) return 0;
  if (typeof left.value === 'number' && typeof right.value === 'number') return left.value - right.value;
  return String(left.value).localeCompare(String(right.value), 'pt');
}
export function comparePrefixLocants(a, b) {
  const left = Array.isArray(a) ? a : [a],
    right = Array.isArray(b) ? b : [b];
  for (let i = 0; i < Math.min(left.length, right.length); i++) {
    const difference = comparePrefixLocantTokens(left[i], right[i]);
    if (difference) return difference;
  }
  return left.length - right.length;
}
/* Whether a name, or the part of one, begins with a locant or an italic letter, joined by a hyphen to what is cited
   before it: 2-metil-1H-indol, 2-metil-s-indaceno. */
export const beginsWithLocant = text => /^(?:[\dλΔ]|a?s-indacen)/.test(text);
