import { CHALCOGENS } from '../elements.js';
import { REPLACEMENT_CHALCOGENS } from './replacement-chalcogens.js';
/* P-65.1.5.3, P-67.1.2.3.1: the groups of two chalcogen atoms in place of the -O- of an acid group, as pairs of
   elements from the central atom on: 'O-O' (-OOH), 'O-S' (-O-SH), 'S-O' (-S-OH), 'S-S'. Depends on no naming
   operation. */
export const PEROXY_PAIRS = Object.freeze(
  CHALCOGENS.flatMap(first => CHALCOGENS.map(second => first + '-' + second))
);
export const isPeroxyPair = key => key.includes('-');
/* The infix of a pair: peroxo, tioperoxo, ditioperoxo, selenotioperoxo. */
export function peroxyInfix(pair) {
  const replaced = pair
    .split('-')
    .filter(element => element !== 'O')
    .map(element => REPLACEMENT_CHALCOGENS[element].infix)
    .sort();
  return (
    (replaced.length === 2 && replaced[0] === replaced[1] ? 'di' + replaced[0] : replaced.join('')) + 'peroxo'
  );
}
/* The letters that tell a pair from its reverse: 'OS' (ácido OS-fosforo(tioperoxoico)). */
export const peroxyLetters = pair => pair.replace('-', '');
/* Whether the infix leaves the order of the two atoms untold. */
export const isLetteredPair = pair => isPeroxyPair(pair) && new Set(pair.split('-')).size > 1;
const PAIR_OF_LETTERS = new Map(PEROXY_PAIRS.map(pair => [peroxyLetters(pair).toLowerCase(), pair]));
/* The pair spelled by letters, in any case, or null. */
export const pairOfLetters = letters => PAIR_OF_LETTERS.get(letters.toLowerCase()) ?? null;
/* The letters of one acid group in a name: an element or a pair, the longest first. */
export const GROUP_LETTERS = [...PEROXY_PAIRS.map(peroxyLetters), ...CHALCOGENS]
  .sort((a, b) => b.length - a.length)
  .join('|');
/* The atom or pair that such letters mean. */
export const groupOfLetters = letters =>
  CHALCOGENS.find(element => element.toLowerCase() === letters.toLowerCase()) ?? pairOfLetters(letters);
/* The order in which the letters of a name are cited. */
export const compareGroupLetters = (a, b) => {
  const rank = key => key.split('-').map(element => CHALCOGENS.indexOf(element)),
    [first, second] = [rank(a), rank(b)];
  return first[0] - second[0] || (first[1] ?? -1) - (second[1] ?? -1);
};
/* Whether chalcogen atoms of different elements are in the double bonds and the single ones of an acid. */
const areUnlike = (keys, atDoubles) =>
  new Set([...atDoubles, ...keys.filter(key => !isPeroxyPair(key))]).size > 1;
/* P-65.6.3.3.1, P-67.1.3.2: whether the organyl groups of an ester take the letters of their atoms, by the groups of the
   acid, as in lettersOfAcid: where these differ, or only the infix of a pair would tell its atoms. `alike` when every
   group has the same organyl (carbonoperoxoato de dimetila). */
export const estersTakeLetters = (keys, atDoubles, alike) =>
  areUnlike(keys, atDoubles) ||
  keys.some(isLetteredPair) ||
  (!alike && keys.some(isPeroxyPair) && new Set(keys).size > 1);
/* P-65.2.1.2, P-67.1.2.4.1: the letters that an acid cites, in their order, by its groups with a hydrogen atom and the
   chalcogen atoms of its double bonds: those of the pairs, and the others where the infixes do not tell which atoms are
   replaced. Where every =O is left they are those of the replaced atoms: ácido S-sulfurotioico, S-carbonotioico. */
export function lettersOfAcid(keys, atDoubles) {
  const told = !areUnlike(keys, atDoubles);
  return keys
    .filter(
      key =>
        isLetteredPair(key) ||
        (!told &&
          atDoubles.length &&
          (atDoubles.some(at => at !== 'O') || (key !== 'O' && !isPeroxyPair(key))))
    )
    .sort(compareGroupLetters);
}
