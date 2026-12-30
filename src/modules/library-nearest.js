// Os nomes comuns num texto digitado, ou os mais parecidos com ele, para a ajuda da busca: "cafína" → "cafeína".
import { norm } from './constants.js';
import { COMMON_NAMES, IUPAC_TO_NAME, NAME_TO_IUPAC } from './library.js';

const MAX_NAMES = 3;

/* Número de letras trocadas, a mais, a menos ou invertidas entre dois textos (Damerau, 1964;
   referência completa nos créditos); Infinity se passar de `limit`. */
export function slipsBetween(a, b, limit) {
  if (Math.abs(a.length - b.length) > limit) return Infinity;
  let older = [],
    previous = Array.from({ length: b.length + 1 }, (_, j) => j);
  for (let i = 1; i <= a.length; i++) {
    const row = [i];
    for (let j = 1; j <= b.length; j++) {
      const same = a[i - 1] === b[j - 1];
      row[j] = Math.min(previous[j] + 1, row[j - 1] + 1, previous[j - 1] + (same ? 0 : 1));
      if (i > 1 && j > 1 && a[i - 1] === b[j - 2] && a[i - 2] === b[j - 1])
        row[j] = Math.min(row[j], older[j - 2] + 1);
    }
    if (Math.min(...row) > limit) return Infinity;
    [older, previous] = [previous, row];
  }
  return previous[b.length];
}
/* Os nomes da biblioteca a até um erro de digitação (dois, nos nomes longos) de `text`, sempre em português: um nome em
   inglês parecido dá o nome comum da molécula. */
export function nearestCommonNames(text) {
  const typed = norm(text),
    limit = typed.length < 4 ? 0 : typed.length < 8 ? 1 : 2;
  if (!limit) return [];
  const found = Object.keys(NAME_TO_IUPAC)
    .map(name => ({ name, slips: slipsBetween(typed, name, limit) }))
    .filter(({ slips }) => slips <= limit)
    .sort((a, b) => a.slips - b.slips)
    .map(({ name }) => COMMON_NAMES[name] ?? IUPAC_TO_NAME[norm(NAME_TO_IUPAC[name])] ?? NAME_TO_IUPAC[name]);
  return [...new Set(found)].slice(0, MAX_NAMES);
}
/* O nome comum mais longo que ocupa palavras inteiras de um texto de mais de uma palavra, { name, start, end }, ou null:
   "cafeína" em "cafeína verde". */
export function commonNameIn(text) {
  const words = [...text.matchAll(/\S+/g)].map(({ 0: word, index }) => ({
    start: index,
    end: index + word.length
  }));
  for (let count = words.length - 1; count > 0; count--)
    for (let first = 0; first + count <= words.length; first++) {
      const { start } = words[first],
        { end } = words[first + count - 1],
        name = COMMON_NAMES[norm(text.slice(start, end))];
      if (name) return { name, start, end };
    }
  return null;
}
