/* Help for a name the search cannot read: which stretch of it belongs to no name, what else may be wrong, and the
   nearest names that are read. Every suggestion is a name the reader takes, shown in Portuguese, also when the
   name was typed in English. */
import { MAX_SEARCH_CHARS } from '../constants.js';
import { MORPHEMES, isFusionLetters } from './english-spellings.js';
import { rethrowUnlessRefusal } from './errors.js';
import { ACCENTED_WORDS, GENERAL_WORDS } from './general-names.js';
import { internalSpelling, localizePortugueseSpelling } from './lexicon.js';
import { TRADITIONAL_GROUPS } from './prefixes.js';

const MAX_SUGGESTIONS = 4,
  // The names tried are bounded by number and by time: the answer is awaited by the user.
  MAX_TRIED = 400,
  MAX_TIME = 700,
  ALPHABET = 'aeioutnlrsmcdpfbhvgzxqjky';
const WORDS = new Set([
    ...MORPHEMES.keys(),
    ...GENERAL_WORDS,
    ...TRADITIONAL_GROUPS,
    'acetoxi',
    // Of the hydrates.
    ...['hidratado', 'hidratada', 'agua', 'mono', 'hemi', 'sesqui'],
    ...['acido', 'anidrido', 'dianidrido', 'carbo', 'aceto'],
    // Class words of acids and their derivatives (diamida dicarbônica).
    ...['carbonico', 'carbonica', 'fosforica', 'sulfurica', 'fosfonica', 'fosfinica', 'hipocloroso']
  ]),
  // Words by themselves, never a part of another.
  JOINING = new Set(['de', 'e', 'n', 'ion']),
  ENGLISH_WORDS = new Set([
    ...MORPHEMES.values(),
    'acid',
    'hydrate',
    'anhydride',
    'ether',
    'ketone',
    'alcohol'
  ]),
  MARKS = { '(': ')', '[': ']', '{': '}' };

/* Text with one plain lower-case letter for each character, so that positions are kept. */
const plain = text => [...text].map(c => c.normalize('NFD')[0].toLowerCase()).join('');
/* The end of each prefix of `run` that divides into `words`, or the start of each such suffix. */
function reach(run, words) {
  const ends = [true],
    longest = 24;
  for (let end = 1; end <= run.length; end++) {
    ends[end] = false;
    for (let start = Math.max(0, end - longest); start < end && !ends[end]; start++)
      ends[end] = ends[start] && words.has(run.slice(start, end));
  }
  return ends;
}
const divides = (run, words) => {
  const spelling = internalSpelling(run);
  if (JOINING.has(run)) return true;
  return reach(run, words).at(-1) || (spelling !== run && reach(spelling, words)[spelling.length]);
};
/* The runs of letters of a name that belong to no name, [{start, end, run}]. */
function unknownRuns(text, words) {
  const runs = [];
  for (const { 0: run, index: start } of text.matchAll(/[a-z]+/g)) {
    const end = start + run.length,
      mark = /[[:,\d]$/.test(text.slice(0, start)) || /^[\]:,]/.test(text.slice(end));
    // A lone letter is a locant or a descriptor, but not after a locant: prop-1-en-2-l.
    const lone =
      run.length === 1 && !(/\d-$/.test(text.slice(0, start)) && /^(?:$|[)\]}])/.test(text.slice(end)));
    if (lone || (mark && isFusionLetters(run)) || divides(run, words)) continue;
    runs.push({ start, end, run });
  }
  return runs;
}
/* Whether a name can be shown as it is; one with an English word gives place to the preferred name. */
const isPortuguese = name => !unknownRuns(plain(name), WORDS).length;
/* The piece of an unknown run between the longest beginning and the longest end that are known. */
function unknownPiece({ start, end, run }, words) {
  const ends = reach(run, words);
  let from = ends.lastIndexOf(true),
    to = run.length;
  for (let at = from + 1; at < run.length; at++)
    if (reach(run.slice(at), words).at(-1)) {
      to = at;
      break;
    }
  // One or two letters say little: the element before them is shown too. Nor are they left out at the ends.
  if (to - from < 3) {
    let before = from - 1;
    while (before > 0 && !(ends[before] && words.has(run.slice(before, from)))) before--;
    from = Math.max(before, 0);
  }
  return { start: from < 3 ? start : start + from, end: run.length - to < 3 ? end : start + to };
}
/* The place of a mark without its pair, or -1. */
function unpairedMark(text) {
  const open = [];
  for (let at = 0; at < text.length; at++) {
    if (MARKS[text[at]]) open.push(at);
    else if (')]}'.includes(text[at])) {
      if (!open.length || MARKS[text[open.at(-1)]] !== text[at]) return at;
      open.pop();
    }
  }
  return open.length ? open[0] : -1;
}

/* The runs at one slip of the fingers from `run`, the likeliest first: a letter missing, two exchanged, one too
   many, one for another. */
function* slips(run) {
  for (let at = 0; at <= run.length; at++)
    for (const letter of ALPHABET) yield run.slice(0, at) + letter + run.slice(at);
  for (let at = 0; at + 1 < run.length; at++)
    if (run[at] !== run[at + 1]) yield run.slice(0, at) + run[at + 1] + run[at] + run.slice(at + 2);
  for (let at = 0; at < run.length; at++) yield run.slice(0, at) + run.slice(at + 1);
  for (let at = 0; at < run.length; at++)
    for (const letter of ALPHABET)
      if (letter !== run[at]) yield run.slice(0, at) + letter + run.slice(at + 1);
}
const knownSlips = (run, words) => [...new Set(slips(run))].filter(other => divides(other, words));
/* The name with each unknown run put right in every way known. */
function correctedRuns(text, runs, words) {
  let names = [text];
  for (const { start, end, run } of [...runs].reverse()) {
    const known = knownSlips(run, words).slice(0, runs.length > 1 ? 12 : MAX_TRIED);
    names = names.flatMap(name => known.map(other => name.slice(0, start) + other + name.slice(end)));
    if (names.length > MAX_TRIED) names.length = MAX_TRIED;
  }
  return names;
}
/* The name with one mark, hyphen or comma more, less or changed. */
function* correctedMarks(text, unpaired) {
  for (let at = 0; at < text.length; at++)
    if (/[^a-z\d]/i.test(text[at])) {
      yield text.slice(0, at) + text.slice(at + 1);
      if (/[\s.;]/.test(text[at]))
        for (const mark of '-,') yield text.slice(0, at) + mark + text.slice(at + 1);
    }
  for (let at = 1; at <= text.length; at++) {
    // Only an enclosing mark is lacking between two letters.
    if (!unpaired && /\p{L}\p{L}/u.test(text.slice(at - 1, at + 1))) continue;
    for (const mark of unpaired ? ')(][' : '-,') yield text.slice(0, at) + mark + text.slice(at);
  }
}
/* The name with an ending or the class word it lacks. */
function* completed(text) {
  if (/ic[oa]\)*$/.test(text) && !/[aá]cido|anidrido/i.test(text)) yield 'ácido ' + text;
  for (const ending of ['o', 'a', 'eno', 'no']) yield text + ending;
}

/* {message, start, end, suggestions} for a name that is not read: `start` and `end` give the stretch at fault, null
   when it is not one. With `label`, the suggestions are the molecules that the name fits, to choose from. `readName` gives the structure of a name or null, `nameOf` the name of a structure. */
export function explainUnreadName(name, { readName, nameOf }) {
  const typed = name.normalize('NFC').slice(0, MAX_SEARCH_CHARS),
    text = plain(typed),
    limit = performance.now() + MAX_TIME;
  let tried = 0,
    refusal = null;
  const read = candidate => {
    try {
      return readName(candidate);
    } catch (error) {
      rethrowUnlessRefusal(error);
      return null;
    }
  };
  try {
    readName(typed);
  } catch (error) {
    rethrowUnlessRefusal(error);
    refusal = error.message;
    if (error.structures.length) {
      // The name is right, but fits more than one molecule, or lacks a charge: each one by its own name.
      const names = error.structures.map(nameOf);
      if (names.every(Boolean))
        return {
          message: refusal,
          label: names.length > 1 ? 'Escolha uma:' : 'Você quis dizer:',
          start: null,
          end: null,
          suggestions: names.sort()
        };
    }
  }
  const cisTrans = /^(?:acido )?(?:cis|trans)-/.test(text);
  const portuguese = unknownRuns(text, WORDS),
    englishRuns = unknownRuns(text, ENGLISH_WORDS),
    unknownLetters = (runs, words) =>
      runs.reduce((sum, run) => {
        const { start, end } = unknownPiece(run, words);
        return sum + end - start;
      }, 0),
    english = unknownLetters(englishRuns, ENGLISH_WORDS) < unknownLetters(portuguese, WORDS),
    runs = english ? englishRuns : portuguese,
    words = english ? ENGLISH_WORDS : WORDS;

  const suggestions = new Map(),
    suggest = candidates => {
      for (const candidate of candidates) {
        if (suggestions.size >= MAX_SUGGESTIONS || tried >= MAX_TRIED || performance.now() > limit) return;
        if (unpairedMark(candidate) >= 0) continue;
        tried++;
        const acid = /ic[oa]$/.test(candidate) && !/[aá]cido|anidrido/i.test(candidate),
          graph = read(candidate) ?? (acid ? read('ácido ' + candidate) : null),
          preferred = graph && nameOf(graph);
        // One spelling of each molecule.
        if (preferred && !suggestions.has(preferred))
          suggestions.set(preferred, isPortuguese(candidate) ? written(candidate) : preferred);
      }
    },
    result = (message, place = null) => ({
      message,
      start: place?.start ?? null,
      end: place?.end ?? null,
      suggestions: [...suggestions.values()]
    });

  if (runs.length) {
    if (runs.length <= 3) suggest(correctedRuns(typed, runs, words));
    // A stretch may look nearer to the other language.
    const [others, otherWords] = english ? [portuguese, WORDS] : [englishRuns, ENGLISH_WORDS];
    if (!suggestions.size && others.length && others.length <= 3)
      suggest(correctedRuns(typed, others, otherWords));
    return result(
      'Este trecho não faz parte de nenhum nome que o app conhece.',
      unknownPiece(runs[0], words)
    );
  }
  const mark = unpairedMark(text);
  if (mark >= 0) {
    suggest(correctedMarks(typed, true));
    const pair = MARKS[text[mark]] ? 'Falta fechar' : 'Falta abrir';
    return result(`${pair} o sinal “${text[mark]}”.`, { start: mark, end: mark + 1 });
  }
  suggest(completed(typed));
  suggest(correctedMarks(typed, false));
  if (/ic[oa]$/.test(text)) {
    const last = /[a-z]+$/.exec(text);
    suggest(correctedRuns(typed, [{ start: last.index, end: text.length, run: last[0] }], words));
  }
  if (suggestions.size) return result(refusal ?? 'Falta ou sobra algo neste nome.');
  if (refusal) return result(refusal);
  if (cisTrans)
    return result(
      'O app só lê cis e trans em uma ligação dupla com um hidrogênio de cada lado, ou em um anel com um grupo em cada um de dois átomos.'
    );
  const locant = faultyLocant(typed, read);
  if (locant)
    return result(
      `O número ${text.slice(locant.start, locant.end)} não serve nesta posição do nome.`,
      locant
    );
  if (lacksLocants(typed, read)) return result('Faltam os números que dizem em que átomos ficam os grupos.');
  // The slip may have given another known word: butao for butano.
  for (const { 0: run, index: start } of text.matchAll(/[a-z]{3,}/g))
    suggest(correctedRuns(typed, [{ start, end: start + run.length, run }], words));
  return result(
    'Cada parte deste nome é conhecida, mas o app não consegue lê-las juntas. Confira a ordem, os números e o final.'
  );
}
/* The only locant that, put in another place, lets the name be read; null when there is none or more than one. */
function faultyLocant(text, read) {
  const places = [];
  for (const { 0: digits, index: start } of text.matchAll(/(?<![[\d.^])\d+(?=[a-z]?[,-])/g)) {
    const end = start + digits.length;
    for (let other = 1; other <= 6; other++)
      if (String(other) !== digits && read(text.slice(0, start) + other + text.slice(end))) {
        places.push({ start, end });
        break;
      }
  }
  return places.length === 1 ? places[0] : null;
}
const lacksLocants = (text, read) =>
  !/\d/.test(text) && ['2-', '2,2-', '2,3-', '2,2,3-'].some(list => read(list + text));
/* A corrected name in the written spelling: accents and class words. */
function written(name) {
  const spelled = localizePortugueseSpelling(
    name.replace(/\p{L}+/gu, word => ACCENTED_WORDS.get(word) ?? word).replace(/ilico\b/g, 'ílico')
  );
  return /ic[oa]$/.test(spelled) && !/ácido|anidrido|éter|álcool/.test(spelled)
    ? 'ácido ' + spelled
    : spelled;
}
