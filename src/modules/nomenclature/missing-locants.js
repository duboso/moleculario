/* A name without the locants it needs (cloropropano, butanol, pentadieno), written with each set of locants that it
   could have, for the suggestions of name-help.js. Only names of simple prefixes, one parent and its endings are
   completed; which of them name a structure is for the reader to say. */
import { norm } from '../constants.js';
import { IUPAC_STEMS, normalizeEnglishIUPACName } from './lexicon.js';
import { IUPAC_PREFIXES, LONGEST_PREFIX_SPELLING } from './prefix-spellings.js';

const COUNTS = { di: 2, tri: 3, tetra: 4, penta: 5, hexa: 6 },
  MULTIPLIER = Object.keys(COUNTS).join('|'),
  // The highest locant tried on a parent that is not a chain or ring of known size.
  MAX_LOCANT = 8,
  SUFFIXES =
    'ol|ona|amina|imina|tiol|selenol|carboxilico|carboxilato|carboxamida|carbonitrila|carbaldeido|sulfonico|sulfonato|sulfonamida',
  // An ending needs its locant after the name of a hydride: butan-2-ol, butano-1,2-diol; phenol has its own name.
  ENDING = new RegExp(`^(?!fenol$)(.*(?:an|en|in)o?)(${MULTIPLIER})?(${SUFFIXES})$`),
  STEMS = Object.entries(IUPAC_STEMS).sort((a, b) => b[1].length - a[1].length),
  STEM = STEMS.map(([, stem]) => stem).join('|'),
  SIZED = new RegExp(`^(?:ciclo)?(${STEM})(?=a?(?:-|an|en|in|di|tri))`),
  UNSATURATED = new RegExp(`^((?:ciclo)?(?:${STEM}))(?:(a)(${MULTIPLIER}))?(en|in)(?![a-z]*il)`);

/* The prefix without locant that begins `text`: {length, count, name}, the longest one; null for none. */
function prefixAt(text) {
  for (const multiplier of [new RegExp(`^(?:${MULTIPLIER})`).exec(text)?.[0], '']) {
    if (multiplier === undefined) continue;
    const rest = text.slice(multiplier.length);
    for (let length = Math.min(LONGEST_PREFIX_SPELLING, rest.length - 3); length > 2; length--) {
      const name =
        Object.hasOwn(IUPAC_PREFIXES, rest.slice(0, length)) && IUPAC_PREFIXES[rest.slice(0, length)];
      if (name)
        return {
          length: multiplier.length + length,
          count: COUNTS[multiplier] ?? 1,
          name: multiplier + name
        };
    }
  }
  return null;
}
/* The word as a list of texts and of places without locants, {count, before, after, distinct}: `before` and `after`,
   the texts around the locants, which are different if `distinct`; `size`, the highest locant to try, that of the chain or ring. */
function piecesOf(word) {
  const pieces = [];
  let rest = word;
  for (;;) {
    const located = /^-?\d[\d,]*-/.exec(rest)?.[0] ?? '',
      prefix = prefixAt(rest.slice(located.length).replace(/^-/, ''));
    if (!prefix) break;
    rest = rest.slice(located.length).replace(/^-/, '').slice(prefix.length);
    if (located) pieces.push(located + prefix.name);
    else pieces.push({ count: prefix.count, before: pieces.length ? '-' : '', after: '-' + prefix.name });
  }
  const size = SIZED.exec(rest)?.[1],
    ending = ENDING.exec(rest),
    body = ending ? ending[1] : rest,
    unsaturated = UNSATURATED.exec(body);
  if (unsaturated) {
    const [all, stem, vowel = '', multiplier = '', bond] = unsaturated;
    pieces.push(stem + vowel, {
      count: COUNTS[multiplier] ?? 1,
      before: '-',
      after: '-' + multiplier + bond,
      distinct: true
    });
    pieces.push(body.slice(all.length));
  } else pieces.push(body);
  if (ending)
    pieces.push({
      count: COUNTS[ending[2]] ?? 1,
      before: '-',
      after: '-' + (ending[2] ?? '') + ending[3],
      distinct: true
    });
  return { pieces, size: size ? +STEMS.find(([, stem]) => stem === size)[0] : MAX_LOCANT };
}
/* The lists of `count` locants up to `most`, in order; without equal ones if `distinct`. */
function* locantLists(count, most, distinct, from = 1) {
  for (let first = from; first <= most; first++)
    if (count === 1) yield [first];
    else
      for (const rest of locantLists(count - 1, most, distinct, distinct ? first + 1 : first))
        yield [first, ...rest];
}
/* The names that `name` could be, the lowest locants first and, among them, those of the last endings. */
export function* withMissingLocants(name) {
  const [, opening = '', main, closing = ''] =
      /^([aá]cido )?(\S+?)( acid| de .+)?$/i.exec(name.normalize('NFC')) ?? [],
    acid = opening || closing.toLowerCase() === ' acid' ? 'ácido ' : '',
    after = closing.toLowerCase() === ' acid' ? '' : closing;
  if (!main) return;
  const { pieces, size } = piecesOf(normalizeEnglishIUPACName(norm(main)).replace(/ic$/, 'ico')),
    places = pieces.filter(piece => typeof piece !== 'string').reverse();
  if (!places.length) return;
  yield* filled(new Map());

  function* filled(locants) {
    const place = places[locants.size];
    if (!place) {
      yield (
        acid +
        pieces
          .map(piece =>
            locants.has(piece) ? piece.before + locants.get(piece).join(',') + piece.after : piece
          )
          .join('') +
        after
      );
      return;
    }
    for (const list of locantLists(place.count, size, place.distinct))
      yield* filled(new Map([...locants, [place, list]]));
  }
}
