/* The prefixes of a name that are not in the run before its parent hydride: those with the locants of the suffix
   nitrogen atoms (N,N-dimetil…), and the organyl words of an ester (… de 1-etila e 4-metila). */
import { IUPAC_PREFIXES, LONGEST_PREFIX_SPELLING } from './prefix-spellings.js';
import {
  NITROGEN_POSITION_PATTERN,
  LOCANT_PATTERN,
  readNitrogenLocant,
  nitrogenLocant,
  IUPAC_COMPLEX_MULTIPLIERS,
  IUPAC_MULTIPLIERS,
  internalSpelling,
  acidOfAnion,
  readLocant,
  normalizeEnclosingMarks
} from './lexicon.js';
import { protectStereodescriptors } from './stereodescriptors.js';
import {
  isLongAlkylPrefix,
  MULTIPLIER_COUNTS,
  MULTIPLIERS_BY_LENGTH,
  readPrefixTree,
  recognizedPrefixName,
  requirePrefixTree
} from './prefixes.js';
import { hasIsotopeToken } from './isotopes.js';
import { HALIDE_WORDS } from './acyl-halide-groups.js';
import { GROUP_LETTERS, groupOfLetters } from './peroxy-groups.js';
import { norm } from '../constants.js';
/* The longest known spelling of a prefix that `text` has at `at`, or undefined. */
function prefixSpellingAt(text, at) {
  for (let length = Math.min(LONGEST_PREFIX_SPELLING, text.length - at); length > 0; length--) {
    const spelling = text.slice(at, at + length);
    if (Object.hasOwn(IUPAC_PREFIXES, spelling)) return spelling;
  }
  return undefined;
}
const ANY_LOCANT = `(?:n${NITROGEN_POSITION_PATTERN}|${LOCANT_PATTERN})`;
const isNitrogenLocantText = text => readNitrogenLocant(text) !== null;
/* The prefixes of `text` with the locants N, N′…, as trees, and the rest of it:
   {nitrogen: [{loc, prefix}], rest}; null when they cannot be read. */
export function readNitrogenPrefixes(text, parseName) {
  const extracted = extractNitrogenLocatedPrefixes(text, parseName);
  return (
    extracted && {
      rest: extracted.rest,
      nitrogen: extracted.nitrogen.map(({ loc, name }) => ({
        loc,
        prefix: requirePrefixTree(name, parseName)
      }))
    }
  );
}
/* Takes the prefixes located at a suffix nitrogen (N, N′, N1…) out of a name, leaving the carbon-located ones in place.
   A compound prefix is read from its enclosing marks, a simple one by the longest known spelling
   (P-16.5.1); a multiplier must match the number of locants (P-16.3). */
export function extractNitrogenLocatedPrefixes(name, parseName) {
  const locantSet = new RegExp(`(^|-)(${ANY_LOCANT}(?:,${ANY_LOCANT})*)-`, 'g'),
    nitrogen = [];
  let rest = name,
    match;
  while ((match = locantSet.exec(rest))) {
    const locants = match[2].split(',');
    if (!locants.some(isNitrogenLocantText)) continue;
    // A locant inside an enclosed prefix belongs to that prefix ((2-cloro-N,N-dimetiletan-1-
    // aminioil)acetato), not to the parent.
    const before = rest.slice(0, match.index);
    if ((before.match(/\(/g) ?? []).length !== (before.match(/\)/g) ?? []).length) continue;
    let at = match.index + match[0].length;
    const multiplier =
      MULTIPLIERS_BY_LENGTH.find(
        candidate =>
          MULTIPLIER_COUNTS[candidate] === locants.length &&
          rest.startsWith(candidate, at) &&
          (rest[at + candidate.length] === '(' || prefixSpellingAt(rest, at + candidate.length) !== undefined)
      ) || '';
    const count = multiplier ? MULTIPLIER_COUNTS[multiplier] : 1;
    at += multiplier.length;
    let substituent, end;
    if (rest[at] === '(') {
      let depth = 0;
      for (end = at; end < rest.length; end++) {
        if (rest[end] === '(') depth++;
        else if (rest[end] === ')' && !--depth) break;
      }
      if (end >= rest.length) return null;
      substituent = recognizedPrefixName(rest.slice(at + 1, end), parseName);
      end++;
    } else {
      // One with an isotope descriptor: N-(²H₃)metil.
      const mark = hasIsotopeToken(rest[at] ?? '') ? rest[at] : '',
        spelling = prefixSpellingAt(rest, at + mark.length);
      substituent = spelling ? mark + IUPAC_PREFIXES[spelling] : null;
      end = at + mark.length + (spelling || '').length;
    }
    // Prefixes outside this grammar (N-acyl, for instance) are left for the rules that read them.
    if (!substituent) continue;
    // Several locants before one group: that of a multiplicative name (N,N′-metilenodiacetamida).
    if (!multiplier && locants.length > 1) continue;
    if (locants.length !== count) return null;
    for (const locant of locants)
      if (isNitrogenLocantText(locant)) {
        const { at, primes } = readNitrogenLocant(locant);
        nitrogen.push({ loc: nitrogenLocant(at, primes), name: substituent });
      }
    const carbonLocants = locants.filter(locant => !isNitrogenLocantText(locant));
    const kept = carbonLocants.length
      ? match[1] +
        carbonLocants.join(',') +
        '-' +
        (carbonLocants.length > 1
          ? (IUPAC_COMPLEX_MULTIPLIERS[count] === multiplier ? IUPAC_COMPLEX_MULTIPLIERS : IUPAC_MULTIPLIERS)[
              carbonLocants.length
            ]
          : '') +
        rest.slice(at, end)
      : match[1];
    rest = rest.slice(0, match.index) + kept + rest.slice(end);
    locantSet.lastIndex = match.index + kept.length;
  }
  return { rest: rest.replace(/^-+/, '').replace(/--+/g, '-'), nitrogen };
}
/* A class word of the halides and pseudohalides, with its numerical term or without it (di-isocianato). */
export const isHalideWord = word => {
  const own = norm(word);
  return [own, own.replace(/^(?:di|tri|tetra)-?/, '')].some(text =>
    Object.values(HALIDE_WORDS).includes(text)
  );
};
/* The letters of the atoms that bear the organyl groups of an ester word: "S-", "O,S-", "OS-". */
export const ORGANYL_LETTERS = `(?:${GROUP_LETTERS})(?:,(?:${GROUP_LETTERS}))*`;
// P-65.6.3.3: with the locants of their acid groups, 1-S-metila.
const LOCATED_LETTER = `(?:\\d+-)?(?:${GROUP_LETTERS})`,
  LETTERED_WORD = new RegExp(`^(?:(${LOCATED_LETTER}(?:,${LOCATED_LETTER})*)-)?(.*)$`, 'i');
/* P-65.6.3.2.1, P-65.6.3.3.2: "<anion> de <organyl groups>": {acid, organyls: [{loc, prefix}]},
   the acid name (-ato → -ico) and each organyl group with the locant of its acid group (null when
   not cited); undefined when the name is not an ester's, null when its organyl groups cannot be
   read. Organyl groups are joined by "e" and multiplied like prefixes: "1,1-dietila e 3-metila",
   "bis(2-cloroetila)". */
export function readEsterWords(source, parseName) {
  const match = /^(\S+(?:ato|ito)[)\]}]*)\s+de\s+(\S.*)$/i.exec(source.trim());
  // P-65.5.2: a pseudohalide (isocianato de acetila, di-isocianato de butanodioíla).
  if (!match || isHalideWord(match[1])) return undefined;
  const organyls = [],
    letters = new Set();
  for (const located of match[2].trim().split(/,\s+|\s+e\s+/)) {
    // P-65.6.3.3.5: the atom that bears the group in a thioic ester (S-metila, S,S-dimetila).
    // Different atoms bear them in the esters of carbonoditioic acid and the like (O,S-dimetila).
    const [, cited, word] = LETTERED_WORD.exec(located),
      bearers = cited?.split(',').map(text => {
        const [, loc, letter] = /^(?:(\d+)-)?(.+)$/.exec(text);
        return { loc: loc ? Number(loc) : null, atom: groupOfLetters(letter) };
      }) ?? [{ loc: null, atom: null }];
    for (const { atom } of bearers) letters.add(atom);
    const text = internalSpelling(norm(protectStereodescriptors(word))),
      read = readOrganylWord(text, parseName) ?? readOximeWord(match[1], text, parseName);
    if (!read || (cited && bearers.length !== read.length)) return null;
    organyls.push(
      ...read.map((organyl, k) => ({
        ...organyl,
        loc: organyl.loc ?? bearers[k]?.loc ?? null,
        atom: bearers[k]?.atom ?? null
      }))
    );
  }
  return { acid: acidOfAnion(match[1]), organyls, acidAtom: letters.size === 1 ? [...letters][0] : 'mixed' };
}
/* P-68.3.1.1.1.4: the carbamate of an oxime named as an ester, metilcarbamato de (propan-2-ilideno)amino, a
   form the book rejects and databases use: only read. */
function readOximeWord(anion, word, parseName) {
  if (!/carbamato[)\]}]*$/i.test(anion) || !/ilideno[)\]}]*amino[)\]}]*$/.test(word)) return null;
  const name = recognizedPrefixName(normalizeEnclosingMarks(word).replace(/^\((.*)\)$/, '$1'), parseName),
    prefix = name && readPrefixTree(name, parseName);
  return prefix ? [{ loc: null, prefix }] : null;
}
/* The organyl groups one word of an ester name cites, [{loc, prefix}]: "1,1-dietila", "bis(2-cloroetila)"; null when
   it cannot be read. */
export function readOrganylWord(word, parseName) {
  const located = /^((?:\d+′*)(?:,\d+′*)*)-(.+)$/.exec(word);
  return (
    readMultipliedOrganyl(word, null, parseName) ??
    (located && readMultipliedOrganyl(located[2], located[1].split(',').map(readLocant), parseName))
  );
}
function readMultipliedOrganyl(body, locants, parseName) {
  const organyl = text => {
    const inner = normalizeEnclosingMarks(text).replace(/^\((.*)\)$/, '$1');
    if (!inner.endsWith('a')) return null;
    const name = recognizedPrefixName(inner.slice(0, -1), parseName);
    return name && readPrefixTree(name, parseName);
  };
  const readings = [];
  for (const multipliers of [IUPAC_COMPLEX_MULTIPLIERS, IUPAC_MULTIPLIERS])
    for (const [count, multiplier] of Object.entries(multipliers))
      if (+count > 1 && body.startsWith(multiplier)) readings.push([+count, body.slice(multiplier.length)]);
  const single = locants ? null : organyl(body);
  if (isLongAlkylPrefix(single)) return [{ loc: null, prefix: single }];
  readings.push([1, body]);
  for (const [count, text] of readings) {
    if (locants && locants.length !== count) continue;
    const prefix = single && text === body ? single : organyl(text);
    // A compound prefix is multiplied by bis, tris, enclosed (trimetilsilila is one group).
    if (prefix && (count === 1 || !prefix.compound || /^\(/.test(normalizeEnclosingMarks(text))))
      return Array.from({ length: count }, (_, k) => ({ loc: locants ? locants[k] : null, prefix }));
  }
  return null;
}
