import { citeLocant, LOCANT_PATTERN, readLocant } from './lexicon.js';
/* The stereodescriptors of a name as they are written and read (P-91, P-93): (2R,3S)-, [1(44)E,2S]-. Each is {loc,
   kind}, `loc` the locant of its atom or of the first atom of its double bond, null when it is cited without one. A
   double bond whose second atom does not follow the first has a compound locant (P-93.5.2.3), with the locant of that
   atom in `to`. */

const LOCANT = `${LOCANT_PATTERN}(?:\\(${LOCANT_PATTERN}\\))?`,
  LOCANT_PARTS = new RegExp(`^(${LOCANT_PATTERN})(?:\\((${LOCANT_PATTERN})\\))?$`);
/* The pattern of a list of descriptors in its enclosing marks, each of `letters` with its locant. */
const listPattern = letters =>
  `[([{]\\s*((?:${LOCANT})?[${letters}](?:\\s*,\\s*(?:${LOCANT})?[${letters}])*)\\s*[)\\]}]`;

/* ---------------------------------------------------------------- writing */

const isCompound = ({ to }) => to !== undefined;
/* One descriptor; `unlocated` leaves out its locant. `cite` writes a locant. */
export function citeStereodescriptor(descriptor, { unlocated = false, cite = citeLocant } = {}) {
  const { loc, to, kind } = descriptor;
  if (unlocated || loc === null) return kind;
  return cite(loc) + (isCompound(descriptor) ? `(${cite(to)})` : '') + kind;
}
/* The marks around the descriptors `stereo`: brackets around the parentheses of a compound locant (P-16.5.4). */
export const enclosingStereodescriptors = stereo => (stereo.some(isCompound) ? ['[', ']-'] : ['(', ')-']);
/* P-93.5: the descriptors cited before a name or prefix, (1S)-1-chloroethyl; '' without any. */
export function citeStereodescriptors(stereo, options) {
  if (!stereo.length) return '';
  const [open, close] = enclosingStereodescriptors(stereo);
  return open + stereo.map(item => citeStereodescriptor(item, options)).join(',') + close;
}

/* ---------------------------------------------------------------- reading */

/* Descriptors inside a name (P-93.5: "[(1S)-1-cloroetil]", "[(1E)-prop-1-en-1-il]") are
   case-sensitive: R/S differ from the pseudoasymmetric r/s. Before the name is case-folded, each
   descriptor letter is replaced by a private-use character that survives folding. */
const CODES = Object.freeze({
  R: '\uE020',
  S: '\uE021',
  r: '\uE022',
  s: '\uE023',
  E: '\uE024',
  Z: '\uE025',
  e: '\uE024',
  z: '\uE025'
});
const LETTERS = new Map(['R', 'S', 'r', 's', 'E', 'Z'].map(letter => [CODES[letter], letter]));
const WRITTEN_LETTERS = Object.keys(CODES).join(''),
  CODE_RANGE = '\uE020-\uE025';
// The letters of a fusion descriptor before an italic one are no descriptors: benzo[e]-as-indaceno (P-25.3.1.3).
const FUSION_LETTERS = '(?<=[a-z])\\[[a-z](?:,[a-z])*\\]',
  WRITTEN_LIST = new RegExp(`(?!${FUSION_LETTERS})${listPattern(WRITTEN_LETTERS)}-`, 'g');
export function protectStereodescriptors(text) {
  return text.replace(WRITTEN_LIST, list =>
    list.replace(new RegExp(`[${WRITTEN_LETTERS}](?=\\s*[,)\\]}])`, 'g'), letter => CODES[letter])
  );
}
/* The inverse of protectStereodescriptors, for a name that is read again from its parts. */
export function restoreStereodescriptors(text) {
  return text.replace(new RegExp(`[${CODE_RANGE}]`, 'g'), code => LETTERS.get(code));
}
/* The locant of a descriptor as {loc, to?}; null when it is not one. */
function readPlace(text) {
  if (!text) return { loc: null };
  const [, first, second] = LOCANT_PARTS.exec(text) ?? [],
    loc = readLocant(first ?? ''),
    to = second === undefined ? undefined : readLocant(second);
  if (Number.isNaN(loc) || Number.isNaN(to)) return null;
  return to === undefined ? { loc } : { loc, to };
}
/* The descriptors in a text, with their letters protected or not, without the enclosing marks: [{loc, to?, kind}];
   null when one cannot be read. */
export function readStereodescriptors(list) {
  const read = list.split(',').map(item => {
    const part = restoreStereodescriptors(item.trim()),
      place = readPlace(part.slice(0, -1)),
      kind = part.at(-1);
    // E/Z have no lowercase meaning, so their case is normalized; r/s keep theirs.
    return place && { ...place, kind: kind === 'e' || kind === 'z' ? kind.toUpperCase() : kind };
  });
  return read.includes(null) ? null : read;
}
const PROTECTED_AT_START = new RegExp(`^${listPattern(CODE_RANGE)}-`),
  WRITTEN_AT_START = new RegExp(`^${listPattern(WRITTEN_LETTERS)}\\s*-`);
function readAtStart(pattern, text) {
  const match = pattern.exec(text),
    stereo = match && readStereodescriptors(match[1]);
  return stereo && { stereo, list: match[1], text: match[0], rest: text.slice(match[0].length) };
}
/* Reads a protected descriptor list at the start of `text`: {stereo, list (as written), text (with its marks),
   rest} or null. Only a prefix of one atom has a descriptor without a locant ([(S)-ciclopropil(hidroxi)metil]). */
export const readStereodescriptorList = text => readAtStart(PROTECTED_AT_START, text);
/* The same of a name as it is written. */
export const readWrittenStereodescriptors = text => readAtStart(WRITTEN_AT_START, text);
/* A name without its stereodescriptors, protected or not: the constitution decides before the configuration (P-14.5,
   P-45.5, P-45.6), so that a structure and its mirror image have the same parent. */
const ANY_LIST = new RegExp(listPattern(WRITTEN_LETTERS + CODE_RANGE) + '-?', 'g');
export const withoutDescriptors = name => name.replace(ANY_LIST, '');
