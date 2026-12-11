import { norm } from '../constants.js';
/* ================= Nomenclatura IUPAC local =================
   Parser e gerador compartilham dados de cadeias, locantes, substituintes e sufixos.
   Grafos ou padrões ainda não cobertos retornam null, sem forçar um palpite. */
export const IUPAC_ROOTS = [
  ['icos', 20],
  ['eicos', 20],
  ['nonadec', 19],
  ['octadec', 18],
  ['heptadec', 17],
  ['hexadec', 16],
  ['pentadec', 15],
  ['tetradec', 14],
  ['tridec', 13],
  ['dodec', 12],
  ['undec', 11],
  ['dec', 10],
  ['non', 9],
  ['oct', 8],
  ['hept', 7],
  ['hex', 6],
  ['pent', 5],
  ['but', 4],
  ['prop', 3],
  ['et', 2],
  ['met', 1]
];
export const IUPAC_STEMS = {
  1: 'met',
  2: 'et',
  3: 'prop',
  4: 'but',
  5: 'pent',
  6: 'hex',
  7: 'hept',
  8: 'oct',
  9: 'non',
  10: 'dec',
  11: 'undec',
  12: 'dodec',
  13: 'tridec',
  14: 'tetradec',
  15: 'pentadec',
  16: 'hexadec',
  17: 'heptadec',
  18: 'octadec',
  19: 'nonadec',
  20: 'icos'
};
/* Stems are tabulated up to icosane (20). Longer parents need the numerical terms of P-14.2.1,
   not provided yet, so larger parents are not named. */
export const IUPAC_MAX_STEM_LENGTH = Math.max(...Object.keys(IUPAC_STEMS).map(Number));
/* Bound on the size of the structures named: the parent and numbering searches are exhaustive. */
export const IUPAC_MAX_NAMED_ATOMS = 40;

export const IUPAC_MULTIPLIERS = Object.freeze({
  2: 'di',
  3: 'tri',
  4: 'tetra',
  5: 'penta',
  6: 'hexa',
  7: 'hepta',
  8: 'octa',
  9: 'nona',
  10: 'deca',
  11: 'undeca',
  12: 'dodeca',
  13: 'trideca',
  14: 'tetradeca',
  15: 'pentadeca',
  16: 'hexadeca',
  17: 'heptadeca',
  18: 'octadeca',
  19: 'nonadeca',
  20: 'icosa'
});
/* P-16.9.2: bis, tris… multiply compound or complex prefixes, and simple ones whose basic multiplied form would be ambiguous. */
export const IUPAC_COMPLEX_MULTIPLIERS = Object.freeze({
  2: 'bis',
  3: 'tris',
  4: 'tetrakis',
  5: 'pentakis',
  6: 'hexakis',
  7: 'heptakis',
  8: 'octakis',
  9: 'nonakis',
  10: 'decakis'
});
/* Base spellings of substituent prefixes (Portuguese and English) and their internal names. Alkyl,
   alkoxy, alkylidene, acyl and alkyl-chalcogenyl prefixes are generated in prefixes.js; compound
   prefixes are parsed. */
export const IUPAC_BASE_PREFIX_SPELLINGS = Object.freeze({
  hidroxi: 'hidroxi',
  hydroxy: 'hidroxi',
  amino: 'amino',
  fluoro: 'fluoro',
  cloro: 'cloro',
  chloro: 'cloro',
  bromo: 'bromo',
  iodo: 'iodo',
  oxo: 'oxo',
  sulfanil: 'sulfanil',
  sulfanyl: 'sulfanil',
  sulfo: 'sulfo',
  sulfino: 'sulfino',
  hidroperoxi: 'hidroperoxi',
  hydroperoxy: 'hidroperoxi',
  carbonoperoxoil: 'carbonoperoxoil',
  carbonoperoxoyl: 'carbonoperoxoil',
  hydroperoxycarbonyl: 'carbonoperoxoil',
  carboxi: 'carboxi',
  carboxy: 'carboxi',
  carbamoil: 'carbamoil',
  carbamoyl: 'carbamoil',
  carbonofluoridoil: 'carbonofluoridoil',
  carbonofluoridoyl: 'carbonofluoridoil',
  carbonocloridoil: 'carbonocloridoil',
  carbonochloridoyl: 'carbonocloridoil',
  carbonobromidoil: 'carbonobromidoil',
  carbonobromidoyl: 'carbonobromidoil',
  carbonoiodidoil: 'carbonoiodidoil',
  carbonoiodidoyl: 'carbonoiodidoil',
  imino: 'imino',
  phosphono: 'fosfono',
  fosfono: 'fosfono',
  nitro: 'nitro',
  ciano: 'ciano',
  cyano: 'ciano',
  sulfamoil: 'sulfamoil',
  sulfamoyl: 'sulfamoil',
  acetamido: 'acetamido',
  benzamido: 'benzamido',
  fenil: 'fenil',
  phenyl: 'fenil'
});
/* P-16.9.1: prefixes that carry no substituent prefix of their own. The generated simple prefixes
   (alkyl, alkylidene, acyl…) are added in prefixes.js. */
export const IUPAC_BASE_SIMPLE_PREFIXES = Object.freeze([
  'ciano',
  'hidroxi',
  'amino',
  'fluoro',
  'cloro',
  'bromo',
  'iodo',
  'oxo',
  'sulfanil',
  'sulfo',
  'sulfino',
  'hidroperoxi',
  'carbonoperoxoil',
  'carboxi',
  'carbamoil',
  'carbonofluoridoil',
  'carbonocloridoil',
  'carbonobromidoil',
  'carbonoiodidoil',
  'imino',
  'fosfono',
  'nitro',
  'sulfamoil',
  'acetamido',
  'fenil'
]);
const IUPAC_ENGLISH_STEMS = Object.freeze([
  ['meth', 'met'],
  ['eth', 'et'],
  ['prop', 'prop'],
  ['but', 'but'],
  ['pent', 'pent'],
  ['hex', 'hex'],
  ['hept', 'hept'],
  ['oct', 'oct'],
  ['non', 'non'],
  ['dec', 'dec'],
  ['undec', 'undec'],
  ['dodec', 'dodec'],
  ['tridec', 'tridec'],
  ['tetradec', 'tetradec'],
  ['pentadec', 'pentadec'],
  ['hexadec', 'hexadec'],
  ['heptadec', 'heptadec'],
  ['octadec', 'octadec'],
  ['nonadec', 'nonadec'],
  ['eicos', 'icos'],
  ['icos', 'icos']
]);
const IUPAC_ENGLISH_TRANSLATIONS = Object.freeze(
  [
    ...IUPAC_ENGLISH_STEMS.flatMap(([english, localized]) => [
      [english + 'anoyl', localized + 'anoil'],
      [english + 'anamide', localized + 'anamida'],
      [english + 'ane', localized + 'ano'],
      [english + 'an', localized + 'an'],
      [english + 'ene', localized + 'eno'],
      [english + 'yne', localized + 'ino'],
      [english + 'yn', localized + 'in'],
      [english + 'en', localized + 'en'],
      [english + 'ylidene', localized + 'ilideno'],
      [english + 'yl', localized + 'il'],
      [english + 'oxy', localized + 'oxi']
    ]),
    ['acetyl', 'acetil'],
    ['formyl', 'formil'],
    ['acetate', 'acetato'],
    ['formate', 'formato'],
    ['hydroperoxycarbonyl', 'carbonoperoxoil'],
    ['carbonoperoxoyl', 'carbonoperoxoil'],
    ['carboxy', 'carboxi'],
    ['fluoridoyl', 'fluoridoil'],
    ['chloridoyl', 'cloridoil'],
    ['bromidoyl', 'bromidoil'],
    ['iodidoyl', 'iodidoil'],
    ['sulfanyl', 'sulfanil'],
    // Multiplying groups (P-15.3, multiplicative.js): 2,2′-oxydi(ethan-1-ol), 1,1′-methylenedibenzene.
    ['methylene', 'metileno'],
    // Hydro prefixes (P-31.2): 3,4-dihydro-2H-pyran.
    ['hydro', 'hidro'],
    ['phenylene', 'fenileno'],
    ['disulfanediyl', 'disulfanodi-il'],
    ['sulfanediyl', 'sulfanodi-il'],
    ['azanediyl', 'azanodi-il'],
    ['diyl', 'di-il'],
    ['triyl', 'tri-il'],
    ['tetrayl', 'tetra-il'],
    ['sulfinyl', 'sulfinil'],
    ['sulfonyl', 'sulfonil'],
    ['hydroperoxy', 'hidroperoxi'],
    ['peroxy', 'peroxi'],
    ['hydroxy', 'hidroxi'],
    ['phenyl', 'fenil'],
    ['phenol', 'fenol'],
    ['aniline', 'anilina'],
    ['benzene', 'benzeno'],
    ['cyclo', 'ciclo'],
    ['thia', 'tia'],
    ['carboxylicacid', 'carboxilico'],
    ['carboperoxoicacid', 'carboperoxoico'],
    ['peroxoicacid', 'peroxoico'],
    ['sulfonicacid', 'sulfonico'],
    ['sulfinicacid', 'sulfinico'],
    ['phosphonicacid', 'fosfonico'],
    ['sulfamoyl', 'sulfamoil'],
    ['carbonitrile', 'carbonitrila'],
    ['aldehyde', 'aldeido'],
    ['oicacid', 'oico'],
    ['icacid', 'ico'],
    ['hydrazide', 'hidrazida'],
    ['amine', 'amina'],
    ['amide', 'amida'],
    ['nitrile', 'nitrila'],
    ['thiol', 'tiol'],
    ['one', 'ona'],
    ['ylidene', 'ilideno'],
    ['oxy', 'oxi'],
    ['yl', 'il'],
    ['-ene', '-eno'],
    ['-yne', '-ino'],
    // Unsaturation endings (P-31.1.4.2.4): English y is Portuguese i, and the final e of the
    // name is o; multiplied endings keep their multiplier (buta-1,3-diene, but-3-yn-2-one).
    ...Object.values(IUPAC_MULTIPLIERS).flatMap(multiplier =>
      multiplier === 'mono'
        ? []
        : [
            [multiplier + 'ene', multiplier + 'eno'],
            [multiplier + 'yne', multiplier + 'ino']
          ]
    ),
    ['yne', 'ino'],
    ['yn', 'in']
  ].sort((left, right) => right[0].length - left[0].length)
);
/* Portuguese spelling doubles s or r after a vowel at a morpheme junction (metanossulfônico).
   Every s/r-initial morpheme of this vocabulary starts with "sulf"; names are read and built
   in the undoubled internal form. */
const PORTUGUESE_DOUBLED_JUNCTION = /([aeiou])s(?=sulf)/g;
export function normalizeEnglishIUPACName(name) {
  const source = norm(name).replace(/\s+/g, '').replace(/[’']/g, '′');
  let normalized = '';
  for (let cursor = 0; cursor < source.length;) {
    const translation = IUPAC_ENGLISH_TRANSLATIONS.find(([token]) => source.startsWith(token, cursor));
    if (translation) {
      normalized += translation[1];
      cursor += translation[0].length;
    } else normalized += source[cursor++];
  }
  return normalizeEnclosingMarks(normalized.replace(PORTUGUESE_DOUBLED_JUNCTION, '$1'));
}
/* Portuguese spelling of the internal name: s doubles after a vowel at a morpheme junction
   (metanossulfônico, dissulfeto) and accented morphemes take their written accents. The parser
   reverses both through norm() and PORTUGUESE_DOUBLED_JUNCTION. */
const PORTUGUESE_ACCENTED_MORPHEMES = Object.freeze([
  [/carboxilico/g, 'carboxílico'],
  [/sulfonico/g, 'sulfônico'],
  [/sulfinico/g, 'sulfínico'],
  [/fosfonico/g, 'fosfônico'],
  [/aldeido/g, 'aldeído'],
  [/acetico/g, 'acético'],
  [/formico/g, 'fórmico'],
  [/oxalico/g, 'oxálico'],
  [/oila\b/g, 'oíla']
]);
export function localizePortugueseSpelling(name) {
  if (typeof name !== 'string') return name;
  let spelled = name.replace(/([aeiou])(?=sulf)/g, '$1s');
  for (const [pattern, accented] of PORTUGUESE_ACCENTED_MORPHEMES)
    spelled = spelled.replace(pattern, accented);
  return spelled;
}
/* The name of a chain or monocycle hydride with its unsaturation, without the final vowel
   (P-31.1.4.2.4): butan, but-2-en, buta-1,3-dien, ciclohex-2-en, benzen. */
export function parentBase(n, cyclic, aromatic, doubles, triples, omitSimpleUnsaturationLocant = false) {
  if (aromatic) return 'benzen';
  const lone = [...doubles, ...triples];
  return unsaturatedHydrideBase((cyclic ? 'ciclo' : '') + (IUPAC_STEMS[n] || 'pent'), doubles, triples, {
    highestLocant: cyclic ? n : n - 1,
    omitLocant: omitSimpleUnsaturationLocant && lone.length === 1 && (!cyclic || lone[0] === 1)
  });
}
/* P-31.1.4.2.4: a hydride stem with the endings of its double and triple bonds, without the final
   vowel: "hept" → "hept-2-en", "hepta-2,5-dien", "hex-1-en-3-in", "heptan". The bond locants are
   whole numbers up to `highestLocant`; `omitLocant` leaves out the locant of a lone multiple bond
   (ethene, cyclohexene). Also the stem of a ring system named by its own rules (P-23, P-24:
   biciclo[2.2.1]hept-2-en). */
export function unsaturatedHydrideBase(stem, doubles, triples, { highestLocant, omitLocant = false }) {
  const total = doubles.length + triples.length;
  if ([...doubles, ...triples].some(loc => !Number.isInteger(loc) || loc < 1 || loc > highestLocant))
    return null;
  if (new Set([...doubles, ...triples]).size !== total) return null;
  const ending = (kind, count) => {
    const end = kind === 'double' ? 'en' : 'in';
    if (count === 1) return end;
    const multiplier = IUPAC_MULTIPLIERS[count];
    return multiplier ? multiplier + end : null;
  };
  if (doubles.length && triples.length) {
    const doubleEnding = ending('double', doubles.length),
      tripleEnding = ending('triple', triples.length);
    if (!doubleEnding || !tripleEnding) return null;
    // P-31.1.4.2.4: the euphonic "a" is added only before a consonant (buta-1,3-dien-, but but-1-en-3-yne).
    return (
      stem +
      (doubles.length > 1 ? 'a' : '') +
      '-' +
      doubles.join(',') +
      '-' +
      doubleEnding +
      '-' +
      triples.join(',') +
      '-' +
      tripleEnding
    );
  }
  for (const [locants, kind] of [
    [doubles, 'double'],
    [triples, 'triple']
  ])
    if (locants.length) {
      const multipleEnding = ending(kind, locants.length);
      if (!multipleEnding) return null;
      if (omitLocant) return stem + multipleEnding;
      return stem + (locants.length === 1 ? '-' : 'a-') + locants.join(',') + '-' + multipleEnding;
    }
  return stem + 'an';
}
/* Stereodescriptors inside a name (P-93.5: "[(1S)-1-cloroetil]", "[(1E)-prop-1-en-1-il]") are
   case-sensitive: R/S differ from the pseudoasymmetric r/s. Before the name is case-folded, each
   descriptor letter is replaced by a private-use character that survives folding. */
const STEREODESCRIPTOR_CODES = Object.freeze({
  R: '\uE020',
  S: '\uE021',
  r: '\uE022',
  s: '\uE023',
  E: '\uE024',
  Z: '\uE025',
  e: '\uE024',
  z: '\uE025'
});
const STEREODESCRIPTOR_LETTERS = new Map(
  ['R', 'S', 'r', 's', 'E', 'Z'].map(letter => [STEREODESCRIPTOR_CODES[letter], letter])
);
export function protectStereodescriptors(text) {
  return text.replace(
    /\((\d+[RSEZrsez](?:,\d+[RSEZrsez])*)\)-/g,
    (_, list) => '(' + list.replace(/[RSEZrsez]/g, letter => STEREODESCRIPTOR_CODES[letter]) + ')-'
  );
}
/* Reads a protected descriptor list at the start of `text`: {stereo: [{loc, kind}], rest} or null. */
export function readStereodescriptorList(text) {
  const match = /^\((\d+[\uE020-\uE025](?:,\d+[\uE020-\uE025])*)\)-/.exec(text);
  if (!match) return null;
  const stereo = match[1].split(',').map(part => ({
    loc: +part.slice(0, -1),
    kind: STEREODESCRIPTOR_LETTERS.get(part.at(-1))
  }));
  return { stereo, rest: text.slice(match[0].length) };
}
/* The inverse of protectStereodescriptors, for a name that is read again from its parts. */
export function restoreStereodescriptors(text) {
  return text.replace(/[\uE020-\uE025]/g, code => STEREODESCRIPTOR_LETTERS.get(code));
}
/* P-14.3.5: a primed locant follows its unprimed one and precedes the next (1 < 1′ < 2). It is
   kept as a number between the two, so that locant sets compare numerically, and written with
   the prime. */
export const PRIMED_LOCANT_OFFSET = 0.5;
/* P-25.3.1.3: a fusion atom takes the locant of the position before it with a letter (4a, 8a),
   which follows that position and precedes the next (4 < 4a < 4b < 5). It is kept as a number
   between the two, below the primed value: 4a = 4.05, 4b = 4.10. */
export const FUSION_LOCANT_STEP = 0.05;
const FUSION_LETTERS = 'abcdefghi';
export function fusionLocant(position, letter = '') {
  return position + (letter ? (FUSION_LETTERS.indexOf(letter) + 1) * FUSION_LOCANT_STEP : 0);
}
export function citeLocant(locant) {
  if (typeof locant === 'number') {
    if (Number.isInteger(locant)) return String(locant);
    const position = Math.floor(locant),
      primed = locant - position >= PRIMED_LOCANT_OFFSET - 1e-9,
      letter = Math.round((locant - position - (primed ? PRIMED_LOCANT_OFFSET : 0)) / FUSION_LOCANT_STEP);
    return position + (letter ? FUSION_LETTERS[letter - 1] : '') + (primed ? '′' : '');
  }
  const nitrogen = readNitrogenLocant(locant);
  return nitrogen?.at ? 'N' + '′'.repeat(nitrogen.primes) + superscriptDigits(nitrogen.at) : String(locant);
}
/* P-62.2.4.1.2, P-66.1.1.3.1.1, P-14.3.1: a locant on the nitrogen atom of a suffix group. With one
   such group it is N (N′ for the second nitrogen of a hydrazide); with several, the locant of the
   parent atom that bears the group is a superscript (N1, N3), and a second group on the same
   parent atom is primed (N′3). Kept as text ('N', 'N′', 'N1', 'N′3'), written with superscript
   digits (N¹, N′³). */
export function nitrogenLocant(at = null, primes = 0) {
  return 'N' + '′'.repeat(primes) + (at === null ? '' : String(at));
}
/* {primes, at} of a nitrogen locant (at null when it has no superscript), or null. Accepts the
   superscript and plain digits, upper or lower case (as names are read after case folding). */
export function readNitrogenLocant(text) {
  const match = /^[Nn](′*)([0-9⁰¹²³⁴⁵⁶⁷⁸⁹]*)$/.exec(String(text));
  if (!match) return null;
  const digits = [...match[2]]
    .map(ch => (/\d/.test(ch) ? ch : String(SUPERSCRIPT_DIGITS.indexOf(ch))))
    .join('');
  if (digits && !(Number(digits) >= 1)) return null;
  return { primes: match[1].length, at: digits ? Number(digits) : null };
}
const SUPERSCRIPT_DIGITS = '⁰¹²³⁴⁵⁶⁷⁸⁹';
function superscriptDigits(number) {
  return [...String(number)].map(digit => SUPERSCRIPT_DIGITS[+digit]).join('');
}
/* The numeric value of a written locant ("4" → 4, "4′" → 4.5, "4a" → 4.05), or NaN. */
export function readLocant(text) {
  const match = /^(\d+)([a-i]?)(′?)$/i.exec(text);
  return match
    ? fusionLocant(Number(match[1]), match[2].toLowerCase()) + (match[3] ? PRIMED_LOCANT_OFFSET : 0)
    : NaN;
}
/* Brackets that hold only a numerical descriptor (von Baeyer, spiro: [2.2.1], [3.3.1.1^{3,7}]),
   a fusion descriptor or the locants of a fusion component ([2,3-b], [b], [1,3]oxazolo) are part
   of the parent name (P-23.2.2, P-24.2.1, P-25.3.1.3), not enclosing marks. */
export const IUPAC_NUMERICAL_DESCRIPTOR =
  /\[(?:[\d.,^{}]+|\d+[a-z]?[′″‴]*(?:,\d+[a-z]?[′″‴]*)*-[a-z]{1,3}[′″‴]*(?::\d+[a-z]?[′″‴]*(?:,\d+[a-z]?[′″‴]*)*-[a-z]{1,3}[′″‴]*)*|[a-z](?:,[a-z])*)\]/g;
export function normalizeEnclosingMarks(text) {
  const descriptors = [];
  const masked = String(text).replace(
    IUPAC_NUMERICAL_DESCRIPTOR,
    descriptor => '\uE000' + (descriptors.push(descriptor) - 1) + '\uE000'
  );
  return masked
    .replace(/[[{]/g, '(')
    .replace(/[\]}]/g, ')')
    .replace(/\uE000(\d+)\uE000/g, (_, index) => descriptors[+index]);
}
