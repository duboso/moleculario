import { norm } from '../constants.js';
/* ================= Nomenclatura IUPAC local =================
   Parser e gerador compartilham dados de cadeias, locantes, substituintes e sufixos.
   Grafos ou padrões ainda não cobertos retornam null, sem forçar um palpite. */
/* P-14.2.1: basic numerical terms. A composite term cites its digits from the units up, with no
   hyphen (486 = hexaoctacontatetracta); 1 is "hen" and 2 is "do" in composite terms, except in
   undeca, dicta and dilia; the "i" of icosa is elided after a vowel (docosa, tricosa). */
const UNIT_TERMS = Object.freeze(['', 'hen', 'do', 'tri', 'tetra', 'penta', 'hexa', 'hepta', 'octa', 'nona']);
const SIMPLE_TERMS = Object.freeze(['', 'mono', 'di', ...UNIT_TERMS.slice(3), 'deca']);
const TENS_TERMS = Object.freeze([
  '',
  'deca',
  'icosa',
  'triaconta',
  'tetraconta',
  'pentaconta',
  'hexaconta',
  'heptaconta',
  'octaconta',
  'nonaconta'
]);
const HUNDREDS_TERMS = Object.freeze([
  '',
  'hecta',
  'dicta',
  ...UNIT_TERMS.slice(3).map(term => term + 'cta')
]);
export function numericalTerm(count) {
  if (!Number.isInteger(count) || count < 1 || count > 999) return null;
  if (count <= 10) return SIMPLE_TERMS[count];
  const units = count % 10,
    tens = Math.floor(count / 10) % 10,
    hundreds = Math.floor(count / 100);
  let term = tens === 1 && units === 1 ? 'un' : UNIT_TERMS[units];
  const tensTerm = TENS_TERMS[tens];
  term += /[aeiou]$/.test(term) && tensTerm.startsWith('i') ? tensTerm.slice(1) : tensTerm;
  return term + HUNDREDS_TERMS[hundreds];
}
/* The terms are tabulated up to the size of the largest structure named (IUPAC_MAX_NAMED_ATOMS):
   readers and generated prefix tables enumerate them. */
const IUPAC_TABULATED_COUNT = 40;
const tabulate = term =>
  Object.freeze(
    Object.fromEntries(
      Array.from({ length: IUPAC_TABULATED_COUNT }, (_, index) => [index + 1, term(index + 1)]).filter(
        ([, text]) => text
      )
    )
  );
/* P-21.2.1: the stem of a saturated unbranched acyclic hydride, from the numerical term without its
   final "a" (pentane, henicosane, triacontane); the first four are retained (methane…butane). */
const RETAINED_STEMS = Object.freeze({ 1: 'met', 2: 'et', 3: 'prop', 4: 'but' });
export const IUPAC_STEMS = tabulate(count => RETAINED_STEMS[count] ?? numericalTerm(count).replace(/a$/, ''));
/* Stems as read, longest first; "eicos" is the former spelling of icos. */
export const IUPAC_ROOTS = Object.freeze(
  [...Object.entries(IUPAC_STEMS).map(([length, stem]) => [stem, +length]), ['eicos', 20]].sort(
    (a, b) => b[0].length - a[0].length
  )
);
export const IUPAC_MAX_STEM_LENGTH = IUPAC_TABULATED_COUNT;
/* Bound on the size of the structures named: the parent and numbering searches are exhaustive. */
export const IUPAC_MAX_NAMED_ATOMS = IUPAC_TABULATED_COUNT;

export const IUPAC_MULTIPLIERS = tabulate(count => (count >= 2 ? numericalTerm(count) : null));
/* P-14.2.2, P-16.9.2: bis, tris, then the basic term with "kis" (tetrakis, undecakis) multiply
   compound or complex prefixes, and simple ones whose basic multiplied form would be ambiguous. */
export const IUPAC_COMPLEX_MULTIPLIERS = tabulate(count =>
  count === 2 ? 'bis' : count === 3 ? 'tris' : count >= 4 ? numericalTerm(count) + 'kis' : null
);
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
  hidrazinacarbonil: 'hidrazinacarbonil',
  hydrazinecarbonyl: 'hidrazinacarbonil',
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
  nitroso: 'nitroso',
  azido: 'azido',
  isociano: 'isociano',
  isocyano: 'isociano',
  isocianato: 'isocianato',
  isocyanato: 'isocianato',
  isotiocianato: 'isotiocianato',
  isothiocyanato: 'isotiocianato',
  isosselenocianato: 'isosselenocianato',
  isoselenocyanato: 'isosselenocianato',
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
  'hidrazinacarbonil',
  'carbonofluoridoil',
  'carbonocloridoil',
  'carbonobromidoil',
  'carbonoiodidoil',
  'imino',
  'fosfono',
  'nitro',
  'nitroso',
  'azido',
  'isociano',
  'isocianato',
  'isotiocianato',
  'isosselenocianato',
  'sulfamoil',
  'acetamido',
  'fenil'
]);
/* English stems: the same as the Portuguese ones, except meth and eth. */
const IUPAC_ENGLISH_STEMS = Object.freeze([
  ['meth', 'met'],
  ['eth', 'et'],
  ...IUPAC_ROOTS.filter(([root]) => root !== 'met' && root !== 'et').map(([root, length]) => [
    root,
    IUPAC_STEMS[length]
  ])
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
    // Anions and cations of characteristic groups (P-72.2.2.2, P-73.1.2).
    ['oxalate', 'oxalato'],
    ['benzoate', 'benzoato'],
    ['phenolate', 'fenolato'],
    ['anilinium', 'anilinio'],
    ['carboperoxoate', 'carboperoxoato'],
    ['carboxylate', 'carboxilato'],
    ['peroxoate', 'peroxoato'],
    ['sulfonate', 'sulfonato'],
    ['sulfinate', 'sulfinato'],
    ['peroxolate', 'peroxolato'],
    ['thiolate', 'tiolato'],
    ['olate', 'olato'],
    ['oate', 'oato'],
    // P-21.1, P-29.3: the mononuclear parents senior to carbon and their substituent groups.
    ['silane', 'silano', { wordEnd: true }],
    ['phosphane', 'fosfano', { wordEnd: true }],
    ['borane', 'borano', { wordEnd: true }],
    ['phosphanyl', 'fosfanil'],
    // Cationic substituent prefixes (P-73.6): azaniumyl, methanaminiumyl.
    ...[
      ['amin', 'amin'],
      ['azan', 'azan'],
      ['phosphan', 'fosfan'],
      ['arsan', 'arsan'],
      ['stiban', 'estiban'],
      ['oxidan', 'oxidan'],
      ['sulfan', 'sulfan'],
      ['selan', 'selan'],
      ['tellan', 'telan']
    ].flatMap(([english, localized]) => [
      [english + 'iumyl', localized + 'iumil'],
      // The Portuguese spelling, kept whole (not read as "-ium" + "il").
      [localized + 'iumil', localized + 'iumil']
    ]),
    // P-73.1.1.1, Table 7.3: the traditional names of the mononuclear cations, accepted in general
    // nomenclature (fosfônio, amônio, oxônio, sulfônio), read as the preselected ones.
    ...[
      ['ammonium', 'amonio', 'azanio'],
      ['phosphonium', 'fosfonio', 'fosfanio'],
      ['arsonium', 'arsonio', 'arsanio'],
      ['stibonium', 'estibonio', 'estibanio'],
      ['oxonium', 'oxonio', 'oxidanio'],
      ['sulfonium', 'sulfonio', 'sulfanio'],
      ['selenonium', 'selenonio', 'selanio'],
      ['telluronium', 'teluronio', 'telanio']
    ].flatMap(([english, portuguese, preselected]) => [
      [english, preselected, { wordEnd: true }],
      [portuguese, preselected, { wordEnd: true }]
    ]),
    ['aminium', 'aminio'],
    ['iminium', 'iminio'],
    ['azanium', 'azanio'],
    ['phosphanium', 'fosfanio'],
    ['arsanium', 'arsanio'],
    ['stibanium', 'estibanio'],
    ['oxidanium', 'oxidanio'],
    ['sulfanium', 'sulfanio'],
    ['selanium', 'selanio'],
    ['tellanium', 'telanio'],
    ['ylium', 'ilio'],
    ['ium', 'io'],
    ['aminide', 'amineto'],
    ['iminide', 'imineto'],
    ['ide', 'eto', { wordEnd: true }],
    ['hydroperoxycarbonyl', 'carbonoperoxoil'],
    ['hydrazinecarbonyl', 'hidrazinacarbonil'],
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
    ['disulfanediyl', 'disulfanodiil'],
    ['sulfanediyl', 'sulfanodiil'],
    ['azanediyl', 'azanodiil'],
    ['diyl', 'diil'],
    ['triyl', 'triil'],
    ['tetrayl', 'tetrail'],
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
    ['hydrazido', 'hidrazido'],
    // P-68.3.1.2.1: hydrazine and its groups (hydrazinyl, hydrazin-1-yl, hydrazinylidene).
    // P-68.3.1.2.4: hydrazine before an attached suffix keeps its final vowel (hydrazinecarboxamide).
    ['hydrazinecarb', 'hidrazinacarb'],
    ['hydrazine', 'hidrazina', { wordEnd: true }],
    ['hydrazin', 'hidrazin'],
    ['diazene', 'diazeno', { wordEnd: true }],
    // At a word end only: inside a word, "amin" begins a Portuguese ending (amineto).
    ['amine', 'amina', { wordEnd: true }],
    ['amide', 'amida'],
    ['nitrile', 'nitrila'],
    ['thiol', 'tiol'],
    // The ketone suffix ends a word part (propan-2-one, -1,3(2H)-dione); inside a word, "one" is
    // part of a stem (coroneno).
    ['one', 'ona', { wordEnd: true }],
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
/* Portuguese spelling doubles s or r after a vowel at a morpheme junction (metanossulfônico,
   dissódio, triclorossilil). The s/r-initial morphemes of this vocabulary are "sulf", "sil" and
   "sódio"; names are read
   and built in the undoubled internal form. */
const PORTUGUESE_DOUBLED_JUNCTION = /([aeiou])s(?=sulf|sil|sodio\b)/g;
/* Acordo Ortográfico (Base XVI, 1): a hyphen joins a prefix to an element that begins with h or
   with the vowel the prefix ends with. In names this applies to the multipliers and to "ciclo":
   di-hidro, tetra-hidro, ciclo-hexano, ciclo-octano, di-il, di-ino, di-isoquinolina,
   tri-iodometano, tetra-azaciclododecano, bi-imidazol (but tetrail, dieno: different vowels).
   Substituent prefixes are names, not prefixes, and join without it (2-metilhexano). Names are
   built and read in the internal form, without these hyphens, as in English. */
const VOWEL_JUNCTIONS = Object.freeze(
  [
    ['(?:di|tri|bi|sexi)', '[ih]'],
    ['(?:tetr|pent|hex|hept|oct|non|dec|cos|cont)a', '[ah]'],
    ['ciclo', '[oh]']
  ].map(([prefix, next]) => ({
    joined: new RegExp(`(${prefix})(?=${next})`, 'g'),
    hyphenated: new RegExp(`(${prefix})-(?=${next})`, 'g')
  }))
);
/* The internal form of a Portuguese name: junction hyphens removed, doubled s undone. */
export function internalSpelling(text) {
  let internal = text;
  for (const { hyphenated } of VOWEL_JUNCTIONS) internal = internal.replace(hyphenated, '$1');
  return internal.replace(PORTUGUESE_DOUBLED_JUNCTION, '$1');
}
export function normalizeEnglishIUPACName(name) {
  const source = norm(name).replace(/\s+/g, '').replace(/[’']/g, '′');
  let normalized = '';
  for (let cursor = 0; cursor < source.length;) {
    const translation = IUPAC_ENGLISH_TRANSLATIONS.find(
      ([token, , { wordEnd = false } = {}]) =>
        source.startsWith(token, cursor) && !(wordEnd && /[a-z]/.test(source[cursor + token.length] ?? ''))
    );
    if (translation) {
      normalized += translation[1];
      cursor += translation[0].length;
    } else normalized += source[cursor++];
  }
  return normalizeEnclosingMarks(internalSpelling(normalized));
}
/* Portuguese spelling of the internal name: s doubles after a vowel at a morpheme junction
   (metanossulfônico, dissulfeto) and accented morphemes take their written accents. The parser
   reverses both through norm() and internalSpelling. */
const PORTUGUESE_ACCENTED_MORPHEMES = Object.freeze([
  [/carboxilico/g, 'carboxílico'],
  [/sulfonico/g, 'sulfônico'],
  [/sulfinico/g, 'sulfínico'],
  [/fosfonico/g, 'fosfônico'],
  [/aldeido/g, 'aldeído'],
  // Monatomic ions of salts (salts.js): acetato de sódio.
  [/sodio\b/g, 'sódio'],
  [/potassio\b/g, 'potássio'],
  [/litio\b/g, 'lítio'],
  [/rubidio\b/g, 'rubídio'],
  [/cesio\b/g, 'césio'],
  [/magnesio\b/g, 'magnésio'],
  [/calcio\b/g, 'cálcio'],
  [/estroncio\b/g, 'estrôncio'],
  [/bario\b/g, 'bário'],
  // Cations of amines (P-73.1.2): etanamínio, anilínio.
  [/aminio/g, 'amínio'],
  [/anilinio/g, 'anilínio'],
  [/iminio/g, 'imínio'],
  // Mononuclear parent cations (P-73.1.1.1): sulfânio, fosfânio, oxidânio.
  [/(azan|fosfan|arsan|estiban|oxidan|sulfan|selan|telan)io\b/g, (_, stem) => stem.slice(0, -2) + 'ânio'],
  // Amidium and nitrilium ions (P-73.1.2.1): benzamídio, benzonitrílio.
  [/amidio/g, 'amídio'],
  [/nitrilio/g, 'nitrílio'],
  // Diazonium ions (P-73.2.2.3): benzenodiazônio.
  [/diazonio/g, 'diazônio'],
  // Carbocations (P-73.2.2.1): propan-2-ílio, metílio.
  [/ilio\b/g, 'ílio'],
  [/acetico/g, 'acético'],
  [/formico/g, 'fórmico'],
  [/oxalico/g, 'oxálico'],
  [/oila\b/g, 'oíla']
]);
export function localizePortugueseSpelling(name) {
  if (typeof name !== 'string') return name;
  let spelled = name.replace(/([aeiou])(?=sulf|sil|sodio\b)/g, '$1s');
  for (const { joined } of VOWEL_JUNCTIONS) spelled = spelled.replace(joined, '$1-');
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
/* P-31.1.4.2.4: in a von Baeyer or spiro system, a multiple bond between positions that do not
   follow each other has a compound locant, the lower position with the higher in parentheses:
   biciclo[4.2.0]oct-1(8)-eno. As a number it is kept right after the simple locant of its first
   position, first + second/1000, so that lists of bond locants compare as numbers
   (1 < 1(8) < 2). It is written and read only as a bond locant (citeBondLocant, readBondLocant). */
const COMPOUND_BOND_SCALE = 1000;
/* The locant of the skeletal bond between positions a and b (1-based) of a ring system. */
export function ringSystemBondLocant(a, b) {
  const [first, second] = a < b ? [a, b] : [b, a];
  return second === first + 1 ? first : first + second / COMPOUND_BOND_SCALE;
}
/* The two positions of a bond locant: [first, second]. */
export function bondLocantPositions(locant) {
  const first = Math.floor(locant),
    second = Math.round((locant - first) * COMPOUND_BOND_SCALE);
  return [first, second || first + 1];
}
export function citeBondLocant(locant) {
  const [first, second] = bondLocantPositions(locant);
  return second === first + 1 ? String(first) : `${first}(${second})`;
}
export function readBondLocant(text) {
  const match = /^(\d+)(?:\((\d+)\))?$/.exec(text);
  if (!match) return NaN;
  const first = Number(match[1]),
    second = match[2] ? Number(match[2]) : first + 1;
  // A compound locant names a bond to a position that does not follow (P-31.1.4.2.4).
  return second > first + 1 ? ringSystemBondLocant(first, second) : match[2] ? NaN : first;
}
/* P-31.1.4.2.4: a hydride stem with the endings of its double and triple bonds, without the final
   vowel: "hept" → "hept-2-en", "hepta-2,5-dien", "hex-1-en-3-in", "heptan". The bond locants go
   up to `highestLocant` and may be compound in a ring system; `omitLocant` leaves out the locant
   of a lone multiple bond (ethene, cyclohexene). Also the stem of a ring system named by its own
   rules (P-23, P-24: biciclo[2.2.1]hept-2-en, biciclo[4.2.0]oct-1(8)-en). */
export function unsaturatedHydrideBase(stem, doubles, triples, { highestLocant, omitLocant = false }) {
  const total = doubles.length + triples.length;
  if (
    [...doubles, ...triples].some(
      loc => !(loc >= 1) || (Number.isInteger(loc) ? loc : bondLocantPositions(loc)[1]) > highestLocant
    )
  )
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
      doubles.map(citeBondLocant).join(',') +
      '-' +
      doubleEnding +
      '-' +
      triples.map(citeBondLocant).join(',') +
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
      return (
        stem +
        (locants.length === 1 ? '-' : 'a-') +
        locants.map(citeBondLocant).join(',') +
        '-' +
        multipleEnding
      );
    }
  return stem + 'an';
}
/* A polyvalent organyl group as the word of an ester name (P-65.6.3.3.3.1): "a" after its final
   "il", inside the enclosing marks of a composite group (diacetato de etano-1,2-di-ila, diacetato
   de oxidi(etano-2,1-di-ila)); organylGroupName is the inverse. */
export function organylWord(name) {
  return name.replace(/il([)\]}]*)$/, 'ila$1');
}
export function organylGroupName(word) {
  return word.replace(/ila([)\]}]*)$/, 'il$1');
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
/* P-14.3.5: a primed locant follows its unprimed one and precedes the locants with a letter
   (1 < 1′ < 1′′ < 1a < 1′a < 2). It is kept as a number between the two, so that locant sets
   compare numerically: each prime adds PRIMED_LOCANT_OFFSET, up to MAX_PRIMES (4′′ = 4.02). */
export const PRIMED_LOCANT_OFFSET = 0.01;
export const MAX_PRIMES = 4;
/* P-25.3.1.3: a fusion atom takes the locant of the position before it with a letter (4a, 8a),
   which follows that position and precedes the next (4 < 4a < 4b < 5). It is kept as a number
   between the two, above the primes: 4a = 4.05, 4′a = 4.06, 4b = 4.10. */
export const FUSION_LOCANT_STEP = 0.05;
const FUSION_LETTERS = 'abcdefghi';
export function fusionLocant(position, letter = '') {
  return position + (letter ? (FUSION_LETTERS.indexOf(letter) + 1) * FUSION_LOCANT_STEP : 0);
}
/* P-25.3.3.3.1: an interior atom takes the locant of the nearest peripheral atom with a
   superscript, the number of bonds between them (3a¹, up to 99), kept as a number just after it,
   below the primes: 3a¹ = 3.0501. */
export const INTERIOR_LOCANT_STEP = 0.0001;
export const interiorLocant = (peripheral, bonds) => peripheral + bonds * INTERIOR_LOCANT_STEP;
/* P-28.3.1, P-14.3.1: a composite locant of a ring assembly of three or more components, the
   number of the component with the locant inside it as a superscript (2⁵), is kept as
   component × COMPOSITE_LOCANT_BASE + locant (ring-assemblies.js). Only whole inner locants are
   written so. */
export const COMPOSITE_LOCANT_BASE = 1000;
export function citeLocant(locant) {
  if (typeof locant === 'number') {
    if (locant >= COMPOSITE_LOCANT_BASE) {
      const unit = Math.floor(locant / COMPOSITE_LOCANT_BASE),
        inner = Math.round((locant - unit * COMPOSITE_LOCANT_BASE) * 1e6) / 1e6;
      return Number.isInteger(inner) && inner >= 1 ? unit + superscriptDigits(inner) : String(locant);
    }
    if (Number.isInteger(locant)) return String(locant);
    const position = Math.floor(locant + 1e-9),
      rest = locant - position,
      letter = Math.floor((rest + 1e-9) / FUSION_LOCANT_STEP),
      afterLetter = rest - letter * FUSION_LOCANT_STEP,
      primes = Math.floor((afterLetter + 1e-9) / PRIMED_LOCANT_OFFSET),
      interior = Math.round((afterLetter - primes * PRIMED_LOCANT_OFFSET) / INTERIOR_LOCANT_STEP);
    // P-14.3.5: the primes follow the number (4′a), or the superscript (3a¹′).
    return (
      position +
      (letter ? '′'.repeat(primes) + FUSION_LETTERS[letter - 1] : '') +
      (interior ? superscriptDigits(interior) : '') +
      (letter ? '' : '′'.repeat(primes))
    );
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
export const SUPERSCRIPT_DIGITS = '⁰¹²³⁴⁵⁶⁷⁸⁹';
/* A written locant, for regular expressions: a number, with the letter of a fusion atom (4a,
   P-25.3.1.3), the superscript of an interior atom (3a¹, P-25.3.3.3) and the prime of a second
   component (3′, P-24.5.1). */
// An interior atom next to a fusion heteroatom, which has a number without a letter
// (P-25.3.3.1.3), takes a superscript after the number alone (8¹).
export const UNPRIMED_LOCANT_PATTERN = `\\d+(?:[a-i][${SUPERSCRIPT_DIGITS}]*|[${SUPERSCRIPT_DIGITS}]+)?`;
export const LOCANT_PATTERN = `\\d+′{0,${MAX_PRIMES}}(?:[a-i][${SUPERSCRIPT_DIGITS}]*|[${SUPERSCRIPT_DIGITS}]+)?′{0,${MAX_PRIMES}}`;
function superscriptDigits(number) {
  return [...String(number)].map(digit => SUPERSCRIPT_DIGITS[+digit]).join('');
}
/* The numeric value of a written locant ("4" → 4, "4′" → 4.01, "4′′" or "4″" → 4.02, "4a" → 4.05,
   "4′a" → 4.06, "3a¹" or "3a1" → 3.0501, "8¹" → 8.0001), or NaN. The primes are written after
   the number (4′a) or at the end (4a′, read the same). */
export function readLocant(written) {
  const text = String(written).replace(/″/g, '′′').replace(/‴/g, '′′′'),
    match = /^(\d+)(?:(′*)([a-i])([0-9⁰¹²³⁴⁵⁶⁷⁸⁹]*)|([⁰¹²³⁴⁵⁶⁷⁸⁹]+))?(′*)$/i.exec(text);
  if (!match) return NaN;
  const primes = (match[2] ?? '').length + match[6].length,
    superscript = match[4] || match[5],
    interior = superscript
      ? Number([...superscript].map(ch => (/\d/.test(ch) ? ch : SUPERSCRIPT_DIGITS.indexOf(ch))).join(''))
      : 0;
  if (primes > MAX_PRIMES || interior >= 100) return NaN;
  return (
    fusionLocant(Number(match[1]), (match[3] || '').toLowerCase()) +
    interior * INTERIOR_LOCANT_STEP +
    primes * PRIMED_LOCANT_OFFSET
  );
}
/* Brackets that hold only a numerical descriptor (von Baeyer, spiro: [2.2.1], [3.3.1.1^{3,7}]),
   a fusion descriptor or the locants of a fusion component ([2,3-b], [b], [2,1,8-def], [cd,lm],
   [1,3]oxazolo; of a
   higher-order component, [4′,5′:5,6], [4′,5′], P-25.3.4.1.1) are part of the parent name (P-23.2.2,
   P-24.2.1, P-25.3.1.3), not enclosing marks. */
const FUSION_LOCANTS = '\\d+[a-z]?[′″‴]*(?:,\\d+[a-z]?[′″‴]*)*',
  // The letters of the sides of a base component, several in peri-fusion ([def], [d′e′f′]).
  SIDE_LETTERS = '(?:[a-z][′″‴]*)+';
export const IUPAC_NUMERICAL_DESCRIPTOR = new RegExp(
  `\\[(?:[\\d.,^{}]+|${FUSION_LOCANTS}-${SIDE_LETTERS}(?::${FUSION_LOCANTS}-${SIDE_LETTERS})*|` +
    `${FUSION_LOCANTS}(?:[:;]${FUSION_LOCANTS})*|${SIDE_LETTERS}(?:,${SIDE_LETTERS})*)\\]`,
  'g'
);
/* Whether the letters of each component in a fusion descriptor name consecutive sides (P-25.3.1.3:
   [def], [mna] going on from the last side to a): `bifenil` in [1,1′-bifenil] is a word. */
function sideRuns(descriptor) {
  return [...descriptor.matchAll(/(?<![a-z])[a-z](?:[′″‴]*[a-z])*/g)].every(([run]) => {
    const letters = run.replace(/[′″‴]/g, '');
    return [...letters].every(
      (letter, k) => !k || letter === 'a' || letter.charCodeAt(0) === letters.charCodeAt(k - 1) + 1
    );
  });
}
export function normalizeEnclosingMarks(text) {
  const descriptors = [];
  const masked = String(text).replace(IUPAC_NUMERICAL_DESCRIPTOR, descriptor =>
    sideRuns(descriptor) ? '\uE000' + (descriptors.push(descriptor) - 1) + '\uE000' : descriptor
  );
  return masked
    .replace(/[[{]/g, '(')
    .replace(/[\]}]/g, ')')
    .replace(/\uE000(\d+)\uE000/g, (_, index) => descriptors[+index]);
}

/* P-73.1.1.1: mononuclear parent cations, the hydride with one hydron added (azânio, fosfânio,
   oxidânio, sulfânio…), substituted like a parent hydride: trimetilsulfânio,
   benziltrifenilfosfânio. Their stems, before the ending "-io" (internal spelling: the accent is
   added by localizePortugueseSpelling). Nitrogen bonded to carbon is an aminium instead
   (P-73.1.2). */
export const MONONUCLEAR_CATION_STEMS = Object.freeze({
  N: 'azan',
  P: 'fosfan',
  As: 'arsan',
  Sb: 'estiban',
  O: 'oxidan',
  S: 'sulfan',
  Se: 'selan',
  Te: 'telan'
});

/* P-21.1, P-44.1.2: the neutral mononuclear parent hydrides that carry substituents when their
   atom is senior to carbon (tetrametilsilano, trimetilfosfano, trifenilborano), by element, the
   stem before the final "o"; in decreasing seniority (P-44.1.2: N > P > … > Si > … > B). */
export const MONONUCLEAR_PARENT_STEMS = Object.freeze({ P: 'fosfan', Si: 'silan', B: 'boran' });
/* P-21.2, P-68.3.1.2.1, P-68.3.1.3.1: acyclic parent hydrides of two heteroatoms, by name:
   elements, the bond between them, the bonds left on each for substituents, and the stem before
   the final vowel. Hydrazine is the preselected name of H2N–NH2 (not diazane); HN=NH is diazene.
   Numbered 1 and 2, not N and N′. */
export const HETERO_CHAIN_PARENTS = Object.freeze({
  hidrazina: Object.freeze({ elements: ['N', 'N'], bond: 1, room: [2, 2], base: 'hidrazin', vowel: 'a' }),
  diazeno: Object.freeze({ elements: ['N', 'N'], bond: 2, room: [1, 1], base: 'diazen', vowel: 'o' })
});
