import { groupBy, norm } from '../constants.js';
import {
  LAMBDA_PATTERN,
  STANDARD_BONDING_NUMBERS,
  baseElement,
  bondingNumberOf,
  lambdaMark,
  markedElement
} from './bonding-numbers.js';
import { renameComponents, splitAdduct } from './adduct-names.js';
import { IUPAC_MULTIPLIERS, IUPAC_TABULATED_COUNT, numericalTerm, tabulate } from './numerical-terms.js';
export { IUPAC_MULTIPLIERS, numericalTerm };
/* ================= Nomenclatura IUPAC local =================
   Parser e gerador compartilham dados de cadeias, locantes, substituintes e sufixos.
   Grafos ou padrões ainda não cobertos retornam null, sem forçar um palpite. */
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

/* P-14.2.2, P-16.9.2: bis, tris, then the basic term with "kis" (tetrakis, undecakis) multiply
   compound or complex prefixes, and simple ones whose basic multiplied form would be ambiguous. */
export const IUPAC_COMPLEX_MULTIPLIERS = tabulate(count =>
  count === 2 ? 'bis' : count === 3 ? 'tris' : count >= 4 ? numericalTerm(count) + 'kis' : null
);
/* Base spellings of substituent prefixes (Portuguese and English) and their internal names. Alkyl,
   alkoxy, alkylidene, acyl and alkyl-chalcogenyl prefixes are generated in prefix-spellings.js; compound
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
  selanil: 'selanil',
  selanyl: 'selanil',
  telanil: 'telanil',
  tellanyl: 'telanil',
  // P-63.3.1: -SSH, -SeSeH, -TeTeH.
  disulfanil: 'disulfanil',
  disulfanyl: 'disulfanil',
  diselanil: 'diselanil',
  diselanyl: 'diselanil',
  ditelanil: 'ditelanil',
  ditellanyl: 'ditelanil',
  sulfo: 'sulfo',
  // P-72.6.1, P-72.6.2: anionic groups.
  oxido: 'oxido',
  sulfido: 'sulfido',
  carboxilato: 'carboxilato',
  carboxylato: 'carboxilato',
  sulfonato: 'sulfonato',
  fosfonato: 'fosfonato',
  phosphonato: 'fosfonato',
  arsonato: 'arsonato',
  sulfinato: 'sulfinato',
  sulfino: 'sulfino',
  selenono: 'selenono',
  selenino: 'selenino',
  telurono: 'telurono',
  tellurono: 'telurono',
  telurino: 'telurino',
  tellurino: 'telurino',
  hidroperoxi: 'hidroperoxi',
  hydroperoxy: 'hidroperoxi',
  carbonoperoxoil: 'carbonoperoxoil',
  carbonoperoxoyl: 'carbonoperoxoil',
  hydroperoxycarbonyl: 'carbonoperoxoil',
  carboxi: 'carboxi',
  carboxy: 'carboxi',
  carbamoil: 'carbamoil',
  carbamoyl: 'carbamoil',
  oxalo: 'oxalo',
  oxamoil: 'oxamoil',
  oxamoyl: 'oxamoil',
  carbamotioil: 'carbamotioil',
  carbamoselenoil: 'carbamoselenoil',
  carbamoteluroil: 'carbamoteluroil',
  sulfanilideno: 'sulfanilideno',
  ditiocarboxi: 'ditiocarboxi',
  selanilideno: 'selanilideno',
  telanilideno: 'telanilideno',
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
  arsono: 'arsono',
  // P-67.1.4.5.
  fluorosil: 'fluorosil',
  fluoril: 'fluoril',
  perfluoril: 'perfluoril',
  clorosil: 'clorosil',
  cloril: 'cloril',
  percloril: 'percloril',
  bromosil: 'bromosil',
  bromil: 'bromil',
  perbromil: 'perbromil',
  iodosil: 'iodosil',
  iodil: 'iodil',
  periodil: 'periodil',
  estibono: 'estibono',
  stibono: 'estibono',
  borono: 'borono',
  nitro: 'nitro',
  nitroso: 'nitroso',
  azido: 'azido',
  diazo: 'diazo',
  isociano: 'isociano',
  isocyano: 'isociano',
  isocianato: 'isocianato',
  isocyanato: 'isocianato',
  isotiocianato: 'isotiocianato',
  isothiocyanato: 'isotiocianato',
  isoselenocianato: 'isoselenocianato',
  isoselenocyanato: 'isoselenocianato',
  cianato: 'cianato',
  tiocianato: 'tiocianato',
  selenocianato: 'selenocianato',
  telurocianato: 'telurocianato',
  ciano: 'ciano',
  cyano: 'ciano',
  sulfamoil: 'sulfamoil',
  carbamimidoil: 'carbamimidoil',
  'C-hidroxicarbonimidoil': 'C-hidroxicarbonimidoil',
  'C,N-dihidroxicarbonimidoil': 'C,N-dihidroxicarbonimidoil',
  'C-hidroxicarbonohidrazonoil': 'C-hidroxicarbonohidrazonoil',
  carbamohidrazonoil: 'carbamohidrazonoil',
  hidrazinacarboximidoil: 'hidrazinacarboximidoil',
  hidrazinacarbohidrazonoil: 'hidrazinacarbohidrazonoil',
  carbamimidoyl: 'carbamimidoil',
  sulfamoyl: 'sulfamoil',
  acetamido: 'acetamido',
  benzamido: 'benzamido',
  fenil: 'fenil',
  phenyl: 'fenil'
});
/* P-16.9.1: prefixes that carry no substituent prefix of their own. The generated simple prefixes
   (alkyl, alkylidene, acyl…) are added in prefix-spellings.js. */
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
  'selanil',
  'telanil',
  'sulfo',
  'sulfino',
  'selenono',
  'selenino',
  'telurono',
  'telurino',
  'oxido',
  'sulfido',
  'carboxilato',
  'sulfonato',
  'sulfinato',
  'fosfonato',
  'arsonato',
  'hidroperoxi',
  'carbonoperoxoil',
  'carboxi',
  'carbamoil',
  'oxalo',
  'oxamoil',
  'carbamotioil',
  'carbamoselenoil',
  'carbamoteluroil',
  'sulfanilideno',
  'ditiocarboxi',
  'selanilideno',
  'telanilideno',
  'hidrazinacarbonil',
  'carbonofluoridoil',
  'carbonocloridoil',
  'carbonobromidoil',
  'carbonoiodidoil',
  'imino',
  'fosfono',
  'borono',
  'nitro',
  'nitroso',
  'azido',
  'diazo',
  'isociano',
  'isocianato',
  'isotiocianato',
  'isoselenocianato',
  'cianato',
  'tiocianato',
  'selenocianato',
  'telurocianato',
  'sulfamoil',
  'carbamimidoil',
  'carbamohidrazonoil',
  'hidrazinacarboximidoil',
  'hidrazinacarbohidrazonoil',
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
    ['tert-but', 'tercbut'],
    ['adamantane', 'adamantano', { wordEnd: true }],
    ['cubane', 'cubano', { wordEnd: true }],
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
    // P-21.2.3.1: disiloxane, trisilathiane.
    ['siloxane', 'siloxano', { wordEnd: true }],
    ['silathiane', 'silatiano', { wordEnd: true }],
    ['phosphane', 'fosfano', { wordEnd: true }],
    ['borane', 'borano', { wordEnd: true }],
    ['phosphanyl', 'fosfanil'],
    ['arsane', 'arsano', { wordEnd: true }],
    ['stibane', 'estibano', { wordEnd: true }],
    // The other Portuguese name of stibane, only read.
    ['antimonano', 'estibano', { wordEnd: true }],
    ['antimonanil', 'estibanil'],
    ['bismuthane', 'bismutano', { wordEnd: true }],
    ['germane', 'germano', { wordEnd: true }],
    ['stannane', 'estanano', { wordEnd: true }],
    ['plumbane', 'plumbano', { wordEnd: true }],
    ['stibanyl', 'estibanil'],
    ['bismuthanyl', 'bismutanil'],
    ['germyl', 'germil'],
    ['stannyl', 'estanil'],
    ['plumbyl', 'plumbil'],
    // Cationic substituent prefixes (P-73.6): azaniumyl, methanaminiumyl.
    ...[
      ['amin', 'amin'],
      ['azan', 'azan'],
      ['imin', 'imin'],
      ['phosphan', 'fosfan'],
      ['arsan', 'arsan'],
      ['stiban', 'estiban'],
      ['oxidan', 'oxidan'],
      ['sulfan', 'sulfan'],
      ['selan', 'selan'],
      ['tellan', 'telan'],
      ['guanidin', 'guanidin']
    ].flatMap(([english, localized]) => [
      [english + 'iumyl', localized + 'ioil'],
      // The two Portuguese spellings: that of the app, and one that is only read.
      [localized + 'iumil', localized + 'ioil'],
      [localized + 'ioil', localized + 'ioil']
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
    ['uide', 'ueto', { wordEnd: true }],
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
    ['selanyl', 'selanil'],
    ['tellanyl', 'telanil'],
    // Multiplying groups (P-15.3, multiplicative.js): 2,2′-oxydi(ethan-1-ol), 1,1′-methylenedibenzene.
    ['methylene', 'metileno'],
    // P-64.6.1, P-65.1.5, P-66.1.4: functional replacement by S, Se and Te.
    ['thiocyanato', 'tiocianato'],
    ['thio', 'tio'],
    ['telluro', 'teluro'],
    ['thione', 'tiona', { wordEnd: true }],
    ['thioate', 'tioato'],
    ['selenoate', 'selenoato'],
    ['telluroate', 'teluroato'],
    ['sulfanylidene', 'sulfanilideno'],
    ['selanylidene', 'selanilideno'],
    ['tellanylidene', 'telanilideno'],
    ['selone', 'selona', { wordEnd: true }],
    ['tellone', 'telona', { wordEnd: true }],
    ['thial', 'tial'],
    ['tellanal', 'telanal'],
    ['tioyl', 'tioil'],
    ['thioyl', 'tioil'],
    ['selenoyl', 'selenoil'],
    ['telluroyl', 'teluroil'],
    ['thioxo', 'sulfanilideno'],
    ['tioxo', 'sulfanilideno'],
    ['selenoxo', 'selanilideno'],
    ['telluroxo', 'telanilideno'],
    // Hydro prefixes (P-31.2): 3,4-dihydro-2H-pyran.
    ['hydro', 'hidro'],
    ['phenylene', 'fenileno'],
    ['disulfanediyl', 'disulfanodiil'],
    ['diselanediyl', 'diselanodiil'],
    ['sulfanediyl', 'sulfanodiil'],
    ['selanediyl', 'selanodiil'],
    ['tellanediyl', 'telanodiil'],
    ['azanediyl', 'azanodiil'],
    ['diyl', 'diil'],
    ['triyl', 'triil'],
    ['tetrayl', 'tetrail'],
    ['pentayl', 'pentail'],
    ['hexayl', 'hexail'],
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
    ['tellura', 'telura'],
    ['carboxylicacid', 'carboxilico'],
    ['carboperoxoicacid', 'carboperoxoico'],
    ['peroxoicacid', 'peroxoico'],
    ['sulfonicacid', 'sulfonico'],
    ['sulfinicacid', 'sulfinico'],
    ['phosphonicacid', 'fosfonico'],
    ['phosphinicacid', 'fosfinico'],
    ['phosphoricacid', 'fosforico'],
    ['phosphonate', 'fosfonato'],
    ['phosphinate', 'fosfinato'],
    ['phosphate', 'fosfato'],
    ['phosphoryl', 'fosforil'],
    ['phosphonoyl', 'fosfonoil'],
    ['phosphinoyl', 'fosfinoil'],
    ['phosphonato', 'fosfonato'],
    ['phosphono', 'fosfono'],
    // Rings with phosphorus: phospholane, phosphinine, phosphindole, 1-phosphabicyclo….
    ['phosph', 'fosf'],
    ['sulfamoyl', 'sulfamoil'],
    // P-65.1.3.1, P-66.4.1, P-66.1.6.1.1: imidic acids, amidines, urea and guanidine.
    ['imidicacid', 'imidico'],
    ['imidamide', 'imidamida'],
    ['imidamido', 'imidamido'],
    ['imidoyl', 'imidoil'],
    ['urea', 'ureia', { wordEnd: true }],
    ['guanidine', 'guanidina', { wordEnd: true }],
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
    // P-68.3.1.3.5.
    ['formazan', 'formazano', { wordEnd: true }],
    // At a word end only: inside a word, "amin" begins a Portuguese ending (amineto).
    ['amine', 'amina', { wordEnd: true }],
    ['amide', 'amida'],
    ['nitrile', 'nitrila'],
    ['thiol', 'tiol'],
    ['tellurol', 'telurol'],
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
   dissódio, dirrubídio, triclorossilil, benzenosselenol). The s/r-initial morphemes of this vocabulary
   are "sulf", "sil", "sel" and the metals; names are read and built in the undoubled internal form. */
const MORPHEMES_IN_S = 'sulf|sil|sel|sodio\\b',
  MORPHEMES_IN_R = '(?:rubidio|radio)\\b',
  SINGLE_JUNCTION = new RegExp(`([aeiou])(?=(${MORPHEMES_IN_S})|${MORPHEMES_IN_R})`, 'g'),
  PORTUGUESE_DOUBLED_JUNCTION = new RegExp(`([aeiou])(?:s(?=${MORPHEMES_IN_S})|r(?=${MORPHEMES_IN_R}))`, 'g');
/* Acordo Ortográfico (Base XVI, 1): a hyphen joins an element of the name to one that begins with h
   or with the vowel the first ends with: di-hidro, ciclo-hexano, aceto-hidrazida, tio-hipoclorito,
   2-metil-hexano, di-il, tri-iodometano, tetra-azaciclododecano, bi-imidazol, 6-amino-oxan-3-ol,
   hidroxi-imino (but tetrail, dieno: different vowels). Names are built and read in the internal
   form, without these hyphens, as in English. */
// Words that carry a hyphen of their own: cis-hex-2-eno, D-ribo-hexose, D-manno-oct-2-ulose.
const HYPHENATED_WORDS =
  '(?:cis|trans|rac|rel|sec|terc|tert|orto|meta|para|alfa|beta|gama|eritro|erythro|treo|threo|gl[iy]cero|ribo|arabino|lixo|lyxo|xilo|xylo|alo|allo|altro|gluco|manno|mano|gulo|ido|galacto|talo)';
const JUNCTIONS = Object.freeze(
  [
    // A single letter before the hyphen is a locant (N-hidroxi); "ch" is a digraph (chalcona).
    // Also after "de", its space removed (cloreto de N-hidroxietanimidoíla). Not inside a word: estanho.
    ['[a-z][abd-z](?<!den|estan)', 'h'],
    ['(?:di|tri|bi|sexi)', 'i'],
    ['oxi', 'i'],
    ['(?:tetr|pent|hex|hept|oct|non|dec|cos|cont)a', 'a'],
    ['(?:ox|ti|selen|telur|az|fosf|ars|estib|bismut|sil|germ|estan|plumb|bor|alumin|gal|ind|tal)a', 'a'],
    // The letters of a suffix keep their hyphen: metiltrisselano-OS-tioperoxol.
    ['[a-z](?<![aá]lc)o', 'o(?!(?:s|se|te)-)'],
    // terc-butil, di-terc-butil
    ['terc', 'but'],
    ['(?:di|tri|tetra|penta|hexa)', 'terc-?but']
  ].map(([prefix, next]) => ({
    joined: new RegExp(`(${prefix})(?=${next})`, 'g'),
    hyphenated: new RegExp(
      `(${prefix})(?<!(?<![a-z])${HYPHENATED_WORDS}${next === 'but' ? '(?<!terc)' : ''})-(?=${next})`,
      'g'
    )
  }))
);
/* The internal form of a Portuguese name: junction hyphens removed, doubled s and r undone. */
export function internalSpelling(text) {
  let internal = withoutNestedSuperscripts(text);
  if (text.includes('-'))
    for (const { hyphenated } of JUNCTIONS) internal = internal.replace(hyphenated, '$1');
  return internal.replace(PORTUGUESE_DOUBLED_JUNCTION, '$1');
}
/* The translations by the first two letters of their English token, in the order of the table. */
const TRANSLATIONS_BY_BEGINNING = groupBy(IUPAC_ENGLISH_TRANSLATIONS, ([token]) => token.slice(0, 2));
export function normalizeEnglishIUPACName(name) {
  const source = norm(name).replace(/\s+/g, '').replace(/[’']/g, '′');
  let normalized = '';
  for (let cursor = 0; cursor < source.length;) {
    const translation = TRANSLATIONS_BY_BEGINNING.get(source.slice(cursor, cursor + 2))?.find(
      ([token, , { wordEnd = false } = {}]) =>
        source.startsWith(token, cursor) &&
        !(wordEnd && /[a-z]/.test(source[cursor + token.length] ?? '')) &&
        // The Portuguese anion of a hydride is no English hydride: benzeneto, ciclohexaneto.
        !(/[ae]ne$/.test(token) && /^to(?![a-z])/.test(source.slice(cursor + token.length)))
    );
    if (translation) {
      normalized += translation[1];
      cursor += translation[0].length;
    } else normalized += source[cursor++];
  }
  return normalizeEnclosingMarks(internalSpelling(normalized));
}
/* The name of an acid's anion, "-ico" becoming "-ato" (P-65.6.1, acético → acetato); phosphoric
   acid contracts (P-67.1.3.2: fosfato). */
export function anionName(acid) {
  return acid.replace(/fosforico$/, 'fosfico').replace(/ico(\)*)$/, 'ato$1');
}
/* The acid whose anion is `anion`. */
export function acidOfAnion(anion) {
  return anion.replace(/ato(\)*)$/i, 'ico$1').replace(/fosfico$/i, 'fosforico');
}
/* P-67.1.3.2: the hydrogen atoms of a partial ester, before the anion name (hidrogenofosfato,
   di-hidrogenofosfato). */
export function hydrogenPrefix(count) {
  return count ? (count > 1 ? IUPAC_MULTIPLIERS[count] : '') + 'hidrogeno' : '';
}
/* Portuguese spelling of the internal name: s and r double after a vowel at a morpheme junction
   (metanossulfônico, dissulfeto) and accented morphemes take their written accents. The parser
   reverses both through norm() and internalSpelling. */
/* The accented stems of the metals in -io (salts.js). */
const METAL_STEMS = Object.freeze({
  alumin: 'alumín',
  gal: 'gál',
  escand: 'escând',
  lantan: 'lantân',
  titan: 'titân',
  vanad: 'vanád',
  crom: 'crôm',
  palad: 'palád',
  cer: 'cér',
  tal: 'tál',
  rad: 'rád'
});
const PORTUGUESE_ACCENTED_MORPHEMES = Object.freeze([
  [/carboxilico/g, 'carboxílico'],
  [/imidico/g, 'imídico'],
  [/sulfonico/g, 'sulfônico'],
  [/sulfinico/g, 'sulfínico'],
  [/selenonico/g, 'selenônico'],
  [/seleninico/g, 'selenínico'],
  [/teluronico/g, 'telurônico'],
  [/telurinico/g, 'telurínico'],
  [/hidrazonico/g, 'hidrazônico'],
  [/fosfonico/g, 'fosfônico'],
  [/fosfinico/g, 'fosfínico'],
  [/fosforico/g, 'fosfórico'],
  [
    /^(ácido (?:per)?)(cl|br|i)o(rico|mico|dico)\b/g,
    (_, before, first, rest) => before + first + (first === 'br' ? 'ô' : 'ó') + rest
  ],
  [/aldeido/g, 'aldeído'],
  // Monatomic ions of salts (salts.js): acetato de sódio.
  [/sodio\b/g, 'sódio'],
  [/^ion (?=\S)/, 'íon '],
  [/^oxido$/, 'óxido'],
  [/^(hidro)?peroxido(?= |$)/, '$1peróxido'],
  [/silicico$/, 'silícico'],
  // Mononuclear hydrides with a common name (mononuclear.js).
  // The letters of the atoms of a suffix: metano-SO-tioperoxol.
  [
    /(^|[-(])(o|se?|te)(o|se?|te)-(?=(?:tio|seleno|teluro)[a-z]*perox)/g,
    (_, before, first, last) =>
      before + [first, last].map(text => text[0].toUpperCase() + text.slice(1)).join('') + '-'
  ],
  [/^(\([^()]*\))?amonia$/, '$1amônia'],
  [/^(\([^()]*\))?agua$/, '$1água'],
  [/hidrogenio$/, 'hidrogênio'],
  [/potassio\b/g, 'potássio'],
  [/litio\b/g, 'lítio'],
  [/rubidio\b/g, 'rubídio'],
  [/cesio\b/g, 'césio'],
  [/magnesio\b/g, 'magnésio'],
  [/calcio\b/g, 'cálcio'],
  [/estroncio\b/g, 'estrôncio'],
  [/antimonio\b/g, 'antimônio'],
  [/germanio\b/g, 'germânio'],
  [/bario\b/g, 'bário'],
  [
    /\b((?:(?:di|tri|tetra)r?)?)(alumin|gal|escand|lantan|titan|vanad|crom|palad|cer|tal|rad)io(?=$|[ ,(])/g,
    (_, count, stem) => count + METAL_STEMS[stem] + 'io'
  ],
  [/\bniquel(?=\()/g, 'níquel'],
  [/\bmanganes(?=\()/g, 'manganês'],
  // Organometallic compounds (organometallics.js).
  [/berilio\b/g, 'berílio'],
  [/cadmio\b/g, 'cádmio'],
  [/mercurio\b/g, 'mercúrio'],
  // Cations of amines (P-73.1.2): etanamínio, anilínio; not their prefixes, metanaminioil.
  [/aminio(?!il)/g, 'amínio'],
  [/anilinio(?!il)/g, 'anilínio'],
  [/iminio(?!il)/g, 'imínio'],
  // Mononuclear parent cations (P-73.1.1.1): sulfânio, fosfânio, oxidânio.
  [
    /(azan|fosfan|arsan|estiban|oxidan|sulfan|selan|telan|fluoran|cloran|broman|iodan)io\b/g,
    (_, stem) => stem.slice(0, -2) + 'ânio'
  ],
  // Amidium and nitrilium ions (P-73.1.2.1): benzamídio, benzonitrílio.
  [/amidio/g, 'amídio'],
  [/uronio/g, 'urônio'],
  [/guanidinio(?!il)/g, 'guanidínio'],
  [/nitrilio/g, 'nitrílio'],
  // Diazonium ions (P-73.2.2.3): benzenodiazônio.
  [/diazonio/g, 'diazônio'],
  // Carbocations (P-73.2.2.1): propan-2-ílio, metílio.
  [/ilio\b/g, 'ílio'],
  [/hidrazinio\b/g, 'hidrazínio'],
  // Inorganic ions in salts: cloreto de amônio, hidróxido de sódio, óxido de cálcio.
  [/amonio\b/g, 'amônio'],
  [/hidroxido\b/g, 'hidróxido'],
  // P-63.8.1: metóxido de sódio, terc-butóxido de potássio.
  [/(met|et|prop|but|fen)oxido\b/g, '$1óxido'],
  // Cyanic acid and its analogues (P-65.2.2).
  [/^(ácido (?:tio|seleno|teluro|(?:ditio)?peroxi)?)cianico$/, '$1ciânico'],
  [/^((?:di|tri|tetra)?anidrido .*)cianico\b/, '$1ciânico'],
  [/^((?:di|tri)?)oxido(?= de )/g, '$1óxido'],
  // Carbonic acid and its analogues (P-65.2.1): carbâmico, carbônico, carbonoclorídico.
  [/carbamico/g, 'carbâmico'],
  [/carbonic([oa]s?)\b/g, 'carbônic$1'],
  [/imidica\b/g, 'imídica'],
  [/hidrazonic([oa]s?)\b/g, 'hidrazônic$1'],
  [/(fluor|clor|brom|iod|az|cian|cianat)idico(?=s?\b)/g, '$1ídico'],
  // The acids of the other elements (P-67.1): sulfúrico, borônico, arsínico, fosforamídico.
  [/(fosf|ars|estib|b)oric([oa]s?)\b/g, '$1óric$2'],
  [/(fosf|ars|estib|bor)onic([oa]s?)\b/g, '$1ônic$2'],
  [/(fosf|ars|estib|bor)inic([oa]s?)\b/g, '$1ínic$2'],
  [/sulfuric([oa]s?)\b/g, 'sulfúric$1'],
  [/ditionic([oa]s?)\b/g, 'ditiônic$1'],
  [/teluric([oa]s?)\b/g, 'telúric$1'],
  [/selenic([oa]s?)\b/g, 'selênic$1'],
  [/sulfamic([oa]s?)\b/g, 'sulfâmic$1'],
  [/nitridic([oa])\b/g, 'nitrídic$1'],
  [/(am|im|hidraz)idic([oa]s?)\b/g, '$1ídic$2'],
  [/^(ácido |anidrido .*\b)nitrico\b/g, '$1nítrico'],
  [
    /^(anidrido .*(?:per)?)(clor|brom|iod)ico\b/g,
    (_, start, stem) => start + { clor: 'clór', brom: 'bróm', iod: 'iód' }[stem] + 'ico'
  ],
  [/azinico\b/g, 'azínico'],
  // The hydrazides of nitric acid (P-67.1.2.6.3).
  [/^(hidrazida .*)nitrica$/, '$1nítrica'],
  [/azonic([oa])\b/g, 'azônic$1'],
  [/(fluor|clor|brom|iod|az|cian|cianat)idica\b/g, '$1ídica'],
  [/acetico/g, 'acético'],
  [/formico/g, 'fórmico'],
  [/oxalico/g, 'oxálico'],
  [/oxamico/g, 'oxâmico'],
  [/oila\b/g, 'oíla']
]);
/* The order of the class words. The internal one is that of the English names, "S-ácido etanotioico" and
   "piridina 1-óxido"; the Portuguese one has the class first: ácido S-etanotioico, 1-óxido de piridina,
   óxido de acetonitrila. Each function gives the other order as pieces of `name`, [text, start] with the place
   of the text in it, or start -1 for a joining word. */
// One letter for each acid group, or two for a peroxy one: S-, O,S-, OS-; of those of a chain of central atoms, S¹,S³-.
const ACID_LETTER = '(?:Se|Te|O|S){1,2}[⁰¹²³⁴⁵⁶⁷⁸⁹]*',
  ACID_LETTERS = `${ACID_LETTER}(?:,${ACID_LETTER})*-`,
  OXIDE_LOCANT = "(?:N[′']*[0-9⁰¹²³⁴⁵⁶⁷⁸⁹]*[′']*|\\d+[a-n]?[′']*)",
  // N-, N¹,N²-di.
  OXIDE_PLACES = `(?:${OXIDE_LOCANT}-|${OXIDE_LOCANT}(?:,${OXIDE_LOCANT})+-(?:di|tri|tetra))`,
  INTERNAL_ACID = new RegExp(`^(${ACID_LETTERS})(ácido )(.+)$`),
  INTERNAL_OXIDE = new RegExp(
    `^(.+)( )(${OXIDE_PLACES}?óxido|${OXIDE_PLACES}(?:sulfeto|seleneto|telureto))$|^(.+(?:nitrila|diazeno))( )(sulfeto|seleneto|telureto)$`
  ),
  // The letters belong to the acids with S, Se or Te in place of O only.
  PORTUGUESE_ACID = new RegExp(
    `^([áa]cido )(${ACID_LETTERS})(.*(?:tio|selen|telur).*(?:ic|os)[oa]\\)*)$`,
    'i'
  ),
  // Without a locant, an "óxido de" is that of a nitrile or a diazene, and not a salt (óxido de cálcio).
  PORTUGUESE_OXIDE = new RegExp(
    `^(${OXIDE_PLACES}(?:[óo]xido|sulfeto|seleneto|telureto))( de )(.+)$|^([óo]xido)( de )(.+(?:nitrila|diazeno))$|^(sulfeto|seleneto|telureto)( de )(.+(?:nitrila|diazeno))$`,
    'i'
  );
/* P-65.6.3.3.5: the salt of a partial ester cites the cation before the organyl groups, sulfato de sódio e
   dodecila; the internal name has the ester together, sulfato de dodecila e sódio. */
const ESTER_SALT = /^(\S+ de )(\S+(?:, \S+)* e \S+)$/,
  // Of a polyvalent group too: dipropanodioato de etila, metila e 1,4-fenileno.
  ORGANYL_WORD = /(?:ila|ileno)[)\]}]*$/i;
/* The pieces of such a name with its organyl words first, or last; null for another name. */
function esterSaltPieces(name, organylsFirst) {
  const [, opening, list] = ESTER_SALT.exec(name) ?? [];
  if (!list) return null;
  let at = opening.length;
  const words = list.split(/(, | e )/).flatMap((text, k) => {
      at += text.length;
      return k % 2 ? [] : [[text, at - text.length]];
    }),
    organyls = words.filter(([word]) => ORGANYL_WORD.test(word)),
    cations = words.filter(([word]) => !ORGANYL_WORD.test(word));
  if (!organyls.length || !cations.length) return null;
  const ordered = organylsFirst ? [...organyls, ...cations] : [...cations, ...organyls];
  return [
    [opening, 0],
    ...ordered.flatMap((word, k) => (k ? [[k === ordered.length - 1 ? ' e ' : ', ', -1], word] : [word]))
  ];
}
/* P-62.5: the class words of the oxides of amines and the like, and of their chalcogen analogues, by element. */
export const CHALCOGENIDE_WORDS = Object.freeze({ O: 'óxido', S: 'sulfeto', Se: 'seleneto', Te: 'telureto' });
export const CHALCOGENIDE_WORD = '(?:[óo]xid[oe]|sulfeto|sulfide|seleneto|selenide|telureto|telluride)';
/* The element of such a word, as it is read. */
export const elementOfChalcogenideWord = word =>
  ({ s: word[1] === 'u' ? 'S' : 'Se', t: 'Te' })[word[0].toLowerCase()] ?? 'O';
/* The class word that ends an amine oxide, N-óxido or N¹,N²-dióxido, or the oxide of a ring nitrogen atom,
   1-óxido: {start (the length of the name before it), locants (as written), element}, or null. */
const OXIDE_WORD = new RegExp(`\\s+(${OXIDE_PLACES})(${CHALCOGENIDE_WORD})$`, 'i');
export function readOxideWord(name) {
  const match = OXIDE_WORD.exec(name);
  if (!match) return null;
  const [written, multiplier] = match[1].replace(/'/g, '′').split(/-(?=[a-z]*$)/i),
    locants = written.split(',');
  return multiplier.toLowerCase() === (locants.length > 1 ? IUPAC_MULTIPLIERS[locants.length] : '')
    ? { start: match.index, locants, element: elementOfChalcogenideWord(match[2]) }
    : null;
}
function placed(texts) {
  let at = 0;
  return texts.map(text => [text, (at += text.length) - text.length]);
}
const joined = pieces => pieces.map(([text]) => text).join('');
function portugueseOrder(name) {
  const acid = INTERNAL_ACID.exec(name);
  if (acid) return joined([acid[2], acid[1], acid[3]].map(text => [text]));
  const oxide = INTERNAL_OXIDE.exec(name)?.slice(1).filter(Boolean);
  if (oxide) return `${oxide[2]} de ${oxide[0]}`;
  const salt = esterSaltPieces(name, false);
  return salt ? joined(salt) : name;
}
export function internalOrderPieces(name) {
  const adduct = splitAdduct(name);
  if (adduct) {
    const pieces = [];
    let end = 0;
    for (const { name: component, start, isEnding } of adduct) {
      if (start > end) pieces.push([name.slice(end, start), end]);
      for (const [text, at] of isEnding ? [[component, 0]] : internalOrderPieces(component))
        pieces.push([text, at < 0 ? at : at + start]);
      end = start + component.length;
    }
    return end < name.length ? [...pieces, [name.slice(end), end]] : pieces;
  }
  const acid = PORTUGUESE_ACID.exec(name);
  if (acid) {
    const [word, letters, rest] = placed(acid.slice(1));
    return [letters, word, rest];
  }
  const oxide = PORTUGUESE_OXIDE.exec(name)?.slice(1).filter(Boolean);
  if (!oxide) return esterSaltPieces(name, true) ?? [[name, 0]];
  const [word, , rest] = placed(oxide);
  return [rest, [' ', -1], word];
}
export const internalOrder = name => joined(internalOrderPieces(name));
export function localizePortugueseSpelling(name) {
  if (typeof name !== 'string') return name;
  // Each component of an adduct has its own spelling.
  const adduct = renameComponents(name, localizePortugueseSpelling);
  if (adduct !== null) return adduct;
  let spelled = name
    .replace(SINGLE_JUNCTION, (_, vowel, inS) => vowel + (inS ? 's' : 'r'))
    // Not in the names of the halogen acid groups: iodosil, clorosil.
    .replace(/(fluoro|cloro|bromo|iodo)ssil(?!il|ox|a|in|ir|ol|et|ep|oc|on|ec)/g, '$1sil');
  for (const { joined } of JUNCTIONS) spelled = spelled.replace(joined, '$1-');
  for (const [pattern, accented] of PORTUGUESE_ACCENTED_MORPHEMES)
    spelled = spelled.replace(pattern, accented);
  return nestedSuperscripts(portugueseOrder(spelled));
}
/* P-23.7, Table 2.6: the retained names of von Baeyer hydrides, preferred also with substituents and
   heteroatoms (adamantan-1-ol, 2-oxaadamantano); their numbering is that of the von Baeyer name. By
   the stem of that name, without the ending "an". */
export const RETAINED_VON_BAEYER_STEMS = Object.freeze({
  'triciclo[3.3.1.1^3,7]dec': 'adamant',
  'pentaciclo[4.2.0.0^2,5.0^3,8.0^4,7]oct': 'cub'
});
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
/* P-31.1.5.2.1, P-31.1.7.1, P-31.1.7.2: the locant of a bond within one component of a spiro system or ring
   assembly, or between two components of an assembly, of the atoms at the locants a and b, primed (5′) or composite
   (1⁵): that of the first, or a compound one when the second does not follow it (1′(7′), 1¹(2¹)). As a number it is
   kept right after the first locant, the place of the second, counted from the component of the first, in the
   decimals below the primes. */
const COMPONENT_BOND_SCALE = 1e6;
const componentStart = locant => Math.floor(locant / COMPOSITE_LOCANT_BASE) * COMPOSITE_LOCANT_BASE,
  placeFrom = (start, locant) => Math.floor(locant + 1e-9) - start;
export function componentBondLocant(a, b) {
  const [first, second] = a < b ? [a, b] : [b, a],
    start = componentStart(first),
    place = placeFrom(start, second);
  return place === placeFrom(start, first) + 1 ? first : first + place / COMPONENT_BOND_SCALE;
}
/* The locants of the two atoms of such a bond: [first, second]. */
export function componentBondPositions(locant) {
  const first = Math.floor(locant * 100 + 1e-6) / 100,
    place = Math.round((locant - first) * COMPONENT_BOND_SCALE);
  return [first, place ? first + place - placeFrom(componentStart(first), first) : first + 1];
}
export function citeComponentBond(locant) {
  const [first, second] = componentBondPositions(locant);
  return citeLocant(first) + (componentBondLocant(first, second) === first ? '' : `(${citeLocant(second)})`);
}
/* The bond locant of two locants as read, the second null when it is the one that follows; NaN for a compound locant
   that is not one. */
export function readComponentBond(first, second) {
  if (second === null) return first;
  const locant = componentBondLocant(first, second),
    primes = loc => Math.round((loc - Math.floor(loc + 1e-9)) / PRIMED_LOCANT_OFFSET);
  return second > first && locant !== first && primes(first) === primes(second) ? locant : NaN;
}
/* P-31.1.5.2.1, P-31.1.6.2, P-31.1.7.1: the endings of the multiple bonds cited after a whole name, '-5-en',
   '-6,6′-dien', '-4-en-8-in'; null when they have no multiplier. `cite` writes a bond locant. */
export function multipleBondEndings(doubles, triples, cite) {
  const endings = [
    [doubles, 'en'],
    [triples, 'in']
  ].filter(([locants]) => locants.length);
  if (endings.some(([locants]) => locants.length > 1 && !IUPAC_MULTIPLIERS[locants.length])) return null;
  return endings
    .map(
      ([locants, word]) =>
        `-${locants.map(cite).join(',')}-${locants.length > 1 ? IUPAC_MULTIPLIERS[locants.length] : ''}${word}`
    )
    .join('');
}
/* The spelling {base, vowel, closing} of a hydride with these endings after its closing bracket: its final vowel is
   elided before another (P-31.1.1.2): …heptan]-5-eno, …nonano]-6,6′-dieno. */
export function withMultipleBonds(spelling, doubles, triples, cite) {
  if (!doubles.length && !triples.length) return spelling;
  const endings = multipleBondEndings(doubles, triples, cite),
    elides = (doubles.length || triples.length) === 1;
  return (
    endings && {
      base: spelling.base + (elides ? '' : spelling.vowel) + (spelling.closing ?? '') + endings,
      vowel: 'o',
      closing: ''
    }
  );
}
/* The text after the stem of a hydride whose name ends in `closing` (parentheses: ")" of espiro(…-indeno), "))" of
   espiro(…-bis(ciclo-hexano))): {vowel (the final vowel, elided or not, before them), rest (what follows them)};
   null for another text. */
export function afterClosing(text, closing) {
  const vowel = /^[aeiou]?/.exec(text)[0];
  return text.startsWith(closing, vowel.length)
    ? { vowel, rest: text.slice(vowel.length + closing.length) }
    : null;
}
/* Whether a monocycle has only double bonds, `doubles` of them. */
export const isCyclicCumulene = (stem, doubles, size) => /^ciclo/.test(stem) && doubles === size;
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
      // P-31.1.3.3: a ring of double bonds only (cicloundecaundecaeno).
      if (omitLocant || (kind === 'double' && isCyclicCumulene(stem, locants.length, highestLocant)))
        return stem + (locants.length > 1 ? 'a' : '') + multipleEnding;
      return (
        stem +
        (locants.length === 1 ? '-' : 'a-') +
        locants.map(citeBondLocant).join(',') +
        '-' +
        multipleEnding
      );
    }
  return (RETAINED_VON_BAEYER_STEMS[stem] ?? stem) + 'an';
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
/* P-14.3.5: a primed locant follows its unprimed one and precedes the locants with a letter
   (1 < 1′ < 1′′ < 1a < 1′a < 2). It is kept as a number between the two, so that locant sets
   compare numerically: each prime adds PRIMED_LOCANT_OFFSET, up to MAX_PRIMES (4′′ = 4.02). */
export const PRIMED_LOCANT_OFFSET = 0.01;
export const MAX_PRIMES = 4;
/* P-25.3.1.3: a fusion atom takes the locant of the position before it with a letter (4a, 8a),
   which follows that position and precedes the next (4 < 4a < 4b < 5). It is kept as a number
   between the two, above the primes: 4a = 4.05, 4′a = 4.06, 4b = 4.10. */
export const FUSION_LOCANT_STEP = 0.05;
export const FUSION_LETTERS = 'abcdefghijklmn';
/* One of these letters, as a range of a character class, for regular expressions. */
export const FUSION_LETTER_RANGE = 'a-n';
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
      // P-26.4.3.1: an atom of the chain of a phane has the number of its node alone.
      if (inner === 0) return String(unit);
      const number = Math.floor(inner + 1e-9),
        letter = Math.round((inner - number) / FUSION_LOCANT_STEP);
      // The position of a fused component may carry a letter, 1⁴ᵃ (P-31.2.3.3.4).
      return number >= 1 &&
        letter < SUPERSCRIPT_LETTERS.length &&
        Math.abs(inner - number - letter * FUSION_LOCANT_STEP) < 1e-6
        ? unit + superscriptDigits(number) + (letter ? SUPERSCRIPT_LETTERS[letter - 1] : '')
        : String(locant);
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
  return nitrogen?.at ? 'N' + '′'.repeat(nitrogen.primes) + superscriptLocant(nitrogen.at) : String(locant);
}
/* P-62.2.4.1.2, P-66.1.1.3.1.1, P-14.3.1: a locant on the nitrogen atom of a suffix group. With one
   such group it is N (N′ for the second nitrogen of a hydrazide); with several, the locant of the
   parent atom that bears the group is a superscript (N1, N3), and a second group on the same
   parent atom is primed (N′3). Kept as text ('N', 'N′', 'N1', 'N′3', 'N4′'), written with superscript
   digits (N¹, N′³, N⁴′). A composite locant (1⁴) is a superscript with a superscript (P-62.2.5.3), N1⁴ in the
   internal spelling, which has the digits of the first one on the line; N^(1⁴) in the name (nestedSuperscripts). */
export function nitrogenLocant(at = null, primes = 0) {
  return 'N' + '′'.repeat(primes) + (at === null ? '' : citeLocant(at));
}
function superscriptLocant(at) {
  const text = citeLocant(at);
  return new RegExp(`[${SUPERSCRIPT_DIGITS}]`).test(text)
    ? text
    : text
        .replace(/\d/g, digit => SUPERSCRIPT_DIGITS[+digit])
        .replace(/[a-n]/, letter => SUPERSCRIPT_LETTERS[FUSION_LETTERS.indexOf(letter)]);
}
/* N1⁴ as it is shown, N^(1⁴), and the internal spelling of what is typed: N^(1⁴), N^(1^4), N1^4. */
const nestedSuperscripts = name => name.replace(INTERNAL_NESTED, '$1^($2)');
/* A locant of readNitrogenLocant as a name has it, for messages. */
export const writtenNitrogenLocant = ({ at, primes }) =>
  nestedSuperscripts(citeLocant(nitrogenLocant(at, primes)) + '-').slice(0, -1);
export function withoutNestedSuperscripts(name) {
  if (!name.includes('^')) return name;
  return name.replace(TYPED_NESTED, (all, letter, enclosed, plain) => {
    const [unit, inner] = (enclosed ?? plain ?? '').split('^');
    return letter + unit + (inner ? superscriptDigits(inner) : '');
  });
}
/* {primes, at} of a nitrogen locant (at null when it has no superscript), or null. Accepts the
   superscript and plain digits, upper or lower case (as names are read after case folding). */
export function readNitrogenLocant(text) {
  const match = NITROGEN_LOCANT.exec(String(text));
  if (!match) return null;
  const [, primes, position = '', letter = '', outer = ''] = match;
  if (!position) return { primes: primes.length, at: null };
  const nested = NESTED_POSITION.exec(position),
    inDigits = digits => digits.replace(/\D/g, digit => SUPERSCRIPT_DIGITS.indexOf(digit)),
    ending =
      letter &&
      (SUPERSCRIPT_LETTERS.includes(letter) ? FUSION_LETTERS[SUPERSCRIPT_LETTERS.indexOf(letter)] : letter),
    at = nested
      ? Number(nested[1]) * COMPOSITE_LOCANT_BASE + readLocant(inDigits(nested[2]) + ending)
      : readLocant(inDigits(position) + ending + outer);
  return at >= 1 ? { primes: primes.length, at } : null;
}
export const SUPERSCRIPT_DIGITS = '⁰¹²³⁴⁵⁶⁷⁸⁹';
/* FUSION_LETTERS as superscripts. */
const SUPERSCRIPT_LETTERS = 'ᵃᵇᶜᵈᵉᶠᵍʰⁱʲᵏˡᵐⁿ';
/* The locant of a suffix nitrogen in a name, for regular expressions, without its letter N. */
export const NITROGEN_POSITION_PATTERN = `′*(?:[0-9${SUPERSCRIPT_DIGITS}]+[${FUSION_LETTER_RANGE}${SUPERSCRIPT_LETTERS}]?′*)?`;
const NITROGEN_LOCANT = new RegExp(
    `^[Nn](′*)(?:([0-9${SUPERSCRIPT_DIGITS}]+)([${FUSION_LETTER_RANGE}${SUPERSCRIPT_LETTERS}]?)(′*))?$`
  ),
  NESTED_POSITION = new RegExp(`^(\\d+)([${SUPERSCRIPT_DIGITS}]+)$`),
  INTERNAL_NESTED = new RegExp(
    `(?<![A-Za-z])(N′*)(\\d+[${SUPERSCRIPT_DIGITS}]+[${SUPERSCRIPT_LETTERS}]?)(?=[,-])`,
    'g'
  ),
  TYPED_NESTED = new RegExp(
    `(?<![A-Za-z])([Nn][′'’]*)(?:\\^\\((\\d+(?:\\^\\d+|[${SUPERSCRIPT_DIGITS}]+[${SUPERSCRIPT_LETTERS}]?)?)\\)|\\^?(\\d+\\^\\d+)|\\^(?=\\d))`,
    'g'
  );
/* A written locant, for regular expressions: a number, with the letter of a fusion atom (4a,
   P-25.3.1.3), the superscript of an interior atom (3a¹, P-25.3.3.3) and the prime of a second
   component (3′, P-24.5.1). */
// An interior atom next to a fusion heteroatom, which has a number without a letter
// (P-25.3.3.1.3), takes a superscript after the number alone (8¹).
// The primes after the letter only when there is one: with two ways of matching the primes of 5′′′,
// a long list of locants took exponential time.
export const LOCANT_PATTERN = `\\d+′{0,${2 * MAX_PRIMES}}(?:(?:[${FUSION_LETTER_RANGE}][${SUPERSCRIPT_DIGITS}]*|[${SUPERSCRIPT_DIGITS}]+[${SUPERSCRIPT_LETTERS}]?)′{0,${MAX_PRIMES}})?`;
/* A locant as the superscript of a symbol, Δ¹⁽¹⁰ᵃ⁾, and the locant so written. */
export const locantSuperscript = locant =>
  [...citeLocant(locant)]
    .map(ch => SUPERSCRIPT_DIGITS[ch] ?? SUPERSCRIPT_LETTERS[FUSION_LETTERS.indexOf(ch)] ?? ch)
    .join('');
export const readLocantSuperscript = text =>
  readLocant(
    [...text]
      .map(ch => {
        const digit = SUPERSCRIPT_DIGITS.indexOf(ch),
          letter = SUPERSCRIPT_LETTERS.indexOf(ch);
        return digit >= 0 ? digit : letter >= 0 ? FUSION_LETTERS[letter] : ch;
      })
      .join('')
  );
export function superscriptDigits(number) {
  return [...String(number)].map(digit => SUPERSCRIPT_DIGITS[+digit]).join('');
}
export const readSuperscript = text =>
  Number([...text].map(digit => SUPERSCRIPT_DIGITS.indexOf(digit)).join(''));
/* The numeric value of a written locant ("4" → 4, "4′" → 4.01, "4′′" → 4.02, "4a" → 4.05,
   "4′a" → 4.06, "3a¹" or "3a1" → 3.0501, "8¹" → 8.0001), or NaN. The primes are written after
   the number (4′a) or at the end (4a′, read the same). */
const COMPOSITE_WITH_LETTER = new RegExp(`^(\\d+)([${SUPERSCRIPT_DIGITS}]+)([${SUPERSCRIPT_LETTERS}])$`);
export function readLocant(written) {
  // The composite locant of a position with a letter (1⁴ᵃ) is read as such.
  const lettered = COMPOSITE_WITH_LETTER.exec(String(written));
  if (lettered)
    return (
      Number(lettered[1]) * COMPOSITE_LOCANT_BASE +
      fusionLocant(
        Number([...lettered[2]].map(ch => SUPERSCRIPT_DIGITS.indexOf(ch)).join('')),
        FUSION_LETTERS[SUPERSCRIPT_LETTERS.indexOf(lettered[3])]
      )
    );
  const text = String(written),
    match = /^(\d+)(?:(′*)([a-n])([0-9⁰¹²³⁴⁵⁶⁷⁸⁹]*)|([⁰¹²³⁴⁵⁶⁷⁸⁹]+))?(′*)$/i.exec(text);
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
const FUSION_LOCANTS = '\\d+[a-z]?′*(?:,\\d+[a-z]?′*)*',
  // The letters of the sides of a base component, several in peri-fusion ([def], [d′e′f′]).
  SIDE_LETTERS = '(?:[a-z]′*)+';
export const IUPAC_NUMERICAL_DESCRIPTOR = new RegExp(
  `\\[(?:[\\d.,^{}]+|${FUSION_LOCANTS}-${SIDE_LETTERS}(?::${FUSION_LOCANTS}-${SIDE_LETTERS})*|` +
    `${FUSION_LOCANTS}(?:[:;]${FUSION_LOCANTS})*|${SIDE_LETTERS}(?:,${SIDE_LETTERS})*)\\]`,
  'g'
);
/* Whether the letters of each component in a fusion descriptor name consecutive sides (P-25.3.1.3:
   [def], [mna] going on from the last side to a): `bifenil` in [1,1′-bifenil] is a word. */
function sideRuns(descriptor) {
  return [...descriptor.matchAll(/(?<![a-z])[a-z](?:′*[a-z])*/g)].every(([run]) => {
    const letters = run.replace(/′/g, '');
    return [...letters].every(
      (letter, k) => !k || letter === 'a' || letter.charCodeAt(0) === letters.charCodeAt(k - 1) + 1
    );
  });
}
export function normalizeEnclosingMarks(text) {
  if (!/[[\]{}]/.test(text)) return String(text);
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
  Te: 'telan',
  F: 'fluoran',
  Cl: 'cloran',
  Br: 'broman',
  I: 'iodan'
});

/* P-21.1, P-44.1.2: the neutral mononuclear parent hydrides that carry substituents when their
   atom is senior to carbon (tetrametilsilano, trimetilfosfano, trifenilborano), by element, the
   stem before the final "o"; in decreasing seniority (P-44.1.2, P-41: N > P > As > … > B). */
export const MONONUCLEAR_PARENT_STEMS = Object.freeze({
  P: 'fosfan',
  As: 'arsan',
  Sb: 'estiban',
  Bi: 'bismutan',
  Si: 'silan',
  Ge: 'german',
  Sn: 'estanan',
  Pb: 'plumban',
  B: 'boran'
});
/* P-68.4.3, P-68.5.1, P-62.5: those that are parents only with a nonstandard bonding number
   (tetrametoxi-λ⁴-sulfano, dicloro(metil)-λ³-iodano, the λ⁵-azanil of amine oxides). */
const LAMBDA_PARENT_STEMS = Object.freeze({
  N: 'azan',
  S: 'sulfan',
  Se: 'selan',
  Te: 'telan',
  F: 'fluoran',
  Cl: 'cloran',
  Br: 'broman',
  I: 'iodan'
});
/* P-72.2.2.1, P-72.3: the stems of the mononuclear anions, by the element: fosfaneto, silaneto, boranueto,
   iodanueto. The olates, thiolates and aminides are of other classes. */
export const MONONUCLEAR_ANION_STEMS = Object.freeze({
  // P-72.2.2.2.4: that of an amide (acetilazaneto); those of amines are aminides.
  ide: { N: 'azan', ...MONONUCLEAR_PARENT_STEMS },
  uide: { ...MONONUCLEAR_PARENT_STEMS, ...LAMBDA_PARENT_STEMS }
});
/* P-73.2.2.1: the stems of the mononuclear cations that have lost a hydride, before "-ílio": contracted in
   group 14 (trifenilsilílio), whole otherwise (fenilsulfanílio). */
export const MONONUCLEAR_YLIUM_STEMS = Object.freeze({
  ...{ Si: 'sil', Ge: 'germ', Sn: 'estan', Pb: 'plumb' },
  ...{ S: 'sulfan', Se: 'selan', Te: 'telan' }
});
/* P-21.1.2.1, P-14.1.3: the stem of a mononuclear parent by its symbol: fosfan, λ⁵-fosfan; or null.
   With fewer bonds than the standard number, or one more, the atom is that of a radical (P-71), not
   provided. */
export function mononuclearParentStem(symbol) {
  const excess = bondingNumberOf(symbol) - STANDARD_BONDING_NUMBERS[baseElement(symbol)];
  if (excess < 0 || excess % 2) return null;
  const element = baseElement(symbol),
    mark = lambdaMark(symbol),
    stem = MONONUCLEAR_PARENT_STEMS[element] ?? (mark ? LAMBDA_PARENT_STEMS[element] : null);
  return stem ? (mark ? mark + '-' : '') + stem : null;
}
/* P-29.3.1, P-68.1.2, P-68.2.2, P-68.3.2: the stem of its substituent groups: silil, fosfanil,
   λ⁶-sulfanil; or null. */
const CONTRACTED_GROUP_STEMS = Object.freeze({ Si: 'silil', Ge: 'germil', Sn: 'estanil', Pb: 'plumbil' });
export function mononuclearGroupStem(symbol) {
  return CONTRACTED_GROUP_STEMS[symbol] ?? (mononuclearParentStem(symbol)?.concat('il') || null);
}
/* The mononuclear parents by the stem of the hydride and of its groups:
   [{element, parent, group, needsMark}], for the name reader. */
export const MONONUCLEAR_STEMS = Object.freeze(
  [MONONUCLEAR_PARENT_STEMS, LAMBDA_PARENT_STEMS].flatMap(table =>
    Object.entries(table).map(([element, parent]) =>
      Object.freeze({
        element,
        parent,
        group: CONTRACTED_GROUP_STEMS[element] ?? parent + 'il',
        needsMark: table === LAMBDA_PARENT_STEMS
      })
    )
  )
);
/* A mark of the λ-convention at the end of the text before such a stem ("trimetil-λ⁵-"):
   {before, symbol}, or null when the stem needs one and has none. */
const TRAILING_MARK = new RegExp(`(?:^|-|(?<=\\())(${LAMBDA_PATTERN})-$`);
export function readStemMark(text, { element, needsMark }) {
  const mark = TRAILING_MARK.exec(text);
  if (!mark) return needsMark ? null : { before: text, symbol: element };
  return { before: text.slice(0, mark.index), symbol: markedElement(element, mark[1]) };
}
export function unenclose(text) {
  const t = normalizeEnclosingMarks(text);
  if (t[0] !== '(' || t.at(-1) !== ')') return t;
  let depth = 0;
  for (let i = 0; i < t.length; i++) {
    if (t[i] === '(') depth++;
    else if (t[i] === ')' && !--depth && i < t.length - 1) return t;
  }
  return t.slice(1, -1);
}
