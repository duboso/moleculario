/* The spellings of the substituent prefixes known before any name is read: the simple prefixes and those
   generated from the stems, with the traditional and retained groups. The tables are completed when this module
   loads and do not change after that; the other prefixes are read by their grammar (prefixes.js). */
import { ACIDS_OF_CARBONIC_ACYLS } from './carbonic-acyls.js';
import { REPLACED_ACID_PREFIXES } from './chalcogen-acyls.js';
import {
  IUPAC_BASE_PREFIX_SPELLINGS,
  IUPAC_BASE_SIMPLE_PREFIXES,
  MONONUCLEAR_STEMS,
  IUPAC_MULTIPLIERS,
  IUPAC_STEMS
} from './lexicon.js';
import {
  alkylPrefix,
  aminoPrefix,
  ringPrefix,
  oxyPrefix,
  alkylidenePrefix,
  chalcogenylPrefix,
  heteroChainylPrefix,
  hydrazinylPrefix,
  IUPAC_CONTRACTED_ALKOXY_MAX_LENGTH
} from './name-tree.js';
import { retainedChainParent, retainedAcylName } from './suffixes.js';
import { LONGEST_CHAIN_WITH_ANY_ATTACHMENT, IUPAC_SULFUR_ACYL_SUBSTITUENTS } from './prefix-structures.js';
/* Spellings of substituent prefixes accepted on input, mapped to their internal names, and the
   simple prefixes (P-16.9.1). They start from the lexicon's base tables and are completed with the
   generated prefixes by registerGeneratedPrefixes, at the end of this module. */
export const IUPAC_PREFIXES = { ...IUPAC_BASE_PREFIX_SPELLINGS };
/* Spellings of the simple prefixes, read on input as prefixes with no substituent of their own. */
const IUPAC_SIMPLE_PREFIX_NAMES = new Set(IUPAC_BASE_SIMPLE_PREFIXES);
export const isSimplePrefixName = name => IUPAC_SIMPLE_PREFIX_NAMES.has(name);
export const IUPAC_ALKYL_PREFIXES = Object.create(null);
export const IUPAC_ALKYLIDENE_PREFIXES = Object.create(null);
function registerPrefixSpelling(spelling, name) {
  IUPAC_PREFIXES[spelling.replace(/[^a-z0-9′]/g, '')] = name;
}
function registerSimplePrefix(name) {
  registerPrefixSpelling(name, name);
  IUPAC_SIMPLE_PREFIX_NAMES.add(name);
}
function registerPrefix(prefix) {
  registerPrefixSpelling(prefix.text, prefix.text);
  if (!prefix.compound) IUPAC_SIMPLE_PREFIX_NAMES.add(prefix.text);
}
/* The spellings of the traditional groups, read only (isopropil, isopropoxi). */
export const TRADITIONAL_GROUPS = [];
/* The retained groups by name, as the trees of their systematic names. */
export const RETAINED_GROUPS = new Map();
/* Completes the prefix tables with the prefixes generated from the stems: alkyl, alkoxy, alkylidene,
   cycloalkyl, acyl, alkanamido and alkyl-chalcogenyl groups (P-29, P-63.2.2, P-65.1.7, P-66.1.1.4.4).
   Runs once when the module loads; the tables are then frozen. */
function registerGeneratedPrefixes() {
  for (const { group, needsMark } of MONONUCLEAR_STEMS) if (!needsMark) registerPrefixSpelling(group, group);
  // P-31.1.4.2.4, P-32.1: the unsaturated groups without locants, not enclosed (N-etenilpropan-1-amina).
  registerPrefix(alkylPrefix(2, 1, [], [1]));
  registerPrefix(alkylPrefix(2, 1, [], [], [1]));
  // P-62.2.1.1.1: anilino.
  registerPrefix(aminoPrefix([ringPrefix(6, true, [])]));
  // P-63.2.2.2: fenoxi (N-fenoximetanamina).
  registerPrefix(oxyPrefix(ringPrefix(6, true, [])));
  // P-29.6.1, P-57.1.2: benzil, benzilideno, terc-butil and the groups made of them.
  const benzyl = alkylPrefix(1, 1, [{ loc: 1, prefix: ringPrefix(6, true, []) }]),
    tertButyl = alkylPrefix(3, 2, [{ loc: 2, prefix: alkylPrefix(1, 1) }]);
  for (const prefix of [
    alkylidenePrefix(1, 1, [{ loc: 1, prefix: ringPrefix(6, true, []) }]),
    ...[benzyl, tertButyl].flatMap(group => [
      group,
      ...[
        'oxi',
        'peroxi',
        'sulfanil',
        'selanil',
        'telanil',
        'disulfanil',
        'diselanil',
        'ditelanil',
        'sulfinil',
        'sulfonil'
      ].map(ending => chalcogenylPrefix(group, ending))
    ])
  ]) {
    RETAINED_GROUPS.set(prefix.text, prefix);
    registerPrefix(prefix);
  }
  // P-68.3.1.2.1: N-hidrazinilacetamida.
  registerPrefix(hydrazinylPrefix('hidrazin', 1, []));
  // P-68.4.1.1: trissulfanil is -S-S-SH; three -SH groups are tris(sulfanil).
  for (const element of ['oxidan', 'sulfan', 'selan', 'telan'])
    for (let count = 3; count <= 10; count++) {
      const prefix = heteroChainylPrefix(IUPAC_MULTIPLIERS[count] + element + 'o', 1);
      RETAINED_GROUPS.set(prefix.text, prefix);
      registerPrefix(prefix);
    }
  // Traditional names of groups in general use, read only: the names given have the systematic ones.
  const methyl = loc => ({ loc, prefix: alkylPrefix(1, 1) }),
    phenyl = { loc: 1, prefix: ringPrefix(6, true, []) };
  for (const [name, group] of [
    ['isopropil', alkylPrefix(3, 2)],
    ['isobutil', alkylPrefix(3, 1, [methyl(2)])],
    ['secbutil', alkylPrefix(4, 2)],
    ['isopentil', alkylPrefix(4, 1, [methyl(3)])],
    ['neopentil', alkylPrefix(3, 1, [methyl(2), methyl(2)])],
    ['vinil', alkylPrefix(2, 1, [], [1])],
    ['alil', alkylPrefix(3, 1, [], [2])],
    ['propargil', alkylPrefix(3, 1, [], [], [2])],
    ['isopropenil', alkylPrefix(3, 2, [], [1])],
    ['fenetil', alkylPrefix(2, 1, [{ ...phenyl, loc: 2 }])],
    ['tritil', alkylPrefix(1, 1, [phenyl, phenyl, phenyl])]
  ]) {
    const oxy = chalcogenylPrefix(group, 'oxi');
    for (const [spelling, prefix] of [
      [name, group],
      [name + 'oxi', oxy],
      [name.replace(/il$/, 'oxi'), oxy],
      [name + 'sulfanil', chalcogenylPrefix(group, 'sulfanil')],
      [name + 'amino', aminoPrefix([group])]
    ]) {
      RETAINED_GROUPS.set(spelling, prefix);
      registerPrefixSpelling(spelling, spelling);
      TRADITIONAL_GROUPS.push(spelling);
      IUPAC_SIMPLE_PREFIX_NAMES.add(spelling);
    }
  }
  registerPrefixSpelling('acetoxi', 'acetiloxi');
  registerPrefix(aminoPrefix([benzyl]));
  registerPrefix(aminoPrefix([tertButyl]));
  // P-65.1.7.1: benzoyl comes from the retained benzoic acid; acetyl and formyl are accepted on input.
  registerSimplePrefix('benzoil');
  // P-65.2.1.5: N-carbonocianidoil-N-metil…
  for (const name of Object.keys(ACIDS_OF_CARBONIC_ACYLS)) registerSimplePrefix(name);
  for (const [spelling, name] of [
    ['acetil', 'etanoil'],
    ['acetyl', 'etanoil'],
    ['formil', 'metanoil'],
    ['formyl', 'metanoil'],
    ['benzoyl', 'benzoil'],
    ['benzyl', 'benzil']
  ])
    registerPrefixSpelling(spelling, name);
  for (const [lengthText, stem] of Object.entries(IUPAC_STEMS)) {
    const length = +lengthText;
    // P-32.1: unsubstituted cycloalkyl prefixes are simple prefixes.
    if (length >= 3)
      for (const ending of ['il', 'ilideno'])
        registerPrefixSpelling('ciclo' + stem + ending, 'ciclo' + stem + ending);
    // P-66.1.1.4.4: unsubstituted alkanamido prefixes are simple prefixes; those of the retained
    // amides are formed from them (acetamido, formamido).
    const retainedAmide = retainedChainParent('amide', length, 1)?.name,
      amido = retainedAmide ? retainedAmide.slice(0, -1) + 'o' : stem + 'anamido';
    registerPrefixSpelling(amido, amido);
    if (retainedAmide) registerPrefixSpelling(stem + 'anamido', amido);
    // P-65.1.7: unsubstituted acyl prefixes (alkanoyl, cycloalkanecarbonyl) are simple prefixes;
    // a retained acid gives its own (acetil, formil), the systematic spelling being read as it.
    const retainedAcyl = retainedAcylName(length);
    registerSimplePrefix(retainedAcyl ?? stem + 'anoil');
    // P-65.1.7.2.2: metanimidoil, etanimidoil.
    registerSimplePrefix(stem + 'animidoil');
    if (retainedAcyl) registerPrefixSpelling(stem + 'anoil', retainedAcyl);
    // A cycloalkanecarbonyl prefix is enclosed, like every acyl prefix of a "-carboxylic acid"
    // (P-16.5.1: 4-(ciclo-hexanocarbonil)benzoico, N,N-di(ciclo-hexanocarbonil)).
    if (length >= 3) registerPrefixSpelling('ciclo' + stem + 'anocarbonil', 'ciclo' + stem + 'anocarbonil');
    // A longer chain is provided with its free valence on an end only: the table grows with the square.
    const attachments = length > LONGEST_CHAIN_WITH_ANY_ATTACHMENT ? 1 : length;
    for (let attachment = 1; attachment <= attachments; attachment++) {
      const alkyl = alkylPrefix(length, attachment);
      IUPAC_ALKYL_PREFIXES[alkyl.text] = { length, attachment };
      registerPrefix(alkyl);
      if (attachment === 1) registerPrefixSpelling(stem + 'an-1-il', alkyl.text);
      const alkoxy = chalcogenylPrefix(alkyl, 'oxi');
      registerPrefix(alkoxy);
      // Uncontracted alkoxy names are also read in contracted form (pentoxy for pentyloxy).
      if (attachment === 1 && length > IUPAC_CONTRACTED_ALKOXY_MAX_LENGTH)
        registerPrefixSpelling(stem + 'oxi', alkoxy.text);
      for (const ending of ['peroxi', 'sulfanil', 'selanil', 'telanil', 'sulfinil', 'sulfonil'])
        registerPrefix(chalcogenylPrefix(alkyl, ending));
      if (attachment === 1) registerPrefix(aminoPrefix([alkyl]));
    }
  }
  for (const name of [...Object.keys(IUPAC_SULFUR_ACYL_SUBSTITUENTS), ...Object.keys(REPLACED_ACID_PREFIXES)])
    registerPrefixSpelling(name, name);
  for (const [lengthText] of Object.entries(IUPAC_STEMS)) {
    const length = +lengthText;
    for (let attachment = 1; attachment <= length; attachment++) {
      const preferredAttachment = Math.min(attachment, length + 1 - attachment),
        alkylidene = alkylidenePrefix(length, preferredAttachment);
      IUPAC_ALKYLIDENE_PREFIXES[alkylidene.text] = { length, attachment: preferredAttachment };
      registerPrefix(alkylidene);
      if (length === 1) registerPrefixSpelling('metanilideno', alkylidene.text);
    }
  }
}
registerGeneratedPrefixes();
for (const table of [IUPAC_PREFIXES, IUPAC_ALKYL_PREFIXES, IUPAC_ALKYLIDENE_PREFIXES]) Object.freeze(table);
/* The length of the longest spelling: how far a reader looks for one in a text. */
export const LONGEST_PREFIX_SPELLING = Math.max(...Object.keys(IUPAC_PREFIXES).map(text => text.length));
