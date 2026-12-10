import { IUPAC_MULTIPLIERS } from './lexicon.js';
/* Characteristic groups cited as suffixes (P-33, P-41, P-6x).

   One table, IUPAC_SUFFIX_FORMS, describes every suffix: the class of characteristic group it
   expresses (P-41), how it is cited, its spelling, the atoms it stands for and its other
   properties. Every other suffix table of the module is derived from it.

   A class of carbon-containing group has two suffixes (P-65.1.2, P-66.1.1, P-66.5.1, P-66.6.1):
     chainEnd   the suffix includes the carbon at the end of a chain: -oic acid, -al, -amide,
                -nitrile (butanoic acid). Only two such groups fit on a chain, one at each end.
     attached   the suffix adds its own carbon to the parent: -carboxylic acid, -carbaldehyde,
                -carboxamide, -carbonitrile (cyclohexanecarboxylic acid; propane-1,2,3-
                tricarboxylic acid).
   Other suffixes name a group on a parent atom (heteroatom): -ol, -one, -amine, -sulfonic acid.

   Entry fields
     class           P-41 class (IUPAC_FUNCTIONAL_GROUP_SENIORITY)
     form            chainEnd, attached or heteroatom
     suffix          spelling of one suffix; multiplied: spelling after a multiplying prefix
                     (default: suffix); elideMultiplierA: "a" of the multiplier elided (tetrol)
     maxCount        most suffixes of this kind on one parent, when limited
     structure       the atoms the suffix stands for: [element, attached to, bond order], where
                     "attached to" is -1 for the parent atom or the index of an earlier entry.
                     chainEnd suffixes include the parent's carbon, so it is not listed.
     nSubstitutable  its nitrogen can carry substituents (N locants)
     acid            the name takes the class word "ácido" (P-65.1.1, P-65.3, P-67.1)
     retainedBenzene retained name of benzene with this suffix at locant 1 (P-65.1.1.1,
                     P-66.6.1.1.1, P-66.1.1.1.1, P-66.5.1.1.1, P-66.3.1.1, P-63.1.1.1, P-62.2.1.1.1)
     retainedChain   retained names of a chain with this suffix that are preferred IUPAC names:
                     [{length, count, name, substitution}], substitution being "all" (acetic
                     acid; prefixes on its one free carbon cite no locant: chloroacetic acid),
                     "nitrogen" (formamide: N only) or "none" (formic acid: P-65.1.8; oxalic acid).
                     P-65.1.1.1, P-66.1.1.1.2, P-66.5.1.2.1, P-66.6.1.2.1
     attachedForm    for a chainEnd suffix, the attached suffix of the same class
     readAsSuffix    false when the parser reads the suffix by a rule of its own (-oic acid) */
export const IUPAC_MAX_MULTIPLIER_COUNT = Math.max(...Object.keys(IUPAC_MULTIPLIERS).map(Number));

const CARBOXYL = [
  ['C', -1, 1],
  ['O', 0, 2],
  ['O', 0, 1]
];
export const IUPAC_SUFFIX_FORMS = Object.freeze({
  acid: {
    class: 'acid',
    form: 'chainEnd',
    suffix: 'oico',
    maxCount: 2,
    structure: [
      ['O', -1, 2],
      ['O', -1, 1]
    ],
    acid: true,
    retainedChain: [
      { length: 1, count: 1, name: 'formico', substitution: 'none' },
      { length: 2, count: 1, name: 'acetico', substitution: 'all' },
      { length: 2, count: 2, name: 'oxalico', substitution: 'none' }
    ],
    attachedForm: 'carboxylicAcid',
    readAsSuffix: false
  },
  carboxylicAcid: {
    class: 'acid',
    form: 'attached',
    suffix: 'carboxilico',
    structure: CARBOXYL,
    acid: true,
    retainedBenzene: 'benzoico'
  },
  peroxyAcid: {
    class: 'peroxyAcid',
    form: 'chainEnd',
    suffix: 'peroxoico',
    maxCount: 2,
    structure: [
      ['O', -1, 2],
      ['O', -1, 1],
      ['O', 1, 1]
    ],
    acid: true,
    attachedForm: 'carboperoxoicAcid'
  },
  carboperoxoicAcid: {
    class: 'peroxyAcid',
    form: 'attached',
    suffix: 'carboperoxoico',
    structure: [
      ['C', -1, 1],
      ['O', 0, 2],
      ['O', 0, 1],
      ['O', 2, 1]
    ],
    acid: true
  },
  sulfonicAcid: {
    class: 'sulfonicAcid',
    form: 'heteroatom',
    suffix: 'sulfonico',
    structure: [
      ['S', -1, 1],
      ['O', 0, 2],
      ['O', 0, 2],
      ['O', 0, 1]
    ],
    acid: true
  },
  sulfinicAcid: {
    class: 'sulfinicAcid',
    form: 'heteroatom',
    suffix: 'sulfinico',
    structure: [
      ['S', -1, 1],
      ['O', 0, 2],
      ['O', 0, 1]
    ],
    acid: true
  },
  phosphonicAcid: {
    class: 'phosphonicAcid',
    form: 'heteroatom',
    suffix: 'fosfonico',
    structure: [
      ['P', -1, 1],
      ['O', 0, 2],
      ['O', 0, 1],
      ['O', 0, 1]
    ],
    acid: true
  },
  amide: {
    class: 'amide',
    form: 'chainEnd',
    suffix: 'amida',
    structure: [
      ['O', -1, 2],
      ['N', -1, 1]
    ],
    nSubstitutable: true,
    retainedChain: [
      { length: 1, count: 1, name: 'formamida', substitution: 'nitrogen' },
      { length: 2, count: 1, name: 'acetamida', substitution: 'all' },
      { length: 2, count: 2, name: 'oxamida', substitution: 'nitrogen' }
    ],
    attachedForm: 'carboxamide'
  },
  carboxamide: {
    class: 'amide',
    form: 'attached',
    suffix: 'carboxamida',
    structure: [
      ['C', -1, 1],
      ['O', 0, 2],
      ['N', 0, 1]
    ],
    nSubstitutable: true,
    retainedBenzene: 'benzamida'
  },
  sulfonamide: {
    class: 'sulfonamide',
    form: 'heteroatom',
    suffix: 'sulfonamida',
    structure: [
      ['S', -1, 1],
      ['N', 0, 1],
      ['O', 0, 2],
      ['O', 0, 2]
    ],
    nSubstitutable: true
  },
  sulfinamide: {
    class: 'sulfinamide',
    form: 'heteroatom',
    suffix: 'sulfinamida',
    structure: [
      ['S', -1, 1],
      ['N', 0, 1],
      ['O', 0, 2]
    ],
    nSubstitutable: true
  },
  hydrazide: {
    class: 'hydrazide',
    form: 'chainEnd',
    suffix: 'hidrazida',
    structure: [
      ['C', -1, 1],
      ['O', 0, 2],
      ['N', 0, 1],
      ['N', 2, 1]
    ],
    nSubstitutable: true,
    attachedForm: 'carbohydrazide'
  },
  carbohydrazide: {
    class: 'hydrazide',
    form: 'attached',
    suffix: 'carbohidrazida',
    structure: [
      ['C', -1, 1],
      ['O', 0, 2],
      ['N', 0, 1],
      ['N', 2, 1]
    ],
    nSubstitutable: true,
    retainedBenzene: 'benzohidrazida'
  },
  nitrile: {
    class: 'nitrile',
    form: 'chainEnd',
    suffix: 'onitrila',
    multiplied: 'nitrila',
    structure: [['N', -1, 3]],
    retainedChain: [
      { length: 1, count: 1, name: 'formonitrila', substitution: 'none' },
      { length: 2, count: 1, name: 'acetonitrila', substitution: 'all' }
    ],
    attachedForm: 'carbonitrile'
  },
  carbonitrile: {
    class: 'nitrile',
    form: 'attached',
    suffix: 'carbonitrila',
    structure: [
      ['C', -1, 1],
      ['N', 0, 3]
    ],
    retainedBenzene: 'benzonitrila'
  },
  aldehyde: {
    class: 'aldehyde',
    form: 'chainEnd',
    suffix: 'al',
    maxCount: 2,
    structure: [['O', -1, 2]],
    retainedChain: [
      { length: 1, count: 1, name: 'formaldeido', substitution: 'none' },
      { length: 2, count: 1, name: 'acetaldeido', substitution: 'all' }
    ],
    attachedForm: 'carbaldehyde'
  },
  carbaldehyde: {
    class: 'aldehyde',
    form: 'attached',
    suffix: 'carbaldeido',
    structure: [
      ['C', -1, 1],
      ['O', 0, 2]
    ],
    retainedBenzene: 'benzaldeido'
  },
  ketone: { class: 'ketone', form: 'heteroatom', suffix: 'ona', structure: [['O', -1, 2]] },
  alcohol: {
    class: 'alcohol',
    form: 'heteroatom',
    suffix: 'ol',
    elideMultiplierA: true,
    structure: [['O', -1, 1]],
    retainedBenzene: 'fenol'
  },
  thiol: { class: 'thiol', form: 'heteroatom', suffix: 'tiol', structure: [['S', -1, 1]] },
  hydroperoxide: {
    class: 'hydroperoxide',
    form: 'heteroatom',
    suffix: 'peroxol',
    structure: [
      ['O', -1, 1],
      ['O', 0, 1]
    ]
  },
  amine: {
    class: 'amine',
    form: 'heteroatom',
    suffix: 'amina',
    structure: [['N', -1, 1]],
    nSubstitutable: true,
    retainedBenzene: 'anilina'
  },
  imine: {
    class: 'imine',
    form: 'heteroatom',
    suffix: 'imina',
    structure: [['N', -1, 2]],
    nSubstitutable: true
  }
});
const SUFFIX_KINDS = Object.keys(IUPAC_SUFFIX_FORMS);
const kindsWhere = test => Object.freeze(SUFFIX_KINDS.filter(kind => test(IUPAC_SUFFIX_FORMS[kind])));

/* P-41: classes of characteristic groups in decreasing order of seniority. */
export const IUPAC_FUNCTIONAL_GROUP_SENIORITY = Object.freeze([
  'acid',
  'peroxyAcid',
  'sulfonicAcid',
  'sulfinicAcid',
  'phosphonicAcid',
  'anhydride',
  'ester',
  'acidHalide',
  'amide',
  'sulfonamide',
  'sulfinamide',
  'hydrazide',
  'imide',
  'nitrile',
  'aldehyde',
  'ketone',
  'alcohol',
  'thiol',
  'hydroperoxide',
  'amine',
  'imine'
]);
export function suffixForm(kind) {
  return IUPAC_SUFFIX_FORMS[kind] || null;
}
/* Spellings of each suffix for 1, 2, 3… groups (P-16.3: ol, diol, triol; al, dial). */
export const IUPAC_SUFFIX_BY_KIND = Object.freeze(
  Object.fromEntries(
    SUFFIX_KINDS.map(kind => {
      const entry = IUPAC_SUFFIX_FORMS[kind],
        spellings = { 1: entry.suffix };
      for (const [count, multiplier] of Object.entries(IUPAC_MULTIPLIERS)) {
        if (entry.maxCount && +count > entry.maxCount) continue;
        spellings[count] =
          (entry.elideMultiplierA ? multiplier.replace(/a$/, '') : multiplier) +
          (entry.multiplied || entry.suffix);
      }
      return [kind, Object.freeze(spellings)];
    })
  )
);
const READ_KINDS = kindsWhere(entry => entry.readAsSuffix !== false);
/* Suffix spellings read by the parser, with the number of groups each one expresses. */
export const IUPAC_SUFFIX_COUNT = Object.freeze(
  Object.fromEntries(
    READ_KINDS.flatMap(kind =>
      Object.entries(IUPAC_SUFFIX_BY_KIND[kind]).map(([count, suffix]) => [suffix, +count])
    )
  )
);
export const IUPAC_SUFFIXES = Object.keys(IUPAC_SUFFIX_COUNT)
  .sort((a, b) => b.length - a.length)
  .join('|');
/* The suffix kind of a spelling, multiplied or not: the kind whose ending it carries, the longest
   ending first (carboxamida before amida, tiol before ol). "nitrile" is the English spelling. */
const SUFFIX_ENDINGS = Object.freeze(
  [
    ...READ_KINDS.map(kind => [IUPAC_SUFFIX_FORMS[kind].multiplied || IUPAC_SUFFIX_FORMS[kind].suffix, kind]),
    ['nitrile', 'nitrile']
  ].sort((a, b) => b[0].length - a[0].length)
);
export function suffixKind(suffix) {
  return SUFFIX_ENDINGS.find(([ending]) => suffix.endsWith(ending))?.[1] || null;
}
export function suffixNeedsLinkingVowel(suffix) {
  return !/^[aeiou]/i.test(suffix);
}
/* Suffixes whose nitrogen can carry substituents (N locants). */
export const IUPAC_N_SUBSTITUTABLE_SUFFIX_KINDS = kindsWhere(entry => entry.nSubstitutable);
/* Suffixes cited with locants on the parent hydride: the heteroatom suffixes and the attached
   carbon suffixes (sulfonic acid, -ol…; -carboxylic acid, -carbaldehyde…). */
export const IUPAC_LOCATED_SUFFIX_KINDS = kindsWhere(entry => entry.form !== 'chainEnd');
/* Suffix kinds whose names take the class word "ácido" (P-65.1.1, P-65.3, P-67.1). */
export const IUPAC_ACID_SUFFIX_KINDS = kindsWhere(entry => entry.acid);
/* The atoms each suffix kind stands for (see the entry fields above). */
export const IUPAC_SUFFIX_STRUCTURES = Object.freeze(
  Object.fromEntries(SUFFIX_KINDS.map(kind => [kind, IUPAC_SUFFIX_FORMS[kind].structure]))
);
/* Retained names of benzene with one principal group at locant 1, preferred IUPAC names that
   accept substitution (benzoic acid, phenol, aniline…). */
export const IUPAC_RETAINED_BENZENE_PARENTS = Object.freeze(
  Object.fromEntries(
    kindsWhere(entry => entry.retainedBenzene).map(kind => [kind, IUPAC_SUFFIX_FORMS[kind].retainedBenzene])
  )
);
export const IUPAC_UNSATURATION_SUFFIX_INFO = Object.create(null);
for (const [countText, multiplier] of [[1, ''], ...Object.entries(IUPAC_MULTIPLIERS)]) {
  const count = +countText,
    doubleSuffix = multiplier + 'en',
    tripleSuffix = multiplier + 'in';
  IUPAC_UNSATURATION_SUFFIX_INFO[doubleSuffix] = { kind: 'double', count };
  IUPAC_UNSATURATION_SUFFIX_INFO[tripleSuffix] = { kind: 'triple', count };
}
Object.freeze(IUPAC_UNSATURATION_SUFFIX_INFO);
export const IUPAC_UNSATURATION_SUFFIXES = Object.keys(IUPAC_UNSATURATION_SUFFIX_INFO)
  .sort((a, b) => b.length - a.length)
  .join('|');
/* The retained name of an unbranched acyclic, saturated parent of `length` carbons with `count`
   suffixes of `kind` (formic acid, acetamide, acetonitrile…), or null. */
export function retainedChainParent(kind, length, count) {
  return (
    IUPAC_SUFFIX_FORMS[kind]?.retainedChain?.find(
      entry => entry.length === length && entry.count === count
    ) ?? null
  );
}
/* The acyl group of a retained acid: "-ic acid" becomes "-yl" (acetyl, formyl, oxalyl; P-65.1.7.2.1). */
export function retainedAcylName(length) {
  const acid = retainedChainParent('acid', length, 1);
  return acid ? acid.name.replace(/ico$/, 'il') : null;
}
