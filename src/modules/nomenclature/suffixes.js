import { REPLACEMENT_CHALCOGENS } from './replacement-chalcogens.js';
import { IUPAC_COMPLEX_MULTIPLIERS, IUPAC_MULTIPLIERS } from './lexicon.js';
import { rememberByText } from './remember.js';
import { ANALOGUE_SUFFIX_FORMS, analogueClassesOf, patternLetters } from './suffix-analogues.js';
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
                     "nitrogen" (oxamide: N only) or "none" (formic acid: P-65.1.8; oxalic acid).
                     P-65.1.1.1, P-66.1.1.1.2, P-66.5.1.2.1, P-66.6.1.2.1
     attachedForm    for a chainEnd suffix, the attached suffix of the same class
     ionOf, charge   an ionic suffix (P-72.2.2.2, P-73.1.2): the anion of a group that has lost a
                     hydron (-oate, -olate: charge −1) or the cation of one that has gained one
                     (-aminium: +1), `ionOf` naming the suffix of the neutral group. Its class is
                     that of the neutral group; the structure carries the charge
     nitrogens       the places in `structure` of the nitrogen atoms N, N′, N′′… (default: all of them)
     pattern         the group of an analogue formed by functional replacement (suffix-analogues.js)
     skeletal        the suffix charges a skeletal atom of the parent instead of adding atoms (-ium)
     enclosedMultiple multiplied with bis, tris… and parentheses (P-16.9.2: benzene-1,2-bis(olate),
                     propane-1,3-bis(aminium)) */
export const IUPAC_MAX_MULTIPLIER_COUNT = Math.max(...Object.keys(IUPAC_MULTIPLIERS).map(Number));

const CARBOXYL = [
  ['C', -1, 1],
  ['O', 0, 2],
  ['O', 0, 1]
];
const OXYGEN_SUFFIX_FORMS = {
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
      { length: 1, count: 1, name: 'formico', substitution: 'all' },
      { length: 2, count: 1, name: 'acetico', substitution: 'all' },
      { length: 2, count: 2, name: 'oxalico', substitution: 'none' }
    ],
    attachedForm: 'carboxylicAcid'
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
  // P-67.1.1: phosphonic acid as a functional parent compound, its organyl groups cited as
  // prefixes (ácido fenilfosfônico); the mononuclear parent is the phosphorus atom itself.
  phosphonicParent: {
    class: 'phosphonicAcid',
    form: 'functionalParent',
    suffix: 'fosfonico',
    structure: [
      ['O', -1, 2],
      ['O', -1, 1],
      ['O', -1, 1]
    ],
    acid: true
  },
  // So are phosphinic acid, with two such prefixes (ácido metil(fenil)fosfínico), and phosphoric
  // acid, with none.
  phosphinicParent: {
    class: 'phosphinicAcid',
    form: 'functionalParent',
    suffix: 'fosfinico',
    structure: [
      ['O', -1, 2],
      ['O', -1, 1]
    ],
    acid: true
  },
  phosphoricParent: {
    class: 'phosphoricAcid',
    form: 'functionalParent',
    suffix: 'fosforico',
    structure: [
      ['O', -1, 2],
      ['O', -1, 1],
      ['O', -1, 1],
      ['O', -1, 1]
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
      { length: 1, count: 1, name: 'formamida', substitution: 'all', unlocatedAt: null },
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
  // P-66.1.6.1.1, P-66.4.1.2.1: the amide and the amidine of carbonic acid have retained names,
  // urea (N, N′) and guanidine (N, N′, N′′ for the imino nitrogen); their one carbon is the parent.
  urea: {
    class: 'urea',
    form: 'chainEnd',
    suffix: 'ureia',
    maxCount: 1,
    structure: [
      ['O', -1, 2],
      ['N', -1, 1],
      ['N', -1, 1]
    ],
    nSubstitutable: true,
    retainedChain: [{ length: 1, count: 1, name: 'ureia', substitution: 'nitrogen' }]
  },
  guanidine: {
    class: 'guanidine',
    form: 'chainEnd',
    suffix: 'guanidina',
    maxCount: 1,
    structure: [
      ['N', -1, 1],
      ['N', -1, 1],
      ['N', -1, 2]
    ],
    nSubstitutable: true,
    retainedChain: [{ length: 1, count: 1, name: 'guanidina', substitution: 'nitrogen' }]
  },
  // P-66.3.1: the hydrazide suffix includes the carbon at the end of a chain, as the amide one
  // does (butanohidrazida: C3H7-CO-NH-NH2).
  hydrazide: {
    class: 'hydrazide',
    form: 'chainEnd',
    suffix: 'hidrazida',
    structure: [
      ['O', -1, 2],
      ['N', -1, 1],
      ['N', 1, 1]
    ],
    nSubstitutable: true,
    retainedChain: [
      { length: 1, count: 1, name: 'formohidrazida', substitution: 'nitrogen' },
      { length: 2, count: 1, name: 'acetohidrazida', substitution: 'all' },
      { length: 2, count: 2, name: 'oxalohidrazida', substitution: 'nitrogen' }
    ],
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
      { length: 2, count: 1, name: 'acetonitrila', substitution: 'all' },
      { length: 2, count: 2, name: 'oxalonitrila', substitution: 'none' }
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
      { length: 1, count: 1, name: 'formaldeido', substitution: 'all' },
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
  // P-63.1.5: the chalcogen analogues of alcohols, after the thiols (P-41).
  selenol: { class: 'selenol', form: 'heteroatom', suffix: 'selenol', structure: [['Se', -1, 1]] },
  tellurol: { class: 'tellurol', form: 'heteroatom', suffix: 'telurol', structure: [['Te', -1, 1]] },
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
  },
  // P-72.2.2.2.1: anions of acids, "-ic acid" → "-ate" (butanoato, ciclo-hexanocarboxilato).
  oate: {
    class: 'acid',
    ionOf: 'acid',
    charge: -1,
    form: 'chainEnd',
    suffix: 'oato',
    maxCount: 2,
    structure: [
      ['O', -1, 2],
      ['O', -1, 1, -1]
    ],
    retainedChain: [
      { length: 1, count: 1, name: 'formato', substitution: 'all' },
      { length: 2, count: 1, name: 'acetato', substitution: 'all' },
      { length: 2, count: 2, name: 'oxalato', substitution: 'none' }
    ],
    attachedForm: 'carboxylate'
  },
  carboxylate: {
    class: 'acid',
    ionOf: 'carboxylicAcid',
    charge: -1,
    form: 'attached',
    suffix: 'carboxilato',
    structure: [
      ['C', -1, 1],
      ['O', 0, 2],
      ['O', 0, 1, -1]
    ],
    retainedBenzene: 'benzoato'
  },
  peroxoate: {
    class: 'peroxyAcid',
    ionOf: 'peroxyAcid',
    charge: -1,
    form: 'chainEnd',
    suffix: 'peroxoato',
    maxCount: 2,
    structure: [
      ['O', -1, 2],
      ['O', -1, 1],
      ['O', 1, 1, -1]
    ],
    attachedForm: 'carboperoxoate'
  },
  carboperoxoate: {
    class: 'peroxyAcid',
    ionOf: 'carboperoxoicAcid',
    charge: -1,
    form: 'attached',
    suffix: 'carboperoxoato',
    structure: [
      ['C', -1, 1],
      ['O', 0, 2],
      ['O', 0, 1],
      ['O', 2, 1, -1]
    ]
  },
  sulfonate: {
    class: 'sulfonicAcid',
    ionOf: 'sulfonicAcid',
    charge: -1,
    form: 'heteroatom',
    suffix: 'sulfonato',
    structure: [
      ['S', -1, 1],
      ['O', 0, 2],
      ['O', 0, 2],
      ['O', 0, 1, -1]
    ]
  },
  sulfinate: {
    class: 'sulfinicAcid',
    ionOf: 'sulfinicAcid',
    charge: -1,
    form: 'heteroatom',
    suffix: 'sulfinato',
    structure: [
      ['S', -1, 1],
      ['O', 0, 2],
      ['O', 0, 1, -1]
    ]
  },
  // P-72.2.2.2.2: anions of hydroxy compounds, "-ol" → "-olate" (propan-2-olato, benzeno-1,2-bis(olato)). Methoxide and
  // phenoxide are retained also with substituents; ethoxide, propoxide and butoxide only without them, as in
  // P-63.8.3 and P-77.2.2: 3-hydroxypropan-1-olate, 2-hydroxyethan-1-olate.
  olate: {
    class: 'alcohol',
    ionOf: 'alcohol',
    charge: -1,
    form: 'heteroatom',
    suffix: 'olato',
    enclosedMultiple: true,
    structure: [['O', -1, 1, -1]],
    retainedChain: [
      { length: 1, count: 1, name: 'metoxido', substitution: 'all' },
      { length: 2, count: 1, name: 'etoxido', substitution: 'none' },
      { length: 3, count: 1, name: 'propoxido', substitution: 'none' },
      { length: 4, count: 1, name: 'butoxido', substitution: 'none' }
    ],
    retainedBenzene: 'fenoxido'
  },
  thiolate: {
    class: 'thiol',
    ionOf: 'thiol',
    charge: -1,
    form: 'heteroatom',
    suffix: 'tiolato',
    enclosedMultiple: true,
    structure: [['S', -1, 1, -1]]
  },
  peroxolate: {
    class: 'hydroperoxide',
    ionOf: 'hydroperoxide',
    charge: -1,
    form: 'heteroatom',
    suffix: 'peroxolato',
    enclosedMultiple: true,
    structure: [
      ['O', -1, 1],
      ['O', 0, 1, -1]
    ]
  },
  // P-73.1.2: cations of amines, "-amine" → "-aminium" (N,N,N-trimetiletanamínio); anilinium is
  // retained.
  aminium: {
    class: 'amine',
    ionOf: 'amine',
    charge: 1,
    form: 'heteroatom',
    suffix: 'aminio',
    enclosedMultiple: true,
    structure: [['N', -1, 1, 1]],
    nSubstitutable: true,
    retainedBenzene: 'anilinio'
  },
  // P-73.1.1.2: a cation formed by adding a hydron to a skeletal atom of a parent hydride, "-ium"
  // → "-io" with the locant of that atom (piridin-1-io, 1,4-dioxano-1,4-di-io). The suffix adds no
  // atoms: it charges the skeletal atom, whose bonding number rises by one.
  ium: {
    class: 'ium',
    charge: 1,
    skeletal: true,
    bondChange: 1,
    form: 'heteroatom',
    suffix: 'io',
    structure: []
  },
  // P-73.2.2.1: a cation formed by removing a hydride from a carbon atom of a parent hydride,
  // "-ylium" → "-ílio" (propan-2-ílio, propano-1,3-bis(ílio)); a saturated chain or monocycle with
  // the cation at position 1 takes the contracted form of its substituent group (P-29.2:
  // metílio, propílio, ciclobutílio).
  ylium: {
    class: 'ylium',
    charge: 1,
    skeletal: true,
    bondChange: -1,
    form: 'heteroatom',
    suffix: 'ilio',
    enclosedMultiple: true,
    structure: []
  },
  // P-72.2.2.1: an anion formed by removing a hydron from a skeletal atom of a parent hydride,
  // "-ide" → "-eto" with the locant of that atom (metaneto, propan-2-eto, pyridin-1(2H)-ide →
  // piridin-1(2H)-eto). It charges the skeletal atom, whose bonding number falls by one.
  ide: {
    class: 'ide',
    charge: -1,
    skeletal: true,
    bondChange: -1,
    form: 'heteroatom',
    suffix: 'eto',
    structure: []
  },
  // P-72.3: an anion formed by adding a hydride to a skeletal atom, "-uide" → "-ueto" with its locant
  // (boranuide → boranueto, 1,1-dimetilborinan-1-ueto). The bonding number rises by one.
  uide: {
    class: 'ide',
    charge: -1,
    skeletal: true,
    bondChange: 1,
    form: 'heteroatom',
    suffix: 'ueto',
    structure: []
  },
  // P-72.2.2.2.3: anions of amines and imines, "-aminide", "-iminide" → "-amineto", "-imineto"
  // (etanamineto, butanimineto).
  aminide: {
    class: 'amine',
    ionOf: 'amine',
    charge: -1,
    form: 'heteroatom',
    suffix: 'amineto',
    enclosedMultiple: true,
    structure: [['N', -1, 1, -1]],
    nSubstitutable: true
  },
  iminide: {
    class: 'imine',
    ionOf: 'imine',
    charge: -1,
    form: 'heteroatom',
    suffix: 'imineto',
    structure: [['N', -1, 2, -1]]
  },
  // P-73.1.2.1, Table 7.4: cations of amides and nitriles, the neutral suffix with "-ium"
  // (benzamídio, N,N,N-trimetilacetamídio, butanobis(nitrílio), benzonitrílio).
  amidium: {
    class: 'amide',
    ionOf: 'amide',
    charge: 1,
    form: 'chainEnd',
    suffix: 'amidio',
    enclosedMultiple: true,
    structure: [
      ['O', -1, 2],
      ['N', -1, 1, 1]
    ],
    nSubstitutable: true,
    retainedChain: [
      { length: 1, count: 1, name: 'formamidio', substitution: 'nitrogen' },
      { length: 2, count: 1, name: 'acetamidio', substitution: 'all' }
    ],
    attachedForm: 'carboxamidium'
  },
  carboxamidium: {
    class: 'amide',
    ionOf: 'carboxamide',
    charge: 1,
    form: 'attached',
    suffix: 'carboxamidio',
    enclosedMultiple: true,
    structure: [
      ['C', -1, 1],
      ['O', 0, 2],
      ['N', 0, 1, 1]
    ],
    nSubstitutable: true,
    retainedBenzene: 'benzamidio'
  },
  nitrilium: {
    class: 'nitrile',
    ionOf: 'nitrile',
    charge: 1,
    form: 'chainEnd',
    suffix: 'onitrilio',
    multiplied: 'nitrilio',
    enclosedMultiple: true,
    structure: [['N', -1, 3, 1]],
    retainedChain: [
      { length: 1, count: 1, name: 'formonitrilio', substitution: 'none' },
      { length: 2, count: 1, name: 'acetonitrilio', substitution: 'all' }
    ],
    attachedForm: 'carbonitrilium'
  },
  carbonitrilium: {
    class: 'nitrile',
    ionOf: 'carbonitrile',
    charge: 1,
    form: 'attached',
    suffix: 'carbonitrilio',
    enclosedMultiple: true,
    structure: [
      ['C', -1, 1],
      ['N', 0, 3, 1]
    ],
    retainedBenzene: 'benzonitrilio'
  },
  // P-73.2.2.3: diazonium ions, –N⁺≡N, "-diazônio" (metanodiazônio, benzeno-1,4-bis(diazônio)).
  diazonium: {
    class: 'diazonium',
    charge: 1,
    form: 'heteroatom',
    suffix: 'diazonio',
    enclosedMultiple: true,
    structure: [
      ['N', -1, 1, 1],
      ['N', 0, 3]
    ]
  },
  // P-73.1.2: cations of imines, "-imine" → "-iminium" (N-metiletanimínio).
  iminium: {
    class: 'imine',
    ionOf: 'imine',
    charge: 1,
    form: 'heteroatom',
    suffix: 'iminio',
    enclosedMultiple: true,
    structure: [['N', -1, 2, 1]],
    nSubstitutable: true
  }
};
/* P-64.6.1, P-65.1.5, P-66.1.4, P-66.3.4, P-66.6.3: the chalcogen analogues of the carbonyl classes,
   =S, =Se or =Te in place of =O, are named by functional replacement in the suffix (-tiona, -tial,
   -tioamida, -carbotioamida, -tio-hidrazida, tioureia). Each has the entry of its oxygen class with the
   other element; none keeps a retained name but thiourea (P-66.1.4, P-65.1.5.2). Their kinds and
   classes are those of oxygen with the element appended ("amide=S"); oxygenKind gives the oxygen
   one. A carboxylic acid has two oxygen atoms to replace (P-65.1.5.1): "=S" is the O-acid -CS-OH, the
   parent of the thioacyl groups (etanotioil), "-S" the S-acid -CO-SH, both "-tioico" and told apart by
   the letter of the class word or of the ester group (S-ácido etanotioico, etanotioato de S-metila),
   and "=S-S" the acid -CS-SH (etano(ditioico)). Two such suffixes of a chain are multiplied by bis
   (hexanobis(tioico)). */
/* The kind or class of the analogue of an oxygen one with `element` in place of =O. */
export const analogueKind = (kind, element) => (element === 'O' ? kind : kind + '=' + element);
const REPLACEMENT = /(?:=(S|Se|Te))?(?:-(S|Se|Te))?$/;
export const oxygenKind = kind => (kind ? kind.replace(REPLACEMENT, '') : kind);
/* The element in place of =O in a kind, and that in place of the -O- of its acid group. */
export const chalcogenOfKind = kind => REPLACEMENT.exec(kind ?? '')[1] ?? 'O';
export const acidAtomOfKind = kind => REPLACEMENT.exec(kind ?? '')[2] ?? 'O';
/* The letters of the acid group of a kind, where its suffix does not tell the atoms, or ''. */
function acidLettersOfKind(kind) {
  const pattern = IUPAC_SUFFIX_FORMS[kind]?.pattern,
    base = oxygenKind(kind);
  if (pattern) return IUPAC_SUFFIX_FORMS[kind].acid ? patternLetters(pattern) : '';
  const located =
    !['peroxyAcid', 'carboperoxoicAcid', kind].includes(base) &&
    chalcogenOfKind(kind) !== acidAtomOfKind(kind);
  return located ? acidAtomOfKind(kind) : '';
}
/* The class word of an acid (P-65.1.5.1): "ácido", with the element of the hydroxy or analogous
   group of each of its `count` suffixes when the suffix does not tell where the replacing atom is
   (S-ácido, O-ácido; P-65.2.1.5, "O,O-acid": S,S-ácido butanobis(tioico)). */
export function acidClassWord(kind, count = 1) {
  const letters = acidLettersOfKind(kind);
  return (letters ? Array(count).fill(letters).join(',') + '-' : '') + 'ácido ';
}
const CHALCOGEN_SUFFIXES = Object.freeze({
  amide: ({ infix }) => ({ suffix: infix + 'amida' }),
  carboxamide: ({ infix }) => ({ suffix: 'carbo' + infix + 'amida' }),
  hydrazide: ({ infix }) => ({ suffix: infix + 'hidrazida' }),
  carbohydrazide: ({ infix }) => ({ suffix: 'carbo' + infix + 'hidrazida' }),
  aldehyde: ({ stem }) => ({ suffix: stem + 'al' }),
  // P-66.6.3, Table 6.4: carbotialdeído, carbosselenaldeído, carboteluraldeído.
  carbaldehyde: ({ infix }) => ({ suffix: 'carbo' + infix.slice(0, -1) + 'aldeido' }),
  ketone: ({ ketone }) => ({ suffix: ketone }),
  // P-65.1.5.3: etanoperoxotioico, naftaleno-2-carboperoxotioico (-CS-OOH).
  peroxyAcid: ({ infix }) => ({ suffix: 'peroxo' + infix.slice(0, -1) + 'oico', enclosedMultiple: true }),
  carboperoxoicAcid: ({ infix }) => ({ suffix: 'carboperoxo' + infix.slice(0, -1) + 'oico' }),
  urea: ({ infix }) => ({
    suffix: infix + 'ureia',
    retainedChain: [{ length: 1, count: 1, name: infix + 'ureia', substitution: 'nitrogen' }]
  })
});
function chalcogenSuffixForms() {
  const forms = {};
  for (const [base, spelled] of Object.entries(CHALCOGEN_SUFFIXES))
    for (const [element, chalcogen] of Object.entries(REPLACEMENT_CHALCOGENS)) {
      const entry = { ...OXYGEN_SUFFIX_FORMS[base] };
      delete entry.retainedBenzene;
      delete entry.retainedChain;
      forms[analogueKind(base, element)] = {
        ...entry,
        ...spelled(chalcogen),
        class: analogueKind(entry.class, element),
        structure: entry.structure.map(atom => (atom[2] === 2 ? [element, ...atom.slice(1)] : atom)),
        ...(entry.attachedForm ? { attachedForm: analogueKind(entry.attachedForm, element) } : {})
      };
    }
  for (const base of ['acid', 'carboxylicAcid'])
    for (const [element, { infix }] of Object.entries(REPLACEMENT_CHALCOGENS))
      for (const acidAtom of ['O', null, ...Object.keys(REPLACEMENT_CHALCOGENS)]) {
        // The atoms in place of =O and of -OH: "=S" and "-S" have the other one kept.
        const entry = { ...OXYGEN_SUFFIX_FORMS[base] },
          [double, single] = acidAtom === null ? ['O', element] : [element, acidAtom],
          replacement = (double === 'O' ? '' : '=' + double) + (single === 'O' ? '' : '-' + single),
          both = double !== 'O' && single !== 'O',
          // P-65.1.5.1: the infixes in alphabetical order, selenotioico.
          suffix =
            (both && double === single
              ? 'di' + infix
              : both
                ? [infix, REPLACEMENT_CHALCOGENS[single].infix].sort().join('')
                : infix
            ).slice(0, -1) + 'oico';
        delete entry.retainedBenzene;
        delete entry.retainedChain;
        forms[base + replacement] = {
          ...entry,
          class: entry.class + replacement,
          ...(base === 'acid'
            ? {
                suffix: both && double === single ? '(' + suffix + ')' : suffix,
                multiplied: suffix,
                enclosedMultiple: true,
                attachedForm: entry.attachedForm + replacement
              }
            : { suffix: 'carbo' + suffix }),
          structure: entry.structure.map(atom =>
            atom[0] === 'O' ? [atom[2] === 2 ? double : single, ...atom.slice(1)] : atom
          )
        };
      }
  return forms;
}
/* P-63.4.2, Table 6.1: the chalcogen analogues of the peroxols, by the atoms of the group in order, senior
   first: [atom bonded to the hydride, atom with the hydrogen, spelling]. */
const PEROXOL_ANALOGUES = [
  ['S', 'O', 'so-tioperoxol'],
  ['Se', 'S', 'ses-selenotioperoxol'],
  ['Se', 'O', 'seo-selenoperoxol'],
  ['Te', 'S', 'tes-telurotioperoxol'],
  ['Te', 'O', 'teo-teluroperoxol'],
  ['S', 'Se', 'sse-selenotioperoxol'],
  ['O', 'S', 'os-tioperoxol'],
  ['S', 'Te', 'ste-telurotioperoxol'],
  ['O', 'Se', 'ose-selenoperoxol'],
  ['Se', 'Se', 'diselenoperoxol'],
  ['O', 'Te', 'ote-teluroperoxol'],
  ['Te', 'Se', 'tese-selenoteluroperoxol'],
  ['S', 'S', 'ditioperoxol'],
  ['Se', 'Te', 'sete-selenoteluroperoxol'],
  ['Te', 'Te', 'diteluroperoxol']
];
export const peroxolKind = (first, last) =>
  first + last === 'OO' ? 'hydroperoxide' : `hydroperoxide-${first}${last}`;
export const PEROXOL_KINDS = Object.freeze(
  PEROXOL_ANALOGUES.map(([first, last]) => peroxolKind(first, last))
);
const PEROXOL_FORMS = Object.fromEntries(
  PEROXOL_ANALOGUES.flatMap(([first, last, suffix]) => {
    const kind = peroxolKind(first, last),
      common = { class: kind, form: 'heteroatom', enclosedMultiple: true };
    return [
      [
        kind,
        {
          ...common,
          suffix,
          structure: [
            [first, -1, 1],
            [last, 0, 1]
          ]
        }
      ],
      [
        `${kind}-ate`,
        {
          ...common,
          ionOf: kind,
          charge: -1,
          suffix: suffix + 'ato',
          structure: [
            [first, -1, 1],
            [last, 0, 1, -1]
          ]
        }
      ]
    ];
  })
);
/* A suffix that begins with the letters of its atoms, metano-SO-tioperoxol, is joined by a hyphen. */
export const isLetteredSuffix = suffix => /^(?:o|se?|te)(?:o|se?|te)-/.test(suffix);
export const IUPAC_SUFFIX_FORMS = Object.freeze({
  ...OXYGEN_SUFFIX_FORMS,
  ...chalcogenSuffixForms(),
  ...PEROXOL_FORMS,
  ...ANALOGUE_SUFFIX_FORMS
});
const SUFFIX_KINDS = Object.keys(IUPAC_SUFFIX_FORMS);
const kindsWhere = test => Object.freeze(SUFFIX_KINDS.filter(kind => test(IUPAC_SUFFIX_FORMS[kind])));

/* P-41: classes of characteristic groups in decreasing order of seniority. */
const SUFFIX_ACID_CLASSES = analogueClassesOf(['C', 'S', 'Se', 'Te'], 'Acid');
/* The class of the esters of an acid of one of these classes, and that acid. */
export const esterClass = acid => acid + 'Ester';
export const ACID_OF_ESTER = Object.freeze(
  Object.fromEntries(['peroxyAcid', ...SUFFIX_ACID_CLASSES].map(acid => [esterClass(acid), acid]))
);
const OXYGEN_SENIORITY = [
  'acid',
  'peroxyAcid',
  // P-41, P-42.1, Table 4.4: each acid is followed by its peroxy, imidic and hydrazonic acids, those of
  // carbon by those of sulfur, selenium and tellurium.
  ...SUFFIX_ACID_CLASSES,
  // P-42.2: carbonic acid and its analogues (carbonic-acids.js).
  'carbonicAcid',
  // P-42.3, P-42.4: the acids of phosphorus and boron that have hydrogen on the central atom, then
  // phosphoric acid.
  'phosphonicAcid',
  'phosphinicAcid',
  'boronicAcid',
  'phosphoricAcid',
  'anhydride',
  // Esters in the order of their acids: the carboxylic ones, then those of phosphorus.
  'ester',
  ...Object.keys(ACID_OF_ESTER),
  'carbonicEster',
  'phosphonicEster',
  'phosphinicEster',
  'phosphoricEster',
  // P-65.5: acyl halides, in the order of their acids.
  'acidHalide',
  'sulfonicHalide',
  'sulfinicHalide',
  'carbonicHalide',
  'amide',
  ...analogueClassesOf(['C', 'S', 'Se', 'Te'], 'amide'),
  // P-66.1.6.1.4: condensed ureas and guanidines, and the other diamides of the polycarbonic acids.
  'polycarbonicAmide',
  // P-41 (7b), P-66.1.6.1.1.5: the amides of carbonic acid follow those of the suffix acids.
  'urea',
  'guanidine',
  'guanidine/NN',
  'hydrazide',
  ...analogueClassesOf(['C', 'S', 'Se', 'Te'], 'hydrazide'),
  'imide',
  'nitrile',
  'aldehyde',
  'ketone',
  'alcohol',
  'thiol',
  'selenol',
  'tellurol',
  'hydroperoxide',
  ...PEROXOL_KINDS,
  'amine',
  'imine'
];
/* Table 4.4: each class is followed by its analogues with S, Se and Te; the carboxylic acids by
   their peroxy acids first, and then by their O-, S- and dithioic acids. */
const ANALOGUE_CLASSES = new Map();
for (const [kind, { pattern, class: own }] of Object.entries(IUPAC_SUFFIX_FORMS)) {
  const group = oxygenKind(kind);
  if (!pattern && kind !== group && own === kind)
    ANALOGUE_CLASSES.set(group, [...(ANALOGUE_CLASSES.get(group) ?? []), kind]);
}
const analogueClasses = group => ANALOGUE_CLASSES.get(group) ?? [];
export const IUPAC_FUNCTIONAL_GROUP_SENIORITY = Object.freeze(
  OXYGEN_SENIORITY.flatMap(group =>
    group === 'acid'
      ? [group]
      : [
          group,
          ...(group === 'peroxyAcid'
            ? [...analogueClasses(group), ...analogueClasses('acid').sort((a, b) => a.length - b.length)]
            : analogueClasses(group))
        ]
  )
);
const CLASS_RANKS = new Map(IUPAC_FUNCTIONAL_GROUP_SENIORITY.map((group, rank) => [group, rank]).reverse());
/* The place of a class in the order of seniority, 0 the senior one; −1 for what is no class. */
export const classRank = group => CLASS_RANKS.get(group) ?? -1;
export function suffixForm(kind) {
  return IUPAC_SUFFIX_FORMS[kind] || null;
}
/* P-72.2.2.2, P-73.1.2: the suffix of the anion (charge −1) or cation (+1) of the groups of a
   neutral suffix kind, or null when none is provided; the kind itself for charge 0 and for an
   ionic kind of that charge (-ium). */
export function ionicSuffixKind(kind, charge) {
  if (!charge || IUPAC_SUFFIX_FORMS[kind]?.charge === charge) return kind;
  return (
    SUFFIX_KINDS.find(
      other => IUPAC_SUFFIX_FORMS[other].ionOf === kind && IUPAC_SUFFIX_FORMS[other].charge === charge
    ) ?? null
  );
}
/* Spellings of each suffix for 1, 2, 3… groups (P-16.3: ol, diol, triol; al, dial). */
export const IUPAC_SUFFIX_BY_KIND = Object.freeze(
  Object.fromEntries(
    SUFFIX_KINDS.map(kind => {
      const entry = IUPAC_SUFFIX_FORMS[kind],
        spellings = { 1: entry.suffix };
      for (const [count, multiplier] of Object.entries(IUPAC_MULTIPLIERS)) {
        if (entry.maxCount && +count > entry.maxCount) continue;
        spellings[count] = entry.enclosedMultiple
          ? IUPAC_COMPLEX_MULTIPLIERS[count] + '(' + (entry.multiplied || entry.suffix) + ')'
          : (entry.elideMultiplierA ? multiplier.replace(/a$/, '') : multiplier) +
            (entry.multiplied || entry.suffix);
      }
      return [kind, Object.freeze(spellings)];
    })
  )
);
/* P-74.1.1: the suffixes of charged skeletal atoms, in the order of citation. */
export const SKELETAL_ION_KINDS = Object.freeze(['ium', 'ylium', 'ide', 'uide']);
export function suffixNeedsLinkingVowel(suffix) {
  return !/^[aeiou]/i.test(suffix) || isLetteredSuffix(suffix);
}
/* Suffixes whose nitrogen can carry substituents (N locants). */
export const IUPAC_N_SUBSTITUTABLE_SUFFIX_KINDS = kindsWhere(entry => entry.nSubstitutable);
/* Suffix kinds whose names take the class word "ácido" (P-65.1.1, P-65.3, P-67.1). */
export const IUPAC_ACID_SUFFIX_KINDS = kindsWhere(entry => entry.acid);
/* The atoms each suffix kind stands for (see the entry fields above). */
/* Whether the suffix group is double-bonded to the parent atom (-one, -imine): that atom then has
   no double bond in the parent. A suffix without atoms (-ium) is not. */
export function suffixDoubleBonded(kind) {
  const first = IUPAC_SUFFIX_FORMS[kind]?.structure[0];
  return Boolean(first) && first[2] !== 1;
}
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
/* The retained name of an unbranched acyclic, saturated parent of `length` carbons with `count`
   suffixes of `kind` (formic acid, acetamide, acetonitrile…), or null. */
export function retainedChainParent(kind, length, count) {
  return (
    IUPAC_SUFFIX_FORMS[kind]?.retainedChain?.find(
      entry => entry.length === length && entry.count === count
    ) ?? null
  );
}
/* The suffix of the amide of an acid, -NH2 in place of its -OH (acid → amide, sulfonicAcid → sulfonamide, imidicAcid →
   imidamide); null for an acid without -OH on its central atom (-OOH, -SH) and for a functional parent. */
const AMIDE_OF_CARBOXYLIC = Object.freeze({ acid: 'amide', carboxylicAcid: 'carboxamide' });
export const amideOfAcid = rememberByText(acid => {
  const { form, pattern } = IUPAC_SUFFIX_FORMS[acid] ?? {};
  if (!pattern) {
    const amide = AMIDE_OF_CARBOXYLIC[oxygenKind(acid)];
    return amide && acidAtomOfKind(acid) === 'O' ? analogueKind(amide, chalcogenOfKind(acid)) : null;
  }
  if (pattern.end !== 'O') return null;
  const isAmide = ({ form: other, pattern: own }) =>
    other === form &&
    own?.end === 'N' &&
    own.element === pattern.element &&
    own.doubles.join() === pattern.doubles.join();
  return SUFFIX_KINDS.find(kind => isAmide(IUPAC_SUFFIX_FORMS[kind])) ?? null;
});
/* The acid that has the suffix of `kind` and its hydrogen atom on oxygen (O-ácido etanotioico for S-ácido etanotioico):
   the one an acyl group is formed from. */
export function hydroxyAcid(kind) {
  const form = IUPAC_SUFFIX_FORMS[kind];
  if (!form?.acid || acidAtomOfKind(kind) === 'O') return kind;
  return (
    Object.keys(IUPAC_SUFFIX_FORMS).find(other => {
      const { acid, charge, suffix } = IUPAC_SUFFIX_FORMS[other];
      return acid && !charge && suffix === form.suffix && acidAtomOfKind(other) === 'O';
    }) ?? kind
  );
}
/* What a compound with a suffix is, among those that give acyl, acylamino and acylhydrazido groups: 'acid', 'amide' or
   'hydrazide'; null for the others. */
const ROLES = Object.freeze({
  amide: 'amide',
  carboxamide: 'amide',
  hydrazide: 'hydrazide',
  carbohydrazide: 'hydrazide'
});
export function suffixRole(kind) {
  const { acid, charge, pattern } = IUPAC_SUFFIX_FORMS[kind] ?? {};
  if (charge) return null;
  return acid
    ? 'acid'
    : ((pattern ? { N: 'amide', NN: 'hydrazide' }[pattern.end] : ROLES[oxygenKind(kind)]) ?? null);
}
/* The endings of the groups formed from a compound with one suffix, by the group (`suffix.forms` of a description,
   render.js), in place of that of its suffix or retained name:
     acyl   of an acid: "-ic acid" → "-yl" (etanoil, metanossulfonil), "-carboxylic acid" → "-carbonyl", and "-oyl"
            of an imidic or hydrazonic acid (etanimidoil; P-65.1.7.2)
     amido  of an amide or hydrazide: "-amide" → "-amido", "-hydrazide" → "-hydrazido" (P-66.1.1.4.4, P-66.3.2.3) */
const GROUP_ENDINGS = Object.freeze({
  acyl: [
    [/carboxilico$/, 'carbonil'],
    [/(?<=imid|hidrazon)ico$/, 'oil'],
    [/ico$/, 'il']
  ],
  amido: [[/(?<=amid|hidrazid)a$/, 'o']]
});
/* A suffix, or a retained name, with the ending of a group formed from its compound; null when it forms none. */
export function groupEnding(word, group) {
  const [pattern, ending] = GROUP_ENDINGS[group].find(([own]) => own.test(word)) ?? [];
  return pattern ? word.replace(pattern, ending) : null;
}
/* The acyl group of a retained acid: "-ic acid" becomes "-yl" (acetyl, formyl, oxalyl; P-65.1.7.2.1). */
export function retainedAcylName(length) {
  const acid = retainedChainParent('acid', length, 1);
  return acid ? acid.name.replace(/ico$/, 'il') : null;
}
