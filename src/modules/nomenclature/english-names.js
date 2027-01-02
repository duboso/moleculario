/* Reading of English names, for the search: the name is put in the Portuguese form, which the readers of
   parser.js take (pyridin-2-amine → piridin-2-amina; acetyl chloride → cloreto de acetila). Each run of
   letters is divided into the elements of english-spellings.js, and the words of functional class names
   are put in the Portuguese order. A run with an unknown element gives null, never a guess. */
import { MORPHEMES, dividerInto, isFusionLetters } from './english-spellings.js';
import { organylWord } from './lexicon.js';

/* English element → Portuguese one. */
const PORTUGUESE = new Map();
for (const [portuguese, english] of MORPHEMES) {
  // An organyl word gets its "a" from its place in the name (ethyl acetate, acetato de etila).
  if (english.endsWith('yl') && !portuguese.endsWith('il')) continue;
  if (!PORTUGUESE.has(english)) PORTUGUESE.set(english, portuguese);
}
PORTUGUESE.set('hydrogen', 'hidrogeno');
PORTUGUESE.set('pyrido', 'pirido');
PORTUGUESE.set('phosphinous', 'fosfinoso');
for (const [english, portuguese] of [
  ['cyanate', 'cianato'],
  ['thiocyanate', 'tiocianato'],
  // General names of the anions of alcohols, in the systematic form.
  ['ether', 'eter'],
  ['ketone', 'cetona'],
  ['alcohol', 'alcool'],
  ['sulfoxide', 'sulfoxido'],
  ['sulfone', 'sulfona'],
  ['peroxide', 'peroxido'],
  ['hydroperoxide', 'hidroperoxido'],
  ['disulfide', 'disulfeto'],
  // Traditional groups (prefix-spellings.js).
  ['isopropyl', 'isopropil'],
  ['isobutyl', 'isobutil'],
  ['isopentyl', 'isopentil'],
  ['neopentyl', 'neopentil'],
  ['vinyl', 'vinil'],
  ['allyl', 'alil'],
  ['propargyl', 'propargil'],
  ['isopropenyl', 'isopropenil'],
  ['trityl', 'tritil'],
  ['isopropoxy', 'isopropoxi'],
  ['isobutoxy', 'isobutoxi'],
  ['acetoxy', 'acetoxi'],
  // Traditional acids and bivalent groups (general-names.js).
  ...[
    ['propion', 'propion'],
    ['butyr', 'butir'],
    ['laur', 'laur'],
    ['myrist', 'mirist'],
    ['palmit', 'palmit'],
    ['stear', 'estear'],
    ['ole', 'ole'],
    ['acryl', 'acril'],
    ['methacryl', 'metacril'],
    ['cinnam', 'cinam'],
    ['malon', 'malon'],
    ['succin', 'succin'],
    ['glutar', 'glutar'],
    ['adip', 'adip'],
    ['male', 'male'],
    ['fumar', 'fumar'],
    ['phthal', 'ftal'],
    ['isophthal', 'isoftal'],
    ['terephthal', 'tereftal'],
    ['salicyl', 'salicil'],
    ['lact', 'lact'],
    ['mal', 'mal'],
    ['citr', 'citr'],
    ['oxam', 'oxam'],
    ['pyruv', 'piruv'],
    ['nicotin', 'nicotin'],
    ['isonicotin', 'isonicotin']
  ].flatMap(([english, portuguese]) => [
    [english + 'ic', portuguese + 'ico'],
    [english + 'ate', portuguese + 'ato']
  ]),
  ['ethylene', 'etileno'],
  ['propylene', 'propileno'],
  ['vinylidene', 'vinilideno'],
  ['methoxide', 'metoxido'],
  ['ethoxide', 'etoxido'],
  ['propoxide', 'propoxido'],
  ['isopropoxide', 'isopropoxido'],
  ['butoxide', 'butoxido'],
  ['phenoxide', 'fenoxido']
])
  PORTUGUESE.set(english, portuguese);
for (const [english, portuguese] of [...PORTUGUESE]) {
  const also = (form, word = portuguese) => PORTUGUESE.has(form) || PORTUGUESE.set(form, word);
  // Bridges (1,4-methano, 1,4-etheno) and anionic prefixes (carboxylato).
  if (/(?:ane|ene|ate)$/.test(english)) also(english.replace(/e$/, 'o'));
  // The "e" elided before a vowel (indol-3-yl).
  if (/(?:ole|ine)$/.test(english)) also(english.slice(0, -1), portuguese.replace(/a$/, ''));
}
const divide = dividerInto(PORTUGUESE);

/* The names in "an" keep in Portuguese the vowel English does not have, but before another: furano,
   furano-2-carboxílico, furan-2-il. */
const VOWEL_FOLLOWS = /^(?:-\d+[a-n]?′*(?:\(\d+[a-n]?H\))?-)?[aeiouy]/;
function translated(text) {
  let known = true;
  const words = text.replace(/sulph/g, 'sulf').replace(/[a-z]+/g, (run, at, whole) => {
    if (run.length === 1 || (/^[\]:,]/.test(whole.slice(at + run.length)) && isFusionLetters(run)))
      return run;
    // as-indacene, cis-but-2-ene
    if (/^(?:as|cis|trans)$/.test(run) && whole[at + run.length] === '-') return run;
    const elements = divide(run);
    if (!elements) {
      known = false;
      return '';
    }
    let position = at;
    return elements
      .map(element => {
        position += element.length;
        if (/(?:fur|pyr)an$/.test(element)) {
          const word = PORTUGUESE.get(element).replace(/o$/, '');
          return VOWEL_FOLLOWS.test(whole.slice(position)) ? word : word + 'o';
        }
        return PORTUGUESE.get(element);
      })
      .join('');
  });
  return known ? words : null;
}

const MULTIPLIED = '(?:di|tri|tetra|penta|hexa|bis|tris)?',
  // The class words of a halide, an amide… (P-65.5, P-67.1.2.5).
  CLASS_WORD = new RegExp(
    `^${MULTIPLIED}(?:(?:fluor|chlor|brom|iod|cyan|az|am|hydraz|isocyan)ide|(?:iso)?(?:thio)?cyanate)$`
  ),
  // The classes of general use (general-names.js).
  GENERAL_CLASS = /^(?:ether|ketone|alcohol|sulfoxide|sulfone|(?:hydro)?peroxide|(?:di)?sulfide|selenide)$/,
  FEMININE = /(?:amida|hidrazida|azida)$/,
  ANION = /(?:ate|ite|ide)[)\]}]*$/,
  LETTERS = '(?:(?:Se|Te|O|S)(?:,(?:Se|Te|O|S))*-)?';
const joined = list => list.join(' e ');
/* The words of an ester or a salt after "de". */
const groupWord = word => {
  if (word === 'hydrogen') return 'hidrogenio';
  const portuguese = translated(word);
  return portuguese && (/yl[)\]}]*$/.test(word) ? organylWord(portuguese) : portuguese);
};
/* "<groups> <anion or class>" → "<anion or class> de <groups>". */
function ofGroups(head, groups) {
  const words = groups.map(groupWord);
  return head && words.every(Boolean) ? `${head} de ${joined(words)}` : null;
}
/* The Portuguese form of an English name, for the readers; null when some of it is not known. */
export function portugueseFromEnglish(name) {
  const words = name
    .trim()
    .replace(/[’']/g, '′')
    // P-74.1.1: the elided "-ide" of pent-1-yn-1-id-5-oate.
    .replace(/-id(?=-\d)/g, '-ide')
    // Capitals that begin words, not symbols or descriptors.
    .replace(/[A-Z](?=[a-z]{2})/g, letter => letter.toLowerCase())
    // The position of a side chain: alpha-chlorotoluene.
    .replace(/(?<=^|[-,])alpha(?=[-,])/gi, 'α')
    // N¹,N1′-methylenedi…
    .replace(/N(\d+)(?=′)/g, (_, digits) => 'N' + [...digits].map(digit => '⁰¹²³⁴⁵⁶⁷⁸⁹'[digit]).join(''))
    // The superscripts of a von Baeyer or spiro descriptor: dispiro[4.1.4⁷.2⁵].
    .replace(/\[[\d.,⁰¹²³⁴⁵⁶⁷⁸⁹]+\]/g, descriptor =>
      descriptor.replace(/[⁰¹²³⁴⁵⁶⁷⁸⁹]+(?:,[⁰¹²³⁴⁵⁶⁷⁸⁹]+)*/g, digits => '^' + digits.normalize('NFKD'))
    )
    .split(/\s+/);
  const last = words.at(-1),
    before = words.slice(0, -1);
  if (!before.length) return translated(last);
  // 2,2′-oxydi(ethane-1-sulfonic acid), ethanethioic S-acid
  const acid = new RegExp(`^(${LETTERS})acid([)\\]}]*)$`).exec(last);
  if (acid) {
    const portuguese = before.length === 1 && translated(before[0] + acid[2]);
    return portuguese ? `${acid[1]}acido ${portuguese}` : null;
  }
  // diacetic butanedioic bis(thioanhydride)
  const anhydride = /^(?:(bis|tris|tetrakis)\()?(.*?)anhydride\)?$/.exec(last);
  if (anhydride) {
    const group = anhydride[1]?.replace('kis', 'quis'),
      prefix = anhydride[2] && translated(anhydride[2]),
      acids = before.map(translated);
    return prefix !== null && acids.every(Boolean)
      ? `${group ? `${group}(${prefix}anidrido)` : `${prefix}anidrido`} ${acids.join(' ')}`
      : null;
  }
  if (GENERAL_CLASS.test(last)) return ofGroups(translated(last), before);
  const hydrohalide = /^(di|tri)?hydro(fluor|chlor|brom|iod)ide$/.exec(last);
  if (hydrohalide) {
    const base = portugueseFromEnglish(before.join(' '));
    return base && `${hydrohalide[1] ?? ''}${hydrohalide[2].replace('ch', 'c')}idrato de ${base}`;
  }
  const oxide = /^(.+-)?(di|tri)?oxide$/.exec(last);
  if (oxide && before.length === 1 && !/yl[)\]}]*$/.test(before[0])) {
    const portuguese = translated(before[0]);
    return portuguese && `${portuguese} ${oxide[1] ?? ''}${oxide[2] ?? ''}oxido`;
  }
  if (CLASS_WORD.test(last)) {
    // methylphosphonic dichloride, hexamethylphosphoric triamide, carbonic chloride bromide
    const at = before.findIndex(word => /(?:ic|ous)[)\]}]*$/.test(word));
    if (at === 0 && words.slice(1).every(word => CLASS_WORD.test(word))) {
      const classes = words.slice(1).map(translated),
        adjective = translated(words[0]);
      if (!adjective || !classes.every(Boolean)) return null;
      const ending = classes.length > 1 ? 'os' : classes.every(word => FEMININE.test(word)) ? 'a' : 'o';
      return `${joined(classes)} ${adjective.replace(/o([)\]}]*)$/, ending + '$1')}`;
    }
    return ofGroups(translated(last), before);
  }
  if (!ANION.test(last)) return null;
  // sodium hydrogen carbonate, methyl dihydrogen phosphate
  const hydrogen = before.length > 1 ? /^(di|tri)?hydrogen$/.exec(before.at(-1)) : null;
  if (hydrogen) before.pop();
  // ethane-1,2-diyl acetate propanoate: a polyvalent group with different acids.
  const anions = [last];
  while (/yl[)\]}]*$/.test(before[0]) && before.length > 1 && ANION.test(before.at(-1)))
    anions.unshift(before.pop());
  const translations = anions.map(translated),
    anion = translations.every(Boolean) && joined(translations);
  return ofGroups(anion && (hydrogen ? (hydrogen[1] ?? '') + 'hidrogeno' : '') + anion, before);
}
