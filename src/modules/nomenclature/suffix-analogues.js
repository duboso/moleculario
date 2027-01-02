import { CHALCOGENS } from '../elements.js';
import { PEROXY_PAIRS, isPeroxyPair, lettersOfAcid, peroxyLetters } from './peroxy-groups.js';
import { infixedAdjective } from './replacement-infixes.js';
/* P-65.1.3, P-65.1.5, P-65.3.1, P-66.1.4, P-66.3.1, P-66.4, Table 4.3: the acids, amides and hydrazides
   of carbon, sulfur, selenium and tellurium whose suffix is formed by functional replacement. Each
   group is a pattern:
     element   the atom that bears it: C, S, Se or Te
     doubles   what is in place of each =O, in the order of REPLACEMENTS: one of them on C (carboxylic) and
               on S, Se and Te (sulfinic, seleninic, tellurinic), two in the sulfonic, selenonic and
               telluronic ones
     end       what is in place of the -OH: O, S, Se or Te (acids), a pair of peroxy-groups.js (peroxy acids:
               ácido metanossulfonoperoxoico, OS-etano(tioperoxoico)), N (amides) or NN (hydrazides)
   with N for =NH or -NH2 and NN for =N-NH2 or -NH-NH2. The carboxylic acids and peroxy acids -CO-OOH and -CS-OOH
   are of suffixes.js. */
const REPLACEMENTS = [...CHALCOGENS, 'N', 'NN'],
  ENDS = [...REPLACEMENTS, ...PEROXY_PAIRS];
/* The infixes of the nitrogen atoms (replacement-infixes.js), and the endings of the amides and hydrazides. */
const NITROGEN_INFIXES = { N: 'imide', NN: 'hydrazone' },
  ENDINGS = { N: 'amida', NN: 'hidrazida' };
const isChalcogen = item => CHALCOGENS.includes(item),
  isAcid = end => isChalcogen(end) || isPeroxyPair(end);
/* The spelling of the suffix of a pattern after `stem` (sulfon, sulfin…): sulfonamida, sulfonimidico, sulfonotioico. */
function spelling(stem, { doubles, end }) {
  const keys = [...doubles, ...(isAcid(end) ? [end] : [])]
    .filter(item => item !== 'O')
    .map(item => NITROGEN_INFIXES[item] ?? item);
  if (isAcid(end)) return infixedAdjective(stem, keys, 'ico');
  // The ending of an amide or hydrazide follows the infixes: sulfonotioamida, sulfonimidamida.
  const own = infixedAdjective(stem, keys, '').replace(/(?<!ti|selen|telur)o$/, ''),
    ending = ENDINGS[end];
  return own + (/^[aeiou]/.test(ending) || own.endsWith('o') ? '' : 'o') + ending;
}
/* The atoms of a pattern, as the structure of a suffix: [element, attached to, bond order], and the
   places of the nitrogen atoms located as N, N′, N′′…: those of the amide or hydrazide, then the
   imino ones, a hydrazono group by its terminal atom (P-66.4.1.1, P-66.4.2.1, P-66.4.3.1). */
function structureOf({ element, doubles, end }, form) {
  const structure = form === 'chainEnd' ? [] : [[element, -1, 1]],
    center = form === 'chainEnd' ? -1 : 0,
    nitrogens = [],
    add = (item, order) => {
      const [first, second] = item.split('-');
      structure.push([isChalcogen(first) ? first : 'N', center, order]);
      if (second) structure.push([second, structure.length - 1, 1]);
      if (item === 'N') nitrogens.push(structure.length - 1);
      if (item !== 'NN') return;
      const proximal = structure.length - 1;
      structure.push(['N', proximal, 1]);
      nitrogens.push(...(order === 1 ? [proximal] : []), proximal + 1);
    };
  add(end, 1);
  for (const item of doubles) add(item, 2);
  return { structure, nitrogens };
}
const ROLE = { N: 'amide', NN: 'hydrazide' };
const roleOf = end => ROLE[end] ?? 'Acid';
/* The seniority of the patterns of one element and number of doubles (P-41, P-42.1, P-43.1, Table 4.3): =O before
   imido, di-imido, hydrazono, di-hydrazono; then the unmodified group, its peroxy acids, -OOH first, and the others;
   then oxygen before sulfur, selenium and tellurium, by their number, the replaced -OH first. */
function seniority({ doubles, end }) {
  const nitrogen = doubles.filter(item => !isChalcogen(item)).join('+'),
    order = ['', 'N', 'N+N', 'NN', 'NN+NN', 'N+NN'].indexOf(nitrogen),
    peroxy = isPeroxyPair(end),
    all = [...doubles, ...end.split('-')].filter(isChalcogen),
    replaced = all.filter(item => item !== 'O');
  return [
    order,
    peroxy ? 1 : replaced.length ? 2 : 0,
    replaced.length,
    ...(peroxy ? [end === 'O-O' ? 0 : 1] : []),
    ...['S', 'Se', 'Te'].map(element => -replaced.filter(item => item === element).length),
    peroxy ? CHALCOGENS.indexOf(end.split('-')[1]) : end === 'O' ? 1 : 0
  ];
}
const bySeniority = (a, b) => {
  const [first, second] = [seniority(a.pattern), seniority(b.pattern)];
  return first.reduce((found, value, k) => found || value - (second[k] ?? 0), 0);
};
const multisets = (items, size) =>
  size ? items.flatMap((item, k) => multisets(items.slice(k), size - 1).map(rest => [item, ...rest])) : [[]];

const OXOACIDS = [
  { element: 'S', count: 2, stem: 'sulfon', name: 'sulfon' },
  { element: 'S', count: 1, stem: 'sulfin', name: 'sulfin' },
  { element: 'Se', count: 2, stem: 'selenon', name: 'selenon' },
  { element: 'Se', count: 1, stem: 'selenin', name: 'selenin' },
  { element: 'Te', count: 2, stem: 'teluron', name: 'telluron' },
  { element: 'Te', count: 1, stem: 'telurin', name: 'tellurin' }
];
/* The kind of a pattern on S, Se or Te: sulfonicAcid, sulfonamide, sulfonohydrazide, with what replaces
   the oxygen atoms: sulfinicAcid/N, sulfonamide/O+S, seleninicAcid/S-S. */
function oxoacidKind({ doubles, end }, name) {
  const base = { Acid: name + 'icAcid', amide: name + 'amide', hydrazide: name + 'ohydrazide' }[roleOf(end)];
  return (
    base +
    (doubles.every(item => item === 'O') ? '' : '/' + doubles.join('+')) +
    (isAcid(end) && end !== 'O' ? '-' + peroxyLetters(end) : '')
  );
}
const CARBON_NAMES = {
  // P-65.1.5.3: the peroxy acids with other chalcogen atoms.
  ...Object.fromEntries(
    CHALCOGENS.map(element => [
      element,
      { Acid: ['peroxyAcid', 'carboperoxyAcid'].map(own => own + '/' + element) }
    ])
  ),
  N: {
    Acid: ['imidicAcid', 'carboximidicAcid'],
    amide: ['imidamide', 'carboximidamide'],
    hydrazide: ['imidohydrazide', 'carboximidohydrazide']
  },
  NN: {
    Acid: ['hydrazonicAcid', 'carbohydrazonicAcid'],
    amide: ['hydrazonamide', 'carbohydrazonamide'],
    hydrazide: ['hydrazonohydrazide', 'carbohydrazonohydrazide']
  }
};
/* Every analogue: {kind, pattern, entry (of IUPAC_SUFFIX_FORMS)}, in the order of seniority within
   each element. */
const ANALOGUES = [];
for (const [double, names] of Object.entries(CARBON_NAMES))
  for (const end of isChalcogen(double) ? PEROXY_PAIRS.filter(pair => pair !== 'O-O') : ENDS) {
    const pattern = { element: 'C', doubles: [double], end },
      suffixOf = kind => kind + (isAcid(end) && end !== 'O' ? '-' + peroxyLetters(end) : ''),
      [chain, attached] = names[roleOf(end)].map(suffixOf),
      common = {
        ...{ class: chain, pattern },
        ...(isChalcogen(double) ? {} : { nSubstitutable: true }),
        ...(isAcid(end) ? { acid: true } : {})
      },
      // The suffix of a chain end is that of an attached group without "carbo".
      word = spelling('carb', pattern).replace(/^carbo?/, '');
    ANALOGUES.push(
      {
        kind: chain,
        entry: {
          ...common,
          form: 'chainEnd',
          suffix: word,
          maxCount: 2,
          // P-65.1.5.1: bis before a suffix that is already compound (butanobis(imidotioico)).
          ...(isAcid(end) && end !== 'O'
            ? { multiplied: /^\([^()]*\)$/.test(word) ? word.slice(1, -1) : word, enclosedMultiple: true }
            : {}),
          ...structureOf(pattern, 'chainEnd'),
          attachedForm: attached
        }
      },
      {
        kind: attached,
        entry: {
          ...common,
          form: 'attached',
          suffix: (word.startsWith('imid') ? 'carbox' : 'carbo') + word,
          maxCount: 4,
          ...structureOf(pattern, 'attached')
        }
      }
    );
  }
for (const { element, count, stem, name } of OXOACIDS)
  for (const doubles of multisets(REPLACEMENTS, count))
    for (const end of ENDS) {
      const pattern = { element, doubles, end },
        kind = oxoacidKind(pattern, name),
        { structure, nitrogens } = structureOf(pattern, 'heteroatom');
      ANALOGUES.push({
        kind,
        entry: {
          class: kind,
          pattern,
          form: 'heteroatom',
          suffix: spelling(stem, pattern),
          maxCount: kind.includes('/') || kind.includes('-') || element !== 'S' ? 3 : undefined,
          // P-16.3.6: bis before an infix in parentheses.
          ...(isPeroxyPair(end) && end !== 'O-O' ? { enclosedMultiple: true } : {}),
          structure,
          nitrogens,
          ...(nitrogens.length ? { nSubstitutable: true } : {}),
          ...(isAcid(end) ? { acid: true } : {})
        }
      });
    }
/* The entries of IUPAC_SUFFIX_FORMS of the analogues, by kind. */
export const ANALOGUE_SUFFIX_FORMS = Object.freeze(
  Object.fromEntries(ANALOGUES.map(({ kind, entry }) => [kind, Object.freeze(entry)]))
);
const patternKey = (element, doubles, end) =>
  element +
  ':' +
  doubles
    .slice()
    .sort((a, b) => REPLACEMENTS.indexOf(a) - REPLACEMENTS.indexOf(b))
    .join('+') +
  ':' +
  end;
const KIND_OF_PATTERN = new Map(
  ANALOGUES.filter(({ entry }) => entry.form !== 'attached').map(({ kind, entry: { pattern } }) => [
    patternKey(pattern.element, pattern.doubles, pattern.end),
    kind
  ])
);
/* The class of the group with a pattern, or null. */
export const analogueKindOfPattern = (element, doubles, end) =>
  KIND_OF_PATTERN.get(patternKey(element, doubles, end)) ?? null;
/* The classes of the analogues of an element and role ('Acid', 'amide', 'hydrazide'), senior first. */
export const analogueClassesOf = (elements, role) =>
  elements.flatMap(element =>
    [2, 1].flatMap(count =>
      ANALOGUES.filter(
        ({ entry: { pattern, form } }) =>
          form !== 'attached' &&
          pattern.element === element &&
          pattern.doubles.length === count &&
          roleOf(pattern.end) === role
      )
        .map(({ kind, entry: { pattern } }) => ({ kind, pattern }))
        .sort(bySeniority)
        .map(({ kind }) => kind)
    )
  );
/* The atoms of a pattern in a suffix of this form. */
export const patternStructure = (pattern, form) => structureOf(pattern, form).structure;
/* P-65.1.5.1, P-65.1.5.3: the letters of the acid group of a pattern, where the suffix does not tell its atoms
   (ácido OS-etano(tioperoxoico), S-etanossulfonotioico), or ''. */
export const patternLetters = ({ doubles, end }) =>
  lettersOfAcid([end], doubles.filter(isChalcogen)).map(peroxyLetters).join('');
/* The pattern whose acid group has the letters a name cites (the key of an element or a pair; null for none, 'any' when
   the class word has none), of those with the same suffix: the atoms it does not tell are on the double bonds; null when
   there is none. */
export function patternWithLetters(pattern, letter) {
  const { doubles, end } = pattern;
  if (!isAcid(end)) return pattern;
  const elements = [...doubles, end].filter(isChalcogen);
  if (isPeroxyPair(end)) {
    const isTold = new Set(end.split('-')).size === 1;
    if (!isPeroxyPair(letter ?? '')) return isTold ? pattern : null;
    const same = key => key.split('-').sort().join();
    return same(letter) === same(end) ? { ...pattern, end: letter } : null;
  }
  if (new Set(elements).size < 2) return letter === null || letter === 'any' ? pattern : null;
  const single = letter === 'any' ? elements.filter(element => element !== 'O').at(-1) : letter;
  if (!elements.includes(single)) return null;
  elements.splice(elements.indexOf(single), 1);
  return {
    ...pattern,
    doubles: doubles.map(item => (isChalcogen(item) ? elements.shift() : item)),
    end: single
  };
}
