/* P-65.1.3, P-65.1.5, P-65.3.1, P-66.1.4, P-66.3.1, P-66.4, Table 4.3: the acids, amides and hydrazides
   of carbon, sulfur, selenium and tellurium whose suffix is formed by functional replacement. Each
   group is a pattern:
     element   the atom that bears it: C, S, Se or Te
     doubles   what is in place of each =O, in the order of REPLACEMENTS: one of them on C (carboxylic) and
               on S, Se and Te (sulfinic, seleninic, tellurinic), two in the sulfonic, selenonic and
               telluronic ones
     end       what is in place of the -OH: O, S, Se or Te (acids), N (amides), NN (hydrazides), or OO for
               -OOH, on S, Se and Te with every =O left (P-65.3.1.2: ácido metanossulfonoperoxoico)
   with N for =NH or -NH2 and NN for =N-NH2 or -NH-NH2. */
const REPLACEMENTS = ['O', 'S', 'Se', 'Te', 'N', 'NN'];
const CHALCOGENS = ['O', 'S', 'Se', 'Te'];
/* The infixes, in the alphabetical order in which a name cites them (P-65.1.5.1). */
const INFIXES = [
  ['NN', 'hidrazono'],
  ['N', 'imido'],
  ['OO', 'peroxo'],
  ['Se', 'seleno'],
  ['Te', 'teluro'],
  ['S', 'tio']
];
const MULTIPLIED = { 1: '', 2: 'di', 3: 'tri' };
const ENDINGS = { N: 'amida', NN: 'hidrazida' };
const isChalcogen = item => CHALCOGENS.includes(item),
  isAcid = end => isChalcogen(end) || end === 'OO';
/* The spelling of the suffix of a pattern after `stem` (sulfono, sulfino…, or none): the vowel of the
   stem and of the infixes of nitrogen is elided before another vowel (sulfonamida, sulfonimidico,
   imidamida, but tioamida, tioico). */
function spelling(stem, { doubles, end }) {
  const replaced = [...doubles, ...(isAcid(end) ? [end] : [])],
    infixes = INFIXES.flatMap(([item, infix]) => {
      const count = replaced.filter(other => other === item).length;
      return count ? [MULTIPLIED[count] + infix] : [];
    });
  return [...infixes, ENDINGS[end] ?? 'ico'].reduce(
    (text, part) =>
      (/^[aeiou]/.test(part) && /(?:sulf[oi]n|selen[oi]n|telur[oi]n|imid|hidrazon)o$/.test(text)
        ? text.slice(0, -1)
        : text) + part,
    stem
  );
}
/* The atoms of a pattern, as the structure of a suffix: [element, attached to, bond order], and the
   places of the nitrogen atoms located as N, N′, N′′…: those of the amide or hydrazide, then the
   imino ones, a hydrazono group by its terminal atom (P-66.4.1.1, P-66.4.2.1, P-66.4.3.1). */
function structureOf({ element, doubles, end }, form) {
  const structure = form === 'chainEnd' ? [] : [[element, -1, 1]],
    center = form === 'chainEnd' ? -1 : 0,
    nitrogens = [],
    add = (item, order) => {
      structure.push([isChalcogen(item) ? item : item === 'OO' ? 'O' : 'N', center, order]);
      if (item === 'OO') structure.push(['O', structure.length - 1, 1]);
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
/* The seniority of the patterns of one element and number of doubles (P-41, P-42.1, Table 4.3): =O before
   imido, di-imido, hydrazono, di-hydrazono; then oxygen before sulfur, selenium and tellurium, the
   replaced -OH first. */
function seniority({ doubles, end }) {
  const nitrogen = doubles.filter(item => !isChalcogen(item)).join('+'),
    order = ['', 'N', 'N+N', 'NN', 'NN+NN', 'N+NN'].indexOf(nitrogen),
    replaced = [...doubles, end].filter(item => isChalcogen(item) && item !== 'O');
  return [
    order,
    replaced.length,
    ...['S', 'Se', 'Te'].map(element => -replaced.filter(item => item === element).length),
    end === 'O' ? 1 : end === 'OO' ? 2 : 0
  ];
}
const bySeniority = (a, b) => {
  const [first, second] = [seniority(a.pattern), seniority(b.pattern)];
  return first.reduce((found, value, k) => found || value - second[k], 0);
};
const multisets = (items, size) =>
  size ? items.flatMap((item, k) => multisets(items.slice(k), size - 1).map(rest => [item, ...rest])) : [[]];

const OXOACIDS = [
  { element: 'S', count: 2, stem: 'sulfono', name: 'sulfon' },
  { element: 'S', count: 1, stem: 'sulfino', name: 'sulfin' },
  { element: 'Se', count: 2, stem: 'selenono', name: 'selenon' },
  { element: 'Se', count: 1, stem: 'selenino', name: 'selenin' },
  { element: 'Te', count: 2, stem: 'telurono', name: 'telluron' },
  { element: 'Te', count: 1, stem: 'telurino', name: 'tellurin' }
];
/* The kind of a pattern on S, Se or Te: sulfonicAcid, sulfonamide, sulfonohydrazide, with what replaces
   the oxygen atoms: sulfinicAcid/N, sulfonamide/O+S, seleninicAcid/S-S. */
function oxoacidKind({ doubles, end }, name) {
  const base = { Acid: name + 'icAcid', amide: name + 'amide', hydrazide: name + 'ohydrazide' }[roleOf(end)];
  return (
    base +
    (doubles.every(item => item === 'O') ? '' : '/' + doubles.join('+')) +
    (isAcid(end) && end !== 'O' ? '-' + end : '')
  );
}
const CARBON_NAMES = {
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
  for (const end of REPLACEMENTS) {
    const pattern = { element: 'C', doubles: [double], end },
      suffixOf = kind => kind + (isChalcogen(end) && end !== 'O' ? '-' + end : ''),
      [chain, attached] = names[roleOf(end)].map(suffixOf),
      common = { class: chain, pattern, nSubstitutable: true, ...(isChalcogen(end) ? { acid: true } : {}) },
      word = spelling('', pattern);
    ANALOGUES.push(
      {
        kind: chain,
        entry: {
          ...common,
          form: 'chainEnd',
          suffix: word,
          maxCount: 2,
          // P-65.1.5.1: bis before a suffix that is already compound (butanobis(imidotioico)).
          ...(isChalcogen(end) && end !== 'O'
            ? { suffix: word, multiplied: word, enclosedMultiple: true }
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
    for (const end of doubles.every(item => item === 'O') ? [...REPLACEMENTS, 'OO'] : REPLACEMENTS) {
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
/* The chalcogen atoms of an acid pattern, those of the double bonds and that of the acid group. */
export const patternChalcogens = ({ doubles, end }) => [...doubles, end].filter(isChalcogen);
