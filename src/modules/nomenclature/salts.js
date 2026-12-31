/* Salts (P-72.2.2.3, P-73.1.2, P-77.1): a structure of several components, organic ions and
   monatomic counterions, named "<ânion> de <cátion>" in Portuguese (English cites the cation
   first: sodium acetate, acetato de sódio). Each organic ion is named by itself, as its anion or
   cation (-oato, -olato, -amínio…); the multiplicities follow the charges, with di, tri… before
   a monatomic ion and an unsubstituted anion without locants (dissódio, diacetato) and bis,
   tris… otherwise (bis(propan-1-olato), bis(metanamínio)). The ions are in their lowest ratio:
   a structure that repeats it (two sodium acetates) is not described by the name. Different
   cations are cited in alphabetical order (P-65.6.2.1: butanodioato de potássio e sódio). Salts
   with anions of different kinds are not provided. */
import { rethrowUnlessRefusal } from './errors.js';
import {
  IUPAC_COMPLEX_MULTIPLIERS,
  IUPAC_MULTIPLIERS,
  internalSpelling,
  normalizeEnclosingMarks
} from './lexicon.js';
import { composedOf, copyAt } from './name-composition.js';
import { comparePrefixNames } from './name-tree.js';
import { norm } from '../constants.js';
import { preferredWholeName } from './retained-names.js';
import { resonanceForms } from './resonance-forms.js';
import { namedGraphsEquivalent } from './verification.js';

/* IR-5.4.2.2: the metals with more than one usual charge have their charge number, preferred to the oxidation
   number: ferro(3+); ferro(III) is only read. The symbol, the Portuguese name, the English one and the
   charges provided. */
export const VARIABLE_METALS = [
    ['Ti', 'titanio', 'titanium', [2, 3, 4]],
    ['V', 'vanadio', 'vanadium', [2, 3]],
    ['Cr', 'cromio', 'chromium', [2, 3], 'cromo'],
    ['Mn', 'manganes', 'manganese', [2, 3, 4]],
    ['Fe', 'ferro', 'iron', [2, 3]],
    ['Co', 'cobalto', 'cobalt', [2, 3]],
    ['Ni', 'niquel', 'nickel', [2]],
    ['Cu', 'cobre', 'copper', [1, 2]],
    ['Pd', 'paladio', 'palladium', [2]],
    ['Sn', 'estanho', 'tin', [2, 4]],
    ['Ce', 'cerio', 'cerium', [3, 4]],
    ['Pt', 'platina', 'platinum', [2, 4]],
    ['Au', 'ouro', 'gold', [1, 3]],
    ['Hg', 'mercurio', 'mercury', [2]],
    ['Tl', 'talio', 'thallium', [1, 3]],
    ['Pb', 'chumbo', 'lead', [2, 4]],
    ['Bi', 'bismuto', 'bismuth', [3]],
    ['Sb', 'antimonio', 'antimony', [3]],
    ['Ge', 'germanio', 'germanium', [4]]
  ],
  OXIDATION_NUMBERS = ['', 'I', 'II', 'III', 'IV'];
/* Monatomic ions with one charge only (IR-5.3.2, IR-5.3.3.2), as written in a salt name: the
   internal spelling (accents are added by localizePortugueseSpelling) and the English one. */
const MONATOMIC_IONS = Object.freeze([
  { el: 'Li', q: 1, name: 'litio', english: 'lithium' },
  { el: 'Na', q: 1, name: 'sodio', english: 'sodium' },
  { el: 'K', q: 1, name: 'potassio', english: 'potassium' },
  { el: 'Rb', q: 1, name: 'rubidio', english: 'rubidium' },
  { el: 'Cs', q: 1, name: 'cesio', english: 'caesium', spellings: ['cesium'] },
  { el: 'Mg', q: 2, name: 'magnesio', english: 'magnesium' },
  { el: 'Ca', q: 2, name: 'calcio', english: 'calcium' },
  { el: 'Sr', q: 2, name: 'estroncio', english: 'strontium' },
  { el: 'Ba', q: 2, name: 'bario', english: 'barium' },
  { el: 'Ra', q: 2, name: 'radio', english: 'radium' },
  { el: 'Zn', q: 2, name: 'zinco', english: 'zinc' },
  { el: 'Cd', q: 2, name: 'cadmio', english: 'cadmium' },
  { el: 'Ag', q: 1, name: 'prata', english: 'silver' },
  { el: 'Al', q: 3, name: 'aluminio', english: 'aluminium', spellings: ['aluminum'] },
  { el: 'Ga', q: 3, name: 'galio', english: 'gallium' },
  { el: 'Sc', q: 3, name: 'escandio', english: 'scandium' },
  { el: 'La', q: 3, name: 'lantanio', english: 'lanthanum' },
  ...VARIABLE_METALS.flatMap(([el, name, english, charges, ...spellings]) =>
    charges.map(q => {
      const numbered = word => `${word}(${q}+)`,
        oxidized = word => `${word}(${OXIDATION_NUMBERS[q]})`;
      return {
        el,
        q,
        name: numbered(name),
        english: numbered(english),
        spellings: [...spellings.map(numbered), ...[name, english, ...spellings].map(oxidized)],
        variable: true
      };
    })
  ),
  { el: 'H', q: -1, name: 'hidreto', english: 'hydride' },
  { el: 'O', q: -2, name: 'oxido', english: 'oxide' },
  { el: 'S', q: -2, name: 'sulfeto', english: 'sulfide' },
  { el: 'F', q: -1, name: 'fluoreto', english: 'fluoride' },
  { el: 'Cl', q: -1, name: 'cloreto', english: 'chloride' },
  { el: 'Br', q: -1, name: 'brometo', english: 'bromide' },
  { el: 'I', q: -1, name: 'iodeto', english: 'iodide' }
]);
/* The usual polyatomic inorganic ions, by their traditional names (P-65.6.2.1, P-73.1.1.1; IR-5.3.2.3,
   IR-8): cloreto de amonio, hidrogenocarbonato de sodio. The atoms are written [element, charge], the first
   one the center, and `orders` are its bonds to the others, in order, or [atom, atom, order] for each bond. */
const inorganicIon = (name, english, atoms, orders = []) =>
  Object.freeze({
    name,
    english,
    charge: atoms.reduce((sum, [, q]) => sum + q, 0),
    graph: {
      atoms: atoms.map(([el, q], id) => ({ id, el, q, x: id, y: 0 })),
      bonds: orders.map((order, k) => {
        const [a, b, o] = Array.isArray(order) ? order : [0, k + 1, order];
        return { a, b, o };
      })
    }
  });
const oxometallate = (metal, charge) => [
  [metal, 0],
  ...Array.from({ length: 4 }, (_, k) => ['O', k < 4 - charge ? 0 : -1])
];
/* Two -XO3(-) groups joined by a chain of atoms: dichromate, peroxydisulfate. */
const joinedOxoanions = (element, bridge) => [
  [element, 0],
  ['O', 0],
  ['O', 0],
  ['O', -1],
  [element, 0],
  ['O', 0],
  ['O', 0],
  ['O', -1],
  ...bridge.map(el => [el, 0])
];
const joinedBonds = length => [
  ...[0, 4].flatMap(center => [2, 2, 1].map((order, k) => [center, center + k + 1, order])),
  ...Array.from({ length: length + 1 }, (_, k) => [k ? 7 + k : 0, k < length ? 8 + k : 4, 1])
];
const withoutOxo = (atoms, left) => atoms.filter((_, at) => !left.includes(at));
const CARBONATE = [
  ['C', 0],
  ['O', 0],
  ['O', -1],
  ['O', -1]
];
const INORGANIC_IONS = Object.freeze([
  inorganicIon('amonio', 'ammonium', [['N', 1]]),
  inorganicIon('hidroxido', 'hydroxide', [['O', -1]]),
  // P-72.2.2.2.2.
  inorganicIon(
    'hidroperoxido',
    'hydroperoxide',
    [
      ['O', 0],
      ['O', -1]
    ],
    [1]
  ),
  inorganicIon('amideto', 'amide', [['N', -1]]),
  inorganicIon('hidrogenossulfeto', 'hydrogensulfide', [['S', -1]]),
  inorganicIon('carbonato', 'carbonate', CARBONATE, [2, 1, 1]),
  inorganicIon('hidrogenocarbonato', 'hydrogencarbonate', [...CARBONATE.slice(0, 3), ['O', 0]], [2, 1, 1]),
  inorganicIon(
    'nitrato',
    'nitrate',
    [
      ['N', 1],
      ['O', 0],
      ['O', -1],
      ['O', -1]
    ],
    [2, 1, 1]
  ),
  // IR-8.2: the oxoanions of chromium and manganese.
  inorganicIon('permanganato', 'permanganate', oxometallate('Mn', 1), [2, 2, 2, 1]),
  inorganicIon('cromato', 'chromate', oxometallate('Cr', 2), [2, 2, 1, 1]),
  inorganicIon('dicromato', 'dichromate', joinedOxoanions('Cr', ['O']), joinedBonds(1)),
  // IR-8.2: the anion of peroxydisulfuric acid.
  inorganicIon('peroxidisulfato', 'peroxydisulfate', joinedOxoanions('S', ['O', 'O']), joinedBonds(2)),
  inorganicIon('tetrationato', 'tetrathionate', joinedOxoanions('S', ['S', 'S']), joinedBonds(2)),
  inorganicIon('ditionato', 'dithionate', joinedOxoanions('S', []), joinedBonds(0)),
  // P-67.2.1: that of dithionous acid; IR-8.1: disulfite, whose sulfur atoms are bonded to each other.
  inorganicIon('ditionito', 'dithionite', withoutOxo(joinedOxoanions('S', []), [1, 5]), [
    [0, 1, 2],
    [0, 2, 1],
    [3, 4, 2],
    [3, 5, 1],
    [0, 3, 1]
  ]),
  inorganicIon('disulfito', 'disulfite', withoutOxo(joinedOxoanions('S', []), [5]), [
    [0, 1, 2],
    [0, 2, 2],
    [0, 3, 1],
    [4, 5, 2],
    [4, 6, 1],
    [0, 4, 1]
  ]),
  inorganicIon(
    'peroxido',
    'peroxide',
    [
      ['O', -1],
      ['O', -1]
    ],
    [1]
  ),
  inorganicIon(
    'nitrito',
    'nitrite',
    [
      ['N', 0],
      ['O', 0],
      ['O', -1]
    ],
    [2, 1]
  ),
  inorganicIon(
    'azida',
    'azide',
    [
      ['N', 1],
      ['N', -1],
      ['N', -1]
    ],
    [2, 2]
  ),
  inorganicIon(
    'cianeto',
    'cyanide',
    [
      ['C', -1],
      ['N', 0]
    ],
    [3]
  ),
  ...[
    ['O', 'cianato', 'cyanate'],
    ['S', 'tiocianato', 'thiocyanate'],
    ['Se', 'selenocianato', 'selenocyanate']
  ].map(([el, name, english]) =>
    inorganicIon(
      name,
      english,
      [
        ['C', 0],
        ['N', 0],
        [el, -1]
      ],
      [3, 1]
    )
  )
]);
/* Names in general use, only read: persulfato de potássio, metabissulfito de sódio. */
const USUAL_ANIONS = Object.freeze({
  persulfato: 'peroxidisulfato',
  persulfate: 'peroxidisulfato',
  peroxodisulfato: 'peroxidisulfato',
  metabisulfito: 'disulfito',
  metabisulfite: 'disulfito',
  pirosulfito: 'disulfito',
  hidrosulfito: 'ditionito',
  tiosulfato: 'sulfurotioato',
  thiosulfate: 'sulfurotioato',
  arseniato: 'arsorato',
  arsenato: 'arsorato',
  arsenate: 'arsorato',
  arsenito: 'arsorito',
  arsenite: 'arsorito'
});
const usualAnion = word => {
  // With the hydrogen atoms of an acid salt before it: di-hidrogenoarsenato.
  const [, hydrogen, anion] = /^((?:(?:di)?hidrogeno)?)(.*)$/.exec(internalSpelling(norm(word)));
  return Object.hasOwn(USUAL_ANIONS, anion) ? hydrogen + USUAL_ANIONS[anion] : word;
};
/* An anion by itself with its name in general use: tiossulfato; undefined for another name. */
export function readUsualAnion(name, parseName) {
  const anion = usualAnion(name.trim());
  return anion === name.trim() ? undefined : parseName(anion);
}
/* An ion of the tables by itself: hidrogenocarbonato, amônio, cloreto; a monatomic cation has the word
   for ion, since its name alone is that of the element (IR-5.3.2.2): íon sódio, íon ferro(3+). */
const monatomicName = ({ q, name }) => (q > 0 ? 'ion ' : '') + name;
export function readInorganicIon(source) {
  const [, sort, spelling] = /^(?:(ion|cation|anion) )?(.*)$/.exec(internalSpelling(norm(source.trim()))),
    // Without a word for ion, the name of a metal is the element.
    admits = ion => sort !== (ion.q > 0 ? 'anion' : 'cation') && (sort || ion.q < 0),
    monatomic = MONATOMIC_IONS.find(
      ion =>
        (admits(ion) &&
          [ion.name, ion.english, ...(ion.spellings ?? [])].some(word => word.toLowerCase() === spelling)) ||
        (!sort &&
          ion.q > 0 &&
          [ion.english, ...(ion.spellings ?? [])].some(word => word.toLowerCase() + ' ion' === spelling))
    );
  if (monatomic) return { atoms: [{ id: 0, el: monatomic.el, q: monatomic.q, x: 0, y: 0 }], bonds: [] };
  const ion = INORGANIC_IONS.find(({ name, english }) => [name, english].includes(spelling));
  return (
    ion && {
      atoms: ion.graph.atoms.map(atom => ({ ...atom })),
      bonds: ion.graph.bonds.map(bond => ({ ...bond }))
    }
  );
}
/* The ion of the table that a component is, in any of its drawings (resonance-forms.js draws a cyanate
   with its charge on the nitrogen atom too). */
function inorganicIonOf(graph) {
  if (graph.atoms.filter(atom => atom.el !== 'H').length > MOST_INORGANIC_ATOMS) return null;
  const forms = resonanceForms(graph);
  return INORGANIC_IONS.find(ion => forms.some(form => namedGraphsEquivalent(form, ion.graph))) ?? null;
}
/* The name of an ion of the tables by itself, or null. That of NH4+ is azânio (P-73.1.1.2), and amônio in its salts
   (P-65.6.2.1: ammonium 3-carboxypropanoate). */
export function nameInorganicIon(graph) {
  const monatomic = monatomicIon(graph);
  if (monatomic) return monatomicName(monatomic);
  const name = inorganicIonOf(graph)?.name ?? null;
  return name === 'amonio' ? 'azanio' : name;
}
const MOST_INORGANIC_ATOMS = Math.max(...INORGANIC_IONS.map(({ graph }) => graph.atoms.length));
/* The written forms of the monatomic ions, with the count of their multiplier: {ion, count} by word. */
const MONATOMIC_WORDS = new Map(
  MONATOMIC_IONS.flatMap(ion =>
    [ion.name, ion.english, ...(ion.spellings ?? [])].flatMap(spelling =>
      [[1, ''], ...Object.entries(IUPAC_MULTIPLIERS)].map(([count, multiplier]) => [
        (multiplier + spelling).toLowerCase(),
        { ion, count: +count }
      ])
    )
  )
);
const COMPLEX_MULTIPLIER_COUNTS = new Map(
  Object.entries(IUPAC_COMPLEX_MULTIPLIERS).map(([count, multiplier]) => [multiplier, +count])
);
const totalCharge = ions => ions.reduce((sum, ion) => sum + ion.count * ion.charge, 0);
export const greatestCommonDivisor = (a, b) => (b ? greatestCommonDivisor(b, a % b) : a);

/* The connected components of a structure: lists of atom indices. */
export function components({ atoms, bonds }) {
  const index = new Map(atoms.map((atom, i) => [atom.id ?? i, i])),
    parent = atoms.map((_, i) => i);
  const find = i => (parent[i] === i ? i : (parent[i] = find(parent[i])));
  for (const bond of bonds) {
    const a = index.get(bond.a),
      b = index.get(bond.b);
    if (a !== undefined && b !== undefined) parent[find(a)] = find(b);
  }
  const groups = new Map();
  atoms.forEach((_, i) => {
    const root = find(i);
    if (!groups.has(root)) groups.set(root, []);
    groups.get(root).push(i);
  });
  return [...groups.values()];
}
/* The substructure of the atoms `members` (indices), with the bonds between them. */
export function substructure({ atoms, bonds }, members) {
  const ids = new Set(members.map(i => atoms[i].id ?? i));
  return {
    // The bonds refer to these ids, also in a structure whose atoms are known by their index.
    atoms: members.map(i => ({ ...atoms[i], id: atoms[i].id ?? i })),
    bonds: bonds.filter(bond => ids.has(bond.a) && ids.has(bond.b))
  };
}
/* A component that is a monatomic ion of the table (hydrogen atoms aside, there are none). */
function monatomicIon(graph) {
  if (graph.atoms.length !== 1 || graph.bonds.length) return null;
  const [atom] = graph.atoms;
  return MONATOMIC_IONS.find(ion => ion.el === atom.el && ion.q === (atom.q || 0)) ?? null;
}
/* The salt name of a structure (internal spelling): undefined when the structure is connected or
   not a salt of the provided kinds, null when it is one but cannot be named. `nameIon` names a
   connected structure (nameStructureIUPACInternal), `parseName` reads one (parseIUPACName). */
export function nameSalt(input, nameIon, parseName) {
  const parts = components(input);
  if (parts.length < 2) return undefined;
  // Species: identical components, counted (by their verified names for organic ions).
  const species = new Map();
  for (const members of parts) {
    const graph = substructure(input, members),
      charge = graph.atoms.reduce((sum, atom) => sum + (atom.q || 0), 0);
    if (!charge) return undefined;
    const monatomic = monatomicIon(graph);
    let name = (monatomic ?? inorganicIonOf(graph))?.name;
    if (!name) {
      // Of the elements that have hydride ions, boranueto de sódio.
      if (graph.atoms.length === 1 && !['B', 'Al'].includes(graph.atoms[0].el)) return undefined;
      name = preferredWholeName(nameIon(graph));
      if (!name) return null;
    }
    const known = species.get(name);
    if (known) known.count++;
    else
      species.set(name, {
        name,
        charge,
        count: 1,
        monatomic: Boolean(monatomic),
        variable: monatomic?.variable,
        graph
      });
  }
  const anions = [...species.values()].filter(entry => entry.charge < 0),
    cations = [...species.values()].filter(entry => entry.charge > 0);
  if (anions.length !== 1 || !cations.length) return null;
  const [anion] = anions,
    // IR-5.4.2.2: the charge number tells the proportions (sulfato de ferro(3+)).
    counted = !(cations.length === 1 && cations[0].variable);
  if (
    totalCharge([anion, ...cations]) !== 0 ||
    cations.reduce((divisor, cation) => greatestCommonDivisor(divisor, cation.count), anion.count) !== 1
  )
    return null;
  const anionName = counted ? multipliedSpecies(anion, false, parseName) : anion.name,
    // The multipliers do not take part in the order (P-14.5).
    cationNames = cations
      .sort((a, b) => comparePrefixNames(a.name, b.name))
      .map(cation => (counted ? multipliedSpecies(cation, true, parseName) : cation.name));
  if (!anionName || !cationNames.every(Boolean)) return null;
  // P-65.6.3.3.5: the salt of a partial ester, with its organyl groups beside the anion; the written name
  // has the cations first (sulfato de sódio e dodecila; portugueseOrder in lexicon.js).
  const [acid, organyls] = anionName.split(' de ');
  if (organyls && anion.count > 1 && counted) return null;
  const words = [...(organyls ? organyls.split(/, | e /) : []), ...cationNames];
  return acid + ' de ' + [words.slice(0, -1).join(', '), words.at(-1)].filter(Boolean).join(' e ');
}
/* P-16.9: di, tri… before a monatomic ion and before an organic anion when the multiplied name
   cannot be read as another anion (diacetato); bis, tris… with parentheses otherwise
   (bis(cloroacetato), not dicloroacetato) and before an organic cation (bis(metanamínio),
   P-77.1.1). */
function multipliedSpecies({ name, count, monatomic }, cation, parseName) {
  if (count === 1) return name;
  const simple = IUPAC_MULTIPLIERS[count] + name;
  if (monatomic || (cation && name === 'amonio')) return simple;
  // Two hidrogenosulfato ions are not a dihydrogen sulfate: bis(hidrogenosulfato).
  // Nor is a name with a multiplier of its own given another: bis(dimetilcarbamoditioato).
  if (
    !cation &&
    /^(?!hidrogeno|di|tri|tetra)[a-z]+$/.test(name) &&
    !INORGANIC_IONS.some(ion => ion.name === simple) &&
    !readOrganicIon(simple, -1, parseName)
  )
    return simple;
  const multiplier = IUPAC_COMPLEX_MULTIPLIERS[count];
  return multiplier ? multiplier + '(' + name + ')' : null;
}

/* The usual names leave the multipliers out: carbonato de sódio, cloreto de cálcio. With one anion and one
   cation, none of them multiplied, the charges give the counts. Undefined otherwise. */
function countedByCharge(words) {
  if (words.length !== 2 || words.flat().some(ion => ion.count > 1)) return undefined;
  const [[anion], [cation]] = words,
    divisor = greatestCommonDivisor(-anion.charge, cation.charge);
  return [
    { ...anion, count: cation.charge / divisor },
    { ...cation, count: -anion.charge / divisor }
  ];
}
const MAX_CATIONS = 4;
/* Reading a salt name: "<ânion> de <cátion>" (Portuguese) or "<cation> <anion>" (English).
   Returns the structure, undefined when the name does not have this form (other readers try it),
   null when it has the form but describes no valid structure. `parseName` reads a complete name
   of a connected structure (parseIUPACName). */
export function readSaltName(source, parseName) {
  const text = source.trim(),
    portuguese = /^(\S+)\s+de\s+(\S+(?:(?:,\s+\S+)*\s+e\s+\S+)?)$/i.exec(text),
    english = !portuguese && /^(\S+(?:\s+\S+)*)\s+(\S+)$/.exec(text);
  const [firstWord, cationWords] = portuguese
    ? [portuguese[1], portuguese[2].split(/,\s+|\s+e\s+/i)]
    : english
      ? [english[2], english[1].split(/\s+/)]
      : [];
  if (!firstWord) return undefined;
  if (!portuguese && cationWords.length > MAX_CATIONS) return undefined;
  // Each word may have several readings (dicloroacetato: one dichloroacetate or two
  // chloroacetates): the charges choose. The cations are read first: most names of two words are those
  // of acids and esters (ácido benzoico, benzoato de metila), told from salts by the word that is no cation.
  const cations = [];
  let anionWord = firstWord;
  for (const word of cationWords) {
    const readings = readSpecies(word, 1, parseName);
    if (readings.length) cations.push(readings);
    // The organyl groups of a partial ester come before the cations.
    else if (!portuguese || cations.length) return undefined;
  }
  if (!cations.length || cations.length > MAX_CATIONS) return undefined;
  const organyls = cationWords.slice(0, cationWords.length - cations.length);
  if (organyls.length)
    anionWord += ' de ' + [organyls.slice(0, -1).join(', '), organyls.at(-1)].filter(Boolean).join(' e ');
  const anions = readSpecies(usualAnion(anionWord), -1, parseName);
  if (!anions.length) return undefined;
  const words = [anions, ...cations];
  const ions =
    words
      .reduce((chosen, readings) => chosen.flatMap(list => readings.map(ion => [...list, ion])), [[]])
      .find(list => totalCharge(list) === 0) ?? countedByCharge(words);
  if (!ions) return words.flat().some(reading => !reading.monatomic) ? null : undefined;
  const atoms = [],
    bonds = [],
    pieces = [];
  for (const { graph, count, monatomic, text } of ions) {
    const copies = [],
      firstAtom = atoms.length;
    for (let copy = 0; copy < count; copy++) copies.push(appendCopy({ atoms, bonds }, graph));
    pieces.push(monatomic ? { text, atoms: copies.map((_, k) => firstAtom + k) } : { text, copies });
  }
  return composedOf({ atoms: atoms.map((atom, id) => ({ ...atom, id })), bonds }, pieces);
}
/* Adds a copy of `graph` to the structure `whole`, whose bonds are by index; returns where it is (copyAt). */
export function appendCopy(whole, graph) {
  const offset = whole.atoms.length,
    index = new Map(graph.atoms.map((atom, i) => [atom.id ?? i, i])),
    moved = id => index.get(id) + offset;
  whole.atoms.push(
    ...graph.atoms.map(atom => ({
      ...atom,
      ...(atom.stereo && {
        stereo: { ...atom.stereo, refs: atom.stereo.refs.map(ref => (ref === null ? null : moved(ref))) }
      })
    }))
  );
  whole.bonds.push(
    ...graph.bonds.map(bond => ({
      ...bond,
      a: moved(bond.a),
      b: moved(bond.b),
      ...(bond.dirFrom !== undefined && { dirFrom: moved(bond.dirFrom) })
    }))
  );
  return copyAt(graph, offset);
}
/* The readings of one word of a salt name as ions with a charge of the sign `sign`:
   [{graph, charge, count, monatomic, text}], with the count of its multiplier; `text` is the name of
   one ion, or the whole word of a monatomic one. */
function readSpecies(word, sign, parseName) {
  const text = normalizeEnclosingMarks(internalSpelling(norm(word))),
    readings = [];
  const { ion: monatomic, count: ions } = MONATOMIC_WORDS.get(text) ?? {};
  if (monatomic && Math.sign(monatomic.q) === sign)
    return [
      {
        graph: { atoms: [{ el: monatomic.el, q: monatomic.q, x: 0, y: 0 }], bonds: [] },
        charge: monatomic.q,
        count: ions,
        monatomic: true,
        text
      }
    ];
  const texts = [[1, word]],
    enclosed = /^([a-z]+)\((.+)\)$/.exec(text),
    enclosedCount = enclosed && COMPLEX_MULTIPLIER_COUNTS.get(enclosed[1]);
  if (enclosedCount) texts.push([enclosedCount, enclosed[2]]);
  // A multiplier without enclosing marks is of a name of letters only.
  if ((sign < 0 || text.endsWith('amonio')) && /^[a-z]+$/.test(text))
    for (const [count, multiplier] of Object.entries(IUPAC_MULTIPLIERS))
      if (text.startsWith(multiplier) && text.length > multiplier.length)
        texts.push([+count, text.slice(multiplier.length)]);
  for (const [count, name] of texts) {
    const spelling = internalSpelling(norm(name)),
      inorganic = INORGANIC_IONS.find(
        ion => Math.sign(ion.charge) === sign && [ion.name, ion.english].includes(spelling)
      );
    if (inorganic) {
      readings.push({
        graph: inorganic.graph,
        charge: inorganic.charge,
        count,
        monatomic: false,
        text: name
      });
      // Dicromato is an ion of its own, not two chromates.
      if (count === 1) return readings;
      continue;
    }
    const ion = readOrganicIon(name, sign, parseName);
    if (ion) readings.push({ ...ion, count, monatomic: false, text: name });
  }
  return readings;
}
/* A connected ion read from its name, {graph, charge}, when its charge has the sign `sign`. */
function readOrganicIon(name, sign, parseName) {
  // The organyl group of an ester, not an ion, though it may have a charge: hidrogenofosfato de
  // 2-(N,N-dimetilmetanaminioil)etila.
  if (sign > 0 && /ila[)\]}]*$/.test(internalSpelling(norm(name)))) return null;
  let graph = null;
  try {
    graph = parseName(name);
  } catch (error) {
    rethrowUnlessRefusal(error);
  }
  const charge = graph?.atoms.reduce((sum, atom) => sum + (atom.q || 0), 0) ?? 0;
  return graph && Math.sign(charge) === sign ? { graph, charge } : null;
}
