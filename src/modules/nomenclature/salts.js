/* Salts (P-72.2.2.3, P-73.1.2, P-77.1): a structure of several components, organic ions and
   monatomic counterions, named "<ânion> de <cátion>" in Portuguese (English cites the cation
   first: sodium acetate, acetato de sódio). Each organic ion is named by itself, as its anion or
   cation (-oato, -olato, -amínio…); the multiplicities follow the charges, with di, tri… before
   a monatomic ion and an unsubstituted anion without locants (dissódio, diacetato) and bis,
   tris… otherwise (bis(propan-1-olato), bis(metanamínio)). The ions are in their lowest ratio:
   a structure that repeats it (two sodium acetates) is not described by the name. Salts of
   hydrogen anions (hidrogeno), several anions or cations of different kinds and polyatomic
   inorganic ions (sulfato) are not provided yet. */
import { rethrowUnlessRefusal } from './errors.js';
import {
  IUPAC_COMPLEX_MULTIPLIERS,
  IUPAC_MULTIPLIERS,
  internalSpelling,
  normalizeEnclosingMarks
} from './lexicon.js';
import { norm } from '../constants.js';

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
  { el: 'F', q: -1, name: 'fluoreto', english: 'fluoride' },
  { el: 'Cl', q: -1, name: 'cloreto', english: 'chloride' },
  { el: 'Br', q: -1, name: 'brometo', english: 'bromide' },
  { el: 'I', q: -1, name: 'iodeto', english: 'iodide' }
]);
const greatestCommonDivisor = (a, b) => (b ? greatestCommonDivisor(b, a % b) : a);

/* The connected components of a structure: lists of atom indices. */
function components({ atoms, bonds }) {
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
function substructure({ atoms, bonds }, members) {
  const ids = new Set(members.map(i => atoms[i].id ?? i));
  return {
    atoms: members.map(i => atoms[i]),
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
    const ion = monatomicIon(graph);
    let name = ion?.name;
    if (!ion) {
      if (graph.atoms.length === 1) return undefined;
      name = nameIon(graph);
      if (!name) return null;
    }
    const known = species.get(name);
    if (known) known.count++;
    else species.set(name, { name, charge, count: 1, monatomic: Boolean(ion), graph });
  }
  const anions = [...species.values()].filter(entry => entry.charge < 0),
    cations = [...species.values()].filter(entry => entry.charge > 0);
  if (anions.length !== 1 || cations.length !== 1) return null;
  const [anion] = anions,
    [cation] = cations;
  if (anion.monatomic && cation.monatomic) return undefined;
  if (
    anion.count * anion.charge + cation.count * cation.charge !== 0 ||
    greatestCommonDivisor(anion.count, cation.count) !== 1
  )
    return null;
  const anionName = multipliedSpecies(anion, false, parseName),
    cationName = multipliedSpecies(cation, true, parseName);
  return anionName && cationName ? anionName + ' de ' + cationName : null;
}
/* P-16.9: di, tri… before a monatomic ion and before an organic anion when the multiplied name
   cannot be read as another anion (diacetato); bis, tris… with parentheses otherwise
   (bis(cloroacetato), not dicloroacetato) and before an organic cation (bis(metanamínio),
   P-77.1.1). */
function multipliedSpecies({ name, count, monatomic }, cation, parseName) {
  if (count === 1) return name;
  const simple = IUPAC_MULTIPLIERS[count] + name;
  if (monatomic) return simple;
  if (!cation && /^[a-z]+$/.test(name) && !readOrganicIon(simple, -1, parseName)) return simple;
  const multiplier = IUPAC_COMPLEX_MULTIPLIERS[count];
  return multiplier ? multiplier + '(' + name + ')' : null;
}

/* Reading a salt name: "<ânion> de <cátion>" (Portuguese) or "<cation> <anion>" (English).
   Returns the structure, undefined when the name does not have this form (other readers try it),
   null when it has the form but describes no valid structure. `parseName` reads a complete name
   of a connected structure (parseIUPACName). */
export function readSaltName(source, parseName) {
  const text = source.trim(),
    portuguese = /^(\S+)\s+de\s+(\S+)$/i.exec(text),
    english = !portuguese && /^(\S+)\s+(\S+)$/.exec(text);
  const [anionWord, cationWord] = portuguese
    ? [portuguese[1], portuguese[2]]
    : english
      ? [english[2], english[1]]
      : [];
  if (!anionWord) return undefined;
  // Each word may have several readings (dicloroacetato: one dichloroacetate or two
  // chloroacetates): the charges choose.
  const anions = readSpecies(anionWord, -1, parseName),
    cations = readSpecies(cationWord, 1, parseName);
  if (!anions.length || !cations.length) return undefined;
  const pair = anions
    .flatMap(anion => cations.map(cation => [anion, cation]))
    .find(
      ([anion, cation]) =>
        !(anion.monatomic && cation.monatomic) &&
        anion.count * anion.charge + cation.count * cation.charge === 0
    );
  if (!pair) return anions.concat(cations).some(reading => !reading.monatomic) ? null : undefined;
  const atoms = [],
    bonds = [];
  for (const { graph, count } of pair)
    for (let copy = 0; copy < count; copy++) {
      const offset = atoms.length,
        index = new Map(graph.atoms.map((atom, i) => [atom.id ?? i, i]));
      atoms.push(...graph.atoms.map(atom => ({ ...atom })));
      bonds.push(
        ...graph.bonds.map(bond => ({
          ...bond,
          a: index.get(bond.a) + offset,
          b: index.get(bond.b) + offset
        }))
      );
    }
  return { atoms: atoms.map((atom, id) => ({ ...atom, id })), bonds };
}
/* The readings of one word of a salt name as ions with a charge of the sign `sign`:
   [{graph, charge, count, monatomic}], with the count of its multiplier. */
function readSpecies(word, sign, parseName) {
  const text = normalizeEnclosingMarks(internalSpelling(norm(word))),
    readings = [];
  for (const ion of MONATOMIC_IONS) {
    if (Math.sign(ion.q) !== sign) continue;
    for (const spelling of [ion.name, ion.english, ...(ion.spellings ?? [])])
      for (const [count, multiplier] of [[1, ''], ...Object.entries(IUPAC_MULTIPLIERS)])
        if (text === multiplier + spelling)
          readings.push({
            graph: { atoms: [{ el: ion.el, q: ion.q }], bonds: [] },
            charge: ion.q,
            count: +count,
            monatomic: true
          });
  }
  if (readings.length) return readings;
  const texts = [[1, word]];
  for (const [count, multiplier] of Object.entries(IUPAC_COMPLEX_MULTIPLIERS)) {
    const enclosed = new RegExp(`^${multiplier}\\((.+)\\)$`).exec(text);
    if (+count > 1 && enclosed) texts.push([+count, enclosed[1]]);
  }
  if (sign < 0)
    for (const [count, multiplier] of Object.entries(IUPAC_MULTIPLIERS))
      if (+count > 1 && text.startsWith(multiplier) && /^[a-z]+$/.test(text.slice(multiplier.length)))
        texts.push([+count, text.slice(multiplier.length)]);
  for (const [count, name] of texts) {
    const ion = readOrganicIon(name, sign, parseName);
    if (ion) readings.push({ ...ion, count, monatomic: false });
  }
  return readings;
}
/* A connected ion read from its name, {graph, charge}, when its charge has the sign `sign`. */
function readOrganicIon(name, sign, parseName) {
  let graph = null;
  try {
    graph = parseName(name);
  } catch (error) {
    rethrowUnlessRefusal(error);
  }
  const charge = graph?.atoms.reduce((sum, atom) => sum + (atom.q || 0), 0) ?? 0;
  return graph && Math.sign(charge) === sign ? { graph, charge } : null;
}
