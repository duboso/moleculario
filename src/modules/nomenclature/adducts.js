/* Adducts and hydrates (P-14.8, IR-5.5): the names of the components joined by em dashes, with the proportions:
   sulfato de cobre(2+)—água (1/5), ácido 4-nitrobenzoico—quinolin-8-ol (1/1). Hydrates are also read by their
   classical name, sulfato de cobre(2+) penta-hidratado. A component is a neutral molecule or a salt; two of them side
   by side are taken as an adduct. */
import { norm } from '../constants.js';
import { WATER, adductName, splitAdduct } from './adduct-names.js';
import { inOrderOfSeniority } from './component-seniority.js';
import { NomenclatureError, rethrowUnlessRefusal } from './errors.js';
import { composedOf } from './name-composition.js';
import { appendCopy, components, greatestCommonDivisor, substructure } from './salts.js';
import { namedGraphsEquivalent } from './verification.js';

const molecule = (name, english, elements, bonds = []) => ({
  name,
  english,
  graph: {
    atoms: elements.map(([el, q = 0], id) => ({ id, el, q, x: id, y: 0 })),
    bonds: bonds.map(([a, b, o]) => ({ a, b, o }))
  }
});
/* Small molecules that have no name by the other rules; by themselves, the library of the app names them. */
const SMALL_MOLECULES = [
  molecule(WATER, 'water', [['O']]),
  molecule('fluoreto de hidrogênio', 'hydrogen fluoride', [['F']]),
  molecule('cloreto de hidrogênio', 'hydrogen chloride', [['Cl']]),
  molecule('brometo de hidrogênio', 'hydrogen bromide', [['Br']]),
  molecule('iodeto de hidrogênio', 'hydrogen iodide', [['I']]),
  molecule('peróxido de hidrogênio', 'hydrogen peroxide', [['O'], ['O']], [[0, 1, 1]]),
  molecule(
    'monóxido de carbono',
    'carbon monoxide',
    [
      ['C', -1],
      ['O', 1]
    ],
    [[0, 1, 3]]
  ),
  molecule(
    'dióxido de carbono',
    'carbon dioxide',
    [['C'], ['O'], ['O']],
    [
      [0, 1, 2],
      [0, 2, 2]
    ]
  ),
  molecule(
    'dióxido de enxofre',
    'sulfur dioxide',
    [['S'], ['O'], ['O']],
    [
      [0, 1, 2],
      [0, 2, 2]
    ]
  ),
  molecule(
    'trióxido de enxofre',
    'sulfur trioxide',
    [['S'], ['O'], ['O'], ['O']],
    [
      [0, 1, 2],
      [0, 2, 2],
      [0, 3, 2]
    ]
  ),
  molecule('dicloro', 'chlorine', [['Cl'], ['Cl']], [[0, 1, 1]]),
  molecule('dibromo', 'bromine', [['Br'], ['Br']], [[0, 1, 1]]),
  molecule('di-iodo', 'iodine', [['I'], ['I']], [[0, 1, 1]])
];
const smallMoleculeOf = graph =>
  graph.atoms.filter(({ el }) => el !== 'H').length > 4
    ? undefined
    : SMALL_MOLECULES.find(small => namedGraphsEquivalent(graph, small.graph));
/* Whether two of the components are stereoisomers: a racemate is not an adduct (P-93.1.3). */
function hasStereoisomers(graphs) {
  const flat = graphs.map(({ atoms, bonds }) => ({
    atoms: atoms.map(({ id, el, q, hx }) => ({ id, el, q, hx })),
    bonds: bonds.map(({ a, b, o }) => ({ a, b, o }))
  }));
  return flat.some((graph, k) => flat.slice(k + 1).some(other => namedGraphsEquivalent(graph, other)));
}

const chargeOf = ({ atoms }) => atoms.reduce((sum, atom) => sum + (atom.q || 0), 0);
/* The salt that the ions of a structure make, in the least numbers, and how many times they do. */
function saltOf(input, ions) {
  const kinds = [];
  for (const members of ions) {
    const graph = substructure(input, members),
      known = kinds.find(kind => namedGraphsEquivalent(kind.graph, graph));
    if (known) known.copies.push(members);
    else kinds.push({ graph, copies: [members] });
  }
  const count = kinds.reduce((divisor, { copies }) => greatestCommonDivisor(divisor, copies.length), 0),
    members = kinds.flatMap(({ copies }) => copies.slice(0, copies.length / count).flat());
  return { graph: { ...substructure(input, members), isSalt: true }, count };
}
/* The name of an adduct (internal spelling); undefined for another structure, null when a component has no name.
   `nameComponent` names a molecule or a salt by itself. */
export function nameAdduct(input, nameComponent) {
  const parts = components(input);
  if (parts.length < 2) return undefined;
  const ions = [],
    found = new Map();
  for (const members of parts) {
    const graph = substructure(input, members);
    if (chargeOf(graph)) {
      ions.push(members);
      continue;
    }
    const small = smallMoleculeOf(graph),
      name = small?.name ?? nameComponent(graph);
    if (!name) return null;
    const known = found.get(name);
    if (known) known.count++;
    else found.set(name, { name, graph, count: 1, isWater: name === WATER });
  }
  // Without a neutral molecule it is a salt; with one kind of them only, that molecule repeated.
  if (!found.size || found.size + (ions.length ? 1 : 0) < 2) return undefined;
  if (ions.length) {
    const salt = saltOf(input, ions),
      name = chargeOf(salt.graph) ? null : nameComponent(salt.graph);
    if (!name) return null;
    found.set(name, { name, ...salt, isWater: false });
  }
  const species = [...found.values()];
  if (hasStereoisomers(species.map(({ graph }) => graph))) return null;
  // The proportions of a name are the least ones.
  if (species.reduce((divisor, { count }) => greatestCommonDivisor(divisor, count), 0) !== 1) return null;
  return adductName(inOrderOfSeniority(species));
}

/* The structure of an adduct or hydrate from its name; undefined when it is not the name of one. `readComponent`
   reads the name of a component. */
export function readAdduct(source, readComponent) {
  const text = source.trim().normalize('NFC'),
    named = splitAdduct(text);
  if (!named) return undefined;
  // The graphs each component may have: more than one when it lacks a charge (metal-charges.js).
  let refusal = null;
  const read = [];
  for (const { name, isEnding } of named) {
    const word = isEnding ? WATER : norm(name),
      small = SMALL_MOLECULES.find(item => [norm(item.name), item.english].includes(norm(word)));
    if (small) {
      read.push([small.graph]);
      continue;
    }
    try {
      const graph = readComponent(name);
      if (!graph) return null;
      read.push([graph]);
    } catch (error) {
      rethrowUnlessRefusal(error);
      if (!error.structures.length || refusal) throw new NomenclatureError(error.message);
      refusal = error;
      read.push(error.structures);
    }
  }
  // The water of a classical name may be that of an adduct: ácido oxálico—etano-1,2-diamina sesqui-hidratado.
  const isValid = named.at(-1).isEnding ? graph => !chargeOf(graph) : isComponent;
  if (read.flat().some(graph => !isValid(graph)))
    throw new NomenclatureError(
      'Cada parte de um hidrato ou aduto tem de ser uma molécula neutra ou um sal.'
    );
  const choices = read.reduce(
      (lists, graphs) => lists.flatMap(list => graphs.map(graph => [...list, graph])),
      [[]]
    ),
    joined = choices.map(graphs => join(named, graphs));
  if (refusal) throw new NomenclatureError(refusal.message, joined);
  return joined[0];
}
function isComponent(graph) {
  const parts = components(graph);
  return (
    parts.length > 0 &&
    !chargeOf(graph) &&
    (parts.length === 1 || parts.every(members => chargeOf(substructure(graph, members))))
  );
}
function join(named, graphs) {
  const whole = { atoms: [], bonds: [] },
    pieces = named.map(({ name, count, isEnding }, k) => {
      const copies = Array.from({ length: count }, () => appendCopy(whole, graphs[k])),
        isSmall = isEnding || SMALL_MOLECULES.some(({ graph }) => graph === graphs[k]);
      return isSmall
        ? { text: name, atoms: copies.flatMap(({ graph, atomOf }) => graph.atoms.map((_, i) => atomOf(i))) }
        : { text: name, copies };
    });
  whole.atoms = whole.atoms.map((atom, id) => ({ ...atom, id }));
  return composedOf(whole, pieces);
}
