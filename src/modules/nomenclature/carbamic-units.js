import { addNameAtom, addNameBond, validateNamedGraph } from './graph-builder.js';
import { IUPAC_COMPLEX_MULTIPLIERS, IUPAC_MULTIPLIERS } from './lexicon.js';
import { composedOf, copyAt } from './name-composition.js';
import { readPolyvalentGroup, namePolyvalentGroup } from './multiplicative.js';
import { enclose } from './name-tree.js';
import { collectSubstituentAtoms } from './perception.js';
import { perceiveCharacteristicGroups } from './characteristic-groups.js';
/* P-51.3.1, P-65.2.1.2: the carbamic acids of a polyamine, by multiplicative nomenclature
   (ácido etano-1,2-di-ildicarbâmico): the polyvalent group between the nitrogen atoms and the
   multiplied acid. Provided for carbamic acids and their dithioic analogues (ácido
   etano-1,2-di-ilbis(carbamoditioico)) whose nitrogen atoms have no other group. */
const UNITS = Object.freeze([
  { chalcogen: 'O', stem: 'carbamico', multipliers: IUPAC_MULTIPLIERS, cite: stem => stem },
  { chalcogen: 'S', stem: 'carbamoditioico', multipliers: IUPAC_COMPLEX_MULTIPLIERS, cite: enclose }
]);
/* The name, or null when the structure is not one of these acids. */
export function nameMultipliedCarbamicAcid(view, namer) {
  const { atoms, adj, heavy } = view,
    acids = perceiveCharacteristicGroups(view).carbonicAcids;
  if (acids.length < 2 || !IUPAC_MULTIPLIERS[acids.length]) return null;
  const unit = UNITS.find(({ chalcogen }) => chalcogen === acids[0].double.element),
    units = new Set(),
    roots = [];
  for (const { center, double, hydroxyls, amino } of acids) {
    const [hydroxyl, second] = hydroxyls;
    if (!amino || amino.roots.length !== 1 || double.element !== unit?.chalcogen || second) return null;
    if (hydroxyl.element !== unit.chalcogen || hydroxyl.peroxy || hydroxyl.root !== null) return null;
    for (const atom of [center, double.atom, amino.atom, ...hydroxyl.atoms]) units.add(atom);
    roots.push(rootOf(amino.roots[0]));
  }
  const central = collectSubstituentAtoms(roots[0], units, adj, atoms);
  if (!roots.every(root => central.includes(root)) || central.length + units.size !== heavy.length)
    return null;
  const group = namePolyvalentGroup(central, roots, view, namer);
  if (!group) return null;
  const cited = group.composite || /[()[\]]/.test(group.name) ? enclose(group.name) : group.name;
  return 'ácido ' + cited + unit.multipliers[acids.length] + unit.cite(unit.stem);
}
const rootOf = root => root?.i ?? root;
const MULTIPLIED_NAME = new RegExp(
  `^(.+?)(?:${UNITS.map(
    ({ stem, multipliers, cite }) =>
      `(${[2, 3, 4].map(n => multipliers[n]).join('|')})${cite(stem).replace(/[()]/g, '\\$&')}`
  ).join('|')})$`
);
/* Name reader: the acid on each free valence of the group; undefined for another name. */
export function readMultipliedCarbamicAcid({ s, stereo, nitrogenPrefixes }, parseName) {
  const [, text, ...found] = MULTIPLIED_NAME.exec(s) ?? [],
    unit = UNITS[found.findIndex(Boolean)],
    multiplier = found.find(Boolean);
  if (!text || stereo.length || nitrogenPrefixes.length) return undefined;
  const central = readPolyvalentGroup(text, parseName);
  if (!central || unit.multipliers[central.valences.length] !== multiplier) return undefined;
  const graph = {
      atoms: central.graph.atoms.map(atom => ({ ...atom })),
      bonds: central.graph.bonds.map(bond => ({ ...bond }))
    },
    from = graph.atoms.length;
  for (const valence of central.valences) {
    const nitrogen = addNameAtom(graph, 'N'),
      carbon = addNameAtom(graph, 'C');
    addNameBond(graph, valence, nitrogen);
    addNameBond(graph, nitrogen, carbon);
    addNameBond(graph, carbon, addNameAtom(graph, unit.chalcogen), 2);
    addNameBond(graph, carbon, addNameAtom(graph, unit.chalcogen));
  }
  return composedOf(validateNamedGraph(graph), [
    { text, copies: [copyAt(central.graph, 0)] },
    {
      text: multiplier + unit.cite(unit.stem),
      atoms: Array.from({ length: graph.atoms.length - from }, (_, i) => from + i)
    }
  ]);
}
