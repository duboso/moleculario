/* P-73.5.1.1, P-72.5: two to four equal mononuclear ions joined by one polyvalent group, by multiplicative
   nomenclature: (1,4-fenileno)bis(fosfânio), (butano-1,4-di-il)bis(dimetilsulfânio). Those of nitrogen are
   aminium suffixes (butano-1,4-bis(amínio)); a structure with other charges is not provided. */
import { norm } from '../constants.js';
import { extractSubstructure } from './functional-class.js';
import { STANDARD_BONDING_NUMBERS } from './bonding-numbers.js';
import { addNameBond, setBondingNumber, validateNamedGraph } from './graph-builder.js';
import {
  IUPAC_COMPLEX_MULTIPLIERS,
  MONONUCLEAR_ANION_STEMS,
  MONONUCLEAR_CATION_STEMS,
  internalSpelling,
  normalizeEnclosingMarks
} from './lexicon.js';
import { appendGraph, buildCentralGroup, namePolyvalentGroup } from './multiplicative.js';
import { composedOf, copyAt } from './name-composition.js';
import { enclose } from './name-tree.js';
import { collectSubstituentAtoms } from './perception.js';
import { isRingAtom } from './ring-perception.js';

const COUNTS = [2, 3, 4],
  // Those of nitrogen are suffixes, or need the acyl groups of an amide.
  CHARGES = new Map(
    [
      [1, MONONUCLEAR_CATION_STEMS, 'io'],
      [-1, MONONUCLEAR_ANION_STEMS.uide, 'ueto'],
      [-1, MONONUCLEAR_ANION_STEMS.ide, 'eto']
    ].map(([charge, { N: _, ...stems }, ending]) => [ending, { charge, stems }])
  ),
  WORDS = [...CHARGES].flatMap(([ending, { stems }]) => Object.values(stems).map(stem => stem + ending)),
  UNIT = new RegExp(`(?:${WORDS.join('|')})$`);
/* The name; undefined for another structure. `nameStructure` names a unit by itself. */
export function nameMultipliedIon(view, nameStructure) {
  const { atoms, adj, heavy, input, idx } = view,
    centers = heavy.filter(atom => atoms[atom].q);
  if (!COUNTS.includes(centers.length) || atoms.some(atom => atom.stereo)) return undefined;
  const [{ el, q }] = centers.map(atom => atoms[atom]);
  if (
    ![...CHARGES.values()].some(({ charge, stems }) => charge === q && stems[el]) ||
    centers.some(atom => atoms[atom].el !== el || atoms[atom].q !== q || isRingAtom(atom, adj, atoms))
  )
    return undefined;
  const linkOf = center => {
      const links = adj[center].filter(
        edge =>
          atoms[edge.i].el !== 'H' &&
          collectSubstituentAtoms(edge.i, new Set([center]), adj, atoms).some(atom => centers.includes(atom))
      );
      return links.length === 1 && links[0].o === 1 ? links[0].i : null;
    },
    links = centers.map(linkOf);
  if (links.some(link => link === null || centers.includes(link))) return undefined;
  const central = collectSubstituentAtoms(links[0], new Set(centers), adj, atoms).filter(
      atom => atoms[atom].el !== 'H'
    ),
    units = centers.map(center => new Set(heavy.filter(atom => atom === center || sideOf(center).has(atom))));
  if (
    !links.every(link => central.includes(link)) ||
    central.length + units.reduce((sum, unit) => sum + unit.size, 0) !== heavy.length
  )
    return undefined;
  const names = units.map(unit => {
    const fragment = extractSubstructure(input, idx, unit);
    if (!fragment) return null;
    // A hydrogen atom in the place of the central group.
    const center = fragment.atoms.find(atom => atom.q);
    if (center.hx !== undefined) center.hx++;
    return nameStructure(fragment);
  });
  if (!names.every(name => name && name === names[0] && UNIT.test(name))) return undefined;
  const group = namePolyvalentGroup(central, links, view);
  if (!group) return undefined;
  const cited =
    group.composite || /[()[\]]|\d$|^\d,\d-fen/.test(group.name) ? enclose(group.name) : group.name;
  return cited + IUPAC_COMPLEX_MULTIPLIERS[centers.length] + enclose(names[0]);

  function sideOf(center) {
    const blocked = new Set([center, links[centers.indexOf(center)]]);
    return new Set(
      adj[center]
        .filter(edge => !blocked.has(edge.i))
        .flatMap(edge => collectSubstituentAtoms(edge.i, blocked, adj, atoms))
    );
  }
}
const NAME = new RegExp(
  `^(.+?)(${COUNTS.map(n => IUPAC_COMPLEX_MULTIPLIERS[n]).join('|')})\\((.+(?:io|eto))\\)$`
);
/* Name reader; undefined for another name. */
export function readMultipliedIon(source, parseName) {
  const text = normalizeEnclosingMarks(internalSpelling(norm(source.trim()))),
    [, group, multiplier, word] = NAME.exec(text) ?? [];
  if (!word || !UNIT.test(word)) return undefined;
  const central = buildCentralGroup(/^\((.*)\)$/.exec(group)?.[1] ?? group, parseName),
    count = COUNTS.find(n => IUPAC_COMPLEX_MULTIPLIERS[n] === multiplier),
    unit = parseName(word),
    center = unit?.atoms.findIndex(atom => atom.q) ?? -1;
  if (central?.valences.length !== count || center < 0) return undefined;
  const graph = { atoms: [], bonds: [] },
    copies = [];
  appendGraph(graph, central.graph);
  for (const valence of central.valences) {
    const offset = appendGraph(graph, unit);
    addNameBond(graph, valence, offset + center);
    // An anion has one bond fewer (-eto) or more (-ueto) than the hydride.
    const { el, q } = unit.atoms[center];
    if (q < 0)
      setBondingNumber(
        graph,
        offset + center,
        STANDARD_BONDING_NUMBERS[el] + (word.endsWith('ueto') ? 1 : -1)
      );
    copies.push(copyAt(unit, offset));
  }
  return composedOf(validateNamedGraph(graph), [
    { text: group, copies: [copyAt(central.graph, 0)] },
    { text: word, copies }
  ]);
}
