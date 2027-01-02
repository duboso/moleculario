/* P-65.5: the halides and pseudohalides of the acids of carbon, sulfur, selenium and tellurium: the group
   in place of the hydroxy group of each acid. Depends on no naming operation. */
import { heavyEdges, isOxidizedChalcogen } from './perception.js';
import { CHALCOGENS, HALOGENS } from '../elements.js';
/* Table 6.3: the class words, in the order of the prefixes of the groups (P-65.5.1). */
export const HALIDE_WORDS = Object.freeze({
  F: 'fluoreto',
  Cl: 'cloreto',
  Br: 'brometo',
  I: 'iodeto',
  azide: 'azida',
  cyanide: 'cianeto',
  isocyanide: 'isocianeto',
  isocyanate: 'isocianato',
  isothiocyanate: 'isotiocianato',
  isoselenocyanate: 'isosselenocianato',
  isotellurocyanate: 'isotelurocianato'
});
/* The atoms of each group, the first one on the acyl group: [element, attached to, bond order, charge]. */
const cyanate = element => [
  ['N', -1, 1],
  ['C', 0, 2],
  [element, 1, 2]
];
export const HALIDE_STRUCTURES = Object.freeze({
  ...Object.fromEntries(HALOGENS.map(el => [el, [[el, -1, 1]]])),
  azide: [
    ['N', -1, 1],
    ['N', 0, 2, 1],
    ['N', 1, 2, -1]
  ],
  cyanide: [
    ['C', -1, 1],
    ['N', 0, 3]
  ],
  isocyanide: [
    ['N', -1, 1, 1],
    ['C', 0, 3, -1]
  ],
  isocyanate: cyanate('O'),
  isothiocyanate: cyanate('S'),
  isoselenocyanate: cyanate('Se'),
  isotellurocyanate: cyanate('Te')
});
/* The group whose first atom is `start`, bonded to `from`: {word key, atoms}, or null. */
export function halideGroup(start, from, adj, atoms) {
  const heavy = i => heavyEdges(i, adj, atoms);
  for (const [group, structure] of Object.entries(HALIDE_STRUCTURES)) {
    const found = [];
    let previous = from,
      current = start;
    for (const [k, [el, , order, charge = 0]] of structure.entries()) {
      const edge = heavy(previous).find(item => item.i === current),
        next = heavy(current).filter(item => item.i !== previous);
      if (atoms[current].el !== el || (atoms[current].q || 0) !== charge || edge.o !== order) break;
      if (next.length !== (k === structure.length - 1 ? 0 : 1)) break;
      found.push(current);
      [previous, current] = [current, next[0]?.i];
    }
    if (found.length === structure.length) return { group, atoms: found };
  }
  return null;
}
const DOUBLE_PARTNERS = ['O', 'S', 'Se', 'Te', 'N'];
/* P-41: the class of the halides of each acid, in the order of the acids. */
export const ACYL_HALIDE_CLASSES = Object.freeze([
  'acidHalide',
  'sulfonicHalide',
  'sulfinicHalide',
  'carbonicHalide'
]);
/* The halides of a structure: [{center (the atom of the acid), class, group, atoms (of the group)}]. */
export function perceiveAcylHalides({ atoms, adj, heavy }, cyclicAtoms) {
  return heavy.flatMap(center => {
    const { el, q } = atoms[center];
    if (!['C', 'S', 'Se', 'Te'].includes(el) || q || cyclicAtoms.has(center)) return [];
    const around = heavyEdges(center, adj, atoms),
      double = around.filter(edge => edge.o === 2 && DOUBLE_PARTNERS.includes(atoms[edge.i].el)),
      single = around.filter(edge => edge.o === 1);
    if (
      !double.length ||
      double.length > (el === 'C' ? 1 : 2) ||
      double.length + single.length !== around.length
    )
      return [];
    const halides = single.flatMap(edge => {
      const found = halideGroup(edge.i, center, adj, atoms);
      return found ? [{ ...found, center }] : [];
    });
    if (!halides.length) return [];
    const others = single.length - halides.length,
      isHeteroatom = edge =>
        !cyclicAtoms.has(edge.i) && !['C', 'Si', 'Ge', 'Sn', 'Pb'].includes(atoms[edge.i].el),
      rest = single.filter(edge => !halides.some(item => item.atoms[0] === edge.i));
    if (el !== 'C') {
      // On an amino group it is a halide of sulfuric acid (cloreto de sulfamoíla; oxoacids.js).
      if (halides.length !== 1 || others !== 1 || rest.some(isHeteroatom)) return [];
      return halides.map(item => ({
        ...item,
        class: double.length === 2 ? 'sulfonicHalide' : 'sulfinicHalide'
      }));
    }
    // Of carbonic acid: both groups, or one beside an amino group (cloreto de dimetilcarbamoíla).
    if (halides.length === 2) return halides.map(item => ({ ...item, class: 'carbonicHalide' }));
    // On another heteroatom it is a halide of its carboxylic acid (cloreto de fosfanocarbonila).
    const carbonic = rest.some(
      edge =>
        ['N', ...CHALCOGENS].includes(atoms[edge.i].el) &&
        !isOxidizedChalcogen(edge, adj, atoms) &&
        !cyclicAtoms.has(edge.i)
    );
    if (carbonic && !rest.every(edge => atoms[edge.i].el === 'N')) return [];
    return halides.map(item => ({ ...item, class: carbonic ? 'carbonicHalide' : 'acidHalide' }));
  });
}
