/* P-69.3, P-69.2.3: the organometallic compounds of one metal atom of groups 1, 2, 12 and 13 with single bonds
   to carbon atoms, neutral as drawn. The organyl groups are cited as ligands, in alphanumerical order, before
   the metal: butil-lítio, dietilzinco. With halogen atoms the name is compositional, its electropositive part
   the organometallic one: brometo de metilmagnésio (methylmagnesium bromide), the name in general use.
   P-69.2.7: ferrocene and the other unsubstituted "ocenes", drawn as their three ions. Other ligands,
   metal-hydrogen bonds and the other transition metals (coordination names) are not provided. */
import { norm } from '../constants.js';
import {
  addNameAtom,
  addNameBond,
  addPrefix,
  completePrefixStereodescriptors,
  validateNamedGraph
} from './graph-builder.js';
import { METAL_BONDS } from './bonding-numbers.js';
import { functionalName } from './name-composition.js';
import { internalSpelling } from './lexicon.js';
import { protectStereodescriptors } from './stereodescriptors.js';
import { citePrefixGroups } from './name-tree.js';
import { createMoleculeView } from './molecule-view.js';
import { describeGroup } from './substituents.js';
import { namedGraphsEquivalent } from './verification.js';
import { parsePrefixNames } from './prefixes.js';

/* The names of the metals. */
const METALS = Object.freeze({
  ...{ Li: 'litio', Na: 'sodio', K: 'potassio', Rb: 'rubidio', Cs: 'cesio' },
  ...{ Be: 'berilio', Mg: 'magnesio', Ca: 'calcio', Sr: 'estroncio', Ba: 'bario' },
  ...{ Zn: 'zinco', Cd: 'cadmio', Hg: 'mercurio' }
});
/* P-69.1, P-68.1.1: the parent hydrides of group 13 below boron, named substitutively: trietilalumano. */
const HYDRIDES = Object.freeze({ Al: 'alumano', Ga: 'galano', In: 'indigano', Tl: 'talano' });
const HALIDES = Object.freeze({ F: 'fluoreto', Cl: 'cloreto', Br: 'brometo', I: 'iodeto' });
const COUNTS = Object.freeze({ 1: '', 2: 'di' });
/* P-69.2.7: the metal of each metallocene, two cyclopentadienide ions and M²⁺. */
const OCENES = Object.freeze({
  Fe: 'ferroceno',
  Ru: 'rutenoceno',
  Os: 'osmoceno',
  Ni: 'niqueloceno',
  Cr: 'cromoceno',
  Co: 'cobaltoceno',
  V: 'vanadoceno'
});

/* The name of an organometallic compound; undefined when the structure is not one of these. */
export function nameOrganometallic(input, namer) {
  return nameOcene(input) ?? nameHydridoAnion(input, namer.nameStructure) ?? nameWithSigmaBonds(input, namer);
}
/* P-72.3, P-69.1: the anions of the group 13 hydrides below boron, named as those of boron: alumanueto,
   tetrametilalumanueto. */
const ANION_STEMS = Object.freeze({ Al: 'aluman', Ga: 'galan', In: 'indigan', Tl: 'talan' });
const HYDRIDO_ANION = new RegExp(`(${Object.values(ANION_STEMS).join('|')})ueto$`);
function nameHydridoAnion(input, nameStructure) {
  const center = input.atoms.find(atom => ANION_STEMS[atom.el] && atom.q === -1);
  if (!center || input.atoms.some(atom => atom !== center && (atom.el === 'B' || METAL_BONDS[atom.el])))
    return undefined;
  const id = center.id ?? input.atoms.indexOf(center),
    bonds = input.bonds.reduce((sum, { a, b, o }) => sum + (a === id || b === id ? o : 0), 0);
  if (bonds + (center.hx ?? 0) !== 4) return undefined;
  const name = nameStructure({
    ...input,
    atoms: input.atoms.map(atom => (atom === center ? { ...atom, el: 'B', hx: undefined } : atom))
  });
  return name?.endsWith('boranueto')
    ? name.slice(0, -'boranueto'.length) + ANION_STEMS[center.el] + 'ueto'
    : undefined;
}
function readHydridoAnion(text, parseName) {
  const [, stem] = HYDRIDO_ANION.exec(text) ?? [];
  if (!stem) return undefined;
  const graph = parseName(text.slice(0, -(stem + 'ueto').length) + 'boranueto'),
    center = graph?.atoms.findIndex(atom => atom.el === 'B' && atom.q === -1) ?? -1;
  if (center < 0) return null;
  const bonds = graph.bonds.reduce((sum, { a, b, o }) => sum + (a === center || b === center ? o : 0), 0);
  graph.atoms[center] = {
    ...graph.atoms[center],
    el: Object.keys(ANION_STEMS).find(el => ANION_STEMS[el] === stem),
    ...(bonds < 4 ? { hx: 4 - bonds } : {})
  };
  return graph;
}
function nameWithSigmaBonds(input, namer) {
  const metals = input.atoms.filter(atom => METAL_BONDS[atom.el]);
  if (metals.length !== 1 || metals[0].q) return undefined;
  const view = createMoleculeView(input);
  if (!view) return undefined;
  const { atoms, adj, heavy } = view,
    metal = heavy.find(atom => METAL_BONDS[atoms[atom].el]),
    { el, hx } = atoms[metal],
    ligands = adj[metal].filter(({ i }) => atoms[i].el !== 'H'),
    hydride = HYDRIDES[el],
    hydrogens = adj[metal].length - ligands.length + (hx ?? 0),
    isHalogen = ({ i }) => HALIDES[atoms[i].el];
  if (
    ligands.length + hydrogens !== METAL_BONDS[el] ||
    (hydrogens && !hydride) ||
    ligands.some(link => link.o !== 1) ||
    !ligands.some(({ i }) => atoms[i].el === 'C') ||
    (!hydride && ligands.some(link => atoms[link.i].el !== 'C' && !isHalogen(link)))
  )
    return undefined;
  const halogens = hydride ? [] : ligands.filter(isHalogen).map(({ i }) => atoms[i].el),
    grouped = new Map();
  for (const link of ligands) {
    if (!hydride && isHalogen(link)) continue;
    const prefix = describeGroup(link.i, metal, new Set([metal]), adj, atoms, namer);
    if (!prefix?.text) return null;
    grouped.set(prefix, [...(grouped.get(prefix) ?? []), 1]);
  }
  const cited = citePrefixGroups(grouped, true),
    name = hydride ?? METALS[el];
  if (!cited) return null;
  // Butil-lítio: a hyphen between equal letters, and after a group with locants.
  const compound = cited + (cited.endsWith(name[0]) || /\d-il$/.test(cited) ? '-' : '') + name;
  return halogens.length ? `${COUNTS[halogens.length]}${HALIDES[halogens[0]]} de ${compound}` : compound;
}
function nameOcene({ atoms, bonds }) {
  const metals = atoms.filter(atom => OCENES[atom.el]),
    carbons = atoms.filter(atom => atom.el === 'C');
  if (metals.length !== 1 || metals[0].q !== 2 || carbons.length !== 10) return undefined;
  const given = { atoms: atoms.map((atom, i) => ({ ...atom, id: atom.id ?? i })), bonds };
  return namedGraphsEquivalent(given, oceneGraph(metals[0].el)) ? OCENES[metals[0].el] : undefined;
}
function oceneGraph(el) {
  const graph = { atoms: [], bonds: [] };
  for (let ring = 0; ring < 2; ring++) {
    const own = Array.from({ length: 5 }, () => addNameAtom(graph, 'C'));
    own.forEach((atom, k) => addNameBond(graph, atom, own[(k + 1) % 5], k === 0 || k === 2 ? 2 : 1));
    graph.atoms[own[4]].q = -1;
  }
  graph.atoms[addNameAtom(graph, el)].q = 2;
  return graph;
}

/* ---------------------------------------------------------------- reading */

const METAL_NAMES = new Map(
    [METALS, HYDRIDES].flatMap(names => Object.entries(names).map(([el, name]) => [name, el]))
  ),
  HALIDE_ELEMENTS = new Map(Object.entries(HALIDES).map(([el, name]) => [name, el])),
  COMPOUND = new RegExp(
    `^(?:(di)?(${[...HALIDE_ELEMENTS.keys()].join('|')}) de )?(.+?)-?(${[...METAL_NAMES.keys()].join('|')})$`
  ),
  OCENE_ELEMENTS = new Map(Object.entries(OCENES).map(([el, name]) => [name, el]));
/* Name reader; undefined when the name is not one of these. */
export function readOrganometallicName(source, parseName) {
  const text = internalSpelling(norm(protectStereodescriptors(source.trim())));
  if (OCENE_ELEMENTS.has(text)) return oceneGraph(OCENE_ELEMENTS.get(text));
  const hydridoAnion = readHydridoAnion(text, parseName);
  if (hydridoAnion !== undefined) return hydridoAnion;
  const [, twice, halide, groups, metal] = COMPOUND.exec(text) ?? [];
  if (!metal || /\sde\s/.test(groups)) return undefined;
  const el = METAL_NAMES.get(metal),
    halogens = halide ? (twice ? 2 : 1) : 0,
    prefixes = parsePrefixNames(groups.replace(/ /g, ''), parseName, true),
    missing = prefixes ? METAL_BONDS[el] - prefixes.length - halogens : -1;
  if (missing < 0 || (missing && !HYDRIDES[el]) || (halogens && HYDRIDES[el])) return undefined;
  const graph = { atoms: [], bonds: [] },
    center = addNameAtom(graph, el),
    halogenAtoms = Array.from({ length: halogens }, () => addNameAtom(graph, HALIDE_ELEMENTS.get(halide)));
  for (const atom of halogenAtoms) addNameBond(graph, center, atom, 1);
  if (missing) graph.atoms[center].hx = missing;
  for (const { prefix } of prefixes) addPrefix(graph, center, prefix, parseName);
  return functionalName(
    completePrefixStereodescriptors(validateNamedGraph(graph)),
    halogens ? [halogenAtoms] : []
  );
}
