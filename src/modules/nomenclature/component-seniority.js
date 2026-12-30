/* The order of the components of an adduct (P-14.8.1, P-14.8.2, P-68.1.6.1): Lewis bases before Lewis acids; in each
   of these, the organic ones first, by the seniority of classes (P-41) and then of parent hydrides (P-44), and the
   inorganic ones, those without carbon, by increasing number and in alphabetical order (IR-5.5). Water comes last. */
import { baseElement } from './bonding-numbers.js';
import { rethrowUnlessRefusal } from './errors.js';
import { comparePrefixNames } from './name-tree.js';
import { ringHeteroatomKey } from './parent-hydride.js';
import { createMoleculeView } from './perception.js';
import {
  analyzeCharacteristicGroups,
  describeSubstitutiveStructure,
  substitutiveParentAtoms
} from './substitutive.js';
import { IUPAC_FUNCTIONAL_GROUP_SENIORITY, suffixForm } from './suffixes.js';

/* P-41, classes 21 to 40: the senior atom of a parent hydride. */
const SENIOR_ATOMS = [
    ...['N', 'P', 'As', 'Sb', 'Bi', 'Si', 'Ge', 'Sn', 'Pb', 'B', 'Al', 'Ga', 'In', 'Tl'],
    ...['O', 'S', 'Se', 'Te', 'F', 'Cl', 'Br', 'I', 'C']
  ],
  LEWIS_ACID_CENTERS = ['B', 'Al', 'Ga', 'In', 'Tl'],
  // Classes named by functional class, told by the first word of the name.
  CLASS_WORDS = [
    [/^\S*anidrido /, 'anhydride'],
    [/^\S*(?:fluoreto|cloreto|brometo|iodeto|cianeto|azida|cianato) de /, 'acidHalide'],
    [/^(?:\S+-)?[aá]cido /, 'phosphoricAcid']
  ];
/* Two lists of numbers, the first difference deciding. */
const compareNumbers = (left, right) => {
  const at = left.findIndex((value, k) => value !== right[k]);
  return at < 0 ? 0 : left[at] - (right[at] ?? 0);
};
const rankOfClass = group => IUPAC_FUNCTIONAL_GROUP_SENIORITY.indexOf(group);

/* A borane, an alumane or a halide of these elements: a neutral atom with three single bonds, none to an atom that
   gives it electrons (boric acid). */
function isLewisAcid({ atoms, bonds }) {
  const at = new Map(atoms.map((atom, i) => [atom.id ?? i, atom]));
  return atoms.some((atom, i) => {
    if (!LEWIS_ACID_CENTERS.includes(atom.el) || atom.q) return false;
    const own = bonds.filter(({ a, b }) => [a, b].includes(atom.id ?? i));
    return (
      own.length <= 3 &&
      own.every(
        ({ a, b, o }) => o === 1 && !['O', 'N', 'S'].includes(at.get(a === (atom.id ?? i) ? b : a).el)
      )
    );
  });
}
/* The seniority of an organic component, as a key to minimize: its class, then its parent hydride by P-44: the most
   principal groups, the senior atom, a ring before a chain, the heteroatoms, the size, the multiple bonds and the
   prefixes. */
function seniorityOf({ graph, name }, namer) {
  // P-41: the ions of a salt are senior to every other class.
  const charge = atom => atom.q || 0;
  if (graph.isSalt) return [-2];
  const view = createMoleculeView(graph),
    analysis = view && refusedAsNull(() => analyzeCharacteristicGroups(view));
  const word = CLASS_WORDS.find(([pattern]) => pattern.test(name))?.[1];
  if (!analysis) return [word ? rankOfClass(word) : IUPAC_FUNCTIONAL_GROUP_SENIORITY.length];
  const { principal } = analysis,
    kind = principal.kind && (suffixForm(principal.kind)?.class ?? principal.kind),
    suffixRank = principal.esters?.length ? rankOfClass('ester') : kind ? rankOfClass(kind) : Infinity,
    // An acid of carbon may be read by its class word too.
    isWordClass = word && !(word === 'phosphoricAcid' && suffixRank >= 0 && suffixRank < rankOfClass(word)),
    // Zwitterions and amine oxides have no place among the suffixes: they come before the acids.
    rank = isWordClass ? rankOfClass(word) : graph.atoms.some(charge) && principal.oxide ? -1 : suffixRank,
    parent = refusedAsNull(() => substitutiveParentAtoms(view, analysis, namer))?.[0] ?? view.heavy,
    description = refusedAsNull(() => describeSubstitutiveStructure(view, analysis, namer));
  const members = new Set(parent),
    inside = view.edges.filter(({ a, c }) => members.has(a) && members.has(c)),
    rings = inside.length - parent.length + 1,
    hetero = ringHeteroatomKey(parent, view.atoms),
    seniorAtom = Math.min(...parent.map(atom => SENIOR_ATOMS.indexOf(baseElement(view.atoms[atom].el)))),
    greatestFirst = [
      description?.suffix.locants?.length ?? 0,
      -seniorAtom,
      rings > 0 ? 1 : 0,
      ...hetero.first,
      rings,
      parent.length,
      ...hetero.last,
      inside.filter(({ o }) => o > 1).length,
      description?.prefixes?.length ?? 0
    ].map(value => -value);
  return [
    Number.isFinite(rank) ? rank : IUPAC_FUNCTIONAL_GROUP_SENIORITY.length + seniorAtom,
    ...greatestFirst
  ];
}
function refusedAsNull(action) {
  try {
    return action();
  } catch (error) {
    rethrowUnlessRefusal(error);
    return null;
  }
}
/* Below zero when the first of two organic compounds, {graph, name}, is the senior one; zero when they are alike. */
export const compareSeniority = (left, right, namer) =>
  compareNumbers(seniorityOf(left, namer), seniorityOf(right, namer));
/* The components, [{name, graph, count, isWater}], in the order of the name. */
export function inOrderOfSeniority(components, namer) {
  const isOrganic = ({ graph }) => graph.atoms.some(({ el }) => el === 'C');
  const keyed = components.map(component => ({
    component,
    group: [component.isWater, isLewisAcid(component.graph), !isOrganic(component)].map(Number),
    key: isOrganic(component) ? seniorityOf(component, namer) : [component.count]
  }));
  return keyed
    .sort(
      (left, right) =>
        compareNumbers(left.group, right.group) ||
        compareNumbers(left.key, right.key) ||
        comparePrefixNames(left.component.name, right.component.name)
    )
    .map(({ component }) => component);
}
