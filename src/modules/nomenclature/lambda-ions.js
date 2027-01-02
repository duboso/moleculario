/* P-72.3, P-73.1.1.1 with P-14.1.3: the ions of one acyclic heteroatom beyond its standard bonding number: a
   hydride or a hydron added to a λ-hydride (hexafluoro-λ⁵-fosfanueto, tetrafluoro(metil)-λ⁴-sulfânio). The
   other atoms are neutral and make the prefixes, cited without locants. */
import { norm } from '../constants.js';
import { hydrogensOf } from '../chemistry.js';
import { STANDARD_BONDING_NUMBERS, lambdaElement, lambdaMark, readLambda } from './bonding-numbers.js';
import {
  addNameAtom,
  addPrefix,
  completePrefixStereodescriptors,
  setBondingNumber,
  validateNamedGraph
} from './graph-builder.js';
import {
  MONONUCLEAR_ANION_STEMS,
  MONONUCLEAR_CATION_STEMS,
  internalSpelling,
  normalizeEnclosingMarks
} from './lexicon.js';
import { protectStereodescriptors } from './stereodescriptors.js';
import { functionalName } from './name-composition.js';
import { citePrefixGroups, groupPrefixLocants } from './name-tree.js';
import { createMoleculeView } from './molecule-view.js';
import { heavyEdges } from './perception.js';
import { isRingAtom } from './ring-perception.js';
import { describeAlkylidene, describeGroup } from './substituents.js';
import { parsePrefixNames } from './prefixes.js';

const KINDS = [
  { charge: -1, stems: MONONUCLEAR_ANION_STEMS.uide, ending: 'ueto' },
  { charge: 1, stems: MONONUCLEAR_CATION_STEMS, ending: 'io' }
];
/* The name of such an ion; undefined for another structure. */
export function nameLambdaIon(input, namer) {
  const [ion, ...others] = input.atoms.filter(atom => atom.q);
  if (!ion || others.length || !STANDARD_BONDING_NUMBERS[ion.el]) return undefined;
  const view = createMoleculeView(input);
  if (!view) return undefined;
  const { atoms, adj, heavy } = view,
    center = heavy.find(atom => atoms[atom].q),
    { el, q } = atoms[center],
    kind = KINDS.find(({ charge }) => charge === q),
    sum = adj[center].reduce((total, edge) => total + edge.o, 0),
    bonds = sum + hydrogensOf(atoms[center], sum) - 1,
    excess = bonds - STANDARD_BONDING_NUMBERS[el];
  if (!kind?.stems[el] || excess <= 0 || excess % 2 || isRingAtom(center, adj, atoms)) return undefined;
  // P-73.5.1.2: with two oxo groups it is the cation of a sulfonyl group, dioxo-λ⁶-sulfanílio.
  if (q > 0 && adj[center].filter(edge => edge.o === 2 && atoms[edge.i].el === 'O').length > 1)
    return undefined;
  const prefixes = heavyEdges(center, adj, atoms).map(edge => describe(edge));
  if (!prefixes.every(prefix => prefix?.text)) return undefined;
  const cited = citePrefixGroups(groupPrefixLocants(prefixes.map(prefix => ({ prefix, loc: 1 }))), true);
  if (cited === null) return undefined;
  return cited + (cited && '-') + lambdaMark(lambdaElement(el, bonds)) + '-' + kind.stems[el] + kind.ending;

  function describe({ i, o }) {
    const from = new Set([center]);
    if (o > 1 && atoms[i].el === 'C')
      return o === 2 ? describeAlkylidene(i, center, from, adj, atoms, namer) : null;
    return describeGroup(i, center, from, adj, atoms, namer);
  }
}
const NAME = new RegExp(
  `^(.*?)-?(λ[4-7⁴⁵⁶⁷])-(${KINDS.flatMap(({ stems, ending }) =>
    Object.values(stems).map(stem => stem + ending)
  ).join('|')})$`
);
/* Name reader; undefined for another name. */
export function readLambdaIon(source, parseName) {
  const [, groups, mark, word] =
    NAME.exec(normalizeEnclosingMarks(internalSpelling(norm(protectStereodescriptors(source.trim()))))) ?? [];
  if (!word) return undefined;
  const kind = KINDS.find(({ stems, ending }) => Object.values(stems).some(stem => stem + ending === word)),
    el = Object.keys(kind.stems).find(key => kind.stems[key] + kind.ending === word),
    prefixes = groups ? parsePrefixNames(groups, parseName, true) : [];
  if (!prefixes) return undefined;
  const graph = { atoms: [], bonds: [] },
    center = addNameAtom(graph, el);
  graph.atoms[center].q = kind.charge;
  for (const { prefix } of prefixes) addPrefix(graph, center, prefix, parseName);
  setBondingNumber(graph, center, readLambda(mark) + 1);
  return functionalName(completePrefixStereodescriptors(validateNamedGraph(graph)));
}
