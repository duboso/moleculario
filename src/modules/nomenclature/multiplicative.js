import { heavyEdges, isOxidizedChalcogen, stereodescriptorsOf } from './perception.js';
import { CHALCOGENS, EL } from '../elements.js';
import { chalcogenChains, chalcogenRun, isHydrideRun } from './hetero-chains.js';
import { implicitH } from '../chemistry.js';
import {
  addNameAtom,
  addNameBond,
  addPrefix,
  parentAtomAt,
  takePrefixStereodescriptors,
  validateNamedGraph
} from './graph-builder.js';
import {
  IUPAC_COMPLEX_MULTIPLIERS,
  IUPAC_MULTIPLIERS,
  IUPAC_NUMERICAL_DESCRIPTOR,
  LOCANT_PATTERN,
  citeLocant,
  readLocant,
  readNitrogenLocant,
  unenclose
} from './lexicon.js';
import { citeStereodescriptors, readStereodescriptorList } from './stereodescriptors.js';
import { NomenclatureError } from './errors.js';
import { bareHydrideOf, composedOf, copyAt, readAs } from './name-composition.js';
import { samePrefix } from './implied-locants.js';
import { takesComplexMultiplier } from './name-multipliers.js';
import { unitIsFilled } from './locant-omission.js';
import { enclose, citeInComposite, compareNamesAlphanumerically } from './name-tree.js';
import { comparePrefixLocants } from './locants.js';
import { readPrefixTree } from './prefixes.js';
import { ringAssemblyName } from './ring-assemblies.js';
import { assemblyReadLocant } from './substitutive-grammar.js';
import { describeGroup, describeNitrogenSubstituent } from './substituents.js';
import {
  applyIUPACStereo,
  cipDoubleDescriptor,
  cipGraphContext,
  cipTetraDescriptor,
  hasEquivalentTetrahedralLigands
} from './cip.js';
import { renderSubstitutiveName } from './render.js';
import { analyzeCharacteristicGroups, describeFragment, substitutiveParentAtoms } from './substitutive.js';
import { IUPAC_N_SUBSTITUTABLE_SUFFIX_KINDS, suffixForm } from './suffixes.js';
/* Multiplicative nomenclature (P-15.3): identical parent structures joined by a central
   multiplying group, "4,4′-oxydiphenol", "1,1′-methylenedibenzene", "2,2′-oxydi(ethan-1-ol)".

   P-51.3: it gives the preferred name, rather than substitutive nomenclature, when
     (1) the bonds from the central group to all the units are identical;
     (2) the units are identically substituted, with the same locants, suffixes included;
     (3) the units are not alkanes (P-15.3.4.2): acyclic hydrocarbons are never multiplied.
   The principal characteristic groups are all on the units; the name multiplies the most units
   (P-51.3.2.1), and then has the smallest central group.

   Provided: a central group that is one of the groups of MULTIPLYING_GROUPS (oxy, methylene,
   carbonyl…), or a hydrocarbon chain or monocycle (ethene-1,2-diyl, propane-2,2-diyl,
   1,4-phenylene), with its own substituents or made of several parts (ethane-1,2-diylbis(oxy)).
   Not provided: arms with units on different atoms, and the stereodescriptors of the arms. */

/* Mononuclear and small multiplying groups (P-15.3.1.2, P-29.6, P-63.6), by structure: atoms
   (element, exocyclic oxo count), bonds between them and the atom of each free valence. */
const VALENCE_ENDINGS = Object.freeze({ 2: 'diil', 3: 'triil', 4: 'tetrail', 5: 'pentail', 6: 'hexail' });
const MULTIPLYING_GROUPS = Object.freeze([
  { name: 'oxi', atoms: [['O', 0]], bonds: [], valences: [0, 0] },
  { name: 'sulfanodiil', atoms: [['S', 0]], bonds: [], valences: [0, 0] },
  { name: 'sulfinil', atoms: [['S', 1]], bonds: [], valences: [0, 0] },
  { name: 'sulfonil', atoms: [['S', 2]], bonds: [], valences: [0, 0] },
  { name: 'selanodiil', atoms: [['Se', 0]], bonds: [], valences: [0, 0] },
  { name: 'seleninil', atoms: [['Se', 1]], bonds: [], valences: [0, 0] },
  { name: 'selenonil', atoms: [['Se', 2]], bonds: [], valences: [0, 0] },
  { name: 'telanodiil', atoms: [['Te', 0]], bonds: [], valences: [0, 0] },
  { name: 'azanodiil', atoms: [['N', 0]], bonds: [], valences: [0, 0] },
  { name: 'nitrilo', atoms: [['N', 0]], bonds: [], valences: [0, 0, 0] },
  { name: 'metileno', atoms: [['C', 0]], bonds: [], valences: [0, 0] },
  { name: 'carbonil', atoms: [['C', 1]], bonds: [], valences: [0, 0] },
  // P-65.2.1.5: >C=S.
  {
    name: 'carbonotioil',
    atoms: [
      ['C', 0],
      ['S', 0]
    ],
    bonds: [[0, 1, 2]],
    valences: [0, 0]
  },
  // P-65.2.1.5: >C=NH; "iminometileno" would also be -NH-CH2-.
  {
    name: 'carbonimidoil',
    atoms: [
      ['C', 0],
      ['N', 0]
    ],
    bonds: [[0, 1, 2]],
    valences: [0, 0]
  },
  // P-62.3.1.2, P-15.3.1.2: one free valence double and the other single, in the arms of a composite
  // group: etano-1,2-di-ilbis(azanililideno), …bis(azanililidenometanililideno).
  { name: 'azanililideno', atoms: [['N', 0]], bonds: [], valences: [0, 0], ylidene: true },
  { name: 'metanililideno', atoms: [['C', 0]], bonds: [], valences: [0, 0], ylidene: true },
  { name: 'metanotriil', atoms: [['C', 0]], bonds: [], valences: [0, 0, 0] },
  { name: 'metanotetrail', atoms: [['C', 0]], bonds: [], valences: [0, 0, 0, 0] },
  {
    name: 'peroxi',
    atoms: [
      ['O', 0],
      ['O', 0]
    ],
    bonds: [[0, 1, 1]],
    valences: [0, 1]
  },
  // P-68.3.1.2.1, P-68.3.1.3.1: 4,4′-diazenodi-ildibenzoico, 3,3′-(hidrazina-1,2-di-il)dipropanamida.
  ...[
    ['diazenodiil', 2],
    ['hidrazina-1,2-diil', 1]
  ].map(([name, order]) => ({
    name,
    atoms: [
      ['N', 0],
      ['N', 0]
    ],
    bonds: [[0, 1, order]],
    valences: [0, 1]
  })),
  // P-68.3.1.2.3.3: 4,4′-hidrazinadi-ilidenodi(ciclo-hexano-1-carboxílico).
  {
    name: 'hidrazinadiilideno',
    atoms: [
      ['N', 0],
      ['N', 0]
    ],
    bonds: [[0, 1, 1]],
    valences: [0, 1],
    order: 2
  },
  // P-29.3.2.1, P-15.3.1.2.2.2: 1,1′-etanodi-ilidenobis(2-fenil-hidrazina), metanodi-ilidenobis(azanililideno…).
  { name: 'metanodiilideno', atoms: [['C', 0]], bonds: [], valences: [0, 0], order: 2 },
  {
    name: 'etanodiilideno',
    atoms: [
      ['C', 0],
      ['C', 0]
    ],
    bonds: [[0, 1, 1]],
    valences: [0, 1],
    order: 2
  },
  // P-68.3.2.3.2.2: 4,4′-diarsenodi-ildifenol.
  ...[
    ['P', 'difosfenodiil'],
    ['As', 'diarsenodiil']
  ].map(([element, name]) => ({
    name,
    atoms: [
      [element, 0],
      [element, 0]
    ],
    bonds: [[0, 1, 2]],
    valences: [0, 1]
  })),
  // P-68.3.1.4.1: ácido 4,4′-(triaz-1-eno-1,3-di-il)dibenzoico.
  {
    name: 'triaz-1-eno-1,3-diil',
    atoms: [
      ['N', 0],
      ['N', 0],
      ['N', 0]
    ],
    bonds: [
      [0, 1, 2],
      [1, 2, 1]
    ],
    valences: [0, 2]
  },
  // P-68.1.5.2.3, P-68.3.2.3.2.2: 4,4′-fosfanodi-ildibenzoico, 4,4′,4′′-boranotri-iltrianilina.
  ...[
    ['P', 'fosfano'],
    ['As', 'arsano'],
    ['Sb', 'estibano'],
    ['B', 'borano']
  ].flatMap(([element, hydride]) =>
    [2, 3].map(count => ({
      name: hydride + VALENCE_ENDINGS[count],
      atoms: [[element, 0]],
      bonds: [],
      valences: Array(count).fill(0)
    }))
  ),
  {
    name: 'oxalil',
    atoms: [
      ['C', 1],
      ['C', 1]
    ],
    bonds: [[0, 1, 1]],
    valences: [0, 1]
  },
  { name: 'fosforil', atoms: [['P', 1]], bonds: [], valences: [0, 0, 0] },
  { name: 'arsoril', atoms: [['As', 1]], bonds: [], valences: [0, 0, 0] },
  // P-68.4.1.2, P-68.4.2: the chains of identical or alternating chalcogen atoms, by their ends (trioxidanodi-il,
  // trisselanodi-il, disselenoxanodi-il).
  ...['S', 'Se', 'Te'].map(element => ({
    name: { S: 'disulfanodiil', Se: 'diselanodiil', Te: 'ditelanodiil' }[element],
    atoms: [
      [element, 0],
      [element, 0]
    ],
    bonds: [[0, 1, 1]],
    valences: [0, 1]
  })),
  ...chalcogenChains().map(({ name, elements }) => ({
    name: name + 'diil',
    atoms: elements.map(element => [element, 0]),
    bonds: elements.slice(1).map((_, k) => [k, k + 1, 1]),
    valences: [0, elements.length - 1]
  }))
]);
const MAX_UNITS = 4;

/* ---------------------------------------------------------------- structure perception */

/* The atoms on the far side of the bond from → root, or null when the bond is in a ring. */
function sideOf(root, from, view) {
  const { atoms, adj } = view,
    side = new Set([root]),
    todo = [root];
  for (let p = 0; p < todo.length; p++)
    for (const edge of adj[todo[p]]) {
      if (atoms[edge.i].el === 'H' || side.has(edge.i)) continue;
      if (edge.i === from) {
        if (todo[p] !== root) return null;
        continue;
      }
      side.add(edge.i);
      todo.push(edge.i);
    }
  return side;
}
/* An invariant of a side, some of whose atoms have a mark of their own, as the one that joins the rest (Weisfeiler–Lehman refinement, 1968, cited in the credits): equal sides have equal keys.
   Bond orders inside the side are left out, since two Kekulé forms of one ring differ in them;
   sides with equal keys are only candidates, and the units must also have the same name. */
function sideKey(side, marks, view) {
  const { atoms, adj, hydrogenCount } = view;
  let labels = new Map(
    [...side].map(i => [i, [atoms[i].el, atoms[i].q || 0, hydrogenCount(i), marks.get(i) ?? ''].join(':')])
  );
  for (let round = 0; round < 4; round++)
    labels = new Map(
      [...side].map(i => [
        i,
        labels.get(i) +
          '(' +
          adj[i]
            .filter(edge => side.has(edge.i))
            .map(edge => labels.get(edge.i))
            .sort()
            .join(',') +
          ')'
      ])
    );
  return side.size + '|' + [...labels.values()].sort().join(';');
}
/* Candidate partitions into identical units and a central group: sides hanging from the rest of
   the molecule by one bond each, with equal keys and no atom in common. Most units first, then the
   smallest central group. */
function multiplicativePartitions(view) {
  const { atoms, adj, heavy } = view,
    classes = new Map();
  for (const from of heavy)
    for (const edge of adj[from]) {
      if (atoms[edge.i].el === 'H') continue;
      const side = sideOf(edge.i, from, view);
      if (!side || side.size * 2 > heavy.length) continue;
      const key = sideKey(side, new Map([[edge.i, 'root' + edge.o]]), view);
      if (!classes.has(key)) classes.set(key, []);
      classes.get(key).push({ root: edge.i, from, order: edge.o, side });
    }
  const partitions = [];
  const addPartition = units => {
    const central = heavy.filter(i => units.every(unit => !unit.side.has(i)));
    if (units.length >= 2 && units.length <= MAX_UNITS && central.length) partitions.push({ units, central });
  };
  for (const sides of classes.values()) {
    if (sides.length < 2) continue;
    const units = [];
    for (const side of sides)
      if (units.every(unit => ![...side.side].some(i => unit.side.has(i)))) units.push(side);
    addPartition(units);
    // Those of one place in the molecule, the others staying in the central group (P-45.1.2:
    // 1,1′-[(fenilmetileno)bis(sulfanodi-ilmetileno)]dibenzeno).
    if (units.length < 3) continue;
    const places = new Map();
    for (const unit of units) {
      const rest = new Set(heavy.filter(i => !unit.side.has(i))),
        place = sideKey(rest, new Map([[unit.from, 'root' + unit.order]]), view);
      places.set(place, [...(places.get(place) ?? []), unit]);
    }
    if (places.size > 1) for (const group of places.values()) addPartition(group);
  }
  return partitions.sort((a, b) => b.units.length - a.units.length || a.central.length - b.central.length);
}
/* ---------------------------------------------------------------- the central group */

/* The atoms of a small central group matched to an entry of MULTIPLYING_GROUPS: each central
   atom carries only its exocyclic oxo atoms and the bonds to the units. {name, order}, order being the
   atoms of the chain by locant, or null. */
function matchMultiplyingGroup(central, units, view) {
  const { atoms, adj } = view,
    centralSet = new Set(central),
    oxo = new Map(),
    skeleton = [];
  for (const i of central) {
    const neighbors = adj[i].filter(edge => atoms[edge.i].el !== 'H' && centralSet.has(edge.i));
    const isOxo =
      atoms[i].el === 'O' &&
      neighbors.length === 1 &&
      neighbors[0].o === 2 &&
      ['C', 'S', 'Se', 'P', 'As'].includes(atoms[neighbors[0].i].el) &&
      !units.some(unit => unit.from === i);
    if (isOxo) oxo.set(neighbors[0].i, (oxo.get(neighbors[0].i) || 0) + 1);
    else skeleton.push(i);
  }
  if (central.some(i => (atoms[i].q || 0) !== 0)) return null;
  const valenceCount = i => units.filter(unit => unit.from === i).length,
    skeletonSet = new Set(skeleton),
    skeletonBonds = skeleton.reduce(
      (sum, i) => sum + adj[i].filter(edge => skeletonSet.has(edge.i) && i < edge.i).length,
      0
    );
  const doubles = skeleton.reduce(
    (sum, i) =>
      sum + adj[i].filter(edge => edge.o > 1 && atoms[edge.i].el !== 'H' && !centralSet.has(edge.i)).length,
    0
  );
  // The atoms from one end of the chain to the other, whatever order they were drawn in.
  const bondedIn = i => adj[i].filter(edge => skeletonSet.has(edge.i)).map(edge => edge.i),
    chain = [skeleton.find(i => bondedIn(i).length < 2) ?? skeleton[0]];
  for (let next; (next = bondedIn(chain.at(-1)).find(i => !chain.includes(i))) !== undefined;)
    chain.push(next);
  if (chain.length !== skeleton.length) return null;
  for (const group of MULTIPLYING_GROUPS) {
    if (doubles !== (group.ylidene ? 1 : group.order === 2 ? group.valences.length : 0)) continue;
    if (group.atoms.length !== skeleton.length || group.valences.length !== units.length) continue;
    const orders = chain.length === 1 ? [chain] : [chain, [...chain].reverse()];
    for (const order of orders) {
      const fits =
        group.atoms.every(
          ([el, oxoCount], k) => atoms[order[k]].el === el && (oxo.get(order[k]) || 0) === oxoCount
        ) &&
        group.atoms.every((_, k) => valenceCount(order[k]) === group.valences.filter(v => v === k).length) &&
        group.bonds.every(([a, b, o]) => adj[order[a]].some(edge => edge.i === order[b] && edge.o === o)) &&
        skeletonBonds === group.bonds.length;
      if (fits) return { name: group.name, order };
    }
  }
  return null;
}
/* The group of matchMultiplyingGroup with the descriptors of its double bonds, [(1E)-triaz-1-eno-1,3-di-il]:
   {name, substituted, cited}, as nameHydrideGroup gives; null if there is none. */
function describeMultiplyingGroup(central, units, view) {
  const match = matchMultiplyingGroup(central, units, view);
  if (!match) return null;
  const { adj, atoms, citesStereo } = view,
    descriptors = !citesStereo
      ? []
      : match.order.slice(1).flatMap((atom, k) => {
          const before = match.order[k],
            isDouble = adj[before].some(edge => edge.i === atom && edge.o === 2),
            kind = isDouble && stereodescriptorsOf(atoms).double(before, atom);
          return kind ? [{ loc: k + 1, kind }] : [];
        });
  return {
    name: citeStereodescriptors(descriptors) + match.name,
    locantOf: atom => match.order.indexOf(atom) + 1,
    substituted: descriptors.length > 0,
    cited: [new Set(central)]
  };
}
/* P-29.6, P-32.1, P-29.3: a parent hydride (carbon chain or ring, heteromonocycle)
   with free valences at `valences` (atoms of its skeleton), its own substituents cited before it:
   the hydride name, the locants of the free valences and di-il, tri-il…; benzene-diyl is
   phenylene (etano-1,2-di-il, 2,2-dimetilpropano-1,3-di-il, 2-cloro-1,4-fenileno,
   furano-2,5-di-il, piperazina-1,4-di-il). Where the numbering leaves a choice, the first valence
   takes the lower locant. The locants are cited in ascending order, or in the order `citation`
   gives them, from those of `valences`. With double free valences (`order` 2), di-ilideno (ciclo-hexano-1,4-di-ilideno); `suffix` takes
   the place of that ending. A partially hydrogenated ring is not provided here. {name, substituted, cited},
   or null; `cited` are the groups of atoms whose stereodescriptors the name has, when the view `citesStereo`. */
export function nameHydrideGroup(group, valences, view, namer, citation = null, order = 1, suffix = null) {
  const { atoms } = view;
  if (valences.some(i => (atoms[i].q || 0) !== 0)) return null;
  // P-29.1: the parent hydride bears the free valences, whatever rings it carries (fenilmetileno).
  const description = describeFragment(group, valences, view, namer, {
    asSubstituent: true,
    containing: valences,
    citesStereo: view.citesStereo
  });
  if (!description || description.suffix.kind) return null;
  const hydrogenation = description.parent.hetero;
  if (hydrogenation?.partial || hydrogenation?.hydro?.length || hydrogenation?.added?.length) return null;
  // The free valences are on skeletal atoms of the parent.
  if (valences.some(i => !description.parentLocants.has(i))) return null;
  const located = description.attachmentLocants,
    locants = citation ? citation(located) : located.slice().sort((a, b) => a - b),
    // P-29.3.5: [1,1′-bifenil]-4,4′-di-il, the assembly in brackets.
    hydride = description.parent.assembly
      ? bracketedAssembly(description, renderSubstitutiveName(description))
      : renderSubstitutiveName(description);
  if (!hydride) return null;
  const named = name => ({
    name,
    substituted: description.prefixes.length > 0 || description.stereo.length > 0,
    prefixed: description.prefixes.length > 0,
    cited: [new Set(group)]
  });
  if (suffix)
    return {
      ...named(hydride + '-' + locants.map(citeLocant).join(',') + '-' + suffix),
      cyclic: Boolean(description.parent.cyclic)
    };
  if (order === 2) {
    // Not provided: naftaleno-1,4-di-ilideno, whose hydrogen atoms the parent has as hydro prefixes here.
    if (new Set(valences).size !== 2 || description.parent.fused?.hydro?.length) return null;
    return named(hydride + '-' + locants.map(citeLocant).join(',') + '-diilideno');
  }
  // P-29.6.2.3: methanediyl is methylene, substituted or not (clorometileno).
  if (
    description.parent.length === 1 &&
    !description.parent.cyclic &&
    !description.parent.mononuclear &&
    valences.length === 2
  )
    return named(hydride.slice(0, -'metano'.length) + 'metileno');
  if (description.parent.aromatic && description.parent.length === 6 && valences.length === 2) {
    const prefixes = hydride.slice(0, -'benzeno'.length);
    return named(prefixes + (prefixes ? '-' : '') + locants.map(citeLocant).join(',') + '-fenileno');
  }
  // With one, the vowel is elided: hidrazin-1-il (radicals.js).
  if (valences.length === 1)
    return named(hydride.replace(/[ao]$/, '') + '-' + citeLocant(locants[0]) + '-il');
  const ending = VALENCE_ENDINGS[valences.length];
  // P-14.3.4.2 (a): metoximetanotri-il.
  if (ending && description.parent.length === 1 && !description.parent.cyclic) return named(hydride + ending);
  return ending ? named(hydride + '-' + locants.map(citeLocant).join(',') + '-' + ending) : null;
}
/* The name of a hydride that is a ring assembly, with the assembly in brackets as before a suffix
   (P-28.2.1): [1,1′-bifenil], [2,2′-bipiridina]; null for one with multiple bonds or hydro prefixes. */
function bracketedAssembly({ parent }, name) {
  if (
    parent.assembly.ylidene ||
    parent.doubles.length ||
    parent.triples.length ||
    parent.assembly.hydro.length
  )
    return null;
  const plain = ringAssemblyName(parent.assembly, false),
    bracketed = ringAssemblyName(parent.assembly, true),
    text = plain && plain.base + plain.vowel + plain.closing;
  if (!text || !name?.endsWith(text)) return null;
  const vowel = bracketed.base.endsWith('fenil') ? '' : bracketed.vowel;
  return name.slice(0, -text.length).replace(/-$/, '') + bracketed.base + vowel + bracketed.closing;
}
/* The name of an assembly without the brackets it has before a free valence; the reader gets them as
   round ones. */
function unbracketedAssembly(text) {
  if (!/[\])]$/.test(text)) return text;
  let depth = 0,
    at = text.length;
  do {
    at--;
    if (')]'.includes(text[at])) depth++;
    else if ('(['.includes(text[at])) depth--;
  } while (depth && at > 0);
  const inner = text.slice(at + 1, -1);
  if (depth || !/^[^a-z]*-(?:bi|ter|quater|quinque|sexi)/.test(inner)) return text;
  return (
    text.slice(0, at) +
    (at && !text.slice(0, at).endsWith('-') ? '-' : '') +
    inner +
    (inner.endsWith('fenil') ? 'a' : '')
  );
}
/* The E or Z of the double bonds between a central part and its arms, at the locants of that part:
   [(1E,2E)-hidrazinadi-ilidenobis(metanililideno)]. {stereo, cited}; null if the locants are not known or if the
   descriptors differ, and with them which of two equal ends takes the lower locant. */
function doublesToArms(core, arms, { atoms, citesStereo }) {
  const doubles = citesStereo
    ? arms
        .filter(({ order }) => order === 2)
        .map(({ inner, root }) => ({ inner, root, kind: stereodescriptorsOf(atoms).double(inner, root) }))
        .filter(({ kind }) => kind)
    : [];
  if (!doubles.length) return { stereo: [], cited: [] };
  if (!core.locantOf || core.substituted || doubles.length < arms.length) return null;
  if (new Set(doubles.map(({ kind }) => kind)).size > 1) return null;
  return {
    stereo: doubles
      .map(({ inner, kind }) => ({ loc: core.locantOf(inner), kind }))
      .sort((a, b) => a.loc - b.loc),
    cited: doubles.map(({ inner, root }) => new Set([inner, root]))
  };
}
/* P-15.3.1.2: a composite central group, a central part with identical arms that join it to the
   units: etano-1,2-di-ilbis(oxi), oxibis(metileno), oxidi(4,1-fenileno), 1,4-fenilenobis(metileno).
   Each arm and the central part are simple groups; the arm locants are cited from the central part
   to the unit, the unit side taking the lower locant when there is a choice (oxidi(etano-2,1-di-il)).
   An arm may end in a trivalent group that holds two units: etano-1,2-di-ildinitrilo (P-15.3.2.1),
   oxidimetanotri-il. Of the possible divisions, the one with the
   largest central part: (2-metilpropano-1,3-di-il)bis(oxi). */
function nameCompositeCentral(central, units, view, namer) {
  const ends = units.map(unit => unit.from);
  for (const { core, arms } of divisionsIntoArms(central, ends, view)) {
    if (arms.length < 2) continue;
    const arm = nameRepeatedArm(arms, view, namer);
    if (!arm) continue;
    const coreGroup = describeSimpleCentral(
      core,
      arms.map(({ inner, order }) => ({ from: inner, order })),
      view,
      namer
    );
    if (!coreGroup) continue;
    const junctions = doublesToArms(coreGroup, arms, view);
    if (!junctions) continue;
    const cited = [...coreGroup.cited, ...arm.cited, ...junctions.cited];
    // P-66.1.1.4.3: 4,4′-butanodiamidodibenzoico; not of oxamide (P-66.1.1.4.5.2: oxalilbis(azanodi-il)).
    if (coreGroup.diacyl && coreGroup.diacyl !== 'oxalil' && arm.name === 'azanodiil') {
      const amido = coreGroup.diacyl.replace(/dioil$/, 'diamido').replace(/dicarbonil$/, 'dicarboxamido');
      return { name: coreGroup.name === coreGroup.diacyl ? amido : enclose(amido), cited };
    }
    // P-45.1.2: a substituted central part is enclosed, "(fenilmetileno)bis(sulfanodi-ilmetileno)".
    const coreName = coreGroup.substituted ? coreGroup.name : coreGroup.name.replace(/^\((.*)\)$/, '$1');
    return {
      name: enclose(citeStereodescriptors(junctions.stereo) + coreName + multipliedArmName(arm, arms.length)),
      cited
    };
  }
  return null;
}
/* The ways to divide a group of atoms into a part, the core, and identical arms on it, each with as many of the
   `ends` (the atoms that bear the units, one per unit), those of the largest core first:
   [{core, arms: [{atoms, ends, inner, root, order}]}], `inner` being the atom of the core and `root` that of the arm
   in the bond between them. With one arm, the core is a group between the arm and something else. */
function divisionsIntoArms(group, ends, view) {
  const { adj } = view,
    within = new Set(group),
    candidates = [];
  for (const inner of group)
    for (const edge of adj[inner]) {
      if (!within.has(edge.i) || partsChalcogenChain(inner, edge.i, view)) continue;
      const part = partBeyond(edge.i, inner, within, view),
        own = part ? ends.filter(end => part.has(end)) : [];
      if (!own.length || ends.length % own.length) continue;
      const marks = new Map(own.map(end => [end, 'unit']));
      marks.set(edge.i, (marks.get(edge.i) ?? '') + 'core' + edge.o);
      candidates.push({
        atoms: part,
        ends: own,
        inner,
        root: edge.i,
        order: edge.o,
        key: sideKey(part, marks, view)
      });
    }
  candidates.sort((a, b) => a.atoms.size - b.atoms.size);
  const divisions = [];
  for (const first of candidates.filter(({ atoms: part }) => part.has(ends[0]))) {
    const arms = [first],
      isFree = part => arms.every(arm => ![...arm.atoms].some(atom => part.has(atom)));
    for (const end of ends) {
      if (arms.some(arm => arm.atoms.has(end))) continue;
      const next = candidates.find(
        ({ atoms: part, key }) => key === first.key && part.has(end) && isFree(part)
      );
      if (!next) break;
      arms.push(next);
    }
    const core = group.filter(atom => arms.every(arm => !arm.atoms.has(atom)));
    if (core.length && arms.length * first.ends.length === ends.length) divisions.push({ core, arms });
  }
  return divisions;
}
/* The name that identical arms share, or null. */
function nameRepeatedArm(arms, view, namer) {
  const names = arms.map(({ atoms, ends, root }) => nameArm([...atoms], ends, root, view, namer));
  if (names.some(arm => !arm || arm.name !== names[0].name)) return null;
  return { ...names[0], cited: names.flatMap(({ cited }) => cited) };
}
/* An arm of several groups is a compound group, multiplied by bis, tris… (P-16.9.2). */
const multipliedArmName = (arm, count) =>
  multipliedGroupName(arm.name, count, arm.substituted || arm.composite);
/* The atoms of `within` reached from `root` without crossing the bond to `from`; null when that
   bond is in a ring of `within`. */
function partBeyond(root, from, within, view) {
  const part = new Set([root]),
    todo = [root];
  for (let p = 0; p < todo.length; p++)
    for (const edge of view.adj[todo[p]]) {
      if (!within.has(edge.i) || part.has(edge.i)) continue;
      if (edge.i === from) {
        if (todo[p] !== root) return null;
        continue;
      }
      part.add(edge.i);
      todo.push(edge.i);
    }
  return part;
}
/* An arm of a composite central group, joined to the central part at `root` and to the units at
   `ends`: a simple group, or a sequence of simple groups cited from the central part to the unit
   (P-15.3.1.2: oxybis(4,1-phenyleneoxy); P-65.6.3.3.4.2: oxyethane-2,1-diyl), the group next to
   the central part as large as possible; that group may bear arms of its own (nitrilobis(metileno)).
   {name, substituted, composite, cited}, or null. */
function nameArm(arm, ends, root, view, namer) {
  const simple = nameSimpleArm(arm, ends, root, view, namer);
  if (simple) return { ...simple, composite: false };
  for (const { core, arms } of divisionsIntoArms(arm, ends, view)) {
    if (!core.includes(root)) continue;
    const first = nameSimpleArm(
        core,
        arms.map(part => part.inner),
        root,
        view,
        namer
      ),
      rest = first && nameRepeatedArm(arms, view, namer);
    if (!rest) continue;
    const joint = [arms[0].inner, arms[0].root],
      kind = view.citesStereo && arms.length === 1 ? stereodescriptorsOf(view.atoms).double(...joint) : null,
      // P-15.3.1.2.2.4: a substituted group of the sequence is enclosed, oxibis[(1-cloroetano-2,1-di-il)oxi]; so is
      // one with stereodescriptors, unless they begin the sequence: bis[(1E)-eteno-2,1-di-il-4,1-fenileno] (P-93.6).
      near = first.prefixed || (kind && first.substituted) ? enclose(first.name) : first.name,
      isEnclosed = rest.composite ? rest.leadsWithStereo : rest.substituted,
      following =
        arms.length > 1 ? multipliedArmName(rest, arms.length) : isEnclosed ? enclose(rest.name) : rest.name;
    // Of one double bond between parts only.
    if (kind && rest.joined) continue;
    return {
      // The descriptor of the double bond between two parts is cited before them: (E)-azanililidenometanililideno.
      // P-16.1.4: a hyphen separates a locant from the letters before it (carboniloxi-2,1-fenilenooxi).
      name:
        citeStereodescriptors(kind ? [{ loc: null, kind }] : []) +
        near +
        (/^\d/.test(following) ? '-' : '') +
        following,
      substituted: first.substituted || rest.substituted || Boolean(kind),
      composite: true,
      leadsWithStereo: Boolean(kind) || (first.substituted && !first.prefixed),
      joined: Boolean(kind) || rest.joined,
      cited: [...first.cited, ...rest.cited, ...(kind ? [new Set(joint)] : [])]
    };
  }
  return null;
}
/* An arm made of one group: of MULTIPLYING_GROUPS, one of them with a substituent, or a parent hydride, numbered from
   the unit side (ends), its locants cited from the central part (root): piridazina-4,3,5-tri-il. */
function nameSimpleArm(arm, ends, root, view, namer) {
  const valences = [...ends, root].map(from => ({ from })),
    group = describeMultiplyingGroup(arm, valences, view);
  if (group) return group;
  // The groups below have single free valences only: a chain with a double one in an arm is not provided.
  const within = new Set(arm);
  if (arm.some(i => view.adj[i].some(edge => edge.o > 1 && !within.has(edge.i)))) return null;
  const center = nameSubstitutedCenter(arm, valences, view, namer);
  if (center)
    return { name: center, substituted: true, prefixed: true, cited: substitutedCenterParts(arm, root) };
  return nameHydrideGroup(arm, [...ends, root], view, namer, locants => [
    locants.at(-1),
    ...locants.slice(0, -1).sort((a, b) => a - b)
  ]);
}
/* P-16.3.4, P-16.3.6: di, tri… before a simple group, enclosed when it has locants (di(4,1-fenileno));
   bis, tris… before a substituted group or a mononuclear one that also forms chains (bis(oxi),
   bis(metileno)). */
const CHAIN_FORMING_GROUPS = new Set([
  'oxi',
  'sulfanodiil',
  'selanodiil',
  'telanodiil',
  'azanodiil',
  'azanililideno',
  'metanililideno',
  'metileno',
  'sulfinil',
  'sulfonil'
]);
// Also bis(arsanotri-il), since diarsano is a hydride of its own, bis(butanodioil) and bis(dissulfanodi-il).
const CHAIN_LIKE_GROUP =
  /^(?:di|tri|tetra|penta|hexa|hepta|octa|nona|deca)[a-z]+diil$|^(?:fosfan|arsan|estiban|bismutan|boran|silan|german|estanan|plumban)o(?:di|tri)il$|dioil$/;
function multipliedGroupName(name, count, substituted) {
  if (substituted || CHAIN_FORMING_GROUPS.has(name) || CHAIN_LIKE_GROUP.test(name))
    return IUPAC_COMPLEX_MULTIPLIERS[count] + enclose(name);
  return IUPAC_MULTIPLIERS[count] + (/[\d()[\]{}]/.test(name) ? enclose(name) : name);
}
/* P-62.2.5.1, P-66.1.1.4.4, P-67.1.4.1.1.5: an atom that joins two units and bears another group:
   metilazanodiil, acetilazanodiil, hidroxiazanodiil, (carboximetil)azanodiil, metoxifosforil,
   fenilfosfanodiil. {element, oxo}: */
const SUBSTITUTED_CENTERS = Object.freeze({
  azanodiil: { el: 'N', oxo: 0 },
  fosfanodiil: { el: 'P', oxo: 0 },
  arsanodiil: { el: 'As', oxo: 0 },
  boranodiil: { el: 'B', oxo: 0 },
  fosforil: { el: 'P', oxo: 1 },
  arsoril: { el: 'As', oxo: 1 }
});
/* Null for any other group. */
function nameSubstitutedCenter(central, units, view, namer) {
  const { atoms, adj } = view,
    center = units[0].from;
  if (units.length !== 2 || units[1].from !== center || atoms[center].q) return null;
  const inside = new Set(central),
    heavy = heavyEdges(center, adj, atoms),
    isOxo = edge => edge.o === 2 && atoms[edge.i].el === 'O',
    oxo = heavy.filter(isOxo),
    own = heavy.filter(edge => inside.has(edge.i) && !isOxo(edge)),
    ending = Object.keys(SUBSTITUTED_CENTERS).find(
      key => SUBSTITUTED_CENTERS[key].el === atoms[center].el && SUBSTITUTED_CENTERS[key].oxo === oxo.length
    );
  if (!ending || heavy.length !== 3 + oxo.length || own.length !== 1 || own[0].o !== 1) return null;
  const outside = new Set(heavy.filter(edge => edge !== own[0]).map(edge => edge.i)),
    prefix =
      atoms[center].el === 'N'
        ? describeNitrogenSubstituent(center, own[0].i, adj, atoms, namer, outside)
        : describeGroup(own[0].i, center, new Set([center, ...outside]), adj, atoms, namer);
  return prefix && citeInComposite(prefix) + ending;
}
/* The atoms of such a group whose stereodescriptors its name has, those of its prefix. */
const substitutedCenterParts = (group, center) => [new Set(group.filter(atom => atom !== center))];
/* P-65.1.7.2.1, P-65.1.7.3.1, P-65.1.7.4.1: the two acyl groups of a diacid as one group, each with a unit:
   butanodioil, but-2-enodioil, benzeno-1,4-dicarbonil. {name, substituted, cited}, or null. */
function nameDiacyl(central, units, view, namer) {
  const { atoms, adj } = view,
    ends = units.map(unit => unit.from);
  if (ends.length !== 2 || ends[0] === ends[1] || units.some(unit => (unit.order ?? 1) !== 1)) return null;
  const inside = new Set(central),
    bondsOf = ends.map(end => (atoms[end].el === 'C' ? heavyEdges(end, adj, atoms) : [])),
    oxygens = bondsOf.map(edges => edges.find(edge => edge.o === 2 && atoms[edge.i].el === 'O')?.i),
    inner = bondsOf.map(
      (edges, k) => edges.find(edge => edge.o === 1 && inside.has(edge.i) && edge.i !== oxygens[k])?.i
    );
  if (bondsOf.some(edges => edges.length !== 3) || [...oxygens, ...inner].includes(undefined)) return null;
  if (inner[0] === ends[1]) return null;
  const description = describeFragment(central, ends, view, namer, {
    asSubstituent: true,
    containing: ends,
    citesStereo: view.citesStereo
  });
  if (description && !description.suffix.kind && !description.parent.cyclic) {
    const { parent, parentLocants, prefixes } = description,
      { length } = parent,
      own = prefixes.filter(({ loc, prefix }) => !(prefix.text === 'oxo' && [1, length].includes(loc)));
    if (prefixes.length - own.length !== 2) return null;
    if (ends.some(end => ![1, length].includes(parentLocants.get(end)))) return null;
    const hydride = renderSubstitutiveName({ ...description, prefixes: own });
    return hydride && { name: hydride + 'dioil', substituted: own.length > 0, cited: [new Set(central)] };
  }
  const acyl = new Set([...ends, ...oxygens]),
    ring = nameHydrideGroup(
      central.filter(i => !acyl.has(i)),
      inner,
      view,
      namer,
      null,
      1,
      'dicarbonil'
    );
  return ring?.cyclic ? ring : null;
}
/* {name, substituted, cited}, or null. */
function describeSimpleCentral(central, units, view, namer) {
  const simple = describeMultiplyingGroup(central, units, view);
  if (simple) return { ...simple, name: /\d/.test(simple.name) ? enclose(simple.name) : simple.name };
  const order = units[0].order ?? 1;
  if (units.some(unit => (unit.order ?? 1) !== order) || order > 2) return null;
  const diacyl = nameDiacyl(central, units, view, namer);
  if (diacyl)
    return {
      ...diacyl,
      name: /[\d()[\]{}]/.test(diacyl.name) || diacyl.substituted ? enclose(diacyl.name) : diacyl.name,
      diacyl: diacyl.name
    };
  const center = order === 1 && nameSubstitutedCenter(central, units, view, namer);
  if (center)
    return {
      name: enclose(center),
      substituted: true,
      cited: substitutedCenterParts(central, units[0].from)
    };
  const group = nameHydrideGroup(
    central,
    units.map(unit => unit.from),
    view,
    namer,
    null,
    order
  );
  return group && { ...group, name: enclose(group.name) };
}
const describeCentralGroup = (central, units, view, namer) =>
  describeSimpleCentral(central, units, view, namer) ?? nameCompositeCentral(central, units, view, namer);
export const nameCentralGroup = (central, units, view, namer) =>
  describeCentralGroup(central, units, view, namer)?.name ?? null;
/* P-68.4.1, P-68.4.2.1: whether the bond between two atoms is one of a chain that has a name of its own, which a
   composite group does not part: of identical chalcogen atoms, or of all those bonded to each other when they
   alternate (ditioxano). */
function partsChalcogenChain(a, b, { adj, atoms }) {
  const isLink = atom => CHALCOGENS.includes(atoms[atom].el);
  if (!isLink(a) || !isLink(b)) return false;
  if ([a, b].some(i => isOxidizedChalcogen({ i, o: 1 }, adj, atoms))) return false;
  if (atoms[a].el === atoms[b].el) return true;
  return isHydrideRun(chalcogenRun(a, adj, atoms), atoms);
}
/* A polyvalent group (P-29.6, P-71.2): the atoms `group` with one free valence at each atom of
   `valences`, named as a central group (metileno, 1,4-fenileno, etano-1,2-di-il), without
   enclosing marks: {name, composite}, composite when it only has a composite name
   (oxidi(etano-2,1-di-il)); null if it has no name here. */
export function namePolyvalentGroup(group, valences, view, namer) {
  const units = valences.map(from => ({ from })),
    unenclosed = name => name.replace(/^[([{](.*)[)\]}]$/, '$1');
  const simple = describeSimpleCentral(group, units, view, namer);
  if (simple) return { name: unenclosed(simple.name), composite: false };
  const composite = nameCompositeCentral(group, units, view, namer);
  return composite && { name: unenclosed(composite.name), composite: true };
}

/* ---------------------------------------------------------------- naming */

/* The name of one unit: its substitutive name with the free valence on its parent, or null. */
/* P-93.5, P-15.3: the CIP stereodescriptors of a multiplicative name, computed in the whole
   molecule: those of the units' parent hydrides, with the units' primed locants, cited before
   the name ((2S,2′S)-4,4′-oxydi(butan-2-ol)): [{loc, primes, kind}]. A stereogenic unit in a prefix of a
   unit is cited in the unit's name (1,1′-oxybis{4-[(2S)-butan-2-yl]benzene}), which is the same
   for every unit, and one of the central group in the name of its part that holds it, `cited`
   (1,1′-[(1E)-ethene-1,2-diyl]dibenzene). Null when a stereogenic unit lies elsewhere, as in the double bond between
   two parts. */
function unitStereodescriptors(view, named, cited, units) {
  const { atoms, cipGraph } = view,
    descriptors = [];
  const tetra = atoms.flatMap((atom, i) => (atom.stereo ? [i] : [])),
    doubles = cipGraph ? cipGraph.bonds.filter(bond => bond.o === 2) : [];
  if (!tetra.length && !view.edges.some(edge => edge.dir)) return descriptors;
  if (!cipGraph) return null;
  const context = cipGraphContext(cipGraph);
  const citedInGroup = members =>
    cited.some(part => members.every(atom => part.has(atom))) ||
    units.some(
      (unit, k) =>
        members.every(atom => unit.side.has(atom)) &&
        !members.every(atom => named[k].description.parentLocants.has(atom))
    );
  const unitOf = test =>
      named.findIndex(({ description }) => test(atom => description.parentLocants.has(atom))),
    citeAt = (members, primes, kind) => {
      const { parentLocants } = named[primes].description,
        locants = members.filter(atom => parentLocants.has(atom)).map(atom => parentLocants.get(atom));
      descriptors.push({ loc: Math.min(...locants), primes, kind });
      return true;
    };
  // Whether the descriptor has a place in the name.
  const cite = (members, kind) => {
    // P-93.4.2.1.3: a double bond that leaves the parent of a unit has the locant of its atom there:
    // (1E,1′E)-N,N′-(etano-1,2-di-il)bis(1-fenilmetanimina).
    const leaving = members.length > 1 ? unitOf(has => members.filter(has).length === 1) : -1;
    if (leaving >= 0 && members.every(atom => units[leaving].side.has(atom)))
      return citeAt(members, leaving, kind);
    if (citedInGroup(members)) return true;
    const primes = unitOf(has => members.every(has));
    return primes >= 0 && citeAt(members, primes, kind);
  };
  for (const atom of tetra) {
    const kind = cipTetraDescriptor(context, atom);
    if (!kind && !citedInGroup([atom]) && !hasEquivalentTetrahedralLigands(cipGraph, atom)) return null;
    if (kind && !cite([atom], kind)) return null;
  }
  for (const bond of doubles) {
    const kind = cipDoubleDescriptor(context, bond);
    if (kind && !cite([bond.a, bond.b], kind)) return null;
  }
  // P-45.6.2: units of different configurations are named by substitutive nomenclature.
  const configurationOf = k =>
    descriptors
      .filter(({ primes }) => primes === k)
      .map(({ loc, kind }) => loc + kind)
      .sort()
      .join();
  if (named.some((_, k) => configurationOf(k) !== configurationOf(0))) return null;
  return descriptors.sort((a, b) => a.loc - b.loc || a.primes - b.primes);
}
const FIRST_LOCANTS = new RegExp(`^${LOCANT_PATTERN}(?:,${LOCANT_PATTERN})*-`);
/* The name of a unit whose prefixes have no locants because they fill it (P-14.3.4.5), with the locants they
   have when its free valence is at `locant`: pentafluorobenzeno → 2,3,4,5,6-pentafluorobenzeno; null for any
   other name. */
function locatedUnitName(text, locant, parseName) {
  const count = Object.keys(IUPAC_MULTIPLIERS)
    .filter(number => text.startsWith(IUPAC_MULTIPLIERS[number]) && number > 1)
    .sort((a, b) => IUPAC_MULTIPLIERS[b].length - IUPAC_MULTIPLIERS[a].length)[0];
  if (!count) return null;
  const rest = text.slice(IUPAC_MULTIPLIERS[count].length);
  for (let cut = 1; cut < rest.length; cut++) {
    if (!readPrefixTree(unenclose(rest.slice(0, cut)), parseName)) continue;
    const parent = parseName(rest.slice(cut));
    if (!parent) continue;
    const places = [];
    for (let loc = 1, at; (at = parentAtomAt(parent, loc)) >= 0; loc++) {
      const { el, q = 0 } = parent.atoms[at],
        bonds = parent.bonds.reduce((sum, { a, b, o }) => sum + (a === at || b === at ? o : 0), 0);
      places.push(...Array(Math.max(0, implicitH(el, q, bonds) - (loc === locant ? 1 : 0))).fill(loc));
    }
    if (places.length === +count) return places.join(',') + '-' + text;
  }
  return null;
}
function describeUnit(unit, view, namer, ketone) {
  const description = describeFragment([...unit.side], [unit.root], view, namer, { ketone });
  if (!description) return null;
  // Not read: di(butano-1,3-diona).
  if (ketone && description.suffix.locants?.length > 1 && isCarbonyl(unit.root, view)) return null;
  const located = renderSubstitutiveName(description),
    name =
      located && description.prefixes.length > 1 && unitIsFilled(description, samePrefix)
        ? located.replace(FIRST_LOCANTS, '')
        : located;
  // Units named by functional class (esters) are not provided.
  if (!name || /\s/.test(name.replace(/^ácido /, ''))) return null;
  return { description, name, locant: description.attachmentLocants[0] };
}
/* The class of a principal characteristic group (P-41), whatever suffix expresses it: a ring
   carboxylic acid (-carboxylic acid) and a chain acid (-oic acid) are both acids. */
function suffixClass(kind) {
  return kind ? (suffixForm(kind)?.class ?? kind) : null;
}
function primed(locant, k) {
  return locant + '′'.repeat(k);
}
/* P-15.3.2.3: the units are cited with di, tri… or, when substituted, with bis, tris… and
   enclosed; a unit name with locants is enclosed too (di(ethan-1-ol)). */
function citeUnits(unitName, count, substituted) {
  // P-16.3.6: "ditioureia" would have two sulfur atoms in one unit.
  if (substituted || /^(?:tio|seleno|teluro)/.test(unitName) || takesComplexMultiplier(unitName))
    return IUPAC_COMPLEX_MULTIPLIERS[count] + enclose(unitName);
  return IUPAC_MULTIPLIERS[count] + (/\d/.test(unitName) ? enclose(unitName) : unitName);
}
/* P-62.2.5.2: how many primes the N locant of one unit has more than that of the unit before. The letters
   run through all the units, so a unit with N and N′ is followed by one with N′′ and N′′′
   (N′,N′′′-metilenodiaceto-hidrazida); with a superscript, the digits are primed (N¹,N¹′-). */
function nitrogensPerUnit(locant, kind) {
  const nitrogen = typeof locant === 'string' ? readNitrogenLocant(locant) : null;
  if (!nitrogen || nitrogen.at) return 1;
  return Math.max(1, (suffixForm(kind)?.structure ?? []).filter(([element]) => element === 'N').length);
}
const isOxideOfMetal = (atom, { adj, atoms }) =>
  CHALCOGENS.includes(atoms[atom].el) && adj[atom].some(edge => EL[atoms[edge.i].el]?.metal);
const isCarbonyl = (atom, { adj, atoms }) =>
  atoms[atom].el === 'C' && adj[atom].some(edge => edge.o === 2 && CHALCOGENS.includes(atoms[edge.i].el));
/* The name that one partition gives, {name, locant}, `locant` being that of the free valence on the units; or null. */
function nameOfPartition({ units, central }, view, analysis, parents, namer) {
  const { kind } = analysis.principal;
  const parentAtoms = parents.find(path => units.some(unit => path.every(atom => unit.side.has(atom))));
  if (!parentAtoms) return null;
  const named = units.map(unit => describeUnit(unit, view, namer, suffixClass(kind) === 'ketone'));
  if (named.some(unit => !unit)) return null;
  const [first] = named;
  // P-44.1.1: each unit holds as many principal groups as the parent hydride would. An amine
  // nitrogen of the central group bonded to a unit is one of the unit's principal groups
  // (N1-(2-aminoethyl)ethane-1,2-diamine, not 2,2′-azanediyldi(ethan-1-amine); P-62.2.4.1.3).
  const amineGroups = analysis.principal.amineGroups ?? [];
  if (
    amineGroups.filter(group => group.roots.some(root => parentAtoms.includes(root))).length >
    first.description.suffix.locants.length
  )
    return null;
  if (named.some(unit => unit.name !== first.name || unit.locant !== first.locant)) return null;
  // P-15.3.4.2: acyclic hydrocarbons are not multiplied; the units carry the principal group.
  // Parents of one heteroatom or of a chain of them are (propano-1,2-di-ilbis(trimetilsilano),
  // 1,1′-metilenobis(dissilano), P-15.3.2.1).
  if (suffixClass(first.description.suffix.kind) !== suffixClass(kind)) return null;
  const { cyclic, mononuclear, heteroChain } = first.description.parent;
  if (!kind && !cyclic && !mononuclear && !heteroChain) return null;
  // A carboxylate of a metal is no ketone.
  if (isCarbonyl(units[0].root, view) && units.some(({ from }) => isOxideOfMetal(from, view))) return null;
  // P-68.3.1.3.6: bis(diazenil)metanona, a ketone.
  if (heteroChain && units.every(({ from }) => from === units[0].from && isCarbonyl(from, view))) return null;
  const centralGroup = describeCentralGroup(central, units, { ...view, citesStereo: true }, namer),
    stereo = centralGroup && unitStereodescriptors(view, named, centralGroup.cited, units);
  if (!stereo) return null;
  const acid = first.name.startsWith('ácido '),
    unitName = acid ? first.name.slice('ácido '.length) : first.name,
    { parent, suffix } = first.description,
    // P-14.3.4.1: a mononuclear unit takes no locant, unless its suffix has a substitutable
    // nitrogen to tell the carbon from (oxydimethanol, 1,1′-oxydimethanamine).
    omitLocants =
      parent.length === 1 && !parent.cyclic && !IUPAC_N_SUBSTITUTABLE_SUFFIX_KINDS.includes(suffix.kind),
    // P-15.3.2.2: a free valence on a suffix nitrogen has an N locant (N,N′-, N1,N1′-).
    step = nitrogensPerUnit(first.locant, suffix.kind),
    locants = omitLocants
      ? ''
      : units.map((_, k) => citeLocant(first.locant) + '′'.repeat(k * step)).join(',') + '-';
  const name =
    (acid ? 'ácido ' : '') +
    citeStereodescriptors(stereo.map(({ loc, primes, kind }) => ({ loc: primed(loc, primes), kind }))) +
    locants +
    centralGroup.name +
    citeUnits(
      unitName,
      units.length,
      first.description.prefixes.length > 0 ||
        first.description.suffix.nitrogenPrefixes.length > 0 ||
        // P-16.9.4: "dissilano" and "ácido difosfônico" name other compounds (Si2H6 and the
        // P-O-P acid); a mononuclear unit is enclosed: bis(silano), bis(fosfônico).
        Boolean(parent.mononuclear) ||
        // P-16.3.6: 1,1′-metilenobis(dissilano).
        Boolean(heteroChain && /^(?:di|tri|tetra)/.test(unitName))
    );
  return { name, locant: first.locant };
}
/* P-51.3.2.1, P-45.2: the partitions in order of preference, those of the most units first and then those of the units
   nearest to the centre (P-51.3.2.2), in lists of the ones that only their names tell apart. */
function rankedPartitions(view) {
  const ranks = new Map();
  for (const partition of multiplicativePartitions(view)) {
    const rank = partition.units.length + '/' + partition.central.length;
    if (!ranks.has(rank)) ranks.set(rank, []);
    ranks.get(rank).push(partition);
  }
  return [...ranks.values()];
}
export function nameMultiplicative(view, namer) {
  const ranks = rankedPartitions(view);
  if (!ranks.length) return null;
  const analysis = analyzeCharacteristicGroups(view);
  if (!analysis) return null;
  // P-15.3.0, P-44: the identical units are the parent hydride itself, the one substitutive nomenclature would choose
  // (4-oxoheptanedioic acid, not 3,3′-carbonyldipropanoic acid). Others of them may be in the central group
  // (P-51.3.2.2: 3,3′-[bis(4-carboxyphenyl)methylene]dibenzoic acid).
  const parents = substitutiveParentAtoms(view, analysis, namer);
  if (!parents) return null;
  for (const partitions of ranks) {
    const names = partitions.flatMap(
      partition => nameOfPartition(partition, view, analysis, parents, namer) ?? []
    );
    // P-45.2.2, P-45.5: the lowest locants, and then the alphanumerical order.
    names.sort(
      (a, b) => comparePrefixLocants(a.locant, b.locant) || compareNamesAlphanumerically(a.name, b.name)
    );
    if (names.length) return names[0].name;
  }
  return null;
}

/* ---------------------------------------------------------------- reading */

const MULTIPLIER_WORDS = Object.freeze(
  [2, 3, 4].flatMap(count => [
    { count, word: IUPAC_COMPLEX_MULTIPLIERS[count], enclosed: true },
    { count, word: IUPAC_MULTIPLIERS[count], enclosed: false }
  ])
);
/* The text inside the enclosing marks that open `text`, and what follows them. */
const DESCRIPTOR_AT_START = new RegExp('^(?:' + IUPAC_NUMERICAL_DESCRIPTOR.source + ')');
function readEnclosed(text) {
  // Brackets of a descriptor ([1,2,4]triazolo…) belong to a parent name, not to an enclosure.
  if (!/^[([{]/.test(text) || DESCRIPTOR_AT_START.test(text)) return null;
  let depth = 0;
  for (let i = 0; i < text.length; i++) {
    if ('([{'.includes(text[i])) depth++;
    else if (')]}'.includes(text[i]) && --depth === 0)
      return { inner: text.slice(1, i), rest: text.slice(i + 1) };
  }
  return null;
}
/* The structure of a central group's name, its free valences (graph atom per valence) and `atomAt`, the atom at a locant
   of the group, or −1. */
function buildCentralGroup(text, parseName) {
  const described = readStereodescriptorList(text),
    group = buildUnmarkedGroup(described ? described.rest : text, parseName);
  if (!described || !group) return group;
  // A compound locant (11(18)Z) is not provided.
  if (described.stereo.some(({ loc, to }) => loc === null || to !== undefined)) return null;
  const stereo = described.stereo.map(descriptor =>
    locatedDescriptor(group.graph, group.atomAt, 0, descriptor)
  );
  return { ...group, stereo: [...(group.stereo ?? []), ...stereo], described: described.stereo };
}
/* A stereodescriptor {loc, kind} as applyIUPACStereo takes it: `atomAt` gives the atom at a locant of a part, `graph`,
   whose atoms begin at `base`. E or Z is that of the double bond to the next locant or, without one, of that leaving the
   parent there (P-93.4.2.1.3). */
function locatedDescriptor(graph, atomAt, base, { loc, kind }) {
  const atom = atomAt(loc);
  if (!(atom >= 0))
    throw new NomenclatureError('Locante estereoquímico fora do hidreto parental: ' + citeLocant(loc) + '.');
  if (['R', 'S', 'r', 's'].includes(kind)) return { kind, center: base + atom };
  const next = atomAt(loc + 1),
    isInParent = graph.bonds.some(
      ({ a, b, o }) => o === 2 && ((a === atom && b === next) || (a === next && b === atom))
    );
  return isInParent ? { kind, bond: [base + atom, base + next] } : { kind, doubleFrom: base + atom };
}
/* The descriptors of a part whose atoms begin at `offset` in the whole. */
const shiftedStereo = (part, offset) =>
  (part.stereo ?? []).map(({ kind, center, bond, doubleFrom }) => ({
    kind,
    ...(bond && { bond: bond.map(atom => atom + offset) }),
    ...(center !== undefined && { center: center + offset }),
    ...(doubleFrom !== undefined && { doubleFrom: doubleFrom + offset })
  }));
/* The same for a text without descriptors of its own before it. */
function buildUnmarkedGroup(text, parseName) {
  const group = MULTIPLYING_GROUPS.find(entry => entry.name === text);
  if (group) {
    const g = { atoms: [], bonds: [] },
      skeleton = group.atoms.map(([el, oxo]) => {
        const atom = addNameAtom(g, el);
        for (let k = 0; k < oxo; k++) addNameBond(g, atom, addNameAtom(g, 'O'), 2);
        return atom;
      });
    for (const [a, b, o] of group.bonds) addNameBond(g, skeleton[a], skeleton[b], o);
    return {
      graph: g,
      atomAt: loc => skeleton[loc - 1] ?? -1,
      valences: group.valences.map(k => skeleton[k]),
      ylidene: Boolean(group.ylidene),
      ...(group.order && { order: group.order })
    };
  }
  const enclosed = readEnclosed(text);
  if (enclosed && !enclosed.rest) return buildCentralGroup(enclosed.inner, parseName);
  const diacyl = readDiacyl(text, parseName);
  if (diacyl) return diacyl;
  const composite = readCompositeCentral(text, parseName);
  if (composite !== undefined) return composite;
  // P-62.2.5.1, P-66.1.1.4.4: a substituted azanediyl (acetilazanodiil), phosphoryl…
  const ending = Object.keys(SUBSTITUTED_CENTERS).find(key => text.endsWith(key));
  if (ending) {
    const prefix = readPrefixTree(unenclose(text.slice(0, -ending.length)), parseName);
    if (prefix) {
      const { el, oxo } = SUBSTITUTED_CENTERS[ending],
        graph = { atoms: [], bonds: [] },
        center = addNameAtom(graph, el);
      if (oxo) addNameBond(graph, center, addNameAtom(graph, 'O'), 2);
      const own = graph.atoms.map((_, i) => i);
      addPrefix(graph, center, prefix, parseName);
      composedOf(graph, [
        { text: text.slice(0, -ending.length), atoms: graph.atoms.map((_, i) => i).slice(own.length) },
        { text: ending, atoms: own }
      ]);
      return {
        graph,
        atomAt: loc => (loc === 1 ? center : -1),
        valences: [center, center],
        stereo: takePrefixStereodescriptors(graph)
      };
    }
  }
  // P-29.6.2.3: a substituted methylene (clorometileno).
  if (text.endsWith('metileno') && text !== 'metileno') {
    const graph = parseName(text.slice(0, -'metileno'.length) + 'metano');
    return graph
      ? { graph: readAs(graph, text), atomAt: loc => parentAtomAt(graph, loc), valences: [0, 0] }
      : null;
  }
  // P-14.3.4.2 (a): the free valences of a parent of one atom take no locants (metoximetanotriil).
  const [, oneAtom, times] = /^(.+an[oa])(di|tri|tetra)il$/.exec(text) ?? [],
    // A group with two free valences is an arm of a composite group, not a prefix (oxidimetanotriil).
    substituted = oneAtom && !/(?:di|tri|tetra)-?il[)\]}]/.test(oneAtom) ? parseName(oneAtom) : null;
  // A hydride of one atom without substituents has no locants (silano).
  const center = substituted?.atoms.length === 1 ? 0 : substituted ? parentAtomAt(substituted, 1) : -1;
  if (center >= 0 && parentAtomAt(substituted, 2) < 0)
    return {
      graph: readAs(substituted, text),
      atomAt: loc => (loc === 1 ? center : -1),
      valences: Array({ di: 2, tri: 3, tetra: 4 }[times]).fill(center)
    };
  const phenylene = /^(.*?)-?(\d+),(\d+)-fenileno$/.exec(text);
  const hydride = phenylene
    ? { name: phenylene[1] + 'benzeno', locants: [+phenylene[2], +phenylene[3]] }
    : (() => {
        const match = VALENCE_GROUP.exec(text);
        if (!match) return null;
        const locants = match[2].split(',').map(readLocant),
          count = { di: 2, tri: 3, tetra: 4, penta: 5, hexa: 6 }[match[3]];
        return locants.length === count ? { name: match[1], locants, order: match[4] ? 2 : 1 } : null;
      })();
  if (!hydride) return null;
  const name = unbracketedAssembly(hydride.name),
    assemblyCount = name === hydride.name ? 0 : /-ter|-qua|-qui|-sex/.test(name) ? 3 : 2,
    graph = parseName(name),
    atomAt = loc => parentAtomAt(graph, assemblyCount ? assemblyReadLocant(assemblyCount, loc) : loc),
    valences = graph && hydride.locants.map(atomAt);
  if (!valences || valences.includes(-1)) return null;
  return {
    graph: readAs(graph, text),
    atomAt,
    valences,
    locants: hydride.locants,
    ...(hydride.order === 2 && { order: 2 })
  };
}
/* The group of nameDiacyl, or that of a diamide with a free valence on each nitrogen atom (butanodiamido,
   benzeno-1,4-dicarboxamido); null for any other text. */
function readDiacyl(text, parseName) {
  const [, chain, ending] = /^(.+[ao])di(oil|amido)$/.exec(text) ?? [],
    [, ring, first, second, group] =
      (!chain &&
        new RegExp(`^(.+)-(${LOCANT_PATTERN}),(${LOCANT_PATTERN})-di(carbonil|carboxamido)$`).exec(text)) ||
      [];
  if (!chain && !ring) return null;
  const graph = parseName(chain ?? ring);
  if (!graph) return null;
  let ends;
  if (chain) {
    let length = 1;
    while (parentAtomAt(graph, length + 1) >= 0) length++;
    // The parent is a chain of carbon atoms.
    if (length < 3 || !/(?:an|en|in)o$/.test(chain) || /ciclo[a-z]*$/.test(chain)) return null;
    ends = [parentAtomAt(graph, 1), parentAtomAt(graph, length)];
    if (ends.some(end => graph.atoms[end].el !== 'C')) return null;
  } else {
    const places = [first, second].map(loc => parentAtomAt(graph, readLocant(loc)));
    if (places.includes(-1)) return null;
    ends = places.map(place => {
      const carbon = addNameAtom(graph, 'C');
      addNameBond(graph, place, carbon);
      return carbon;
    });
  }
  for (const end of ends) addNameBond(graph, end, addNameAtom(graph, 'O'), 2);
  const amide = (ending ?? group).endsWith('amido'),
    valences = !amide
      ? ends
      : ends.map(end => {
          const nitrogen = addNameAtom(graph, 'N');
          addNameBond(graph, end, nitrogen);
          return nitrogen;
        });
  return { graph: readAs(graph, text), atomAt: loc => parentAtomAt(graph, loc), valences };
}
/* The same for a group whose free valences are all single bonds, that of an ester or an ion. */
export function readPolyvalentGroup(text, parseName) {
  const group = buildCentralGroup(text, parseName);
  return group && !group.ylidene && !group.stereo?.length && (group.order ?? 1) === 1 ? group : null;
}
// "<hydride>-<locants>-di-il" (naftaleno-2,6-di-il, naftaleno-1,4a-di-il), or "-di-ilideno".
const VALENCE_GROUP = new RegExp(
  `^(.+)-(${LOCANT_PATTERN}(?:,${LOCANT_PATTERN})*)-(di|tri|tetra|penta|hexa)il(ideno)?$`
);
/* P-15.3.1.2: a composite central group, "<central part><bis|di…>(<arm>)": the central part with
   one arm on each free valence, joined through the arm's first locant; the arms' other locants are
   the free valences. Undefined when the text does not have this form. */
function readCompositeCentral(text, parseName) {
  for (const { count, word } of MULTIPLIER_WORDS) {
    for (let at = text.indexOf(word, 1); at > 0; at = text.indexOf(word, at + 1)) {
      const rest = text.slice(at + word.length),
        enclosed = readEnclosed(rest);
      const armText = enclosed
        ? enclosed.rest
          ? null
          : enclosed.inner
        : MULTIPLYING_GROUPS.some(group => group.name === rest)
          ? rest
          : null;
      if (!armText) continue;
      const core = buildCentralGroup(text.slice(0, at), parseName),
        arm =
          core &&
          !core.ylidene &&
          core.valences.length === count &&
          // P-15.3.1.2: metanodi-ilidenobis(azanililidenometanililideno).
          buildArm(armText, parseName, core.order ?? 1);
      if (!arm) continue;
      const graph = { atoms: core.graph.atoms.map(atom => ({ ...atom })), bonds: [...core.graph.bonds] },
        valences = [],
        copies = [],
        stereo = shiftedStereo(core, 0);
      for (const coreValence of core.valences) {
        const offset = appendGraph(graph, arm.graph);
        stereo.push(...shiftedStereo(arm, offset));
        copies.push(copyAt(arm.graph, offset));
        joinAtoms(graph, coreValence, offset + arm.valences[0], core.order ?? 1);
        valences.push(...arm.valences.slice(1).map(atom => offset + atom));
      }
      composedOf(graph, [
        { text: text.slice(0, at), copies: [copyAt(core.graph, 0)] },
        { text: armText, copies }
      ]);
      // The atoms of the core come first; its locants are those of the whole group.
      return { graph, atomAt: core.atomAt, valences, order: arm.order, composite: true, stereo };
    }
  }
  return undefined;
}
/* The arms on a group, `count` of them on as many of its free valences: one arm written after it, or several with
   bis, tris…; `read` reads the text of one. Null for any other text. */
function readArms(text, count, read) {
  if (count === 1) return read(text);
  for (const { word } of MULTIPLIER_WORDS.filter(entry => entry.count === count)) {
    if (!text.startsWith(word)) continue;
    const rest = text.slice(word.length),
      enclosed = readEnclosed(rest),
      isWord = MULTIPLYING_GROUPS.some(group => group.name === rest),
      arm = enclosed && !enclosed.rest ? read(enclosed.inner) : !enclosed && isWord ? read(rest) : null;
    if (arm) return arm;
  }
  return null;
}
/* An arm of a composite central group: one group, or a sequence of groups cited from the central
   part to the unit (4,1-fenilenooxi), each joined to the next through its other free valences
   (nitrilobis(metileno)). The last may hold several units (nitrilo, piridazina-4,3,5-tri-il). `order` is that of the
   bond to the central part; {graph, valences: [central side, unit sides…], order (of the bond to the unit)}, or null. */
function buildArm(text, parseName, order = 1) {
  const described = readStereodescriptorList(text);
  if (described?.stereo.length === 1 && described.stereo[0].loc === null) {
    const arm = buildArm(described.rest, parseName, order);
    if (arm?.joint)
      return {
        ...arm,
        joint: null,
        stereo: [...arm.stereo, { kind: described.stereo[0].kind, bond: arm.joint }]
      };
  }
  const whole = buildCentralGroup(text, parseName);
  if (whole?.valences.length === 2 || (whole?.valences.length > 2 && !whole.composite)) {
    if (whole.ylidene) return { ...whole, order: 3 - order };
    return order === 1 ? { ...whole, order: whole.order ?? 1 } : null;
  }
  for (let cut = 1; cut < text.length; cut++) {
    const first = buildCentralGroup(text.slice(0, cut), parseName);
    if (!first || first.valences.length < 2 || first.composite || (order !== 1 && !first.ylidene)) continue;
    const link = first.ylidene ? 3 - order : 1,
      others = first.valences.slice(1),
      rest = readArms(text.slice(cut).replace(/^-(?=\d)/, ''), others.length, part =>
        buildArm(part, parseName, link)
      );
    if (!rest) continue;
    const graph = { atoms: [...first.graph.atoms], bonds: [...first.graph.bonds] },
      stereo = shiftedStereo(first, 0),
      copies = others.map(valence => {
        const offset = appendGraph(graph, rest.graph);
        stereo.push(...shiftedStereo(rest, offset));
        joinAtoms(graph, valence, offset + rest.valences[0], link);
        return copyAt(rest.graph, offset);
      });
    composedOf(graph, [
      { text: text.slice(0, cut), copies: [copyAt(first.graph, 0)] },
      { text: text.slice(cut), copies }
    ]);
    return {
      graph,
      valences: [first.valences[0], ...copies.flatMap(({ atomOf }) => rest.valences.slice(1).map(atomOf))],
      order: rest.order,
      joint: link === 2 && copies.length === 1 ? [others[0], copies[0].atomOf(rest.valences[0])] : null,
      stereo
    };
  }
  return null;
}
/* Appends copies of the atoms and bonds of `part` to `graph` (parsed graphs may be shared, and
   identical units must not share atom objects); returns the offset of its atoms. */
export function appendGraph(graph, part) {
  const offset = graph.atoms.length;
  // A stereocenter read in the part (in a prefix of a unit) refers to its neighbors by index.
  graph.atoms.push(
    ...part.atoms.map(atom => ({
      ...atom,
      stereo: atom.stereo
        ? { ...atom.stereo, refs: atom.stereo.refs.map(ref => (ref === null ? null : ref + offset)) }
        : null
    }))
  );
  graph.bonds.push(...part.bonds.map(bond => ({ ...bond, a: bond.a + offset, b: bond.b + offset })));
  return offset;
}
/* The piece of a name (name-composition.js) that is a stereodescriptor, tied to its atoms as applyIUPACStereo takes
   it. */
export const descriptorPiece = (locant, kind, { center, bond }) => ({
  text: locant + kind,
  atoms: bond ?? [center]
});
/* Bonds two parts of a name: the bond takes the place of hydrogen atoms a parent hydride counts (estanano). */
export function joinAtoms(graph, a, b, o) {
  for (const i of [a, b]) if (graph.atoms[i].hx >= o) graph.atoms[i].hx -= o;
  graph.bonds.push({ a, b, o });
}
/* The nitrogen of a unit's suffix group that carries a free valence: the one bonded to the
   parent atom with locant `at` (the parent atoms come first, in locant order), or, without a
   locant, the only nitrogen with a hydrogen atom bonded to carbon. Null if there is none. */
export function suffixNitrogen(unit, at) {
  const bonds = atom => unit.bonds.filter(bond => bond.a === atom || bond.b === atom),
    other = (bond, atom) => (bond.a === atom ? bond.b : bond.a);
  const candidates = unit.atoms.flatMap((atom, i) => {
    if (atom.el !== 'N' || (atom.q || 0) !== 0) return [];
    const own = bonds(i);
    // The nitrogen of an imine has one bond, the double one.
    if (own.reduce((sum, bond) => sum + bond.o, 0) >= 3) return [];
    const carbons = own.map(bond => other(bond, i)).filter(j => unit.atoms[j].el !== 'N');
    if (at === null) return carbons.length ? [i] : [];
    return carbons.includes(at - 1) ? [i] : [];
  });
  return candidates.length === 1 ? candidates[0] : null;
}
/* The same for a unit with several nitrogen atoms, N, N′, N′′…: where the unit's name puts a chlorine atom
   cited with that locant. `step` is how many of them each unit has. */
export function letteredNitrogen(unit, text, { primes, at }, step, parseName) {
  if (at !== null || primes >= step) return null;
  const link = /^[a-z]/i.test(text) && !/^n′*[,-]/i.test(text) ? '' : '-',
    marked = parseName('n' + '′'.repeat(primes) + '-cloro' + link + text);
  if (!marked) return null;
  const nitrogensOf = graph => graph.atoms.flatMap((atom, i) => (atom.el === 'N' ? [i] : [])),
    of = nitrogensOf(unit),
    inMarked = nitrogensOf(marked),
    place = inMarked.findIndex(i =>
      marked.bonds.some(
        ({ a, b }) => (a === i && marked.atoms[b].el === 'Cl') || (b === i && marked.atoms[a].el === 'Cl')
      )
    );
  return of.length === inMarked.length && place >= 0 ? of[place] : null;
}
/* The atom of a unit at a locant of its parent hydride; −1 when it has no such locant. The atoms of a ring named by
   skeletal replacement are in the order of their locants; a mononuclear hydride (fosfano) has one. */
function unitAtomAt(unit, loc) {
  const size = bareHydrideOf(unit)?.length ?? (unit.atoms.length === 1 ? 1 : null);
  if (size === null) return parentAtomAt(unit, loc);
  return Number.isInteger(loc) && loc >= 1 && loc <= size ? loc - 1 : -1;
}
/* "<locants>-<central group><di|bis…><unit>", the inverse of nameMultiplicative. parseName reads
   a complete name (parseIUPACName). Returns undefined when the name does not have this form. */
export function readMultiplicativeName({ s, stereo }, parseName) {
  // The locants of the free valences, primed for the second unit onwards; none on mononuclear
  // units (oxydimethanol), which have one carbon.
  // P-15.3.2.2: N locants for free valences on a suffix nitrogen of the units (N,N′-, N1,N1′-).
  const head = /^(\d+|n′*[0-9⁰¹²³⁴⁵⁶⁷⁸⁹]*)((?:,(?:\d+|n′*[0-9⁰¹²³⁴⁵⁶⁷⁸⁹]*)′*)+)-/.exec(s);
  let locant = 1,
    nitrogen = null,
    step = 1,
    count = null,
    rest = s;
  if (head) {
    const primes = head[2].split(',').slice(1);
    step = primes[0].length - head[1].length;
    if (step < 1 || primes.some((text, k) => text !== head[1] + '′'.repeat(step * (k + 1)))) return undefined;
    if (head[1].startsWith('n')) nitrogen = readNitrogenLocant(head[1]);
    else if (step > 1) return undefined;
    else locant = +head[1];
    count = primes.length + 1;
    rest = s.slice(head[0].length);
  }
  // The central group: enclosed (ethene-1,2-diyl) or a single word (oxy, methylene…).
  let centralText = null;
  const enclosedCentral = readEnclosed(rest);
  if (enclosedCentral) {
    centralText = enclosedCentral.inner;
    rest = enclosedCentral.rest;
  } else {
    const group =
      MULTIPLYING_GROUPS.filter(entry => rest.startsWith(entry.name)).sort(
        (a, b) => b.name.length - a.name.length
      )[0]?.name ?? /^[a-z]+?anodi(?:oil|amido)/.exec(rest)?.[0];
    if (!group) return undefined;
    centralText = group;
    rest = rest.slice(group.length);
  }
  // The central group with the locants before it, for the parts of the name.
  const centralWord = s.slice(0, s.length - rest.length);
  const multiplier = MULTIPLIER_WORDS.filter(
    entry => (count === null || entry.count === count) && rest.startsWith(entry.word)
  ).sort((a, b) => b.word.length - a.word.length)[0];
  if (!multiplier) return undefined;
  count = multiplier.count;
  rest = rest.slice(multiplier.word.length);
  // Text that is not a group with one free valence per unit is no central group: the name has
  // another form ((2-hidroxietil)di(metil)sulfânio, a substituted cation).
  const central = buildCentralGroup(centralText, parseName);
  if (!central || central.ylidene || central.valences.length !== count) return undefined;
  let unitText = rest;
  if (multiplier.enclosed || /^[([{]/.test(rest)) {
    const enclosedUnit = readEnclosed(rest);
    if (!enclosedUnit || enclosedUnit.rest) return null;
    unitText = enclosedUnit.inner;
  }
  const unitNitrogen = unit =>
    nitrogen.primes || step > 1
      ? letteredNitrogen(unit, unitText, nitrogen, step, parseName)
      : suffixNitrogen(unit, nitrogen.at);
  const graph = { atoms: [], bonds: [] },
    offsets = [],
    copies = [];
  appendGraph(graph, central.graph);
  const locatedUnit = (locant && locatedUnitName(unitText, locant, parseName)) || unitText,
    // P-64.3.1: 1,1′-(1,4-fenileno)di(etan-1-ona), 1,4-fenilenobis(fenilmetanona), whose carbonyl group is one
    // only with the central group; read from the alcohol.
    alcohol = /(?:an-1-|metan)ona$/.test(unitText) ? unitText.replace(/ona$/, 'ol') : null,
    readUnit = () => {
      const unit = parseName(alcohol ?? locatedUnit);
      if (!alcohol || !unit) return unit;
      const carbon = parentAtomAt(unit, 1),
        [bond, ...others] = unit.bonds.filter(
          ({ a, b }) => (a === carbon || b === carbon) && unit.atoms[a === carbon ? b : a].el === 'O'
        );
      if (!bond || others.length) return null;
      bond.o = 2;
      return unit;
    };
  for (let k = 0; k < count; k++) {
    const unit = readUnit();
    if (!unit) return null;
    const attachment = nitrogen ? unitNitrogen(unit) : unitAtomAt(unit, locant);
    if (attachment === null || attachment < 0) return null;
    const offset = appendGraph(graph, unit);
    offsets.push(offset);
    copies.push(copyAt(unit, offset));
    joinAtoms(graph, central.valences[k], offset + attachment, central.order ?? 1);
  }
  const pieces = [
    {
      text: centralWord,
      atoms: central.graph.atoms.map((_, i) => i),
      inside: { text: centralText, copies: [copyAt(central.graph, 0)] }
    },
    { text: unitText, copies, ...(alcohol && { form: alcohol }) }
  ];
  validateNamedGraph(graph);
  const centralStereo = central.stereo ?? [];
  if (!stereo.length && !centralStereo.length) return composedOf(graph, pieces);
  // P-93.5: the descriptors of the units (primed locants for the second unit onwards), on the parent hydride atoms,
  // and those of the central group.
  const items = [];
  for (const descriptor of stereo) {
    const unit = descriptor.primes ?? 0;
    // Compound locants (11(18)Z) are not provided in the units.
    if (descriptor.loc === null || descriptor.to !== undefined || unit >= count) return null;
    const { graph: own } = copies[unit];
    items.push(locatedDescriptor(own, at => unitAtomAt(own, at), offsets[unit], descriptor));
  }
  pieces.unshift(
    ...stereo.map(({ loc, kind, primes = 0 }, k) =>
      descriptorPiece(primed(citeLocant(loc), primes), kind, items[k])
    )
  );
  items.push(...centralStereo);
  const numbered = {
    atoms: graph.atoms.map((atom, id) => ({ ...atom, id })),
    bonds: graph.bonds.map(bond => ({ ...bond }))
  };
  return composedOf(applyIUPACStereo(numbered, [], 0, false, items), pieces);
}
