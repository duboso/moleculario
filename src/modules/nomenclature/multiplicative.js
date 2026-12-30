import { heavyEdges } from './perception.js';
import { CHALCOGENS } from '../elements.js';
import { addNameAtom, addNameBond, addPrefix, parentAtomAt, validateNamedGraph } from './graph-builder.js';
import {
  IUPAC_COMPLEX_MULTIPLIERS,
  IUPAC_MULTIPLIERS,
  IUPAC_NUMERICAL_DESCRIPTOR,
  LOCANT_PATTERN,
  citeLocant,
  readLocant,
  readNitrogenLocant,
  readStereodescriptorList,
  unenclose
} from './lexicon.js';
import { NomenclatureError } from './errors.js';
import { bareHydrideOf, composedOf, copyAt, readAs } from './name-composition.js';
import { enclose, citeInComposite } from './name-tree.js';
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
   1,4-phenylene). Not provided: central groups with their own substituents or made of
   several parts (ethane-1,2-diylbis(oxy)), units with N-locants, and stereodescriptors. */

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
  { name: 'fosforil', atoms: [['P', 1]], bonds: [], valences: [0, 0, 0] },
  { name: 'arsoril', atoms: [['As', 1]], bonds: [], valences: [0, 0, 0] },
  // P-68.4.1: chains of two to four sulfur, selenium or tellurium atoms (dissulfanodi-il,
  // trisselanodi-il).
  ...[
    ['S', 'sulfan'],
    ['Se', 'selan'],
    ['Te', 'telan']
  ].flatMap(([element, stem]) =>
    [2, 3, 4].map(count => ({
      name: IUPAC_MULTIPLIERS[count] + stem + 'odiil',
      atoms: Array.from({ length: count }, () => [element, 0]),
      bonds: Array.from({ length: count - 1 }, (_, k) => [k, k + 1, 1]),
      valences: [0, count - 1]
    }))
  )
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
/* A rooted invariant of a side (Weisfeiler–Lehman refinement, 1968, cited in the credits): equal sides have equal keys.
   Bond orders inside the side are left out, since two Kekulé forms of one ring differ in them;
   sides with equal keys are only candidates, and the units must also have the same name. */
function sideKey(side, root, order, view) {
  const { atoms, adj, hydrogenCount } = view;
  let labels = new Map(
    [...side].map(i => [
      i,
      [atoms[i].el, atoms[i].q || 0, hydrogenCount(i), i === root ? 'root' + order : ''].join(':')
    ])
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
      const key = sideKey(side, edge.i, edge.o, view);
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
        place = sideKey(rest, unit.from, unit.order, view);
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
/* P-29.6, P-32.1, P-29.3: a parent hydride (carbon chain or ring, heteromonocycle)
   with free valences at `valences` (atoms of its skeleton), its own substituents cited before it:
   the hydride name, the locants of the free valences and di-il, tri-il…; benzene-diyl is
   phenylene (etano-1,2-di-il, 2,2-dimetilpropano-1,3-di-il, 2-cloro-1,4-fenileno,
   furano-2,5-di-il, piperazina-1,4-di-il). Where the numbering leaves a choice, the first valence
   takes the lower locant. The locants are cited in ascending order, or in the order `citation`
   gives (indices into `valences`). A partially hydrogenated ring is not provided here. {name,
   substituted}, or null. */
export function nameHydrideGroup(group, valences, view, namer, citation = null) {
  const { atoms } = view;
  if (valences.some(i => (atoms[i].q || 0) !== 0)) return null;
  // P-29.1: the parent hydride bears the free valences, whatever rings it carries (fenilmetileno).
  const description = describeFragment(group, valences, view, namer, {
    asSubstituent: true,
    containing: valences
  });
  if (!description || description.suffix.kind) return null;
  const hydrogenation = description.parent.hetero;
  if (hydrogenation?.partial || hydrogenation?.hydro?.length || hydrogenation?.added?.length) return null;
  // The free valences are on skeletal atoms of the parent.
  if (valences.some(i => !description.parentLocants.has(i))) return null;
  const located = description.attachmentLocants,
    locants = citation ? citation.map(k => located[k]) : located.slice().sort((a, b) => a - b),
    // P-29.3.5: [1,1′-bifenil]-4,4′-di-il, the assembly in brackets.
    hydride = description.parent.assembly
      ? bracketedAssembly(description, renderSubstitutiveName(description))
      : renderSubstitutiveName(description),
    substituted = description.prefixes.length > 0;
  if (!hydride) return null;
  // P-29.6.2.3: methanediyl is methylene, substituted or not (clorometileno).
  if (description.parent.length === 1 && !description.parent.cyclic && valences.length === 2)
    return { name: hydride.slice(0, -'metano'.length) + 'metileno', substituted };
  if (description.parent.aromatic && description.parent.length === 6 && valences.length === 2) {
    const prefixes = hydride.slice(0, -'benzeno'.length);
    return {
      name: prefixes + (prefixes ? '-' : '') + locants.map(citeLocant).join(',') + '-fenileno',
      substituted
    };
  }
  // With one, the vowel is elided: hidrazin-1-il (radicals.js).
  if (valences.length === 1)
    return { name: hydride.replace(/[ao]$/, '') + '-' + citeLocant(locants[0]) + '-il', substituted };
  const ending = VALENCE_ENDINGS[valences.length];
  return ending
    ? { name: hydride + '-' + locants.map(citeLocant).join(',') + '-' + ending, substituted }
    : null;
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
/* P-15.3.1.2: a composite central group, a central part with identical arms that join it to the
   units: etano-1,2-di-ilbis(oxi), oxibis(metileno), oxidi(4,1-fenileno), 1,4-fenilenobis(metileno).
   Each arm and the central part are simple groups; the arm locants are cited from the central part
   to the unit, the unit side taking the lower locant when there is a choice (oxidi(etano-2,1-di-il)).
   An arm may end in a trivalent group that holds two units: etano-1,2-di-ildinitrilo (P-15.3.2.1),
   oxidimetanotri-il. Of the possible divisions, the one with the
   largest central part: (2-metilpropano-1,3-di-il)bis(oxi). */
function nameCompositeCentral(central, units, view, namer) {
  const { adj, atoms } = view,
    centralSet = new Set(central),
    froms = [...new Set(units.map(unit => unit.from))],
    unitsPerArm = units.length / froms.length;
  if (froms.some(from => units.filter(unit => unit.from === from).length !== unitsPerArm)) return null;
  const armsOf = from => {
    const arms = [];
    for (const atom of central)
      for (const edge of adj[atom]) {
        if (!centralSet.has(edge.i) || atoms[edge.i].el === 'H') continue;
        const arm = partBeyond(atom, edge.i, centralSet, view);
        if (!arm || !arm.has(from)) continue;
        if (froms.some(other => other !== from && arm.has(other))) continue;
        arms.push({ arm, inner: atom, core: edge.i, key: armKey(arm, from, atom, view) });
      }
    return arms.sort((a, b) => a.arm.size - b.arm.size);
  };
  for (const first of armsOf(froms[0])) {
    const chosen = [first];
    for (const from of froms.slice(1)) {
      const match = armsOf(from).find(
        candidate =>
          candidate.key === first.key && chosen.every(arm => ![...arm.arm].some(i => candidate.arm.has(i)))
      );
      if (!match) break;
      chosen.push(match);
    }
    if (chosen.length !== froms.length) continue;
    const core = central.filter(i => chosen.every(arm => !arm.arm.has(i)));
    if (!core.length) continue;
    const armNames = chosen.map((arm, k) =>
      nameArm([...arm.arm], froms[k], arm.inner, view, namer, unitsPerArm)
    );
    if (armNames.some(name => !name || name.name !== armNames[0].name)) continue;
    const coreGroup = describeSimpleCentral(
      core,
      chosen.map(arm => ({ from: arm.core })),
      view,
      namer
    );
    if (!coreGroup) continue;
    // An arm of several groups is a compound group, multiplied by bis, tris… (P-16.9.2).
    return enclose(
      // P-45.1.2: a substituted central part is enclosed, "(fenilmetileno)bis(sulfanodi-ilmetileno)".
      (coreGroup.substituted ? coreGroup.name : coreGroup.name.replace(/^\((.*)\)$/, '$1')) +
        multipliedGroupName(armNames[0].name, froms.length, armNames[0].substituted || armNames[0].composite)
    );
  }
  return null;
}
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
function armKey(arm, from, inner, view) {
  return sideKey(arm, from, 'unit', view) + '|' + sideKey(arm, inner, 'central', view);
}
/* An arm of a composite central group, joined to the central part at `inner` and to the unit at
   `from`: a simple group, or a sequence of simple groups cited from the central part to the unit
   (P-15.3.1.2: oxybis(4,1-phenyleneoxy); P-65.6.3.3.4.2: oxyethane-2,1-diyl), the group next to
   the central part as large as possible; `unitCount` units are on `from`. {name, substituted,
   composite}, or null. */
function nameArm(arm, from, inner, view, namer, unitCount = 1) {
  const simple = nameSimpleArm(arm, from, inner, view, namer, unitCount);
  if (simple) return { ...simple, composite: false };
  const armSet = new Set(arm),
    splits = [];
  for (const near of arm)
    for (const edge of view.adj[near]) {
      if (!armSet.has(edge.i)) continue;
      const nearPart = partBeyond(near, edge.i, armSet, view);
      if (!nearPart?.has(inner) || nearPart.has(from)) continue;
      splits.push({ near, far: edge.i, nearPart });
    }
  splits.sort((a, b) => b.nearPart.size - a.nearPart.size);
  for (const { near, far, nearPart } of splits) {
    const first = nameSimpleArm([...nearPart], near, inner, view, namer),
      rest =
        first &&
        nameArm(
          arm.filter(atom => !nearPart.has(atom)),
          from,
          far,
          view,
          namer,
          unitCount
        );
    if (rest)
      return {
        // P-16.1.4: a hyphen separates a locant from the letters before it (carboniloxi-2,1-fenilenooxi).
        name: first.name + (/[a-z]$/.test(first.name) && /^\d/.test(rest.name) ? '-' : '') + rest.name,
        substituted: first.substituted || rest.substituted,
        composite: true
      };
  }
  return null;
}
/* An arm made of one group of MULTIPLYING_GROUPS or one parent hydride, numbered from the unit
   side (from), its locants cited from the central part (inner). Two units on one atom are provided
   for the groups of MULTIPLYING_GROUPS (nitrilo, metanotri-il). */
function nameSimpleArm(arm, from, inner, view, namer, unitCount = 1) {
  const valences = [...Array.from({ length: unitCount }, () => ({ from })), { from: inner }],
    name = matchMultiplyingGroup(arm, valences, view)?.name;
  if (name) return { name, substituted: false };
  if (unitCount > 1) return null;
  return nameHydrideGroup(arm, [from, inner], view, namer, [1, 0]);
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
function multipliedGroupName(name, count, substituted) {
  if (substituted || CHAIN_FORMING_GROUPS.has(name)) return IUPAC_COMPLEX_MULTIPLIERS[count] + enclose(name);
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
const nameSimpleCentral = (central, units, view, namer) =>
  describeSimpleCentral(central, units, view, namer)?.name;
/* {name, substituted}, or null. */
function describeSimpleCentral(central, units, view, namer) {
  const simple = matchMultiplyingGroup(central, units, view)?.name;
  if (simple) return { name: /\d/.test(simple) ? enclose(simple) : simple, substituted: false };
  const center = nameSubstitutedCenter(central, units, view, namer);
  if (center) return { name: enclose(center), substituted: true };
  const group = nameHydrideGroup(
    central,
    units.map(unit => unit.from),
    view,
    namer
  );
  return group && { name: enclose(group.name), substituted: group.substituted };
}
function nameCentralGroup(central, units, view, namer) {
  return (
    nameSimpleCentral(central, units, view, namer) ||
    (hasChalcogenChain(central, view) ? null : nameCompositeCentral(central, units, view, namer))
  );
}
/* Chalcogen chains that have names of their own, not composite ones: three identical atoms
   (trissulfanodi-il, P-68.4.1; the longer chains are not provided) and alternating chains
   a(ba)n (P-21.2.3.1: ditioxano, disselenoxano, not provided). Whether `central` holds a path
   a–b–a of O, S, Se or Te atoms with b the same element as a or senior to it (O > S > Se > Te). */
function hasChalcogenChain(central, view) {
  const { adj, atoms } = view,
    inside = new Set(central),
    rank = atom => CHALCOGENS.indexOf(atoms[atom].el);
  return central.some(middle => {
    if (rank(middle) < 0) return false;
    const ends = adj[middle]
      .filter(edge => inside.has(edge.i) && rank(edge.i) >= rank(middle))
      .map(edge => edge.i);
    return ends.some((end, k) => ends.slice(k + 1).some(other => atoms[other].el === atoms[end].el));
  });
}
/* A polyvalent group (P-29.6, P-71.2): the atoms `group` with one free valence at each atom of
   `valences`, named as a central group (metileno, 1,4-fenileno, etano-1,2-di-il), without
   enclosing marks: {name, composite}, composite when it only has a composite name
   (oxidi(etano-2,1-di-il)); null if it has no name here. */
export function namePolyvalentGroup(group, valences, view, namer) {
  const units = valences.map(from => ({ from })),
    unenclosed = name => name.replace(/^[([{](.*)[)\]}]$/, '$1');
  const simple = nameSimpleCentral(group, units, view, namer);
  if (simple) return { name: unenclosed(simple), composite: false };
  const composite = nameCompositeCentral(group, units, view, namer);
  return composite && { name: unenclosed(composite), composite: true };
}

/* ---------------------------------------------------------------- naming */

/* The name of one unit: its substitutive name with the free valence on its parent, or null. */
/* P-93.5, P-15.3: the CIP stereodescriptors of a multiplicative name, computed in the whole
   molecule: those of the units' parent hydrides, with the units' primed locants, cited before
   the name ((2S,2′S)-4,4′-oxydi(butan-2-ol)), and those of a hydrocarbon central group, cited
   before its name (1,1′-[(1E)-ethene-1,2-diyl]dibenzene). A stereogenic unit in a prefix of a
   unit is cited in the unit's name (1,1′-oxybis{4-[(2S)-butan-2-yl]benzene}), which is the same
   for every unit. {units, central}: [{loc, primes, kind}]; null when a stereogenic unit lies
   elsewhere (in a prefix of the central group), which is not provided here. */
function multiplicativeStereodescriptors(view, named, central, units, namer) {
  const { atoms, cipGraph } = view,
    stereo = { units: [], central: [] };
  const tetra = atoms.flatMap((atom, i) => (atom.stereo ? [i] : [])),
    doubles = cipGraph ? cipGraph.bonds.filter(bond => bond.o === 2) : [];
  if (!tetra.length && !view.edges.some(edge => edge.dir)) return stereo;
  if (!cipGraph) return null;
  const context = cipGraphContext(cipGraph);
  let centralLocants = null;
  const inUnitPrefix = members =>
    units.some(
      (unit, k) =>
        members.every(atom => unit.side.has(atom)) &&
        !members.every(atom => named[k].description.parentLocants.has(atom))
    );
  const owner = members => {
    for (const [k, unit] of named.entries()) {
      const { parentLocants } = unit.description;
      if (members.every(atom => parentLocants.has(atom)))
        return { list: stereo.units, primes: k, locants: parentLocants };
    }
    if (!members.every(atom => central.includes(atom))) return null;
    centralLocants ??=
      describeFragment(
        central,
        units.map(unit => unit.from),
        view,
        namer,
        { asSubstituent: true }
      )?.parentLocants ??
      // A group of the table that is no fragment of its own: [(1E)-triaz-1-eno-1,3-di-il].
      new Map(matchMultiplyingGroup(central, units, view)?.order.map((atom, k) => [atom, k + 1]));
    return members.every(atom => centralLocants.has(atom))
      ? { list: stereo.central, primes: 0, locants: centralLocants }
      : null;
  };
  for (const atom of tetra) {
    if (inUnitPrefix([atom])) continue;
    const kind = cipTetraDescriptor(context, atom);
    if (!kind) {
      if (hasEquivalentTetrahedralLigands(cipGraph, atom)) continue;
      return null;
    }
    const place = owner([atom]);
    if (!place) return null;
    place.list.push({ loc: place.locants.get(atom), primes: place.primes, kind });
  }
  for (const bond of doubles) {
    if (inUnitPrefix([bond.a, bond.b])) continue;
    const kind = cipDoubleDescriptor(context, bond);
    if (!kind) continue;
    const place = owner([bond.a, bond.b]);
    if (!place) return null;
    const loc = Math.min(place.locants.get(bond.a), place.locants.get(bond.b));
    place.list.push({ loc, primes: place.primes, kind });
  }
  // P-31.1.4.3.4: the units are taken in the order that cites R before S and Z before E first.
  const rank = { R: 0, r: 1, S: 2, s: 3, Z: 0, E: 1 },
    unitKey = k =>
      stereo.units
        .filter(d => d.primes === k)
        .sort((a, b) => a.loc - b.loc)
        .flatMap(d => [d.loc, rank[d.kind]]),
    compareKeys = (a, b) => {
      for (let i = 0; i < Math.max(a.length, b.length); i++)
        if ((a[i] ?? -1) !== (b[i] ?? -1)) return (a[i] ?? -1) - (b[i] ?? -1);
      return 0;
    },
    order = named.map((_, k) => k).sort((a, b) => compareKeys(unitKey(a), unitKey(b)));
  for (const d of stereo.units) d.primes = order.indexOf(d.primes);
  for (const list of [stereo.units, stereo.central])
    list.sort((a, b) => a.loc - b.loc || a.primes - b.primes);
  return stereo;
}
function citeDescriptors(list) {
  return list.length ? '(' + list.map(d => primed(d.loc, d.primes) + d.kind).join(',') + ')-' : '';
}
function describeUnit(unit, view, namer) {
  const description = describeFragment([...unit.side], [unit.root], view, namer);
  if (!description) return null;
  const name = renderSubstitutiveName(description);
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
  if (substituted || /^(?:tio|seleno|teluro)/.test(unitName))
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
export function nameMultiplicative(view, namer) {
  const partitions = multiplicativePartitions(view);
  if (!partitions.length) return null;
  const analysis = analyzeCharacteristicGroups(view);
  if (!analysis) return null;
  const { kind, centers = [] } = analysis.principal;
  // P-15.3.0, P-44: the identical units are the parent hydride itself, the one substitutive
  // nomenclature would choose (4-oxoheptanedioic acid, not 3,3′-carbonyldipropanoic acid): found once
  // there are units to compare with it.
  let parents;
  for (const { units, central } of partitions) {
    // No principal group on the central group; a carbon of it bonded to an amine nitrogen of a
    // unit is that nitrogen's substituent (N1,N1′-methylenedi(benzene-1,4-diamine)).
    const unitNitrogen = center =>
      (analysis.principal.amineGroups ?? []).some(
        group => group.roots.includes(center) && units.some(unit => unit.side.has(group.nitrogen))
      );
    if (centers.some(center => central.includes(center) && !unitNitrogen(center))) continue;
    parents ??= substitutiveParentAtoms(view, analysis, namer);
    if (!parents) return null;
    const parentAtoms = parents.find(path => units.some(unit => path.every(atom => unit.side.has(atom))));
    if (!parentAtoms) continue;
    const named = units.map(unit => describeUnit(unit, view, namer));

    if (named.some(unit => !unit)) continue;
    const [first] = named;
    // P-44.1.1: each unit holds as many principal groups as the parent hydride would. An amine
    // nitrogen of the central group bonded to a unit is one of the unit's principal groups
    // (N1-(2-aminoethyl)ethane-1,2-diamine, not 2,2′-azanediyldi(ethan-1-amine); P-62.2.4.1.3).
    const amineGroups = analysis.principal.amineGroups ?? [];
    if (
      amineGroups.filter(group => group.roots.some(root => parentAtoms.includes(root))).length >
      first.description.suffix.locants.length
    )
      continue;
    if (named.some(unit => unit.name !== first.name || unit.locant !== first.locant)) continue;
    // P-15.3.4.2: acyclic hydrocarbons are not multiplied; the units carry the principal group.
    // Mononuclear heteroatom parents are (propano-1,2-di-ilbis(trimetilsilano), P-15.3.2.1).
    if (suffixClass(first.description.suffix.kind) !== suffixClass(kind)) continue;
    if (!kind && !first.description.parent.cyclic && !first.description.parent.mononuclear) continue;
    const centralName = nameCentralGroup(central, units, view, namer);
    if (!centralName) continue;
    const stereo = multiplicativeStereodescriptors(view, named, central, units, namer);
    if (!stereo) continue;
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
    const citedCentral = stereo.central.length
      ? enclose(citeDescriptors(stereo.central) + centralName.replace(/^\((.*)\)$/, '$1'))
      : centralName;
    return (
      (acid ? 'ácido ' : '') +
      citeDescriptors(stereo.units) +
      locants +
      citedCentral +
      citeUnits(
        unitName,
        units.length,
        first.description.prefixes.length > 0 ||
          first.description.suffix.nitrogenPrefixes.length > 0 ||
          // P-16.9.4: "dissilano" and "ácido difosfônico" name other compounds (Si2H6 and the
          // P-O-P acid); a mononuclear unit is enclosed: bis(silano), bis(fosfônico).
          Boolean(parent.mononuclear)
      )
    );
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
export function buildCentralGroup(text, parseName) {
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
      return { graph, atomAt: loc => (loc === 1 ? center : -1), valences: [center, center] };
    }
  }
  // P-29.6.2.3: a substituted methylene (clorometileno).
  if (text.endsWith('metileno') && text !== 'metileno') {
    const graph = parseName(text.slice(0, -'metileno'.length) + 'metano');
    return graph
      ? { graph: readAs(graph, text), atomAt: loc => parentAtomAt(graph, loc), valences: [0, 0] }
      : null;
  }
  const phenylene = /^(.*?)-?(\d+),(\d+)-fenileno$/.exec(text);
  const hydride = phenylene
    ? { name: phenylene[1] + 'benzeno', locants: [+phenylene[2], +phenylene[3]] }
    : (() => {
        const match = VALENCE_GROUP.exec(text);
        if (!match) return null;
        const locants = match[2].split(',').map(readLocant),
          count = { di: 2, tri: 3, tetra: 4, penta: 5, hexa: 6 }[match[3]];
        return locants.length === count ? { name: match[1], locants } : null;
      })();
  if (!hydride) return null;
  const name = unbracketedAssembly(hydride.name),
    assemblyCount = name === hydride.name ? 0 : /-ter|-qua|-qui|-sex/.test(name) ? 3 : 2,
    graph = parseName(name),
    atomAt = loc => parentAtomAt(graph, assemblyCount ? assemblyReadLocant(assemblyCount, loc) : loc),
    valences = graph && hydride.locants.map(atomAt);
  if (!valences || valences.includes(-1)) return null;
  return { graph: readAs(graph, text), atomAt, valences, locants: hydride.locants };
}
// "<hydride>-<locants>-di-il" (naftaleno-2,6-di-il, naftaleno-1,4a-di-il).
const VALENCE_GROUP = new RegExp(
  `^(.+)-(${LOCANT_PATTERN}(?:,${LOCANT_PATTERN})*)-(di|tri|tetra|penta|hexa)il$`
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
      const graph = { atoms: [...core.graph.atoms], bonds: [...core.graph.bonds] },
        valences = [],
        copies = [];
      for (const coreValence of core.valences) {
        const offset = appendGraph(graph, arm.graph);
        copies.push(copyAt(arm.graph, offset));
        graph.bonds.push({ a: coreValence, b: offset + arm.valences[0], o: core.order ?? 1 });
        valences.push(...arm.valences.slice(1).map(atom => offset + atom));
      }
      composedOf(graph, [
        { text: text.slice(0, at), copies: [copyAt(core.graph, 0)] },
        { text: armText, copies }
      ]);
      // The atoms of the core come first; its locants are those of the whole group.
      return { graph, atomAt: core.atomAt, valences, order: arm.order };
    }
  }
  return undefined;
}
/* An arm of a composite central group: one group, or a sequence of groups cited from the central
   part to the unit (4,1-fenilenooxi), each joined to the next through its second free valence. The
   last may hold two units on one atom (nitrilo). `order` is that of the bond to the central part;
   {graph, valences: [central side, unit side…], order (of the bond to the unit)}, or null. */
function buildArm(text, parseName, order = 1) {
  const whole = buildCentralGroup(text, parseName);
  if (whole?.valences.length === 2 || (whole?.valences.length === 3 && new Set(whole.valences).size === 1)) {
    if (whole.ylidene) return { ...whole, order: 3 - order };
    return order === 1 ? { ...whole, order: whole.order ?? 1 } : null;
  }
  for (let cut = 1; cut < text.length; cut++) {
    const first = buildCentralGroup(text.slice(0, cut), parseName);
    if (first?.valences.length !== 2 || (order !== 1 && !first.ylidene)) continue;
    const link = first.ylidene ? 3 - order : 1,
      rest = buildArm(text.slice(cut), parseName, link);
    if (!rest) continue;
    const graph = { atoms: [...first.graph.atoms], bonds: [...first.graph.bonds] },
      offset = appendGraph(graph, rest.graph);
    graph.bonds.push({ a: first.valences[1], b: offset + rest.valences[0], o: link });
    composedOf(graph, [
      { text: text.slice(0, cut), copies: [copyAt(first.graph, 0)] },
      { text: text.slice(cut), copies: [copyAt(rest.graph, offset)] }
    ]);
    return {
      graph,
      valences: [first.valences[0], ...rest.valences.slice(1).map(atom => offset + atom)],
      order: rest.order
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
  let centralText = null,
    centralStereo = [];
  const enclosedCentral = readEnclosed(rest);
  if (enclosedCentral) {
    centralText = enclosedCentral.inner;
    rest = enclosedCentral.rest;
    // Its own stereodescriptors, [(1E)-ethene-1,2-diyl].
    const described = readStereodescriptorList(centralText);
    if (described) [centralStereo, centralText] = [described.stereo, described.rest];
  } else {
    const group = MULTIPLYING_GROUPS.filter(entry => rest.startsWith(entry.name)).sort(
      (a, b) => b.name.length - a.name.length
    )[0];
    if (!group) return undefined;
    centralText = group.name;
    rest = rest.slice(group.name.length);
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
  for (let k = 0; k < count; k++) {
    const unit = parseName(unitText);
    if (!unit) return null;
    const attachment = nitrogen ? unitNitrogen(unit) : unitAtomAt(unit, locant);
    if (attachment === null || attachment < 0) return null;
    const offset = appendGraph(graph, unit);
    offsets.push(offset);
    copies.push(copyAt(unit, offset));
    graph.bonds.push({ a: central.valences[k], b: offset + attachment, o: central.order ?? 1 });
  }
  const pieces = [
    {
      text: centralWord,
      atoms: central.graph.atoms.map((_, i) => i),
      inside: { text: centralText, copies: [copyAt(central.graph, 0)] }
    },
    { text: unitText, copies }
  ];
  validateNamedGraph(graph);
  if (!stereo.length && !centralStereo.length) return composedOf(graph, pieces);
  // P-93.5: the descriptors of the units (primed locants for the second unit onwards) and of the
  // central group, on the parent hydride atoms.
  const located = (atomAt, base, { loc, kind }) => {
    const atoms = (['R', 'S', 'r', 's'].includes(kind) ? [loc] : [loc, loc + 1]).map(atomAt);
    if (atoms.includes(-1))
      throw new NomenclatureError(
        'Locante estereoquímico fora do hidreto parental: ' + citeLocant(loc) + '.'
      );
    const [center, next] = atoms.map(atom => base + atom);
    return next === undefined ? { kind, center } : { kind, bond: [center, next] };
  };
  const items = [];
  for (const descriptor of stereo) {
    const unit = descriptor.primes ?? 0;
    if (descriptor.loc === null || unit >= count) return null;
    items.push(located(at => unitAtomAt(copies[unit].graph, at), offsets[unit], descriptor));
  }
  for (const descriptor of centralStereo) items.push(located(central.atomAt, 0, descriptor));
  const numbered = {
    atoms: graph.atoms.map((atom, id) => ({ ...atom, id })),
    bonds: graph.bonds.map(bond => ({ ...bond }))
  };
  return composedOf(applyIUPACStereo(numbered, [], 0, false, items), pieces);
}
