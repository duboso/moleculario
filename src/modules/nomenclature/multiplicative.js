import { addNameAtom, addNameBond } from './graph-builder.js';
import {
  IUPAC_COMPLEX_MULTIPLIERS,
  IUPAC_MULTIPLIERS,
  IUPAC_NUMERICAL_DESCRIPTOR,
  citeLocant,
  readNitrogenLocant,
  readStereodescriptorList
} from './lexicon.js';
import { enclose } from './name-tree.js';
import {
  applyIUPACStereo,
  cipDoubleDescriptor,
  cipGraphContext,
  cipTetraDescriptor,
  hasEquivalentTetrahedralLigands
} from './cip.js';
import { createMoleculeView, fragmentStereodescriptors } from './perception.js';
import { renderSubstitutiveName } from './render.js';
import {
  analyzeCharacteristicGroups,
  describeSubstitutiveStructure,
  substitutiveParentAtoms
} from './substitutive.js';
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
   1,4-phenylene). Not provided yet: central groups with their own substituents or made of
   several parts (ethane-1,2-diylbis(oxy)), units with N-locants, and stereodescriptors. */

/* Mononuclear and small multiplying groups (P-15.3.1.2, P-29.6, P-63.6), by structure: atoms
   (element, exocyclic oxo count), bonds between them and the atom of each free valence. */
const MULTIPLYING_GROUPS = Object.freeze([
  { name: 'oxi', atoms: [['O', 0]], bonds: [], valences: [0, 0] },
  { name: 'sulfanodi-il', atoms: [['S', 0]], bonds: [], valences: [0, 0] },
  { name: 'sulfinil', atoms: [['S', 1]], bonds: [], valences: [0, 0] },
  { name: 'sulfonil', atoms: [['S', 2]], bonds: [], valences: [0, 0] },
  { name: 'azanodi-il', atoms: [['N', 0]], bonds: [], valences: [0, 0] },
  { name: 'nitrilo', atoms: [['N', 0]], bonds: [], valences: [0, 0, 0] },
  { name: 'metileno', atoms: [['C', 0]], bonds: [], valences: [0, 0] },
  { name: 'carbonil', atoms: [['C', 1]], bonds: [], valences: [0, 0] },
  { name: 'metanotri-il', atoms: [['C', 0]], bonds: [], valences: [0, 0, 0] },
  { name: 'metanotetra-il', atoms: [['C', 0]], bonds: [], valences: [0, 0, 0, 0] },
  {
    name: 'peroxi',
    atoms: [
      ['O', 0],
      ['O', 0]
    ],
    bonds: [[0, 1, 1]],
    valences: [0, 1]
  },
  {
    name: 'disulfanodi-il',
    atoms: [
      ['S', 0],
      ['S', 0]
    ],
    bonds: [[0, 1, 1]],
    valences: [0, 1]
  }
]);
const VALENCE_ENDINGS = Object.freeze({ 2: 'di-il', 3: 'tri-il', 4: 'tetra-il' });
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
/* A rooted invariant of a side (Weisfeiler–Lehman refinement): equal sides have equal keys.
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
  for (const sides of classes.values()) {
    if (sides.length < 2) continue;
    const units = [];
    for (const side of sides)
      if (units.every(unit => ![...side.side].some(i => unit.side.has(i)))) units.push(side);
    const central = heavy.filter(i => units.every(unit => !unit.side.has(i)));
    if (units.length >= 2 && units.length <= MAX_UNITS && central.length) partitions.push({ units, central });
  }
  return partitions.sort((a, b) => b.units.length - a.units.length || a.central.length - b.central.length);
}
/* A structure of some atoms of the molecule, with the bonds among them; the hydrogen of each
   cut bond is implied. map: molecule index → fragment index. */
function fragmentOf(atomIndices, view) {
  const { atoms, adj } = view,
    map = new Map(atomIndices.map((old, i) => [old, i])),
    fragment = {
      atoms: atomIndices.map((old, i) => ({
        el: atoms[old].el,
        q: atoms[old].q || 0,
        id: i,
        x: 0,
        y: 0,
        stereo: null
      })),
      bonds: []
    };
  for (const old of atomIndices)
    for (const edge of adj[old])
      if (map.has(edge.i) && old < edge.i)
        fragment.bonds.push({ a: map.get(old), b: map.get(edge.i), o: edge.o });
  return { fragment, map };
}
/* The substitutive description of a fragment with free valences at `valences` (molecule indices). */
/* asSubstituent: the fragment is a substituent group, whose characteristic groups are all
   prefixes (no suffix). */
function describeWithValences(atomIndices, valences, view, { asSubstituent = false } = {}) {
  const { fragment, map } = fragmentOf(atomIndices, view),
    // The groups of the fragment keep the stereodescriptors they have in the whole molecule.
    fragmentView = createMoleculeView(fragment, {
      stereo: fragmentStereodescriptors(view.atoms, index => atomIndices[index])
    });
  if (!fragmentView) return null;
  const analysis = analyzeCharacteristicGroups(fragmentView);
  if (!analysis) return null;
  const principal = asSubstituent
    ? {
        ...analysis.principal,
        kind: null,
        centers: [],
        attachedGroups: [],
        amineGroups: [],
        principalImine: null,
        esters: []
      }
    : analysis.principal;
  const description = describeSubstitutiveStructure(
    fragmentView,
    { groups: analysis.groups, principal },
    valences.map(atom => map.get(atom))
  );
  if (!description) return null;
  // The parent atoms' locants, by molecule index.
  const molecule = new Map([...map].map(([old, index]) => [index, old]));
  return {
    ...description,
    parentLocants: new Map([...description.parentLocants].map(([atom, loc]) => [molecule.get(atom), loc]))
  };
}

/* ---------------------------------------------------------------- the central group */

/* The atoms of a small central group matched to an entry of MULTIPLYING_GROUPS: each central
   atom carries only its exocyclic oxo atoms and the bonds to the units. */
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
      ['C', 'S'].includes(atoms[neighbors[0].i].el) &&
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
  for (const group of MULTIPLYING_GROUPS) {
    if (group.atoms.length !== skeleton.length || group.valences.length !== units.length) continue;
    const orders = skeleton.length === 1 ? [skeleton] : [skeleton, [...skeleton].reverse()];
    for (const order of orders) {
      const fits =
        group.atoms.every(
          ([el, oxoCount], k) => atoms[order[k]].el === el && (oxo.get(order[k]) || 0) === oxoCount
        ) &&
        group.atoms.every((_, k) => valenceCount(order[k]) === group.valences.filter(v => v === k).length) &&
        group.bonds.every(([a, b, o]) => adj[order[a]].some(edge => edge.i === order[b] && edge.o === o)) &&
        skeletonBonds === group.bonds.length;
      if (fits) return group.name;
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
function nameHydrideGroup(group, valences, view, citation = null) {
  const { atoms } = view;
  if (valences.some(i => (atoms[i].q || 0) !== 0)) return null;
  const description = describeWithValences(group, valences, view, { asSubstituent: true });
  // A fused system or ring assembly as a polyvalent group is not provided (the reader takes the
  // atoms of a parent in locant order, which a fused system's letter locants do not follow).
  if (!description || description.suffix.kind || description.parent.assembly || description.parent.fused)
    return null;
  const hydrogenation = description.parent.hetero;
  if (hydrogenation?.partial || hydrogenation?.hydro?.length || hydrogenation?.added?.length) return null;
  // The free valences are on skeletal atoms of the parent.
  if (valences.some(i => !description.parentLocants.has(i))) return null;
  const located = description.attachmentLocants,
    locants = citation ? citation.map(k => located[k]) : located.slice().sort((a, b) => a - b),
    hydride = renderSubstitutiveName(description),
    substituted = description.prefixes.length > 0;
  if (!hydride || locants.some(loc => !Number.isInteger(loc))) return null;
  // P-29.6.2.3: methanediyl is methylene, substituted or not (clorometileno).
  if (description.parent.length === 1 && !description.parent.cyclic && valences.length === 2)
    return { name: hydride.slice(0, -'metano'.length) + 'metileno', substituted };
  if (description.parent.aromatic && description.parent.length === 6 && valences.length === 2) {
    const prefixes = hydride.slice(0, -'benzeno'.length);
    return { name: prefixes + (prefixes ? '-' : '') + locants.join(',') + '-fenileno', substituted };
  }
  const ending = VALENCE_ENDINGS[valences.length];
  return ending ? { name: hydride + '-' + locants.join(',') + '-' + ending, substituted } : null;
}
/* P-15.3.1.2: a composite central group, a central part with identical arms that join it to the
   units: etano-1,2-di-ilbis(oxi), oxibis(metileno), oxidi(4,1-fenileno), 1,4-fenilenobis(metileno).
   Each arm and the central part are simple groups; the arm locants are cited from the central part
   to the unit, the unit side taking the lower locant when there is a choice (oxidi(etano-2,1-di-il)).
   Of the possible divisions, the one with the largest arms. */
function nameCompositeCentral(central, units, view) {
  const { adj, atoms } = view,
    centralSet = new Set(central),
    froms = units.map(unit => unit.from);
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
    return arms.sort((a, b) => b.arm.size - a.arm.size);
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
    const armNames = chosen.map((arm, k) => nameArm([...arm.arm], froms[k], arm.inner, view));
    if (armNames.some(name => !name || name.name !== armNames[0].name)) continue;
    const coreName = nameSimpleCentral(
      core,
      chosen.map(arm => ({ from: arm.core })),
      view
    );
    if (!coreName) continue;
    // An arm of several groups is a compound group, multiplied by bis, tris… (P-16.9.2).
    return enclose(
      coreName.replace(/^\((.*)\)$/, '$1') +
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
   the central part as large as possible. {name, substituted, composite}, or null. */
function nameArm(arm, from, inner, view) {
  const simple = nameSimpleArm(arm, from, inner, view);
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
    const first = nameSimpleArm([...nearPart], near, inner, view),
      rest =
        first &&
        nameArm(
          arm.filter(atom => !nearPart.has(atom)),
          from,
          far,
          view
        );
    if (rest)
      return {
        name: first.name + rest.name,
        substituted: first.substituted || rest.substituted,
        composite: true
      };
  }
  return null;
}
/* An arm made of one group of MULTIPLYING_GROUPS or one parent hydride, numbered from the unit
   side (from), its locants cited from the central part (inner). */
function nameSimpleArm(arm, from, inner, view) {
  const name = matchMultiplyingGroup(arm, [{ from }, { from: inner }], view);
  if (name) return { name, substituted: false };
  return nameHydrideGroup(arm, [from, inner], view, [1, 0]);
}
/* P-16.3.4, P-16.3.6: di, tri… before a simple group, enclosed when it has locants (di(4,1-fenileno));
   bis, tris… before a substituted group or a mononuclear one that also forms chains (bis(oxi),
   bis(metileno)). */
const CHAIN_FORMING_GROUPS = new Set([
  'oxi',
  'sulfanodi-il',
  'azanodi-il',
  'metileno',
  'sulfinil',
  'sulfonil'
]);
function multipliedGroupName(name, count, substituted) {
  if (substituted || CHAIN_FORMING_GROUPS.has(name)) return IUPAC_COMPLEX_MULTIPLIERS[count] + enclose(name);
  return IUPAC_MULTIPLIERS[count] + (/[\d()[\]{}]/.test(name) ? enclose(name) : name);
}
function nameSimpleCentral(central, units, view) {
  if (matchMultiplyingGroup(central, units, view)) return matchMultiplyingGroup(central, units, view);
  const group = nameHydrideGroup(
    central,
    units.map(unit => unit.from),
    view
  );
  return group && enclose(group.name);
}
function nameCentralGroup(central, units, view) {
  return nameSimpleCentral(central, units, view) || nameCompositeCentral(central, units, view);
}
/* A polyvalent group (P-29.6, P-71.2): the atoms `group` with one free valence at each atom of
   `valences`, named as a central group (metileno, 1,4-fenileno, etano-1,2-di-il), without
   enclosing marks: {name, composite}, composite when it only has a composite name
   (oxidi(etano-2,1-di-il)); null if it has no name here. */
export function namePolyvalentGroup(group, valences, view) {
  const units = valences.map(from => ({ from })),
    unenclosed = name => name.replace(/^[([{](.*)[)\]}]$/, '$1');
  const simple = nameSimpleCentral(group, units, view);
  if (simple) return { name: unenclosed(simple), composite: false };
  const composite = nameCompositeCentral(group, units, view);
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
function multiplicativeStereodescriptors(view, named, central, units) {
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
      describeWithValences(
        central,
        units.map(unit => unit.from),
        view,
        { asSubstituent: true }
      )?.parentLocants ?? new Map();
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
function describeUnit(unit, view) {
  const description = describeWithValences([...unit.side], [unit.root], view);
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
  if (substituted) return IUPAC_COMPLEX_MULTIPLIERS[count] + enclose(unitName);
  return IUPAC_MULTIPLIERS[count] + (/\d/.test(unitName) ? enclose(unitName) : unitName);
}
export function nameMultiplicative(view) {
  const partitions = multiplicativePartitions(view);
  if (!partitions.length) return null;
  const analysis = analyzeCharacteristicGroups(view);
  if (!analysis) return null;
  const { kind, centers = [] } = analysis.principal;
  // P-15.3.0, P-44: the identical units are the parent hydride itself, the one substitutive
  // nomenclature would choose (4-oxoheptanedioic acid, not 3,3′-carbonyldipropanoic acid).
  const parentAtoms = substitutiveParentAtoms(view, analysis);
  if (!parentAtoms) return null;
  for (const { units, central } of partitions) {
    // No principal group on the central group; a carbon of it bonded to an amine nitrogen of a
    // unit is that nitrogen's substituent (N1,N1′-methylenedi(benzene-1,4-diamine)).
    const unitNitrogen = center =>
      (analysis.principal.amineGroups ?? []).some(
        group => group.roots.includes(center) && units.some(unit => unit.side.has(group.nitrogen))
      );
    if (centers.some(center => central.includes(center) && !unitNitrogen(center))) continue;
    if (!units.some(unit => parentAtoms.every(atom => unit.side.has(atom)))) continue;
    const named = units.map(unit => describeUnit(unit, view));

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
    if (suffixClass(first.description.suffix.kind) !== suffixClass(kind)) continue;
    if (!kind && !first.description.parent.cyclic) continue;
    const centralName = nameCentralGroup(central, units, view);
    if (!centralName) continue;
    const stereo = multiplicativeStereodescriptors(view, named, central, units);
    if (!stereo) continue;
    const acid = first.name.startsWith('ácido '),
      unitName = acid ? first.name.slice('ácido '.length) : first.name,
      { parent, suffix } = first.description,
      // P-14.3.4.1: a mononuclear unit takes no locant, unless its suffix has a substitutable
      // nitrogen to tell the carbon from (oxydimethanol, 1,1′-oxydimethanamine).
      omitLocants =
        parent.length === 1 && !parent.cyclic && !IUPAC_N_SUBSTITUTABLE_SUFFIX_KINDS.includes(suffix.kind),
      // P-15.3.2.2: a free valence on a suffix nitrogen has an N locant (N,N′-, N1,N1′-).
      locants = omitLocants
        ? ''
        : units.map((_, k) => citeLocant(first.locant) + '′'.repeat(k)).join(',') + '-';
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
        first.description.prefixes.length > 0 || first.description.suffix.nitrogenPrefixes.length > 0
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
/* The structure of a central group's name and its free valences (graph atom per valence). */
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
    return { graph: g, valences: group.valences.map(k => skeleton[k]) };
  }
  const composite = readCompositeCentral(text, parseName);
  if (composite !== undefined) return composite;
  // P-29.6.2.3: a substituted methylene (clorometileno).
  if (text.endsWith('metileno') && text !== 'metileno') {
    const graph = parseName(text.slice(0, -'metileno'.length) + 'metano');
    return graph ? { graph, valences: [0, 0] } : null;
  }
  const phenylene = /^(.*?)-?(\d+),(\d+)-fenileno$/.exec(text);
  const hydride = phenylene
    ? { name: phenylene[1] + 'benzeno', locants: [+phenylene[2], +phenylene[3]] }
    : (() => {
        const match = /^(.+)-(\d+(?:,\d+)*)-(di|tri|tetra)-il$/.exec(text);
        if (!match) return null;
        const locants = match[2].split(',').map(Number),
          count = { di: 2, tri: 3, tetra: 4 }[match[3]];
        return locants.length === count ? { name: match[1], locants } : null;
      })();
  if (!hydride) return null;
  const graph = parseName(hydride.name);
  // The atoms of a parent hydride come first, in locant order (graph-builder.js).
  if (!graph || hydride.locants.some(loc => loc < 1 || loc > graph.atoms.length)) return null;
  return { graph, valences: hydride.locants.map(loc => loc - 1) };
}
/* P-15.3.1.2: a composite central group, "<central part><bis|di…>(<arm>)": the central part with
   one arm on each free valence, joined through the arm's first locant; the arms' second locants are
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
        arm = core && core.valences.length === count && buildArm(armText, parseName);
      if (!arm || arm.valences.length !== 2) continue;
      const graph = { atoms: [...core.graph.atoms], bonds: [...core.graph.bonds] },
        valences = [];
      for (const coreValence of core.valences) {
        const offset = appendGraph(graph, arm.graph);
        graph.bonds.push({ a: coreValence, b: offset + arm.valences[0], o: 1 });
        valences.push(offset + arm.valences[1]);
      }
      return { graph, valences };
    }
  }
  return undefined;
}
/* An arm of a composite central group: one group, or a sequence of groups cited from the central
   part to the unit (4,1-fenilenooxi), each joined to the next through its second free valence.
   {graph, valences: [central side, unit side]}, or null. */
function buildArm(text, parseName) {
  const whole = buildCentralGroup(text, parseName);
  if (whole?.valences.length === 2) return whole;
  for (let cut = 1; cut < text.length; cut++) {
    const first = buildCentralGroup(text.slice(0, cut), parseName);
    if (first?.valences.length !== 2) continue;
    const rest = buildArm(text.slice(cut), parseName);
    if (!rest) continue;
    const graph = { atoms: [...first.graph.atoms], bonds: [...first.graph.bonds] },
      offset = appendGraph(graph, rest.graph);
    graph.bonds.push({ a: first.valences[1], b: offset + rest.valences[0], o: 1 });
    return { graph, valences: [first.valences[0], offset + rest.valences[1]] };
  }
  return null;
}
/* Appends copies of the atoms and bonds of `part` to `graph` (parsed graphs may be shared, and
   identical units must not share atom objects); returns the offset of its atoms. */
function appendGraph(graph, part) {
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
function suffixNitrogen(unit, at) {
  const bonds = atom => unit.bonds.filter(bond => bond.a === atom || bond.b === atom),
    other = (bond, atom) => (bond.a === atom ? bond.b : bond.a);
  const candidates = unit.atoms.flatMap((atom, i) => {
    if (atom.el !== 'N' || (atom.q || 0) !== 0) return [];
    const own = bonds(i);
    if (own.reduce((sum, bond) => sum + bond.o, 0) >= 3 || own.some(bond => bond.o !== 1)) return [];
    const carbons = own.map(bond => other(bond, i)).filter(j => unit.atoms[j].el === 'C');
    if (at === null) return carbons.length ? [i] : [];
    return carbons.includes(at - 1) ? [i] : [];
  });
  return candidates.length === 1 ? candidates[0] : null;
}
/* "<locants>-<central group><di|bis…><unit>", the inverse of nameMultiplicative. parseName reads
   a complete name (parseIUPACName). Returns undefined when the name does not have this form. */
export function readMultiplicativeName({ s, stereo }, parseName) {
  // The locants of the free valences, primed for the second unit onwards; none on mononuclear
  // units (oxydimethanol), which have one carbon.
  // P-15.3.2.2: N locants for free valences on a suffix nitrogen of the units (N,N′-, N1,N1′-).
  const head = /^(\d+|n[0-9⁰¹²³⁴⁵⁶⁷⁸⁹]*)((?:,(?:\d+|n[0-9⁰¹²³⁴⁵⁶⁷⁸⁹]*)′+)+)-/.exec(s);
  let locant = 1,
    nitrogen = null,
    count = null,
    rest = s;
  if (head) {
    const primes = head[2].split(',').slice(1);
    if (primes.some((text, k) => text !== head[1] + '′'.repeat(k + 1))) return undefined;
    if (head[1].startsWith('n')) nitrogen = readNitrogenLocant(head[1]).at;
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
  const multiplier = MULTIPLIER_WORDS.filter(
    entry => (count === null || entry.count === count) && rest.startsWith(entry.word)
  ).sort((a, b) => b.word.length - a.word.length)[0];
  if (!multiplier) return undefined;
  count = multiplier.count;
  rest = rest.slice(multiplier.word.length);
  let unitText = rest;
  if (multiplier.enclosed || /^[([{]/.test(rest)) {
    const enclosedUnit = readEnclosed(rest);
    if (!enclosedUnit || enclosedUnit.rest) return null;
    unitText = enclosedUnit.inner;
  }
  const central = buildCentralGroup(centralText, parseName);
  if (!central || central.valences.length !== count) return null;
  const graph = { atoms: [], bonds: [] },
    offsets = [];
  appendGraph(graph, central.graph);
  for (let k = 0; k < count; k++) {
    const unit = parseName(unitText);
    if (!unit || locant > unit.atoms.length) return null;
    const attachment = head?.[1].startsWith('n') ? suffixNitrogen(unit, nitrogen) : locant - 1;
    if (attachment === null) return null;
    const offset = appendGraph(graph, unit);
    offsets.push(offset);
    // The atoms of a parent hydride come first, in locant order (graph-builder.js).
    graph.bonds.push({ a: central.valences[k], b: offset + attachment, o: 1 });
  }
  if (!stereo.length && !centralStereo.length) return graph;
  // P-93.5: the descriptors of the units (primed locants for the second unit onwards) and of the
  // central group, on the parent hydride atoms, which come first in locant order.
  const located = (base, { loc, kind }) =>
    ['R', 'S', 'r', 's'].includes(kind)
      ? { kind, center: base + loc - 1 }
      : { kind, bond: [base + loc - 1, base + loc] };
  const items = [];
  for (const descriptor of stereo) {
    const unit = descriptor.primes ?? 0;
    if (descriptor.loc === null || unit >= count) return null;
    items.push(located(offsets[unit], descriptor));
  }
  for (const descriptor of centralStereo) items.push(located(0, descriptor));
  const numbered = {
    atoms: graph.atoms.map((atom, id) => ({ ...atom, id })),
    bonds: graph.bonds.map(bond => ({ ...bond }))
  };
  return applyIUPACStereo(numbered, [], 0, false, items);
}
