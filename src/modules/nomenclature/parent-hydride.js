import { MONONUCLEAR_PARENT_STEMS } from './lexicon.js';
import { HETERO_CHAIN_PARENTS, ringSystemBondLocant } from './lexicon.js';
import { compareNumberingKeys } from './locants.js';
import {
  azidoAtoms,
  collectSubstituentAtoms,
  hydrazineAttachment,
  hydrazineParentAtoms,
  skeletalRingHeteroatoms
} from './perception.js';
import { takesRingDoubleBond } from './ring-matching.js';
import {
  ASSEMBLY_MAX_UNITS,
  assemblyLocant,
  assemblyNumberings,
  assemblySequences,
  assemblyComponent,
  blockedPositions,
  componentIndicatedPositions,
  fewestIndicated
} from './ring-assemblies.js';
import { isBenzeneRing, perceiveRings } from './ring-perception.js';
import {
  HANTZSCH_ELEMENTS,
  classifyHeteromonocycle,
  heteromonocycleHydrideName,
  heteromonocycleNumberingKey
} from './heteromonocycles.js';
import { suffixForm } from './suffixes.js';
import { perceiveFusedSystem } from './fused-rings.js';
import { perceiveNamedRingSystem, replacementKey } from './ring-system-hydrides.js';
/* P-44: selection of the parent hydride for substitutive names. */
/* P-44.2.1 (a)–(c), (f), (g): the heteroatom criteria for the seniority of rings, as a key to
   maximize: a heterocycle; one with nitrogen; one with the earliest heteroatom of
   F > Cl > Br > I > O > S > Se > Te > P…; then (after the number of rings and of skeletal atoms,
   compared by the caller) more heteroatoms, and more of each in the order
   F > Cl > Br > I > O > S > Se > Te > N > P… */
const HETEROATOM_SENIORITY_C = [
  'F',
  'Cl',
  'Br',
  'I',
  'O',
  'S',
  'Se',
  'Te',
  'P',
  'As',
  'Sb',
  'Bi',
  'Si',
  'Ge',
  'Sn',
  'Pb',
  'B'
];
const HETEROATOM_SENIORITY_G = [
  'F',
  'Cl',
  'Br',
  'I',
  'O',
  'S',
  'Se',
  'Te',
  'N',
  'P',
  'As',
  'Sb',
  'Bi',
  'Si',
  'Ge',
  'Sn',
  'Pb',
  'B'
];
function ringHeteroatomKey(ringAtoms, atoms) {
  const elements = ringAtoms.map(i => atoms[i].el).filter(el => el !== 'C'),
    earliest = HETEROATOM_SENIORITY_C.findIndex(el => elements.includes(el));
  return {
    first: [
      elements.length ? 1 : 0,
      elements.includes('N') ? 1 : 0,
      earliest < 0 ? 0 : HETEROATOM_SENIORITY_C.length - earliest
    ],
    last: [elements.length, ...HETEROATOM_SENIORITY_G.map(el => elements.filter(e => e === el).length)]
  };
}
function carbonSkeleton(view, carbons) {
  const { edges } = view,
    cset = new Set(carbons),
    cadj = new Map(carbons.map(i => [i, []])),
    cedges = [];
  for (const e of edges)
    if (cset.has(e.a) && cset.has(e.c)) {
      cadj.get(e.a).push({ i: e.c, o: e.o });
      cadj.get(e.c).push({ i: e.a, o: e.o });
      cedges.push(e);
    }
  return { cs: carbons, cset, cadj, cedges };
}
/* Chooses the carbon skeleton of the parent and decides between a ring and a chain parent.
   For a ring parent the ring path is returned; for a chain parent, the carbon tree in which the
   chain is then chosen by selectParentChain. Returns null when the structure needs a parent
   hydride not provided here (fused or bridged rings, ring assemblies, several rings without a
   principal group). */
/* A heteromonocycle of the parent (P-22.2): saturated or mancude, the atoms with indicated
   hydrogen, and its name in its own numbering (to tell identical rings of an assembly); or null. */
function classifyRing(ring, cadj, atoms) {
  const orders = ring.map(
      (atom, k) => cadj.get(atom).find(edge => edge.i === ring[(k + 1) % ring.length])?.o ?? 0
    ),
    kind = classifyHeteromonocycle(
      ring.map(atom => atoms[atom].el),
      orders
    );
  if (!kind) return null;
  // A partially hydrogenated ring (P-31.2): its C and N atoms without ring double bond; the
  // indicated hydrogen and hydro prefixes depend on the numbering (numbering.js).
  if (kind.partial)
    return { mancude: true, partial: ring.filter((_, k) => kind.partial[k]), indicatedAtoms: [], name: null };
  const indicatedAtoms = ring.filter((_, k) => kind.indicated[k]);
  const numbering = ringNumberings(ring)
    .map(path => ({
      path,
      key: heteromonocycleNumberingKey(
        path.map(atom => atoms[atom].el),
        path.map(atom => indicatedAtoms.includes(atom))
      )
    }))
    .reduce((low, item) => (compareNumberingKeys(item.key, low.key) < 0 ? item : low)).path;
  const name = heteromonocycleHydrideName(
    numbering.map(atom => atoms[atom].el),
    numbering.map(atom => indicatedAtoms.includes(atom)),
    kind.mancude
  );
  return name && { mancude: kind.mancude, indicatedAtoms, name: name.base + name.vowel };
}
/* The parent hydride (P-44) and the description of the skeleton it is chosen from. The candidates
   are the rings and ring assemblies of the carbon skeleton (with its ring heteroatoms) and the
   chains of its ring-free trees, compared by parentCandidateKey. Candidates that tie on every
   criterion are told apart by the numbering of each (P-45.2.2, P-45.2.3; selectNumberedParent in
   substitutive.js): tieIndex chooses one of them, and parent.ties gives their number. With
   `containing`, only the candidates that contain that atom (a substituent group's parent hydride
   bears its free valence, P-29.1). Returns
   null when the senior candidate is a hydride not provided here (fused, bridged or spiro systems,
   ring assemblies of more than two rings). */
export function selectParentSkeleton(view, groups, principal, { tieIndex = 0, containing = null } = {}) {
  const { atoms, adj } = view,
    allCs = [...view.carbons, ...skeletalRingHeteroatoms(view)],
    { nitriles, hydrazides } = groups,
    { kind, attachedGroups, amides, amineGroups = [] } = principal;
  let { centers } = principal;
  // P-73.1.1.1: an acyclic heteroatom cation is a mononuclear parent (trimetilsulfânio).
  if (kind === 'ium' && centers.length === 1 && !groups.cyclicAtoms.has(centers[0]))
    return mononuclearParent(view, centers[0], containing);
  // P-67.1.1: the phosphorus of a phosphonic acid is the parent of a functional parent name. With
  // several, each is a candidate (the identical units of a multiplicative name, P-15.3).
  if (kind === 'phosphonicAcid') {
    const parent = mononuclearParent(view, centers[Math.min(tieIndex, centers.length - 1)], containing);
    return parent && { ...parent, ties: centers.length };
  }
  // P-44.1.2: without a principal characteristic group, a hydrazine or diazene is the parent,
  // nitrogen being the senior atom, unless a ring has nitrogen (P-44.1.2.2: a ring is senior to a
  // chain with the same senior atom, 3-hidrazinilpiridina).
  if (!kind) {
    const chain = heteroChainParent(view, groups, containing);
    if (chain !== undefined) return chain;
    const mononuclear = seniorMononuclearAtoms(view, groups);
    if (mononuclear !== undefined) {
      if (!mononuclear) return null;
      const parent = mononuclearParent(
        view,
        mononuclear[Math.min(tieIndex, mononuclear.length - 1)],
        containing
      );
      return parent && { ...parent, ties: mononuclear.length };
    }
  }
  // P-44.1.1, P-44.1.2: a hydrazine that bears every principal group, by the attached suffixes
  // (P-65.2.1.2, P-68.3.1.2.4: ácido hidrazinacarboxílico, hidrazinacarboxamida), is the parent:
  // it has the most principal groups, and nitrogen is senior to carbon.
  const hydrazine = hydrazineParentAtoms(view);
  if (
    kind &&
    hydrazine &&
    centers.length &&
    centers.every(center => hydrazineAttachment(view, hydrazine, center) !== null)
  )
    return heteroChainParent(view, groups, containing) ?? null;
  // Carbon atoms that belong to the suffix or to its N-prefixes, or are cited as cyano: never part
  // of the parent.
  const auxiliaryCarbons = new Set([
    ...(kind === 'nitrile' ? [] : nitriles.map(group => group.c)),
    ...attachedGroups.map(group => group.carbon),
    // P-72.2.2.2.1: beside the anion of an acid, its neutral acid groups are carboxy prefixes; so
    // they are beside a cation or an amine oxide (P-62.5), senior to them.
    ...(principal.charge || principal.oxide
      ? groups.carbonyls
          .filter(group => (group.isAcid || group.isPeroxyAcid) && !group.charge)
          .map(group => group.c)
      : [])
  ]);
  // The N-substituents of the hydrazide groups (P-66.3.3), as for amides below.
  if (kind === 'hydrazide')
    for (const group of hydrazides.filter(item => centers.includes(item.carbonyl)))
      for (const [roots, nitrogen] of [
        [group.proximalNSubRoots, group.nitrogen],
        [group.terminalNSubRoots, group.terminalNitrogen]
      ])
        for (const root of roots) {
          const side = collectSubstituentAtoms(root, new Set([nitrogen]), adj, atoms);
          if (!side.some(i => centers.includes(i))) for (const i of side) auxiliaryCarbons.add(i);
        }
  if (kind === 'amide')
    for (const amide of amides.filter(item => centers.includes(item.c))) {
      const nitrogen = amide.nSingle[0];
      // An N-substituent that holds another principal amide group (N-acetylacetamide) is itself
      // a candidate parent.
      for (const edge of adj[nitrogen])
        if (edge.i !== amide.c && atoms[edge.i].el === 'C') {
          const side = collectSubstituentAtoms(edge.i, new Set([nitrogen]), adj, atoms);
          if (!side.some(i => centers.includes(i))) for (const i of side) auxiliaryCarbons.add(i);
        }
    }
  const whole = carbonSkeleton(
    view,
    allCs.filter(i => !auxiliaryCarbons.has(i))
  );
  const attachable = Boolean(suffixForm(kind)?.attachedForm);
  // P-45.2.1: the prefixes on the nitrogen atoms of the suffix groups at an atom count too.
  const nitrogenPrefixesAt = atom =>
    amineGroups
      .filter(group => group.roots.includes(atom))
      .reduce((sum, group) => sum + group.roots.length - 1, 0) +
    (kind === 'amide' && centers.includes(atom)
      ? amides
          .filter(amide => amide.c === atom)
          .reduce(
            (sum, amide) =>
              sum + adj[amide.nSingle[0]].filter(edge => edge.i !== atom && atoms[edge.i].el === 'C').length,
            0
          )
      : 0) +
    (kind === 'hydrazide'
      ? hydrazides
          .filter(group => group.carbonyl === atom)
          .reduce((sum, group) => sum + group.proximalNSubRoots.length + group.terminalNSubRoots.length, 0)
      : 0);
  const candidates = parentCandidates(view, whole, centers, attachable, nitrogenPrefixesAt).filter(
    candidate => containing === null || candidate.atoms.includes(containing)
  );
  if (!candidates.length) return null;
  const ties = candidates.filter(candidate => !compareKeys(candidate.key, candidates[0].key)),
    pick = ties[tieIndex];
  if (!pick || pick.unsupported) return null;
  // The parent is in one connected part of the skeleton; the others are substituents.
  const component = connectedPart(pick.atoms, whole.cadj);
  const { cs, cset, cadj, cedges } = carbonSkeleton(
    view,
    whole.cs.filter(i => component.has(i))
  );
  const { ringAtoms } = perceiveRings(cset, adj);
  const heldBy = ring =>
    centers.filter(c => ring.includes(c) || (attachable && adj[c].some(e => ring.includes(e.i))));
  const principalCycle = pick.rings?.[0] ?? null;
  if (pick.rings || pick.fused || pick.system || pick.assembly) centers = heldBy(pick.atoms);
  else centers = centers.filter(center => pick.tree.has(center));
  const ringCore = pick.tree ? [] : pick.atoms.slice();
  let aromatic = principalCycle
    ? isBenzeneRing(principalCycle, adj, atoms)
    : Boolean(pick.assembly) && pick.assembly.units[0].type === 'benzene';
  let parentPath = null,
    isCycle = false,
    sideRingCore = null,
    pathCs = null;
  let hetero = null;
  if (pick.assembly) {
    // P-28: the components in the order of the sequence, each in one of its own numberings; the
    // numbering is then chosen among those the assembly admits (parentNumberings).
    isCycle = true;
    parentPath = pick.assembly.units.flatMap(unit => unit.numberings[0]);
  } else if (principalCycle) {
    isCycle = true;
    parentPath = principalCycle.slice();
  } else if (pick.fused) {
    // P-25: a fused system, numbered by its template (fused-rings.js); the numbering is chosen
    // among the template's isomorphisms (parentNumberings).
    isCycle = true;
    parentPath = pick.fused.numberings[0].slice();
  } else if (pick.system) {
    // P-23, P-24: a von Baeyer or spiro system, numbered by its descriptor and heteroatoms; the
    // numbering is chosen among those its rules admit (parentNumberings).
    isCycle = true;
    parentPath = pick.system.numberings[0].slice();
  } else {
    if (ringAtoms.size) {
      sideRingCore = [...ringAtoms];
      aromatic = false;
    }
    isCycle = false;
    // The parent chain is chosen in the ring-free carbon tree of the candidate; carbons reached only
    // through a ring belong to the ring substituent.
    pathCs = [...pick.tree];
    // The chain is chosen in a tree: carbons forming a ring here cannot be part of a chain.
    const pathSet = new Set(pathCs),
      pathEdges = cedges.filter(e => pathSet.has(e.a) && pathSet.has(e.c));
    if (pathEdges.length !== pathCs.length - 1) return null;
  }
  // The rings outside a ring parent are substituents too: their atoms, a ring heteroatom with the
  // free valence included (piperidin-1-il on benzene), are named as ring groups.
  if (isCycle) {
    const own = new Set(parentPath),
      side = [...ringAtoms].filter(atom => !own.has(atom));
    sideRingCore = side.length ? side : null;
  }
  // P-22.2: a ring parent with heteroatoms is a heteromonocycle, saturated or mancude; for a
  // mancude ring, the atoms that carry indicated hydrogen.
  if (principalCycle && principalCycle.some(atom => atoms[atom].el !== 'C')) {
    const kind = classifyRing(principalCycle, cadj, atoms);
    if (!kind) return null;
    hetero = {
      mancude: kind.mancude,
      elementOf: new Map(principalCycle.map(atom => [atom, atoms[atom].el])),
      indicated: new Set(kind.indicatedAtoms),
      partial: kind.partial ? new Set(kind.partial) : null
    };
  }
  const parent = {
    ties: ties.length,
    skeleton: { allCs, cs, cset, cadj, cedges },
    hetero,
    ringAtoms,
    ringCore,
    isCycle,
    aromatic,
    assembly: pick.assembly ?? null,
    fused: pick.fused ?? null,
    system: pick.system ?? null,
    sideRingCore,
    parentPath,
    pathCs
  };
  principal.centers = centers;
  return parent;
}
/* ---------------------------------------------------------------- candidates (P-44, P-45.2.1) */

/* The multiple bonds and double bonds of a monocycle; benzene counts three of each. */
function ringUnsaturation(cycle, cadj, adj, atoms) {
  if (isBenzeneRing(cycle, adj, atoms)) return [3, 3];
  let multiple = 0,
    doubles = 0;
  cycle.forEach((atom, k) => {
    const order = cadj.get(atom).find(edge => edge.i === cycle[(k + 1) % cycle.length])?.o ?? 1;
    if (order > 1) multiple++;
    if (order > 1 && order < 2.75) doubles++;
  });
  return [multiple, doubles];
}
/* ---------------------------------------------------------------- ring assemblies (P-28) */

/* A ring or ring system as a component of a ring assembly (ring-assemblies.js): its atoms, its
   own numberings and locants, its bonds by position, and `key`, the name of the parent hydride
   it is (identical components have the same key). A mancude component (benzene, a mancude
   heteromonocycle, a fused system) is told from a saturated one with the same skeleton; its
   indicated hydrogen depends on the junctions (assemblyIndicatedAtoms). `nameable` is false for
   a component whose assemblies are not provided here: an unsaturated carbocycle other than
   benzene, a von Baeyer or spiro system with multiple bonds or skeletal replacement (P-28.4). */
/* P-31.2.3.3.5: the mancude parent of a component of a hydrogenated assembly. */
const BENZENE_PARENT = Object.freeze({
  key: 'benzene',
  description: { type: 'benzene', size: 6 },
  unit: { type: 'benzene', mancude: true }
});
function ringBondPositions(size) {
  return Array.from({ length: size }, (_, k) => [k, (k + 1) % size]);
}
function monocycleUnit(cycle, cadj, adj, atoms, multiple, doubles) {
  const size = cycle.length,
    elements = cycle.map(atom => atoms[atom].el),
    unit = {
      atoms: new Set(cycle),
      size,
      rings: 1,
      multiple,
      doubles,
      numberings: ringNumberings(cycle),
      locantOf: k => k + 1,
      bonds: ringBondPositions(size)
    };
  // P-28.4: a heteromonocycle of more than ten members is named by skeletal replacement; in an
  // assembly it is the cycloalkane, its heteroatoms cited by "a" prefixes in front of the
  // assembly name, and need not be the same in each component (3′-oxa-2-tia-1,1′-bi(…)).
  const replaced = size > 10 && elements.every(el => el === 'C' || HANTZSCH_ELEMENTS.includes(el));
  if (elements.every(el => el === 'C') || replaced) {
    if (isBenzeneRing(cycle, adj, atoms))
      return {
        ...unit,
        type: 'benzene',
        key: 'benzene',
        skeletonKey: 'ring:' + size,
        mancude: true,
        nameable: true,
        description: { type: 'benzene', size },
        hydrogenationParent: BENZENE_PARENT
      };
    return {
      ...unit,
      type: 'monocycle',
      key: 'ring:' + size + (multiple ? ':' + multiple + ':' + doubles : ''),
      skeletonKey: 'ring:' + size + (replaced ? ':' + elements.join('') : ''),
      mancude: false,
      nameable: multiple === 0,
      replacement: true,
      description: { type: 'monocycle', size },
      // P-31.2.3.3.5.1 (a): a six-membered carbocycle in an assembly with a benzene ring.
      hydrogenationParent: size === 6 && !replaced ? BENZENE_PARENT : null
    };
  }
  // P-22.2: a heteromonocycle keeps the numbering of its heteroatoms; its indicated hydrogen comes
  // after the junctions (P-28.2.3).
  const keyed = unit.numberings.map(path => ({
      path,
      key: heteromonocycleNumberingKey(
        path.map(atom => atoms[atom].el),
        path.map(() => false)
      )
    })),
    best = keyed.reduce((low, item) => (compareNumberingKeys(item.key, low.key) < 0 ? item : low)).key,
    numberings = keyed.filter(item => !compareNumberingKeys(item.key, best)).map(item => item.path),
    ordered = numberings[0].map(atom => atoms[atom].el),
    mancude = multiple > 0,
    name =
      multiple === doubles &&
      heteromonocycleHydrideName(
        ordered,
        ordered.map(() => false),
        mancude
      ),
    // P-31.2.3.3.5.1 (b): the mancude heteromonocycle, as a component of a hydrogenated assembly.
    mancudeName = heteromonocycleHydrideName(
      ordered,
      ordered.map(() => false),
      true
    );
  return {
    ...unit,
    numberings,
    type: 'heteromonocycle',
    key: name ? 'hetero:' + name.base + name.vowel : 'hetero:' + ordered.join('') + ':' + multiple,
    skeletonKey: 'hetero:' + ordered.join(''),
    mancude,
    nameable: Boolean(name),
    description: { type: 'heteromonocycle', size, elements: ordered, mancude },
    hydrogenationParent: mancudeName && {
      key: 'hetero:' + mancudeName.base + mancudeName.vowel,
      description: { type: 'heteromonocycle', size, elements: ordered, mancude: true },
      unit: { type: 'heteromonocycle', mancude: true }
    }
  };
}
function fusedUnit(members, rings, fused) {
  const { template } = fused;
  return {
    atoms: new Set(members),
    size: members.length,
    rings,
    multiple: fused.multiple,
    doubles: fused.doubles,
    numberings: fused.numberings,
    locantOf: k => template.locants[k],
    bonds: template.bonds,
    type: 'fused',
    key: 'fused:' + template.name,
    skeletonKey: 'fused:' + template.name,
    mancude: true,
    nameable: true,
    description: { type: 'fused', name: template.name },
    hydrogenationParent: {
      key: 'fused:' + template.name,
      description: { type: 'fused', name: template.name },
      unit: {}
    }
  };
}
/* P-28.4: a von Baeyer or spiro system is a component by its hydrocarbon skeleton (numbered
   without its heteroatoms), its heteroatoms cited by "a" prefixes in front of the assembly name. */
function namedSystemUnit(members, rings, named, skeleton) {
  return {
    atoms: new Set(members),
    size: members.length,
    rings,
    multiple: named.multiple,
    doubles: named.doubles,
    numberings: skeleton.numberings,
    locantOf: k => k + 1,
    bonds: skeleton.bonds,
    type: 'system',
    key: 'system:' + skeleton.stem + (named.multiple ? ':' + named.multiple : ''),
    skeletonKey: 'system:' + skeleton.stem,
    mancude: false,
    nameable: named.multiple === 0,
    replacement: true,
    description: { type: 'system', stem: skeleton.stem, replacement: '' }
  };
}
/* P-28.2.3: the atoms of a mancude component that carry indicated hydrogen in an assembly, its
   junction atoms being `junctionAtoms` (an atom may be repeated); [] for a saturated component;
   null when its saturated atoms are not the fewest it can have (hydro prefixes, not provided). */
function assemblyIndicatedAtoms(unit, junctionAtoms, cadj, atoms) {
  if (!unit.mancude) return [];
  const inside = atom => cadj.get(atom).filter(edge => unit.atoms.has(edge.i)),
    hasDouble = atom => inside(atom).some(edge => edge.o === 2),
    list = [...unit.atoms],
    able = list.filter(atom => hasDouble(atom) || takesRingDoubleBond(atoms[atom].el, inside(atom).length)),
    counts = new Map();
  for (const atom of junctionAtoms) counts.set(atom, (counts.get(atom) ?? 0) + 1);
  if (list.some(atom => inside(atom).some(edge => edge.o !== 1 && edge.o !== 2))) return null;
  return componentIndicatedPositions(
    {
      able,
      neighbors: atom => inside(atom).map(edge => edge.i),
      element: atom => atoms[atom].el,
      ringBonds: atom => inside(atom).length
    },
    able.filter(atom => !hasDouble(atom)),
    counts
  );
}
/* P-28.1, P-28.6: the ring assemblies of the skeleton, each an unbranched sequence of two to six
   components of the same skeleton joined by single bonds (ring-assemblies.js), as
   {atoms, units, junctions: [[{unit, atom}, {unit, atom}]], indicatedAtoms, saturated,
   replacedAtoms, rings, multiple, doubles, supported}. Identical components form the assembly
   itself, their indicated hydrogen following from the junctions (P-28.2.3); components
   hydrogenated otherwise form a hydrogenated assembly (hydrogenatedAssembly). An assembly is not
   supported when its components are not named here, or when more than six of them are joined
   (P-28.5: phane nomenclature). */
function assemblyCandidates(units, skeleton, atoms) {
  const { cadj, cedges } = skeleton,
    unitOf = new Map();
  units.forEach((unit, u) => unit.atoms.forEach(atom => unitOf.set(atom, u)));
  const junctionBonds = cedges
    .filter(
      edge =>
        edge.o === 1 && unitOf.has(edge.a) && unitOf.has(edge.c) && unitOf.get(edge.a) !== unitOf.get(edge.c)
    )
    .map(edge => [edge.a, edge.c]);
  const result = [],
    seen = new Set(),
    describe = sequence => {
      const members = sequence.units.map(u => units[u]);
      return {
        members,
        junctions: sequence.junctions.map(([a, b]) => [
          { unit: sequence.units.indexOf(unitOf.get(a)), atom: a },
          { unit: sequence.units.indexOf(unitOf.get(b)), atom: b }
        ]),
        junctionAtoms: sequence.junctions.flat(),
        atomsOf: members.flatMap(unit => [...unit.atoms]),
        totals: {
          rings: members.reduce((sum, unit) => sum + unit.rings, 0),
          multiple: members.reduce((sum, unit) => sum + unit.multiple, 0),
          doubles: members.reduce((sum, unit) => sum + unit.doubles, 0)
        }
      };
    };
  for (const sequence of assemblySequences(units, junctionBonds)) {
    const { members, junctions, junctionAtoms, atomsOf, totals } = describe(sequence),
      indicated = members.map(unit =>
        unit.nameable
          ? assemblyIndicatedAtoms(
              unit,
              junctionAtoms.filter(atom => unit.atoms.has(atom)),
              cadj,
              atoms
            )
          : null
      ),
      valid = indicated.every(Boolean);
    // Components hydrogenated otherwise than the junctions require form a hydrogenated assembly.
    if (!valid && members.every(unit => unit.hydrogenationParent)) continue;
    const indicatedAtoms = new Set(valid ? indicated.flat() : []),
      // P-28.4: the heteroatoms named by "a" prefixes.
      replacedAtoms = new Map(
        members[0].replacement
          ? atomsOf.filter(atom => atoms[atom].el !== 'C').map(atom => [atom, atoms[atom].el])
          : []
      ),
      numbered =
        valid &&
        assemblyNumberings({
          units: members,
          junctions,
          locantOf: members[0].locantOf,
          indicatedAtoms,
          replacedAtoms
        });
    seen.add(sequence.units.join());
    result.push({
      atoms: atomsOf,
      units: members,
      junctions,
      indicatedAtoms,
      saturated: null,
      replacedAtoms,
      ...totals,
      supported: Boolean(numbered) && sequence.componentSize <= ASSEMBLY_MAX_UNITS
    });
  }
  // P-31.2.3.3.5: components of the same skeleton hydrogenated differently.
  const bySkeleton = units.map((unit, u) => ({ atoms: unit.atoms, key: unit.skeletonKey ?? 'unit:' + u }));
  for (const sequence of assemblySequences(bySkeleton, junctionBonds)) {
    if (seen.has(sequence.units.join())) continue;
    const { members, junctions, atomsOf, totals } = describe(sequence);
    // P-31.2.3.3.5.1 (a), P-54.3: a benzene ring and a cyclohexane ring alone are named
    // substitutively (cyclohexylbenzene).
    if (
      members.length === 2 &&
      members.some(unit => unit.type === 'benzene') &&
      members.some(unit => unit.type === 'monocycle' && unit.multiple === 0)
    )
      continue;
    const hydrogenated = hydrogenatedAssembly(members, junctions, cadj, atoms);
    result.push({
      atoms: atomsOf,
      units: hydrogenated ? hydrogenated.units : members,
      junctions,
      indicatedAtoms: new Set(),
      saturated: hydrogenated?.saturated ?? null,
      replacedAtoms: new Map(),
      ...totals,
      supported:
        Boolean(hydrogenated) &&
        Boolean(
          assemblyNumberings({
            units: hydrogenated.units,
            junctions,
            locantOf: hydrogenated.units[0].locantOf,
            indicatedAtoms: new Set()
          })
        ) &&
        sequence.componentSize <= ASSEMBLY_MAX_UNITS
    });
  }
  return result;
}
/* P-31.2.3.3.5: a ring assembly of components of one skeleton hydrogenated otherwise than its
   mancude form with the junctions requires, named from that mancude assembly by hydro prefixes
   (2,3-dihydro-1,1′-biphenyl, 1,2′,3′,4-tetrahydro-2,2′-binaphthalene,
   1,2,3,4,5,6-hexahydro-2,2′-bipyridine): {units (each described as the mancude component),
   saturated (the atoms able to take a ring double bond that have none)}, or null when it is not
   provided. Monocyclic hydrocarbons are named so only when a benzene ring remains (P-31.2.3.3.5.1
   (a): otherwise the saturated assembly is modified by "ene" endings, not provided); a fused
   assembly without any ring double bond left (its hydro locants perhaps omitted, as in
   decahydronaphthalene) is not provided either. The indicated hydrogen, added hydrogen and hydro
   prefixes depend on the numbering (numbering.js). */
function hydrogenatedAssembly(members, junctions, cadj, atoms) {
  const parent = members[0].hydrogenationParent;
  if (!parent || members.some(unit => unit.hydrogenationParent?.key !== parent.key)) return null;
  if (parent.description.type === 'benzene' && !members.some(unit => unit.type === 'benzene')) return null;
  if (parent.description.type === 'fused' && members.every(unit => unit.multiple === 0)) return null;
  const saturated = new Set();
  for (const unit of members) {
    const path = unit.numberings[0],
      component = assemblyComponent(
        path.map(atom => atoms[atom].el),
        unit.bonds
      ),
      position = new Map(path.map((atom, k) => [atom, k])),
      junctionCounts = new Map();
    for (const end of junctions.flat())
      if (unit.atoms.has(end.atom))
        junctionCounts.set(position.get(end.atom), (junctionCounts.get(position.get(end.atom)) ?? 0) + 1);
    const inside = atom => cadj.get(atom).filter(edge => unit.atoms.has(edge.i)),
      doubled = atom => inside(atom).filter(edge => edge.o === 2).length,
      blocked = blockedPositions(component, junctionCounts);
    // Ring bonds single or double, at most one double bond at an atom, and only at atoms that can
    // take one.
    if (path.some(atom => inside(atom).some(edge => edge.o !== 1 && edge.o !== 2) || doubled(atom) > 1))
      return null;
    if (path.some((atom, k) => doubled(atom) && (blocked.has(k) || !component.able.includes(k)))) return null;
    const without = component.able.filter(k => !blocked.has(k) && !doubled(path[k]));
    if (without.length < fewestIndicated(component, junctionCounts)) return null;
    for (const k of without) saturated.add(path[k]);
  }
  return {
    units: members.map(unit => ({ ...unit, ...parent.unit, description: parent.description })),
    saturated
  };
}
/* P-25: a ring system named as a fused parent hydride (fused-rings.js), with the number of its
   ring double bonds, or null. */
function fusedSystem(system, cadj, atoms) {
  const fused = perceiveFusedSystem(
    system.atoms,
    atom => cadj.get(atom).filter(edge => system.atoms.has(edge.i)),
    atom => atoms[atom].el
  );
  return fused && { ...fused, multiple: fused.doubles, doubles: fused.doubles };
}
/* P-23, P-24: a polycyclic system without a fusion name, named by von Baeyer or spiro
   nomenclature (ring-system-hydrides.js), or null. Its multiple bonds are named by endings
   (P-31.1.4.2.4, P-31.1.5.1). */
function namedRingSystem(system, cadj, atoms) {
  const inside = atom => cadj.get(atom).filter(edge => system.atoms.has(edge.i)),
    elementOf = typeof atoms === 'function' ? atoms : atom => atoms[atom].el,
    named = perceiveNamedRingSystem(system.atoms, atom => inside(atom).map(edge => edge.i), elementOf);
  if (!named) return null;
  let multiple = 0,
    doubles = 0;
  for (const atom of system.atoms)
    for (const edge of inside(atom))
      if (atom < edge.i && edge.o > 1) {
        multiple++;
        if (edge.o < 2.75) doubles++;
      }
  return { ...named, multiple, doubles };
}
/* The atoms of the skeleton connected to `start` (a list of atoms). */
function connectedPart(start, cadj) {
  const part = new Set(start),
    todo = [...start];
  for (let p = 0; p < todo.length; p++)
    for (const edge of cadj.get(todo[p]))
      if (!part.has(edge.i)) {
        part.add(edge.i);
        todo.push(edge.i);
      }
  return part;
}
/* Keys are compared criterion by criterion, the greater value being senior. */
function compareKeys(left, right) {
  for (let i = 0; i < Math.max(left.length, right.length); i++)
    if ((left[i] ?? -Infinity) !== (right[i] ?? -Infinity))
      return (right[i] ?? -Infinity) - (left[i] ?? -Infinity);
  return 0;
}
/* P-45.2.1: the substituent prefixes a candidate parent would bear: its bonds to other atoms
   (the principal groups count alike on candidates that hold as many), and the prefixes on the
   nitrogen atoms of its suffix groups (N1-(2-aminoethyl)-N1,N2,N2-trimethylethane-1,2-diamine,
   P-62.2.4.1.3). */
function prefixCount(members, adj, atoms, nitrogenPrefixesAt) {
  const inside = new Set(members);
  return members.reduce(
    (count, atom) =>
      count +
      adj[atom].filter(edge => atoms[edge.i].el !== 'H' && !inside.has(edge.i)).length +
      nitrogenPrefixesAt(atom),
    0
  );
}
/* The candidate parent hydrides of a skeleton, senior first, each {key, atoms} with `rings` (one
   ring, two for an assembly) or `tree` (the ring-free tree of a chain); `unsupported` marks a
   polycyclic system, which has no name here. The key, compared criterion by criterion:
     P-44.1.1    the most principal groups (a ring holds those it bears as -carboxylic acid…)
     P-44.1.2.2  a ring before a chain
     rings       P-44.2.1 (a)–(g): heteroatoms, number of rings, of skeletal atoms, of each
                 heteroatom; P-44.4.1: multiple bonds, double bonds
     chains      P-44.3: length, multiple bonds, double bonds (the best chain of each tree)
     P-45.2.1    the most substituent prefixes */
function parentCandidates(view, skeleton, centers, attachable, nitrogenPrefixesAt) {
  const { atoms, adj } = view,
    { cs, cset, cadj } = skeleton;
  const { ringAtoms, systems } = perceiveRings(cset, adj);
  const heldBy = members =>
    centers.filter(c => members.includes(c) || (attachable && adj[c].some(e => members.includes(e.i))))
      .length;
  // P-44.2.2.2: after the general criteria, a ring assembly comes after the other ring systems
  // (benzo[8]annulene before 1,1′-biphenyl).
  const ringKey = (members, ringCount, multiple, doubles, assembly = false) => {
    const hetero = ringHeteroatomKey(members, atoms);
    return [
      heldBy(members),
      1,
      ...hetero.first,
      ringCount,
      members.length,
      ...hetero.last,
      assembly ? 0 : 1,
      multiple,
      doubles,
      prefixCount(members, adj, atoms, nitrogenPrefixesAt)
    ];
  };
  const candidates = [],
    units = [];
  const monocycles = systems
    .filter(system => system.rank === 1 && system.atoms.size >= 3)
    .map(system => system.cycle);
  for (const system of systems)
    if (system.rank !== 1 || system.atoms.size < 3) {
      // P-52.2.4.3: a fusion name when the system has one, a von Baeyer or spiro name otherwise;
      // a spiro system with a polycyclic component is named from its components (P-24.3, P-24.5)
      // as a template of fused-rings.js.
      const members = [...system.atoms],
        polycyclic = system.rank > 1,
        spiro = system.spiroAtoms.length > 0;
      let fused = polycyclic && !spiro ? fusedSystem(system, cadj, atoms) : null;
      const named = polycyclic && !fused ? namedRingSystem(system, cadj, atoms) : null;
      if (polycyclic && spiro && !named) fused = fusedSystem(system, cadj, atoms);
      if (fused) {
        candidates.push({
          atoms: members,
          fused,
          key: ringKey(members, system.rank, fused.multiple, fused.doubles)
        });
        units.push(fusedUnit(members, system.rank, fused));
      } else if (named) {
        candidates.push({
          atoms: members,
          system: named,
          key: ringKey(members, system.rank, named.multiple, named.doubles)
        });
        const skeletonNamed = namedRingSystem(system, cadj, () => 'C');
        if (skeletonNamed) units.push(namedSystemUnit(members, system.rank, named, skeletonNamed));
      } else candidates.push({ atoms: members, unsupported: true, key: ringKey(members, system.rank, 0, 0) });
    }
  for (const cycle of monocycles) {
    const [multiple, doubles] = ringUnsaturation(cycle, cadj, adj, atoms);
    candidates.push({ atoms: cycle, rings: [cycle], key: ringKey(cycle, 1, multiple, doubles) });
    units.push(monocycleUnit(cycle, cadj, adj, atoms, multiple, doubles));
  }
  // P-28.1: identical ring systems joined directly by single bonds form a ring assembly.
  for (const assembly of assemblyCandidates(units, skeleton, atoms))
    candidates.push({
      atoms: assembly.atoms,
      assembly: assembly.supported ? assembly : null,
      unsupported: !assembly.supported,
      key: ringKey(assembly.atoms, assembly.rings, assembly.multiple, assembly.doubles, true)
    });
  for (const tree of treesOf(
    cs.filter(i => !ringAtoms.has(i)),
    cadj
  )) {
    let best = null;
    for (const path of treePaths(tree, cadj)) {
      let multiple = 0,
        doubles = 0;
      for (let p = 0; p < path.length - 1; p++) {
        const order = cadj.get(path[p]).find(edge => edge.i === path[p + 1]).o;
        if (order > 1) multiple++;
        if (order > 1 && order < 2.75) doubles++;
      }
      const key = [
        centers.filter(center => path.includes(center)).length,
        0,
        path.length,
        multiple,
        doubles,
        prefixCount(path, adj, atoms, nitrogenPrefixesAt)
      ];
      if (!best || compareKeys(key, best.key) < 0) best = { key, path };
    }
    if (best) candidates.push({ atoms: best.path, tree, key: best.key });
  }
  return candidates.sort((left, right) => compareKeys(left.key, right.key));
}
/* The paths between two leaves of a tree (a single atom is a path of one). */
function treePaths(tree, cadj) {
  const inTree = atom => tree.has(atom),
    leaves = [...tree].filter(atom => cadj.get(atom).filter(edge => inTree(edge.i)).length <= 1),
    paths = [];
  for (let i = 0; i < leaves.length; i++) {
    const previous = new Map([[leaves[i], -1]]),
      todo = [leaves[i]];
    for (let p = 0; p < todo.length; p++)
      for (const edge of cadj.get(todo[p]))
        if (inTree(edge.i) && !previous.has(edge.i)) {
          previous.set(edge.i, todo[p]);
          todo.push(edge.i);
        }
    for (let j = i; j < leaves.length; j++) {
      const path = [];
      for (let atom = leaves[j]; atom !== -1; atom = previous.get(atom)) path.push(atom);
      paths.push(path.reverse());
    }
  }
  return paths;
}
/* P-44.3: the parent chain is, in order, the one with the most principal groups, the longest,
   with the most multiple bonds and double bonds, then the one whose numbering gives the lowest
   locants (P-31.1.4); orientationScore supplies that numbering comparison. */
export function selectParentChain(parent, principal, orientationScore) {
  const { centers } = principal,
    {
      pathCs,
      skeleton: { cadj }
    } = parent,
    aromatic = false;
  const pathSet = new Set(pathCs),
    pathAdj = new Map(pathCs.map(i => [i, cadj.get(i).filter(e => pathSet.has(e.i))]));
  const leaves = pathCs.filter(i => pathAdj.get(i).length <= 1);
  if (!leaves.length) return false;
  const candidates = [];
  for (let i = 0; i < leaves.length; i++)
    for (let j = i; j < leaves.length; j++) {
      const start = leaves[i],
        end = leaves[j],
        prev = new Map([[start, -1]]),
        todo = [start];
      for (let h = 0; h < todo.length; h++) {
        const u = todo[h];
        if (u === end) break;
        for (const e of pathAdj.get(u))
          if (!prev.has(e.i)) {
            prev.set(e.i, u);
            todo.push(e.i);
          }
      }
      if (!prev.has(end)) continue;
      const path = [];
      let u = end;
      while (u !== -1) {
        path.push(u);
        u = prev.get(u);
      }
      path.reverse();
      candidates.push(path);
    }
  if (!candidates.length) return false;
  function pathUnsaturation(path) {
    let multiple = 0,
      doubles = 0;
    for (let k = 0; k < path.length - 1; k++) {
      const e = cadj.get(path[k]).find(x => x.i === path[k + 1]);
      if (e && e.o > 1) {
        multiple++;
        if (e.o < 2.75) doubles++;
      }
    }
    return { multiple, doubles };
  }
  function bestPathScore(path) {
    const forward = orientationScore(path),
      reverse = orientationScore(path.slice().reverse());
    return compareNumberingKeys(forward, reverse) <= 0 ? forward : reverse;
  }
  function orientationPriorityScore(path) {
    const suffix = centers
        .filter(center => path.includes(center))
        .map(center => path.indexOf(center) + 1)
        .sort((a, b) => a - b),
      multiple = [],
      doubles = [];
    if (!aromatic) {
      for (let k = 0; k < path.length - 1; k++) {
        const edge = cadj.get(path[k]).find(item => item.i === path[k + 1]);
        if (edge && edge.o > 1) {
          multiple.push(k + 1);
          if (edge.o < 2.75) doubles.push(k + 1);
        }
      }
    }
    return [suffix, multiple, doubles];
  }
  function bestPriorityScore(path) {
    const forward = orientationPriorityScore(path),
      reverse = orientationPriorityScore(path.slice().reverse());
    return compareNumberingKeys(forward, reverse) <= 0 ? forward : reverse;
  }
  // Blue Book order: principal groups, chain length, unsaturation count/type, then locants. Each
  // criterion is computed once per path, and only for paths still tied when it is reached.
  const once = compute => {
    const values = new Map();
    return path => {
      if (!values.has(path)) values.set(path, compute(path));
      return values.get(path);
    };
  };
  const principalGroups = once(path => centers.filter(center => path.includes(center)).length),
    unsaturation = once(pathUnsaturation),
    priorityScore = once(bestPriorityScore),
    pathScore = once(bestPathScore);
  candidates.sort((a, b) => {
    const principalGroupsA = principalGroups(a),
      principalGroupsB = principalGroups(b);
    if (principalGroupsA !== principalGroupsB) return principalGroupsB - principalGroupsA;
    const x = unsaturation(a),
      y = unsaturation(b);
    return (
      b.length - a.length ||
      y.multiple - x.multiple ||
      y.doubles - x.doubles ||
      compareNumberingKeys(priorityScore(a), priorityScore(b)) ||
      compareNumberingKeys(pathScore(a), pathScore(b))
    );
  });
  parent.parentPath = candidates[0];
  return true;
}

/* The parent hydride (P-2) as a numbered object: its atoms in the order of one numbering, the
   locant of each position, its skeletal bonds and the numberings it admits. A chain is numbered
   from either end (P-31.1.1); every atom of a monocycle, benzene included, may take locant 1, in
   either direction (P-31.1.4); ring assemblies (P-28.2.1), fused systems (P-25.3.3) and von Baeyer
   systems (P-23.2.5) admit the numberings of their own rules. */
/* P-44.1.2, P-68.3.1.2.1, P-68.3.1.3.1: the hydrazine or diazene parent of a structure without a
   principal characteristic group: undefined when there is none (no acyclic N–N bond, or a ring
   with nitrogen, which is senior), null when there is one that is not provided here. Provided
   for one N–N unit of two neutral nitrogen atoms with carbon groups only; the other atoms are
   substituents. Two units (the parent chosen between them by P-44.3) and other atoms on the
   nitrogen atoms (chloro, nitroso, silyl…) are not provided. */
function heteroChainParent(view, groups, containing) {
  // The nitrogen atoms of azido groups are a prefix (P-61.4), never the parent.
  const { atoms, adj, heavy } = view,
    azido = azidoAtoms(view),
    nitrogens = heavy.filter(atom => atoms[atom].el === 'N' && !azido.has(atom));
  if (nitrogens.some(atom => groups.cyclicAtoms.has(atom))) return undefined;
  const pairs = [];
  for (const a of nitrogens)
    for (const edge of adj[a])
      if (edge.i > a && atoms[edge.i].el === 'N' && !azido.has(edge.i)) pairs.push([a, edge.i, edge.o]);
  if (!pairs.length) return undefined;
  if (pairs.length > 1) return null;
  const [a, b, order] = pairs[0],
    name = Object.keys(HETERO_CHAIN_PARENTS).find(key => HETERO_CHAIN_PARENTS[key].bond === order);
  if (!name) return null;
  for (const atom of [a, b]) {
    if ((atoms[atom].q || 0) !== 0) return null;
    if (adj[atom].some(edge => edge.i !== a && edge.i !== b && !['C', 'H'].includes(atoms[edge.i].el)))
      return null;
  }
  if (containing !== null && containing !== a && containing !== b) return null;
  const skeleton = carbonSkeleton(view, [a, b]),
    { ringAtoms } = perceiveRings(new Set(heavy), adj);
  return {
    ties: 1,
    skeleton: { allCs: [a, b], ...skeleton },
    hetero: null,
    mononuclear: null,
    heteroChain: name,
    ringAtoms: new Set(),
    ringCore: [],
    isCycle: false,
    aromatic: false,
    assembly: null,
    fused: null,
    system: null,
    sideRingCore: ringAtoms.size ? [...ringAtoms] : null,
    parentPath: [a, b],
    pathCs: [a, b]
  };
}
/* P-44.1.2: without a principal characteristic group, the parent has the senior atom (N > P > Si
   > B > O > S > C): a phosphorus, silicon or boron atom senior to every ring heteroatom is a
   mononuclear parent (tetrametilsilano, trimetilfosfano). Its atoms, several when they tie (the
   units of a multiplicative name); undefined when no such atom is the senior one; null when they
   cannot be parents here (bonded to each other, in a ring, charged, or with another bonding
   number). */
const SENIORITY = ['N', 'P', 'Si', 'B', 'O', 'S'];
function seniorMononuclearAtoms(view, groups) {
  const { atoms, adj, heavy, hydrogenCount } = view,
    present = new Set([...skeletalRingHeteroatoms(view).map(atom => atoms[atom].el)]);
  for (const atom of heavy) if (MONONUCLEAR_PARENT_STEMS[atoms[atom].el]) present.add(atoms[atom].el);
  const senior = SENIORITY.find(el => present.has(el));
  if (!senior || !MONONUCLEAR_PARENT_STEMS[senior]) return undefined;
  const candidates = heavy.filter(atom => atoms[atom].el === senior);
  const valence = { P: 3, Si: 4, B: 3 }[senior];
  for (const atom of candidates) {
    const bonds = adj[atom].reduce((sum, edge) => sum + edge.o, 0);
    if (
      atoms[atom].q ||
      groups.cyclicAtoms.has(atom) ||
      bonds + hydrogenCount(atom) !== valence ||
      adj[atom].some(edge => edge.o !== 1 && atoms[edge.i].el !== 'H') ||
      adj[atom].some(edge => atoms[edge.i].el === senior) ||
      // P-67.1, P-68.1: an oxygen on phosphorus or boron belongs to an acid or its ester.
      (senior !== 'Si' && adj[atom].some(edge => atoms[edge.i].el === 'O')) ||
      // P-21.2.3.1: a chain of alternating atoms a(ba)n has its own name (disiloxano, disilazano).
      adj[atom].some(
        edge =>
          !['C', 'H', 'F', 'Cl', 'Br', 'I'].includes(atoms[edge.i].el) &&
          adj[edge.i].some(next => next.i !== atom && atoms[next.i].el === senior)
      ) ||
      // P-64.1.2: a carbonyl group bonded to it is a ketone (1-sililetan-1-ona), the principal
      // characteristic group, not provided here.
      adj[atom].some(
        edge =>
          atoms[edge.i].el === 'C' &&
          adj[edge.i].some(next => next.o === 2 && !['C', 'H'].includes(atoms[next.i].el))
      )
    )
      return null;
  }
  return candidates;
}
/* A parent of one heteroatom (P-73.1.1.1), with every other atom in substituents. */
function mononuclearParent(view, center, containing) {
  if (containing !== null && containing !== center) return null;
  const skeleton = carbonSkeleton(view, [center]),
    // The rings are all substituents (trifenilfosfânio).
    { ringAtoms } = perceiveRings(new Set(view.heavy), view.adj),
    sideRings = [...ringAtoms].filter(atom => atom !== center);
  return {
    ties: 1,
    skeleton: { allCs: [center], ...skeleton },
    hetero: null,
    mononuclear: view.atoms[center].el,
    ringAtoms: new Set(),
    ringCore: [],
    isCycle: false,
    aromatic: false,
    assembly: null,
    fused: null,
    system: null,
    sideRingCore: sideRings.length ? sideRings : null,
    parentPath: [center],
    pathCs: [center]
  };
}
export function parentHydride(parent) {
  return {
    type: parent.fused
      ? 'fused'
      : parent.system
        ? 'system'
        : parent.assembly
          ? 'assembly'
          : !parent.isCycle
            ? 'chain'
            : parent.hetero
              ? 'heteromonocycle'
              : parent.aromatic
                ? 'benzene'
                : 'monocycle',
    atoms: parent.parentPath,
    cyclic: parent.isCycle,
    aromatic: parent.aromatic,
    hetero: parent.hetero,
    assembly: parent.assembly ?? null,
    fused: parent.fused ?? null,
    system: parent.system ?? null
  };
}
export function hydrideLocant(hydride, k) {
  if (hydride.type === 'fused') return hydride.fused.template.locants[k];
  if (hydride.type !== 'assembly') return k + 1;
  // P-28.2.1, P-28.3.1: the locant of the position in its component, primed or composite.
  const { units } = hydride.assembly,
    size = units[0].size;
  return assemblyLocant(units.length, Math.floor(k / size), units[0].locantOf(k % size));
}
/* The locant of the skeletal bond between positions k and j (0-based): that of its first
   position (a ring's closing bond n–1 has locant n), or a compound locant in a ring system
   (P-31.1.4.2.4: 1(8)). */
export function hydrideBondLocant(hydride, k, j) {
  return hydride.type === 'system' ? ringSystemBondLocant(k + 1, j + 1) : hydrideLocant(hydride, k);
}
/* The skeletal bonds as pairs of positions; the locant of a bond is that of its first position
   (a ring's closing bond n–1 has locant n). */
export function hydrideBonds(hydride) {
  const size = hydride.atoms.length,
    ring = (start, length) =>
      Array.from({ length }, (_, k) => [start + k, start + ((k + 1) % length)]).slice(
        0,
        length > 2 ? length : 1
      );
  if (hydride.type === 'fused') return hydride.fused.template.bonds;
  if (hydride.type === 'system') return hydride.system.bonds;
  if (hydride.type === 'chain') return Array.from({ length: Math.max(0, size - 1) }, (_, k) => [k, k + 1]);
  if (hydride.type === 'assembly') {
    const { units, junctions } = hydride.assembly,
      size = units[0].size;
    return [
      ...units.flatMap((_, place) => units[0].bonds.map(([a, b]) => [place * size + a, place * size + b])),
      ...junctions.map(pair => pair.map(end => hydride.atoms.indexOf(end.atom)))
    ];
  }
  return ring(0, size);
}
const PARENT_NUMBERINGS = Object.freeze({
  chain: atoms => [atoms, atoms.slice().reverse()],
  monocycle: atoms => ringNumberings(atoms),
  // P-14.4 (a, b): a heteromonocycle keeps its Hantzsch–Widman numbering (heteroatoms), then the
  // lowest locants for indicated hydrogen; the other criteria choose among the numberings left.
  heteromonocycle: (atoms, { hetero }) => {
    const keyed = ringNumberings(atoms).map(path => ({
      path,
      key: heteromonocycleNumberingKey(
        path.map(atom => hetero.elementOf.get(atom)),
        path.map(atom => hetero.indicated.has(atom))
      )
    }));
    const best = keyed.reduce((low, item) => (compareNumberingKeys(item.key, low.key) < 0 ? item : low)).key;
    return keyed.filter(item => !compareNumberingKeys(item.key, best)).map(item => item.path);
  },
  benzene: atoms => ringNumberings(atoms),
  // P-25.3.3: a fused system keeps the numbering of its template; the numberings it admits are
  // the isomorphisms of the system onto the template (its symmetry).
  fused: (atoms, hydride) => hydride.fused.numberings,
  // P-23.2.5, P-23.3.2, P-24.2, P-24.2.4: a von Baeyer or spiro system keeps the numbering its
  // descriptor and heteroatoms fix; the numberings left are those of its symmetry.
  system: (atoms, hydride) => hydride.system.numberings,
  // P-28.2.1, P-28.3.1: each component keeps a numbering of its own; then the junction atoms
  // get the lowest locants, then indicated hydrogen (ring-assemblies.js).
  assembly: (atoms, { assembly }) =>
    assemblyNumberings({
      units: assembly.units,
      junctions: assembly.junctions,
      locantOf: assembly.units[0].locantOf,
      indicatedAtoms: assembly.indicatedAtoms,
      replacedAtoms: assembly.replacedAtoms
    })
});
function ringNumberings(atoms) {
  const size = atoms.length,
    numberings = [];
  for (let first = 0; first < size; first++)
    for (const direction of [1, -1])
      numberings.push(
        Array.from({ length: size }, (_, j) => atoms[(first + direction * j + size * 2) % size])
      );
  return numberings;
}
/* The criteria of the numbering that belong to the parent hydride itself and tell apart candidate
   parents that tie (P-28.6: of the unbranched ring assemblies of a branched one, the one with the
   lowest junction locants, then indicated hydrogen): a numbering key (compareNumberingKeys), empty
   for other parents. */
export function hydrideNumberingKey(hydride) {
  if (hydride.type !== 'assembly') return [];
  const { junctions, indicatedAtoms } = hydride.assembly,
    locant = atom => hydrideLocant(hydride, hydride.atoms.indexOf(atom)),
    size = hydride.assembly.units[0].size,
    place = atom => Math.floor(hydride.atoms.indexOf(atom) / size),
    cited = junctions
      .map(pair => pair.slice().sort((a, b) => place(a.atom) - place(b.atom)))
      .sort((a, b) => place(a[0].atom) - place(b[0].atom))
      .flatMap(pair => pair.map(end => locant(end.atom)));
  return [
    [...cited].sort((a, b) => a - b),
    cited,
    ...replacementKey(
      [...hydride.assembly.replacedAtoms.values()],
      [...hydride.assembly.replacedAtoms.keys()].map(locant)
    ),
    [...indicatedAtoms].map(locant).sort((a, b) => a - b)
  ];
}
export function parentNumberings(hydride) {
  return PARENT_NUMBERINGS[hydride.type](hydride.atoms, hydride);
}
/* The connected trees of a set of carbons, as sets. */
function treesOf(carbons, cadj) {
  const set = new Set(carbons),
    seen = new Set(),
    trees = [];
  for (const start of carbons) {
    if (seen.has(start)) continue;
    const tree = new Set([start]),
      todo = [start];
    seen.add(start);
    for (let p = 0; p < todo.length; p++)
      for (const edge of cadj.get(todo[p]))
        if (set.has(edge.i) && !seen.has(edge.i)) {
          seen.add(edge.i);
          tree.add(edge.i);
          todo.push(edge.i);
        }
    trees.push(tree);
  }
  return trees;
}
