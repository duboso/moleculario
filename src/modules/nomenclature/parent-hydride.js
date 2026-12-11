import { PRIMED_LOCANT_OFFSET, ringSystemBondLocant } from './lexicon.js';
import { compareNumberingKeys } from './locants.js';
import { collectSubstituentAtoms, joinsIdenticalRing, skeletalRingHeteroatoms } from './perception.js';
import { isBenzeneRing, perceiveRings } from './ring-perception.js';
import {
  classifyHeteromonocycle,
  heteromonocycleHydrideName,
  heteromonocycleNumberingKey
} from './heteromonocycles.js';
import { suffixForm } from './suffixes.js';
import { perceiveFusedSystem } from './fused-rings.js';
import { perceiveNamedRingSystem } from './ring-system-hydrides.js';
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
   substitutive.js): tieIndex chooses one of them, and parent.ties gives their number. Returns
   null when the senior candidate is a hydride not provided here (fused, bridged or spiro systems,
   ring assemblies of more than two rings). */
export function selectParentSkeleton(view, groups, principal, { tieIndex = 0 } = {}) {
  const { atoms, adj } = view,
    allCs = [...view.carbons, ...skeletalRingHeteroatoms(view)],
    { nitriles, hydrazides } = groups,
    { kind, attachedGroups, amides, amineGroups = [] } = principal;
  let { centers } = principal;
  let hydrazideParentCarbonNeighbors = [];
  // P-66.3.1: the hydrazide carbonyl carbon is part of the suffix, not of the parent.
  if (kind === 'hydrazide') {
    const group = hydrazides[0];
    hydrazideParentCarbonNeighbors = adj[group.attachment].filter(
      edge => atoms[edge.i].el === 'C' && edge.i !== group.carbonyl
    );
  }
  // Carbon atoms that belong to the suffix or to its N-prefixes, or are cited as cyano: never part
  // of the parent.
  const auxiliaryCarbons = new Set([
    ...(kind === 'nitrile' ? [] : nitriles.map(group => group.c)),
    ...attachedGroups.map(group => group.carbon)
  ]);
  if (kind === 'hydrazide')
    for (const group of hydrazides) {
      auxiliaryCarbons.add(group.carbonyl);
      for (const [roots, nitrogen] of [
        [group.proximalNSubRoots, group.nitrogen],
        [group.terminalNSubRoots, group.terminalNitrogen]
      ])
        for (const root of roots)
          for (const i of collectSubstituentAtoms(root, new Set([nitrogen]), adj, atoms))
            auxiliaryCarbons.add(i);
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
  const attachable = Boolean(suffixForm(kind)?.attachedForm) && kind !== 'hydrazide';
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
      : 0);
  const candidates = parentCandidates(view, whole, centers, attachable, nitrogenPrefixesAt);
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
  const { ringAtoms, systems } = perceiveRings(cset, adj),
    monocycles = systems.filter(system => system.rank === 1).map(system => system.cycle);
  const heldBy = ring =>
    centers.filter(c => ring.includes(c) || (attachable && adj[c].some(e => ring.includes(e.i))));
  let principalRings = null;
  if (pick.rings) {
    principalRings = pick.rings;
    // A ring assembly of more than two rings (terphenyl, P-28.3) is not provided here.
    if (
      principalRings.some(ring =>
        identicalNeighborRings(ring, monocycles, cadj, adj, atoms).some(
          other => !principalRings.some(own => own.includes(other[0]))
        )
      )
    )
      return null;
    centers = heldBy(principalRings.flat());
  } else if (pick.fused || pick.system) centers = heldBy(pick.atoms);
  else centers = centers.filter(center => pick.tree.has(center));
  const principalCycle = principalRings?.[0] ?? null;
  const ringCore = principalRings
    ? principalRings.flat()
    : pick.fused || pick.system
      ? pick.atoms.slice()
      : [];
  let aromatic = Boolean(principalCycle) && isBenzeneRing(principalCycle, adj, atoms);
  let parentPath = null,
    isCycle = false,
    sideRingCore = null,
    pathCs = null;
  let assembly = null,
    hetero = null;
  if (principalRings?.length === 2) {
    // P-28.2.1: positions 1…n of one ring and 1′…n′ of the other, joined at 1 and 1′; the
    // numbering is then chosen among those the assembly admits (parentNumberings).
    const junction = ring =>
      ring.find(atom =>
        cadj.get(atom).some(edge => principalRings.some(r => r !== ring && r.includes(edge.i)))
      );
    const fromJunction = ring => {
      const at = ring.indexOf(junction(ring));
      return [...ring.slice(at), ...ring.slice(0, at)];
    };
    const [first, second] = principalRings;
    const heteroRings = principalRings.some(ring => ring.some(atom => atoms[atom].el !== 'C'));
    const supported =
      heteroRings ||
      aromatic ||
      principalRings.every(ring => ringUnsaturation(ring, cadj, adj, atoms)[0] === 0);
    if (!supported) return null;
    // P-28.2.1: each ring keeps its own numbering; the junction atoms get the lowest locants it
    // allows (parentNumberings).
    assembly = { ringSize: first.length, junction: [junction(first), junction(second)] };
    isCycle = true;
    parentPath = [...fromJunction(first), ...fromJunction(second)];
    if (heteroRings) {
      const kinds = principalRings.map(ring => classifyRing(ring, cadj, atoms));
      if (kinds.some(kind => !kind?.name) || kinds[0].name !== kinds[1].name) return null;
      hetero = {
        mancude: kinds[0].mancude,
        elementOf: new Map(parentPath.map(atom => [atom, atoms[atom].el])),
        indicated: new Set(kinds.flatMap(kind => kind.indicatedAtoms))
      };
    }
  } else if (principalCycle) {
    isCycle = true;
    parentPath = principalCycle.slice();
    if (kind === 'hydrazide' && centers.length === 1 && ringCore.includes(centers[0])) {
      const attachment = centers[0],
        group = hydrazides[0],
        startAt = parentPath.indexOf(attachment);
      if (startAt < 0) return null;
      const forward = [...parentPath.slice(startAt), ...parentPath.slice(0, startAt)],
        reverse = [forward[0], ...forward.slice(1).reverse()];
      const locantScore = path =>
        path
          .flatMap((atom, loc) =>
            adj[atom].some(
              edge => atoms[edge.i].el !== 'H' && !path.includes(edge.i) && edge.i !== group.carbonyl
            )
              ? [loc + 1]
              : []
          )
          .sort((a, b) => a - b);
      const left = locantScore(forward),
        right = locantScore(reverse);
      let comparison = 0;
      for (let i = 0; i < Math.max(left.length, right.length); i++) {
        comparison = (left[i] ?? Infinity) - (right[i] ?? Infinity);
        if (comparison) break;
      }
      parentPath = comparison <= 0 ? forward : reverse;
    }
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
  if (principalCycle && !assembly && principalCycle.some(atom => atoms[atom].el !== 'C')) {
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
    hydrazideParentCarbonNeighbors,
    ringAtoms,
    ringCore,
    isCycle,
    aromatic,
    assembly,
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
/* P-28.1: the monocycles joined to `cycle` by a single bond that are identical to it. */
function identicalNeighborRings(cycle, monocycles, cadj, adj, atoms) {
  return monocycles.filter(
    other =>
      other !== cycle &&
      cycle.some(atom =>
        cadj
          .get(atom)
          .some(
            edge => edge.o === 1 && other.includes(edge.i) && joinsIdenticalRing(atom, edge.i, adj, atoms)
          )
      )
  );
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
    named = perceiveNamedRingSystem(
      system.atoms,
      atom => inside(atom).map(edge => edge.i),
      atom => atoms[atom].el
    );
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
  const ringKey = (members, ringCount, multiple, doubles) => {
    const hetero = ringHeteroatomKey(members, atoms);
    return [
      heldBy(members),
      1,
      ...hetero.first,
      ringCount,
      members.length,
      ...hetero.last,
      multiple,
      doubles,
      prefixCount(members, adj, atoms, nitrogenPrefixesAt)
    ];
  };
  const candidates = [];
  const monocycles = systems
    .filter(system => system.rank === 1 && system.atoms.size >= 3)
    .map(system => system.cycle);
  for (const system of systems)
    if (system.rank !== 1 || system.atoms.size < 3) {
      // P-52.2.4.3: a fusion name when the system has one, a von Baeyer or spiro name otherwise.
      const members = [...system.atoms],
        polycyclic = system.rank > 1,
        fused = polycyclic && !system.spiroAtoms.length ? fusedSystem(system, cadj, atoms) : null,
        named = polycyclic && !fused ? namedRingSystem(system, cadj, atoms) : null;
      if (fused)
        candidates.push({
          atoms: members,
          fused,
          key: ringKey(members, system.rank, fused.multiple, fused.doubles)
        });
      else if (named)
        candidates.push({
          atoms: members,
          system: named,
          key: ringKey(members, system.rank, named.multiple, named.doubles)
        });
      else candidates.push({ atoms: members, unsupported: true, key: ringKey(members, system.rank, 0, 0) });
    }
  for (const cycle of monocycles) {
    const [multiple, doubles] = ringUnsaturation(cycle, cadj, adj, atoms);
    candidates.push({ atoms: cycle, rings: [cycle], key: ringKey(cycle, 1, multiple, doubles) });
    // P-28.1: identical monocycles joined directly by a single bond form a ring assembly.
    for (const other of identicalNeighborRings(cycle, monocycles, cadj, adj, atoms))
      if (monocycles.indexOf(cycle) < monocycles.indexOf(other)) {
        const members = [...cycle, ...other];
        candidates.push({
          atoms: members,
          rings: [cycle, other],
          key: ringKey(members, 2, 2 * multiple, 2 * doubles)
        });
      }
  }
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
    ringSize: parent.assembly?.ringSize ?? null,
    junction: parent.assembly?.junction ?? null,
    fused: parent.fused ?? null,
    system: parent.system ?? null
  };
}
export function hydrideLocant(hydride, k) {
  if (hydride.type === 'fused') return hydride.fused.template.locants[k];
  if (hydride.type !== 'assembly' || k < hydride.ringSize) return k + 1;
  return k - hydride.ringSize + 1 + PRIMED_LOCANT_OFFSET;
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
    const n = hydride.ringSize,
      junction = hydride.junction ? hydride.junction.map(atom => hydride.atoms.indexOf(atom)) : [0, n];
    return [...ring(0, n), ...ring(n, n), junction];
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
  // P-28.2.1: each ring keeps the numbering of its kind (a heteromonocycle: heteroatoms, then
  // indicated hydrogen); then the junction atoms get the lowest locants (1,1′ for carbocycles,
  // 2,2′-bipyridine). Either ring may be the unprimed one.
  assembly: (atoms, hydride) => {
    const n = atoms.length / 2,
      [first, second] = [atoms.slice(0, n), atoms.slice(n)],
      junction = hydride.junction ?? [first[0], second[0]],
      own = ring =>
        hydride.hetero ? PARENT_NUMBERINGS.heteromonocycle(ring, hydride) : ringNumberings(ring),
      keyed = [];
    for (const [unprimed, primed] of [
      [first, second],
      [second, first]
    ])
      for (const a of own(unprimed))
        for (const b of own(primed)) {
          const path = [...a, ...b],
            locants = junction.map(atom => path.indexOf(atom)).sort((x, y) => x - y);
          keyed.push({ path, key: [locants[0], locants[1] - n] });
        }
    const best = keyed.reduce((low, item) =>
      compareNumberingKeys([item.key], [low.key]) < 0 ? item : low
    ).key;
    return keyed.filter(item => !compareNumberingKeys([item.key], [best])).map(item => item.path);
  }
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
