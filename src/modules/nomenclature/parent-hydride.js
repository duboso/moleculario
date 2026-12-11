import { PRIMED_LOCANT_OFFSET } from './lexicon.js';
import { compareNumberingKeys } from './locants.js';
import {
  carbonSkeletonComponents,
  collectSubstituentAtoms,
  joinsIdenticalRing,
  skeletalRingHeteroatoms
} from './perception.js';
import { isBenzeneRing, perceiveRings } from './ring-perception.js';
import {
  classifyHeteromonocycle,
  heteromonocycleHydrideName,
  heteromonocycleNumberingKey
} from './heteromonocycles.js';
import { suffixForm } from './suffixes.js';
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
/* acceptRingTie: between rings that tie, take the first instead of refusing (the identical rings
   of a multiplicative name, multiplicative.js). */
export function selectParentSkeleton(view, groups, principal, { acceptRingTie = false } = {}) {
  const { atoms, adj, edges } = view,
    allCs = [...view.carbons, ...skeletalRingHeteroatoms(view)],
    { nitriles, hydrazides } = groups,
    { kind, attachedGroups, amides } = principal;
  let { centers } = principal;
  let skeleton = carbonSkeleton(view, allCs),
    hydrazideParentCarbonNeighbors = [];
  // P-66.3.1: the hydrazide carbonyl carbon is part of the suffix, not of the parent.
  if (kind === 'hydrazide') {
    const group = hydrazides[0];
    hydrazideParentCarbonNeighbors = adj[group.attachment].filter(
      edge => atoms[edge.i].el === 'C' && edge.i !== group.carbonyl
    );
    skeleton = carbonSkeleton(
      view,
      allCs.filter(i => i !== group.carbonyl)
    );
  }
  let { cs, cset, cadj, cedges } = skeleton;
  // P-44.1: the parent hydride is one carbon skeleton component, chosen for the most principal
  // characteristic groups (P-44.1.1), then rings before chains (P-44.1.2.2), then the chain
  // criteria of P-44.3 (length, multiple bonds, double bonds) and P-45.2.1. Every other component is part of a
  // substituent, named outward from the parent whatever its depth.
  const { components: carbonComponents } = carbonSkeletonComponents(allCs, adj, atoms);
  const detachedCarbons = new Set();
  if (carbonComponents.length > 1) {
    const centersIn = component => centers.filter(center => component.has(center)).length;
    const componentScore = component => {
      const carbonAdj = new Map(
        [...component].map(atom => [
          atom,
          adj[atom].filter(edge => component.has(edge.i)).map(edge => edge.i)
        ])
      );
      const edgeCount = [...carbonAdj.values()].reduce((sum, neighbors) => sum + neighbors.length, 0) / 2;
      if (edgeCount !== component.size - 1) return [centersIn(component), 1, component.size, 0, 0, 0, 0];
      const leaves = [...carbonAdj].filter(([, neighbors]) => neighbors.length <= 1).map(([atom]) => atom),
        best = [0, 0, 0, 0, 0];
      for (let i = 0; i < leaves.length; i++)
        for (let j = i; j < leaves.length; j++) {
          const previous = new Map([[leaves[i], -1]]),
            todo = [leaves[i]];
          for (let p = 0; p < todo.length; p++) {
            const atom = todo[p];
            if (atom === leaves[j]) break;
            for (const next of carbonAdj.get(atom))
              if (!previous.has(next)) {
                previous.set(next, atom);
                todo.push(next);
              }
          }
          if (!previous.has(leaves[j])) continue;
          const path = [];
          for (let atom = leaves[j]; atom !== -1; atom = previous.get(atom)) path.push(atom);
          path.reverse();
          let multiple = 0,
            doubles = 0;
          for (let p = 0; p < path.length - 1; p++) {
            const bond = adj[path[p]].find(edge => edge.i === path[p + 1]);
            if (bond?.o > 1) {
              multiple++;
              if (bond.o < 2.75) doubles++;
            }
          }
          // P-45.2.1: then the chain bearing more substituent prefixes.
          const prefixes = path.reduce(
            (count, atom) =>
              count + adj[atom].filter(edge => atoms[edge.i].el !== 'H' && !path.includes(edge.i)).length,
            0
          );
          const candidate = [
            centers.filter(center => path.includes(center)).length,
            path.length,
            multiple,
            doubles,
            prefixes
          ];
          for (let p = 0; p < candidate.length; p++)
            if (candidate[p] !== best[p]) {
              if (candidate[p] > best[p]) best.splice(0, best.length, ...candidate);
              break;
            }
        }
      return [centersIn(component), 0, ...best];
    };
    const candidates = carbonComponents
      .filter(component => !centers.length || centersIn(component))
      .map(component => ({ component, score: componentScore(component) }));
    candidates.sort((left, right) => {
      for (let i = 0; i < left.score.length; i++)
        if (left.score[i] !== right.score[i]) return right.score[i] - left.score[i];
      return 0;
    });
    const parentComponent = candidates[0].component;
    for (const carbon of allCs) if (!parentComponent.has(carbon)) detachedCarbons.add(carbon);
    centers = centers.filter(center => parentComponent.has(center));
  }
  const hydrazideAuxiliaryCarbons =
    kind === 'hydrazide'
      ? hydrazides.flatMap(group => [
          group.carbonyl,
          ...group.proximalNSubRoots.flatMap(root =>
            collectSubstituentAtoms(root, new Set([group.nitrogen]), adj, atoms)
          ),
          ...group.terminalNSubRoots.flatMap(root =>
            collectSubstituentAtoms(root, new Set([group.terminalNitrogen]), adj, atoms)
          )
        ])
      : [];
  const cyanoCarbons = kind === 'nitrile' ? [] : nitriles.map(group => group.c);
  const auxiliaryCarbons = new Set([
    ...detachedCarbons,
    ...cyanoCarbons,
    ...attachedGroups.map(group => group.carbon),
    ...hydrazideAuxiliaryCarbons
  ]);
  for (const amide of amides) {
    const nitrogen = amide.nSingle[0];
    if (kind === 'amide' && centers.includes(amide.c)) {
      for (const edge of adj[nitrogen])
        if (edge.i !== amide.c && atoms[edge.i].el === 'C')
          for (const i of collectSubstituentAtoms(edge.i, new Set([nitrogen]), adj, atoms))
            auxiliaryCarbons.add(i);
    }
  }
  if (auxiliaryCarbons.size) {
    cs = allCs.filter(i => !auxiliaryCarbons.has(i));
    cset = new Set(cs);
    cadj = new Map(cs.map(i => [i, []]));
    cedges = [];
    for (const e of edges)
      if (cset.has(e.a) && cset.has(e.c)) {
        cadj.get(e.a).push({ i: e.c, o: e.o });
        cadj.get(e.c).push({ i: e.a, o: e.o });
        cedges.push(e);
      }
  }
  // Ring systems of the parent component (P-44.1.2.2). Only monocycles are provided as parents and
  // ring substituents here; polycyclic systems (fused, bridged, spiro) need their own names.
  const { ringAtoms, systems } = perceiveRings(cset, adj),
    monocycles = systems.map(system => system.cycle);
  if (systems.some(system => system.rank !== 1 || system.atoms.size < 3)) return null;
  // P-44.1.1: the parent holds the most principal groups (a ring holds those it bears as
  // -carboxylic acid and the like); P-44.1.2.2: then a ring outranks a chain. Between rings
  // (P-44.2.1, P-44.2.2.2.7, P-44.4.1): more rings (a ring assembly counts its rings), more
  // skeletal atoms, more multiple bonds, more double bonds (a benzene ring counts three).
  // A tie between rings needs a multiplicative name (P-15.3, multiplicative.js).
  const attachable = Boolean(suffixForm(kind)?.attachedForm) && kind !== 'hydrazide';
  const heldBy = ring =>
    centers.filter(c => ring.includes(c) || (attachable && adj[c].some(e => ring.includes(e.i))));
  const unsaturation = cycle => {
    if (isBenzeneRing(cycle, adj, atoms)) return [3, 3];
    let multiple = 0,
      doubles = 0;
    cycle.forEach((atom, k) => {
      const order = cadj.get(atom).find(edge => edge.i === cycle[(k + 1) % cycle.length])?.o ?? 1;
      if (order > 1) multiple++;
      if (order > 1 && order < 2.75) doubles++;
    });
    return [multiple, doubles];
  };
  // P-28.1: identical monocycles joined directly by single bonds form a ring assembly.
  const identicalNeighbors = cycle =>
    monocycles.filter(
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
  const candidates = monocycles.map(cycle => ({ rings: [cycle] }));
  for (const cycle of monocycles)
    for (const other of identicalNeighbors(cycle))
      if (monocycles.indexOf(cycle) < monocycles.indexOf(other)) candidates.push({ rings: [cycle, other] });
  for (const candidate of candidates) {
    const atomsOf = candidate.rings.flat(),
      [multiple, doubles] = unsaturation(candidate.rings[0]);
    // P-44.1.1, then P-44.2.1 (a)–(g), then P-44.4.1 (a, b).
    const hetero = ringHeteroatomKey(atomsOf, atoms);
    candidate.score = [
      heldBy(atomsOf).length,
      ...hetero.first,
      candidate.rings.length,
      atomsOf.length,
      ...hetero.last,
      multiple * candidate.rings.length,
      doubles * candidate.rings.length
    ];
  }
  const compareScores = (left, right) => {
    for (let i = 0; i < left.length; i++) if (left[i] !== right[i]) return right[i] - left[i];
    return 0;
  };
  candidates.sort((left, right) => compareScores(left.score, right.score));
  // The chain that can hold the most principal groups, in the ring-free carbon trees.
  const chainTrees = treesOf(
      cs.filter(i => !ringAtoms.has(i)),
      cadj
    ).map(tree => ({ tree, held: mostCentersOnPath(tree, cadj, centers) })),
    bestTree = chainTrees.sort((left, right) => right.held - left.held)[0];
  const ringHeld = candidates[0]?.score[0] ?? -1,
    chainHeld = bestTree?.held ?? -1;
  let principalRings = null;
  if (candidates.length && (centers.length ? ringHeld > 0 && ringHeld >= chainHeld : true)) {
    if (!acceptRingTie && candidates.length > 1 && !compareScores(candidates[0].score, candidates[1].score))
      return null;
    principalRings = candidates[0].rings;
    // A ring assembly of more than two rings (terphenyl, P-28.3) is not provided here.
    if (principalRings.some(ring => identicalNeighbors(ring).some(other => !principalRings.includes(other))))
      return null;
    centers = heldBy(principalRings.flat());
  } else if (centers.length) {
    if (!bestTree?.held) return null;
    centers = centers.filter(center => bestTree.tree.has(center));
  }
  const principalCycle = principalRings?.[0] ?? null;
  const ringCore = principalRings ? principalRings.flat() : [];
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
    const supported = heteroRings || aromatic || principalRings.every(ring => unsaturation(ring)[0] === 0);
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
  } else {
    if (ringAtoms.size) {
      sideRingCore = [...ringAtoms];
      aromatic = false;
    }
    isCycle = false;
    // With a ring substituent, the parent chain is the ring-free carbon tree holding the principal
    // groups; carbons reached only through the ring belong to the ring substituent.
    pathCs = cs;
    if (ringAtoms.size) {
      const free = new Set(cs.filter(i => !ringAtoms.has(i))),
        seed = centers[0];
      if (seed === undefined) return null;
      const reached = new Set([seed]),
        todo = [seed];
      for (let p = 0; p < todo.length; p++)
        for (const edge of cadj.get(todo[p]))
          if (free.has(edge.i) && !reached.has(edge.i)) {
            reached.add(edge.i);
            todo.push(edge.i);
          }
      if (centers.some(center => !reached.has(center))) return null;
      pathCs = [...reached];
    }
    // The chain is chosen in a tree: carbons forming a ring here cannot be part of a chain.
    const pathSet = new Set(pathCs),
      pathEdges = cedges.filter(e => pathSet.has(e.a) && pathSet.has(e.c));
    if (pathEdges.length !== pathCs.length - 1) return null;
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
    skeleton: { allCs, cs, cset, cadj, cedges },
    hetero,
    hydrazideParentCarbonNeighbors,
    ringAtoms,
    ringCore,
    isCycle,
    aromatic,
    assembly,
    sideRingCore,
    parentPath,
    pathCs
  };
  principal.centers = centers;
  return parent;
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

/* The parent hydride (P-2) as a model: its kind, its atoms in the order of one numbering, and
   the numberings it admits. A chain is numbered from either end (P-31.1.1); every atom of a
   monocycle, benzene included, may take locant 1, in either direction (P-31.1.4). Fixed-numbered
   parents (fused, bridged, spiro systems; P-25.3, P-23.2.5, P-24.2) will add their own rule. */
/* The parent hydride (P-2) as a numbered object: its atoms in the order of one numbering, the
   locant of each position, its skeletal bonds and the numberings it admits. Chains, monocycles,
   benzene and ring assemblies of two identical monocycles (P-28) are its types. */
export function parentHydride(parent) {
  return {
    type: parent.assembly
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
    junction: parent.assembly?.junction ?? null
  };
}
export function hydrideLocant(hydride, k) {
  if (hydride.type !== 'assembly' || k < hydride.ringSize) return k + 1;
  return k - hydride.ringSize + 1 + PRIMED_LOCANT_OFFSET;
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
/* The most principal groups one chain of a carbon tree can hold (P-44.1.1): the best path between
   two of its atoms. */
function mostCentersOnPath(tree, cadj, centers) {
  const inTree = centers.filter(center => tree.has(center));
  if (inTree.length <= 1) return inTree.length;
  let best = 0;
  for (const start of tree) {
    // Paths from `start`: the number of centers on the path to every other atom of the tree.
    const count = new Map([[start, inTree.includes(start) ? 1 : 0]]),
      todo = [start];
    for (let p = 0; p < todo.length; p++)
      for (const edge of cadj.get(todo[p]))
        if (tree.has(edge.i) && !count.has(edge.i)) {
          count.set(edge.i, count.get(todo[p]) + (inTree.includes(edge.i) ? 1 : 0));
          todo.push(edge.i);
        }
    best = Math.max(best, ...count.values());
  }
  return best;
}
