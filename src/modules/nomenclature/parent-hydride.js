import { compareNumberingKeys } from './numbering.js';
import { carbonSkeletonComponents, collectSubstituentAtoms, joinsIdenticalRing } from './perception.js';
import { isBenzeneRing, perceiveRings } from './ring-perception.js';
import { suffixForm } from './suffixes.js';
/* P-44: selection of the parent hydride for substitutive names. */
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
export function selectParentSkeleton(view, groups, principal) {
  const { atoms, adj, edges, carbons: allCs } = view,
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
  // P-44.1.1: the parent ring is the one holding (or, for -carboxylic acid and the like, bearing) the
  // principal groups; P-44.1.2.2: without them a single ring outranks the chains. Several rings
  // without principal groups need ring-assembly or multiplicative names, not provided here.
  const attachable = Boolean(suffixForm(kind)?.attachedForm) && kind !== 'hydrazide';
  const holdsCenters = cycle =>
    centers.length > 0 &&
    centers.every(c => cycle.includes(c) || (attachable && adj[c].some(e => cycle.includes(e.i))));
  if (!centers.length && monocycles.length > 1) return null;
  for (const cycle of monocycles)
    for (const atom of cycle)
      for (const e of cadj.get(atom))
        if (!cycle.includes(e.i) && ringAtoms.has(e.i) && joinsIdenticalRing(atom, e.i, adj, atoms))
          return null;
  const principalCycle = centers.length ? monocycles.find(holdsCenters) : monocycles[0];
  const ringCore = principalCycle || [];
  let aromatic = Boolean(principalCycle) && isBenzeneRing(ringCore, adj, atoms);
  let parentPath = null,
    isCycle = false,
    sideRingCore = null,
    pathCs = null;
  if (principalCycle) {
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
        seed = centers.find(center => free.has(center));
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
  const parent = {
    skeleton: { allCs, cs, cset, cadj, cedges },
    hydrazideParentCarbonNeighbors,
    ringAtoms,
    ringCore,
    isCycle,
    aromatic,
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
  // Blue Book order: principal groups, chain length, unsaturation count/type, then locants.
  candidates.sort((a, b) => {
    const principalGroupsA = centers.filter(center => a.includes(center)).length,
      principalGroupsB = centers.filter(center => b.includes(center)).length;
    if (principalGroupsA !== principalGroupsB) return principalGroupsB - principalGroupsA;
    const x = pathUnsaturation(a),
      y = pathUnsaturation(b);
    return (
      b.length - a.length ||
      y.multiple - x.multiple ||
      y.doubles - x.doubles ||
      compareNumberingKeys(bestPriorityScore(a), bestPriorityScore(b)) ||
      compareNumberingKeys(bestPathScore(a), bestPathScore(b))
    );
  });
  parent.parentPath = candidates[0];
  return true;
}

/* The parent hydride (P-2) as a model: its kind, its atoms in the order of one numbering, and
   the numberings it admits. A chain is numbered from either end (P-31.1.1); every atom of a
   monocycle, benzene included, may take locant 1, in either direction (P-31.1.4). Fixed-numbered
   parents (fused, bridged, spiro systems; P-25.3, P-23.2.5, P-24.2) will add their own rule. */
export function parentHydride(parent) {
  return {
    type: !parent.isCycle ? 'chain' : parent.aromatic ? 'benzene' : 'monocycle',
    atoms: parent.parentPath,
    cyclic: parent.isCycle,
    aromatic: parent.aromatic
  };
}
const PARENT_NUMBERINGS = Object.freeze({
  chain: atoms => [atoms, atoms.slice().reverse()],
  monocycle: atoms => ringNumberings(atoms),
  benzene: atoms => ringNumberings(atoms)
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
  return PARENT_NUMBERINGS[hydride.type](hydride.atoms);
}
