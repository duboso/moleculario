import { implicitH } from '../chemistry.js';
import { findRings } from '../graph.js';
import { rethrowUnlessRefusal } from './errors.js';
import { pairInPerfectMatchings } from './ring-matching.js';
import {
  cipDoubleDescriptor,
  cipGraphContext,
  cipTetraDescriptor,
  normalizeNonStereogenicTetrahedralMarks
} from './cip.js';
/* Every naming rule records the exact source vertices and edges represented by its parent, suffixes and prefixes. */
export function createIUPACCoverageLedger(atoms, edges, adj) {
  const key = (a, b) => (a < b ? a + ',' + b : b + ',' + a),
    sourceEdges = new Set(edges.map(edge => key(edge.a, edge.c))),
    coveredAtoms = new Set(),
    coveredEdges = new Set();
  const markBond = (a, b) => {
    const edgeKey = key(a, b);
    if (!sourceEdges.has(edgeKey)) return false;
    coveredEdges.add(edgeKey);
    return true;
  };
  const markAtom = index => {
    if (!Number.isInteger(index) || index < 0 || index >= atoms.length) return false;
    coveredAtoms.add(index);
    if (atoms[index].el !== 'H')
      for (const edge of adj[index] || [])
        if (atoms[edge.i].el === 'H') {
          coveredAtoms.add(edge.i);
          if (!markBond(index, edge.i)) return false;
        }
    return true;
  };
  const markGroup = indices => {
    const group = indices instanceof Set ? indices : new Set(indices);
    for (const index of group) if (!markAtom(index)) return false;
    for (const edge of edges)
      if (group.has(edge.a) && group.has(edge.c) && !markBond(edge.a, edge.c)) return false;
    return true;
  };
  const markAttachedFragment = (fragment, anchors, expectedAnchor, expectedRoot) => {
    const group = fragment instanceof Set ? fragment : new Set(fragment),
      anchorSet = anchors instanceof Set ? anchors : new Set(anchors),
      boundary = [];
    for (const edge of edges) {
      if ((group.has(edge.a) && anchorSet.has(edge.c)) || (group.has(edge.c) && anchorSet.has(edge.a)))
        boundary.push(edge);
    }
    if (boundary.length !== 1) return false;
    const edge = boundary[0],
      matches =
        (edge.a === expectedAnchor && edge.c === expectedRoot) ||
        (edge.c === expectedAnchor && edge.a === expectedRoot);
    if (!matches || !markGroup(group)) return false;
    return markBond(edge.a, edge.c);
  };
  const complete = () =>
    coveredAtoms.size === atoms.length && edges.every(edge => coveredEdges.has(key(edge.a, edge.c)));
  return { markAtom, markBond, markGroup, markAttachedFragment, complete, coveredAtoms, coveredEdges };
}
export function iupacCoverageEdgesFromAdj(adj) {
  const edges = [];
  for (let a = 0; a < adj.length; a++)
    for (const edge of adj[a]) if (a < edge.i) edges.push({ a, c: edge.i, o: edge.o });
  return edges;
}
/* The ring bonds of a partly hydrogenated ring system that are double in some of its Kekulé
   structures and single in others (the benzene ring of 1H-indene, of tetralin): its ring atoms
   with one ring double bond, paired by the perfect matchings of their ring bonds. The structure
   is the same whichever of those structures was drawn. */
function alternatingBonds(componentBonds) {
  const key = (a, b) => (a < b ? a + ',' + b : b + ',' + a),
    doubles = new Map();
  for (const bond of componentBonds)
    if (bond.o === 2) for (const atom of [bond.a, bond.b]) doubles.set(atom, (doubles.get(atom) || 0) + 1);
  const matched = new Set([...doubles].filter(([, count]) => count === 1).map(([atom]) => atom)),
    neighbors = new Map([...matched].map(atom => [atom, []])),
    candidates = [];
  for (const bond of componentBonds)
    if (matched.has(bond.a) && matched.has(bond.b) && (bond.o === 1 || bond.o === 2)) {
      neighbors.get(bond.a).push(bond.b);
      neighbors.get(bond.b).push(bond.a);
      candidates.push(bond);
    }
  const alternating = [];
  for (const bond of candidates) {
    const found = pairInPerfectMatchings(matched, atom => neighbors.get(atom), bond.a, bond.b);
    if (found.with && found.without) alternating.push(key(bond.a, bond.b));
  }
  return alternating;
}
export function namedGraphsEquivalent(source, candidate) {
  const pairKey = (a, b) => (a < b ? a + ',' + b : b + ',' + a);
  function prepare(graph) {
    if (!graph || !Array.isArray(graph.atoms) || !Array.isArray(graph.bonds)) return null;
    const idToIndex = new Map(graph.atoms.map((atom, i) => [atom.id === undefined ? i : atom.id, i]));
    if (idToIndex.size !== graph.atoms.length) return null;
    const atoms = graph.atoms.map((atom, i) => ({
      ...atom,
      id: atom.id === undefined ? i : atom.id,
      stereo: atom.stereo ? { ...atom.stereo, refs: atom.stereo.refs.slice() } : null
    }));
    const bonds = [];
    for (const bond of graph.bonds) {
      const a = idToIndex.has(bond.a) ? idToIndex.get(bond.a) : bond.a,
        b = idToIndex.has(bond.b) ? idToIndex.get(bond.b) : bond.b;
      if (
        !Number.isInteger(a) ||
        !Number.isInteger(b) ||
        a < 0 ||
        b < 0 ||
        a >= atoms.length ||
        b >= atoms.length ||
        a === b
      )
        return null;
      const dirFrom =
        bond.dirFrom === undefined
          ? undefined
          : idToIndex.has(bond.dirFrom)
            ? idToIndex.get(bond.dirFrom)
            : bond.dirFrom;
      bonds.push({ ...bond, a, b, dirFrom });
    }
    const base = { atoms, bonds };
    normalizeNonStereogenicTetrahedralMarks(base);
    const adj = atoms.map(() => []),
      bondSums = new Array(atoms.length).fill(0),
      bondByKey = new Map();
    for (const bond of bonds) {
      const key = pairKey(bond.a, bond.b);
      if (bondByKey.has(key)) return null;
      bondByKey.set(key, bond);
      adj[bond.a].push(bond.b);
      adj[bond.b].push(bond.a);
      bondSums[bond.a] += bond.o;
      bondSums[bond.b] += bond.o;
    }
    const implicitHydrogens = atoms.map((atom, i) => {
      const h = Number.isInteger(atom.hx)
        ? atom.hx
        : Number.isInteger(atom.hExplicit)
          ? atom.hExplicit
          : implicitH(atom.el, atom.q || 0, bondSums[i]);
      return Number.isInteger(h) && h >= 0 ? h : null;
    });
    if (implicitHydrogens.some(h => h === null)) return null;
    const totalHydrogens = atoms.map(
      (atom, i) => implicitHydrogens[i] + adj[i].filter(j => atoms[j].el === 'H').length
    );
    const aromaticBonds = new Set(),
      cycleEdges = new Set(),
      ringAdj = atoms.map(() => []),
      smallRingBonds = new Set();
    for (const ring of findRings(
      atoms.length,
      bonds.map(bond => [bond.a, bond.b])
    ))
      for (let k = 0; k < ring.length; k++) {
        const a = ring[k],
          b = ring[(k + 1) % ring.length],
          key = pairKey(a, b);
        if (ring.length < 8) smallRingBonds.add(key);
        if (cycleEdges.has(key)) continue;
        cycleEdges.add(key);
        ringAdj[a].push(b);
        ringAdj[b].push(a);
      }
    const ringSeen = new Uint8Array(atoms.length);
    for (let start = 0; start < atoms.length; start++)
      if (ringAdj[start].length && !ringSeen[start]) {
        const component = [start];
        ringSeen[start] = 1;
        for (let p = 0; p < component.length; p++)
          for (const next of ringAdj[component[p]])
            if (!ringSeen[next]) {
              ringSeen[next] = 1;
              component.push(next);
            }
        const members = new Set(component),
          componentBonds = bonds.filter(
            bond => members.has(bond.a) && members.has(bond.b) && cycleEdges.has(pairKey(bond.a, bond.b))
          );
        if (!componentBonds.length) continue;
        const allAromatic = componentBonds.every(bond => bond.o === 1.5);
        const kekulePattern =
          componentBonds.every(bond => bond.o === 1 || bond.o === 1.5 || bond.o === 2) &&
          component.every(i => {
            const atom = atoms[i],
              expected =
                atom.el === 'C'
                  ? 1
                  : atom.el === 'N'
                    ? totalHydrogens[i] > 0 && (atom.q || 0) === 0
                      ? 0
                      : 1
                    : ['O', 'S', 'Se'].includes(atom.el)
                      ? (atom.q || 0) > 0
                        ? 1
                        : 0
                      : atom.el === 'P'
                        ? 1
                        : null;
            if (expected === null) return false;
            return (
              componentBonds.filter(bond => (bond.a === i || bond.b === i) && bond.o === 2).length ===
              expected
            );
          });
        if (allAromatic || kekulePattern)
          for (const bond of componentBonds) aromaticBonds.add(pairKey(bond.a, bond.b));
        else for (const key of alternatingBonds(componentBonds)) aromaticBonds.add(key);
      }
    const tetra = atoms.map((atom, i) => {
      if (!atom.stereo) return null;
      try {
        return cipTetraDescriptor(cipGraphContext(base), i);
      } catch (error) {
        rethrowUnlessRefusal(error);
        return null;
      }
    });
    if (atoms.some((atom, i) => atom.stereo && !tetra[i])) return null;
    const doubleStereo = new Map();
    // P-93.5.1.4.1: a double bond in a ring of fewer than eight atoms has no E/Z descriptor, and
    // an aromatic bond is compared without one.
    for (const bond of bonds)
      if (bond.o === 2 && !smallRingBonds.has(pairKey(bond.a, bond.b))) {
        let descriptor = null;
        try {
          descriptor = cipDoubleDescriptor(cipGraphContext(base), bond);
        } catch (error) {
          rethrowUnlessRefusal(error);
          return null;
        }
        if (descriptor) doubleStereo.set(pairKey(bond.a, bond.b), descriptor);
      }
    const nodes = atoms.map((atom, i) =>
      JSON.stringify([
        atom.el,
        atom.q || 0,
        atom.isotope || 0,
        totalHydrogens[i],
        Math.round((bondSums[i] + implicitHydrogens[i]) * 2) / 2,
        tetra[i] || ''
      ])
    );
    const edgeLabels = new Map();
    for (const bond of bonds) {
      const key = pairKey(bond.a, bond.b),
        order = aromaticBonds.has(key) ? 'aromatic' : String(bond.o),
        stereo = aromaticBonds.has(key) ? '' : doubleStereo.get(key) || '';
      edgeLabels.set(key, order + ':' + stereo);
    }
    for (let i = 0; i < implicitHydrogens.length; i++)
      for (let h = 0; h < implicitHydrogens[i]; h++) {
        const hydrogen = nodes.length;
        nodes.push(JSON.stringify(['H', 0, 0, 0, 1, '']));
        edgeLabels.set(pairKey(i, hydrogen), '1:');
      }
    if (nodes.length > 360) return null;
    const neighbors = nodes.map(() => []);
    for (const [key, label] of edgeLabels) {
      const [a, b] = key.split(',').map(Number);
      neighbors[a].push({ i: b, label });
      neighbors[b].push({ i: a, label });
    }
    const labels = nodes.map((label, i) => JSON.stringify([label, neighbors[i].length]));
    return { labels, neighbors, edgeLabels };
  }
  const left = prepare(source),
    right = prepare(candidate);
  if (!left || !right || left.labels.length !== right.labels.length) return false;
  const n = left.labels.length;
  function colorize(a, b) {
    const unique = [...new Set([...a, ...b])].sort(),
      ids = new Map(unique.map((value, i) => [value, i]));
    return [a.map(value => ids.get(value)), b.map(value => ids.get(value))];
  }
  let [colorsA, colorsB] = colorize(left.labels, right.labels);
  function hist(colors) {
    const counts = new Map();
    for (const color of colors) counts.set(color, (counts.get(color) || 0) + 1);
    return [...counts]
      .sort((a, b) => a[0] - b[0])
      .map(pair => pair.join(':'))
      .join('|');
  }
  if (hist(colorsA) !== hist(colorsB)) return false;
  for (let round = 0; round < n; round++) {
    const signature = (graph, colors) =>
      graph.labels.map(
        (label, i) =>
          label +
          '|' +
          graph.neighbors[i]
            .map(edge => edge.label + ':' + colors[edge.i])
            .sort()
            .join(',')
      );
    const [nextA, nextB] = colorize(signature(left, colorsA), signature(right, colorsB));
    const stable =
      nextA.every((color, i) => color === colorsA[i]) && nextB.every((color, i) => color === colorsB[i]);
    colorsA = nextA;
    colorsB = nextB;
    if (hist(colorsA) !== hist(colorsB)) return false;
    if (stable) break;
  }
  const targetsByColor = new Map();
  for (let j = 0; j < n; j++) {
    if (!targetsByColor.has(colorsB[j])) targetsByColor.set(colorsB[j], []);
    targetsByColor.get(colorsB[j]).push(j);
  }
  const mapping = new Int32Array(n);
  mapping.fill(-1);
  const used = new Uint8Array(n),
    searchLimit = 100000;
  let states = 0;
  const edge = (graph, a, b) => graph.edgeLabels.get(pairKey(a, b)) ?? null;
  /* j can be the image of i when every bond between i and an atom already mapped has the same
     label as the bond between their images, and j has no other bond to a mapped atom. */
  function compatible(i, j) {
    if (left.labels[i] !== right.labels[j] || colorsA[i] !== colorsB[j] || used[j]) return false;
    let mappedNeighbors = 0;
    for (const { i: k, label } of left.neighbors[i])
      if (mapping[k] >= 0) {
        if (edge(right, j, mapping[k]) !== label) return false;
        mappedNeighbors++;
      }
    for (const { i: k } of right.neighbors[j]) if (used[k]) mappedNeighbors--;
    return mappedNeighbors === 0;
  }
  function search(depth) {
    if (depth === n) return true;
    if (++states > searchLimit) return false;
    let chosen = -1,
      options = null;
    for (let i = 0; i < n; i++)
      if (mapping[i] < 0) {
        const available = targetsByColor.get(colorsA[i]).filter(j => compatible(i, j));
        if (!available.length) return false;
        if (options === null || available.length < options.length) {
          chosen = i;
          options = available;
          if (available.length === 1) break;
        }
      }
    for (const j of options) {
      mapping[chosen] = j;
      used[j] = 1;
      if (search(depth + 1)) return true;
      used[j] = 0;
      mapping[chosen] = -1;
    }
    return false;
  }
  return search(0);
}
