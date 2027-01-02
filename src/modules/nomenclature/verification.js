import { hydrogensOf } from '../chemistry.js';
import { findRings } from '../graph.js';
import { workingAtom } from './working-atom.js';
import { rethrowUnlessRefusal } from './errors.js';
import {
  alternatingPairs,
  bondShiftParts,
  hasLonePairOf,
  localizedPairs,
  pairKey,
  ringSystemOf
} from './bond-shift.js';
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
/* A ring system of a structure, by its ring bonds, for bond-shift.js. */
export function kekuleSystem(atoms, ringBonds) {
  const doubled = new Set(ringBonds.filter(bond => bond.o === 2).map(bond => pairKey(bond.a, bond.b)));
  return ringSystemOf(
    ringBonds.filter(bond => bond.o === 1 || bond.o === 2).map(bond => [bond.a, bond.b]),
    (a, b) => doubled.has(pairKey(a, b)),
    atom => (atoms[atom].q || 0) <= 0 && hasLonePairOf(atoms[atom].el)
  );
}
/* What tells an atom from others: its element, charge, isotope, hydrogen atoms, bonding number and
   descriptor, in one text. */
const nodeLabel = (...parts) => parts.join(' ');
const IMPLICIT_HYDROGEN = nodeLabel('H', 0, 0, 0, 1, '');
export function namedGraphsEquivalent(source, candidate) {
  return correspondenceOfNamedGraphs(source, candidate) !== null;
}
/* The candidate atom of each source atom (indices) in two equivalent structures, or null when they
   are not equivalent. The hydrogen atoms one of them does not draw are numbered after its atoms. */
export function correspondenceOfNamedGraphs(source, candidate) {
  return correspondencesOfNamedGraphs(source, candidate, 1)[0] ?? null;
}
/* Up to `limit` of the correspondences, those that differ only in the hydrogen atoms as one. */
export function correspondencesOfNamedGraphs(source, candidate, limit) {
  function prepare(graph) {
    if (!graph || !Array.isArray(graph.atoms) || !Array.isArray(graph.bonds)) return null;
    const idToIndex = new Map(graph.atoms.map((atom, i) => [atom.id === undefined ? i : atom.id, i]));
    if (idToIndex.size !== graph.atoms.length) return null;
    const atoms = graph.atoms.map((atom, i) => workingAtom(atom, atom.id === undefined ? i : atom.id));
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
      const h = hydrogensOf(atom, bondSums[i]);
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
        /* The ring bonds double in some Kekulé structures and single in others are alike, as all those of an
           aromatic system are, whichever structure was drawn: the benzene ring of 1H-indene, of tetralin. Those
           that no structure of the one drawn shifts are not (P-25.7.1.2), except in a ring system that bears
           nothing, whose name does not tell them (localized-bonds.js). */
        const keysOf = pairs => pairs.map(pair => pairKey(...pair)),
          system = kekuleSystem(atoms, componentBonds),
          isBare = atoms.every((atom, i) => atom.el === 'H' || members.has(i)),
          localized = new Set(
            allAromatic || isBare
              ? []
              : bondShiftParts(system).flatMap(part => keysOf(localizedPairs(part.pairs, part.drawn)))
          ),
          alike =
            allAromatic || (kekulePattern && !localized.size)
              ? componentBonds.map(bond => pairKey(bond.a, bond.b))
              : keysOf(alternatingPairs(system));
        for (const key of alike) if (!localized.has(key)) aromaticBonds.add(key);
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
      nodeLabel(
        atom.el,
        atom.q || 0,
        atom.isotope || 0,
        totalHydrogens[i],
        Math.round((bondSums[i] + implicitHydrogens[i]) * 2) / 2,
        tetra[i] || ''
      )
    );
    const edgeLabels = new Map(),
      links = [],
      link = (a, b, label) => {
        edgeLabels.set(pairKey(a, b), label);
        links.push([a, b, label]);
      };
    for (const bond of bonds) {
      const key = pairKey(bond.a, bond.b),
        order = aromaticBonds.has(key) ? 'aromatic' : String(bond.o),
        stereo = aromaticBonds.has(key) ? '' : doubleStereo.get(key) || '';
      link(bond.a, bond.b, order + ':' + stereo);
    }
    for (let i = 0; i < implicitHydrogens.length; i++)
      for (let h = 0; h < implicitHydrogens[i]; h++) {
        const hydrogen = nodes.length;
        nodes.push(IMPLICIT_HYDROGEN);
        link(i, hydrogen, '1:');
      }
    if (nodes.length > 360) return null;
    const neighbors = nodes.map(() => []);
    for (const [a, b, label] of links) {
      neighbors[a].push({ i: b, label });
      neighbors[b].push({ i: a, label });
    }
    const labels = nodes.map((label, i) => label + ' ' + neighbors[i].length);
    return { labels, neighbors, edgeLabels };
  }
  const left = prepare(source),
    right = prepare(candidate);
  if (!left || !right || left.labels.length !== right.labels.length) return [];
  const n = left.labels.length;
  // Colours of the atoms of both structures, refined by those of their neighbours until they tell
  // apart no more atoms. The same signature has the same colour on both sides, and each signature
  // starts with the colour before, so that the classes only split and their number says when to stop.
  function colorize(a, b) {
    const ids = new Map(),
      color = value => {
        let id = ids.get(value);
        if (id === undefined) ids.set(value, (id = ids.size));
        return id;
      };
    return [a.map(color), b.map(color), ids.size];
  }
  let [colorsA, colorsB, classes] = colorize(left.labels, right.labels);
  const sameCounts = () => {
    const balance = new Int32Array(classes);
    for (const color of colorsA) balance[color]++;
    for (const color of colorsB) balance[color]--;
    return balance.every(count => count === 0);
  };
  if (!sameCounts()) return [];
  const signatures = (graph, colors) =>
    graph.neighbors.map(
      (list, i) =>
        colors[i] +
        '|' +
        list
          .map(edge => edge.label + colors[edge.i])
          .sort()
          .join(',')
    );
  for (;;) {
    const before = classes;
    [colorsA, colorsB, classes] = colorize(signatures(left, colorsA), signatures(right, colorsB));
    if (!sameCounts()) return [];
    if (classes === before) break;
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
  const found = [];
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
    if (depth === n) return found.push(mapping.slice()) === limit;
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
    // The hydrogen atoms of an atom are alike.
    if (left.labels[chosen].startsWith('H ') && limit > 1) options = options.slice(0, 1);
    for (const j of options) {
      mapping[chosen] = j;
      used[j] = 1;
      if (search(depth + 1)) return true;
      used[j] = 0;
      mapping[chosen] = -1;
    }
    return false;
  }
  search(0);
  return found;
}
