/* P-23: the skeletons of von Baeyer ring systems (bridged polycyclic systems): the choice of main
   ring, main bridge and secondary bridges, the numberings they fix and the descriptor
   ("biciclo[2.2.1]", "triciclo[3.3.1.1^3,7]"), and the reverse, from a descriptor to the numbered
   skeleton. Heteroatoms, unsaturation and substituents are added by ring-system-hydrides.js and
   the general rules. Depends on no naming operation. */
import { IUPAC_STEMS, RETAINED_VON_BAEYER_STEMS } from './lexicon.js';
import { compareNumberingKeys } from './locants.js';

/* P-23.2.2: the number of rings is cited by a multiplying prefix before "ciclo". */
const RANK_NAMES = Object.freeze({
  2: 'biciclo',
  3: 'triciclo',
  4: 'tetraciclo',
  5: 'pentaciclo',
  6: 'hexaciclo'
});
const MAX_RANK = 6;
/* Bound on the bridge paths followed from one main ring, a guard on search cost. */
const MAX_PATH_STATES = 50000;

const edgeKey = (a, b) => (a < b ? a + ',' + b : b + ',' + a);

/* ----------------------------------------------------------------------- rings and bridges */

/* The simple cycles of a ring system, as atom lists in ring order. Every cycle is a sum of
   fundamental cycles of a spanning tree; with at most MAX_RANK of them, all 2^rank − 1 sums are
   examined and those forming one simple cycle kept. */
function simpleCycles(atoms, adj) {
  const parent = new Map([[atoms[0], null]]),
    depth = new Map([[atoms[0], 0]]),
    todo = [atoms[0]],
    treeEdges = new Set();
  for (let p = 0; p < todo.length; p++)
    for (const next of adj.get(todo[p]))
      if (!parent.has(next)) {
        parent.set(next, todo[p]);
        depth.set(next, depth.get(todo[p]) + 1);
        treeEdges.add(edgeKey(todo[p], next));
        todo.push(next);
      }
  const pathToRoot = atom => {
    const path = [];
    for (let at = atom; at !== null; at = parent.get(at)) path.push(at);
    return path;
  };
  const fundamental = [];
  for (const a of atoms)
    for (const b of adj.get(a))
      if (a < b && !treeEdges.has(edgeKey(a, b))) {
        const edges = new Set([edgeKey(a, b)]),
          up = [pathToRoot(a), pathToRoot(b)];
        for (const path of up)
          for (let k = 0; k < path.length - 1; k++) {
            const key = edgeKey(path[k], path[k + 1]);
            if (edges.has(key)) edges.delete(key);
            else edges.add(key);
          }
        fundamental.push(edges);
      }
  const cycles = [];
  for (let mask = 1; mask < 1 << fundamental.length; mask++) {
    const edges = new Set();
    fundamental.forEach((cycle, k) => {
      if (mask & (1 << k))
        for (const key of cycle)
          if (edges.has(key)) edges.delete(key);
          else edges.add(key);
    });
    const ring = cycleOrder(edges);
    if (ring) cycles.push(ring);
  }
  return cycles;
}
/* The atoms of an edge set in ring order, when the edges form one simple cycle; null otherwise. */
function cycleOrder(edges) {
  const around = new Map();
  for (const key of edges) {
    const [a, b] = key.split(',').map(Number);
    for (const [x, y] of [
      [a, b],
      [b, a]
    ]) {
      if (!around.has(x)) around.set(x, []);
      around.get(x).push(y);
    }
  }
  if ([...around.values()].some(list => list.length !== 2)) return null;
  const start = around.keys().next().value,
    ring = [start];
  let previous = null,
    current = start;
  for (;;) {
    const next = around.get(current).find(atom => atom !== previous);
    if (next === start) break;
    ring.push(next);
    previous = current;
    current = next;
  }
  return ring.length === around.size ? ring : null;
}
/* P-23.1.4, P-23.1.6: the bridges of a set of atoms already placed (`placed`): paths between two
   different placed atoms whose inner atoms are not placed, over bonds not yet used. A bond
   between two placed atoms is a bridge of no atoms. Returns null when the search is too long. */
function bridgesFrom(placed, adj, usedEdges) {
  const found = [],
    seen = new Set();
  let states = 0;
  for (const start of placed) {
    const path = [start],
      inPath = new Set(path);
    const walk = current => {
      if (++states > MAX_PATH_STATES) return false;
      for (const next of adj.get(current)) {
        if (usedEdges.has(edgeKey(current, next)) || inPath.has(next)) continue;
        if (placed.has(next)) {
          if (next === start) continue;
          const bridge = [...path, next],
            signature = bridge
              .slice(0, -1)
              .map((atom, k) => edgeKey(atom, bridge[k + 1]))
              .sort()
              .join('|');
          if (!seen.has(signature)) {
            seen.add(signature);
            found.push(bridge);
          }
          continue;
        }
        path.push(next);
        inPath.add(next);
        if (!walk(next)) return false;
        path.pop();
        inPath.delete(next);
      }
      return true;
    };
    if (!walk(start)) return null;
  }
  return found;
}
/* P-23.1.6 – P-23.1.8: the ways to divide the bonds left by the main ring and main bridge into
   secondary bridges, each linking two atoms already placed (independent when both are in the main
   ring or main bridge, dependent otherwise). Each way: [{path, independent}]. */
function secondaryDecompositions(baseAtoms, adj, baseEdges, bondCount) {
  const results = [],
    visited = new Set(),
    signature = path =>
      path
        .slice(0, -1)
        .map((atom, k) => edgeKey(atom, path[k + 1]))
        .sort()
        .join('|');
  const extend = (placed, used, bridges) => {
    // A division is the same whatever the order its bridges were found in.
    const state = bridges
      .map(bridge => signature(bridge.path))
      .sort()
      .join('/');
    if (visited.has(state)) return true;
    visited.add(state);
    if (used.size === bondCount) {
      results.push(bridges);
      return true;
    }
    const options = bridgesFrom(placed, adj, used);
    if (!options) return false;
    for (const path of options) {
      const nextPlaced = new Set(placed),
        nextUsed = new Set(used);
      for (const atom of path) nextPlaced.add(atom);
      for (let k = 0; k < path.length - 1; k++) nextUsed.add(edgeKey(path[k], path[k + 1]));
      const independent = baseAtoms.has(path[0]) && baseAtoms.has(path.at(-1));
      if (!extend(nextPlaced, nextUsed, [...bridges, { path, independent }])) return false;
    }
    return true;
  };
  return extend(new Set(baseAtoms), new Set(baseEdges), []) ? results : null;
}

/* ---------------------------------------------------------------------------------- numbering */

/* P-23.2.5.2, P-23.2.6.3, P-23.2.6.4: the atoms of the secondary bridges are numbered after those
   of the main ring and main bridge, continuing from the highest number used. Independent bridges
   are numbered before dependent ones; of the bridges whose two ends are numbered, the one linked
   to the highest-numbered bridgehead comes first, then the one whose other bridgehead is higher
   (P-23.2.6.4.1), then the longer (P-23.2.6.4.2). A bridge is numbered from the end nearer its
   higher-numbered bridgehead.
   Each bridge is {ends: [x, y], inner: [atoms from x to y], independent}, its ends being atoms
   whose locants `locantOf` gives once they are numbered; `locantOf` (atom → locant) is extended in
   place. Returns the inner atoms in the order numbered, or null when a bridge can never be. */
function numberSecondaryBridges(bridges, locantOf, firstLocant) {
  const order = [],
    left = bridges.slice(),
    ends = bridge => bridge.ends.map(atom => locantOf.get(atom)),
    // Higher bridgehead, then the other bridgehead, then the length: the greater first.
    priority = bridge => {
      const [x, y] = ends(bridge);
      return [Math.max(x, y), Math.min(x, y), bridge.inner.length];
    },
    before = (a, b) => {
      const [p, q] = [priority(a), priority(b)];
      return p[0] - q[0] || p[1] - q[1] || p[2] - q[2];
    };
  let next = firstLocant;
  while (left.length) {
    const ready = left.filter(bridge => ends(bridge).every(loc => loc !== undefined));
    if (!ready.length) return null;
    const pool = ready.some(bridge => bridge.independent)
        ? ready.filter(bridge => bridge.independent)
        : ready,
      chosen = pool.reduce((best, bridge) => (before(bridge, best) > 0 ? bridge : best));
    left.splice(left.indexOf(chosen), 1);
    const [x, y] = ends(chosen),
      inner = x > y ? chosen.inner : chosen.inner.slice().reverse();
    for (const atom of inner) {
      locantOf.set(atom, next++);
      order.push(atom);
    }
  }
  return order;
}
/* P-23.2.3: the main ring and main bridge are numbered from a main bridgehead, first around the
   longer segment of the main ring to the other main bridgehead, then around the shorter segment,
   then along the main bridge from the atom nearer bridgehead 1. Each way: {order, lengths}. */
function bicyclicNumberings(ring, main) {
  const numberings = [];
  for (const [first, second] of [
    [main[0], main.at(-1)],
    [main.at(-1), main[0]]
  ]) {
    const from = ring.indexOf(first),
      to = ring.indexOf(second),
      size = ring.length,
      segments = [1, -1].map(direction => {
        const inner = [];
        for (let k = (from + direction + size) % size; k !== to; k = (k + direction + size) % size)
          inner.push(ring[k]);
        return inner;
      }),
      bridge = main[0] === first ? main.slice(1, -1) : main.slice(1, -1).reverse();
    for (const [long, short] of [segments, segments.slice().reverse()]) {
      if (long.length < short.length) continue;
      numberings.push({
        order: [first, ...long, second, ...short.slice().reverse(), ...bridge],
        lengths: [long.length, short.length, bridge.length]
      });
    }
  }
  return numberings;
}
/* P-23.2.6.1: the secondary bridges as cited, each {length, locants: [low, high], independent}:
   independent ones before dependent ones, each group in decreasing order of size; bridges of one
   size in the order giving the lowest superscripts (P-23.2.6.2.5). */
function citedBridges(bridges, locantOf) {
  return bridges
    .map(({ path, independent }) => ({
      length: path.length - 2,
      locants: [locantOf.get(path[0]), locantOf.get(path.at(-1))].sort((a, b) => a - b),
      independent
    }))
    .sort(
      (a, b) =>
        Number(b.independent) - Number(a.independent) ||
        b.length - a.length ||
        a.locants[0] - b.locants[0] ||
        a.locants[1] - b.locants[1]
    );
}
/* The descriptor between brackets: "2.2.1", "3.3.1.1^3,7". */
function descriptorText(lengths, cited) {
  return [...lengths, ...cited.map(bridge => bridge.length + '^' + bridge.locants.join(','))].join('.');
}
/* ----------------------------------------------------------------------------- the system */

/* The numberings of a von Baeyer system given as its atoms and their neighbors within it (a
   Map): {stem, orders}, `stem` being the name before the unsaturation ending ("biciclo[2.2.1]hept")
   and `orders` the atom orders the criteria of P-23.2 admit, which all give that descriptor. Null
   when the system has no von Baeyer name here: a spiro system (P-24), more than MAX_RANK rings, or
   a size without a stem. */
export function vonBaeyerNumberings(atoms, adj) {
  const bondCount = atoms.reduce((sum, atom) => sum + adj.get(atom).length, 0) / 2,
    rank = bondCount - atoms.length + 1;
  if (rank < 2 || rank > MAX_RANK || !IUPAC_STEMS[atoms.length]) return null;
  const cycles = simpleCycles(atoms, adj),
    // P-23.2.1: the main ring contains as many skeletal atoms as possible.
    largest = Math.max(...cycles.map(ring => ring.length)),
    candidates = [];
  for (const ring of cycles.filter(cycle => cycle.length === largest)) {
    const ringEdges = ring.map((atom, k) => edgeKey(atom, ring[(k + 1) % ring.length])),
      mains = bridgesFrom(new Set(ring), adj, new Set(ringEdges));
    if (!mains?.length) return null;
    // P-23.2.4: the main bridge is as large as possible.
    const longest = Math.max(...mains.map(path => path.length));
    for (const main of mains.filter(path => path.length === longest)) {
      const baseAtoms = new Set([...ring, ...main]),
        baseEdges = [...ringEdges, ...main.slice(0, -1).map((atom, k) => edgeKey(atom, main[k + 1]))],
        decompositions = secondaryDecompositions(baseAtoms, adj, baseEdges, bondCount);
      if (!decompositions) return null;
      for (const secondary of decompositions)
        for (const { order: base, lengths } of bicyclicNumberings(ring, main)) {
          const locantOf = new Map(base.map((atom, k) => [atom, k + 1])),
            rest = numberSecondaryBridges(
              secondary.map(({ path, independent }) => ({
                ends: [path[0], path.at(-1)],
                inner: path.slice(1, -1),
                independent
              })),
              locantOf,
              base.length + 1
            );
          if (!rest) continue;
          const order = [...base, ...rest],
            cited = citedBridges(secondary, locantOf),
            independent = cited.filter(bridge => bridge.independent),
            superscripts = cited.flatMap(bridge => bridge.locants);
          candidates.push({
            order,
            lengths,
            cited,
            key: [
              [-main.length],
              // P-23.2.6.2.1: the main ring divided as symmetrically as possible.
              [lengths[0] - lengths[1]],
              // P-23.2.6.2.2: independent secondary bridges as long as possible.
              independent.map(bridge => -bridge.length),
              // P-23.2.6.2.3: as few dependent secondary bridges as possible.
              [cited.length - independent.length],
              // P-23.2.6.2.4, P-23.2.6.2.5: superscripts as low as possible, as a set and then
              // in order of citation.
              superscripts.slice().sort((a, b) => a - b),
              superscripts
            ]
          });
        }
    }
  }
  if (!candidates.length) return null;
  const best = candidates.reduce((low, item) => (compareNumberingKeys(item.key, low.key) < 0 ? item : low));
  return {
    stem: RANK_NAMES[rank] + '[' + descriptorText(best.lengths, best.cited) + ']' + IUPAC_STEMS[atoms.length],
    orders: candidates.filter(item => !compareNumberingKeys(item.key, best.key)).map(item => item.order)
  };
}

/* ------------------------------------------------------------------------------- reading */

/* P-23.2.6.1: "a.b.c" with secondary bridges "l^x,y" (also written "l^{x,y}"): {lengths, bridges}
   or null when the descriptor is not well formed. */
function parseDescriptor(text) {
  const parts = text.split('.');
  if (parts.length < 3) return null;
  const lengths = parts.slice(0, 3).map(Number);
  if (
    lengths.some(value => !Number.isInteger(value) || value < 0) ||
    lengths[0] < lengths[1] ||
    lengths[1] < lengths[2] ||
    lengths[1] < 1
  )
    return null;
  const bridges = [];
  for (const part of parts.slice(3)) {
    const match = /^(\d+)\^\{?(\d+),(\d+)\}?$/.exec(part);
    if (!match || +match[2] >= +match[3]) return null;
    bridges.push({ length: +match[1], locants: [+match[2], +match[3]] });
  }
  return { lengths, bridges };
}
/* The numbered skeleton a descriptor describes, as positions (0-based) and bonds, numbered by the
   rules of P-23.2.3 and P-23.2.6.3 (those used by perceiveVonBaeyerSystem). Null when the
   descriptor names no system: a superscript locant not yet numbered, for instance. */
function skeletonOfDescriptor({ lengths, bridges }) {
  const [a, b, c] = lengths,
    baseSize = a + b + c + 2,
    bonds = [];
  for (let k = 1; k <= a + b + 1; k++) bonds.push([k, k + 1]);
  bonds.push([a + b + 2, 1]);
  const mainBridge = [1, ...Array.from({ length: c }, (_, k) => a + b + 3 + k), a + 2];
  for (let k = 0; k < mainBridge.length - 1; k++) bonds.push([mainBridge[k], mainBridge[k + 1]]);
  // Atoms are named by their locants; the inner atoms of the secondary bridges are numbered by
  // the general rule, and a superscript names an atom once it is numbered.
  const locantOf = new Map(Array.from({ length: baseSize }, (_, k) => [k + 1, k + 1])),
    byLocant = locant => (locant <= baseSize ? locant : [...locantOf].find(([, loc]) => loc === locant)?.[0]);
  let nextInner = -1;
  const secondary = bridges.map(({ length, locants }) => ({
    locants,
    inner: Array.from({ length }, () => nextInner--),
    independent: locants[1] <= baseSize,
    get ends() {
      return this.locants.map(byLocant);
    }
  }));
  if (!numberSecondaryBridges(secondary, locantOf, baseSize + 1)) return null;
  for (const bridge of secondary) {
    const path = [bridge.locants[0], ...bridge.inner.map(atom => locantOf.get(atom)), bridge.locants[1]];
    for (let k = 0; k < path.length - 1; k++) bonds.push([path[k], path[k + 1]]);
  }
  const size = baseSize + bridges.reduce((sum, bridge) => sum + bridge.length, 0);
  return { size, bonds: bonds.map(pair => pair.map(loc => loc - 1).sort((x, y) => x - y)) };
}
const VON_BAEYER_NAME = /(biciclo|triciclo|tetraciclo|pentaciclo|hexaciclo)\[([\d.,^{}]+)\]/g;
/* The von Baeyer skeletons named in `text`: [{at, end, stem, size, bonds}] where
   text.slice(at, end) is the name before its unsaturation ending ("biciclo[2.2.1]hept") and
   `bonds` are pairs of positions (0-based, lower first). */
export function readVonBaeyerSkeletons(text) {
  const found = [];
  for (const match of text.matchAll(VON_BAEYER_NAME)) {
    const parsed = parseDescriptor(match[2]);
    if (!parsed || RANK_NAMES[parsed.bridges.length + 2] !== match[1]) continue;
    const skeleton = skeletonOfDescriptor(parsed),
      stem = skeleton && IUPAC_STEMS[skeleton.size],
      after = match.index + match[0].length;
    if (!stem || !text.startsWith(stem, after)) continue;
    found.push({ at: match.index, end: after + stem.length, stem: match[0] + stem, ...skeleton });
  }
  // P-23.7: adamantano, cubano.
  for (const [stem, retained] of Object.entries(RETAINED_VON_BAEYER_STEMS))
    for (const match of text.matchAll(new RegExp(retained + '(?=an)', 'g'))) {
      const [skeleton] = readVonBaeyerSkeletons(stem);
      found.push({ ...skeleton, at: match.index, end: match.index + retained.length });
    }
  return found;
}
