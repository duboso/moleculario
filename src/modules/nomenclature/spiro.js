/* P-24.2: the skeletons of spiro ring systems made of monocycles only ("espiro[4.5]dec",
   "dispiro[4.1.4^7.2^5]tridec"): the numberings P-24.2.1 – P-24.2.3 admit, the descriptor, and the
   reverse, from a descriptor to the numbered skeleton. Heteroatoms, unsaturation (P-31.1.5.1) and
   substituents are added by ring-system-hydrides.js and the general rules. Spiro unions of
   polycyclic components (P-24.3 – P-24.8) are in spiro-systems.js. Depends on no naming operation. */
import { IUPAC_MULTIPLIERS, IUPAC_STEMS } from './lexicon.js';
import { compareNumberingKeys } from './locants.js';

/* Bound on the number of rings, a guard on search cost (2^spiro atoms walks per start). */
const MAX_RINGS = 10;

const edgeKey = (a, b) => (a < b ? a + ',' + b : b + ',' + a);

/* The blocks of a connected graph (biconnected components, Tarjan 1972, cited in the credits), each a list of edges [a, b]. */
export function blocks(atoms, adj) {
  const index = new Map(),
    low = new Map(),
    stack = [],
    found = [];
  let counter = 0;
  const visit = (atom, parent) => {
    index.set(atom, counter);
    low.set(atom, counter++);
    for (const next of adj.get(atom)) {
      if (next === parent) continue;
      if (!index.has(next)) {
        stack.push([atom, next]);
        visit(next, atom);
        low.set(atom, Math.min(low.get(atom), low.get(next)));
        if (low.get(next) >= index.get(atom)) {
          const block = [];
          let edge;
          do {
            edge = stack.pop();
            block.push(edge);
          } while (edge[0] !== atom || edge[1] !== next);
          found.push(block);
        }
      } else if (index.get(next) < index.get(atom)) {
        stack.push([atom, next]);
        low.set(atom, Math.min(low.get(atom), index.get(next)));
      }
    }
  };
  visit(atoms[0], null);
  return found;
}
/* P-24.1: the rings of a spiro system of monocycles, or null when the system is not one: every
   block a simple ring, and every atom in one ring, in two (a spiro atom) or in three (P-24.8.1.3, a
   heteroatom with a nonstandard bonding number). Returns {ringOf (edge → ring), spiro, triple (atoms)}. */
function spiroRings(atoms, adj) {
  const rings = blocks(atoms, adj);
  if (rings.length < 2 || rings.length > MAX_RINGS) return null;
  const ringOf = new Map(),
    ringsOfAtom = new Map(atoms.map(atom => [atom, new Set()]));
  for (const [k, ring] of rings.entries()) {
    const degree = new Map();
    for (const [a, b] of ring) {
      ringOf.set(edgeKey(a, b), k);
      for (const atom of [a, b]) {
        degree.set(atom, (degree.get(atom) ?? 0) + 1);
        ringsOfAtom.get(atom).add(k);
      }
    }
    if (ring.length < 3 || [...degree.values()].some(count => count !== 2)) return null;
  }
  if ([...ringsOfAtom.values()].some(set => set.size > 3)) return null;
  const inRings = least => atoms.filter(atom => ringsOfAtom.get(atom).size >= least);
  return { ringOf, spiro: inRings(2), triple: new Set(inRings(3)), count: rings.length };
}
/* P-24.2.1 – P-24.2.3: the ways to number a spiro system. Numbering starts in a terminal ring at
   an atom next to its spiro atom and goes around it away from that atom; at each spiro atom it
   passes into the other ring, in either direction the first time, and, back at a spiro atom,
   goes on in the ring it left. Each walk numbers the atoms in the order first reached and gives
   the descriptor: the atoms numbered between two spiro atoms, each followed, when it closes a
   ring at a spiro atom already numbered, by that atom's locant (the superscript). */
function spiroWalks(adj, { ringOf, spiro }) {
  const spiroSet = new Set(spiro),
    edgeCount = [...ringOf.keys()].length,
    walks = [];
  const step = (state, atom, ring) => {
    const options = adj
      .get(atom)
      .filter(next => !state.used.has(edgeKey(atom, next)))
      .filter(next => !spiroSet.has(atom) || ringOf.get(edgeKey(atom, next)) !== ring);
    if (!options.length) {
      if (state.used.size === edgeCount) walks.push(state);
      return;
    }
    // Inside a ring the walk is forced; at a spiro atom reached for the first time it may enter
    // the other ring in either direction, or either of the others when three rings share it.
    for (const next of spiroSet.has(atom) ? options : options.slice(0, 1)) {
      const used = new Set(state.used).add(edgeKey(atom, next)),
        order = state.order.slice(),
        segments = state.segments.slice();
      let { count } = state;
      if (spiroSet.has(next)) {
        segments.push({ count, closes: order.includes(next) ? order.indexOf(next) + 1 : null });
        count = 0;
        if (!order.includes(next)) order.push(next);
      } else if (!order.includes(next)) {
        order.push(next);
        count++;
      }
      step({ used, order, segments, count }, next, ringOf.get(edgeKey(atom, next)));
    }
  };
  for (const atom of spiro)
    for (const start of adj.get(atom)) {
      const ring = ringOf.get(edgeKey(atom, start)),
        // A terminal ring holds one spiro atom.
        terminal = spiro.filter(other =>
          adj.get(other).some(next => ringOf.get(edgeKey(other, next)) === ring)
        );
      if (terminal.length !== 1 || spiroSet.has(start)) continue;
      // The bond back to the spiro atom closes the walk.
      step({ used: new Set([edgeKey(atom, start)]), order: [start], segments: [], count: 1 }, start, ring);
    }
  return walks;
}
/* The prefix of the name: "espiro" for one spiro atom (P-24.2.1), "dispiro", "trispiro"… for
   more (P-24.2.2). */
const spiroPrefix = count =>
  count === 1 ? 'espiro' : IUPAC_MULTIPLIERS[count] ? IUPAC_MULTIPLIERS[count] + 'spiro' : null;
/* The descriptor between brackets: "4.5" (P-24.2.1), "4.1.4^7.2^5" (P-24.2.2: the superscripts
   are cited in every polyspiro name). */
function descriptorText(segments, polyspiro) {
  return segments.map(({ count, closes }) => count + (polyspiro && closes ? '^' + closes : '')).join('.');
}
/* The numberings of a spiro system of monocycles given as its atoms and their neighbors within
   it (a Map): {stem, orders} as for von Baeyer systems, or null. Of the walks, the spiro atoms
   take the lowest locants (P-24.2.2.1, P-24.2.3.1), then the descriptor numbers are the lowest in
   order of citation (P-24.2.2.2, P-24.2.3.2). */
export function spiroNumberings(atoms, adj) {
  const rings = spiroRings(atoms, adj),
    prefix = rings && spiroPrefix(rings.spiro.length);
  if (!prefix || !IUPAC_STEMS[atoms.length]) return null;
  const spiroSet = new Set(rings.spiro),
    keyed = spiroWalks(adj, rings).map(walk => ({
      walk,
      key: [
        walk.order.flatMap((atom, k) => (spiroSet.has(atom) ? [k + 1] : [])),
        // P-24.8.1.4 (b): then those connecting three rings.
        walk.order.flatMap((atom, k) => (rings.triple.has(atom) ? [k + 1] : [])),
        walk.segments.map(segment => segment.count),
        walk.segments.map(segment => segment.closes ?? 0)
      ]
    }));
  if (!keyed.length) return null;
  const best = keyed.reduce((low, item) => (compareNumberingKeys(item.key, low.key) < 0 ? item : low));
  return {
    stem:
      prefix +
      '[' +
      descriptorText(best.walk.segments, rings.spiro.length > 1 || rings.triple.size > 0) +
      ']' +
      IUPAC_STEMS[atoms.length],
    orders: keyed.filter(item => !compareNumberingKeys(item.key, best.key)).map(item => item.walk.order)
  };
}

/* ------------------------------------------------------------------------------- reading */

const SPIRO_COUNTS = new Map(
  Array.from({ length: MAX_RINGS - 1 }, (_, k) => [spiroPrefix(k + 1), k + 1]).filter(([word]) => word)
);
const SPIRO_NAME = new RegExp(
  '(' +
    [...SPIRO_COUNTS.keys()].sort((a, b) => b.length - a.length).join('|') +
    '|spiro)\\[(\\d+(?:\\^\\d+)?(?:\\.\\d+(?:\\^\\d+)?)+)\\]',
  'g'
);
/* The numbered skeleton a descriptor describes: the walk of spiroWalks replayed. A segment
   without superscript ends at a new spiro atom; one with a superscript closes the ring of the last
   spiro atom still open, or a second one of an atom common to three rings (P-24.8.1.3); in a monospiro
   name of two rings the second segment closes the first ring. Returns
   {size, bonds} (positions 0-based) or null when the descriptor names no spiro system. */
function skeletonOfDescriptor(segments, spiroCount) {
  const open = [],
    bonds = new Set();
  let size = 0,
    current = null,
    opened = 0;
  const bond = (a, b) => {
    const key = edgeKey(a, b);
    if (a === b || bonds.has(key)) return false;
    bonds.add(key);
    return true;
  };
  for (const [k, { count, closes }] of segments.entries()) {
    for (let j = 0; j < count; j++) {
      const atom = ++size;
      if (current !== null && !bond(current, atom)) return null;
      current = atom;
    }
    if (current === null) return null;
    const twoRings = segments.length === 2,
      closing = twoRings ? k === 1 : closes !== null;
    if (closing) {
      while (!twoRings && open.length && open.at(-1).atom !== closes && open.at(-1).closed) open.pop();
      const target = open.at(-1);
      if (!target || (!twoRings && target.atom !== closes) || !bond(current, target.atom)) return null;
      target.closed++;
      current = target.atom;
    } else {
      if (++opened > spiroCount) return null;
      const atom = ++size;
      if (!bond(current, atom)) return null;
      open.push({ atom, closed: 0 });
      current = atom;
    }
  }
  if (open.some(item => !item.closed) || opened !== spiroCount || !bond(current, 1)) return null;
  return {
    size,
    bonds: [...bonds]
      .map(key => key.split(',').map(loc => loc - 1))
      .sort((a, b) => a[0] - b[0] || a[1] - b[1])
  };
}
/* The spiro skeletons named in `text`: [{at, end, stem, size, bonds}] as readVonBaeyerSkeletons
   gives them ("espiro[4.5]dec"; "spiro" is the English spelling). */
export function readSpiroSkeletons(text) {
  const found = [];
  for (const match of text.matchAll(SPIRO_NAME)) {
    const spiroCount = SPIRO_COUNTS.get(match[1]) ?? 1,
      segments = match[2].split('.').map(part => {
        const [count, closes] = part.split('^').map(Number);
        return { count, closes: closes ?? null };
      });
    if (segments.length < 2 * spiroCount || (segments.length === 2 && segments.some(item => item.closes)))
      continue;
    const skeleton = skeletonOfDescriptor(segments, spiroCount),
      stem = skeleton && IUPAC_STEMS[skeleton.size],
      after = match.index + match[0].length;
    if (!stem || !text.startsWith(stem, after)) continue;
    found.push({
      at: match.index,
      end: after + stem.length,
      stem: spiroPrefix(spiroCount) + '[' + match[2] + ']' + stem,
      ...skeleton
    });
  }
  return found;
}
