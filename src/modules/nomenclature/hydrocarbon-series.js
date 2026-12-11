import { IUPAC_MAX_NAMED_ATOMS, IUPAC_STEMS, numericalTerm } from './lexicon.js';
/* P-25.1.2: mancude fused hydrocarbons with systematic names, built from their definitions, each
   as a graph {name, atoms, neighbors, elementOf}:
   - polyacenes (P-25.1.2.1): four or more benzene rings ortho-fused in a straight row (tetraceno,
     pentaceno, hexaceno);
   - polyaphenes (P-25.1.2.2): four or more benzene rings in two straight rows sharing a ring, at
     120°, (n + 1)/2 rings in each row, or n/2 and n/2 + 1 (tetrafeno, pentafeno, hexafeno);
   - polyalenes (P-25.1.2.3): two identical ortho-fused monocycles (pentaleno, heptaleno,
     octaleno); two benzene rings are naftaleno;
   - polyphenylenes (P-25.1.2.4): benzene rings fused to alternate sides of an even-membered
     monocycle (bifenileno, trifenileno, tetrafenileno);
   - polynaphthylenes (P-25.1.2.5): naphthalene units fused at their 2,3-bond to alternate sides
     of an even-membered monocycle, from three of them (trinaftileno).
   Also the retained hydrocarbons of Table 2.7 (P-25.1.1) that take the numbering of any fused
   system: piceno, and the peri-fused benzenoids fenaleno, pireno, perileno and coroneno, drawn as
   hexagons of a lattice.
   The numbering is that of any fused system (P-25.3.3, fusion-numbering.js). Polyhelicenes
   (P-25.1.2.6) are not built: their drawing overlaps itself and they have their own numbering.
   Every member up to IUPAC_MAX_NAMED_ATOMS atoms is listed. Depends on no naming operation. */

/* A system of rings, each fused to one earlier ring, as a growing graph. */
class RingGraph {
  constructor() {
    this.neighborSets = [];
  }
  atom() {
    this.neighborSets.push(new Set());
    return this.neighborSets.length - 1;
  }
  link(a, b) {
    this.neighborSets[a].add(b);
    this.neighborSets[b].add(a);
  }
  /* A ring of `size` atoms, counterclockwise from `first`, `second` (an existing bond, run the
     other way round in the ring it belongs to) or new: its atoms in ring order. */
  ring(size, shared = null) {
    const atoms = shared ? [...shared] : [];
    while (atoms.length < size) atoms.push(this.atom());
    atoms.forEach((atom, k) => this.link(atom, atoms[(k + 1) % size]));
    return atoms;
  }
  /* A benzene ring fused at bond k (atoms k, k + 1) of `ring`, ordered so that its bond 0 is the
     fusion bond. */
  benzo(ring, k) {
    return this.ring(6, [ring[(k + 1) % ring.length], ring[k]]);
  }
  graph(name) {
    const sets = this.neighborSets;
    return {
      name,
      atoms: sets.map((_, k) => k),
      neighbors: atom => [...sets[atom]],
      elementOf: () => 'C'
    };
  }
}

/* Benzene rings each fused to the one before it, one turn per fused ring saying where: from the
   fusion bond of a ring (its bond 0), the next ring on the opposite bond (S, bond 3) or on a bond
   next to that one, on one side (L, bond 2) or the other (R, bond 4). The first ring has no fusion
   bond yet: its turn is S. */
const TURN_BONDS = { S: 3, L: 2, R: 4 };
function catafusene(name, turns) {
  const g = new RingGraph();
  let ring = g.ring(6);
  for (const turn of turns) ring = g.benzo(ring, TURN_BONDS[turn]);
  return g.graph(name);
}
const repeat = (turn, count) => turn.repeat(Math.max(0, count));
/* Units of `length` benzene rings in a straight row, each fused at its end bond to alternate sides
   of a monocycle of 2·count members. */
function polyarylene(name, count, length) {
  const g = new RingGraph(),
    center = g.ring(2 * count);
  for (let k = 0; k < count; k++) {
    let ring = g.benzo(center, 2 * k);
    for (let more = 1; more < length; more++) ring = g.benzo(ring, 3);
  }
  return g.graph(name);
}
function polyalene(name, size) {
  const g = new RingGraph(),
    first = g.ring(size);
  g.ring(size, [first[1], first[0]]);
  return g.graph(name);
}

/* Benzene rings as hexagons of a lattice (`cells`, axial coordinates with doubled x: neighbours
   at (±2, 0) and (±1, ±1)), atoms shared where the hexagons meet. */
function benzenoid(name, cells) {
  const g = new RingGraph(),
    atomAt = new Map(),
    // The corners of the hexagon centred at (x, 3y), counterclockwise from the top.
    corners = [
      [0, 2],
      [-1, 1],
      [-1, -1],
      [0, -2],
      [1, -1],
      [1, 1]
    ];
  for (const [x, y] of cells) {
    const ring = corners.map(([dx, dy]) => {
      const key = x + dx + ',' + (3 * y + dy);
      if (!atomAt.has(key)) atomAt.set(key, g.atom());
      return atomAt.get(key);
    });
    ring.forEach((atom, k) => g.link(atom, ring[(k + 1) % 6]));
  }
  return g.graph(name);
}

/* Each member: {name, atomCount, ringCount, build()}. */
const MEMBERS = [];
function add(name, atomCount, ringCount, build) {
  if (atomCount <= IUPAC_MAX_NAMED_ATOMS) MEMBERS.push(Object.freeze({ name, atomCount, ringCount, build }));
}
for (let n = 4; 4 * n + 2 <= IUPAC_MAX_NAMED_ATOMS; n++) {
  // Polyaphenes: rows of `row` and n + 1 − row rings, the shared ring the last of the first row.
  const term = numericalTerm(n),
    row = Math.floor((n + 1) / 2);
  add(term + 'ceno', 4 * n + 2, n, () => catafusene(term + 'ceno', repeat('S', n - 1)));
  add(term + 'feno', 4 * n + 2, n, () =>
    catafusene(term + 'feno', repeat('S', row - 1) + 'L' + repeat('S', n - 1 - row))
  );
}
// The rings of fused systems are drawn as hexagons, at most three sides added or removed
// (fusion-numbering.js): monocycles of five to nine members.
const MAX_DRAWN_RING = 9;
for (let size = 5; size <= MAX_DRAWN_RING; size++)
  if (size !== 6)
    add(IUPAC_STEMS[size] + 'aleno', 2 * size - 2, 2, () => polyalene(IUPAC_STEMS[size] + 'aleno', size));
for (let count = 2; 2 * count <= MAX_DRAWN_RING; count++) {
  const phenylene = (count === 2 ? 'bi' : numericalTerm(count)) + 'fenileno',
    naphthylene = numericalTerm(count) + 'naftileno';
  add(phenylene, 6 * count, count + 1, () => polyarylene(phenylene, count, 1));
  if (count >= 3) add(naphthylene, 10 * count, 2 * count + 1, () => polyarylene(naphthylene, count, 2));
}

// Table 2.7.
add('piceno', 22, 5, () => catafusene('piceno', 'SLRL'));
add('fenaleno', 13, 3, () =>
  benzenoid('fenaleno', [
    [0, 0],
    [2, 0],
    [1, 1]
  ])
);
add('pireno', 16, 4, () =>
  benzenoid('pireno', [
    [0, 0],
    [2, 0],
    [1, 1],
    [1, -1]
  ])
);
add('perileno', 20, 5, () =>
  benzenoid('perileno', [
    [0, 0],
    [-1, 1],
    [1, 1],
    [-1, -1],
    [1, -1]
  ])
);
add('coroneno', 24, 7, () =>
  benzenoid('coroneno', [
    [0, 0],
    [2, 0],
    [1, 1],
    [-1, 1],
    [-2, 0],
    [-1, -1],
    [1, -1]
  ])
);

/* The members with `atomCount` atoms and `ringCount` rings. */
export const hydrocarbonSeriesMembers = (atomCount, ringCount) =>
  MEMBERS.filter(member => member.atomCount === atomCount && member.ringCount === ringCount);
/* The member named `name`, or undefined. */
export const hydrocarbonSeriesMember = name => MEMBERS.find(member => member.name === name);
/* Every member. */
export const HYDROCARBON_SERIES = Object.freeze([...MEMBERS]);
