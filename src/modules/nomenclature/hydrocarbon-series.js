import {
  citeLocant,
  FUSION_LETTERS,
  fusionLocant,
  IUPAC_MAX_NAMED_ATOMS,
  IUPAC_STEMS,
  numericalTerm
} from './lexicon.js';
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
     of an even-membered monocycle, from three of them (trinaftileno);
   - polyhelicenes (P-25.1.2.6): six or more benzene rings, each fused to the one before it so that
     they turn always to the same side (hexa-heliceno, hepta-heliceno, octa-heliceno).
   Also the retained hydrocarbons of Table 2.7 (P-25.1.1) that take the numbering of any fused
   system: piceno, and the peri-fused benzenoids fenaleno, pireno, perileno and coroneno, drawn as
   hexagons of a lattice.
   The numbering is that of any fused system (P-25.3.3, fusion-numbering.js), except that of the
   polyhelicenes, given with them.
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

/* Rings given by labels of their atoms in ring order (`'1 2 2a 8b 8a'`): rings sharing a label
   share that atom; `heteroatoms` gives the element of a label that is not carbon. The labels only
   describe the skeleton; the numbering comes from fusion-numbering.js. */
export function fromRings(name, rings, heteroatoms = {}) {
  const g = new RingGraph(),
    atomOf = new Map();
  for (const ring of rings) {
    const atoms = ring.split(' ').map(label => {
      if (!atomOf.has(label)) atomOf.set(label, g.atom());
      return atomOf.get(label);
    });
    atoms.forEach((atom, k) => g.link(atom, atoms[(k + 1) % atoms.length]));
  }
  const graph = g.graph(name),
    elements = new Map([...atomOf].map(([label, atom]) => [atom, heteroatoms[label] || 'C']));
  return { ...graph, elementOf: atom => elements.get(atom) };
}

/* P-25.3.3.1.1: the numbering of a polyhelicene of `count` rings, {periphery, fusion}, written as in the
   templates of fused-rings.js. It begins in a terminal ring, at the atom nearest the other end, and
   goes round the outer side of the helix; the inner fusion atoms come last. The drawing of a longer
   helicene overlaps itself, so that its orientation cannot be chosen as that of other systems. */
function helicene(count) {
  const last = 2 * count + 4,
    outer = Array.from({ length: count - 1 }, (_, k) => citeLocant(fusionLocant(2 * k + 4, 'a'))),
    inner = Array.from({ length: count - 1 }, (_, k) => citeLocant(fusionLocant(last, FUSION_LETTERS[k])));
  return {
    periphery: [
      ...Array.from({ length: last }, (_, k) => k + 1).flatMap(locant => {
        const fused = outer[locant / 2 - 2];
        return fused ? [locant, fused] : [locant];
      }),
      ...inner
    ].join(' '),
    fusion: outer.map((locant, k) => locant + '-' + inner[count - 2 - k]).join(' ')
  };
}

/* Each member: {name, atomCount, ringCount, build() → its graph, or number() → its numbering}. */
const MEMBERS = [];
function addMember(member) {
  if (member.atomCount <= IUPAC_MAX_NAMED_ATOMS) MEMBERS.push(Object.freeze(member));
}
const add = (name, atomCount, ringCount, build) => addMember({ name, atomCount, ringCount, build });
for (let n = 4; 4 * n + 2 <= IUPAC_MAX_NAMED_ATOMS; n++) {
  // Polyaphenes: rows of `row` and n + 1 − row rings, the shared ring the last of the first row.
  const term = numericalTerm(n),
    row = Math.floor((n + 1) / 2);
  add(term + 'ceno', 4 * n + 2, n, () => catafusene(term + 'ceno', repeat('S', n - 1)));
  add(term + 'feno', 4 * n + 2, n, () =>
    catafusene(term + 'feno', repeat('S', row - 1) + 'L' + repeat('S', n - 1 - row))
  );
  // A locant has a letter for each inner fusion atom.
  if (n >= 6 && n - 1 <= FUSION_LETTERS.length)
    addMember({ name: term + 'heliceno', atomCount: 4 * n + 2, ringCount: n, number: () => helicene(n) });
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

// Table 2.7, peri-fused with rings other than benzene: a five-membered ring across two rings of
// naphthalene (acenaftileno), with a benzene ring fused to it (fluoranteno) or to naphthalene
// (aceantrileno: anthracene; acefenantrileno: phenanthrene); a seven-membered ring across
// naphthalene with a benzene ring fused to its middle bond (pleiadeno); anthracene with a benzene
// ring joined to each side, at 1,9 and 5,10, by a five-membered ring (rubiceno).
const ACENAPHTHYLENE = ['1 2 2a 8b 8a', '2a 3 4 5 5a 8b', '5a 6 7 8 8a 8b'];
add('acenaftileno', 12, 3, () => fromRings('acenaftileno', ACENAPHTHYLENE));
add('fluoranteno', 16, 4, () => fromRings('fluoranteno', [...ACENAPHTHYLENE, '1 b1 b2 b3 b4 2']));
add('aceantrileno', 16, 4, () => fromRings('aceantrileno', [...ACENAPHTHYLENE, '3 b1 b2 b3 b4 4']));
add('acefenantrileno', 16, 4, () => fromRings('acefenantrileno', [...ACENAPHTHYLENE, '4 b1 b2 b3 b4 5']));
add('pleiadeno', 18, 4, () =>
  fromRings('pleiadeno', ['1 2 3 4 4a 8a', '4a 5 6 7 8 8a', '8 8a 1 c1 c2 c3 c4', 'c2 b1 b2 b3 b4 c3'])
);
add('rubiceno', 26, 7, () =>
  fromRings('rubiceno', [
    '1 2 3 4 4a 9a',
    '4a 10 10a 8a 9 9a',
    '10a 5 6 7 8 8a',
    '9 9a 1 b1 b2',
    'b1 b2 b3 b4 b5 b6',
    '10 10a 5 c1 c2',
    'c1 c2 c3 c4 c5 c6'
  ])
);
// Ovalene: three, four and three hexagons in rows.
add('ovaleno', 32, 10, () =>
  benzenoid('ovaleno', [
    [-1, 1],
    [1, 1],
    [3, 1],
    [-2, 0],
    [0, 0],
    [2, 0],
    [4, 0],
    [-1, -1],
    [1, -1],
    [3, -1]
  ])
);

// Pyranthrene (1,2:7,8-dibenzanthanthrene): two rows of three hexagons, a benzene ring fused to
// the outer end of each row.
add('pirantreno', 30, 8, () =>
  benzenoid('pirantreno', [
    [-1, -1],
    [0, 0],
    [2, 0],
    [4, 0],
    [1, 1],
    [3, 1],
    [5, 1],
    [6, 2]
  ])
);
// Table 2.7: s-indacene and as-indacene, a five-membered ring fused to each of two bonds of
// benzene, opposite (s) or with one bond between them (as).
add('s-indaceno', 12, 3, () => fromRings('s-indaceno', ['1 2 3 4 5 6', '1 2 a1 a2 a3', '4 5 b1 b2 b3']));
add('as-indaceno', 12, 3, () => fromRings('as-indaceno', ['1 2 3 4 5 6', '1 2 a1 a2 a3', '3 4 b1 b2 b3']));

/* The members with `atomCount` atoms and `ringCount` rings. */
export const hydrocarbonSeriesMembers = (atomCount, ringCount) =>
  MEMBERS.filter(member => member.atomCount === atomCount && member.ringCount === ringCount);
/* The member named `name`, or undefined. */
export const hydrocarbonSeriesMember = name => MEMBERS_BY_NAME.get(name);
const MEMBERS_BY_NAME = new Map(MEMBERS.map(member => [member.name, member]));
/* Every member. */
export const HYDROCARBON_SERIES = Object.freeze([...MEMBERS]);
