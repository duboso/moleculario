import { fusionLocant, interiorLocant } from './lexicon.js';
import { compareNumberingKeys } from './locants.js';
import { HANTZSCH_ELEMENTS } from './heteromonocycles.js';
/* Numbering of ortho-fused ring systems (P-25.3.3) from their orientation in the plane
   (P-25.3.2.3). The rings are placed on a lattice of hexagons, each ring drawn as a hexagon, a
   ring of other size as a distorted one (P-25.3.2.3.1, the distortion as small as possible). Of
   the orientations, those with the most rings in a horizontal row, then the most in the upper
   right quadrant, the fewest in the lower left one and the most above the row are kept
   (P-25.3.2.3.3); each numbers the periphery clockwise from the most counterclockwise non-fusion
   atom of the uppermost ring farthest to the right, fusion carbon atoms taking the locant before
   them with a letter (P-25.3.3.1.1). The criteria of P-25.3.3.1.2 choose among them. Ortho-fused
   systems, and ortho- and peri-fused ones: an interior carbon atom takes the locant of the
   nearest peripheral atom with the number of bonds between them as a superscript (P-25.3.3.3:
   3a¹), an interior heteroatom the number after the last peripheral one (P-25.3.3.2). Depends on
   no naming operation. */

const LETTERS = 'abcdefghijklmnopqrstuvwxyz';
// Neighbour cells of a pointy-top hexagon in axial coordinates (doubled x, row), directions 0–5 at
// 0°, 60°, … counterclockwise.
const DIRECTIONS = [
  [2, 0],
  [1, 1],
  [-1, 1],
  [-2, 0],
  [-1, -1],
  [1, -1]
];
const bondKey = (a, b) => (a < b ? a + ',' + b : b + ',' + a);

/* The rings of a fused system, each the cycle of its atoms in ring order, or null: the smallest
   cycle through each bond, as many as the cycle rank, no atom in more than two rings (three in an
   ortho- and peri-fused system), no bond in more than two, no two rings sharing more than one bond
   (P-25.0), and the bonds in one ring only making a single cycle, the periphery (a bridged system
   has none). Exported for bridged fused systems (bridged-fusion.js), which test whether what is
   left after removing bridges has the shape of a fused system. */
export function fusedSystemRings(atoms, neighbors, peri) {
  const bonds = [];
  for (const atom of atoms) for (const other of neighbors(atom)) if (atom < other) bonds.push([atom, other]);
  const rank = bonds.length - atoms.length + 1,
    rings = new Map();
  for (const [a, b] of bonds) {
    const cycle = shortestCycleThrough(a, b, neighbors);
    // A bond in no ring joins two parts with a periphery each.
    if (!cycle) return null;
    rings.set([...cycle].sort((x, y) => x - y).join(','), cycle);
    if (rings.size > rank) return null;
  }
  const found = [...rings.values()];
  if (found.length !== rank) return null;
  const count = new Map();
  for (const ring of found) for (const atom of ring) count.set(atom, (count.get(atom) || 0) + 1);
  if ([...count.values()].some(c => c > (peri ? 3 : 2)) || count.size !== atoms.length) return null;
  return hasPeriphery(found) ? found : null;
}
function hasPeriphery(rings) {
  const owners = new Map();
  rings.forEach((ring, r) =>
    ring.forEach((atom, k) => {
      const key = bondKey(atom, ring[(k + 1) % ring.length]);
      owners.set(key, [...(owners.get(key) || []), r]);
    })
  );
  const pairs = [...owners.values()].filter(list => list.length === 2).map(list => list.join(','));
  if ([...owners.values()].some(list => list.length > 2) || new Set(pairs).size !== pairs.length)
    return false;
  const next = new Map();
  for (const [key, list] of owners) {
    if (list.length !== 1) continue;
    const [a, b] = key.split(',').map(Number);
    next.set(a, [...(next.get(a) || []), b]);
    next.set(b, [...(next.get(b) || []), a]);
  }
  if ([...next.values()].some(list => list.length !== 2)) return false;
  // One cycle through every atom with peripheral bonds.
  const [first] = next.keys();
  let previous = null,
    current = first,
    length = 0;
  do {
    const following = next.get(current).find(atom => atom !== previous);
    previous = current;
    current = following;
    length++;
  } while (current !== first && length <= next.size);
  return length === next.size;
}
function shortestCycleThrough(a, b, neighbors) {
  const previous = new Map([[a, null]]),
    queue = [a];
  while (queue.length) {
    const atom = queue.shift();
    for (const next of neighbors(atom)) {
      if (atom === a && next === b) continue;
      if (previous.has(next)) continue;
      previous.set(next, atom);
      if (next === b) {
        const cycle = [b];
        for (let at = atom; at !== null; at = previous.get(at)) cycle.push(at);
        return cycle;
      }
      queue.push(next);
    }
  }
  return null;
}

/* The step patterns of a ring of n bonds drawn as a hexagon: the change of direction from each
   bond to the next (1 on a hexagon; 2 where a smaller ring skips a side, 0 where a larger one
   folds two bonds onto one side, never at a fusion bond), as few changes as possible. Patterns
   that place the fusion bonds alike are given once. */
function stepPatterns(n, fused, betweenFusedRings) {
  const changes = Math.abs(n - 6),
    odd = n < 6 ? 2 : 0,
    patterns = new Map();
  if (n < 3 || changes > 3) return [];
  // P-25.3.2.3.2: a triangle between two rings fused to each other is distorted, its bonds to them on adjacent sides.
  if (n === 3 && betweenFusedRings) {
    const steps = [0, 1, 2].map(k => (fused[k] && fused[(k + 1) % 3] ? 1 : fused[k] ? 2 : 3));
    return [[0, steps[0], steps[0] + steps[1]]];
  }
  (function choose(from, chosen) {
    if (chosen.length === changes) {
      const steps = Array.from({ length: n }, (_, k) => (chosen.includes(k) ? odd : 1));
      // A step of 0 between bonds k and k + 1 lays both on one side: neither may be a fusion bond.
      if (odd === 0 && chosen.some(k => fused[k] || fused[(k + 1) % n])) return;
      const directions = [0];
      for (let k = 1; k < n; k++) directions.push(directions[k - 1] + steps[k - 1]);
      const key = directions.map((d, k) => (fused[k] ? d % 6 : '')).join(',');
      if (!patterns.has(key)) patterns.set(key, directions);
      return;
    }
    for (let k = from; k < n; k++) choose(k + 1, [...chosen, k]);
  })(0, []);
  return [...patterns.values()];
}

/* Every placement of the rings on the lattice: [{cells, rotations, orders}] where orders[r] lists
   the atoms of ring r counterclockwise and rotations[r] gives the direction of its bond k
   (orders[r][k]–orders[r][k + 1]) as rotations[r] + directions[r][k]. */
function placements(rings, mirror) {
  const n = rings.length,
    fusedBonds = new Map();
  rings.forEach((ring, r) =>
    ring.forEach((atom, k) => {
      const key = bondKey(atom, ring[(k + 1) % ring.length]);
      fusedBonds.set(key, [...(fusedBonds.get(key) || []), r]);
    })
  );
  // Orient every ring counterclockwise from the first: a bond shared by two rings runs in opposite
  // senses in them.
  const orders = rings.map(() => null);
  orders[0] = mirror ? [...rings[0]].reverse() : [...rings[0]];
  // The bond each ring shares with each ring fused to it, by its index in the ring order.
  const tree = [0],
    parent = new Map([[0, null]]);
  for (let i = 0; i < tree.length; i++) {
    const r = tree[i],
      order = orders[r];
    order.forEach((atom, k) => {
      const next = order[(k + 1) % order.length],
        others = fusedBonds.get(bondKey(atom, next)).filter(o => o !== r);
      for (const o of others) {
        if (orders[o]) continue;
        const ring = rings[o],
          at = ring.indexOf(next);
        orders[o] = ring[(at + 1) % ring.length] === atom ? [...ring] : [...ring].reverse();
        parent.set(o, { ring: r, bond: k });
        tree.push(o);
      }
    });
  }
  if (tree.length !== n) return [];
  const sharedBond = orders.map((order, r) => {
    const shared = new Map();
    order.forEach((atom, k) => {
      for (const o of fusedBonds.get(bondKey(atom, order[(k + 1) % order.length])))
        if (o !== r) shared.set(o, k);
    });
    return shared;
  });
  const fusedFlags = orders.map(order =>
      order.map((atom, k) => fusedBonds.get(bondKey(atom, order[(k + 1) % order.length])).length > 1)
    ),
    betweenFusedRings = sharedBond.map(shared => {
      const beside = [...shared.keys()];
      return beside.length === 2 && sharedBond[beside[0]].has(beside[1]);
    }),
    patterns = orders.map((order, r) => stepPatterns(order.length, fusedFlags[r], betweenFusedRings[r]));
  if (patterns.some(list => !list.length)) return [];
  const results = [];
  const directions = new Array(n),
    rotations = new Array(n),
    cells = new Array(n);
  (function place(i) {
    if (i === n) {
      results.push({
        cells: cells.slice(),
        rotations: rotations.slice(),
        directions: directions.slice(),
        orders,
        fusedFlags
      });
      return;
    }
    const r = tree[i],
      link = parent.get(r);
    for (const pattern of patterns[r]) {
      directions[r] = pattern;
      if (!link) {
        rotations[r] = 0;
        cells[r] = [0, 0];
      } else {
        const p = link.ring,
          sharedDirection = rotations[p] + directions[p][link.bond],
          [dx, dy] = DIRECTIONS[((sharedDirection % 6) + 6) % 6],
          order = orders[r],
          shared = orders[p][(link.bond + 1) % orders[p].length],
          k = order.indexOf(shared);
        cells[r] = [cells[p][0] + dx, cells[p][1] + dy];
        rotations[r] = sharedDirection + 3 - pattern[k];
        if (tree.slice(0, i).some(o => cells[o][0] === cells[r][0] && cells[o][1] === cells[r][1])) continue;
        // A ring fused also to a ring placed before (peri-fusion) lies next to it, the bond they
        // share drawn in opposite directions.
        const mod6 = d => ((d % 6) + 6) % 6,
          misplaced = tree.slice(0, i).some(o => {
            if (o === p || !sharedBond[r].has(o)) return false;
            const d = rotations[r] + directions[r][sharedBond[r].get(o)],
              [ox, oy] = DIRECTIONS[mod6(d)];
            return (
              cells[o][0] !== cells[r][0] + ox ||
              cells[o][1] !== cells[r][1] + oy ||
              mod6(rotations[o] + directions[o][sharedBond[o].get(r)]) !== mod6(d + 3)
            );
          });
        if (misplaced) continue;
      }
      place(i + 1);
    }
  })(0);
  return results;
}
/* The placement turned by `turn` sixths of a full turn counterclockwise. */
function turned({ cells, rotations, directions, orders, fusedFlags }, turn) {
  const rotate = ([x, y]) => {
    // Doubled axial coordinates to cube coordinates and back.
    let q = (x - y) / 2,
      r = y;
    for (let t = 0; t < turn; t++) [q, r] = [-r, q + r];
    return [2 * q + r, r];
  };
  return {
    cells: cells.map(rotate),
    rotations: rotations.map(rot => rot + turn),
    directions,
    orders,
    fusedFlags
  };
}

/* P-25.3.2.3.1: the shapes a ring is drawn with, two vertical bonds and between them, above and
   below, the sides of a hexagon with a horizontal bond more or less. Each bond is given by the
   directions, from the first vertical one, of the rings that may be fused to it: none for a
   horizontal bond between two slanting ones, either of theirs for one in their place. */
const SIDES = { 1: [[1, 2]], 2: [[1], [2]], 3: [[1], [], [2]], 4: [[1], [], [], [2]] };
const shapesOf = size => {
  if (size === 3) return [[[0], [2], [4]]];
  const few = Math.floor((size - 2) / 2),
    many = size - 2 - few;
  return [
    [few, many],
    [many, few]
  ].map(([above, below]) => [
    [0],
    ...SIDES[above],
    [3],
    ...SIDES[below].map(directions => directions.map(d => d + 3))
  ]);
};
/* Whether a horizontal axis halves ring `r` of an orientation, so that it can be in a row: it has
   one of those shapes. In the middle of a row, no ring is fused to a horizontal bond. */
function halvedByRow({ rotations, directions, orders, fusedFlags }, r, inMiddle) {
  const size = orders[r].length,
    fused = orders[r].flatMap((_, k) =>
      fusedFlags[r][k] ? [[k, (((rotations[r] + directions[r][k]) % 6) + 6) % 6]] : []
    );
  return shapesOf(size).some(shape =>
    orders[r].some((_, start) =>
      [0, 3].some(vertical =>
        fused.every(([k, direction]) => {
          const allowed = shape[(k - start + size) % size];
          return !(inMiddle && allowed.length > 1) && allowed.some(d => (d + vertical) % 6 === direction);
        })
      )
    )
  );
}
/* P-25.3.2.3.3 (a)–(d) for one orientation, with each of its longest horizontal rows: keys, lower
   for the preferred orientation. */
function orientationKeys(oriented, fusedPairs) {
  const { cells } = oriented,
    rows = cells.map((_, r) => [r]),
    beside = r => {
      const other = cells.findIndex(o => o[1] === cells[r][1] && o[0] === cells[r][0] + 2);
      return other >= 0 && fusedPairs.has(other + ',' + r) ? other : -1;
    };
  cells.forEach((_, start) => {
    if (!halvedByRow(oriented, start, false)) return;
    const row = [start];
    for (let right = beside(start); right >= 0; right = beside(right)) {
      row.push(right);
      if (halvedByRow(oriented, right, false)) rows.push(row.slice());
      if (!halvedByRow(oriented, right, true)) break;
    }
  });
  const longest = Math.max(...rows.map(row => row.length));
  return rows
    .filter(row => row.length === longest)
    .map(row => {
      const cx = (cells[row[0]][0] + cells[row.at(-1)][0]) / 2,
        cy = cells[row[0]][1];
      let upperRight = 0,
        lowerLeft = 0,
        above = 0;
      for (const [x, y] of cells) {
        const dx = x - cx,
          dy = y - cy,
          // A ring on an axis counts half in each quadrant it lies in.
          weight = (dx === 0 ? 0.5 : 1) * (dy === 0 ? 0.5 : 1);
        if (dx >= 0 && dy >= 0 && (dx || dy)) upperRight += weight;
        if (dx <= 0 && dy <= 0 && (dx || dy)) lowerLeft += weight;
        if (dy > 0) above++;
      }
      return [[-longest], [-upperRight], [lowerLeft], [-above]];
    });
}

/* The peripheral atoms of one orientation in the order they are numbered. */
function peripheralSequence({ cells, rotations, directions, orders }, fusion, neighbors) {
  const rings = orders
    .map((_, r) => r)
    .sort((a, b) => cells[b][1] - cells[a][1] || cells[b][0] - cells[a][0]);
  let start = null;
  for (const r of rings) {
    const order = orders[r],
      n = order.length,
      // The angle of atom k, between bonds k − 1 and k (degrees, in [−90, 270)).
      direction = k => rotations[r] + directions[r][k],
      angle = k => {
        const before = k === 0 ? direction(n - 1) - 6 : direction(k - 1);
        return ((((30 * (before + direction(k)) + 90) % 360) + 360) % 360) - 90;
      };
    let best = null;
    order.forEach((atom, k) => {
      // The most counterclockwise atom of a run of non-fusion atoms: the next one counterclockwise
      // is a fusion atom.
      if (fusion.has(atom) || !fusion.has(order[(k + 1) % n])) return;
      if (!best || angle(k) > best.angle) best = { atom, angle: angle(k), next: order[(k + n - 1) % n] };
    });
    if (best) {
      start = best;
      break;
    }
  }
  if (!start) return null;
  // Clockwise round the periphery: the bonds in one ring only.
  const sequence = [start.atom];
  let previous = start.atom,
    current = start.next;
  while (current !== start.atom) {
    sequence.push(current);
    const next = neighbors(current).find(
      other =>
        other !== previous && !(fusion.has(current) && fusion.has(other) && isFusionBond(current, other))
    );
    previous = current;
    current = next;
  }
  return sequence;
  function isFusionBond(a, b) {
    return orders.filter(order => order.includes(a) && order.includes(b)).length > 1;
  }
}
/* The peripheral atoms in order with their locants, a fusion carbon atom taking the locant before it
   with a letter (P-25.3.3.1.1). */
function peripheralLocants(sequence, fusion, elementOf) {
  let number = 0,
    letter = 0;
  return sequence.map(atom => {
    if (fusion.has(atom) && elementOf(atom) === 'C')
      return { atom, locant: fusionLocant(number, LETTERS[letter++]) };
    letter = 0;
    return { atom, locant: ++number };
  });
}
/* P-25.3.3.1.2 (a)–(e): lowest locants for the heteroatoms together, then in the order O, S, N,
   then for fusion carbon atoms, then for fusion heteroatoms; then the interior heteroatoms nearest to
   the lowest-numbered peripheral fusion atom (`neighbors` is needed only with an interior one). */
function fusedNumberingKey(
  positions,
  fusion,
  elementOf,
  neighbors,
  peripheral = new Set(positions.map(item => item.atom))
) {
  const locants = test => positions.filter(test).map(item => item.locant),
    interior = positions.filter(item => !peripheral.has(item.atom)),
    lowest = interior.length
      ? positions
          .filter(item => peripheral.has(item.atom) && fusion.has(item.atom))
          .reduce((one, item) => (item.locant < one.locant ? item : one)).atom
      : null;
  return [
    locants(item => elementOf(item.atom) !== 'C'),
    HANTZSCH_ELEMENTS.flatMap(el => locants(item => elementOf(item.atom) === el)),
    locants(item => fusion.has(item.atom) && elementOf(item.atom) === 'C'),
    locants(item => fusion.has(item.atom) && elementOf(item.atom) !== 'C'),
    interior.map(item => bondsBetween(item.atom, lowest, neighbors)).sort((a, b) => a - b)
  ];
}
/* The number of bonds in the shortest path between two atoms of the system. */
function bondsBetween(from, to, neighbors) {
  const steps = new Map([[from, 0]]);
  for (const [atom, count] of steps) {
    if (atom === to) return count;
    for (const next of neighbors(atom)) if (!steps.has(next)) steps.set(next, count + 1);
  }
  return Infinity;
}

/* The numbering of an ortho-fused system: {rings (ccw atom orders), positions: [{atom, locant}],
   the peripheral atoms in order (peripheralCount of them), then the interior ones, fusionBonds: [[a, b]], rowLength (the
   rings in its horizontal row, P-25.3.2.4 (g))}, or null when it cannot be drawn on the lattice.
   With `peri`, ortho- and peri-fused systems too. */
export function numberFusedSystem(atoms, neighbors, elementOf, { peri = false } = {}) {
  const rings = fusedSystemRings(atoms, neighbors, peri);
  if (!rings) return null;
  const fusion = new Set(),
    shared = new Map();
  rings.forEach((ring, r) =>
    ring.forEach((atom, k) => {
      const key = bondKey(atom, ring[(k + 1) % ring.length]);
      shared.set(key, [...(shared.get(key) || []), r]);
    })
  );
  const fusionBonds = [],
    fusedPairs = new Map();
  for (const [key, owners] of shared)
    if (owners.length > 1) {
      const [a, b] = key.split(',').map(Number);
      fusion.add(a);
      fusion.add(b);
      fusionBonds.push([a, b]);
      fusedPairs.set(owners[0] + ',' + owners[1], key);
      fusedPairs.set(owners[1] + ',' + owners[0], key);
    }
  const large = rings.filter(ring => ring.length > MAX_DRAWN_RING),
    shortened = large.length === 1 ? shortenedRing(large[0], fusionBonds) : null;
  if (large.length && !shortened) return numberMacrocycleSystem(atoms, rings, fusion, fusionBonds, elementOf);
  const drawn = shortened ? rings.map(ring => (ring === large[0] ? shortened.ring : ring)) : rings,
    drawnNeighbors = shortened ? shortened.neighbors(neighbors) : neighbors;
  let bestOrientation = null,
    candidates = [];
  for (const mirror of [false, true])
    for (const placement of placements(drawn, mirror))
      for (let turn = 0; turn < 6; turn++) {
        const oriented = turned(placement, turn);
        for (const key of orientationKeys(oriented, fusedPairs)) {
          const d = bestOrientation ? compareNumberingKeys(key, bestOrientation) : -1;
          if (d < 0) {
            bestOrientation = key;
            candidates = [];
          }
          if (d <= 0) candidates.push(oriented);
        }
      }
  let best = null,
    bestKey = null;
  for (const oriented of candidates) {
    const sequence = peripheralSequence(oriented, fusion, drawnNeighbors),
      periphery =
        sequence && peripheralLocants(shortened ? shortened.restore(sequence) : sequence, fusion, elementOf),
      interior = periphery && interiorPositions(atoms, periphery, neighbors, elementOf);
    if (!interior) continue;
    const positions = [...periphery, ...interior],
      key = [
        ...fusedNumberingKey(
          [...periphery, ...interior.filter(item => elementOf(item.atom) !== 'C')],
          fusion,
          elementOf,
          neighbors,
          new Set(sequence)
        ),
        interior.map(item => item.locant).sort((a, b) => a - b)
      ];
    if (!best || compareNumberingKeys(key, bestKey) < 0) {
      best = { positions, peripheralCount: periphery.length };
      bestKey = key;
    }
  }
  return best && { rings, ...best, fusionBonds, rowLength: -bestOrientation[0][0] };
}
/* A ring larger than those P-25.3.2.3.1 draws, with the bonds fused to other rings within three consecutive ones: its
   size changes neither the orientation nor where the numbering starts, so it is placed as a hexagon, without
   the atoms in the middle of the rest of it. {ring (without them), neighbors(of the whole system) → those of the
   drawn one, restore(peripheral atoms in order) → with them in place}, or null when it is fused all round. */
const HEXAGON = 6,
  MAX_FUSED_SPAN = 3;
function shortenedRing(ring, fusionBonds) {
  const n = ring.length,
    isFused = ring.map((atom, k) =>
      fusionBonds.some(pair => pair.includes(atom) && pair.includes(ring[(k + 1) % n]))
    ),
    // The shortest run of bonds with all the fused ones.
    spans = ring
      .map((_, start) => ({
        start,
        length: n - [...isFused.slice(start), ...isFused.slice(0, start)].reverse().indexOf(true)
      }))
      .filter(({ start }) => isFused[start])
      .sort((a, b) => a.length - b.length),
    [span] = spans;
  if (!span || span.length > MAX_FUSED_SPAN) return null;
  const path = Array.from({ length: n }, (_, k) => ring[(span.start + k) % n]),
    // The atoms kept: those of the run and, on each side of it, the nearest of the others.
    others = HEXAGON - span.length - 1,
    from = span.length + 1 + Math.ceil(others / 2),
    to = n - Math.floor(others / 2),
    middle = path.slice(from, to),
    [before, after] = [path[from - 1], path[to % n]];
  return {
    ring: path.filter(atom => !middle.includes(atom)),
    neighbors: whole => atom =>
      atom === before || atom === after
        ? whole(atom).map(other => (middle.includes(other) ? (atom === before ? after : before) : other))
        : whole(atom),
    restore: sequence =>
      sequence.flatMap((atom, k) => {
        const next = sequence[(k + 1) % sequence.length];
        if (atom === before && next === after) return [atom, ...middle];
        return atom === after && next === before ? [atom, ...[...middle].reverse()] : [atom];
      })
  };
}
/* P-25.3.3.1 for a ring larger than those P-25.3.2.3.1 draws, with every other ring ortho-fused to it
   alone: the numbering starts in one of these and runs round the periphery. With two of them on opposite
   sides of the large ring, the three make a row, and any start and sense is allowed; otherwise one is in
   the row with the large ring and the other, where the numbering starts, in the upper right quadrant,
   and the sense depends on how far apart they lie: the longer way round first when they are well apart.
   With three or more evenly spaced, any start and sense gives the same orientation.
   Where the orientation leaves the choice open, the numbering is given only when it comes out the same. */
export const MAX_DRAWN_RING = 8;
const WELL_APART = 1 / 4;
function numberMacrocycleSystem(atoms, rings, fusion, fusionBonds, elementOf) {
  const large = rings.filter(ring => ring.length > MAX_DRAWN_RING),
    [macrocycle] = large,
    small = rings.filter(ring => ring !== macrocycle);
  if (large.length !== 1 || fusionBonds.length !== small.length || fusion.size !== 2 * small.length)
    return null;
  // The peripheral cycle, each fusion bond replaced by the rest of its small ring.
  const size = macrocycle.length,
    smallAt = (a, b) => small.find(ring => ring.includes(a) && ring.includes(b)),
    fusedSides = [],
    cycle = [];
  for (let k = 0; k < size; k++) {
    const [a, b] = [macrocycle[k], macrocycle[(k + 1) % size]],
      ring = smallAt(a, b);
    cycle.push(a);
    if (!ring) continue;
    const from = ring.indexOf(a),
      step = ring[(from + 1) % ring.length] === b ? ring.length - 1 : 1;
    fusedSides.push({ side: k, start: cycle.length });
    for (let j = 1; j < ring.length - 1; j++) cycle.push(ring[(from + j * step) % ring.length]);
  }
  if (fusedSides.length !== small.length || cycle.length !== atoms.length) return null;
  // Each start: the first atom of a small ring after the large one, with the sides of the large ring
  // up to the next small one.
  const candidates = [];
  fusedSides.forEach(({ side, start }, k) => {
    const count = fusedSides.length,
      after = fusedSides[(k + 1) % count].side,
      before = fusedSides[(k + count - 1) % count].side,
      ringSize = smallAt(macrocycle[side], macrocycle[(side + 1) % size]).length,
      n = cycle.length,
      way = (first, step, sides) =>
        candidates.push({
          sides,
          sequence: Array.from({ length: n }, (_, j) => cycle[(first + step * j + n * n) % n])
        });
    way(start, 1, (after - side - 1 + size) % size);
    way(start + ringSize - 3, -1, (side - before - 1 + size) % size);
  });
  const lowest = list => {
      let best = null;
      for (const { sequence } of list) {
        const positions = peripheralLocants(sequence, fusion, elementOf),
          key = fusedNumberingKey(positions, fusion, elementOf);
        if (!best || compareNumberingKeys(key, best.key) < 0) best = { positions, key };
      }
      return best;
    },
    best = lowest(candidates);
  let opposite = false;
  if (small.length === 2) {
    const short = Math.min(...candidates.map(item => item.sides)),
      long = Math.max(...candidates.map(item => item.sides)),
      longFirst = candidates.filter(item => item.sides === long),
      shortFirst = candidates.filter(item => item.sides === short);
    opposite = long - short <= 1;
    if (!opposite) {
      const preferred = lowest(longFirst);
      if (
        (short + 1) / size < WELL_APART &&
        compareNumberingKeys(preferred.key, lowest(shortFirst).key) !== 0
      )
        return null;
      best.positions = preferred.positions;
    }
  } else if (
    candidates.some(item => item.sides !== candidates[0].sides) &&
    candidates.some(item => compareNumberingKeys(lowest([item]).key, best.key) !== 0)
  )
    return null;
  return {
    rings,
    positions: best.positions,
    peripheralCount: cycle.length,
    fusionBonds,
    rowLength: opposite ? 3 : 2
  };
}
export const numberOrthoFusedSystem = (atoms, neighbors, elementOf) =>
  numberFusedSystem(atoms, neighbors, elementOf);
/* The interior atoms: a carbon atom takes the locant of the nearest peripheral atom (the lowest
   of those equally near, P-25.3.3.3.2) and the number of bonds to it as a superscript
   (P-25.3.3.3.1: 3a¹); heteroatoms are numbered after the peripheral atoms, continuing their
   sequence (P-25.3.3.2.1), the senior element first (P-25.3.3.2.3: O > S > N), then the one whose
   shortest pathway reaches the lowest-numbered peripheral atom (P-25.3.3.2.2). */
function interiorPositions(atoms, periphery, neighbors, elementOf) {
  const locants = new Map(periphery.map(item => [item.atom, item.locant])),
    interior = atoms.filter(atom => !locants.has(atom)),
    nearest = atom => {
      let distance = 0,
        layer = [atom];
      const seen = new Set(layer);
      for (;;) {
        distance++;
        layer = layer.flatMap(at => neighbors(at)).filter(next => !seen.has(next) && seen.add(next));
        const reached = layer.filter(next => locants.has(next));
        if (reached.length) return { distance, locant: Math.min(...reached.map(next => locants.get(next))) };
      }
    },
    seniority = atom => HANTZSCH_ELEMENTS.indexOf(elementOf(atom)),
    lastNumber = Math.max(...periphery.map(item => Math.floor(item.locant))),
    heteroatoms = interior
      .filter(atom => elementOf(atom) !== 'C')
      .map(atom => ({ atom, seniority: seniority(atom), reached: nearest(atom).locant }));
  if (heteroatoms.some(item => item.seniority < 0)) return null;
  heteroatoms.sort((x, y) => x.seniority - y.seniority || x.reached - y.reached);
  // Two heteroatoms alike in both criteria: the choice is not provided.
  if (
    heteroatoms.some(
      (x, k) => k && x.seniority === heteroatoms[k - 1].seniority && x.reached === heteroatoms[k - 1].reached
    )
  )
    return null;
  return [
    ...interior
      .filter(atom => elementOf(atom) === 'C')
      .map(atom => {
        const { distance, locant } = nearest(atom);
        return { atom, locant: interiorLocant(locant, distance) };
      }),
    ...heteroatoms.map((item, k) => ({ atom: item.atom, locant: lastNumber + 1 + k }))
  ];
}
