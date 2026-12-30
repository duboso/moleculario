/* Ring perception for nomenclature (P-21 to P-25, P-31.1.4).

   A bond is a ring bond when it is not a bridge of the graph (removing it does not disconnect
   the structure). Ring bonds form ring systems: connected sets of ring atoms (P-22, P-23, P-24,
   P-25 name each kind). For each system this module gives its rank (number of rings, the
   cyclomatic number E − V + 1, P-23.2.2), its spiro atoms (atoms whose removal splits the
   system, P-24) and, for a monocycle, its atoms in ring order. */

/* Bridges of the subgraph on `atoms` (Tarjan's algorithm, 1972, cited in the credits; iterative): the bonds that are not
   ring bonds. `adj[i]` lists {i, o} neighbors; only neighbors inside `atoms` are followed. */
function findRingBonds(atoms, adj) {
  const inside = atoms instanceof Set ? atoms : new Set(atoms),
    order = new Map(),
    low = new Map(),
    ringBonds = new Set();
  let counter = 0;
  for (const root of inside) {
    if (order.has(root)) continue;
    const stack = [{ atom: root, parent: -1, next: 0 }];
    order.set(root, counter);
    low.set(root, counter++);
    while (stack.length) {
      const frame = stack[stack.length - 1],
        neighbors = adj[frame.atom];
      if (frame.next < neighbors.length) {
        const to = neighbors[frame.next++].i;
        if (!inside.has(to) || to === frame.parent) continue;
        if (order.has(to)) {
          // A bond back to an atom found earlier closes a ring.
          if (order.get(to) < order.get(frame.atom)) ringBonds.add(bondKey(frame.atom, to));
          low.set(frame.atom, Math.min(low.get(frame.atom), order.get(to)));
        } else {
          order.set(to, counter);
          low.set(to, counter++);
          stack.push({ atom: to, parent: frame.atom, next: 0 });
        }
        continue;
      }
      stack.pop();
      if (frame.parent < 0) continue;
      low.set(frame.parent, Math.min(low.get(frame.parent), low.get(frame.atom)));
      // The bond to the parent lies on a ring unless the subtree reaches nothing above it.
      if (low.get(frame.atom) <= order.get(frame.parent)) ringBonds.add(bondKey(frame.parent, frame.atom));
    }
  }
  return ringBonds;
}
export function bondKey(a, b) {
  return a < b ? a + ',' + b : b + ',' + a;
}
/* The ring structure of the subgraph on `atoms`:
     ringAtoms        Set of atoms on a ring bond
     isRingBond(a,b)  whether a bond is a ring bond
     systems          [{atoms: Set, bondCount, rank, spiroAtoms: [], cycle}] where `cycle` is the
                      ring order of a monocycle (rank 1), null otherwise */
export function perceiveRings(atoms, adj) {
  // Every class of names perceives the rings of the same structure again; a bond list never changes
  // once built, and the result is only read.
  const key = [...atoms].join();
  let known = RINGS.get(adj);
  if (!known) RINGS.set(adj, (known = new Map()));
  if (!known.has(key)) known.set(key, findRings(atoms, adj));
  return known.get(key);
}
const RINGS = new WeakMap();
function findRings(atoms, adj) {
  const ringBonds = findRingBonds(atoms, adj),
    isRingBond = (a, b) => ringBonds.has(bondKey(a, b)),
    ringAtoms = new Set();
  for (const key of ringBonds) for (const atom of key.split(',')) ringAtoms.add(+atom);
  const ringNeighbors = atom => adj[atom].filter(edge => isRingBond(atom, edge.i)).map(edge => edge.i);
  const systems = [],
    assigned = new Set();
  for (const seed of ringAtoms) {
    if (assigned.has(seed)) continue;
    const members = [seed];
    assigned.add(seed);
    for (let p = 0; p < members.length; p++)
      for (const next of ringNeighbors(members[p]))
        if (!assigned.has(next)) {
          assigned.add(next);
          members.push(next);
        }
    const system = new Set(members),
      bondCount = members.reduce((sum, atom) => sum + ringNeighbors(atom).length, 0) / 2,
      rank = bondCount - system.size + 1;
    systems.push({
      atoms: system,
      bondCount,
      rank,
      spiroAtoms: rank > 1 ? members.filter(atom => splitsSystem(atom, system, ringNeighbors)) : [],
      cycle: rank === 1 ? ringOrder(members[0], system.size, ringNeighbors) : null
    });
  }
  return { ringAtoms, isRingBond, systems };
}
/* P-24.1: a spiro atom is the only atom common to two rings; removing it disconnects the system. */
function splitsSystem(atom, system, ringNeighbors) {
  const start = ringNeighbors(atom)[0],
    seen = new Set([atom, start]),
    todo = [start];
  for (let p = 0; p < todo.length; p++)
    for (const next of ringNeighbors(todo[p]))
      if (!seen.has(next)) {
        seen.add(next);
        todo.push(next);
      }
  return seen.size < system.size;
}
function ringOrder(start, size, ringNeighbors) {
  const cycle = [start];
  let previous = -1,
    current = start;
  while (cycle.length < size) {
    const next = ringNeighbors(current).find(atom => atom !== previous && atom !== start);
    if (next === undefined) return null;
    cycle.push(next);
    previous = current;
    current = next;
  }
  return cycle;
}
/* P-31.1.4.2.4: a mancude ring has the maximum number of non-cumulative double bonds: every ring
   atom bears exactly one ring double bond and one ring single bond (a Kekulé form), or every ring
   bond is aromatic. A mancude six-membered carbocycle is benzene (P-22.1.1). The ring atoms may
   come in any order; `adj` gives the bonds. */
export function isMancudeRing(ring, adj) {
  const members = new Set(ring),
    ringBondOrders = atom => adj[atom].filter(edge => members.has(edge.i)).map(edge => edge.o);
  if (ring.every(atom => ringBondOrders(atom).every(order => order === 1.5))) return true;
  return ring.every(atom => {
    const orders = ringBondOrders(atom);
    return orders.length === 2 && orders.includes(1) && orders.includes(2);
  });
}
export function isBenzeneRing(ring, adj, atoms) {
  return ring.length === 6 && ring.every(atom => atoms[atom].el === 'C') && isMancudeRing(ring, adj);
}
/* Whether an atom is in a ring. */
const RING_ATOMS = new WeakMap();
export function isRingAtom(atom, adj, atoms) {
  if (!RING_ATOMS.has(adj)) {
    const heavy = atoms.flatMap((item, i) => (item.el === 'H' ? [] : [i]));
    RING_ATOMS.set(adj, perceiveRings(new Set(heavy), adj).ringAtoms);
  }
  return RING_ATOMS.get(adj).has(atom);
}
