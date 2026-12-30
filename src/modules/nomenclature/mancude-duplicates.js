/* P-92.1.4.4: the duplicate atoms of rings with alternating double bonds. A Kekulé structure is one of several,
   so the duplicate of each atom has the mean atomic number of its partners in all of them, and no position of
   its own: which structure is written changes no descriptor. */
import { atomicMass, EL } from '../elements.js';

/* The atoms joined by ring bonds that may alternate: those of ring double bonds, and the carbons with a charge
   among them, which are left without a partner (the lone pair of cyclopentadienide counts as zero). */
function alternatingSystems({ g, adj }) {
  const isRingBond = ringBondTest(adj),
    double = new Set();
  for (const bond of g.bonds) if (bond.o === 2 && isRingBond(bond)) double.add(bond.a).add(bond.b);
  const isCharged = atom =>
      g.atoms[atom].el === 'C' && Math.abs(g.atoms[atom].q || 0) === 1 && adj[atom].every(({ o }) => o === 1),
    seen = new Set(),
    systems = [];
  const collect = (start, withCharged) => {
    const atoms = [start],
      inside = new Set(atoms);
    for (const atom of atoms)
      for (const { i, bond } of adj[atom])
        if (!inside.has(i) && (double.has(i) || (withCharged && isCharged(i))) && isRingBond(bond)) {
          inside.add(i);
          atoms.push(i);
        }
    // An open chain of the ring (cyclohexadienide) is not mancude: the charge stays where it is.
    return withCharged &&
      atoms.some(atom => adj[atom].filter(({ i, bond }) => inside.has(i) && isRingBond(bond)).length < 2)
      ? collect(start, false)
      : atoms;
  };
  for (const start of double) {
    if (seen.has(start)) continue;
    const atoms = collect(start, true);
    for (const atom of atoms) seen.add(atom);
    const position = new Map(atoms.map((atom, k) => [atom, k]));
    systems.push({
      atoms,
      unpaired: atoms.filter(atom => !double.has(atom)).length,
      later: atoms.map((atom, k) =>
        adj[atom]
          .filter(({ i, bond }) => position.get(i) > k && isRingBond(bond))
          .map(({ i }) => position.get(i))
      )
    });
  }
  return systems;
}
/* Whether a bond is in a ring: the bonds that a depth-first search goes back over (Tarjan's bridges are not). */
function ringBondTest(adj) {
  const order = new Map(),
    low = new Map(),
    bridges = new Set();
  for (let start = 0; start < adj.length; start++) {
    if (order.has(start)) continue;
    const stack = [{ atom: start, from: null, next: 0 }];
    order.set(start, order.size);
    low.set(start, order.get(start));
    while (stack.length) {
      const top = stack.at(-1),
        edge = adj[top.atom][top.next++];
      if (!edge) {
        stack.pop();
        const parent = stack.at(-1);
        if (!parent) continue;
        low.set(parent.atom, Math.min(low.get(parent.atom), low.get(top.atom)));
        if (low.get(top.atom) > order.get(parent.atom)) bridges.add(top.from);
      } else if (edge.bond !== top.from) {
        if (order.has(edge.i)) low.set(top.atom, Math.min(low.get(top.atom), order.get(edge.i)));
        else {
          order.set(edge.i, order.size);
          low.set(edge.i, order.get(edge.i));
          stack.push({ atom: edge.i, from: edge.bond, next: 0 });
        }
      }
    }
  }
  return bond => !bridges.has(bond);
}
/* How many Kekulé structures join each pair of atoms: [Map partner → count] and the total. The atoms are
   paired in order; a state is the set of later atoms already taken and the atoms still to be left unpaired. */
function countStructures({ atoms, unpaired, later }, { g }) {
  const states = atoms.map(() => new Map()),
    choices = (k, taken, free) => {
      if (taken & (1n << BigInt(k))) return [{ taken: taken & ~(1n << BigInt(k)), free, partner: null }];
      const out = later[k]
        .filter(j => !(taken & (1n << BigInt(j))))
        .map(j => ({ taken: taken | (1n << BigInt(j)), free, partner: j }));
      if (free && g.atoms[atoms[k]].el === 'C') out.push({ taken, free: free - 1, partner: null });
      return out;
    },
    key = (taken, free) => `${taken},${free}`,
    completions = (k, taken, free) => {
      if (k === atoms.length) return free ? 0 : 1;
      const id = key(taken, free),
        known = states[k].get(id);
      if (known) return known.count;
      let count = 0;
      for (const choice of choices(k, taken, free)) count += completions(k + 1, choice.taken, choice.free);
      states[k].set(id, { taken, free, count, reached: 0 });
      return count;
    },
    total = completions(0, 0n, unpaired),
    partners = atoms.map(() => new Map());
  if (!total) return { partners, total };
  states[0].get(key(0n, unpaired)).reached = 1;
  states.forEach((level, k) => {
    for (const { taken, free, reached } of level.values()) {
      if (!reached) continue;
      for (const { partner, ...next } of choices(k, taken, free)) {
        const following = states[k + 1]?.get(key(next.taken, next.free)),
          count = reached * (following ? following.count : next.free ? 0 : 1);
        if (following) following.reached += reached;
        if (partner === null || !count) continue;
        partners[k].set(partner, (partners[k].get(partner) ?? 0) + count);
        partners[partner].set(k, (partners[partner].get(k) ?? 0) + count);
      }
    }
  });
  return { partners, total };
}
const rounded = value => Math.round(value * 1e6) / 1e6;
/* Map atom → {z, mass} of its duplicate atom, for the atoms whose partner is not the same in every Kekulé
   structure. */
export function mancudeDuplicates(context) {
  const out = new Map(),
    { atoms } = context.g,
    elementOf = atom => atoms[atom].rankedAs ?? atoms[atom].el;
  for (const system of alternatingSystems(context)) {
    const { partners, total } = countStructures(system, context);
    if (!total) continue;
    partners.forEach((counts, k) => {
      if ([...counts.values()].includes(total)) return;
      let z = 0,
        mass = 0;
      for (const [partner, count] of counts) {
        const atom = system.atoms[partner],
          el = elementOf(atom);
        z += (count / total) * (EL[el]?.z ?? 0);
        mass += (count / total) * atomicMass(el, atoms[atom].isotope);
      }
      out.set(system.atoms[k], { z: rounded(z), mass: rounded(mass) });
    });
  }
  return out;
}
