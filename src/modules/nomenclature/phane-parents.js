/* P-26, P-52.2.5: the phanes of a structure as candidate parent hydrides (parent-hydride.js). A linear
   phane is a path of seven nodes or more between two rings or ring systems, with four of these at least
   (P-52.2.5.1 (2), P-52.2.5.3). */
import { compareNumberingKeys } from './locants.js';
import {
  CYCLOPHANE_NODES,
  LINEAR_PHANE_NODES,
  LINEAR_PHANE_RINGS,
  amplificantName,
  compareSeniority,
  phaneNumberings
} from './phanes.js';
import { assemblyComponent, blockedPositions, fewestIndicated } from './ring-assemblies.js';
import { perceiveRings } from './ring-perception.js';
import { chainSymbol, isChainHeteroatom, isCumulated, principalHeteroatomsOf } from './replacement-chains.js';
import { baseElement } from './bonding-numbers.js';
import { HANTZSCH_ELEMENTS } from './heteromonocycles.js';
import { perceiveNamedRingSystem } from './ring-system-hydrides.js';

/* The atoms of a mancude component without a ring double bond, its junction atoms that cannot take one
   left out (indicated hydrogen, hydro prefixes, added hydrogen); null when its bonds are not those of
   such a ring. `junctionAtoms`: the atoms bonded to other components (an atom may be repeated). */
function componentSaturation(unit, junctionAtoms, cadj, atoms) {
  const path = unit.numberings[0],
    component = assemblyComponent(
      path.map(atom => atoms[atom].el),
      unit.bonds
    ),
    position = new Map(path.map((atom, k) => [atom, k])),
    junctionCounts = new Map();
  for (const atom of junctionAtoms)
    if (unit.atoms.has(atom))
      junctionCounts.set(position.get(atom), (junctionCounts.get(position.get(atom)) ?? 0) + 1);
  const inside = atom => cadj.get(atom).filter(edge => unit.atoms.has(edge.i)),
    doubled = atom => inside(atom).filter(edge => edge.o === 2).length,
    blocked = blockedPositions(component, junctionCounts);
  // Ring bonds single or double, at most one double bond at an atom, and only at atoms that can take one.
  if (path.some(atom => inside(atom).some(edge => edge.o !== 1 && edge.o !== 2) || doubled(atom) > 1))
    return null;
  if (path.some((atom, k) => doubled(atom) && (blocked.has(k) || !component.able.includes(k)))) return null;
  const without = component.able.filter(k => !blocked.has(k) && !doubled(path[k]));
  const indicated = fewestIndicated(component, junctionCounts);
  return without.length < indicated ? null : { saturated: without.map(k => path[k]), indicated };
}

/* P-26.2.2.2: a ring or ring system (a unit of parent-hydride.js) as an amplificant: named as a mancude
   parent, its other states by hydro prefixes, or as a saturated one, its multiple bonds by endings
   (P-31.1.6, P-31.2.3.3.4): the unit with `description`, `mancude`, `saturated` (atoms), `name` and
   `seniority` (P-44.2.1, the greater first); or null. */
function amplificant(unit, junctionAtoms, view, cadj, heteroatomKey) {
  if (unit.localized) return null;
  const { atoms } = view,
    mancude =
      unit.type === 'benzene' ||
      unit.type === 'fused' ||
      (unit.type === 'heteromonocycle' && unit.multiple > 0),
    described = mancude && unit.hydrogenationParent ? unit.hydrogenationParent.description : unit.description,
    name = amplificantName(described);
  if (!name) return null;
  const saturation = mancude
    ? componentSaturation(unit, junctionAtoms, cadj, atoms)
    : { saturated: [], indicated: 0 };
  if (!saturation) return null;
  const hetero = heteroatomKey([...unit.atoms], atoms),
    // P-44.2.1 (h): the lowest locants for the heteroatoms.
    heteroLocants = unit.numberings[0].flatMap((atom, k) =>
      atoms[atom].el === 'C' ? [] : [-unit.locantOf(k)]
    );
  return {
    ...unit,
    description: described,
    mancude,
    ...saturation,
    name,
    seniority: [
      ...hetero.first,
      unit.rings,
      unit.size,
      ...hetero.last,
      unit.type === 'fused' ? 1 : 0,
      ...heteroLocants,
      unit.multiple
    ]
  };
}

/* The nodes of a structure: its ring systems, then its acyclic atoms (hydrogen left out):
   {systems, nodeOf (atom → node), links (node → [{node, from, to, order}])}. All its cycles lie inside
   ring systems, so the nodes form a forest. */
const NODES = new WeakMap();
function nodesOf(view) {
  const { atoms, adj, heavy } = view;
  if (NODES.has(view)) return NODES.get(view);
  const { systems } = perceiveRings(new Set(heavy), adj),
    nodeOf = new Map(),
    atomOf = [];
  systems.forEach((system, k) => system.atoms.forEach(atom => nodeOf.set(atom, k)));
  let next = systems.length;
  for (const atom of heavy)
    if (!nodeOf.has(atom)) {
      atomOf[next] = atom;
      nodeOf.set(atom, next++);
    }
  const links = Array.from({ length: next }, () => []);
  for (const atom of heavy)
    for (const edge of adj[atom])
      if (atoms[edge.i].el !== 'H' && nodeOf.get(atom) !== nodeOf.get(edge.i))
        links[nodeOf.get(atom)].push({ node: nodeOf.get(edge.i), from: atom, to: edge.i, order: edge.o });
  const result = { systems, nodeOf, atomOf, links };
  NODES.set(view, result);
  return result;
}
/* The paths of nodes between two ring systems long enough for a linear phane, among the atoms not in
   `without`: [{nodes, links}], each once. */
function phanePaths(view, without = new Set()) {
  const { systems, atomOf, links } = nodesOf(view);
  if (systems.length < LINEAR_PHANE_RINGS) return [];
  const barred = node =>
      node < systems.length
        ? [...systems[node].atoms].some(atom => without.has(atom))
        : without.has(atomOf[node]),
    found = [];
  for (let start = 0; start < systems.length; start++) {
    if (barred(start)) continue;
    const stack = [{ nodes: [start], used: [], rings: 1 }];
    while (stack.length) {
      const { nodes, used, rings } = stack.pop(),
        node = nodes.at(-1);
      if (
        node > start &&
        node < systems.length &&
        nodes.length >= LINEAR_PHANE_NODES &&
        rings >= LINEAR_PHANE_RINGS
      )
        found.push({ nodes, links: used });
      for (const link of links[node])
        if (link.node !== nodes.at(-2) && !barred(link.node))
          stack.push({
            nodes: [...nodes, link.node],
            used: [...used, link],
            rings: rings + (link.node < systems.length ? 1 : 0)
          });
    }
  }
  return found;
}
/* Whether the structure, without the atoms `without`, holds a linear phane. */
const holdsLinearPhane = (view, without) => phanePaths(view, without).length > 0;

/* Whether the atoms `members` of a substituent may hold a phane: a linear one, or three rings in a system
   with a ring of eight atoms or more, the smallest of a cyclophane (P-52.2.5.1). */
export function mayHoldPhane(members, adj, atoms) {
  const inside = new Set(members);
  let ends = 0;
  for (const atom of members) for (const edge of adj[atom]) if (inside.has(edge.i)) ends++;
  if (ends / 2 - members.length + 1 < 3) return false;
  const own = atoms.map((_, atom) => (inside.has(atom) ? adj[atom].filter(edge => inside.has(edge.i)) : [])),
    view = { atoms, adj: own, heavy: members.filter(atom => atoms[atom].el !== 'H') };
  return (
    holdsLinearPhane(view) ||
    nodesOf(view).systems.some(
      system =>
        system.rank > 2 &&
        shortestRings([...system.atoms], atom =>
          own[atom].flatMap(edge => (system.atoms.has(edge.i) ? [edge.i] : []))
        ).some(({ length }) => length > 7 && length < Infinity)
    )
  );
}

/* The senior linear phanes of a structure (P-44.2.2.2.6), all those that tie: [{atoms, phane, held}];
   `phane` null when the senior one is not provided. `units`: the ring systems named as components
   (parent-hydride.js), `cadj` their bonds; `admits(atom)`: whether the atom may belong to the parent;
   `heldBy(atoms)`: the number of principal groups such a parent bears. */
export function linearPhaneParents(view, { units, cadj, admits, heldBy, heteroatomKey, prefixCount }) {
  const { atoms, adj, heavy } = view,
    { systems, atomOf } = nodesOf(view),
    reserved = principalHeteroatomsOf(atoms),
    paths = phanePaths(view, new Set(heavy.filter(atom => !admits(atom) || reserved?.has(atom))));
  if (!paths.length) return [];
  const unitOf = systems.map(system => units.find(unit => unit.atoms.has([...system.atoms][0])) ?? null),
    chainAtom = atom =>
      atoms[atom].el === 'C'
        ? !atoms[atom].q && !isCumulated(atom, atoms, adj)
        : isChainHeteroatom(atom, atoms, adj);
  const candidates = paths.map(({ nodes, links }) => {
    const members = nodes.flatMap(node =>
        node < systems.length ? [...systems[node].atoms] : [atomOf[node]]
      ),
      rings = nodes.filter(node => node < systems.length),
      junctionAtoms = links.flatMap(link => [link.from, link.to]),
      amplificants = new Map(
        rings.map(node => [
          node,
          unitOf[node] && amplificant(unitOf[node], junctionAtoms, view, cadj, heteroatomKey)
        ])
      );
    return {
      nodes,
      links,
      members,
      amplificants,
      held: heldBy(members),
      supported:
        nodes.every(node => node < systems.length || chainAtom(atomOf[node])) &&
        [...amplificants.values()].every(Boolean) &&
        links.every(link => admitsLinkOrder(link, link.order, [...amplificants.values()])),
      // (a), (b): the senior amplificants; (c) the number of nodes.
      ranks: [...amplificants.values()]
        .map(unit => unit?.seniority ?? [])
        .sort((a, b) => compareSeniority(b, a))
    };
  });
  // The phanes not provided leave the other names of the structure.
  const senior = keep(
    candidates.filter(candidate => candidate.supported),
    (a, b) => {
      if (a.held !== b.held) return a.held - b.held;
      for (let k = 0; k < Math.max(a.ranks.length, b.ranks.length); k++) {
        const difference = compareSeniority(a.ranks[k] ?? [], b.ranks[k] ?? []);
        if (difference) return difference;
      }
      return a.nodes.length - b.nodes.length;
    }
  );
  const numbered = [];
  for (const candidate of senior) {
    const phane = describePhane(candidate, view, systems.length, atomOf);
    if (!phane) return [{ atoms: candidate.members, held: candidate.held, phane: null }];
    const hetero = candidate.nodes
      .filter(node => node >= systems.length)
      .map(node => baseElement(atoms[atomOf[node]].el))
      .filter(el => el !== 'C');
    numbered.push({
      atoms: candidate.members,
      held: candidate.held,
      phane,
      // (i), (j): more heteroatoms in the chain, then more of the senior ones; P-45.2.1: more prefixes.
      last: [
        hetero.length,
        ...HANTZSCH_ELEMENTS.map(el => hetero.filter(other => other === el).length),
        prefixCount(candidate.members)
      ]
    });
  }
  // (d)–(h): the locants of the amplificants and of their attachments.
  return keep(
    numbered,
    (a, b) => -compareNumberingKeys(a.phane.key, b.phane.key) || compareSeniority(a.last, b.last)
  );
}
/* The items of a list no other exceeds, `compare` positive for the greater. */
function keep(items, compare) {
  let best = [];
  for (const item of items) {
    const difference = best.length ? compare(item, best[0]) : 1;
    if (difference > 0) best = [item];
    else if (!difference) best.push(item);
  }
  return best;
}
function describePhane({ nodes, links, members, amplificants }, view, systemCount, atomOf) {
  const { atoms, adj } = view,
    own = new Set(members),
    list = nodes.map(node => {
      if (node >= systemCount) return { atom: atomOf[node] };
      const unit = amplificants.get(node);
      return { unit, inert: isInert(unit, own, atoms, adj) };
    }),
    forward = nodes.map((_, k) => k),
    numbered = phaneNumberings({
      nodes: list,
      links: links.map(({ from, to }, k) => ({ a: k, b: k + 1, from, to })),
      orders: [forward, [...forward].reverse()],
      // P-15.4.3.2.5: with its mark when its bonding number is not the standard one.
      elementOf: atom => chainSymbol(atom, atoms, adj)
    });
  return numbered && { ...numbered, skeleton: { type: 'linear', size: nodes.length } };
}

/* ---------------------------------------------------------------- cyclophanes (P-52.2.5.1 (1)) */

/* The length of the shortest ring through each bond of a ring system: [{a, b, length}]. */
function shortestRings(members, neighbours) {
  const found = [];
  for (const a of members)
    for (const b of neighbours(a)) {
      if (b < a) continue;
      const distance = new Map([[a, 0]]),
        queue = [a];
      for (const atom of queue) {
        if (distance.has(b)) break;
        for (const next of neighbours(atom))
          if (!distance.has(next) && !(atom === a && next === b)) {
            distance.set(next, distance.get(atom) + 1);
            queue.push(next);
          }
      }
      found.push({ a, b, length: distance.has(b) ? distance.get(b) + 1 : Infinity });
    }
  return found;
}
/* A test of whether a ring system `part` is fused to a large ring that leaves it at `end` and at another of its atoms
   `ends`: ortho-fused by neighbouring atoms, or ortho- and peri-fused by atoms that one bond of each of its successive
   rings joins (1 and 8 of naphthalene, 4 and 5 of phenanthrene). `bonds` as shortestRings gives them. */
function fusedAttachments(neighbours, bonds) {
  const lengths = new Map(
      bonds.flatMap(({ a, b, length }) => [`${a},${b}`, `${b},${a}`].map(key => [key, length]))
    ),
    ringLength = (a, b) => lengths.get(`${a},${b}`);
  // Whether the bonds a–b and b–c are in one of the smallest rings.
  const inOneRing = (a, b, c) => {
    const most = Math.max(ringLength(a, b), ringLength(b, c)) - 2,
      distance = new Map([[a, 0]]);
    for (const [atom, steps] of distance)
      if (steps < most)
        for (const next of neighbours(atom))
          if (next !== b && !distance.has(next)) distance.set(next, steps + 1);
    return distance.has(c);
  };
  return (part, end, ends) => {
    const walks = [[end]];
    for (const walk of walks) {
      const [atom, before] = [walk.at(-1), walk.at(-2)];
      for (const next of neighbours(atom)) {
        if (!part.has(next) || walk.includes(next)) continue;
        if (before !== undefined && inOneRing(before, atom, next)) continue;
        if (ends.has(next)) return true;
        walks.push([...walk, next]);
      }
    }
    return false;
  };
}
/* The division of a ring system that is a cyclophane into nodes: {rings (the sets of atoms of its amplificants),
   nodeOf, links, count, bonds}, or null when it is not one. A cyclophane has at least six nodes, two of them rings or
   ring systems not ortho-fused to the large ring, one of these mancude. Its amplificants are the parts made by its
   smaller rings, in the division that gives the most of them. `system`: its set of atoms; `edgesOf(atom)`: the bonds
   of an atom inside it. */
export function cyclophaneDivision(system, edgesOf, atoms) {
  const members = [...system],
    neighbours = atom => edgesOf(atom).map(edge => edge.i),
    bonds = shortestRings(members, neighbours),
    lengths = [...new Set(bonds.map(bond => bond.length))].sort((a, b) => a - b).slice(0, -1);
  let best = null;
  for (const limit of lengths) {
    const parts = contract(members, bonds, limit);
    if (parts && (!best || parts.rings.length > best.rings.length)) best = parts;
  }
  if (!best) return null;
  const { rings, links, count } = best;
  // P-52.2.5.1 (1): two rings or ring systems at least are not fused to the large ring, one of these mancude.
  const isFused = fusedAttachments(neighbours, bonds),
    apart = rings.filter(ring => {
      const ends = new Set(links.flatMap(link => [link.from, link.to].filter(atom => ring.has(atom))));
      return ends.size > 1 && ![...ends].some(end => isFused(ring, end, ends));
    }),
    mancude = ring =>
      [...ring].every(
        atom => atoms[atom].el !== 'C' || edgesOf(atom).some(edge => ring.has(edge.i) && edge.o > 1)
      );
  return apart.length < 2 || count < CYCLOPHANE_NODES || !apart.some(mancude) ? null : { ...best, bonds };
}
/* A ring system as a cyclophane: {phane, multiple, doubles}, `phane` null when it is not provided; undefined when the
   system is not one. Its simplified skeleton is one ring, or a von Baeyer or spiro system. `unitOf(atoms)`: a set of
   atoms as a unit (parent-hydride.js), or null. */
export function cyclophaneOf(system, view, { cadj, unitOf, heteroatomKey }) {
  const { atoms, adj } = view,
    members = [...system.atoms],
    division = cyclophaneDivision(
      system.atoms,
      atom => cadj.get(atom).filter(edge => system.atoms.has(edge.i)),
      atoms
    );
  if (!division) return undefined;
  const { rings, nodeOf, links, count, bonds } = division,
    orderOf = (a, b) => cadj.get(a).find(edge => edge.i === b).o,
    order = bonds.map(({ a, b }) => orderOf(a, b)),
    totals = {
      multiple: order.filter(o => o > 1).length,
      doubles: order.filter(o => o > 1 && o < 2.75).length
    },
    refused = { phane: null, ...totals };
  const junctionAtoms = links.flatMap(link => [link.from, link.to]),
    units = rings.map(ring => {
      const unit = unitOf(ring);
      return unit && amplificant(unit, junctionAtoms, view, cadj, heteroatomKey);
    });
  if (!units.every(Boolean)) return refused;
  // Otherwise the von Baeyer name is given.
  if (!links.every(link => admitsLinkOrder(link, orderOf(link.from, link.to), units))) return undefined;
  const inside = new Set(members),
    nodes = Array.from({ length: count }, (_, n) =>
      n < rings.length
        ? { unit: units[n], inert: isInert(units[n], inside, atoms, adj) }
        : { atom: members.find(atom => nodeOf.get(atom) === n) }
    ),
    skeleton = cyclicSkeleton(count, links);
  if (!skeleton) return refused;
  const numbered = phaneNumberings({
    nodes,
    links,
    orders: skeleton.orders,
    elementOf: atom => chainSymbol(atom, atoms, adj)
  });
  return { phane: numbered && { ...numbered, skeleton: skeleton.description }, ...totals };
}
/* P-31.1.6.1: whether the bond between two nodes of a phane may have this order. A double bond between the chain and
   a ring has a compound locant, 8(9¹); with a mancude ring it would take added hydrogen, not provided. */
const admitsLinkOrder = ({ from, to }, order, units) =>
  order === 1 ||
  units.every(unit => !(unit.atoms.has(from) || unit.atoms.has(to)) || (order === 2 && !unit.mancude));
/* A ring system divided into the parts made by its rings of `limit` atoms or fewer and the atoms left:
   {rings (sets of atoms, the first nodes), nodeOf, links, count}; null when two nodes share more than one
   bond, or a part would be a node only by its own atoms. */
function contract(members, bonds, limit) {
  const group = new Map(members.map(atom => [atom, atom])),
    find = atom => {
      while (group.get(atom) !== atom) atom = group.get(atom);
      return atom;
    },
    small = bonds.filter(bond => bond.length <= limit);
  for (const { a, b } of small) group.set(find(a), find(b));
  const parts = new Map(),
    inRing = new Set(small.flatMap(({ a, b }) => [a, b]));
  for (const atom of members) {
    const root = find(atom);
    parts.set(root, [...(parts.get(root) ?? []), atom]);
  }
  const lists = [...parts.values()],
    rings = lists.filter(list => inRing.has(list[0])).map(list => new Set(list)),
    nodeOf = new Map();
  if (rings.length < 2) return null;
  [...rings, ...lists.filter(list => !inRing.has(list[0]))].forEach((list, n) =>
    [...list].forEach(atom => nodeOf.set(atom, n))
  );
  const links = bonds
      .filter(bond => bond.length > limit)
      .map(({ a, b }) => ({ a: nodeOf.get(a), b: nodeOf.get(b), from: a, to: b })),
    pairs = new Set(links.map(({ a, b }) => Math.min(a, b) + ',' + Math.max(a, b)));
  if (pairs.size !== links.length || links.some(({ a, b }) => a === b)) return null;
  return { rings, nodeOf, links, count: lists.length };
}
/* The simplified skeleton of a cyclophane: {description, orders (its nodes in each numbering)}. */
function cyclicSkeleton(count, links) {
  const neighbours = Array.from({ length: count }, () => []);
  for (const { a, b } of links) {
    neighbours[a].push(b);
    neighbours[b].push(a);
  }
  if (links.length === count && neighbours.every(list => list.length === 2)) {
    const ring = [0];
    for (let from = -1; ring.length < count;) {
      const next = neighbours[ring.at(-1)].find(node => node !== from);
      from = ring.at(-1);
      ring.push(next);
    }
    return {
      description: { type: 'cyclic', size: count },
      orders: ring.flatMap((_, first) =>
        [1, -1].map(step => ring.map((__, k) => ring[(first + step * k + count) % count]))
      )
    };
  }
  const named = perceiveNamedRingSystem(
    neighbours.map((_, node) => node),
    node => neighbours[node],
    () => 'C'
  );
  return (
    named && { description: { type: 'system', size: count, stem: named.stem }, orders: named.numberings }
  );
}
/* Whether the positions of an amplificant that bears nothing but its attachments are alike to the name. */
const isInert = (unit, inside, atoms, adj) =>
  !unit.saturated.length &&
  !unit.replacement &&
  (unit.mancude || !unit.multiple) &&
  [...unit.atoms].every(
    atom => !atoms[atom].stereo && adj[atom].every(edge => inside.has(edge.i) || atoms[edge.i].el === 'H')
  );
