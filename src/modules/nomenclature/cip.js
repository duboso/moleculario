// The CIP descriptors of a structure (P-92): those it has, and the configuration a name gives it.
import { smallRingWith } from '../bond-stereo.js';
import { hasStereoLonePair } from '../chemistry.js';
import { isBridgeheadCenter } from '../fixed-nitrogen.js';
import { NomenclatureError, rethrowUnlessRefusal } from './errors.js';
import {
  buildDigraph,
  cipHydrogenCount,
  differByConstitution,
  doubleBondKind,
  hasDirections,
  hasLonePairAtDouble,
  higherLigand,
  resetLabels,
  tetrahedralLabel
} from './cip-digraph.js';
const GRAPH_CONTEXTS = new WeakMap();
export function cipGraphContext(g) {
  let context = GRAPH_CONTEXTS.get(g);
  if (context) return context;
  const adj = g.atoms.map(() => []);
  for (const b of g.bonds) {
    adj[b.a].push({ i: b.b, o: b.o, bond: b });
    adj[b.b].push({ i: b.a, o: b.o, bond: b });
  }
  context = {
    g,
    adj,
    digraphs: new Map(),
    stereoDescriptors: new Map(),
    doubleDescriptors: new Map(),
    idToIndex: new Map(g.atoms.map((a, i) => [a.id === undefined ? i : a.id, i]))
  };
  GRAPH_CONTEXTS.set(g, context);
  return context;
}
/* After a change of configuration: the digraphs keep their nodes, not their descriptors. */
function clearDescriptors(g) {
  const context = GRAPH_CONTEXTS.get(g);
  if (!context) return;
  context.stereoDescriptors.clear();
  context.doubleDescriptors.clear();
  for (const digraph of context.digraphs.values()) resetLabels(digraph);
}
function digraphAt(context, atomIndex) {
  if (!context.digraphs.has(atomIndex)) context.digraphs.set(atomIndex, buildDigraph(context, atomIndex));
  return context.digraphs.get(atomIndex);
}
/* The descriptor of a marked atom: R, S, r or s; null when it is not stereogenic. */
export function cipTetraDescriptor(context, atomIndex) {
  if (!context.g.atoms[atomIndex].stereo) return null;
  if (!context.stereoDescriptors.has(atomIndex)) {
    const digraph = digraphAt(context, atomIndex);
    context.stereoDescriptors.set(atomIndex, tetrahedralLabel(digraph, digraph.root, true));
  }
  return context.stereoDescriptors.get(atomIndex);
}
/* Whether an atom has a lone pair as its fourth ligand. */
const hasLonePairLigand = ({ g, adj }, atom, bondSum) =>
  hasStereoLonePair(g.atoms[atom], adj[atom].length, bondSum, () =>
    isBridgeheadCenter(atom, other => adj[other].map(({ i }) => i))
  );
/* Whether a marked atom of four ligands has two that no sequence rule tells apart. */
export function hasEquivalentTetrahedralLigands(g, atomIndex) {
  const context = cipGraphContext(g);
  let bondSum = 0;
  for (const edge of context.adj[atomIndex]) bondSum += edge.o;
  const ligands =
    context.adj[atomIndex].length +
    cipHydrogenCount(g.atoms[atomIndex], bondSum) +
    hasLonePairLigand(context, atomIndex, bondSum);
  return ligands === 4 && !cipTetraDescriptor(context, atomIndex);
}
export function normalizeNonStereogenicTetrahedralMarks(g) {
  let removed = false,
    changed = true;
  while (changed) {
    changed = false;
    for (let i = 0; i < g.atoms.length; i++)
      if (g.atoms[i].stereo) {
        let nonStereogenic = false;
        try {
          nonStereogenic = hasEquivalentTetrahedralLigands(g, i);
        } catch (error) {
          rethrowUnlessRefusal(error);
          continue;
        }
        if (!nonStereogenic) continue;
        g.atoms[i].stereo = null;
        clearDescriptors(g);
        changed = true;
        removed = true;
        break;
      }
  }
  return removed;
}
/* The ligands of higher rank at the ends of a double bond, as atoms [at a, at b]; null when an end
   has two equal ligands. Enantiomorphic ligands give seqCis and seqTrans (P-92.6), which are not
   provided. */
function higherLigands(context, bond) {
  const ends = [
    [bond.a, bond.b],
    [bond.b, bond.a]
  ];
  // An end without two ligands (C=O) needs no digraph.
  for (const [center] of ends) {
    let bondSum = 0;
    for (const edge of context.adj[center]) bondSum += edge.o;
    const atom = context.g.atoms[center],
      ligands = context.adj[center].length - 1 + cipHydrogenCount(atom, bondSum);
    if (ligands !== 2 && !(ligands === 1 && hasLonePairAtDouble(atom))) return null;
  }
  const high = ends.map(([center, opposite]) => {
    const digraph = digraphAt(context, center),
      across = digraph.root.children.find(node => node.atom === opposite && !node.duplicateOf);
    return higherLigand(digraph, digraph.root, across, true);
  });
  if (high.some(item => !item)) return null;
  if (high.some(item => item.enantiomorphic))
    throw new NomenclatureError('Os descritores seqCis e seqTrans ainda não são suportados.');
  return high.map(item => item.branch.node.atom);
}
/* Whether a double bond of a graph without ids has E and Z isomers: two different ligands at each
   end. Ligands that differ only by being mirror images count (seqCis, seqTrans). */
export function admitsDoubleBondDescriptor(g, bond) {
  try {
    return higherLigands(cipGraphContext(g), bond) !== null;
  } catch (error) {
    rethrowUnlessRefusal(error);
    return true;
  }
}
/* P-93.5.1.4.1: a double bond of a ring with fewer than eight members whose ring atoms are on the
   same side, the only arrangement such a ring takes in general, has no descriptor. */
function isCisInSmallRing(context, bond) {
  const ring = smallRingWith(bond.a, bond.b, atom => context.adj[atom].map(edge => edge.i));
  return ring !== null && doubleBondKind(context, bond, ring[1], ring.at(-2)) === 'Z';
}
/* E or Z as the directional single bonds at both ends give it, in a ring of any size; null without
   them. */
function drawnDoubleDescriptor(context, bond) {
  if (!hasDirections(context, bond)) return null;
  if (!context.doubleDescriptors.has(bond)) {
    const high = higherLigands(context, bond);
    context.doubleDescriptors.set(bond, high && doubleBondKind(context, bond, high[0], high[1]));
  }
  return context.doubleDescriptors.get(bond);
}
/* The descriptor a double bond needs; null when it has none. */
export function cipDoubleDescriptor(context, bond) {
  const kind = drawnDoubleDescriptor(context, bond);
  return kind && !isCisInSmallRing(context, bond) ? kind : null;
}
/* P-93.5.2.3, P-93.5.3.3: the descriptor of a double bond in the von Baeyer or spiro system of the atoms `members`. With a
   ring of eight members or more in it, those of its smaller rings are cited too, as the ring fixes them. */
export function ringSystemDoubleDescriptor(context, bond, members) {
  const kind = cipDoubleDescriptor(context, bond);
  if (kind) return kind;
  const neighborsOf = atom => context.adj[atom].map(edge => edge.i),
    ring = smallRingWith(bond.a, bond.b, neighborsOf);
  if (!ring || isInConjugatedRing(context, bond) || !hasLargeRing(context, members)) return null;
  let high = null;
  try {
    high = higherLigands(context, bond);
  } catch (error) {
    rethrowUnlessRefusal(error);
  }
  return high && ((high[0] === ring[1]) === (high[1] === ring.at(-2)) ? 'Z' : 'E');
}
/* Whether a double bond is in a small ring whose atoms all take part in its conjugation, by a double bond or a lone
   pair: it has no fixed place there (1,4-phenylene, the pyrroles of a porphyrin). */
function isInConjugatedRing({ g, adj }, { a, b }) {
  const conjugated = atom => adj[atom].some(edge => edge.o === 2) || g.atoms[atom].el !== 'C';
  return smallRingWith(a, b, atom => adj[atom].map(edge => edge.i).filter(conjugated)) !== null;
}
/* Whether the system is spiro with a ring of eight members or more, or of von Baeyer larger than
   bicyclo[3.3.3]undecane: some bond between its atoms is then in no smaller ring. */
const LARGEST_WITHOUT_DESCRIPTORS = 11;
function hasLargeRing({ g, adj }, members) {
  const inside = new Set(members),
    neighborsOf = atom => adj[atom].map(edge => edge.i).filter(i => inside.has(i)),
    spiro = members.some(atom => {
      const around = neighborsOf(atom);
      return around.length === 4 && !isConnectedWithout(atom, around, neighborsOf);
    });
  if (!spiro && members.length <= LARGEST_WITHOUT_DESCRIPTORS) return false;
  return g.bonds.some(({ a, b }) => inside.has(a) && inside.has(b) && !smallRingWith(a, b, neighborsOf));
}
/* Whether the atoms `around` stay joined to each other without `atom`. */
function isConnectedWithout(atom, around, neighborsOf) {
  const reached = new Set([atom, around[0]]);
  for (const at of reached) if (at !== atom) for (const next of neighborsOf(at)) reached.add(next);
  return around.every(next => reached.has(next));
}
/* The double bonds with directions that join an atom of `members` to one outside: [{from, bond}]. */
export function doubleBondsLeaving(g, members) {
  const inside = new Set(members);
  return g.bonds
    .filter(bond => bond.o === 2 && inside.has(bond.a) !== inside.has(bond.b))
    .map(bond => ({ from: inside.has(bond.a) ? bond.a : bond.b, bond }));
}

/* ---------------------------------------------------------------- reading */

/* The configurations tried for the units whose descriptors depend on each other. */
const MAX_DEPENDENT_UNITS = 8;
const isTetrahedral = kind => ['R', 'S', 'r', 's'].includes(kind);
/* Applies the stereodescriptors of a name to the structure it built: `descriptors` are those of the
   parent, by locant ({loc, to?, kind}; a lone one may omit its locant), `located` those already tied to
   atoms, such as the descriptors inside substituent prefixes (P-93.5): {kind, center} for R/S,
   {kind, bond: [a, b]} for E/Z. The configuration is set by every descriptor together, since
   E/Z marks on shared single bonds constrain each other. */
export function applyIUPACStereo(g, descriptors, n, cyclic, located = []) {
  if (!descriptors.length && !located.length) return g;
  const fromParent = descriptors.map(d => {
    if (Number.isInteger(d.loc)) return d;
    let candidates = [];
    // P-93.5.1.4.1: that of a small ring has no descriptor; one is read there only when nothing else can
    // have it ((Z)-ciclobuteno).
    const inRings = [];
    if (isTetrahedral(d.kind)) {
      for (let i = 0; i < n; i++) if (canBeStereogenic(g, i)) candidates.push(i + 1);
      // Two ligands that differ only by their own descriptors are not told apart before these are set.
      if (!candidates.length && located.length)
        for (let i = 0; i < n; i++) if (hasFourLigands(g, i)) candidates.push(i + 1);
    } else {
      for (const b of g.bonds)
        if (b.o === 2 && hasLigandsAtBothEnds(g, b) && higherLigands(cipGraphContext(g), b)) {
          const a = Math.min(b.a, b.b),
            c = Math.max(b.a, b.b),
            // One that leaves the parent is cited at its parent atom.
            loc = a === 0 && c === n - 1 && cyclic ? n : c >= n ? a + 1 : c;
          if (loc >= 1 && loc <= n) (inSmallRing(g, b) ? inRings : candidates).push(loc);
        }
    }
    // P-93.4.2.1.3: the one double bond outside the parent, of a group on a nitrogen atom of its suffix.
    const outside =
      !candidates.length && !isTetrahedral(d.kind)
        ? g.bonds.filter(
            b =>
              b.o === 2 &&
              b.a >= n &&
              b.b >= n &&
              hasLigandsAtBothEnds(g, b) &&
              !inSmallRing(g, b) &&
              !located.some(({ bond, doubleFrom }) =>
                bond ? bond.includes(b.a) && bond.includes(b.b) : doubleFrom === b.a || doubleFrom === b.b
              ) &&
              higherLigands(cipGraphContext(g), b)
          )
        : [];
    if (outside.length === 1) return { kind: d.kind, bond: [outside[0].a, outside[0].b] };
    if (!candidates.length) candidates = inRings;
    if (candidates.length !== 1)
      throw new NomenclatureError(
        'O descritor ' +
          d.kind +
          ' sem locante exige uma única posição estereoquímica possível; informe o locante.'
      );
    return { ...d, loc: candidates[0] };
  });
  const items = fromParent.map(d => {
    if (d.bond) return d;
    if (d.loc < 1 || d.loc > n)
      throw new NomenclatureError('Locante estereoquímico fora da cadeia: ' + d.loc + '.');
    const where = 'no locante ' + d.loc;
    if (isTetrahedral(d.kind)) return { kind: d.kind, center: d.loc - 1, where };
    // P-93.5.2.3: a compound locant names both atoms.
    if (d.to !== undefined) return { kind: d.kind, bond: [d.loc - 1, d.to - 1], where };
    const from = d.loc - 1,
      next = d.loc === n && cyclic ? 0 : d.loc,
      leaving = g.bonds.find(b => b.o === 2 && ((b.a === from && b.b >= n) || (b.b === from && b.a >= n))),
      inside = g.bonds.some(
        b => b.o === 2 && ((b.a === from && b.b === next) || (b.b === from && b.a === next))
      );
    // P-93.5.1.4.2.1 (a): a double bond that leaves the parent has the locant of its parent atom.
    if (!inside && leaving) return { kind: d.kind, bond: [leaving.a, leaving.b], where };
    return { kind: d.kind, bond: [from, next], where };
  });
  for (const { doubleFrom, ...item } of located)
    items.push({
      ...item,
      ...(doubleFrom !== undefined && { bond: exocyclicDouble(g, doubleFrom) }),
      where: 'num substituinte'
    });
  return applyStereodescriptors(g, items);
}
/* Whether each end of a double bond has a ligand other than hydrogen, so that its configuration shows. */
const hasLigandsAtBothEnds = (g, bond) =>
  [bond.a, bond.b].every(end => g.bonds.some(b => b !== bond && (b.a === end || b.b === end)));
/* P-93.5.1.4.1: a double bond in a ring of fewer than eight atoms. */
function inSmallRing(g, { a, b }) {
  const { adj } = cipGraphContext(g),
    distance = new Map([[a, 0]]);
  for (const [atom, steps] of distance)
    for (const { i } of adj[atom])
      if ((atom !== a || i !== b) && !distance.has(i)) distance.set(i, steps + 1);
  return distance.has(b) && distance.get(b) < 7;
}
/* The double bond of a ring atom to a group outside the ring, [ring atom, other]. */
function exocyclicDouble(g, from) {
  const bond = g.bonds.find(b => b.o === 2 && (b.a === from || b.b === from));
  if (!bond) throw new NomenclatureError('Um descritor E ou Z não corresponde a uma ligação dupla.');
  const other = bond.a === from ? bond.b : bond.a,
    { adj } = cipGraphContext(g),
    reached = new Set([from]);
  for (const atom of reached) for (const edge of adj[atom]) if (edge.bond !== bond) reached.add(edge.i);
  if (reached.has(other))
    throw new NomenclatureError('Descritores E/Z num sistema de anéis ainda não são suportados.');
  return [from, other];
}
/* The descriptors of a structure read from a name, tied to its atoms as applyIUPACStereo takes them
   in `located`: to be applied again in a larger structure that has a copy of it. */
export function locatedStereodescriptors(g) {
  const context = cipGraphContext(g);
  return [
    ...g.atoms.flatMap((_, center) => {
      const kind = cipTetraDescriptor(context, center);
      return kind ? [{ kind, center }] : [];
    }),
    ...g.bonds.flatMap(bond => {
      const kind = bond.o === 2 && cipDoubleDescriptor(context, bond);
      return kind ? [{ kind, bond: [bond.a, bond.b] }] : [];
    })
  ];
}
/* P-91.2, P-92: the descriptors of a name are those of the whole structure. A structure put together
   from that of an acid (its halide, anhydride or acylium cation) may rank the ligands of a unit in
   another order, so the descriptors read with the acid are applied again to it. `parts`: the
   structures read, with the atom of `g` each of their atoms is ({graph, atomOf}). */
export function reapplyStereodescriptors(g, parts) {
  const located = parts.flatMap(({ graph, atomOf }) =>
    locatedStereodescriptors(graph).map(({ kind, center, bond }) =>
      bond ? { kind, bond: bond.map(atomOf) } : { kind, center: atomOf(center) }
    )
  );
  if (!located.length) return g;
  for (const atom of g.atoms) atom.stereo = null;
  for (const bond of g.bonds) {
    delete bond.dir;
    delete bond.dirFrom;
  }
  return applyIUPACStereo(g, [], 0, false, located);
}
/* The ligands of an atom, null for a hydrogen that is not drawn or for the lone pair of a pyramidal
   stereogenic center. */
function ligandRefs(g, atomIndex) {
  const context = cipGraphContext(g),
    { adj } = context;
  let bondSum = 0;
  for (const edge of adj[atomIndex]) bondSum += edge.o;
  return [
    ...adj[atomIndex].map(edge => edge.i),
    ...Array(cipHydrogenCount(g.atoms[atomIndex], bondSum)).fill(null),
    ...(hasLonePairLigand(context, atomIndex, bondSum) ? [null] : [])
  ];
}
function setParity(g, center, parity) {
  g.atoms[center].stereo = parity && {
    parity,
    refs: ligandRefs(g, center).map(ref => (ref === null ? null : (g.atoms[ref].id ?? ref)))
  };
  clearDescriptors(g);
}
/* Whether the ligands of an atom differ with the configurations set so far. */
export function canBeStereogenic(g, center) {
  if (!hasFourLigands(g, center)) return false;
  const { stereo } = g.atoms[center];
  setParity(g, center, 1);
  const kind = cipTetraDescriptor(cipGraphContext(g), center);
  g.atoms[center].stereo = stereo;
  clearDescriptors(g);
  return Boolean(kind);
}
/* Whether an atom has four ligands, with one hydrogen atom at most. */
function hasFourLigands(g, center) {
  const refs = ligandRefs(g, center);
  return refs.length === 4 && refs.filter(ref => ref === null).length <= 1;
}
/* Sets the configuration every descriptor asks for. Those that do not depend on the others come
   first; the ones that depend on each other (the r and s of a ring: (1r,4r)-, P-92.6) are tried
   together until all of them are right. */
function applyStereodescriptors(g, items) {
  const units = new Set();
  for (const item of items) {
    const key = isTetrahedral(item.kind)
      ? 'tetra:' + item.center
      : 'double:' + Math.min(...item.bond) + ',' + Math.max(...item.bond);
    if (units.has(key))
      throw new NomenclatureError(
        'Descritores estereoquímicos conflitantes ou repetidos ' + item.where + '.'
      );
    units.add(key);
    if (isTetrahedral(item.kind)) {
      const refs = ligandRefs(g, item.center);
      if (refs.length !== 4 || refs.filter(ref => ref === null).length > 1)
        throw new NomenclatureError('O descritor ' + item.where + ' não identifica um centro estereogênico.');
      continue;
    }
    const [start, end] = item.bond;
    item.double = g.bonds.find(
      b => b.o === 2 && ((b.a === start && b.b === end) || (b.a === end && b.b === start))
    );
    if (!item.double || start === end)
      throw new NomenclatureError('O descritor ' + item.where + ' não corresponde a uma ligação dupla.');
  }
  const context = cipGraphContext(g),
    constraints = new Map(),
    current = item =>
      isTetrahedral(item.kind)
        ? cipTetraDescriptor(context, item.center)
        : // A name may cite the Z a small ring does not need.
          drawnDoubleDescriptor(context, item.double);
  // Each unit has two configurations.
  const set = (item, sign) => {
    if (isTetrahedral(item.kind)) return setParity(g, item.center, sign);
    if (sign) constraints.set(item, directionConstraint(g, item.double, sign));
    else constraints.delete(item);
    // Configurations that cannot be combined leave no direction, and so no descriptor.
    const all = [...constraints.values()];
    setDirections(g, [...all, ...oppositeSides(g, [...constraints.keys()], all)]);
    clearDescriptors(g);
  };
  const settle = item => {
    for (const sign of [1, -1]) {
      set(item, sign);
      if (current(item) === item.kind) return true;
    }
    set(item, 0);
    return false;
  };
  const ends = ({ a, b }) => [
      [a, b],
      [b, a]
    ],
    independent = item =>
      isTetrahedral(item.kind)
        ? differByConstitution(digraphAt(context, item.center))
        : ends(item.double).every(([center, across]) =>
            differByConstitution(digraphAt(context, center), across)
          ),
    dependent = items.filter(item => !independent(item)),
    right = () => items.every(item => current(item) === item.kind);
  for (const item of items) if (!dependent.includes(item)) settle(item);
  for (let pending = dependent; pending.length;) {
    const left = pending.filter(item => !settle(item));
    if (left.length === pending.length) break;
    pending = left;
  }
  let solved = right();
  if (!solved && dependent.length > MAX_DEPENDENT_UNITS)
    throw new NomenclatureError('Há centros estereogênicos dependentes demais para esta versão.');
  for (let choice = 0; !solved && choice < 2 ** dependent.length; choice++) {
    dependent.forEach((item, k) => set(item, choice & (1 << k) ? -1 : 1));
    solved = right();
  }
  if (!solved) {
    const wrong = items.find(item => current(item) !== item.kind);
    throw new NomenclatureError(
      wrong
        ? 'O descritor ' + wrong.kind + ' não corresponde à estereoquímica possível ' + wrong.where + '.'
        : 'Os descritores estereoquímicos não são compatíveis entre si.'
    );
  }
  // P-93.5.1.4.1: a small ring already fixes its double bonds. Their directions, on single bonds shared with other
  // double bonds, would give those a configuration that the name does not state.
  for (const item of items.filter(({ double }) => double && isCisInSmallRing(context, double))) set(item, 0);
  return g;
}
/* A configuration of a double bond as a relation between two of its single bonds, whose directions
   (/ and \\) are set together with those of the others, since they may share bonds. */
function directionConstraint(g, double, relation) {
  const [left, right] = [Math.min(double.a, double.b), Math.max(double.a, double.b)],
    single = center => g.bonds.find(b => b !== double && b.o === 1 && (b.a === center || b.b === center)),
    [a, b] = [single(left), single(right)];
  if (!a || !b) throw new NomenclatureError('Uma ligação dupla não tem ligantes que distingam E e Z.');
  return { a, b, relation };
}
/* The two single bonds at one end of a double bond are on opposite sides of it, when other double bonds give
   both a direction: ((2Z,4E,5E)-4-etilideno-hepta-2,5-dieno). */
function oppositeSides(g, items, constraints) {
  const used = new Set(constraints.flatMap(({ a, b }) => [a, b]));
  return items.flatMap(({ double }) =>
    [double.a, double.b].flatMap(center => {
      const [a, b] = [...used].filter(bond => bond !== double && (bond.a === center || bond.b === center));
      return b ? [{ a, b, relation: (a.a === center) === (b.a === center) ? -1 : 1 }] : [];
    })
  );
}
function setDirections(g, directionConstraints) {
  for (const bond of g.bonds) {
    delete bond.dir;
    delete bond.dirFrom;
  }
  const directionGraph = new Map();
  for (const constraint of directionConstraints) {
    if (constraint.a === constraint.b) {
      if (constraint.relation !== 1) return;
      continue;
    }
    if (!directionGraph.has(constraint.a)) directionGraph.set(constraint.a, []);
    if (!directionGraph.has(constraint.b)) directionGraph.set(constraint.b, []);
    directionGraph.get(constraint.a).push({ bond: constraint.b, relation: constraint.relation });
    directionGraph.get(constraint.b).push({ bond: constraint.a, relation: constraint.relation });
  }
  const directions = new Map();
  for (const bond of directionGraph.keys())
    if (!directions.has(bond)) {
      directions.set(bond, 1);
      const todo = [bond];
      for (let p = 0; p < todo.length; p++) {
        const current = todo[p],
          direction = directions.get(current);
        for (const edge of directionGraph.get(current)) {
          const expected = direction * edge.relation;
          if (directions.has(edge.bond)) {
            if (directions.get(edge.bond) !== expected) return;
          } else {
            directions.set(edge.bond, expected);
            todo.push(edge.bond);
          }
        }
      }
    }
  for (const [bond, direction] of directions) {
    bond.dirFrom = bond.a;
    bond.dir = direction === 1 ? '/' : '\\';
  }
}
