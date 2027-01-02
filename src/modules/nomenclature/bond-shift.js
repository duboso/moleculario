import { findRings } from '../graph.js';
import { kekuleForms, pairInPerfectMatchings } from './ring-matching.js';
/* P-25.7.1.2: localized double bonds. Two Kekulé structures of a ring system that differ along a circuit of 4n + 2
   atoms, as those of benzene, are one molecule; those that differ only along circuits of 4n atoms, as those of
   1,6-dimetil-heptaleno, are isomers, which the symbol Δ tells apart. The structures of a part of a ring system are
   classed by the circuits of 4n + 2 atoms that join them, in the manner of the conjugated circuits of M. Randić
   (Chem. Phys. Lett. 1976, 38, 68). A leaf module. */

// The most Kekulé structures a part is classed by: those with more are taken as delocalized, as the fullerenes are.
const MAX_FORMS = 200;
export const pairKey = (a, b) => (a < b ? a + ',' + b : b + ',' + a);
/* A ring system for the functions below, from its bonds, pairs of atoms, those that `isDoubleBond(a, b)` tells being
   double: {nodes (the atoms with ring double bonds), neighbors(node) (the others it is bonded to), countOf(node) (the
   number of its double bonds), isDoubleBond, hasLonePair(atom), ringNeighbors(atom)}. `hasLonePair(atom)` tells the atoms
   that have one when they have no ring double bond. */
export function ringSystemOf(bonds, isDoubleBond, hasLonePair) {
  const around = new Map(),
    counts = new Map();
  for (const pair of bonds)
    pair.forEach((atom, k) => {
      if (!around.has(atom)) around.set(atom, []);
      around.get(atom).push(pair[1 - k]);
      if (isDoubleBond(...pair)) counts.set(atom, (counts.get(atom) ?? 0) + 1);
    });
  const inside = new Map([...counts.keys()].map(atom => [atom, around.get(atom).filter(b => counts.has(b))]));
  return {
    nodes: [...counts.keys()],
    neighbors: node => inside.get(node),
    countOf: node => counts.get(node),
    isDoubleBond,
    ringNeighbors: atom => around.get(atom),
    hasLonePair: atom => !counts.has(atom) && hasLonePair(atom)
  };
}
const pairsOf = ({ nodes, neighbors }) =>
  nodes.flatMap(a =>
    neighbors(a)
      .filter(b => a < b)
      .map(b => [a, b])
  );
/* The bonds double in some Kekulé structures of the system and single in others, as pairs. */
export function alternatingPairs(system) {
  const { nodes, neighbors, countOf } = system;
  return pairsOf(system).filter(([a, b]) => {
    const found = pairInPerfectMatchings(nodes, neighbors, a, b, countOf);
    return found.with && found.without;
  });
}
/* The parts of a ring system that have bond-shift isomers: [{pairs (its alternating bonds), classes (lists of Kekulé
   structures, each the Set of the keys (pairKey) of its double bonds, those with more structures first), drawn (the
   class of the structure given)}]. */
export function bondShiftParts(system) {
  if (!mayHaveLocalizedBonds(pairsOf(system))) return [];
  return connectedParts(alternatingPairs(system)).flatMap(({ members, pairs }) => {
    if (!mayHaveLocalizedBonds(pairs) || joinedByLonePair(members, system)) return [];
    const inside = new Map(members.map(node => [node, []]));
    for (const [a, b] of pairs) {
      inside.get(a).push(b);
      inside.get(b).push(a);
    }
    const forms = kekuleForms(
      members,
      node => inside.get(node),
      node => inside.get(node).filter(other => system.isDoubleBond(node, other)).length,
      MAX_FORMS
    );
    if (!forms) return [];
    const classes = classedForms(forms.map(form => new Set(form.map(pair => pairKey(...pair))))),
      isDrawn = form => pairs.every(pair => form.has(pairKey(...pair)) === system.isDoubleBond(...pair));
    return classes.length > 1
      ? [{ pairs, classes, drawn: classes.find(structures => structures.some(isDrawn)) }]
      : [];
  });
}
/* Those of the alternating bonds of a part whose order is the same in all the Kekulé structures of a class. */
export const localizedPairs = (pairs, structures) =>
  pairs.filter(pair => new Set(structures.map(form => form.has(pairKey(...pair)))).size === 1);
/* Whether a ring atom with a lone pair joins two atoms of a part, `members`: its structures are then resonance forms,
   through those with charges (the 12-membered circuit of 3a¹-azafenaleno). */
const joinedByLonePair = (members, { ringNeighbors, hasLonePair }) =>
  [...new Set(members.flatMap(ringNeighbors))].some(
    atom => hasLonePair(atom) && ringNeighbors(atom).filter(other => members.includes(other)).length > 1
  );
const LONE_PAIR_ELEMENTS = ['N', 'P', 'As', 'Sb', 'Bi', 'O', 'S', 'Se', 'Te'];
export const hasLonePairOf = element => LONE_PAIR_ELEMENTS.includes(element);
/* The parts that bonds join: [{members, pairs}]. */
function connectedParts(pairs) {
  const partOf = new Map(),
    parts = new Set();
  for (const pair of pairs) {
    const [first, second] = pair.map(node => partOf.get(node) ?? { members: [node], pairs: [] });
    if (first !== second) {
      first.members.push(...second.members);
      first.pairs.push(...second.pairs);
      parts.delete(second);
    }
    first.pairs.push(pair);
    for (const node of first.members) partOf.set(node, first);
    parts.add(first);
  }
  return [...parts];
}
/* Whether bonds may have a circuit of 4n atoms: not when their rings all have 4n + 2, as the atoms within a circuit are
   paired with one another. */
function mayHaveLocalizedBonds(pairs) {
  const index = new Map([...new Set(pairs.flat())].map((node, k) => [node, k]));
  return findRings(
    index.size,
    pairs.map(pair => pair.map(node => index.get(node))),
    index.size
  ).some(ring => ring.length % 4 !== 2);
}
/* The structures in classes joined by circuits of 4n + 2 atoms, the largest class first. */
function classedForms(forms) {
  const classOf = forms.map((_, k) => k);
  for (let i = 0; i < forms.length; i++)
    for (let j = i + 1; j < forms.length; j++)
      if (classOf[i] !== classOf[j] && circuitsBetween(forms[i], forms[j]).every(size => size % 4 === 2)) {
        const [kept, joined] = [classOf[i], classOf[j]];
        classOf.forEach((own, k) => own === joined && (classOf[k] = kept));
      }
  return [...new Set(classOf)]
    .map(own => forms.filter((_, k) => classOf[k] === own))
    .sort((a, b) => b.length - a.length);
}
/* The sizes of the circuits in which two Kekulé structures differ. */
function circuitsBetween(one, other) {
  const differing = [...one].filter(key => !other.has(key)).concat([...other].filter(key => !one.has(key)));
  return connectedParts(differing.map(key => key.split(','))).map(({ pairs }) => pairs.length);
}
