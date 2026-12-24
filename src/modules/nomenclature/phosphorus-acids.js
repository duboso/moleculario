import { hydrogensOf } from '../chemistry.js';
import { isRingAtom } from './ring-perception.js';
/* The mononuclear acids of phosphorus(V) (P-67.1.1.1), functional parent compounds that differ in
   their number of hydroxy groups:
     phosphinic  H2P(=O)(OH)   ácido fosfínico
     phosphonic  HP(=O)(OH)2   ácido fosfônico
     phosphoric  P(=O)(OH)3    ácido fosfórico
   The hydrogen atoms on phosphorus are substituted by organyl groups (P-67.1.1.2: ácido
   dimetilfosfínico), those of the hydroxy groups by the organyl groups of an ester (P-67.1.3.2:
   metilfosfonato de dietila, fosfato de trimetila). Below a senior class, the acyl group left
   without the hydroxy groups (P-67.1.4.1.1.2: fosfinoil, fosfonoil, fosforil) makes the prefix.
     acid, ester  classes of the acid and of its esters (P-41)
     parent       the suffix table's entry for the functional parent (suffixes.js) */
export const PHOSPHORUS_ACIDS = Object.freeze([
  {
    hydroxyls: 1,
    acid: 'phosphinicAcid',
    ester: 'phosphinicEster',
    parent: 'phosphinicParent',
    acyl: 'fosfinoil'
  },
  {
    hydroxyls: 2,
    acid: 'phosphonicAcid',
    ester: 'phosphonicEster',
    parent: 'phosphonicParent',
    acyl: 'fosfonoil'
  },
  {
    hydroxyls: 3,
    acid: 'phosphoricAcid',
    ester: 'phosphoricEster',
    parent: 'phosphoricParent',
    acyl: 'fosforil'
  }
]);
const PARENT_KINDS = new Map(
  PHOSPHORUS_ACIDS.flatMap(({ acid, ester, parent }) => [
    [acid, parent],
    [ester, parent]
  ])
);
/* The suffix kind of the functional parent that names a class of phosphorus acids or of their
   esters; undefined for the other classes. */
export const phosphorusParentKind = kind => PARENT_KINDS.get(kind);
/* The groups on a neutral phosphorus atom with one P=O bond and otherwise single bonds to carbon
   and oxygen, `from` (the atom a substituent group is attached through) aside:
     {oxo, carbons, hydroxyls: [oxygen], links: [{oxygen, root}]}
   where root is the carbon atom of an organyl group on oxygen. Null for any other phosphorus atom,
   and with an acyl group on oxygen (a mixed anhydride, P-67.1.3.3). */
export function phosphorylGroups(phosphorus, adj, atoms, from = null) {
  const heavyEdges = atom => adj[atom].filter(edge => atoms[edge.i].el !== 'H');
  if (atoms[phosphorus].el !== 'P' || atoms[phosphorus].q) return null;
  // The acids and their acyl groups are of phosphorus(V): not R-P=O, an oxophosphanyl.
  const bondSum = adj[phosphorus].reduce((sum, edge) => sum + edge.o, 0);
  if (bondSum + hydrogensOf(atoms[phosphorus], bondSum) !== 5) return null;
  const groups = { oxo: null, carbons: [], hydroxyls: [], links: [] };
  for (const edge of heavyEdges(phosphorus)) {
    if (edge.i === from) continue;
    const { el, q } = atoms[edge.i],
      beyond = heavyEdges(edge.i).filter(item => item.i !== phosphorus);
    if (q && el === 'O') return null;
    if (el === 'O' && edge.o === 2 && groups.oxo === null) groups.oxo = edge.i;
    else if (edge.o !== 1) return null;
    // P-67.1.1.2: a ring nitrogen atom is an organyl group's: ácido (morfolin-4-il)fosfônico.
    else if (el === 'C' || (el === 'N' && !q && isRingAtom(edge.i, adj, atoms))) groups.carbons.push(edge.i);
    else if (el !== 'O') return null;
    else if (!beyond.length) groups.hydroxyls.push(edge.i);
    else {
      const [{ i: root, o }] = beyond;
      if (beyond.length !== 1 || o !== 1 || atoms[root].el !== 'C') return null;
      if (adj[root].some(item => item.o === 2 && atoms[item.i].el !== 'C')) return null;
      groups.links.push({ oxygen: edge.i, root });
    }
  }
  return groups.oxo === null ? null : groups;
}
/* The phosphorus acids of a structure and their esters:
     [{phosphorus, kind (acid or ester class), parent, oxo, hydroxyls, links}]
   An acid with some of its hydroxy groups esterified is ranked with the esters (P-106.3.3,
   P-107.3: a carboxylic ester is senior to a partial ester of phosphoric acid). An atom in a ring
   belongs to a heterocycle (P-41, class 9: cyclic esters). */
export function perceivePhosphorusAcids({ atoms, adj, heavy }, cyclicAtoms) {
  return heavy.flatMap(phosphorus => {
    if (cyclicAtoms.has(phosphorus)) return [];
    const groups = phosphorylGroups(phosphorus, adj, atoms);
    if (!groups) return [];
    const { oxo, hydroxyls, links } = groups,
      entry = PHOSPHORUS_ACIDS.find(item => item.hydroxyls === hydroxyls.length + links.length);
    return entry
      ? [
          {
            phosphorus,
            kind: links.length ? entry.ester : entry.acid,
            parent: entry.parent,
            oxo,
            hydroxyls,
            links
          }
        ]
      : [];
  });
}
/* The candidates of each phosphorus class for the principal characteristic group (P-41). */
export function phosphorusCandidates(phosphorusAcids) {
  const candidates = {};
  for (const { kind, phosphorus } of phosphorusAcids) (candidates[kind] ??= []).push(phosphorus);
  return candidates;
}
