import { perceiveAcylHalides } from './acyl-halide-groups.js';
import { perceiveCarbonicAcids } from './carbonic-centers.js';
import { perceivePolycarbonicChains } from './polycarbonic-chains.js';
import { perceivePhosphorusAcids } from './phosphorus-acids.js';
import { hydrogensOf } from '../chemistry.js';
import {
  STANDARD_BONDING_NUMBERS,
  bondingNumberOf,
  lambdaElement,
  bondingSymbol,
  lambdaOf
} from './bonding-numbers.js';
import { mononuclearParentStem } from './lexicon.js';
import { workingAtom } from './working-atom.js';
import {
  cipDoubleDescriptor,
  cipGraphContext,
  cipTetraDescriptor,
  doubleBondsLeaving,
  hasEquivalentTetrahedralLigands,
  normalizeNonStereogenicTetrahedralMarks
} from './cip.js';
import { isMancudeRing, perceiveRings } from './ring-perception.js';
import { analogueKindOfPattern } from './suffix-analogues.js';
import { acidEnd, nitrogenUnit, perceiveOxoacidGroups } from './suffix-groups.js';
import { REPLACEMENT_CHALCOGENS, analogueKind, peroxolKind } from './suffixes.js';
/* P-44.1.2, P-63.1.3, P-62.2.1.3: the acyclic heteroatoms that carry suffix groups as a carbon atom
   does (trimetilsilanol, silanamina, boranamina, ácido silanocarboxílico), by the group on them. An
   -OH on boron or phosphorus belongs to an acid (P-67.1, P-68.1), and an amino group on phosphorus
   to its amide. */
const TETRAVALENT = ['Si', 'Ge', 'Sn', 'Pb'];
const BEARERS = Object.freeze({
  O: [...TETRAVALENT, 'Bi'],
  S: [...TETRAVALENT, 'Bi'],
  N: [...TETRAVALENT, 'Bi', 'B'],
  C: [...TETRAVALENT, 'P', 'As', 'Sb', 'Bi', 'B']
});
const isBearer = (el, group) => el === 'C' || BEARERS[group].includes(el);
export function collectAlkylAtoms(start, blocked, adj, atoms) {
  const group = [],
    seen = new Set([start]),
    todo = [start];
  while (todo.length) {
    const u = todo.pop();
    group.push(u);
    for (const e of adj[u])
      if (atoms[e.i].el === 'C' && !blocked.has(e.i) && !seen.has(e.i)) {
        seen.add(e.i);
        todo.push(e.i);
      }
  }
  return group;
}
export function collectConnectedAtoms(start, blocked, adj, atoms) {
  if (start < 0 || blocked.has(start)) return [];
  const group = [],
    seen = new Set([start]),
    todo = [start];
  while (todo.length) {
    const u = todo.pop();
    group.push(u);
    for (const e of adj[u])
      if (atoms[e.i].el !== 'H' && !blocked.has(e.i) && !seen.has(e.i)) {
        seen.add(e.i);
        todo.push(e.i);
      }
  }
  return group;
}
/* Atoms of the substituent reached from start (blocked excluded) that lie on a ring: an atom is
   cyclic when one of its bonds is not a bridge of the substituent graph. */
export function substituentRingAtoms(start, blocked, adj, atoms) {
  return substituentRingBonds(start, blocked, adj, atoms).atoms;
}
/* Ring atoms and ring bonds ("a,b" with a<b): a bond is cyclic when it is not a bridge. */
/* Ring bonds of the part of the structure reached from `start` without crossing `blocked`. */
export function substituentRingBonds(start, blocked, adj, atoms) {
  const { ringAtoms, isRingBond } = perceiveRings(
    new Set(collectConnectedAtoms(start, blocked, adj, atoms)),
    adj
  );
  return { atoms: ringAtoms, has: isRingBond };
}
/* A phenyl-like ring: mancude, carbon only (see isMancudeRing). */
export function isAromaticCarbocycle(ring, adj, atoms) {
  return ring.every(i => atoms[i].el === 'C') && isMancudeRing(ring, adj);
}
function monocycleOf(atom, blocked, adj, atoms) {
  const cyclic = substituentRingBonds(atom, blocked, adj, atoms);
  if (!cyclic.atoms.has(atom)) return null;
  const ring = [atom];
  for (let p = 0; p < ring.length; p++)
    for (const edge of adj[ring[p]])
      if (cyclic.has(ring[p], edge.i) && !ring.includes(edge.i)) ring.push(edge.i);
  return ring;
}
function monocycleSignature(ring, adj, atoms) {
  const ringSet = new Set(ring),
    bonds = ring
      .flatMap(i => adj[i].filter(edge => ringSet.has(edge.i) && i < edge.i).map(edge => edge.o))
      .sort();
  return (
    ring.length +
    '|' +
    ring
      .map(i => atoms[i].el)
      .sort()
      .join('') +
    '|' +
    (isAromaticCarbocycle(ring, adj, atoms) ? 'ar' : bonds.join(','))
  );
}
/* P-28.2, P-31.1.4.2.4: whether `root`, in the heteromonocycle `ring`, is bonded to another ring with
   the same atoms in the same order, whatever their hydrogenation: the two make a ring assembly
   (3,3′,4,4′,5,6-hexa-hidro-2H,2′H-2,2′-bipirano). */
export function joinsRingOfSameAtoms(root, ring, adj, atoms) {
  const ringSet = new Set(ring),
    sequence = members => {
      const order = [members[0]];
      for (let k = 0; k < order.length; k++) {
        const next = adj[order[k]].find(edge => members.includes(edge.i) && !order.includes(edge.i));
        if (next) order.push(next.i);
      }
      return order.map(i => atoms[i].el);
    },
    turns = elements =>
      [elements, elements.slice().reverse()].flatMap(list =>
        list.map((_, k) => [...list.slice(k), ...list.slice(0, k)].join())
      ),
    own = turns(sequence(ring));
  return adj[root].some(edge => {
    if (ringSet.has(edge.i)) return false;
    const other = monocycleOf(edge.i, ringSet, adj, atoms);
    return other?.length === ring.length && own.includes(sequence(other).join());
  });
}
/* P-28, P-44.1.2.2: two identical rings joined by a single bond form a ring assembly (biphenyl),
   which is then the parent or substituent, never one ring substituting the other. */
export function joinsIdenticalRing(ringAtom, otherAtom, adj, atoms) {
  const ring = monocycleOf(ringAtom, new Set([otherAtom]), adj, atoms),
    other = monocycleOf(otherAtom, new Set([ringAtom]), adj, atoms);
  return (
    Boolean(ring && other) && monocycleSignature(ring, adj, atoms) === monocycleSignature(other, adj, atoms)
  );
}
/* P-66.5.1.2: a –C≡N group that is not the principal group is the prefix "cyano"; its carbon is
   then not part of the parent chain. */
export function isCyanoCarbon(i, adj, atoms) {
  if (atoms[i].el !== 'C' || (atoms[i].q || 0) !== 0) return false;
  const heavy = adj[i].filter(edge => atoms[edge.i].el !== 'H'),
    nitrogen = heavy.find(edge => atoms[edge.i].el === 'N' && edge.o === 3);
  return (
    Boolean(nitrogen) &&
    heavy.length === 2 &&
    (atoms[nitrogen.i].q || 0) === 0 &&
    adj[nitrogen.i].filter(edge => atoms[edge.i].el !== 'H').length === 1
  );
}
/* Whether `sulfur`, bonded to `from`, is that of a sulfonyl or sulfinyl group on carbon. */
export function isSulfurAcyl(sulfur, from, adj, atoms) {
  if (atoms[sulfur].el !== 'S' || atoms[sulfur].q) return false;
  const others = adj[sulfur].filter(edge => edge.i !== from && atoms[edge.i].el !== 'H'),
    oxo = others.filter(edge => atoms[edge.i].el === 'O' && edge.o === 2);
  return (
    (oxo.length === 1 || oxo.length === 2) &&
    others.length === oxo.length + 1 &&
    others.some(edge => edge.o === 1 && atoms[edge.i].el === 'C')
  );
}
/* P-66.1.1.4.2: whether `sulfur`, bonded to the nitrogen atom `from` of a more senior group, is that of a
   sulfamoyl group, with carbon groups at most on its own nitrogen atom. */
export function isSulfamoylGroup(sulfur, from, adj, atoms) {
  if (atoms[sulfur].el !== 'S' || atoms[sulfur].q) return false;
  const others = adj[sulfur].filter(edge => edge.i !== from && atoms[edge.i].el !== 'H'),
    oxo = others.filter(edge => atoms[edge.i].el === 'O' && edge.o === 2),
    [amino, ...rest] = others.filter(edge => !oxo.includes(edge));
  return (
    oxo.length === 2 &&
    !rest.length &&
    amino?.o === 1 &&
    atoms[amino.i].el === 'N' &&
    !atoms[amino.i].q &&
    adj[amino.i].every(edge => edge.i === sulfur || (edge.o === 1 && ['C', 'H'].includes(atoms[edge.i].el)))
  );
}
/* The oxygen or chalcogen (S, Se, Te) atom of a group =X on `atom`: terminal, uncharged; its edge. */
const CHALCOGEN_ELEMENTS = Object.freeze(['O', 'S', 'Se', 'Te']);
export function isDoubleChalcogen(edge, adj, atoms) {
  return (
    edge.o === 2 &&
    CHALCOGEN_ELEMENTS.includes(atoms[edge.i].el) &&
    !atoms[edge.i].q &&
    adj[edge.i].filter(x => atoms[x.i].el !== 'H').length === 1
  );
}
/* An oxygen bonded to `from`, uncharged, that is a hydroxy group or an ether oxygen (P-68.3.1.1:
   the groups of an oxime or a hydroxylamine). */
export function isOxyNeighbor(oxygen, from, adj, atoms) {
  if (atoms[oxygen].el !== 'O' || atoms[oxygen].q) return false;
  const others = adj[oxygen].filter(edge => edge.i !== from && atoms[edge.i].el !== 'H');
  return (
    others.length === 0 ||
    (others.length === 1 &&
      others[0].o === 1 &&
      atoms[others[0].i].el === 'C' &&
      !adj[others[0].i].some(edge => edge.o > 1 && ['O', 'N', 'S'].includes(atoms[edge.i].el)))
  );
}
/* P-68.3.1.1.1: an O or S atom on a nitrogen that is a prefix there: hydroxy, sulfanyl, alkoxy,
   alkylsulfanyl, aminooxy or aminosulfanyl (N-hidroximetanamina, N-(aminooxi)metanamina,
   N-sulfanilacetamida). One bonded to an acyl group makes another class. */
export function isNitrogenChalcogenGroup(chalcogen, nitrogen, adj, atoms) {
  if (!['O', 'S'].includes(atoms[chalcogen].el) || atoms[chalcogen].q) return false;
  // P-67.1.2.4: two of them make an acid of nitrogen or its ester (ácido metilazonoso), not provided.
  if (
    adj[nitrogen].some(
      edge =>
        edge.i !== chalcogen &&
        ['O', 'S'].includes(atoms[edge.i].el) &&
        !atoms[edge.i].q &&
        !isSulfurAcyl(edge.i, nitrogen, adj, atoms)
    )
  )
    return false;
  // A nitroso group makes the amide of nitrous acid (P-67.1.2.6.3).
  if (adj[chalcogen].some(edge => edge.i === nitrogen && edge.o !== 1)) return false;
  const others = adj[chalcogen].filter(edge => edge.i !== nitrogen && atoms[edge.i].el !== 'H');
  if (others.length > 1 || others.some(edge => edge.o !== 1)) return false;
  return others.every(
    ({ i }) =>
      (atoms[i].el === 'C' && !hasHeteroMultipleBond(i, adj, atoms)) ||
      isAminoNitrogen(i, chalcogen, adj, atoms) ||
      isPeroxyCarbonGroup(i, chalcogen, adj, atoms)
  );
}
/* P-63.4.2: the second atom of a peroxy or disulfanyl group with a carbon group on it
   (N-metil-N-(metilperoxi)metanamina). With hydrogen it is a suffix of the nitrogen (P-63.4.1:
   pirrolidina-1-peroxol), not provided. */
function isPeroxyCarbonGroup(atom, from, adj, atoms) {
  if (atoms[atom].el !== atoms[from].el || atoms[atom].q) return false;
  const others = adj[atom].filter(edge => edge.i !== from && atoms[edge.i].el !== 'H');
  return (
    others.length === 1 &&
    others[0].o === 1 &&
    atoms[others[0].i].el === 'C' &&
    !hasHeteroMultipleBond(others[0].i, adj, atoms)
  );
}
export const hasHeteroMultipleBond = (carbon, adj, atoms) =>
  adj[carbon].some(edge => edge.o > 1 && ['O', 'N', 'S'].includes(atoms[edge.i].el));
/* The nitrogen of an amino group on the O or S atom `from`, with at most carbon groups that are not
   acyl groups. */
export function isAminoNitrogen(nitrogen, from, adj, atoms) {
  return (
    atoms[nitrogen].el === 'N' &&
    !atoms[nitrogen].q &&
    adj[nitrogen].every(
      edge =>
        edge.o === 1 &&
        (edge.i === from ||
          atoms[edge.i].el === 'H' ||
          (atoms[edge.i].el === 'C' && !hasHeteroMultipleBond(edge.i, adj, atoms)))
    )
  );
}
/* The same with a double bond to a carbon atom or with acyl groups: [(propan-2-ilideno)amino]oxi,
   acetamidooxi. */
export const isOxyNitrogen = (nitrogen, from, adj, atoms) =>
  isAminoNitrogen(nitrogen, from, adj, atoms) ||
  (atoms[nitrogen].el === 'N' &&
    !atoms[nitrogen].q &&
    adj[nitrogen].every(edge => edge.i === from || (edge.o <= 2 && ['C', 'H'].includes(atoms[edge.i].el))));
export function isAcylCarbon(i, blocked, adj, atoms) {
  if (atoms[i].el !== 'C') return false;
  const others = adj[i].filter(edge => atoms[edge.i].el !== 'H' && !blocked.has(edge.i));
  return (
    others.some(edge => isDoubleChalcogen(edge, adj, atoms)) &&
    others.every(edge => atoms[edge.i].el === 'C' || isDoubleChalcogen(edge, adj, atoms))
  );
}
/* Every atom of a substituent hanging from blocked atoms through one bond. */
/* A carbon atom of a carboxy group, -COOH, its oxygen atoms terminal and uncharged, bonded to one
   other carbon atom. */
export function isCarboxyCarbon(carbon, adj, atoms) {
  if (atoms[carbon].el !== 'C' || atoms[carbon].q) return false;
  const heavy = i => adj[i].filter(edge => atoms[edge.i].el !== 'H'),
    own = heavy(carbon),
    terminalO = order =>
      own.filter(
        edge => edge.o === order && atoms[edge.i].el === 'O' && !atoms[edge.i].q && heavy(edge.i).length === 1
      ).length;
  return (
    own.length === 3 &&
    terminalO(2) === 1 &&
    terminalO(1) === 1 &&
    own.filter(edge => atoms[edge.i].el === 'C' && edge.o === 1).length === 1
  );
}
export function collectSubstituentAtoms(start, blocked, adj, atoms) {
  return collectConnectedAtoms(start, blocked, adj, atoms);
}
/* The working view of a structure shared by the naming stages: a copy of the atoms (stereo
   references kept), adjacency lists, the bond list, the heavy atoms and a CIP graph whose
   non-stereogenic tetrahedral marks are cleared. Returns null for an empty, disconnected or
   valence-flagged structure, which is not named. */
/* `stereo`: the stereodescriptors of a fragment, inherited from the molecule it was cut from
   (fragmentStereodescriptors); by default they are computed in the view's own structure. */
export function createMoleculeView(input, { stereo = null } = {}) {
  if (!input.atoms.length) return null;
  let atoms = input.atoms.map(atom => workingAtom(atom));
  const idx = new Map(atoms.map((a, i) => [a.id === undefined ? i : a.id, i])),
    adj = atoms.map(() => []),
    edges = [];
  for (const b of input.bonds) {
    const a = idx.get(b.a),
      c = idx.get(b.b);
    if (a === undefined || c === undefined) continue;
    adj[a].push({ i: c, o: b.o });
    adj[c].push({ i: a, o: b.o });
    edges.push({
      a,
      c,
      o: b.o,
      dir: b.dir,
      dirFrom: b.dirFrom === b.a ? a : b.dirFrom === b.b ? c : undefined
    });
  }
  const cipGraph = {
    atoms,
    bonds: edges.map(edge => ({ a: edge.a, b: edge.c, o: edge.o, dir: edge.dir, dirFrom: edge.dirFrom }))
  };
  normalizeNonStereogenicTetrahedralMarks(cipGraph);
  STEREODESCRIPTORS.set(atoms, stereo ?? ownStereodescriptors(cipGraph));
  STRUCTURES.set(atoms, { input, idx });
  const heavy = atoms.map((a, i) => (a.el === 'H' ? -1 : i)).filter(i => i >= 0);
  if (!heavy.length) return null;
  if (heavy.some(i => atoms[i]._valenceWarning)) return null;
  const seen = new Set([heavy[0]]),
    queue = [heavy[0]];
  for (let h = 0; h < queue.length; h++)
    for (const e of adj[queue[h]])
      if (atoms[e.i].el !== 'H' && !seen.has(e.i)) {
        seen.add(e.i);
        queue.push(e.i);
      }
  if (seen.size !== heavy.length) return null;
  const marks = ringBondingNumbers({ atoms, adj, heavy });
  if (marks.size) {
    const [stereodescriptors, structure] = [STEREODESCRIPTORS.get(atoms), STRUCTURES.get(atoms)];
    atoms = atoms.map((atom, i) => (marks.has(i) ? { ...atom, ...marks.get(i) } : atom));
    STEREODESCRIPTORS.set(atoms, stereodescriptors);
    STRUCTURES.set(atoms, structure);
  }
  const hydrogenCount = atom =>
    adj[atom].filter(edge => atoms[edge.i].el === 'H').length +
    (marks.get(atom)?.hx ??
      hydrogensOf(
        atoms[atom],
        adj[atom].reduce((sum, edge) => sum + edge.o, 0)
      ));
  return {
    input,
    atoms,
    idx,
    adj,
    edges,
    heavy,
    cipGraph,
    hydrogenCount,
    // The carbon atoms of isocyanato groups and their chalcogen analogues belong to those
    // prefixes only (P-61.8), never to a parent or a suffix.
    carbons: heavy.filter(
      i => atoms[i].el === 'C' && !isIsocyanateCarbon(i, adj, atoms) && !isIsocyanoCarbon(i, adj, atoms)
    )
  };
}
/* P-14.1.3: the ring heteroatoms with a nonstandard bonding number: Map atom → {el, hx}, the symbol of
   the element with its number and the hydrogen atoms that are not drawn. The bonding number counts
   every bond of a neutral atom; a cation that has gained a hydron (-io) has one bond more, and one whose
   ring bonds alone exceed the standard number has lost a hydride from the next one (P-73.3.1:
   5λ⁵-quinolizin-5-ílio). */
function ringBondingNumbers({ atoms, adj, heavy }) {
  const marks = new Map(),
    odd = heavy.filter(i => {
      const { el, q = 0 } = atoms[i];
      if (el === 'C' || !(el in STANDARD_BONDING_NUMBERS) || (q && q !== 1)) return false;
      return bondCount(i) !== STANDARD_BONDING_NUMBERS[el] + q || q === 1;
    });
  if (!odd.length) return marks;
  const { ringAtoms, isRingBond } = perceiveRings(new Set(heavy), adj);
  for (const i of odd) {
    if (!ringAtoms.has(i)) continue;
    const { el, q = 0 } = atoms[i],
      standard = STANDARD_BONDING_NUMBERS[el],
      total = bondCount(i),
      inRing = adj[i].reduce((sum, edge) => sum + (isRingBond(i, edge.i) ? edge.o : 0), 0);
    // One bond less than the standard number: a hydride lost from it, without λ (P-73.2.2.1:
    // 2,5-dioxopirrolidin-1-ílio).
    const number =
      q === 1 && inRing === standard + 1 ? standard + 2 : q === 1 && total < standard ? standard : total - q;
    if (Number.isInteger(number) && number !== standard && number >= 0 && number <= 7)
      marks.set(i, { el: lambdaElement(el, number), hx: hydrogensOf(atoms[i], drawnBonds(i)) });
  }
  return marks;
  function drawnBonds(i) {
    return adj[i].reduce((sum, edge) => sum + edge.o, 0);
  }
  function bondCount(i) {
    return drawnBonds(i) + hydrogensOf(atoms[i], drawnBonds(i));
  }
}
/* P-61.8: the chalcogen atom of each isocyanato-type prefix -N=C=X. */
const ISOCYANATE_PREFIXES = Object.freeze({ O: 'isocianato', S: 'isotiocianato', Se: 'isoselenocianato' });
/* The carbon of an isocyanato group or one of its chalcogen analogues, -N=C=X: neutral, with a
   double bond to a neutral nitrogen bonded to one other atom, and one to a terminal chalcogen. */
function isIsocyanateCarbon(carbon, adj, atoms) {
  const own = adj[carbon].filter(edge => atoms[edge.i].el !== 'H');
  if (atoms[carbon].q || own.length !== 2 || own.some(edge => edge.o !== 2)) return false;
  const nitrogen = own.find(edge => atoms[edge.i].el === 'N'),
    chalcogen = own.find(edge => ISOCYANATE_PREFIXES[atoms[edge.i].el]);
  return Boolean(
    nitrogen &&
    chalcogen &&
    !atoms[nitrogen.i].q &&
    !atoms[chalcogen.i].q &&
    adj[nitrogen.i].filter(edge => atoms[edge.i].el !== 'H').length === 2 &&
    adj[chalcogen.i].filter(edge => atoms[edge.i].el !== 'H').length === 1
  );
}
/* P-61.9: the carbon of an isocyano group, -N⁺≡C⁻, terminal. */
function isIsocyanoCarbon(carbon, adj, atoms) {
  const own = adj[carbon].filter(edge => atoms[edge.i].el !== 'H');
  return (
    atoms[carbon].q === -1 &&
    own.length === 1 &&
    own[0].o === 3 &&
    atoms[own[0].i].el === 'N' &&
    atoms[own[0].i].q === 1 &&
    adj[own[0].i].filter(edge => atoms[edge.i].el !== 'H').length === 2
  );
}
/* P-61.9: whether a nitrogen bonded to `from` is an isocyano group, -N⁺≡C⁻. */
export function isIsocyanoGroup(nitrogen, from, adj, atoms) {
  const own = adj[nitrogen].filter(edge => atoms[edge.i].el !== 'H');
  return (
    atoms[nitrogen].el === 'N' &&
    own.length === 2 &&
    own.some(edge => edge.i === from && edge.o === 1) &&
    own.some(edge => edge.i !== from && atoms[edge.i].el === 'C' && isIsocyanoCarbon(edge.i, adj, atoms))
  );
}
/* P-61.8: the isocyanato-type prefix of a nitrogen bonded to `from` (isocianato, isotiocianato),
   or null. */
export function isocyanatePrefixName(nitrogen, from, adj, atoms) {
  if (atoms[nitrogen].el !== 'N' || atoms[nitrogen].q) return null;
  const own = adj[nitrogen].filter(edge => atoms[edge.i].el !== 'H');
  if (own.length !== 2 || !own.some(edge => edge.i === from && edge.o === 1)) return null;
  const carbon = own.find(edge => edge.i !== from);
  if (atoms[carbon.i].el !== 'C' || !isIsocyanateCarbon(carbon.i, adj, atoms)) return null;
  const chalcogen = adj[carbon.i].find(edge => edge.i !== nitrogen && atoms[edge.i].el !== 'H');
  return ISOCYANATE_PREFIXES[atoms[chalcogen.i].el];
}
/* Heteroatoms that belong to the skeleton of a ring parent or ring substituent (P-22.2): the
   uncharged heteroatoms of ring systems made of C and the elements of STANDARD_BONDING_NUMBERS, with at
   least one carbon unless monocyclic (P-22.2.5: hexassilinano). Other heteroatoms stay out of the
   skeleton. One with a nonstandard bonding number has the symbol of the λ-convention (P-14.1.3). */
export function skeletalRingHeteroatoms(view) {
  const { atoms, adj, heavy, hydrogenCount } = view,
    { systems } = perceiveRings(new Set(heavy), adj),
    found = [],
    bonding = i => adj[i].reduce((sum, edge) => sum + edge.o, 0) + (hydrogenCount ? hydrogenCount(i) : 0),
    // A neutral heteroatom with its bonding number, or one that has gained a hydron (charge +1, one
    // bond more: the -ium of P-73.1.1.2) or lost a hydride (one bond less: the -ylium of P-73.3.1); an anion the
    // reverse (the -ide of P-72.2.2.1, the -uide of P-72.3).
    skeletal = i => {
      const { el, q = 0 } = atoms[i];
      if (el === 'C') return true;
      const excess = bonding(i) - (bondingNumberOf(el) ?? NaN);
      return q ? Math.abs(q) === 1 && Math.abs(Math.abs(excess) - 1) < 1e-6 : Math.abs(excess) < 1e-6;
    };
  for (const system of systems) {
    const members = [...system.atoms];
    if (
      members.every(skeletal) &&
      (members.some(i => atoms[i].el === 'C') ||
        members.every(i => adj[i].filter(edge => system.atoms.has(edge.i)).length === 2))
    )
      found.push(...members.filter(i => atoms[i].el !== 'C'));
  }
  return found;
}
/* P-61.4: an azido group on `from`, -N=N⁺=N⁻ or -N⁻-N⁺≡N: three terminal nitrogen atoms of
   total charge zero, the middle one +1, each with its standard valence. */
export function isAzidoGroup(first, from, adj, atoms) {
  const heavy = i => adj[i].filter(edge => atoms[edge.i].el !== 'H');
  const own = heavy(first);
  if (atoms[first].el !== 'N' || own.length !== 2 || !own.some(edge => edge.i === from && edge.o === 1))
    return false;
  const link = own.find(edge => edge.i !== from),
    second = link.i;
  if (atoms[second].el !== 'N' || atoms[second].q !== 1) return false;
  const rest = heavy(second).filter(edge => edge.i !== first);
  if (rest.length !== 1 || atoms[rest[0].i].el !== 'N' || heavy(rest[0].i).length !== 1) return false;
  const third = rest[0].i,
    [q1, q3] = [atoms[first].q || 0, atoms[third].q || 0];
  return link.o + rest[0].o === 4 && q1 === link.o - 2 && q3 === rest[0].o - 3;
}
/* P-61.3: a nitro group on `from`, -N⁺(=O)O⁻, its oxygen atoms terminal. */
export function isNitroGroup(nitrogen, from, adj, atoms) {
  if (atoms[nitrogen].el !== 'N' || atoms[nitrogen].q !== 1) return false;
  const own = adj[nitrogen].filter(edge => atoms[edge.i].el !== 'H'),
    terminalO = (order, charge) =>
      own.filter(
        edge =>
          edge.o === order &&
          atoms[edge.i].el === 'O' &&
          (atoms[edge.i].q || 0) === charge &&
          adj[edge.i].filter(x => atoms[x.i].el !== 'H').length === 1
      ).length === 1;
  return (
    own.length === 3 &&
    own.some(edge => edge.i === from && edge.o === 1) &&
    terminalO(2, 0) &&
    terminalO(1, -1)
  );
}
/* P-61.5: a nitroso group on `from`, -N=O, both atoms uncharged. */
export const isNitroOrNitroso = (nitrogen, from, adj, atoms) =>
  isNitroGroup(nitrogen, from, adj, atoms) || isNitrosoGroup(nitrogen, from, adj, atoms);
export function isNitrosoGroup(first, from, adj, atoms) {
  const own = adj[first].filter(edge => atoms[edge.i].el !== 'H');
  if (atoms[first].el !== 'N' || atoms[first].q || own.length !== 2) return false;
  const oxygen = own.find(edge => edge.i !== from);
  return (
    own.some(edge => edge.i === from && edge.o === 1) &&
    atoms[oxygen.i].el === 'O' &&
    oxygen.o === 2 &&
    !atoms[oxygen.i].q &&
    adj[oxygen.i].filter(edge => atoms[edge.i].el !== 'H').length === 1
  );
}
/* The atoms of the azido groups of a structure (P-61.4). */
function azidoAtoms(view) {
  const { atoms, adj, heavy } = view,
    found = new Set();
  for (const first of heavy.filter(atom => atoms[atom].el === 'N'))
    for (const edge of adj[first])
      if (atoms[edge.i].el !== 'H' && edge.o === 1 && isAzidoGroup(first, edge.i, adj, atoms)) {
        const second = adj[first].find(x => x.i !== edge.i && atoms[x.i].el === 'N').i,
          third = adj[second].find(x => x.i !== first && atoms[x.i].el === 'N').i;
        for (const atom of [first, second, third]) found.add(atom);
      }
  return found;
}
/* P-61.4: a diazo group on the carbon atom `from`, =N⁺=N⁻. */
export function isDiazoGroup(first, from, adj, atoms) {
  const heavy = i => adj[i].filter(edge => atoms[edge.i].el !== 'H'),
    own = heavy(first);
  if (atoms[first].el !== 'N' || atoms[first].q !== 1 || own.length !== 2) return false;
  const terminal = own.find(edge => edge.i !== from)?.i;
  return (
    own.every(edge => edge.o === 2) &&
    atoms[from].el === 'C' &&
    terminal !== undefined &&
    atoms[terminal].el === 'N' &&
    atoms[terminal].q === -1 &&
    heavy(terminal).length === 1
  );
}
/* The atoms of the groups whose charges cancel within the group and that are named as neutral
   prefixes: nitro, -N⁺(=O)O⁻ (P-61.3), azido and diazo (P-61.4) and isocyano, -N⁺≡C⁻ (P-61.9). */
export function chargeSeparatedPrefixAtoms(view) {
  if (!CHARGE_SEPARATED.has(view)) CHARGE_SEPARATED.set(view, findChargeSeparatedPrefixAtoms(view));
  return CHARGE_SEPARATED.get(view);
}
const CHARGE_SEPARATED = new WeakMap();
function findChargeSeparatedPrefixAtoms(view) {
  const { atoms, adj, heavy } = view,
    found = azidoAtoms(view);
  for (const nitrogen of heavy.filter(atom => atoms[atom].el === 'N'))
    for (const edge of adj[nitrogen])
      if (atoms[edge.i].el !== 'H' && isNitroGroup(nitrogen, edge.i, adj, atoms)) {
        found.add(nitrogen);
        for (const x of adj[nitrogen]) if (atoms[x.i].el === 'O') found.add(x.i);
      } else if (isDiazoGroup(nitrogen, edge.i, adj, atoms)) {
        for (const atom of [nitrogen, ...adj[nitrogen].map(x => x.i)]) if (atom !== edge.i) found.add(atom);
      } else if (atoms[edge.i].el !== 'H' && isIsocyanoGroup(nitrogen, edge.i, adj, atoms)) {
        found.add(nitrogen);
        for (const x of adj[nitrogen]) if (x.i !== edge.i && atoms[x.i].el === 'C') found.add(x.i);
      }
  return found;
}
/* P-68.3.1.2.1: the two atoms of a hydrazine that can be a parent hydride bearing suffixes, or
   null: the only N–N bond of the structure, single, between neutral acyclic nitrogen atoms bonded
   otherwise to carbon (or hydrogen) only, or to a group on O or S (1-metil-2-hidroxi-hidrazina). The pair carries the ring atoms of the structure. */
export function hydrazineParentAtoms(view) {
  const { atoms, adj, heavy } = view,
    { ringAtoms } = perceiveRings(new Set(heavy), adj),
    pairs = [];
  const azido = chargeSeparatedPrefixAtoms(view);
  for (const a of heavy)
    if (atoms[a].el === 'N' && !azido.has(a))
      for (const edge of adj[a]) if (edge.i > a && atoms[edge.i].el === 'N') pairs.push([a, edge.i, edge.o]);
  const chosen = pairs.length > 1 ? joinedPair(pairs, view) : (pairs[0] ?? null);
  if (!chosen || chosen[2] > 2) return null;
  const pair = Object.assign(chosen.slice(0, 2), { ringAtoms, order: chosen[2] });
  if (
    pair.some(
      atom =>
        (atoms[atom].q || 0) !== 0 ||
        ringAtoms.has(atom) ||
        adj[atom].some(
          edge =>
            !pair.includes(edge.i) &&
            !['C', 'H'].includes(atoms[edge.i].el) &&
            !(pair.order === 1 && isNitrogenChalcogenGroup(edge.i, atom, adj, atoms))
        )
    )
  )
    return null;
  return pair;
}
/* P-66.3.5.1, P-66.4.3.4, P-68.3.1.3.5: of the N-N pairs around one carbon atom
   (hidrazinacarbohidrazida, hidrazinacarbohidrazonohidrazida, diazenocarbohidrazida), the one that
   is the parent: diazene, or else the hydrazine with substituents; the others are in the suffix.
   Of two with substituents, the one with more of them; null when that does not tell. */
function joinedPair(pairs, { atoms, adj }) {
  // What is attached to a pair, as far as six bonds: the same text for the same groups.
  const branch = (atom, from, depth) =>
    atoms[atom].el +
    (atoms[atom].q || '') +
    (depth
      ? '(' +
        adj[atom]
          .filter(edge => edge.i !== from)
          .map(edge => edge.o + branch(edge.i, atom, depth - 1))
          .sort()
          .join('') +
        ')'
      : '');
  const around = pairs.map(([a, b]) =>
      [a, b].flatMap(atom =>
        adj[atom].filter(edge => edge.i !== a && edge.i !== b && atoms[edge.i].el !== 'H')
      )
    ),
    shared = around[0].find(edge => around.every(edges => edges.some(({ i }) => i === edge.i)))?.i;
  if (shared === undefined || atoms[shared].el !== 'C') return null;
  const diazenes = pairs.filter(pair => pair[2] === 2);
  if (diazenes.length) return diazenes.length === 1 ? diazenes[0] : null;
  const single = pairs.filter((_, k) => around[k].some(edge => edge.i === shared && edge.o === 1)),
    substituted = single.filter(pair => around[pairs.indexOf(pair)].length > 1);
  if (substituted.length > 1) {
    const groups = pair =>
        [pair[0], pair[1]].flatMap(atom =>
          adj[atom]
            .filter(edge => ![pair[0], pair[1], shared].includes(edge.i))
            .map(edge => edge.o + branch(edge.i, atom, 6))
        ),
      most = Math.max(...substituted.map(pair => groups(pair).length)),
      best = substituted.filter(pair => groups(pair).length === most);
    return new Set(best.map(pair => groups(pair).sort().join())).size === 1 ? best[0] : null;
  }
  return substituted[0] ?? single[0] ?? null;
}
/* The hydrazine atom that a carbonyl carbon is attached to as to a parent atom, or null
   (P-65.2.1.2, P-68.3.1.2.4: ácido hidrazinacarboxílico, hidrazinacarboxamida, not
   aminocarbamic acid or aminoureia): the carbon has no other skeletal neighbour, only one
   hydrazine nitrogen, and a heteroatom group besides its oxo group. With a carbon neighbour or a
   hydrogen atom, the carbonyl and the hydrazine make a hydrazide (P-66.3: formo-hidrazida). */
export function hydrazineAttachment(view, pair, carbon) {
  if (!pair) return null;
  const { atoms, adj } = view,
    linked = adj[carbon].filter(edge => pair.includes(edge.i));
  if (
    linked.length !== 1 ||
    linked[0].o !== 1 ||
    // P-66.5.1.1.3: also a nitrile (hidrazinacarbonitrila), and on diazene an aldehyde
    // (diazenodicarbaldeído).
    (adj[carbon].filter(edge => atoms[edge.i].el !== 'H').length < 3 &&
      pair.order === 1 &&
      !adj[carbon].some(edge => edge.o === 3)) ||
    adj[carbon].some(edge => atoms[edge.i].el === 'C' || pair.ringAtoms.has(edge.i)) ||
    !adj[carbon].some(
      edge =>
        isDoubleChalcogen(edge, adj, atoms) || (edge.o >= 2 && atoms[edge.i].el === 'N' && !atoms[edge.i].q)
    )
  )
    return null;
  return linked[0].i;
}
/* Characteristic groups found in the structure, each with the atoms it consists of and the
   carbon atom ("center") that carries it on a parent hydride (P-33, P-41):
     carbonyls      C=O carbons classified as acid, peroxy acid, ester, amide, hydrazide,
                    aldehyde, ketone or acyl halide
     nitriles, imines, thiols (kind thiol, selenol or tellurol), peroxols
     nitrogenAnalogues, oxoacidGroups  the groups whose suffix is formed by functional replacement
                    (suffix-groups.js)
     phosphorusAcids  the acids of phosphorus(V) and their esters (phosphorus-acids.js)
     carbonicAcids    the centers of carbonic acids and their esters (carbonic-centers.js)
     diazoniums     –N⁺≡N groups (P-73.2.2.3) with the carbon atom that bears them
     hydroxyCarbons carbon and silicon atoms bearing –OH (olateCarbons: carbons with –O⁻)
     amineGroups    acyclic amine nitrogens with their roots, carbon, silicon or boron atoms, and
                    `others`, the O and S atoms on them (P-68.3.1.1.1: N-hidroximetanamina)
     cyclicAtoms    atoms that belong to a ring */
/* P-64.1.2.2, P-64.4.1: whether an acyclic heteroatom bears characteristic groups as a parent hydride of
   its own: =O, =S, =N… on phosphorus, arsenic, antimony, bismuth, silicon and its group, sulfur,
   selenium and tellurium, or -OH on an atom with a nonstandard bonding number (fenil-λ³-iodanodiol).
   Not the atoms of acids and their derivatives, where a single bond joins the same atom to another
   heteroatom (P-65.3, P-67.1), nor sulfoxides and sulfones (P-63.6), nor iodosil and its analogues
   (P-61.3.2). */
const HETERONE_CENTERS = new Set([...TETRAVALENT, 'P', 'As', 'Sb', 'Bi', 'S', 'Se', 'Te']),
  ACID_CENTERS = new Set(['P', 'As', 'Sb', 'S', 'Se', 'Te']);
function isHeteroneCenter({ atoms, adj }, cyclicAtoms, i) {
  const { el } = atoms[i];
  if (el === 'C' || cyclicAtoms.has(i)) return false;
  const symbol = bondingSymbol(i, adj, atoms),
    groups = adj[i].filter(edge => atoms[edge.i].el !== 'H'),
    double = groups.filter(edge => edge.o === 2 && atoms[edge.i].el !== 'C');
  if (!double.length) return lambdaOf(symbol) !== null && mononuclearParentStem(symbol) !== null;
  if (!HETERONE_CENTERS.has(el) || (lambdaOf(symbol) === null && ['S', 'Se', 'Te'].includes(el)))
    return false;
  if (
    ACID_CENTERS.has(el) &&
    groups.some(edge => edge.o === 1 && !['C', el, ...TETRAVALENT, 'B'].includes(atoms[edge.i].el))
  )
    return false;
  // The binary oxides are named as inorganic compounds (dióxido de enxofre).
  if (
    groups.every(edge => edge.o === 2 && !['C', 'N'].includes(atoms[edge.i].el)) &&
    !hydrogensOf(i, adj, atoms)
  )
    return false;
  if (!['S', 'Se', 'Te'].includes(el)) return true;
  // P-68.4.3.2: di- and polysulfones; a thiosulfonate is an ester.
  const single = groups.filter(edge => edge.o === 1),
    alike = single.filter(edge => atoms[edge.i].el === el);
  if (alike.length)
    return alike.every(edge => adj[edge.i].some(item => item.o === 2 && atoms[item.i].el !== 'C'));
  return single.length < 2 || double.some(edge => atoms[edge.i].el === 'N');
}
/* P-65.6.3.2.1: whether the atom beyond the oxygen of an ester can bear the free valence of its
   organyl group: carbon, silicon, or a ring atom of nitrogen, phosphorus or boron (acetato de
   borinan-1-ila, acetato de 2,5-dioxopirrolidin-1-ila). */
export const isEsterRoot = (atom, atoms, inRing) =>
  ['C', 'Si'].includes(atoms[atom].el) ||
  (['N', 'P', 'B'].includes(atoms[atom].el) && !atoms[atom].q && inRing(atom));
export function perceiveCharacteristicGroups(view) {
  if (!CHARACTERISTIC_GROUPS.has(view)) CHARACTERISTIC_GROUPS.set(view, findCharacteristicGroups(view));
  return CHARACTERISTIC_GROUPS.get(view);
}
/* The groups of a structure, read by every class of names. */
const CHARACTERISTIC_GROUPS = new WeakMap();
function findCharacteristicGroups(view) {
  const { atoms, adj, heavy, carbons, hydrogenCount } = view;
  const carbonyls = [],
    nitriles = [],
    thiols = [],
    nitrogenAnalogues = [],
    imines = [],
    peroxols = [],
    isChalcogen = atom => ['O', 'S', 'Se', 'Te'].includes(atoms[atom].el),
    hydrazides = [];
  for (const carbon of carbons)
    for (const firstEdge of adj[carbon].filter(edge => isChalcogen(edge.i) && edge.o === 1)) {
      const first = firstEdge.i;
      if ((atoms[first].q || 0) !== 0) continue;
      const firstNeighbors = adj[first].filter(edge => atoms[edge.i].el !== 'H');
      if (
        firstNeighbors.length !== 2 ||
        firstNeighbors.some(edge => (edge.i !== carbon && !isChalcogen(edge.i)) || edge.o !== 1) ||
        hydrogenCount(first) !== 0
      )
        continue;
      const terminalEdge = firstNeighbors.find(edge => edge.i !== carbon);
      if (!terminalEdge) continue;
      const terminal = terminalEdge.i,
        terminalNeighbors = adj[terminal].filter(edge => atoms[edge.i].el !== 'H');
      // The terminal oxygen keeps its hydrogen, or has lost it as a hydron (peroxolate).
      const charge = atoms[terminal].q || 0;
      if (
        (charge === 0 || charge === -1) &&
        terminalNeighbors.length === 1 &&
        terminalNeighbors[0].i === first &&
        terminalNeighbors[0].o === 1 &&
        hydrogenCount(terminal) === 1 + charge
      ) {
        const kind = peroxolKind(atoms[first].el, atoms[terminal].el);
        // The analogues of the peroxy acids are not provided.
        if (kind === 'hydroperoxide' || !adj[carbon].some(edge => edge.o > 1 && atoms[edge.i].el !== 'C'))
          peroxols.push({ center: carbon, oxygens: [first, terminal], charge, kind });
      }
    }
  // A ring heteroatom bonded to a carbonyl carbon is an atom of a parent hydride or of a ring
  // substituent, so it counts as a skeletal neighbour of that carbon, like a carbon: next to a
  // ring carbonyl it makes a lactone, lactam or cyclic imide a ketone of the heterocycle
  // (P-65.6.5.1, P-66.1.4.1: oxan-2-ona, pirrolidina-2,5-diona); outside the ring it carries the
  // group as any parent atom does (P-65.1.2.2: pyrrolidine-1-carboxylic acid; P-66.1.1.1.1.3:
  // piperidine-1-carboxamide; P-66.1.3: an N-acyl group is a pseudoketone,
  // 1-(piperidin-1-yl)ethan-1-one).
  const skeletalHetero = new Set(skeletalRingHeteroatoms(view)),
    { isRingBond } = perceiveRings(new Set(heavy), adj),
    hydrazine = hydrazineParentAtoms(view),
    inRing = atom => adj[atom].some(edge => isRingBond(atom, edge.i)),
    // P-63.1.3, P-63.1.5: piperidin-1-ol, piperidina-1-tiol.
    isRingNitrogen = atom => atoms[atom].el === 'N' && !atoms[atom].q && skeletalHetero.has(atom),
    isCarbonOrChalcogen = (atom, nitrogen) =>
      atoms[atom].el === 'C' || isNitrogenChalcogenGroup(atom, nitrogen, adj, atoms);
  // The oxygen atom of a hydroxylamine or the first sulfur atom of a disulfide on the acyl atom `c`.
  const linksPseudoketone = c =>
    adj[c].some(({ i, o }) => {
      if (o !== 1 || atoms[i].q || inRing(i)) return false;
      const beyond = adj[i].filter(x => x.i !== c && atoms[x.i].el !== 'H');
      if (beyond.length !== 1 || beyond[0].o !== 1 || atoms[beyond[0].i].q || inRing(beyond[0].i))
        return false;
      const next = beyond[0].i;
      // P-68.4.1.3: three or more identical atoms (1-trioxidanilpropan-1-ona).
      const third = adj[next].find(x => x.i !== i && atoms[x.i].el !== 'H');
      if (
        third?.o === 1 &&
        atoms[next].el === atoms[i].el &&
        atoms[third.i].el === atoms[i].el &&
        !atoms[third.i].q &&
        !inRing(third.i)
      )
        return true;
      if (atoms[i].el === 'O') return atoms[next].el === 'N';
      return (
        REPLACEMENT_CHALCOGENS[atoms[i].el] &&
        atoms[next].el === atoms[i].el &&
        adj[next].some(
          x =>
            x.i !== i &&
            x.o === 1 &&
            ['C', 'O'].includes(atoms[x.i].el) &&
            !adj[x.i].some(y => isDoubleChalcogen(y, adj, atoms))
        )
      );
    });
  // The first atom of the organyl group on the oxygen atom of `edge`, that of an ester of the acid of
  // `center`; null for another atom, or for an acyl group (an anhydride).
  const organylBeyond = (edge, center) => {
    if (!CHALCOGEN_ELEMENTS.includes(atoms[edge.i].el) || atoms[edge.i].q || edge.o !== 1 || inRing(edge.i))
      return null;
    const beyond = adj[edge.i].filter(x => x.i !== center && atoms[x.i].el !== 'H'),
      root = beyond.length === 1 && beyond[0].o === 1 ? beyond[0].i : undefined;
    return root !== undefined &&
      isEsterRoot(root, atoms, atom => skeletalHetero.has(atom)) &&
      !hasHeteroMultipleBond(root, adj, atoms)
      ? root
      : null;
  };
  // The link of a peroxy ester, by the oxygen atom on the carbonyl carbon; null for another group.
  const peroxyEsterLink = (proximal, center) => {
    const terminal = adj[proximal].find(x => x.i !== center && atoms[x.i].el === 'O' && x.o === 1);
    if (!terminal || atoms[proximal].q || inRing(proximal)) return null;
    const root = organylBeyond(terminal, proximal);
    return root === null ? null : { proximal, oxygen: terminal.i, root };
  };
  // The class of an analogue that is not provided, by its other groups (P-41): an acid when one of
  // them keeps a hydrogen on a chalcogen, an ester, a halide or an amide otherwise.
  const analogueClass = single => {
    const chalcogens = single.filter(e => ['O', 'S', 'Se', 'Te'].includes(atoms[e.i].el));
    if (chalcogens.some(e => adj[e.i].filter(x => atoms[x.i].el !== 'H').length === 1)) return 'imidicAcid';
    if (chalcogens.length) return 'ester';
    return single.some(e => atoms[e.i].el !== 'N') ? 'acidHalide' : 'imidamide';
  };
  /* P-65.1.3.1, P-66.1.6.1.1, P-66.4.1: the carbon atom of an imidic acid, amidine, urea or
     guanidine, with its nitrogen atoms outside rings, each bearing only carbon, hydroxy or alkoxy
     groups: {center, kind, oxygen, nitrogens (in the order of the locants N, N′, N′′), nSubRoots
     (the groups on each)}. A carbon with a double-bonded nitrogen and another heteroatom that is
     none of these (an imidic ester, an amidrazone, an isothiourea…) is listed with kind null: its
     class is not provided. */
  for (const c of carbons) {
    // A hydrazine that is the parent hydride (hidrazinacarboximidamida).
    const attachment = hydrazineAttachment(view, hydrazine, c),
      heavyNs = adj[c].filter(e => atoms[e.i].el !== 'H' && e.i !== attachment),
      // P-68.3.1.1.3: a nitro or nitroso group is a prefix (N-hidroxi-1-nitroetan-1-imina).
      hetero = heavyNs.filter(
        e =>
          atoms[e.i].el !== 'C' &&
          !(skeletalHetero.has(e.i) && e.o === 1) &&
          !isNitroOrNitroso(e.i, c, adj, atoms)
      ),
      double = hetero.filter(e => e.o === 2),
      single = hetero.filter(e => e.o === 1);
    if (atoms[c].q || double.length !== 1 || !single.length || single.length + 1 !== hetero.length) continue;
    const [{ i: first }] = double,
      imino = atoms[first].el === 'N';
    if (inRing(first) || (!imino && !isDoubleChalcogen(double[0], adj, atoms))) continue;
    const amino = single.filter(e => atoms[e.i].el === 'N'),
      context = { inRing, organylBeyond },
      isGroup = heavyNs.length === 3 && amino.length === 2 && single.length === 2,
      // The analogues of an acid, amide or hydrazide have one group in place of the -OH.
      end = !isGroup && imino && single.length === 1 ? acidEnd(single[0], c, view, context) : null,
      isHalide = imino && single.length === 1 && ['F', 'Cl', 'Br', 'I'].includes(atoms[single[0].i].el);
    // A carbonyl carbon is one of the classes below; only urea is described here.
    if (!imino && !isGroup) continue;
    // P-68.3.1.3.5: the carbon atom of a formazan, a parent hydride.
    const nitrogenBeyond = (atom, order) =>
      adj[atom].some(x => x.o === order && atoms[x.i].el === 'N' && !atoms[x.i].q && !inRing(x.i));
    if (imino && single.length === 1 && amino.length && !inRing(amino[0].i))
      if (nitrogenBeyond(first, 1) && nitrogenBeyond(amino[0].i, 2)) continue;
    const units = [
        ...(isGroup || isHalide ? amino : []).map(e => nitrogenUnit(e, c, view, inRing)),
        ...(end ? [end] : []),
        ...(imino ? [nitrogenUnit(double[0], c, view, inRing)] : [])
      ],
      complete = units.every(Boolean) && (isGroup || isHalide || end !== null),
      // P-66.1.6.1.1, P-66.4.1.2.1: urea and guanidine have no nitrogen in place of a hydrogen atom.
      kind = !complete
        ? null
        : isGroup
          ? units.some(unit => unit.item === 'NN')
            ? null
            : imino
              ? 'guanidine'
              : analogueKind('urea', atoms[first].el)
          : isHalide
            ? units[0].item === 'N'
              ? 'acidHalide'
              : null
            : analogueKindOfPattern('C', [units[1].item], end.item);
    // A urea with other groups on its nitrogen atoms (semicarbazides) is classed below.
    if (!imino && !kind) continue;
    const located = kind ? units.flatMap(unit => unit.located) : [],
      nitrogenAtoms = kind
        ? units.flatMap(unit => unit.atoms).filter(atom => atoms[atom].el === 'N')
        : [...amino.map(e => e.i), ...(imino ? [first] : [])],
      chalcogen = imino ? (end && atoms[end.atoms[0]].el !== 'N' ? end.atoms[0] : null) : first;
    nitrogenAnalogues.push({
      center: c,
      kind,
      seniority: kind ?? analogueClass(single),
      oxygen: chalcogen,
      ester: kind ? (end?.ester ?? null) : null,
      // Every heteroatom of the group, and those cited as N, N′ and N′′ with the groups on each.
      atoms: [...nitrogenAtoms, ...(chalcogen === null ? [] : [chalcogen])],
      nitrogenAtoms,
      nitrogens: located.map(([nitrogen]) => nitrogen),
      nSubRoots: located.map(([, roots]) => roots.map(({ i, o }) => ({ i, o })))
    });
  }
  const analogueCenters = new Set(nitrogenAnalogues.map(group => group.center));
  for (const c of carbons) {
    const attachment = hydrazineAttachment(view, hydrazine, c),
      skeletal = e =>
        atoms[e.i].el === 'C' ||
        (e.o === 1 && !atoms[e.i].q && isBearer(atoms[e.i].el, 'C')) ||
        (skeletalHetero.has(e.i) && (isRingBond(c, e.i) || e.o === 1)) ||
        e.i === attachment,
      ns = adj[c].filter(e => atoms[e.i].el === 'C' || !skeletal(e)),
      heavyNs = adj[c].filter(e => atoms[e.i].el !== 'H');
    // =O, or =S, =Se or =Te alone (P-64.6.1, P-66.1.4): the classes with these are named alike.
    const doubleO = ns.filter(e => atoms[e.i].el === 'O' && e.o >= 1.75),
      replaced = ns.filter(e => atoms[e.i].el !== 'O' && isDoubleChalcogen(e, adj, atoms)),
      dbO = doubleO.length ? doubleO : replaced,
      chalcogen = dbO.length ? atoms[dbO[0].i].el : 'O',
      allSingleO = ns.filter(e => atoms[e.i].el === 'O' && e.o < 1.75);
    const singleO = allSingleO.filter(e => adj[e.i].filter(x => atoms[x.i].el !== 'H').length === 1),
      nSingle = ns.filter(e => atoms[e.i].el === 'N' && e.o < 1.75),
      nTriple = ns.filter(e => atoms[e.i].el === 'N' && e.o >= 2.75),
      halides = heavyNs.filter(e => ['F', 'Cl', 'Br', 'I'].includes(atoms[e.i].el) && e.o === 1);
    if (dbO.length) {
      const carbonCount = heavyNs.filter(skeletal).length;
      // P-65.1.5: -SH or -SR (Se, Te) on the acyl carbon, as in S-acids, dithioic acids and their
      // esters; a group with another acyl group beyond it (a thioanhydride) is neither.
      const singleX = heavyNs.filter(
          e => e.o === 1 && !skeletal(e) && REPLACEMENT_CHALCOGENS[atoms[e.i].el] && !atoms[e.i].q
        ),
        beyondX = singleX.flatMap(e => adj[e.i].filter(x => x.i !== c && atoms[x.i].el !== 'H')),
        replacedAcid =
          dbO.length === 1 &&
          singleX.length === 1 &&
          !allSingleO.length &&
          !nSingle.length &&
          heavyNs.length === carbonCount + 2 &&
          (chalcogen === 'O' || chalcogen === atoms[singleX[0].i].el),
        carbonBeyond = edges =>
          edges.length === 1 &&
          edges[0].o === 1 &&
          atoms[edges[0].i].el === 'C' &&
          !adj[edges[0].i].some(x => isDoubleChalcogen(x, adj, atoms)),
        replacement =
          (chalcogen === 'O' ? '' : '=' + chalcogen) + (replacedAcid ? '-' + atoms[singleX[0].i].el : '');
      const esterO = allSingleO.filter(e => {
        const bonded = adj[e.i].filter(x => atoms[x.i].el !== 'H');
        return (
          bonded.length === 2 &&
          bonded.some(x => x.i === c) &&
          bonded.some(
            x =>
              // P-65.6.3.2.1: also a silyl group (acetato de trimetilsilila) or a ring atom.
              (atoms[x.i].el === 'C' ||
                (chalcogen === 'O' && isEsterRoot(x.i, atoms, atom => skeletalHetero.has(atom)))) &&
              x.i !== c &&
              // A thioacyl group beyond the oxygen, or any acyl group in an analogue: an anhydride.
              !adj[x.i].some(
                y => (chalcogen !== 'O' || atoms[y.i].el !== 'O') && isDoubleChalcogen(y, adj, atoms)
              )
          )
        );
      });
      const peroxyOxygens = allSingleO.flatMap(edge => {
        const proximal = edge.i,
          neighbors = adj[proximal].filter(x => atoms[x.i].el !== 'H');
        if (edge.o !== 1 || neighbors.length !== 2 || !neighbors.some(x => x.i === c && x.o === 1)) return [];
        const terminalEdge = neighbors.find(x => x.i !== c && atoms[x.i].el === 'O' && x.o === 1);
        if (!terminalEdge) return [];
        const terminalNeighbors = adj[terminalEdge.i].filter(x => atoms[x.i].el !== 'H');
        // The terminal oxygen keeps its hydrogen, or has lost it as a hydron (peroxoate).
        const terminalCharge = atoms[terminalEdge.i].q || 0;
        if (
          (atoms[proximal].q || 0) !== 0 ||
          (terminalCharge !== 0 && terminalCharge !== -1) ||
          terminalNeighbors.length !== 1 ||
          terminalNeighbors[0].i !== proximal ||
          terminalNeighbors[0].o !== 1 ||
          hydrogenCount(terminalEdge.i) !== 1 + terminalCharge
        )
          return [];
        return [proximal, terminalEdge.i];
      });
      // P-65.6.3.2.1: the ester of a peroxy acid, -CO-O-O-R (etanoperoxoato de terc-butila).
      const peroxyEster =
        dbO.length === 1 &&
        chalcogen === 'O' &&
        allSingleO.length === 1 &&
        !nSingle.length &&
        heavyNs.length === carbonCount + 2
          ? peroxyEsterLink(allSingleO[0].i, c)
          : null;
      // P-72.2.2.2.1: an acid group that has lost its hydron is an anion (charge −1).
      const acidCharge = singleO.length === 1 ? atoms[singleO[0].i].q || 0 : 0;
      const isAcid =
        (replacedAcid && !beyondX.length) ||
        (dbO.length === 1 &&
          allSingleO.length === 1 &&
          singleO.length === 1 &&
          (acidCharge === 0 || acidCharge === -1) &&
          (atoms[dbO[0].i].q || 0) === 0 &&
          !nSingle.length &&
          heavyNs.length === carbonCount + 2);
      const isPeroxyAcid =
        chalcogen === 'O' &&
        dbO.length === 1 &&
        allSingleO.length === 1 &&
        peroxyOxygens.length === 2 &&
        !nSingle.length &&
        heavyNs.length === carbonCount + 2;
      const isEster =
        (replacedAcid && carbonBeyond(beyondX)) ||
        (dbO.length === 1 && esterO.length === 1 && !nSingle.length && heavyNs.length === carbonCount + 2);
      // P-66.3.1: a hydrazide, -CO-NH-NH2, is an amide whose nitrogen bears a second nitrogen;
      // the carbonyl carbon is the center, in the chain (-hidrazida) or attached to a ring
      // (-carbohidrazida), as for amides. Its N-substituents are carbon groups on the proximal
      // (N) and terminal (N′) nitrogens; other atoms there are not provided.
      const amideLike =
        dbO.length === 1 &&
        !allSingleO.length &&
        nSingle.length === 1 &&
        nSingle[0].o === 1 &&
        carbonCount <= 1 &&
        heavyNs.length === carbonCount + 2;
      const proximal = amideLike ? nSingle[0].i : null,
        terminalEdges =
          proximal === null
            ? []
            : adj[proximal].filter(
                edge =>
                  atoms[edge.i].el === 'N' && edge.o === 1 && !isNitroOrNitroso(edge.i, proximal, adj, atoms)
              );
      const hydrazide = (() => {
        if (terminalEdges.length !== 1) return null;
        const terminal = terminalEdges[0].i;
        if ((atoms[proximal].q || 0) !== 0 || (atoms[terminal].q || 0) !== 0) return null;
        const roots = (nitrogen, other) =>
          adj[nitrogen].filter(edge => edge.i !== other && atoms[edge.i].el !== 'H');
        const proximalRoots = roots(proximal, terminal).filter(edge => edge.i !== c),
          terminalRoots = roots(terminal, proximal);
        // P-66.3.3.3: an acyl group on N′ is a prefix (N′-benzoilbenzo-hidrazida); a carbon with
        // another multiple bond to a heteroatom, an acyl group on N or a nitrogen in a ring is
        // not provided.
        const acylLike = edge =>
            adj[edge.i].some(x => x.i !== terminal && x.o >= 1.75 && atoms[x.i].el !== 'C'),
          isAcyl = edge =>
            adj[edge.i].filter(x => x.o >= 1.75 && atoms[x.i].el !== 'C').length === 1 &&
            adj[edge.i].some(x => isDoubleChalcogen(x, adj, atoms));
        if (
          [...proximalRoots, ...terminalRoots].some(edge => atoms[edge.i].el !== 'C') ||
          proximalRoots.some(edge => edge.o !== 1) ||
          // P-66.3.3: an "-ilideno" group on N′ (N′-benzilidenoaceto-hidrazida).
          terminalRoots.some(edge => edge.o > 2) ||
          proximalRoots.some(acylLike) ||
          terminalRoots.some(edge => acylLike(edge) && !isAcyl(edge)) ||
          [proximal, terminal].some(nitrogen => adj[nitrogen].some(edge => isRingBond(nitrogen, edge.i))) ||
          proximalRoots.length > 1 ||
          terminalRoots.length > 2
        )
          return null;
        return {
          carbonyl: c,
          chalcogen,
          ox: dbO[0].i,
          nitrogen: proximal,
          terminalNitrogen: terminal,
          proximalNSubRoots: proximalRoots.map(edge => edge.i),
          terminalNSubRoots: terminalRoots.map(edge => edge.i)
        };
      })();
      // An acylated N–N that is not provided as a hydrazide (a ring nitrogen) stays an amide: an
      // acylamino prefix (1-acetamidopiperidina).
      const isHydrazide = Boolean(hydrazide);
      if (hydrazide) hydrazides.push(hydrazide);
      const isAmide =
        dbO.length === 1 &&
        !allSingleO.length &&
        nSingle.length === 1 &&
        heavyNs.length === carbonCount + 2 &&
        !isHydrazide;
      // A formyl carbon keeps its hydrogen; a C=O carbon double-bonded to its one carbon (a
      // ketene, H2C=C=O) is a ketone (ethenone, P-64.1.2).
      const isAldehyde =
        dbO.length === 1 &&
        !allSingleO.length &&
        !nSingle.length &&
        carbonCount <= 1 &&
        heavyNs.length === carbonCount + 1 &&
        hydrogenCount(c) > 0;
      // P-64.3.2, P-68.3.1.1.1: also a pseudoketone, -CO-O-NH2 or -CO-S-S-R.
      const pseudoketone =
        dbO.length === 1 &&
        !nSingle.length &&
        carbonCount === 1 &&
        heavyNs.length === 3 &&
        linksPseudoketone(c);
      const isKetone =
        dbO.length === 1 &&
        (!allSingleO.length || pseudoketone) &&
        !nSingle.length &&
        // P-64.2.2.4: the carbon atom of a ketene (etenona) has one neighbor.
        (carbonCount >= 2 || (carbonCount === 1 && !hydrogenCount(c))) &&
        heavyNs.length === carbonCount + (pseudoketone ? 2 : 1);
      const isAcidHalide =
        dbO.length === 1 &&
        !allSingleO.length &&
        !nSingle.length &&
        halides.length === 1 &&
        carbonCount <= 1 &&
        heavyNs.length === carbonCount + 2;
      carbonyls.push({
        c,
        chalcogen,
        ox: dbO.map(e => e.i),
        replacement,
        singleO: (replacedAcid ? singleX : singleO).map(e => e.i),
        allSingleO: allSingleO.map(e => e.i),
        peroxyOxygens,
        esterO: (replacedAcid ? singleX : esterO).map(e => e.i),
        nSingle: nSingle.map(e => e.i),
        halides: halides.map(e => e.i),
        carbonCount,
        // The charge of an acid or peroxy acid group: −1 for its anion; of an amide: +1 for its
        // cation (P-73.1.2.1: amidium).
        charge: isAcid
          ? acidCharge
          : isPeroxyAcid
            ? atoms[peroxyOxygens[1]].q || 0
            : isAmide
              ? atoms[nSingle[0].i].q || 0
              : 0,
        isAcid,
        isPeroxyAcid,
        peroxyEster,
        isEster,
        isAmide,
        isHydrazide,
        isAldehyde,
        isKetone,
        isAcidHalide,
        isUrea: analogueCenters.has(c)
      });
    }
    // A nitrile, or its cation (P-73.1.2.1: nitrilium, R–C≡N⁺H): charge +1.
    if (nTriple.length) nitriles.push({ c, ns: nTriple.map(e => e.i), charge: atoms[nTriple[0].i].q || 0 });
    for (const edge of ns.filter(
      e => atoms[e.i].el === 'N' && e.o >= 1.75 && e.o < 2.75 && !isDiazoGroup(e.i, c, adj, atoms)
    )) {
      // An imine nitrogen, or one that has gained a hydron (P-73.1.2: iminium, charge +1, with up to
      // two carbon groups) or lost one (P-72.2.2.2.3: iminide, −1, none).
      const nitrogenNeighbors = adj[edge.i].filter(x => atoms[x.i].el !== 'H'),
        charge = atoms[edge.i].q || 0;
      if (
        (charge === 0 || charge === 1 || charge === -1) &&
        // P-68.3.1.1.2: a neutral imine nitrogen may bear a hydroxy or alkoxy group (oximes:
        // N-hidroxipentan-2-imina).
        nitrogenNeighbors.every(
          x =>
            atoms[x.i].el === 'C' ||
            (charge === 0 &&
              x.o === 1 &&
              // P-62.3.1.1: also a silyl or boranyl group (N-(trimetilsilil)metanimina).
              // and a halogen atom (N-cloropropan-2-imina).
              (isBearer(atoms[x.i].el, 'N') ||
                ['F', 'Cl', 'Br', 'I'].includes(atoms[x.i].el) ||
                // N-nitroimidazolidin-2-imina.
                isNitroOrNitroso(x.i, edge.i, adj, atoms) ||
                isNitrogenChalcogenGroup(x.i, edge.i, adj, atoms)))
        ) &&
        nitrogenNeighbors.filter(x => x.o >= 1.75).length === 1 &&
        nitrogenNeighbors.filter(x => x.o === 1).length <= 1 + charge
      )
        imines.push({
          c,
          n: edge.i,
          nSubRoots: nitrogenNeighbors.filter(x => x.o === 1).map(x => x.i),
          charge
        });
    }
  }
  // P-72.2.2.2.2: a thiol group that has lost its hydron (thiolate).
  for (const sulfur of heavy.filter(i => atoms[i].el === 'S' && atoms[i].q === -1)) {
    const neighbors = adj[sulfur].filter(e => atoms[e.i].el !== 'H');
    if (neighbors.length === 1 && atoms[neighbors[0].i].el === 'C' && neighbors[0].o === 1)
      thiols.push({ sulfur, center: neighbors[0].i, charge: -1, kind: 'thiol' });
  }
  // P-65.3, P-66.1.1.2, P-66.3.1: these suffixes may be on any atom of a parent hydride, a ring heteroatom
  // included (pirrolidina-1-sulfonamida).
  const oxoacidGroups = perceiveOxoacidGroups(view, {
    isBearer: atom => atoms[atom].el === 'C' || skeletalHetero.has(atom),
    inRing,
    organylBeyond
  });
  for (const sulfur of heavy.filter(i => atoms[i].el === 'S' && (atoms[i].q || 0) === 0)) {
    const neighbors = adj[sulfur].filter(e => atoms[e.i].el !== 'H');
    if (
      neighbors.length === 1 &&
      neighbors[0].o === 1 &&
      (isBearer(atoms[neighbors[0].i].el, 'S') || isRingNitrogen(neighbors[0].i))
    )
      thiols.push({ sulfur, center: neighbors[0].i, charge: 0, kind: 'thiol' });
  }
  // P-63.1.5: selenols and tellurols (-SeH, -TeH on carbon).
  for (const [element, kind] of [
    ['Se', 'selenol'],
    ['Te', 'tellurol']
  ])
    for (const chalcogen of heavy.filter(i => atoms[i].el === element && !atoms[i].q)) {
      const neighbors = adj[chalcogen].filter(e => atoms[e.i].el !== 'H');
      if (
        neighbors.length === 1 &&
        neighbors[0].o === 1 &&
        (atoms[neighbors[0].i].el === 'C' || isRingNitrogen(neighbors[0].i))
      )
        thiols.push({ sulfur: chalcogen, center: neighbors[0].i, charge: 0, kind });
    }
  // The -SH of an S-acid is part of the acid group.
  const acidAtoms = new Set([
    ...carbonyls.filter(group => group.isAcid).flatMap(group => group.singleO),
    ...nitrogenAnalogues.filter(group => group.kind && !group.ester).map(group => group.oxygen),
    ...oxoacidGroups.filter(group => group.role === 'acid').flatMap(group => group.oxygens)
  ]);
  for (let k = thiols.length - 1; k >= 0; k--) if (acidAtoms.has(thiols[k].sulfur)) thiols.splice(k, 1);
  // Hydroxy groups, and those that have lost their hydron (P-72.2.2.2.2: olates).
  const hydroxyCarbons = [],
    olateCarbons = [];
  for (const i of heavy)
    if (
      atoms[i].el === 'O' &&
      adj[i].filter(e => atoms[e.i].el !== 'H').length === 1 &&
      adj[i].some(e => (isBearer(atoms[e.i].el, 'O') || isRingNitrogen(e.i)) && e.o === 1)
    ) {
      const bearer = adj[i].find(e => atoms[e.i].el !== 'H').i;
      if (!atoms[i].q) hydroxyCarbons.push(bearer);
      else if (atoms[i].q === -1 && (atoms[bearer].el === 'C' || isRingNitrogen(bearer)))
        olateCarbons.push(bearer);
    }
  const cyclicAtoms = perceiveRings(new Set(heavy), adj).ringAtoms;
  // P-64.4.2, P-66.1.5.2, P-68.4.3: the groups on a ring heteroatom with a nonstandard bonding number:
  // =O, =S… are ketones of the heterocycle (1λ⁶,2-tiazinano-1,1-diona), =N an imine, -OH an alcohol.
  // P-64.4, P-62.3.1.3, P-68.3.2.3.1, P-68.4.3: so are those on an acyclic heteroatom
  // (trifenil-λ⁵-fosfanona, (fenilimino)-λ⁴-sulfanona), unless they make an acid or its derivative.
  for (const i of heavy) {
    if (atoms[i].q) continue;
    if (skeletalHetero.has(i) ? lambdaOf(atoms[i].el) === null : !isHeteroneCenter(view, cyclicAtoms, i))
      continue;
    for (const edge of adj[i]) {
      const single = adj[edge.i].filter(x => x.i !== i && atoms[x.i].el !== 'H');
      if (isRingBond(i, edge.i) || atoms[edge.i].q) continue;
      if (isDoubleChalcogen(edge, adj, atoms))
        carbonyls.push({
          c: i,
          chalcogen: atoms[edge.i].el,
          ox: [edge.i],
          replacement: '',
          ...{ singleO: [], allSingleO: [], peroxyOxygens: [], esterO: [], nSingle: [], halides: [] },
          carbonCount: 2,
          charge: 0,
          isKetone: true,
          isUrea: false
        });
      else if (
        atoms[edge.i].el === 'O' &&
        edge.o === 1 &&
        !single.length &&
        (skeletalHetero.has(i) || !isBearer(atoms[i].el, 'O'))
      )
        hydroxyCarbons.push(i);
      else if (
        atoms[edge.i].el === 'N' &&
        edge.o === 2 &&
        single.length <= 1 &&
        single.every(x => x.o === 1 && isCarbonOrChalcogen(x.i, edge.i))
      )
        imines.push({ c: i, n: edge.i, nSubRoots: single.map(x => x.i), charge: 0 });
    }
  }
  // A ring nitrogen double-bonded to a ring carbon belongs to a heterocycle (P-22.2), not to an
  // imine group; nor does the nitrogen of an amidine, guanidine or imidic acid.
  for (let k = imines.length - 1; k >= 0; k--)
    if (cyclicAtoms.has(imines[k].n) || (!imines[k].charge && analogueCenters.has(imines[k].c)))
      imines.splice(k, 1);
  const carbonicAcids = perceiveCarbonicAcids(view, cyclicAtoms),
    // -NH-CO-O-N=: neither an amine nor the nitrogen of a carbamic ester.
    ofOxyNitrogen = carbonicAcids.filter(({ hydroxyls }) =>
      hydroxyls.some(({ root }) => root !== null && atoms[root].el === 'N')
    );
  const amideNitrogens = new Set([
    ...ofOxyNitrogen.flatMap(({ amino }) => (amino ? [amino.atom] : [])),
    ...carbonyls.filter(group => group.isAmide).flatMap(group => group.nSingle),
    ...hydrazides.map(group => group.nitrogen),
    ...nitrogenAnalogues.flatMap(group => group.nitrogenAtoms),
    ...oxoacidGroups.flatMap(group => group.atoms.filter(atom => atoms[atom].el === 'N'))
  ]);
  // Amine nitrogens, and those that have gained a hydron (P-73.1.2: aminium, charge +1, with up
  // to four carbon groups).
  const amineGroups = [];
  for (const nitrogen of heavy)
    if (atoms[nitrogen].el === 'N' && [0, 1, -1].includes(atoms[nitrogen].q || 0)) {
      if (cyclicAtoms.has(nitrogen)) continue;
      // P-62.5: an amine oxide, R3N⁺–O⁻, is an amine with an "N-oxide" (its O⁻ terminal).
      const oxide = adj[nitrogen].find(
        e =>
          e.o === 1 &&
          atoms[e.i].el === 'O' &&
          atoms[e.i].q === -1 &&
          adj[e.i].every(f => f.i === nitrogen || atoms[f.i].el === 'H')
      )?.i;
      const charge = oxide !== undefined && atoms[nitrogen].q === 1 ? 0 : atoms[nitrogen].q || 0,
        bonded = adj[nitrogen].filter(
          e => atoms[e.i].el !== 'H' && !(charge === 0 && oxide !== undefined && e.i === oxide)
        ),
        others = atoms[nitrogen].q
          ? []
          : bonded.filter(e => e.o === 1 && isNitrogenChalcogenGroup(e.i, nitrogen, adj, atoms)),
        neighbors = bonded.filter(e => !others.includes(e));
      if (charge === 0 && oxide !== undefined && neighbors.length > 3) continue;
      if (
        neighbors.length < 1 ||
        bonded.length > 3 + charge ||
        neighbors.some(
          e =>
            e.o !== 1 ||
            (atoms[e.i].el !== 'C' &&
              // P-62.2.1.3: piperidin-1-amina, trimetilsilanamina.
              !isRingNitrogen(e.i) &&
              (charge || !isBearer(atoms[e.i].el, 'N')))
        ) ||
        neighbors.filter(e => atoms[e.i].el === 'N').length > 1 ||
        amideNitrogens.has(nitrogen) ||
        nitriles.some(x => x.ns.includes(nitrogen))
      )
        continue;
      amineGroups.push({
        nitrogen,
        roots: neighbors.map(e => e.i),
        others: others.map(e => e.i),
        charge,
        ...(charge === 0 && atoms[nitrogen].q === 1 ? { oxide } : {})
      });
    }
  // P-73.2.2.3: diazonium groups, –N⁺≡N on a carbon atom: {center, nitrogens}.
  const diazoniums = [];
  for (const nitrogen of heavy) {
    if (atoms[nitrogen].el !== 'N' || atoms[nitrogen].q !== 1) continue;
    const neighbors = adj[nitrogen].filter(e => atoms[e.i].el !== 'H'),
      carbon = neighbors.find(e => atoms[e.i].el === 'C' && e.o === 1),
      terminal = neighbors.find(e => atoms[e.i].el === 'N' && e.o === 3);
    if (
      neighbors.length === 2 &&
      carbon &&
      terminal &&
      (atoms[terminal.i].q || 0) === 0 &&
      adj[terminal.i].every(e => e.i === nitrogen || atoms[e.i].el === 'H')
    )
      diazoniums.push({ center: carbon.i, nitrogens: [nitrogen, terminal.i] });
  }
  return {
    carbonyls,
    nitriles,
    diazoniums,
    thiols,
    oxoacidGroups,
    nitrogenAnalogues,
    // P-67.1.1, P-67.1.3.2: phosphinic, phosphonic and phosphoric acids and their esters.
    phosphorusAcids: perceivePhosphorusAcids(view, cyclicAtoms),
    // P-65.2.1: carbonic and carbamic acids, their analogues and esters.
    carbonicAcids,
    // P-65.5: acyl halides and pseudohalides.
    acylHalides: perceiveAcylHalides(view, cyclicAtoms),
    // P-65.2.3, P-66.1.6.1.4: polycarbonic acids and their derivatives, condensed ureas and guanidines.
    polycarbonic: perceivePolycarbonicChains(view, cyclicAtoms),
    imines,
    peroxols,
    hydrazides,
    hydroxyCarbons,
    olateCarbons,
    cyclicAtoms,
    // The acyclic heteroatoms that bear groups as parent hydrides (P-64.4.1).
    heteroneCenters: new Set(
      heavy.filter(i => !atoms[i].q && !skeletalHetero.has(i) && isHeteroneCenter(view, cyclicAtoms, i))
    ),
    amineGroups
  };
}
/* ================= Stereodescriptors of a view (P-93) =================
   Substituent groups are described from (adj, atoms), but their CIP descriptors depend on the
   whole molecule. Each view has a descriptor source, by atom index:
     tetra(atom)    the R/S (r/s) descriptor of a marked atom; null when the atom is unmarked or not
                    stereogenic (equivalent ligands); undefined when it cannot be described
     double(a, b)   the E/Z descriptor of the double bond a=b, or null
     leaving(atom, members)  that of the double bond from an atom to one outside `members`, or null
   A fragment cut from a molecule (a unit of a multiplicative name) inherits the source of the
   molecule, so its groups keep the descriptors they have there. */
const STEREODESCRIPTORS = new WeakMap();
/* The structure the view that owns `atoms` was made from: {input, idx (atom id → index)}. */
const STRUCTURES = new WeakMap();
export const structureOf = atoms => STRUCTURES.get(atoms);
function ownStereodescriptors(cipGraph) {
  const context = () => cipGraphContext(cipGraph);
  return Object.freeze({
    tetra(atom) {
      if (!cipGraph.atoms[atom].stereo) return null;
      const kind = cipTetraDescriptor(context(), atom);
      return kind || (hasEquivalentTetrahedralLigands(cipGraph, atom) ? null : undefined);
    },
    double(a, b) {
      const bond = cipGraph.bonds.find(
        edge => edge.o === 2 && ((edge.a === a && edge.b === b) || (edge.a === b && edge.b === a))
      );
      return (bond && cipDoubleDescriptor(context(), bond)) || null;
    },
    leaving(atom, members) {
      for (const { from, bond } of doubleBondsLeaving(cipGraph, members)) {
        const kind = from === atom ? cipDoubleDescriptor(context(), bond) : null;
        if (kind) return kind;
      }
      return null;
    }
  });
}
/* The descriptor source of the view that owns `atoms`. Atoms that belong to no view (a structure
   built here) have no source: their marked atoms cannot be described. */
export function stereodescriptorsOf(atoms) {
  return (
    STEREODESCRIPTORS.get(atoms) ??
    Object.freeze({
      tetra: atom => (atoms[atom].stereo ? undefined : null),
      double: () => null,
      leaving: () => null
    })
  );
}
/* The descriptor source of a fragment of the view owning `atoms`; `original(index)` is the
   molecule index of a fragment atom. */
export function fragmentStereodescriptors(atoms, original) {
  const source = stereodescriptorsOf(atoms);
  return Object.freeze({
    tetra: atom => source.tetra(original(atom)),
    double: (a, b) => source.double(original(a), original(b)),
    leaving: (atom, members) => source.leaving(original(atom), [...members].map(original))
  });
}
