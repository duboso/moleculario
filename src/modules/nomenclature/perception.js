import { CHALCOGENS } from '../elements.js';
import { bondingNumberOf } from './bonding-numbers.js';
import {
  cipDoubleDescriptor,
  ringSystemDoubleDescriptor,
  cipGraphContext,
  cipTetraDescriptor,
  doubleBondsLeaving,
  hasEquivalentTetrahedralLigands
} from './cip.js';
import { isMancudeRing, isRingAtom, perceiveRings } from './ring-perception.js';
/* The edges of an atom to the atoms other than hydrogen. */
export const heavyEdges = (atom, adj, atoms) => adj[atom].filter(edge => atoms[edge.i].el !== 'H');
/* P-44.1.2, P-63.1.3, P-62.2.1.3: the acyclic heteroatoms that carry suffix groups as a carbon atom
   does (trimetilsilanol, silanamina, boranamina, ácido silanocarboxílico), by the group on them. An
   -OH on boron or phosphorus belongs to an acid (P-67.1, P-68.1), and an amino group on phosphorus
   to its amide. */
export const TETRAVALENT = ['Si', 'Ge', 'Sn', 'Pb'];
const BEARERS = Object.freeze({
  O: [...TETRAVALENT, 'Bi'],
  S: [...TETRAVALENT, 'Bi'],
  N: [...TETRAVALENT, 'Bi', 'B'],
  C: [...TETRAVALENT, 'P', 'As', 'Sb', 'Bi', 'B']
});
export const isBearer = (el, group) => el === 'C' || BEARERS[group].includes(el);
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
/* The elements of a monocycle in the order of its bonds, the same text from whatever atom and in whatever direction. */
function elementsAround(ring, adj, atoms) {
  const order = [ring[0]];
  for (const atom of order) {
    const next = adj[atom].find(edge => ring.includes(edge.i) && !order.includes(edge.i));
    if (next) order.push(next.i);
  }
  const elements = order.map(i => atoms[i].el);
  return [elements, elements.slice().reverse()]
    .flatMap(list => list.map((_, k) => [...list.slice(k), ...list.slice(0, k)].join()))
    .sort()[0];
}
function monocycleSignature(ring, adj, atoms) {
  const ringSet = new Set(ring),
    bonds = ring
      .flatMap(i => adj[i].filter(edge => ringSet.has(edge.i) && i < edge.i).map(edge => edge.o))
      .sort();
  return (
    ring.length +
    '|' +
    elementsAround(ring, adj, atoms) +
    '|' +
    (isAromaticCarbocycle(ring, adj, atoms) ? 'ar' : bonds.join(','))
  );
}
/* P-28.2, P-31.1.4.2.4: whether `root`, in the heteromonocycle `ring`, is bonded to another ring with
   the same atoms in the same order, whatever their hydrogenation: the two make a ring assembly
   (3,3′,4,4′,5,6-hexa-hidro-2H,2′H-2,2′-bipirano). */
export function joinsRingOfSameAtoms(root, ring, adj, atoms) {
  const ringSet = new Set(ring),
    own = elementsAround(ring, adj, atoms);
  return adj[root].some(edge => {
    if (ringSet.has(edge.i)) return false;
    const other = monocycleOf(edge.i, ringSet, adj, atoms);
    return other?.length === ring.length && elementsAround(other, adj, atoms) === own;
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
  const heavy = heavyEdges(i, adj, atoms),
    nitrogen = heavy.find(edge => atoms[edge.i].el === 'N' && edge.o === 3);
  return (
    Boolean(nitrogen) &&
    heavy.length === 2 &&
    (atoms[nitrogen.i].q || 0) === 0 &&
    heavyEdges(nitrogen.i, adj, atoms).length === 1
  );
}
/* P-64.3.2: the sulfur, selenium or tellurium atom of a sulfinyl or sulfonyl group, or of an acid, on a carbonyl carbon
   atom, which makes a pseudoketone: 1-(metanossulfonil)etan-1-ona. */
export const isOxidizedChalcogen = ({ i, o }, adj, atoms) =>
  o === 1 &&
  ['S', 'Se', 'Te'].includes(atoms[i].el) &&
  !atoms[i].q &&
  adj[i].some(edge => edge.o === 2 && atoms[edge.i].el !== 'C');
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
/* The same with a nitrogen atom, or another chalcogen atom, in place of an =O at least: a sulfonimidoyl, sulfinimidoyl
   or sulfonothioyl group on carbon. */
export function isSulfurAcylAnalogue(sulfur, from, adj, atoms) {
  if (atoms[sulfur].el !== 'S' || atoms[sulfur].q || isRingAtom(sulfur, adj, atoms)) return false;
  const others = heavyEdges(sulfur, adj, atoms).filter(edge => edge.i !== from),
    doubles = others.filter(edge => edge.o === 2);
  return (
    (doubles.length === 1 || doubles.length === 2) &&
    others.length === doubles.length + 1 &&
    others.some(edge => edge.o === 1 && atoms[edge.i].el === 'C') &&
    doubles.some(edge => atoms[edge.i].el !== 'O') &&
    doubles.every(edge =>
      atoms[edge.i].el === 'N'
        ? !atoms[edge.i].q && !isRingAtom(edge.i, adj, atoms)
        : isDoubleChalcogen(edge, adj, atoms)
    )
  );
}
/* The groups of these that a nitrogen atom bears in the name of an amide: metanossulfonamido, metanossulfonimidamido. */
export const isAmideSulfur = (sulfur, nitrogen, adj, atoms) =>
  isSulfurAcyl(sulfur, nitrogen, adj, atoms) ||
  (isSulfurAcylAnalogue(sulfur, nitrogen, adj, atoms) &&
    adj[sulfur].some(edge => edge.o === 2 && atoms[edge.i].el === 'N'));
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
export function isDoubleChalcogen(edge, adj, atoms) {
  return (
    edge.o === 2 &&
    CHALCOGENS.includes(atoms[edge.i].el) &&
    !atoms[edge.i].q &&
    heavyEdges(edge.i, adj, atoms).length === 1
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
/* P-68.1.5.2.1, P-68.2: whether the group of silicon, boron and the like whose free valence on `from` is at `atom` is
   one of their hydrides, with carbon groups only, and not of an acid (N-etil-N-[(metilboranil)oxi]etanamina). */
export const isHydrideGroup = (atom, from, adj, atoms) =>
  [...TETRAVALENT, 'B'].includes(atoms[atom].el) &&
  !atoms[atom].q &&
  adj[atom].every(edge => edge.i === from || (edge.o === 1 && ['C', 'H'].includes(atoms[edge.i].el)));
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
        edge.o === 1 &&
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
      isHydrideGroup(i, chalcogen, adj, atoms) ||
      isOximeAcyl(i, chalcogen, nitrogen, adj, atoms) ||
      isOximeSulfonyl(i, chalcogen, nitrogen, adj, atoms) ||
      isPeroxyCarbonGroup(i, chalcogen, adj, atoms)
  );
}
/* P-68.3.1.1.1.3: the sulfonyl or sulfinyl group of an oxime, C=N-O-SO2-R, is one on the oxygen atom of the imine
   (N-[(metanossulfonil)oxi]propan-2-imina), not the ester of a sulfonic acid. */
const isOximeSulfonyl = (sulfur, oxygen, nitrogen, adj, atoms) =>
  atoms[oxygen].el === 'O' &&
  adj[nitrogen].some(edge => edge.o === 2 && atoms[edge.i].el === 'C') &&
  isSulfurAcyl(sulfur, oxygen, adj, atoms) &&
  adj[sulfur].every(edge => edge.o === 2 || edge.i === oxygen || atoms[edge.i].el === 'C');
/* The acyl or carbamoyl group of an oxime, C=N-O-CO-: beside a senior class it is a prefix too
   (N-[(metilcarbamoil)oxi]etanimidotioato de metila). */
function isOximeAcyl(carbon, oxygen, nitrogen, adj, atoms) {
  if (atoms[oxygen].el !== 'O' || atoms[carbon].el !== 'C' || atoms[carbon].q) return false;
  const others = heavyEdges(carbon, adj, atoms).filter(edge => edge.i !== oxygen);
  return (
    adj[nitrogen].some(edge => edge.o === 2 && atoms[edge.i].el === 'C') &&
    others.filter(edge => atoms[edge.i].el === 'O' && isDoubleChalcogen(edge, adj, atoms)).length === 1 &&
    others.every(edge =>
      atoms[edge.i].el === 'O' ? edge.o === 2 : edge.o === 1 && ['C', 'N'].includes(atoms[edge.i].el)
    )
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
/* Bismuth forms no acyl group: its =O is a prefix (carbonato de bis(oxobismutanila), P-68.3.3). */
export const hasHeteroMultipleBond = (carbon, adj, atoms) =>
  atoms[carbon].el !== 'Bi' &&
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
/* P-66.1.1.4.4: a carbon atom outside `blocked` whose amide gives an acylamino prefix: that of isAcylCarbon, or one on
   a ring nitrogen atom, whose amide has the suffix -carboxamide (morfolina-4-carboxamido). */
export function isAmidoCarbon(i, blocked, adj, atoms) {
  if (isAcylCarbon(i, blocked, adj, atoms)) return true;
  if (atoms[i].el !== 'C' || atoms[i].q || isRingAtom(i, adj, atoms)) return false;
  const others = heavyEdges(i, adj, atoms).filter(edge => !blocked.has(edge.i)),
    nitrogen = others.find(edge => edge.o === 1 && atoms[edge.i].el === 'N' && !atoms[edge.i].q);
  return (
    others.length === 2 &&
    others.some(edge => isDoubleChalcogen(edge, adj, atoms)) &&
    Boolean(nitrogen) &&
    isRingAtom(nitrogen.i, adj, atoms)
  );
}
/* P-66.3.5.3, P-66.4.2.3.6, P-68.3.1.3.4: a carbon atom whose bond to the hydrazine nitrogen atom `nitrogen` makes
   a hydrazide other than those of isAcylCarbon: R-C(=NH)-, H2N-NH-CO- or HN=N-CO-. */
export function isHydrazideCarbon(carbon, nitrogen, adj, atoms) {
  if (atoms[carbon].el !== 'C' || atoms[carbon].q || isRingAtom(carbon, adj, atoms)) return false;
  const others = heavyEdges(carbon, adj, atoms).filter(edge => edge.i !== nitrogen),
    isPlain = (i, neighbours) => !atoms[i].q && heavyEdges(i, adj, atoms).length === neighbours,
    imino = others.find(edge => edge.o === 2 && atoms[edge.i].el === 'N');
  if (imino) return isPlain(imino.i, 1) && others.every(edge => edge === imino || atoms[edge.i].el === 'C');
  const bearer = others.find(edge => atoms[edge.i].el === 'N');
  if (others.length !== 2 || !bearer || !others.some(edge => isDoubleChalcogen(edge, adj, atoms)))
    return false;
  const second = heavyEdges(bearer.i, adj, atoms).find(edge => edge.i !== carbon);
  return (
    isPlain(bearer.i, 2) &&
    atoms[second.i].el === 'N' &&
    (second.o === 2
      ? !atoms[second.i].q && heavyEdges(second.i, adj, atoms).length <= 2
      : isPlain(second.i, 1))
  );
}
/* P-66.4.2.3.5: the carbon or sulfur atom of a hydrazonamide, R-C(=N-NH2)- or R-S(=N-NH2)-, on the nitrogen atom
   `nitrogen`. */
export function isHydrazonoylCenter(carbon, nitrogen, adj, atoms) {
  if (!['C', 'S'].includes(atoms[carbon].el) || atoms[carbon].q || isRingAtom(carbon, adj, atoms))
    return false;
  const others = heavyEdges(carbon, adj, atoms).filter(edge => edge.i !== nitrogen),
    [imino] = others.filter(edge => edge.o === 2 && atoms[edge.i].el === 'N');
  if (!imino || atoms[imino.i].q || others.some(edge => edge !== imino && atoms[edge.i].el !== 'C'))
    return false;
  const [end, ...more] = heavyEdges(imino.i, adj, atoms).filter(edge => edge.i !== carbon);
  return (
    !more.length &&
    end?.o === 1 &&
    atoms[end.i].el === 'N' &&
    !atoms[end.i].q &&
    heavyEdges(end.i, adj, atoms).length === 1
  );
}
/* Every atom of a substituent hanging from blocked atoms through one bond. */
/* A carbon atom of a carboxy group, -COOH, its oxygen atoms terminal and uncharged, bonded to one
   other carbon atom. */
export function isCarboxyCarbon(carbon, adj, atoms) {
  if (atoms[carbon].el !== 'C' || atoms[carbon].q) return false;
  const heavy = i => heavyEdges(i, adj, atoms),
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
/* P-61.8: the chalcogen atom of each isocyanato-type prefix -N=C=X. */
const ISOCYANATE_PREFIXES = Object.freeze({ O: 'isocianato', S: 'isotiocianato', Se: 'isoselenocianato' });
/* The carbon of an isocyanato group or one of its chalcogen analogues, -N=C=X: neutral, with a
   double bond to a neutral nitrogen bonded to one other atom, and one to a terminal chalcogen. */
function isIsocyanateCarbon(carbon, adj, atoms) {
  const own = heavyEdges(carbon, adj, atoms);
  if (atoms[carbon].q || own.length !== 2 || own.some(edge => edge.o !== 2)) return false;
  const nitrogen = own.find(edge => atoms[edge.i].el === 'N'),
    chalcogen = own.find(edge => ISOCYANATE_PREFIXES[atoms[edge.i].el]);
  return Boolean(
    nitrogen &&
    chalcogen &&
    !atoms[nitrogen.i].q &&
    !atoms[chalcogen.i].q &&
    heavyEdges(nitrogen.i, adj, atoms).length === 2 &&
    heavyEdges(chalcogen.i, adj, atoms).length === 1
  );
}
/* P-61.9: the carbon of an isocyano group, -N⁺≡C⁻, terminal. */
function isIsocyanoCarbon(carbon, adj, atoms) {
  const own = heavyEdges(carbon, adj, atoms);
  return (
    atoms[carbon].q === -1 &&
    own.length === 1 &&
    own[0].o === 3 &&
    atoms[own[0].i].el === 'N' &&
    atoms[own[0].i].q === 1 &&
    heavyEdges(own[0].i, adj, atoms).length === 2
  );
}
/* P-61.9: whether a nitrogen bonded to `from` is an isocyano group, -N⁺≡C⁻. */
export function isIsocyanoGroup(nitrogen, from, adj, atoms) {
  const own = heavyEdges(nitrogen, adj, atoms);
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
  const own = heavyEdges(nitrogen, adj, atoms);
  if (own.length !== 2 || !own.some(edge => edge.i === from && edge.o === 1)) return null;
  const carbon = own.find(edge => edge.i !== from);
  if (atoms[carbon.i].el !== 'C' || !isIsocyanateCarbon(carbon.i, adj, atoms)) return null;
  const chalcogen = adj[carbon.i].find(edge => edge.i !== nitrogen && atoms[edge.i].el !== 'H');
  return ISOCYANATE_PREFIXES[atoms[chalcogen.i].el];
}
/* P-61.8: whether a nitrogen atom is that of an isocyanato group or an analogue, part of no chain of nitrogen atoms
   (1-isocianatotriazano). */
export const isIsocyanateNitrogen = (atom, adj, atoms) =>
  atoms[atom].el === 'N' &&
  adj[atom].some(edge => atoms[edge.i].el === 'C' && isIsocyanateCarbon(edge.i, adj, atoms));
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
  const heavy = i => heavyEdges(i, adj, atoms);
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
  const own = heavyEdges(nitrogen, adj, atoms),
    terminalO = (order, charge) =>
      own.filter(
        edge =>
          edge.o === order &&
          atoms[edge.i].el === 'O' &&
          (atoms[edge.i].q || 0) === charge &&
          heavyEdges(edge.i, adj, atoms).length === 1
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
  const own = heavyEdges(first, adj, atoms);
  if (atoms[first].el !== 'N' || atoms[first].q || own.length !== 2) return false;
  const oxygen = own.find(edge => edge.i !== from);
  return (
    own.some(edge => edge.i === from && edge.o === 1) &&
    atoms[oxygen.i].el === 'O' &&
    oxygen.o === 2 &&
    !atoms[oxygen.i].q &&
    heavyEdges(oxygen.i, adj, atoms).length === 1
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
  const heavy = i => heavyEdges(i, adj, atoms),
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
   prefixes: nitro, -N⁺(=O)O⁻ (P-61.3), azido and diazo (P-61.4), isocyano, -N⁺≡C⁻ (P-61.9) and aci-nitro
   (P-67.1.6). */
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
      if (
        atoms[edge.i].el !== 'H' &&
        (isNitroGroup(nitrogen, edge.i, adj, atoms) || isAciNitroGroup(nitrogen, edge.i, adj, atoms))
      ) {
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
/* P-68.3.1.2.1, P-68.3.1.4.1: the atoms of a hydrazine, or of a longer chain of nitrogen atoms, that can be a parent
   hydride bearing suffixes, or null: those of the only N–N bonds of the structure, neutral acyclic atoms bonded
   otherwise to carbon (or hydrogen) only, or to a group on O or S (1-metil-2-hidroxi-hidrazina). They carry the ring
   atoms of the structure, `orders`, those of their bonds, and `order`, the highest. */
export function hydrazineParentAtoms(view) {
  const { atoms, adj, heavy } = view,
    { ringAtoms } = perceiveRings(new Set(heavy), adj),
    pairs = nitrogenPairs(view),
    chain = pairs.length > 1 ? nitrogenPath(pairs) : null,
    chosen = pairs.length > 1 ? !chain && joinedPair(pairs, view) : (pairs[0] ?? null);
  if (!chain && (!chosen || chosen[2] > 2)) return null;
  const orders = chain?.orders ?? [chosen[2]],
    pair = Object.assign(chain?.path ?? chosen.slice(0, 2), {
      ringAtoms,
      orders,
      order: Math.max(...orders)
    });
  if (pair.order > 2) return null;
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
/* Whether a structure has nitrogen atoms bonded one to another, a parent hydride (triazano, hidrazina). */
export const hasNitrogenChain = view => nitrogenPairs(view).length > 0;
/* The chain that the bonds [atom, atom, order] make, from one end to the other: {path, orders}; null when they are
   not one unbranched chain. */
function nitrogenPath(pairs) {
  const beside = atom => pairs.filter(([a, b]) => a === atom || b === atom),
    members = [...new Set(pairs.flatMap(([a, b]) => [a, b]))],
    start = members.find(atom => beside(atom).length === 1);
  if (start === undefined || members.length !== pairs.length + 1) return null;
  const path = [start],
    orders = [];
  for (let next; (next = beside(path.at(-1)).find(([a, b]) => !path.includes(a) || !path.includes(b)));) {
    path.push(path.includes(next[0]) ? next[1] : next[0]);
    orders.push(next[2]);
  }
  return path.length === members.length ? { path, orders } : null;
}
/* P-66.3.5.1, P-66.4.3.4, P-68.3.1.3.5: of the N-N pairs around one carbon atom
   (hidrazinacarbohidrazida, hidrazinacarbohidrazonohidrazida, diazenocarbohidrazida), the one that
   is the parent: diazene, or else the hydrazine with substituents; the others are in the suffix.
   Of two with substituents, the one with more of them; null when that does not tell, unless the view has the
   one to take (`hydrazinePair`, of those tiedHydrazinePairs gives). */
function joinedPair(pairs, view) {
  const { found, tied } = joinedPairs(pairs, view);
  return (
    found ?? tied.find(([a, b]) => view.hydrazinePair?.includes(a) && view.hydrazinePair.includes(b)) ?? null
  );
}
/* The pairs of a structure with as many groups, of different kinds, any of which can be the parent. */
export function tiedHydrazinePairs(view) {
  const pairs = nitrogenPairs(view);
  return pairs.length > 1 ? joinedPairs(pairs, view).tied : [];
}
/* The bonds between two nitrogen atoms outside azido groups, [atom, atom, order]. */
function nitrogenPairs(view) {
  const { atoms, adj, heavy } = view,
    azido = chargeSeparatedPrefixAtoms(view),
    inChain = atom => atoms[atom].el === 'N' && !isIsocyanateNitrogen(atom, adj, atoms);
  return heavy.flatMap(a =>
    inChain(a) && !azido.has(a)
      ? adj[a].flatMap(edge => (edge.i > a && inChain(edge.i) ? [[a, edge.i, edge.o]] : []))
      : []
  );
}
function joinedPairs(pairs, { atoms, adj }) {
  const only = found => ({ found: found ?? null, tied: [] });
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
  if (shared === undefined || atoms[shared].el !== 'C') return only(null);
  const diazenes = pairs.filter(pair => pair[2] === 2);
  if (diazenes.length) return only(diazenes.length === 1 ? diazenes[0] : null);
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
    return new Set(best.map(pair => groups(pair).sort().join())).size === 1
      ? only(best[0])
      : { found: null, tied: best };
  }
  return only(substituted[0] ?? single[0]);
}
/* The hydrazine atom that a carbonyl carbon is attached to as to a parent atom, or null
   (P-65.2.1.2, P-68.3.1.2.4: ácido hidrazinacarboxílico, hidrazinacarboxamida, not
   aminocarbamic acid or aminoureia): the carbon has no other skeletal neighbour, only one
   hydrazine nitrogen, and a heteroatom group besides its oxo group. With a neighbour of carbon, silicon or
   another atom that bears carbon groups, or a hydrogen atom, the carbonyl and the hydrazine make a hydrazide (P-66.3: formo-hidrazida). */
export function hydrazineAttachment(view, pair, carbon) {
  if (!pair) return null;
  const { atoms, adj } = view,
    linked = adj[carbon].filter(edge => pair.includes(edge.i));
  if (
    linked.length !== 1 ||
    linked[0].o !== 1 ||
    // P-66.5.1.1.3: also a nitrile (hidrazinacarbonitrila), and on diazene an aldehyde
    // (diazenodicarbaldeído).
    (heavyEdges(carbon, adj, atoms).length < 3 &&
      pair.order === 1 &&
      !adj[carbon].some(edge => edge.o === 3)) ||
    adj[carbon].some(edge => isBearer(atoms[edge.i].el, 'C') || pair.ringAtoms.has(edge.i)) ||
    !adj[carbon].some(
      edge =>
        isDoubleChalcogen(edge, adj, atoms) || (edge.o >= 2 && atoms[edge.i].el === 'N' && !atoms[edge.i].q)
    )
  )
    return null;
  return linked[0].i;
}
/* P-65.6.3.2.1: whether the atom beyond the oxygen of an ester can bear the free valence of its
   organyl group: carbon, silicon, germanium, tin, lead, bismuth, or a ring atom of nitrogen, phosphorus or boron (acetato de
   borinan-1-ila, acetato de 2,5-dioxopirrolidin-1-ila). */
export const isEsterRoot = (atom, atoms, inRing) =>
  ['C', ...TETRAVALENT, 'Bi'].includes(atoms[atom].el) ||
  (['N', 'P', 'B'].includes(atoms[atom].el) && !atoms[atom].q && inRing(atom));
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
/* Records what a view was made from, for its atoms: its stereodescriptors (`stereo`, by default computed in its own
   structure), the structure given and the places of its atoms by id. */
export function recordView(atoms, { cipGraph, stereo, input, idx }) {
  STEREODESCRIPTORS.set(atoms, stereo ?? ownStereodescriptors(cipGraph));
  STRUCTURES.set(atoms, { input, idx });
}
/* The atoms of a view with other fields, `marks` (Map atom → fields). */
export function markedAtoms(atoms, marks) {
  if (!marks.size) return atoms;
  const marked = atoms.map((atom, i) => (marks.has(i) ? { ...atom, ...marks.get(i) } : atom));
  STEREODESCRIPTORS.set(marked, STEREODESCRIPTORS.get(atoms));
  STRUCTURES.set(marked, STRUCTURES.get(atoms));
  return marked;
}
/* P-61.8: whether a carbon atom is that of an isocyanato or isocyano group or of a chalcogen analogue: it belongs to
   those prefixes only, never to a parent or a suffix. */
export const isPrefixOnlyCarbon = (carbon, adj, atoms) =>
  isIsocyanateCarbon(carbon, adj, atoms) || isIsocyanoCarbon(carbon, adj, atoms);
export const structureOf = atoms => STRUCTURES.get(atoms);
function ownStereodescriptors(cipGraph) {
  const context = () => cipGraphContext(cipGraph),
    doubleBetween = (a, b) =>
      cipGraph.bonds.find(
        edge => edge.o === 2 && ((edge.a === a && edge.b === b) || (edge.a === b && edge.b === a))
      );
  return Object.freeze({
    tetra(atom) {
      if (!cipGraph.atoms[atom].stereo) return null;
      const kind = cipTetraDescriptor(context(), atom);
      return kind || (hasEquivalentTetrahedralLigands(cipGraph, atom) ? null : undefined);
    },
    double(a, b) {
      const bond = doubleBetween(a, b);
      return (bond && cipDoubleDescriptor(context(), bond)) || null;
    },
    // That of a double bond of the von Baeyer or spiro system of the atoms `members` (P-93.5.2.3).
    inSystem(a, b, members) {
      const bond = doubleBetween(a, b);
      return (bond && ringSystemDoubleDescriptor(context(), bond, members)) || null;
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
      inSystem: () => null,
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
    inSystem: (a, b, members) => source.inSystem(original(a), original(b), [...members].map(original)),
    leaving: (atom, members) => source.leaving(original(atom), [...members].map(original))
  });
}
/* P-62.5: the O⁻ atom of a nitrogen oxide, N⁺–O⁻, bonded to the cationic nitrogen atom only; undefined when it
   has none. */
export const oxideOfNitrogen = (nitrogen, adj, atoms) =>
  atoms[nitrogen].el === 'N' && atoms[nitrogen].q === 1
    ? adj[nitrogen].find(
        ({ i, o }) =>
          o === 1 && atoms[i].el === 'O' && atoms[i].q === -1 && heavyEdges(i, adj, atoms).length === 1
      )?.i
    : undefined;
/* P-62.5, P-66.5.4.1: the nitrogen atoms of the oxides of amines, imines and nitriles outside rings: those that
   bear an O⁻ and no other oxygen atom. */
export function acyclicOxides({ atoms, adj, heavy }, cyclicAtoms) {
  return heavy.flatMap(nitrogen => {
    const oxide = oxideOfNitrogen(nitrogen, adj, atoms);
    return oxide !== undefined &&
      !cyclicAtoms.has(nitrogen) &&
      heavyEdges(nitrogen, adj, atoms).every(({ i }) => i === oxide || atoms[i].el === 'C')
      ? [{ nitrogen, oxide }]
      : [];
  });
}
/* P-67.1.6: the group =N⁺(OH)-O⁻ of the aci-nitro compounds, on the carbon atom `from`. */
export function isAciNitroGroup(nitrogen, from, adj, atoms) {
  const o = adj[nitrogen].find(edge => edge.i === from)?.o;
  if (o !== 2 || atoms[nitrogen].el !== 'N' || atoms[nitrogen].q !== 1) return false;
  const others = heavyEdges(nitrogen, adj, atoms).filter(edge => edge.i !== from);
  return (
    others.length === 2 &&
    others.every(
      edge => atoms[edge.i].el === 'O' && edge.o === 1 && heavyEdges(edge.i, adj, atoms).length === 1
    ) &&
    others.filter(edge => atoms[edge.i].q === -1).length === 1
  );
}
/* P-68.3.1.3.6: whether an atom is the carbonyl carbon atom of a ketone with a diazenyl group, whose nitrogen atom is
   no amine nitrogen: bis(diazenil)metanona, 1-(fenildiazenil)etan-1-ona. */
export function isDiazenylKetone(carbon, adj, atoms) {
  const bonded = heavyEdges(carbon, adj, atoms),
    others = bonded.filter(edge => edge.o === 1),
    isDiazenyl = atom =>
      atoms[atom].el === 'N' &&
      !atoms[atom].q &&
      adj[atom].some(edge => edge.o === 2 && atoms[edge.i].el === 'N' && !atoms[edge.i].q);
  return (
    bonded.length === 3 &&
    others.length === 2 &&
    bonded.some(edge => isDoubleChalcogen(edge, adj, atoms)) &&
    others.some(edge => isDiazenyl(edge.i)) &&
    others.every(edge => atoms[edge.i].el === 'C' || isDiazenyl(edge.i))
  );
}
