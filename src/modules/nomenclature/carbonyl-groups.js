/* The groups on a carbon atom with a double-bonded chalcogen atom, =O, =S, =Se or =Te (P-64.6.1, P-66.1.4): acids,
   esters, amides, hydrazides, acyl halides, aldehydes and ketones. The classes with each of these atoms are
   named alike. */
import { CHALCOGENS, HALOGENS } from '../elements.js';
import { halideGroup } from './acyl-halide-groups.js';
import {
  heavyEdges,
  isDiazenylKetone,
  isDoubleChalcogen,
  isEsterRoot,
  isNitroOrNitroso,
  isOxidizedChalcogen,
  isSulfurAcyl
} from './perception.js';
import { REPLACEMENT_CHALCOGENS } from './replacement-chalcogens.js';
/* The carbonyl groups and the hydrazides of a structure. `context` tells the skeleton from its groups
   (characteristic-groups.js); `analogueCenters` are the carbon atoms of urea and the like. */
export function findCarbonylGroups(view, context, analogueCenters) {
  const carbonyls = [],
    hydrazides = [];
  for (const c of view.carbons) {
    const bonds = bondsAt(c, view, context);
    if (!bonds.dbO.length) continue;
    const hydrazide = hydrazideAt(c, bonds, view, context);
    // An acylated N–N that is not provided as a hydrazide (a ring nitrogen) stays an amide: an
    // acylamino prefix (1-acetamidopiperidina).
    if (hydrazide) hydrazides.push(hydrazide);
    carbonyls.push({
      ...carbonylGroup(c, bonds, Boolean(hydrazide), view, context),
      isUrea: analogueCenters.has(c)
    });
  }
  return { carbonyls, hydrazides };
}
/* The bonds of a carbon atom, by the groups they lead to:
     heavyNs, carbonCount   all but those to hydrogen, and how many lead to the skeleton
     dbO, chalcogen         those to the double-bonded chalcogen atoms, and their element
     allSingleO, singleO    those to single-bonded oxygen atoms, and to those with no other atom
     singleX                the same for sulfur, selenium and tellurium
     nSingle, halides       those to nitrogen and halogen atoms
     oneGroup               whether the group has one double-bonded atom and one single-bonded atom */
function bondsAt(c, { atoms, adj }, { isSkeletal, carbonic }) {
  const heavyNs = heavyEdges(c, adj, atoms),
    // P-65.1.8.2, P-67.3.1: a nitro, nitroso or acyloxy group on formic acid is a prefix, as a carbon group is.
    ns = heavyNs.filter(
      e =>
        atoms[e.i].el !== 'C' &&
        !isSkeletal(c, e) &&
        !isNitroOrNitroso(e.i, c, adj, atoms) &&
        !isOxidizedChalcogen(e, adj, atoms) &&
        carbonic.acyloxy.get(c) !== e.i
    ),
    doubleO = ns.filter(e => atoms[e.i].el === 'O' && e.o >= 1.75),
    dbO = doubleO.length
      ? doubleO
      : ns.filter(e => atoms[e.i].el !== 'O' && isDoubleChalcogen(e, adj, atoms)),
    allSingleO = ns.filter(e => atoms[e.i].el === 'O' && e.o < 1.75),
    carbonCount = heavyNs.length - ns.length;
  return {
    heavyNs,
    carbonCount,
    dbO,
    chalcogen: dbO.length ? atoms[dbO[0].i].el : 'O',
    allSingleO,
    singleO: allSingleO.filter(e => heavyEdges(e.i, adj, atoms).length === 1),
    singleX: ns.filter(e => e.o === 1 && REPLACEMENT_CHALCOGENS[atoms[e.i].el] && !atoms[e.i].q),
    nSingle: ns.filter(e => atoms[e.i].el === 'N' && e.o < 1.75 && !halideGroup(e.i, c, adj, atoms)),
    halides: heavyNs.filter(e => HALOGENS.includes(atoms[e.i].el) && e.o === 1),
    oneGroup: dbO.length === 1 && ns.length === 2
  };
}
/* The classes of the carbonyl group at `c`, from its bonds (bondsAt). */
function carbonylGroup(c, bonds, isHydrazide, view, context) {
  const { atoms, adj, hydrogenCount } = view,
    { heavyNs, carbonCount, dbO, chalcogen, allSingleO, singleO, singleX, nSingle, halides, oneGroup } =
      bonds,
    // P-65.1.5: -SH or -SR (Se, Te) on the acyl carbon, as in S-acids, dithioic acids and their
    // esters; a group with another acyl group beyond it (a thioanhydride) is neither.
    replacedAcid = oneGroup && singleX.length === 1,
    beyondX = singleX.flatMap(e => adj[e.i].filter(x => x.i !== c && atoms[x.i].el !== 'H')),
    isThioester =
      replacedAcid &&
      beyondX.length === 1 &&
      beyondX[0].o === 1 &&
      isEsterRoot(beyondX[0].i, atoms, context.inRing) &&
      !adj[beyondX[0].i].some(x => isDoubleChalcogen(x, adj, atoms)),
    esterO = esterOxygens(c, allSingleO, chalcogen, view, context),
    peroxyOxygens = peroxyAcidOxygens(c, allSingleO, view),
    // P-72.2.2.2.1: an acid group that has lost its hydron is an anion (charge −1).
    acidCharge = singleO.length === 1 ? atoms[singleO[0].i].q || 0 : 0,
    isAcid =
      (replacedAcid && !beyondX.length) ||
      (oneGroup && singleO.length === 1 && (acidCharge === 0 || acidCharge === -1) && !atoms[dbO[0].i].q),
    isPeroxyAcid = oneGroup && allSingleO.length === 1 && peroxyOxygens.length === 2,
    isAmide =
      !isHydrazide &&
      !isDiazenylKetone(c, adj, atoms) &&
      nSingle.length === 1 &&
      ((oneGroup && !allSingleO.length) || isOximeCarbamate(c, bonds, view, context)),
    // The double-bonded atom is the whole group.
    alone = dbO.length === 1 && heavyNs.length === carbonCount + 1,
    // P-64.3.2, P-68.3.1.1.1: also a pseudoketone, -CO-O-NH2 or -CO-S-S-R.
    // P-68.3.1.3.6: and one between two diazenyl groups, bis(diazenil)metanona.
    isPseudoketone =
      (oneGroup && !nSingle.length && carbonCount === 1 && linksPseudoketone(c, view, context)) ||
      isDiazenylKetone(c, adj, atoms);
  return {
    c,
    chalcogen,
    ox: dbO.map(e => e.i),
    replacement:
      (chalcogen === 'O' ? '' : '=' + chalcogen) + (replacedAcid ? '-' + atoms[singleX[0].i].el : ''),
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
    // P-65.6.3.2.1: the ester of a peroxy acid, -CO-O-O-R (etanoperoxoato de terc-butila).
    peroxyEster:
      oneGroup && chalcogen === 'O' && allSingleO.length === 1
        ? peroxyEsterLink(allSingleO[0].i, c, view, context)
        : null,
    isEster: isThioester || (oneGroup && esterO.length === 1),
    isAmide,
    isHydrazide,
    // A formyl carbon keeps its hydrogen; a C=O carbon double-bonded to its one carbon (a
    // ketene, H2C=C=O) is a ketone (ethenone, P-64.1.2).
    isAldehyde: alone && carbonCount <= 1 && hydrogenCount(c) > 0 && !view.ketoneValences?.has(c),
    // P-64.2.2.4: the carbon atom of a ketene (etenona) has one neighbor.
    // One with a free valence in a unit of a multiplicative name is a ketone too (di(etan-1-ona)).
    isKetone:
      (alone || isPseudoketone) &&
      (carbonCount >= 2 ||
        isDiazenylKetone(c, adj, atoms) ||
        (carbonCount === 1 && !hydrogenCount(c)) ||
        Boolean(carbonCount && view.ketoneValences?.has(c))),
    isAcidHalide:
      oneGroup && !allSingleO.length && !nSingle.length && halides.length === 1 && carbonCount <= 1
  };
}
/* P-65.1.8, P-66.1.1.1.2.2: the carbamate of an oxime, C=N-O-CO-N, is a formamide with a group on its carbon atom,
   1-{[(propan-2-ilideno)amino]oxi}formamida, and not an ester (P-68.3.1.1.1.4: "not azanyl carbamate"). The book has no such compound; the
   form is that of the Compendium of Pesticide Common Names (alanwood.net). */
function isOximeCarbamate(c, { heavyNs, dbO, chalcogen, allSingleO, nSingle }, { atoms, adj }, { inRing }) {
  if (heavyNs.length !== 3 || dbO.length !== 1 || chalcogen !== 'O') return false;
  if (allSingleO.length !== 1 || nSingle.length !== 1 || atoms[allSingleO[0].i].q || inRing(c)) return false;
  const beyond = heavyEdges(allSingleO[0].i, adj, atoms).filter(edge => edge.i !== c);
  return (
    beyond.length === 1 &&
    beyond[0].o === 1 &&
    atoms[beyond[0].i].el === 'N' &&
    !atoms[beyond[0].i].q &&
    adj[beyond[0].i].some(edge => edge.o === 2 && atoms[edge.i].el === 'C')
  );
}
/* The bonds, of `edges`, to the oxygen atom of an ester group on the carbonyl carbon `c`. */
const esterOxygens = (c, edges, chalcogen, { atoms, adj }, { skeletalHetero }) =>
  edges.filter(e => {
    const bonded = heavyEdges(e.i, adj, atoms);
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
/* The two oxygen atoms of a peroxy acid group, of the bonds `edges` of the carbonyl carbon `c`. */
const peroxyAcidOxygens = (c, edges, { atoms, adj, hydrogenCount }) =>
  edges.flatMap(edge => {
    const proximal = edge.i,
      neighbors = heavyEdges(proximal, adj, atoms);
    if (edge.o !== 1 || neighbors.length !== 2 || !neighbors.some(x => x.i === c && x.o === 1)) return [];
    const terminalEdge = neighbors.find(x => x.i !== c && atoms[x.i].el === 'O' && x.o === 1);
    if (!terminalEdge) return [];
    const terminalNeighbors = heavyEdges(terminalEdge.i, adj, atoms);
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
/* The link of a peroxy ester, by the oxygen atom on the carbonyl carbon; null for another group. */
function peroxyEsterLink(proximal, center, { atoms, adj }, { inRing, organylBeyond }) {
  const terminal = adj[proximal].find(x => x.i !== center && atoms[x.i].el === 'O' && x.o === 1);
  if (!terminal || atoms[proximal].q || inRing(proximal)) return null;
  const root = organylBeyond(terminal, proximal);
  return root === null ? null : { proximal, oxygen: terminal.i, root };
}
/* P-66.3.1: a hydrazide, -CO-NH-NH2, is an amide whose nitrogen bears a second nitrogen; the carbonyl carbon is the
   center, in the chain (-hidrazida) or attached to a ring (-carbohidrazida), as for amides. Its N-substituents are
   carbon groups on the proximal (N) and terminal (N′) nitrogens, or a sulfonyl group on the latter; other atoms there are not provided. Null for
   another group. */
function hydrazideAt(c, { dbO, chalcogen, nSingle, oneGroup, carbonCount }, { atoms, adj }, { isRingBond }) {
  if (!oneGroup || nSingle.length !== 1 || nSingle[0].o !== 1 || carbonCount > 1) return null;
  const proximal = nSingle[0].i,
    terminals = adj[proximal].filter(
      edge => atoms[edge.i].el === 'N' && edge.o === 1 && !isNitroOrNitroso(edge.i, proximal, adj, atoms)
    );
  if (terminals.length !== 1) return null;
  const terminal = terminals[0].i;
  if (atoms[proximal].q || atoms[terminal].q) return null;
  const roots = (nitrogen, other) =>
    adj[nitrogen].filter(edge => edge.i !== other && atoms[edge.i].el !== 'H');
  const proximalRoots = roots(proximal, terminal).filter(edge => edge.i !== c),
    terminalRoots = roots(terminal, proximal);
  // P-66.3.3.3: an acyl group on N′ is a prefix (N′-benzoilbenzo-hidrazida); a carbon with
  // another multiple bond to a heteroatom, an acyl group on N or a nitrogen in a ring is
  // not provided.
  const acylLike = edge =>
      adj[edge.i].some(
        x => x.i !== terminal && x.o >= 1.75 && atoms[x.i].el !== 'C' && !isRingBond(edge.i, x.i)
      ),
    isAcyl = edge =>
      adj[edge.i].filter(x => x.o >= 1.75 && atoms[x.i].el !== 'C').length === 1 &&
      adj[edge.i].some(x => isDoubleChalcogen(x, adj, atoms));
  if (
    proximalRoots.some(edge => atoms[edge.i].el !== 'C') ||
    // N′-(benzenossulfonil)benzo-hidrazida.
    terminalRoots.some(edge => atoms[edge.i].el !== 'C' && !isSulfurAcyl(edge.i, terminal, adj, atoms)) ||
    proximalRoots.some(edge => edge.o !== 1) ||
    // P-66.3.3: an "-ilideno" group on N′ (N′-benzilidenoaceto-hidrazida).
    terminalRoots.some(edge => edge.o > 2) ||
    proximalRoots.some(acylLike) ||
    terminalRoots.some(edge => atoms[edge.i].el === 'C' && acylLike(edge) && !isAcyl(edge)) ||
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
}
/* P-64.3.2, P-65.6.3.4.2: whether the acyl atom `c` bears the oxygen atom of a hydroxylamine or a chain of chalcogen
   atoms: a pseudoketone, -CO-O-NH2, -CO-S-S-R, or with three atoms or more, -CO-S-O-O-R. */
const linksPseudoketone = (c, { atoms, adj }, { inRing }) =>
  adj[c].some(({ i: first, o }) => {
    if (o !== 1 || inRing(first)) return false;
    const chain = [];
    let atom = first,
      beyond = null;
    for (let previous = c; ;) {
      const next = adj[atom].filter(x => x.i !== previous && atoms[x.i].el !== 'H');
      if (!CHALCOGENS.includes(atoms[atom].el) || atoms[atom].q || next.length > 1) return false;
      if (next.some(x => x.o !== 1)) return false;
      chain.push(atoms[atom].el);
      beyond = next[0]?.i ?? null;
      // The center of an acid or a sulfoxide ends the chain.
      if (beyond === null || !isLink(beyond)) break;
      [previous, atom] = [atom, beyond];
    }
    if (chain.length > 2) return true;
    if (beyond === null || atoms[beyond].q || inRing(beyond)) return false;
    if (chain.length === 1) return chain[0] === 'O' && atoms[beyond].el === 'N';
    return (
      chain[0] !== 'O' &&
      chain[0] === chain[1] &&
      atoms[beyond].el === 'C' &&
      !adj[beyond].some(y => isDoubleChalcogen(y, adj, atoms))
    );

    function isLink(i) {
      const bonds = adj[i].filter(x => atoms[x.i].el !== 'H');
      return (
        CHALCOGENS.includes(atoms[i].el) &&
        !atoms[i].q &&
        !inRing(i) &&
        bonds.length < 3 &&
        bonds.every(x => x.o === 1)
      );
    }
  });
