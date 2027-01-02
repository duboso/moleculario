/* The characteristic groups of a structure (P-33, P-41): the suffix groups on each atom, whatever their
   seniority, found once for each view of the molecule. The tests of single atoms and groups, and the view, are
   those of perception.js; the principal group is chosen from them in principal-group.js. */
import { CHALCOGENS, HALOGENS } from '../elements.js';
import { bondingSymbol, lambdaOf } from './bonding-numbers.js';
import { mononuclearParentStem } from './lexicon.js';
import { hydrogensOf } from '../chemistry.js';
import { peroxolKind } from './suffixes.js';
import {
  skeletalRingHeteroatoms,
  hydrazineParentAtoms,
  isNitrogenChalcogenGroup,
  isDoubleChalcogen,
  isEsterRoot,
  hasHeteroMultipleBond,
  hydrazineAttachment,
  isNitroOrNitroso,
  isBearer,
  TETRAVALENT,
  isAciNitroGroup,
  oxideOfNitrogen,
  isDiazoGroup,
  heavyEdges
} from './perception.js';
import { perceiveRings } from './ring-perception.js';
import { findCarbonylGroups } from './carbonyl-groups.js';
import { findNitrogenAnalogues } from './nitrogen-analogues.js';
import { perceiveOxoacidGroups } from './suffix-groups.js';
import { perceiveCarbonicAcids } from './carbonic-centers.js';
import { perceivePhosphorusAcids } from './phosphorus-acids.js';
import { isDisulfiteCenter } from './hetero-chains.js';
import { perceiveAcylHalides } from './acyl-halide-groups.js';
import { perceivePolycarbonicChains } from './polycarbonic-chains.js';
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
    groups = heavyEdges(i, adj, atoms),
    double = groups.filter(edge => edge.o === 2 && atoms[edge.i].el !== 'C');
  if (!double.length) return lambdaOf(symbol) !== null && mononuclearParentStem(symbol) !== null;
  if (!HETERONE_CENTERS.has(el) || (lambdaOf(symbol) === null && ['S', 'Se', 'Te'].includes(el)))
    return false;
  if (
    ACID_CENTERS.has(el) &&
    // No acid has =O on phosphorus, arsenic or antimony with the standard bonding number: [(2-metilpropil)amino]arsanona.
    lambdaOf(symbol) !== null &&
    !isDisulfiteCenter(i, { atoms, adj }) &&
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
  return (
    single.length < 2 || double.some(edge => atoms[edge.i].el === 'N') || isDisulfiteCenter(i, { atoms, adj })
  );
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
     formicLinks      the atoms that join the acyl group of another acid to a formic acid or its ester
     diazoniums     –N⁺≡N groups (P-73.2.2.3) with the carbon atom that bears them
     hydroxyCarbons carbon and silicon atoms bearing –OH (olateCarbons: carbons with –O⁻)
     amineGroups    acyclic amine nitrogens with their roots, carbon, silicon or boron atoms, and
                    `others`, the O and S atoms on them (P-68.3.1.1.1: N-hidroximetanamina)
     cyclicAtoms    atoms that belong to a ring */
export function perceiveCharacteristicGroups(view) {
  if (!CHARACTERISTIC_GROUPS.has(view)) CHARACTERISTIC_GROUPS.set(view, findCharacteristicGroups(view));
  return CHARACTERISTIC_GROUPS.get(view);
}
const isCyanideCarbon = (atom, { adj, atoms }) =>
  heavyEdges(atom, adj, atoms).some(edge => edge.o === 3 && atoms[edge.i].el === 'N');
/* The groups of a structure, read by every class of names. */
const CHARACTERISTIC_GROUPS = new WeakMap();
function findCharacteristicGroups(view) {
  const { atoms, heavy } = view,
    context = groupContext(view),
    { cyclicAtoms, skeletalHetero, inRing, organylBeyond } = context,
    nitrogenAnalogues = findNitrogenAnalogues(view, context),
    analogueCenters = new Set(nitrogenAnalogues.map(group => group.center)),
    { carbonyls, hydrazides } = findCarbonylGroups(view, context, analogueCenters),
    onHeteroatoms = findGroupsOnHeteroatoms(view, context),
    nitriles = findNitriles(view, context),
    { hydroxyCarbons, olateCarbons } = findHydroxyGroups(view, context);
  // P-65.3, P-66.1.1.2, P-66.3.1: these suffixes may be on any atom of a parent hydride, a ring heteroatom
  // included (pirrolidina-1-sulfonamida). On sulfur, -C≡N is an infix of its acids (P-67.1.2.3: sulfurocianídico).
  const oxoacidGroups = perceiveOxoacidGroups(view, {
    isBearer: atom => (atoms[atom].el === 'C' && !isCyanideCarbon(atom, view)) || skeletalHetero.has(atom),
    inRing,
    organylBeyond
  });
  // The -SH of an S-acid is part of the acid group.
  const acidAtoms = new Set([
    ...carbonyls.filter(group => group.isAcid).flatMap(group => group.singleO),
    ...nitrogenAnalogues.filter(group => group.kind && !group.ester).map(group => group.oxygen),
    ...oxoacidGroups.filter(group => group.role === 'acid').flatMap(group => group.oxygens)
  ]);
  const carbonicAcids = context.carbonic.acids,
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
  return {
    carbonyls: [...carbonyls, ...onHeteroatoms.carbonyls],
    nitriles,
    diazoniums: findDiazoniums(view),
    thiols: findThiols(view, context).filter(({ sulfur }) => !acidAtoms.has(sulfur)),
    oxoacidGroups,
    nitrogenAnalogues,
    // P-67.1.1, P-67.1.3.2: phosphinic, phosphonic and phosphoric acids and their esters.
    phosphorusAcids: perceivePhosphorusAcids(view, cyclicAtoms),
    // P-65.2.1: carbonic and carbamic acids, their analogues and esters.
    carbonicAcids,
    formicLinks: context.carbonic.links,
    // P-65.5: acyl halides and pseudohalides.
    acylHalides: perceiveAcylHalides(view, cyclicAtoms),
    // P-65.2.3, P-66.1.6.1.4: polycarbonic acids and their derivatives, condensed ureas and guanidines.
    polycarbonic: perceivePolycarbonicChains(view, cyclicAtoms),
    // A ring nitrogen double-bonded to a ring carbon belongs to a heterocycle (P-22.2), not to an
    // imine group; nor does the nitrogen of an amidine, guanidine or imidic acid.
    imines: [...findImines(view, context), ...onHeteroatoms.imines].filter(
      ({ c, n, charge }) => !cyclicAtoms.has(n) && (charge || !analogueCenters.has(c))
    ),
    peroxols: findPeroxols(view, context),
    hydrazides,
    hydroxyCarbons: [...hydroxyCarbons, ...onHeteroatoms.hydroxyCarbons],
    olateCarbons,
    cyclicAtoms,
    // The acyclic heteroatoms that bear groups as parent hydrides (P-64.4.1).
    heteroneCenters: new Set(
      heavy.filter(i => !atoms[i].q && !skeletalHetero.has(i) && isHeteroneCenter(view, cyclicAtoms, i))
    ),
    amineGroups: findAmines(
      view,
      context,
      atom => amideNitrogens.has(atom) || nitriles.some(({ ns }) => ns.includes(atom))
    )
  };
}
/* What the tests of the groups share, about the skeleton that bears them:
     skeletalHetero, isRingBond, cyclicAtoms   the ring heteroatoms of the skeleton, the ring bonds and atoms
     inRing, isRingNitrogen   whether an atom is in a ring, or a ring nitrogen atom that bears groups
     isRingHydroxyBearer      whether it is a ring heteroatom that can bear -OH or -SH
     isSkeletal       whether an edge of a carbon atom leads to an atom of the skeleton, not to a group
     organylBeyond    the organyl group of an ester
     carbonic         the centers of carbonic acids, and the formic acids with an acyloxy group (carbonic-centers.js) */
function groupContext(view) {
  const { atoms, adj, heavy } = view;
  // A ring heteroatom bonded to a carbonyl carbon is an atom of a parent hydride or of a ring
  // substituent, so it counts as a skeletal neighbour of that carbon, like a carbon: next to a
  // ring carbonyl it makes a lactone, lactam or cyclic imide a ketone of the heterocycle
  // (P-65.6.5.1, P-66.1.4.1: oxan-2-ona, pirrolidina-2,5-diona); outside the ring it carries the
  // group as any parent atom does (P-65.1.2.2: pyrrolidine-1-carboxylic acid; P-66.1.1.1.1.3:
  // piperidine-1-carboxamide; P-66.1.3: an N-acyl group is a pseudoketone,
  // 1-(piperidin-1-yl)ethan-1-one).
  const skeletalHetero = new Set(skeletalRingHeteroatoms(view)),
    { isRingBond, ringAtoms: cyclicAtoms } = perceiveRings(new Set(heavy), adj),
    hydrazine = hydrazineParentAtoms(view),
    inRing = atom => adj[atom].some(edge => isRingBond(atom, edge.i)),
    // P-63.1.3, P-63.1.5: piperidin-1-ol, piperidina-1-tiol.
    isRingNitrogen = atom => atoms[atom].el === 'N' && !atoms[atom].q && skeletalHetero.has(atom),
    // P-68.1.5, P-67.1: in a ring these atoms are of no acid, and bear -OH as a nitrogen atom does:
    // 2,4,8,10-tetraoxa-3,9-diboraspiro[5.5]undecano-3,9-diol.
    isRingHydroxyBearer = atom =>
      isRingNitrogen(atom) ||
      (['B', 'P', 'As', 'Sb'].includes(atoms[atom].el) && !atoms[atom].q && skeletalHetero.has(atom)),
    isSkeletal = (carbon, e) =>
      atoms[e.i].el === 'C' ||
      (e.o === 1 && !atoms[e.i].q && isBearer(atoms[e.i].el, 'C')) ||
      (skeletalHetero.has(e.i) && (isRingBond(carbon, e.i) || e.o === 1)) ||
      e.i === hydrazineAttachment(view, hydrazine, carbon);
  // The first atom of the organyl group on the oxygen atom of `edge`, that of an ester of the acid of
  // `center`; null for another atom, or for an acyl group (an anhydride).
  const organylBeyond = (edge, center) => {
    if (!CHALCOGENS.includes(atoms[edge.i].el) || atoms[edge.i].q || edge.o !== 1 || inRing(edge.i))
      return null;
    const beyond = adj[edge.i].filter(x => x.i !== center && atoms[x.i].el !== 'H'),
      root = beyond.length === 1 && beyond[0].o === 1 ? beyond[0].i : undefined;
    return root !== undefined &&
      isEsterRoot(root, atoms, atom => skeletalHetero.has(atom)) &&
      !hasHeteroMultipleBond(root, adj, atoms)
      ? root
      : null;
  };
  return {
    skeletalHetero,
    isRingBond,
    cyclicAtoms,
    carbonic: perceiveCarbonicAcids(view, cyclicAtoms),
    hydrazine,
    inRing,
    isRingNitrogen,
    isRingHydroxyBearer,
    isSkeletal,
    organylBeyond
  };
}
/* P-63.4: hydroperoxides and their analogues, -OOH, -SOH…: {center, oxygens, charge, kind}; the center of -OOH may be
   a ring nitrogen atom (pirrolidina-1-peroxol). */
function findPeroxols({ atoms, adj, heavy, carbons, hydrogenCount }, { isRingNitrogen }) {
  const peroxols = [],
    isChalcogen = atom => CHALCOGENS.includes(atoms[atom].el);
  for (const bearer of [...carbons, ...heavy.filter(isRingNitrogen)])
    for (const firstEdge of adj[bearer].filter(edge => isChalcogen(edge.i) && edge.o === 1)) {
      const first = firstEdge.i;
      if ((atoms[first].q || 0) !== 0) continue;
      const firstNeighbors = heavyEdges(first, adj, atoms);
      if (
        firstNeighbors.length !== 2 ||
        firstNeighbors.some(edge => (edge.i !== bearer && !isChalcogen(edge.i)) || edge.o !== 1) ||
        hydrogenCount(first) !== 0
      )
        continue;
      const terminalEdge = firstNeighbors.find(edge => edge.i !== bearer);
      if (!terminalEdge) continue;
      const terminal = terminalEdge.i,
        terminalNeighbors = heavyEdges(terminal, adj, atoms);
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
        if (
          kind === 'hydroperoxide' ||
          (atoms[bearer].el === 'C' && !adj[bearer].some(edge => edge.o > 1 && atoms[edge.i].el !== 'C'))
        )
          peroxols.push({ center: bearer, oxygens: [first, terminal], charge, kind });
      }
    }
  return peroxols;
}
/* The nitrogen atoms with a bond of an order in [from, to) to a carbon atom, those of a parent hydride aside. */
const multiplyBondedNitrogens = (carbon, { atoms, adj }, { isSkeletal }, from, to = Infinity) =>
  adj[carbon].filter(e => atoms[e.i].el === 'N' && e.o >= from && e.o < to && !isSkeletal(carbon, e));
/* Nitriles, and their cations (P-73.1.2.1: nitrilium, R–C≡N⁺H): charge +1. The oxides are of another class
   (P-66.5.4). */
function findNitriles(view, context) {
  return view.carbons.flatMap(c => {
    const ns = multiplyBondedNitrogens(c, view, context, 2.75)
      .map(e => e.i)
      .filter(nitrogen => oxideOfNitrogen(nitrogen, view.adj, view.atoms) === undefined);
    return ns.length ? [{ c, ns, charge: view.atoms[ns[0]].q || 0 }] : [];
  });
}
/* Imines, with a double bond from carbon to nitrogen. */
function findImines(view, context) {
  const { atoms, adj } = view,
    imines = [];
  for (const c of view.carbons)
    for (const edge of multiplyBondedNitrogens(c, view, context, 1.75, 2.75)) {
      if (isDiazoGroup(edge.i, c, adj, atoms) || isAciNitroGroup(edge.i, c, adj, atoms)) continue;
      // An imine nitrogen, or one that has gained a hydron (P-73.1.2: iminium, charge +1, with up to
      // two carbon groups) or lost one (P-72.2.2.2.3: iminide, −1, none).
      const nitrogenNeighbors = heavyEdges(edge.i, adj, atoms),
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
                HALOGENS.includes(atoms[x.i].el) ||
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
  return imines;
}
/* Thiols, selenols and tellurols, and the thiols that have lost their hydron: {sulfur, center, charge, kind}.
   A chalcogen atom with a nonstandard bonding number (-SH₅) is a parent hydride of its own (P-14.1.3). */
function findThiols({ atoms, adj, heavy }, { isRingHydroxyBearer }) {
  const thiols = [],
    isStandard = (atom, element) =>
      atoms[atom].el === element && !atoms[atom].q && lambdaOf(bondingSymbol(atom, adj, atoms)) === null;
  // P-72.2.2.2.2: a thiol group that has lost its hydron (thiolate).
  for (const sulfur of heavy.filter(i => atoms[i].el === 'S' && atoms[i].q === -1)) {
    const neighbors = heavyEdges(sulfur, adj, atoms);
    if (neighbors.length === 1 && atoms[neighbors[0].i].el === 'C' && neighbors[0].o === 1)
      thiols.push({ sulfur, center: neighbors[0].i, charge: -1, kind: 'thiol' });
  }
  for (const sulfur of heavy.filter(i => isStandard(i, 'S'))) {
    const neighbors = heavyEdges(sulfur, adj, atoms);
    if (
      neighbors.length === 1 &&
      neighbors[0].o === 1 &&
      (isBearer(atoms[neighbors[0].i].el, 'S') || isRingHydroxyBearer(neighbors[0].i))
    )
      thiols.push({ sulfur, center: neighbors[0].i, charge: 0, kind: 'thiol' });
  }
  // P-63.1.5: selenols and tellurols (-SeH, -TeH on carbon).
  for (const [element, kind] of [
    ['Se', 'selenol'],
    ['Te', 'tellurol']
  ])
    for (const chalcogen of heavy.filter(i => isStandard(i, element))) {
      const neighbors = heavyEdges(chalcogen, adj, atoms);
      if (
        neighbors.length === 1 &&
        neighbors[0].o === 1 &&
        (atoms[neighbors[0].i].el === 'C' || isRingHydroxyBearer(neighbors[0].i))
      )
        thiols.push({ sulfur: chalcogen, center: neighbors[0].i, charge: 0, kind });
    }
  return thiols;
}
/* Hydroxy groups, and those that have lost their hydron (P-72.2.2.2.2: olates), by the atoms that bear them. */
function findHydroxyGroups({ atoms, adj, heavy }, { isRingNitrogen, isRingHydroxyBearer }) {
  const hydroxyCarbons = [],
    olateCarbons = [];
  for (const i of heavy)
    if (
      atoms[i].el === 'O' &&
      heavyEdges(i, adj, atoms).length === 1 &&
      adj[i].some(e => (isBearer(atoms[e.i].el, 'O') || isRingHydroxyBearer(e.i)) && e.o === 1)
    ) {
      const bearer = adj[i].find(e => atoms[e.i].el !== 'H').i;
      if (!atoms[i].q) hydroxyCarbons.push(bearer);
      else if (atoms[i].q === -1 && (atoms[bearer].el === 'C' || isRingNitrogen(bearer)))
        olateCarbons.push(bearer);
    }
  return { hydroxyCarbons, olateCarbons };
}
/* The groups on the heteroatoms that bear them as a carbon atom does: {carbonyls, imines, hydroxyCarbons}. */
function findGroupsOnHeteroatoms(view, { skeletalHetero, isRingBond, cyclicAtoms }) {
  const { atoms, adj, heavy } = view,
    carbonyls = [],
    imines = [],
    hydroxyCarbons = [],
    isCarbonOrChalcogen = (atom, nitrogen) =>
      atoms[atom].el === 'C' || isNitrogenChalcogenGroup(atom, nitrogen, adj, atoms);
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
  return { carbonyls, imines, hydroxyCarbons };
}
/* Amine nitrogens, and those that have gained a hydron (P-73.1.2: aminium, charge +1, with up to four carbon
   groups). `ofAnotherGroup` tells the nitrogen atoms of amides, nitriles and the like. */
function findAmines({ atoms, adj, heavy }, { cyclicAtoms, isRingNitrogen }, ofAnotherGroup) {
  const amineGroups = [];
  for (const nitrogen of heavy)
    if (atoms[nitrogen].el === 'N' && [0, 1, -1].includes(atoms[nitrogen].q || 0)) {
      if (cyclicAtoms.has(nitrogen)) continue;
      // P-62.5: an amine oxide, R3N⁺–O⁻, is an amine with an "N-oxide" (its O⁻ terminal).
      const oxide = oxideOfNitrogen(nitrogen, adj, atoms),
        charge = oxide !== undefined ? 0 : atoms[nitrogen].q || 0,
        bonded = adj[nitrogen].filter(e => atoms[e.i].el !== 'H' && e.i !== oxide),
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
        ofAnotherGroup(nitrogen)
      )
        continue;
      amineGroups.push({
        nitrogen,
        roots: neighbors.map(e => e.i),
        others: others.map(e => e.i),
        charge,
        ...(oxide !== undefined ? { oxide } : {})
      });
    }
  return amineGroups;
}
/* P-73.2.2.3: diazonium groups, –N⁺≡N on a carbon atom: {center, nitrogens}. */
function findDiazoniums({ atoms, adj, heavy }) {
  const diazoniums = [];
  for (const nitrogen of heavy) {
    if (atoms[nitrogen].el !== 'N' || atoms[nitrogen].q !== 1) continue;
    const neighbors = heavyEdges(nitrogen, adj, atoms),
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
  return diazoniums;
}
