import { CHALCOGENS, HALOGENS } from '../elements.js';
import { phosphorusParentKind } from './phosphorus-acids.js';
import { MONONUCLEAR_PARENT_STEMS, mononuclearParentStem } from './lexicon.js';
import {
  STANDARD_BONDING_NUMBERS,
  baseElement,
  bondingSymbol,
  lambdaOf,
  lambdaPrefixKey
} from './bonding-numbers.js';
import {
  chainAtomSymbol,
  heteroChainKey,
  heteroChainNamed,
  heteroChainAlong,
  heteroChainPaths,
  nitrogenChain,
  isHydraziniumCenter
} from './hetero-chains.js';
import { componentBondLocant, ringSystemBondLocant } from './lexicon.js';
import { compareNumberingKeys, constitutionKey } from './locants.js';
import { comparePrefixNameLists } from './name-tree.js';
import {
  isDiazoGroup,
  chargeSeparatedPrefixAtoms,
  collectSubstituentAtoms,
  hydrazineAttachment,
  isNitrogenChalcogenGroup,
  hydrazineParentAtoms,
  isCarboxyCarbon,
  isIsocyanateNitrogen,
  isCyanoCarbon,
  skeletalRingHeteroatoms
} from './perception.js';
import { takesRingDoubleBond } from './ring-matching.js';
import {
  ASSEMBLY_MAX_UNITS,
  assemblyLocant,
  assemblyNumberings,
  assemblySequences,
  assemblyComponent,
  blockedPositions,
  componentIndicatedPositions,
  fewestIndicated
} from './ring-assemblies.js';
import { isBenzeneRing, perceiveRings } from './ring-perception.js';
import {
  HANTZSCH_ELEMENTS,
  classifyHeteromonocycle,
  heteromonocycleHydrideName,
  heteromonocycleNumberingKey
} from './heteromonocycles.js';
import { oxygenKind, suffixForm } from './suffixes.js';
import { isMarkedHeteromonocycle, perceiveFusedSystem, isEndingBond } from './fused-rings.js';
import {
  isMacrocycle,
  perceiveNamedRingSystem,
  replacementChainSystem,
  replacementKey
} from './ring-system-hydrides.js';
import { chainSymbol, replacementChainKey, replacementChainPaths } from './replacement-chains.js';
import { phaneBondLocant } from './phanes.js';
import { cyclophaneOf, linearPhaneParents } from './phane-parents.js';
/* P-44: selection of the parent hydride for substitutive names. */
/* P-44.2.1 (a)–(c), (f), (g): the heteroatom criteria for the seniority of rings, as a key to
   maximize: a heterocycle; one with nitrogen; one with the earliest heteroatom of
   F > Cl > Br > I > O > S > Se > Te > P…; then (after the number of rings and of skeletal atoms,
   compared by the caller) more heteroatoms, and more of each in the order
   F > Cl > Br > I > O > S > Se > Te > N > P… */
const HETEROATOM_SENIORITY_C = [
  'F',
  'Cl',
  'Br',
  'I',
  'O',
  'S',
  'Se',
  'Te',
  'P',
  'As',
  'Sb',
  'Bi',
  'Si',
  'Ge',
  'Sn',
  'Pb',
  'B'
];
const HETEROATOM_SENIORITY_G = [
  'F',
  'Cl',
  'Br',
  'I',
  'O',
  'S',
  'Se',
  'Te',
  'N',
  'P',
  'As',
  'Sb',
  'Bi',
  'Si',
  'Ge',
  'Sn',
  'Pb',
  'B'
];
export function ringHeteroatomKey(ringAtoms, atoms) {
  const elements = ringAtoms.map(i => baseElement(atoms[i].el)).filter(el => el !== 'C'),
    earliest = HETEROATOM_SENIORITY_C.findIndex(el => elements.includes(el));
  return {
    first: [
      elements.length ? 1 : 0,
      elements.includes('N') ? 1 : 0,
      // Criterion (c) applies in the absence of nitrogen: quinoline precedes morpholine.
      earliest < 0 || elements.includes('N') ? 0 : HETEROATOM_SENIORITY_C.length - earliest
    ],
    last: [elements.length, ...HETEROATOM_SENIORITY_G.map(el => elements.filter(e => e === el).length)]
  };
}
function carbonSkeleton(view, carbons) {
  const { edges } = view,
    cset = new Set(carbons),
    cadj = new Map(carbons.map(i => [i, []])),
    cedges = [];
  for (const e of edges)
    if (cset.has(e.a) && cset.has(e.c)) {
      cadj.get(e.a).push({ i: e.c, o: e.o });
      cadj.get(e.c).push({ i: e.a, o: e.o });
      cedges.push(e);
    }
  return { cs: carbons, cset, cadj, cedges };
}
/* Chooses the carbon skeleton of the parent and decides between a ring and a chain parent.
   For a ring parent the ring path is returned; for a chain parent, the carbon tree in which the
   chain is then chosen by selectParentChain. Returns null when the structure needs a parent
   hydride not provided here (fused or bridged rings, ring assemblies, several rings without a
   principal group). */
/* A heteromonocycle of the parent (P-22.2): saturated or mancude, the atoms with indicated
   hydrogen, and its name in its own numbering (to tell identical rings of an assembly); or null. */
function classifyRing(ring, cadj, atoms) {
  const orders = ring.map(
      (atom, k) => cadj.get(atom).find(edge => edge.i === ring[(k + 1) % ring.length])?.o ?? 0
    ),
    kind = classifyHeteromonocycle(
      ring.map(atom => atoms[atom].el),
      orders
    );
  if (!kind) return null;
  // A partially hydrogenated ring (P-31.2): its C and N atoms without ring double bond; the
  // indicated hydrogen and hydro prefixes depend on the numbering (numbering.js).
  if (kind.partial)
    return { mancude: true, partial: ring.filter((_, k) => kind.partial[k]), indicatedAtoms: [], name: null };
  const indicatedAtoms = ring.filter((_, k) => kind.indicated[k]);
  const numbering = ringNumberings(ring)
    .map(path => ({
      path,
      key: heteromonocycleNumberingKey(
        path.map(atom => atoms[atom].el),
        path.map(atom => indicatedAtoms.includes(atom))
      )
    }))
    .reduce((low, item) => (compareNumberingKeys(item.key, low.key) < 0 ? item : low)).path;
  const name = heteromonocycleHydrideName(
    numbering.map(atom => atoms[atom].el),
    numbering.map(atom => indicatedAtoms.includes(atom)),
    kind.mancude
  );
  return name && { mancude: kind.mancude, indicatedAtoms, name: name.base + name.vowel };
}
const containsAll = (path, wanted) => wanted === null || wanted.every(atom => path.includes(atom));
/* The parent of an ion of an acyclic heteroatom or of an acid of phosphorus, the atom of the group itself; undefined
   for the other groups. */
function parentOfOwnAtom(view, groups, { kind, centers }, { tieIndex, containing }) {
  const { atoms } = view;
  // P-73.1.1.1, P-72.3: an acyclic heteroatom ion is a mononuclear parent (trimetilsulfânio, boranueto).
  if (kind === 'ium' && centers.length === 1 && isHydraziniumCenter(centers[0], view, groups))
    return heteroChainParent(view, groups, containing) ?? null;
  if (
    ['ium', 'ylium', 'ide', 'uide'].includes(kind) &&
    centers.length === 1 &&
    atoms[centers[0]].el !== 'C' &&
    !groups.cyclicAtoms.has(centers[0])
  )
    return mononuclearParent(view, centers[0], containing);
  // P-67.1.1: the phosphorus of its acids and esters is the parent of a functional parent name. With
  // several, each is a candidate (the identical units of a multiplicative name, P-15.3).
  if (phosphorusParentKind(kind)) {
    const parent = mononuclearParent(view, centers[Math.min(tieIndex, centers.length - 1)], containing);
    return parent && { ...parent, ties: centers.length };
  }
  return undefined;
}
/* P-44.1.2: without a principal characteristic group, a hydrazine or diazene is the parent,
   nitrogen being the senior atom, unless a ring has nitrogen (P-44.1.2.2: a ring is senior to a
   chain with the same senior atom, 3-hidrazinilpiridina); and so the other heteroatoms and their chains. Undefined
   when the parent is of carbon or a ring. */
function seniorHeteroatomParent(view, groups, { tieIndex, containing }) {
  const { atoms } = view;
  const chain = heteroChainParent(view, groups, containing, null, tieIndex);
  if (chain !== undefined) return chain;
  const chains = seniorHeteroChains(view, groups);
  if (chains !== undefined) {
    const chosen = chains && chains[Math.min(tieIndex, chains.length - 1)];
    if (!chosen || !containsAll(chosen.path, containing)) return null;
    return { ...heteroChainSkeleton(view, chosen.name, chosen.path), ties: chains.length };
  }
  // P-29.1: the free valences on carbon atoms leave these atoms to prefixes.
  const mononuclear = containing?.every(atom => atoms[atom].el === 'C')
    ? undefined
    : seniorMononuclearAtoms(view, groups);
  if (mononuclear !== undefined) {
    if (!mononuclear) return null;
    const parent = mononuclearParent(
      view,
      mononuclear[Math.min(tieIndex, mononuclear.length - 1)],
      containing
    );
    return parent && { ...parent, ties: mononuclear.length };
  }
  return undefined;
}
/* The nitrogen atoms of the suffixes of sulfonamides and their analogues, and of amidines, imidic acids, urea and
   guanidine (P-66.4.1.4, P-66.1.6.1.1.2), with their organyl groups: [[center, nitrogen, roots]]. */
const suffixNitrogensOf = (groups, kind) => [
  ...groups.oxoacidGroups
    .filter(group => group.kind === kind)
    .flatMap(group => group.nitrogens.map((nitrogen, k) => [group.center, nitrogen, group.nSubRoots[k]])),
  ...groups.nitrogenAnalogues
    .filter(group => group.kind === (suffixForm(kind)?.class ?? kind))
    .flatMap(group =>
      group.nitrogens.map((nitrogen, k) => [group.center, nitrogen, group.nSubRoots[k].map(root => root.i)])
    )
];
/* Carbon atoms that belong to the suffix or to its N-prefixes, or are cited as cyano: never part
   of the parent. */
function carbonsOutsideParent(view, groups, principal) {
  const { atoms, adj } = view,
    { kind, centers, attachedGroups, amides } = principal;
  const auxiliaryCarbons = new Set([
    ...(kind === 'nitrile' ? [] : groups.nitriles.map(group => group.c)),
    ...attachedGroups.map(group => group.carbon),
    // P-72.2.2.2.1: beside the anion of an acid, its neutral acid groups are carboxy prefixes; so
    // they are beside a cation or an amine oxide (P-62.5), senior to them, and in an acid or
    // amide that forms a prefix (3-carboxipropanoil, 3-carboxipropanamido).
    ...(principal.charge || principal.oxides || principal.formsPrefix
      ? groups.carbonyls
          .filter(
            group => (group.isAcid || group.isPeroxyAcid) && !group.charge && !centers.includes(group.c)
          )
          .map(group => group.c)
      : [])
  ]);
  // An N-substituent that holds another principal group (N-acetylacetamide) is itself a candidate parent.
  const addSide = (root, nitrogen) => {
    const side = collectSubstituentAtoms(root, new Set([nitrogen]), adj, atoms);
    if (!side.some(i => centers.includes(i))) for (const i of side) auxiliaryCarbons.add(i);
  };
  // The N-substituents of the hydrazide groups (P-66.3.3) and of the amides.
  if (oxygenKind(kind) === 'hydrazide')
    for (const group of groups.hydrazides.filter(item => centers.includes(item.carbonyl))) {
      for (const root of group.proximalNSubRoots) addSide(root, group.nitrogen);
      for (const root of group.terminalNSubRoots) addSide(root, group.terminalNitrogen);
    }
  if (oxygenKind(kind) === 'amide')
    for (const amide of amides.filter(item => centers.includes(item.c))) {
      const nitrogen = amide.nSingle[0];
      for (const edge of adj[nitrogen])
        if (edge.i !== amide.c && atoms[edge.i].el === 'C') addSide(edge.i, nitrogen);
    }
  for (const [, nitrogen, roots] of suffixNitrogensOf(groups, kind))
    for (const root of roots) addSide(root, nitrogen);
  return auxiliaryCarbons;
}
/* P-45.2.1: the prefixes on the nitrogen atoms of the suffix groups at an atom count too: atom → their number. */
function nitrogenPrefixCounter({ atoms, adj }, groups, { kind, centers, amides, amineGroups = [] }) {
  const suffixNitrogens = suffixNitrogensOf(groups, kind);
  return atom =>
    amineGroups
      .filter(group => group.roots.includes(atom))
      .reduce((sum, group) => sum + group.roots.length - 1 + group.others.length, 0) +
    (oxygenKind(kind) === 'amide' && centers.includes(atom)
      ? amides
          .filter(amide => amide.c === atom)
          .reduce(
            (sum, amide) =>
              sum + adj[amide.nSingle[0]].filter(edge => edge.i !== atom && atoms[edge.i].el === 'C').length,
            0
          )
      : 0) +
    (oxygenKind(kind) === 'hydrazide'
      ? groups.hydrazides
          .filter(group => group.carbonyl === atom)
          .reduce((sum, group) => sum + group.proximalNSubRoots.length + group.terminalNSubRoots.length, 0)
      : 0) +
    suffixNitrogens.filter(([center]) => center === atom).reduce((sum, [, , roots]) => sum + roots.length, 0);
}
/* P-51.4.1.3, P-26.5: the nitrogen atom of an amine in the chain of a phane is an "aza" prefix; an amino
   group counts when its nitrogen is outside the parent. */
const phaneAmines = (amineGroups, members) => amineGroups.filter(group => !members.includes(group.nitrogen));
/* The centers of the principal groups that a phane of these atoms bears: on it, or on an atom beside it when the class
   has a suffix for that (carboxamida); a ketone beside it is an acyl prefix. */
function phaneCenters({ adj }, { kind, centers, amineGroups = [] }, members) {
  if (kind === 'amine')
    return phaneAmines(amineGroups, members).flatMap(group =>
      group.roots.filter(root => members.includes(root))
    );
  const attachable = Boolean(suffixForm(kind)?.attachedForm);
  return centers.filter(
    center => members.includes(center) || (attachable && adj[center].some(edge => members.includes(edge.i)))
  );
}
/* The skeleton of the chosen candidate: the parent of a ring or ring system, or the tree its chain is chosen in
   (`pathCs`, selectParentChain). `whole`: the skeleton of the structure; `ties`: the number of candidates as senior.
   It narrows principal.centers to the groups of that parent; null when it is not provided. */
function skeletonOfCandidate(view, principal, pick, { allCs, whole, ties, attachable }) {
  const { atoms, adj } = view;
  // The parent is in one connected part of the skeleton; the others are substituents.
  const component = connectedPart(pick.atoms, whole.cadj);
  const { cs, cset, cadj, cedges } = carbonSkeleton(
    view,
    whole.cs.filter(i => component.has(i))
  );
  const { ringAtoms } = perceiveRings(cset, adj);
  const principalCycle = pick.rings?.[0] ?? null;
  const centers = principal.centers.filter(center =>
    pick.rings || pick.fused || pick.system || pick.assembly
      ? pick.atoms.includes(center) || (attachable && adj[center].some(e => pick.atoms.includes(e.i)))
      : pick.tree.has(center)
  );
  const ringCore = pick.tree ? [] : pick.atoms.slice();
  let aromatic = principalCycle
    ? isBenzeneRing(principalCycle, adj, atoms)
    : Boolean(pick.assembly) && pick.assembly.units[0].type === 'benzene';
  let parentPath = null,
    isCycle = false,
    sideRingCore = null,
    pathCs = null;
  let hetero = null;
  if (pick.assembly) {
    // P-28: the components in the order of the sequence, each in one of its own numberings; the
    // numbering is then chosen among those the assembly admits (parentNumberings).
    isCycle = true;
    parentPath = pick.assembly.units.flatMap(unit => unit.numberings[0]);
  } else if (principalCycle) {
    isCycle = true;
    parentPath = principalCycle.slice();
  } else if (pick.fused) {
    // P-25: a fused system, numbered by its template (fused-rings.js); the numbering is chosen
    // among the template's isomorphisms (parentNumberings).
    isCycle = true;
    parentPath = pick.fused.numberings[0].slice();
  } else if (pick.system) {
    // P-23, P-24: a von Baeyer or spiro system, numbered by its descriptor and heteroatoms; the
    // numbering is chosen among those its rules admit (parentNumberings).
    isCycle = true;
    parentPath = pick.system.numberings[0].slice();
  } else {
    if (ringAtoms.size) {
      sideRingCore = [...ringAtoms];
      aromatic = false;
    }
    isCycle = false;
    // The parent chain is chosen in the ring-free carbon tree of the candidate; carbons reached only
    // through a ring belong to the ring substituent.
    pathCs = [...pick.tree];
    // The chain is chosen in a tree: carbons forming a ring here cannot be part of a chain.
    const pathSet = new Set(pathCs),
      pathEdges = cedges.filter(e => pathSet.has(e.a) && pathSet.has(e.c));
    if (pathEdges.length !== pathCs.length - 1) return null;
  }
  // The rings outside a ring parent are substituents too: their atoms, a ring heteroatom with the
  // free valence included (piperidin-1-il on benzene), are named as ring groups.
  if (isCycle) {
    const own = new Set(parentPath),
      side = [...ringAtoms].filter(atom => !own.has(atom));
    sideRingCore = side.length ? side : null;
  }
  // P-22.2: a ring parent with heteroatoms is a heteromonocycle, saturated or mancude; for a
  // mancude ring, the atoms that carry indicated hydrogen.
  if (principalCycle && principalCycle.some(atom => atoms[atom].el !== 'C')) {
    const kind = classifyRing(principalCycle, cadj, atoms);
    if (!kind) return null;
    hetero = {
      mancude: kind.mancude,
      elementOf: new Map(principalCycle.map(atom => [atom, atoms[atom].el])),
      indicated: new Set(kind.indicatedAtoms),
      partial: kind.partial ? new Set(kind.partial) : null
    };
  }
  principal.centers = centers;
  return {
    ties,
    skeleton: { allCs, cs, cset, cadj, cedges },
    hetero,
    ringAtoms,
    ringCore,
    isCycle,
    aromatic,
    assembly: pick.assembly ?? null,
    fused: pick.fused ?? null,
    system: pick.system ?? null,
    sideRingCore,
    parentPath,
    pathCs
  };
}
/* The parent hydride (P-44) and the description of the skeleton it is chosen from. The candidates
   are the rings and ring assemblies of the carbon skeleton (with its ring heteroatoms) and the
   chains of its ring-free trees, compared by parentCandidateKey. Candidates that tie on every
   criterion are told apart by the numbering of each (P-45.2.2, P-45.2.3; selectNumberedParent in
   substitutive.js): tieIndex chooses one of them, and parent.ties gives their number. With
   `containing`, a list, only the candidates that contain those atoms (a substituent group's parent
   hydride bears its free valences, P-29.1). Returns
   null when the senior candidate is a hydride not provided here (fused, bridged or spiro systems,
   ring assemblies of more than two rings). */
export function selectParentSkeleton(
  view,
  groups,
  principal,
  { tieIndex = 0, containing = null, beforePrefixes = false } = {}
) {
  const { adj } = view,
    allCs = [...view.carbons, ...skeletalRingHeteroatoms(view)],
    { kind, centers, amineGroups = [] } = principal,
    replacementChains = replacementChainParents(view, groups, principal, containing);
  // P-73.4 (1): a cationic heteroatom in such a chain is no parent of its own.
  if (kind === 'ium' && replacementChains.length)
    return replacementChainParent(view, principal, replacementChains, tieIndex);
  const own = parentOfOwnAtom(view, groups, principal, { tieIndex, containing });
  if (own !== undefined) return own;
  if (!kind && replacementChains.length && replacementChainIsSenior(view, replacementChains, []))
    return replacementChainParent(view, principal, replacementChains, tieIndex);
  const heteroatomParent = kind ? undefined : seniorHeteroatomParent(view, groups, { tieIndex, containing });
  if (heteroatomParent !== undefined) return heteroatomParent;
  // P-44.1.1, P-44.1.2: a hydrazine that bears every principal group, by the attached suffixes
  // (P-65.2.1.2, P-68.3.1.2.4: ácido hidrazinacarboxílico, hidrazinacarboxamida), is the parent:
  // it has the most principal groups, and nitrogen is senior to carbon.
  const hydrazine = hydrazineParentAtoms(view);
  if (
    kind &&
    hydrazine &&
    centers.length &&
    centers.every(center => hydrazineAttachment(view, hydrazine, center) !== null)
  )
    return hydrazine.length > 2
      ? nitrogenChainBearer(view, containing, hydrazine, centers)
      : (heteroChainParent(view, groups, containing, hydrazine) ?? null);
  const outside = carbonsOutsideParent(view, groups, principal),
    whole = carbonSkeleton(
      view,
      allCs.filter(i => !outside.has(i))
    ),
    attachable = Boolean(suffixForm(kind)?.attachedForm);
  const phaneHeldBy = members => {
    const inside = new Set(members);
    if (kind === 'amine')
      return phaneAmines(amineGroups, members).filter(group => group.roots.some(root => inside.has(root)))
        .length;
    if (!kind) return 0;
    return centers.filter(
      center => inside.has(center) || (attachable && adj[center].some(edge => inside.has(edge.i)))
    ).length;
  };
  const candidates = parentCandidates(
    view,
    whole,
    centers,
    attachable,
    nitrogenPrefixCounter(view, groups, principal),
    {
      admits: atom => !outside.has(atom),
      heldBy: phaneHeldBy
    }
  ).filter(
    // The chain itself is chosen in its tree later (selectParentChain).
    candidate => containsAll(candidate.tree ? [...candidate.tree] : candidate.atoms, containing)
  );
  const heteroParents =
    kind && !principal.charge ? heteroatomSuffixParents(view, groups, principal, containing) : [];
  if (
    kind &&
    replacementChains.length &&
    replacementChainIsSenior(view, replacementChains, [
      ...candidates.map(({ key, tree, atoms: members }) => ({ held: key[0], ring: !tree, members })),
      ...heteroParents.map(({ path, centers: own }) => ({ held: own.length, ring: false, members: path }))
    ])
  )
    return replacementChainParent(view, principal, replacementChains, tieIndex);
  if (heteroParents.length && heteroParentIsSenior(view, heteroParents[0], candidates)) {
    const chosen = heteroParents[Math.min(tieIndex, heteroParents.length - 1)];
    if (!chosen.path.every(atom => standardSuffixBearer(view, groups, atom, chosen.path))) return null;
    principal.centers = chosen.centers;
    return {
      ...(chosen.name
        ? heteroChainSkeleton(view, chosen.name, chosen.path)
        : mononuclearParent(view, chosen.path[0], null)),
      ties: heteroParents.length
    };
  }
  if (!candidates.length) return null;
  // The prefixes are the last criterion of a ring or a chain, not of a linear phane.
  const criteria = ({ key, phane }) => (beforePrefixes && !phane ? key.slice(0, -1) : key),
    ties = candidates.filter(candidate => !compareKeys(criteria(candidate), criteria(candidates[0]))),
    pick = ties[tieIndex];
  if (!pick || pick.unsupported || pick.system === null) return null;
  if (!pick.phane)
    return skeletonOfCandidate(view, principal, pick, { allCs, whole, ties: ties.length, attachable });
  principal.centers = phaneCenters(view, principal, pick.atoms);
  return {
    ...heteroChainSkeleton(view, null, pick.atoms),
    ties: ties.length,
    isCycle: true,
    ringCore: pick.atoms.slice(),
    phane: pick.phane,
    parentPath: pick.phane.numberings[0].slice()
  };
}
/* ---------------------------------------------------------------- candidates (P-44, P-45.2.1) */

/* The multiple bonds and double bonds of a monocycle; benzene counts three of each. */
function ringUnsaturation(cycle, cadj, adj, atoms) {
  if (isBenzeneRing(cycle, adj, atoms)) return [3, 3];
  let multiple = 0,
    doubles = 0;
  cycle.forEach((atom, k) => {
    const order = cadj.get(atom).find(edge => edge.i === cycle[(k + 1) % cycle.length])?.o ?? 1;
    if (order > 1) multiple++;
    if (order > 1 && order < 2.75) doubles++;
  });
  return [multiple, doubles];
}
/* ---------------------------------------------------------------- ring assemblies (P-28) */

/* A ring or ring system as a component of a ring assembly (ring-assemblies.js): its atoms, its
   own numberings and locants, its bonds by position, and `key`, the name of the parent hydride
   it is (identical components have the same key). A mancude component (benzene, a mancude
   heteromonocycle, a fused system) is told from a saturated one with the same skeleton; its
   indicated hydrogen depends on the junctions (assemblyIndicatedAtoms). `nameable` is false for
   a component whose assemblies are not provided here: an unsaturated carbocycle other than
   benzene, a von Baeyer or spiro system with multiple bonds or skeletal replacement (P-28.4), a
   mancude component with localized double bonds (P-25.7.1.2, `localized`), nor a part of a phane. */
/* P-31.2.3.3.5: the mancude parent of a component of a hydrogenated assembly. */
const BENZENE_PARENT = Object.freeze({
  key: 'benzene',
  description: { type: 'benzene', size: 6 },
  unit: { type: 'benzene', mancude: true }
});
function ringBondPositions(size) {
  return Array.from({ length: size }, (_, k) => [k, (k + 1) % size]);
}
function monocycleUnit(cycle, cadj, adj, atoms, multiple, doubles) {
  const size = cycle.length,
    elements = cycle.map(atom => atoms[atom].el),
    unit = {
      atoms: new Set(cycle),
      size,
      rings: 1,
      multiple,
      doubles,
      numberings: ringNumberings(cycle),
      locantOf: k => k + 1,
      bonds: ringBondPositions(size)
    };
  // P-28.4: a heteromonocycle of more than ten members is named by skeletal replacement; in an
  // assembly it is the cycloalkane, its heteroatoms cited by "a" prefixes in front of the
  // assembly name, and need not be the same in each component (3′-oxa-2-tia-1,1′-bi(…)).
  const replaced = size > 10 && elements.every(el => el === 'C' || HANTZSCH_ELEMENTS.includes(el));
  if (elements.every(el => el === 'C') || replaced) {
    if (isBenzeneRing(cycle, adj, atoms))
      return {
        ...unit,
        type: 'benzene',
        key: 'benzene',
        skeletonKey: 'ring:' + size,
        mancude: true,
        nameable: true,
        description: { type: 'benzene', size },
        hydrogenationParent: BENZENE_PARENT
      };
    return {
      ...unit,
      type: 'monocycle',
      key: 'ring:' + size + (multiple ? ':' + multiple + ':' + doubles : ''),
      skeletonKey: 'ring:' + size,
      mancude: false,
      nameable: multiple === 0,
      replacement: true,
      description: { type: 'monocycle', size },
      // P-31.2.3.3.5.1 (a): a six-membered carbocycle in an assembly with a benzene ring.
      hydrogenationParent: size === 6 && !replaced ? BENZENE_PARENT : null
    };
  }
  // P-22.2: a heteromonocycle keeps the numbering of its heteroatoms; its indicated hydrogen comes
  // after the junctions (P-28.2.3).
  const keyed = unit.numberings.map(path => ({
      path,
      key: heteromonocycleNumberingKey(
        path.map(atom => atoms[atom].el),
        path.map(() => false)
      )
    })),
    best = keyed.reduce((low, item) => (compareNumberingKeys(item.key, low.key) < 0 ? item : low)).key,
    numberings = keyed.filter(item => !compareNumberingKeys(item.key, best)).map(item => item.path),
    ordered = numberings[0].map(atom => atoms[atom].el),
    mancude = multiple > 0,
    name =
      multiple === doubles &&
      heteromonocycleHydrideName(
        ordered,
        ordered.map(() => false),
        mancude
      ),
    // P-31.2.3.3.5.1 (b): the mancude heteromonocycle, as a component of a hydrogenated assembly.
    mancudeName = heteromonocycleHydrideName(
      ordered,
      ordered.map(() => false),
      true
    );
  return {
    ...unit,
    numberings,
    type: 'heteromonocycle',
    key: name ? 'hetero:' + name.base + name.vowel : 'hetero:' + ordered.join('') + ':' + multiple,
    skeletonKey: 'hetero:' + ordered.join(''),
    mancude,
    nameable: Boolean(name),
    description: { type: 'heteromonocycle', size, elements: ordered, mancude },
    hydrogenationParent: mancudeName && {
      key: 'hetero:' + mancudeName.base + mancudeName.vowel,
      description: { type: 'heteromonocycle', size, elements: ordered, mancude: true },
      unit: { type: 'heteromonocycle', mancude: true }
    }
  };
}
function fusedUnit(members, rings, fused, atoms) {
  const { template } = fused,
    localized = members.some(atom => atoms[atom].localized);
  return {
    atoms: new Set(members),
    size: members.length,
    rings,
    multiple: fused.multiple,
    doubles: fused.doubles,
    numberings: fused.numberings,
    locantOf: k => template.locants[k],
    bonds: template.bonds,
    type: 'fused',
    key: 'fused:' + template.name,
    skeletonKey: 'fused:' + template.name,
    mancude: true,
    localized,
    nameable: !localized,
    description: { type: 'fused', name: template.name },
    hydrogenationParent: localized
      ? null
      : {
          key: 'fused:' + template.name,
          description: { type: 'fused', name: template.name },
          unit: {}
        }
  };
}
/* P-28.4: a von Baeyer or spiro system is a component by its hydrocarbon skeleton (numbered
   without its heteroatoms), its heteroatoms cited by "a" prefixes in front of the assembly name. */
function namedSystemUnit(members, rings, named, skeleton) {
  return {
    atoms: new Set(members),
    size: members.length,
    rings,
    multiple: named.multiple,
    doubles: named.doubles,
    numberings: skeleton.numberings,
    locantOf: k => k + 1,
    bonds: skeleton.bonds,
    type: 'system',
    key: 'system:' + skeleton.stem + (named.multiple ? ':' + named.multiple : ''),
    skeletonKey: 'system:' + skeleton.stem,
    mancude: false,
    nameable: named.multiple === 0,
    replacement: true,
    description: { type: 'system', stem: skeleton.stem, replacement: '' }
  };
}
/* P-28.2.3: the atoms of a mancude component that carry indicated hydrogen in an assembly, its
   junction atoms being `junctionAtoms` (an atom may be repeated); [] for a saturated component;
   null when its saturated atoms are not the fewest it can have (hydro prefixes, not provided). */
function assemblyIndicatedAtoms(unit, junctionAtoms, cadj, atoms) {
  if (!unit.mancude) return [];
  const inside = atom => cadj.get(atom).filter(edge => unit.atoms.has(edge.i)),
    hasDouble = atom => inside(atom).some(edge => edge.o === 2),
    list = [...unit.atoms],
    able = list.filter(atom => hasDouble(atom) || takesRingDoubleBond(atoms[atom].el, inside(atom).length)),
    counts = new Map();
  for (const atom of junctionAtoms) counts.set(atom, (counts.get(atom) ?? 0) + 1);
  if (list.some(atom => inside(atom).some(edge => edge.o !== 1 && edge.o !== 2))) return null;
  return componentIndicatedPositions(
    {
      able,
      neighbors: atom => inside(atom).map(edge => edge.i),
      element: atom => atoms[atom].el,
      ringBonds: atom => inside(atom).length
    },
    able.filter(atom => !hasDouble(atom)),
    counts
  );
}
/* A ring of carbon atoms other than benzene, or a von Baeyer or spiro system, with or without multiple
   bonds, whose name takes their endings. */
const takesUnsaturation = unit => unit.type === 'system' || unit.type === 'monocycle';
/* P-28.1, P-28.6: the ring assemblies of the skeleton, each an unbranched sequence of two to six
   components of the same skeleton joined by single bonds (ring-assemblies.js), as
   {atoms, units, junctions: [[{unit, atom}, {unit, atom}]], indicatedAtoms, saturated,
   replacedAtoms, rings, multiple, doubles, supported}. Identical components form the assembly
   itself, their indicated hydrogen following from the junctions (P-28.2.3); components
   hydrogenated otherwise form a hydrogenated assembly (hydrogenatedAssembly). An assembly is not
   supported when its components are not named here, or when more than six of them are joined
   (P-28.5: phane nomenclature). */
function assemblyCandidates(units, skeleton, atoms) {
  const { cadj, cedges } = skeleton,
    unitOf = new Map();
  units.forEach((unit, u) => unit.atoms.forEach(atom => unitOf.set(atom, u)));
  const junctionBonds = cedges
    .filter(
      edge =>
        edge.o === 1 && unitOf.has(edge.a) && unitOf.has(edge.c) && unitOf.get(edge.a) !== unitOf.get(edge.c)
    )
    .map(edge => [edge.a, edge.c]);
  // P-28.2.1: two saturated monocycles joined by a double bond, 1,1′-bi(ciclopentilideno).
  const doubleJunctions = cedges
    .filter(
      edge =>
        edge.o === 2 && unitOf.has(edge.a) && unitOf.has(edge.c) && unitOf.get(edge.a) !== unitOf.get(edge.c)
    )
    .map(edge => [edge.a, edge.c]);
  const result = [],
    seen = new Set(),
    // P-28.4: the heteroatoms named by "a" prefixes.
    replacedIn = (members, atomsOf) =>
      new Map(
        members[0].replacement
          ? atomsOf.filter(atom => atoms[atom].el !== 'C').map(atom => [atom, atoms[atom].el])
          : []
      ),
    describe = sequence => {
      const members = sequence.units.map(u => units[u]);
      return {
        members,
        junctions: sequence.junctions.map(([a, b]) => [
          { unit: sequence.units.indexOf(unitOf.get(a)), atom: a },
          { unit: sequence.units.indexOf(unitOf.get(b)), atom: b }
        ]),
        junctionAtoms: sequence.junctions.flat(),
        atomsOf: members.flatMap(unit => [...unit.atoms]),
        totals: {
          rings: members.reduce((sum, unit) => sum + unit.rings, 0),
          multiple: members.reduce((sum, unit) => sum + unit.multiple, 0),
          doubles: members.reduce((sum, unit) => sum + unit.doubles, 0)
        }
      };
    };
  for (const sequence of assemblySequences(units, junctionBonds)) {
    const { members, junctions, junctionAtoms, atomsOf, totals } = describe(sequence),
      indicated = members.map(unit =>
        unit.nameable
          ? assemblyIndicatedAtoms(
              unit,
              junctionAtoms.filter(atom => unit.atoms.has(atom)),
              cadj,
              atoms
            )
          : null
      ),
      valid = indicated.every(Boolean);
    // Components hydrogenated otherwise than the junctions require form a hydrogenated assembly.
    if (!valid && (members.every(unit => unit.hydrogenationParent) || members.every(takesUnsaturation)))
      continue;
    const indicatedAtoms = new Set(valid ? indicated.flat() : []),
      replacedAtoms = replacedIn(members, atomsOf),
      numbered =
        valid &&
        assemblyNumberings({
          units: members,
          junctions,
          locantOf: members[0].locantOf,
          indicatedAtoms,
          replacedAtoms
        });
    seen.add(sequence.units.join());
    result.push({
      atoms: atomsOf,
      units: members,
      junctions,
      indicatedAtoms,
      saturated: null,
      replacedAtoms,
      ...totals,
      supported: Boolean(numbered) && sequence.longest <= ASSEMBLY_MAX_UNITS
    });
  }
  for (const sequence of assemblySequences(units, doubleJunctions)) {
    const { members, junctions, atomsOf, totals } = describe(sequence);
    // P-31.1.7.2: three or more are an assembly with endings (below).
    if (members.length > 2 || sequence.longest > 2) continue;
    const saturatedRing = unit =>
      unit.multiple === 0 &&
      (takesUnsaturation(unit) || (unit.description?.type === 'heteromonocycle' && unit.nameable));
    if (!members.every(saturatedRing)) {
      // 2′H,3H-2,3′-bifuranilideno, [2,2′-bi-indolilideno]-3,3′(1H,1′H)-diona.
      const hydrogenated = members.every(unit =>
        ['heteromonocycle', 'fused'].includes(unit.description?.type)
      )
        ? hydrogenatedAssembly(members, junctions, cadj, atoms, 2)
        : null;
      if (hydrogenated)
        result.push({
          atoms: atomsOf,
          units: hydrogenated.units,
          junctions,
          ylidene: true,
          indicatedAtoms: new Set(),
          saturated: hydrogenated.saturated,
          replacedAtoms: new Map(),
          ...totals,
          supported: true
        });
      continue;
    }
    result.push({
      atoms: atomsOf,
      units: members,
      junctions,
      ylidene: true,
      indicatedAtoms: new Set(),
      saturated: null,
      replacedAtoms: replacedIn(members, atomsOf),
      ...totals,
      supported: true
    });
  }
  // P-31.2.3.3.5: components of the same skeleton hydrogenated differently.
  const bySkeleton = units.map((unit, u) => ({ atoms: unit.atoms, key: unit.skeletonKey ?? 'unit:' + u }));
  // P-31.1.7.2: three or more saturated components, some joined by double bonds, which the endings cite
  // ([1¹,2¹:2⁴,3¹-terciclo-hexan]-1¹(2¹)-eno).
  const joinedByDoubles = doubleJunctions.length
    ? assemblySequences(bySkeleton, [...junctionBonds, ...doubleJunctions]).filter(
        ({ units: own, junctions }) =>
          own.length > 2 &&
          own.every(u => takesUnsaturation(units[u])) &&
          junctions.some(([a, b]) => cadj.get(a).find(edge => edge.i === b).o === 2)
      )
    : [];
  for (const sequence of [...assemblySequences(bySkeleton, junctionBonds), ...joinedByDoubles]) {
    if (seen.has(sequence.units.join())) continue;
    const { members, junctions, atomsOf, totals } = describe(sequence);
    // P-31.2.3.3.5.1 (a), P-54.3: a benzene ring and a cyclohexane ring alone are named
    // substitutively (cyclohexylbenzene).
    if (
      members.length === 2 &&
      members.some(unit => unit.type === 'benzene') &&
      members.some(unit => unit.type === 'monocycle' && unit.multiple === 0)
    )
      continue;
    // P-31.1.4.2.4, P-31.2.3.3.5.1 (a): multiple bonds in an assembly of cycloalkanes are named by its endings
    // ([1,1′-bi(ciclo-hexan)]-1-eno).
    const hydrogenated = members.every(takesUnsaturation)
        ? { units: members, saturated: null }
        : hydrogenatedAssembly(members, junctions, cadj, atoms),
      replacedAtoms = replacedIn(members, atomsOf);
    result.push({
      atoms: atomsOf,
      units: hydrogenated ? hydrogenated.units : members,
      junctions,
      indicatedAtoms: new Set(),
      saturated: hydrogenated?.saturated ?? null,
      replacedAtoms,
      ...totals,
      supported:
        Boolean(hydrogenated) &&
        Boolean(
          assemblyNumberings({
            units: hydrogenated.units,
            junctions,
            locantOf: hydrogenated.units[0].locantOf,
            indicatedAtoms: new Set(),
            replacedAtoms
          })
        ) &&
        sequence.longest <= ASSEMBLY_MAX_UNITS
    });
  }
  return result;
}
/* P-31.2.3.3.5: a ring assembly of components of one skeleton hydrogenated otherwise than its
   mancude form with the junctions requires, named from that mancude assembly by hydro prefixes
   (2,3-dihydro-1,1′-biphenyl, 1,2′,3′,4-tetrahydro-2,2′-binaphthalene,
   1,2,3,4,5,6-hexahydro-2,2′-bipyridine): {units (each described as the mancude component),
   saturated (the atoms able to take a ring double bond that have none)}, or null when it is not
   provided. Monocyclic hydrocarbons are named so only when a benzene ring remains (P-31.2.3.3.5.1
   (a): otherwise the saturated assembly is modified by "ene" endings); a fused
   assembly without any ring double bond left (its hydro locants perhaps omitted, as in
   decahydronaphthalene) is not provided either. The indicated hydrogen, added hydrogen and hydro
   prefixes depend on the numbering (numbering.js). */
function hydrogenatedAssembly(members, junctions, cadj, atoms, order = 1) {
  const parent = members[0].hydrogenationParent;
  if (!parent || members.some(unit => unit.hydrogenationParent?.key !== parent.key)) return null;
  if (parent.description.type === 'benzene' && !members.some(unit => unit.type === 'benzene')) return null;
  if (parent.description.type === 'fused' && members.every(unit => unit.multiple === 0)) return null;
  const saturated = new Set();
  for (const unit of members) {
    const path = unit.numberings[0],
      component = assemblyComponent(
        path.map(atom => atoms[atom].el),
        unit.bonds
      ),
      position = new Map(path.map((atom, k) => [atom, k])),
      junctionCounts = new Map();
    for (const end of junctions.flat())
      if (unit.atoms.has(end.atom))
        junctionCounts.set(position.get(end.atom), (junctionCounts.get(position.get(end.atom)) ?? 0) + order);
    const inside = atom => cadj.get(atom).filter(edge => unit.atoms.has(edge.i)),
      doubled = atom => inside(atom).filter(edge => edge.o === 2).length,
      blocked = blockedPositions(component, junctionCounts);
    // Ring bonds single or double, at most one double bond at an atom, and only at atoms that can
    // take one.
    if (path.some(atom => inside(atom).some(edge => edge.o !== 1 && edge.o !== 2) || doubled(atom) > 1))
      return null;
    if (path.some((atom, k) => doubled(atom) && (blocked.has(k) || !component.able.includes(k)))) return null;
    const without = component.able.filter(k => !blocked.has(k) && !doubled(path[k]));
    if (without.length < fewestIndicated(component, junctionCounts)) return null;
    for (const k of without) saturated.add(path[k]);
  }
  return {
    units: members.map(unit => ({ ...unit, ...parent.unit, description: parent.description })),
    saturated
  };
}
/* P-25: a ring system named as a fused parent hydride (fused-rings.js), with the number of its
   ring double bonds, or null. */
function fusedSystem(system, cadj, atoms) {
  const fused = perceiveFusedSystem(
    system.atoms,
    atom => cadj.get(atom).filter(edge => system.atoms.has(edge.i)),
    atom => atoms[atom].el
  );
  return fused && { ...fused, multiple: fused.doubles + fused.triples, doubles: fused.doubles };
}
/* P-23, P-24: a polycyclic system without a fusion name, named by von Baeyer or spiro
   nomenclature (ring-system-hydrides.js), or null. Its multiple bonds are named by endings
   (P-31.1.4.2.4, P-31.1.5.1). */
function namedRingSystem(system, cadj, atoms) {
  const inside = atom => cadj.get(atom).filter(edge => system.atoms.has(edge.i)),
    elementOf = typeof atoms === 'function' ? atoms : atom => atoms[atom].el,
    named = perceiveNamedRingSystem(system.atoms, atom => inside(atom).map(edge => edge.i), elementOf);
  if (!named) return null;
  let multiple = 0,
    doubles = 0;
  for (const atom of system.atoms)
    for (const edge of inside(atom))
      if (atom < edge.i && edge.o > 1) {
        multiple++;
        if (edge.o < 2.75) doubles++;
      }
  return { ...named, multiple, doubles };
}
/* The atoms of the skeleton connected to `start` (a list of atoms). */
function connectedPart(start, cadj) {
  const part = new Set(start),
    todo = [...start];
  for (let p = 0; p < todo.length; p++)
    for (const edge of cadj.get(todo[p]))
      if (!part.has(edge.i)) {
        part.add(edge.i);
        todo.push(edge.i);
      }
  return part;
}
/* Keys are compared criterion by criterion, the greater value being senior. */
function compareKeys(left, right) {
  for (let i = 0; i < Math.max(left.length, right.length); i++)
    if ((left[i] ?? -Infinity) !== (right[i] ?? -Infinity))
      return (right[i] ?? -Infinity) - (left[i] ?? -Infinity);
  return 0;
}
/* P-45.2.1: the substituent prefixes a candidate parent would bear: its bonds to other atoms
   (the principal groups count alike on candidates that hold as many), and the prefixes on the
   nitrogen atoms of its suffix groups (N1-(2-aminoethyl)-N1,N2,N2-trimethylethane-1,2-diamine,
   P-62.2.4.1.3). */
function prefixCount(members, adj, atoms, nitrogenPrefixesAt) {
  const inside = new Set(members);
  return members.reduce(
    (count, atom) =>
      count +
      adj[atom].filter(edge => atoms[edge.i].el !== 'H' && !inside.has(edge.i)).length +
      nitrogenPrefixesAt(atom),
    0
  );
}
/* A part of a ring system, by its atoms, as the unit it would be alone; or null. */
function partUnit(part, view, cadj) {
  const { atoms, adj } = view,
    inside = new Map([...part].map(atom => [atom, cadj.get(atom).filter(edge => part.has(edge.i))])),
    own = atoms.map((_, atom) => inside.get(atom) ?? []),
    { systems } = perceiveRings(part, own);
  if (systems.length !== 1 || systems[0].atoms.size !== part.size) return null;
  const [system] = systems;
  if (system.rank === 1) {
    const [multiple, doubles] = ringUnsaturation(system.cycle, inside, adj, atoms);
    return monocycleUnit(system.cycle, inside, adj, atoms, multiple, doubles);
  }
  if (!system.spiroAtoms.length) {
    const fused = fusedSystem(system, inside, atoms);
    if (fused) return fusedUnit([...part], system.rank, fused, atoms);
  }
  const named = namedRingSystem(system, inside, atoms),
    skeleton = named && namedRingSystem(system, inside, () => 'C');
  return skeleton ? namedSystemUnit([...part], system.rank, named, skeleton) : null;
}
/* The candidate parent hydrides of a skeleton, senior first, each {key, atoms} with `rings` (one
   ring, two for an assembly) or `tree` (the ring-free tree of a chain); `unsupported` marks a
   polycyclic system, which has no name here. The key, compared criterion by criterion:
     P-44.1.1    the most principal groups (a ring holds those it bears as -carboxylic acid…)
     P-44.1.2.2  a ring before a chain
     rings       P-44.2.1 (a)–(g): heteroatoms, number of rings, of skeletal atoms, of each
                 heteroatom; P-44.4.1: multiple bonds, double bonds
     chains      P-44.3: length, multiple bonds, double bonds (the best chain of each tree)
     P-45.2.1    the most substituent prefixes */
function parentCandidates(view, skeleton, centers, attachable, nitrogenPrefixesAt, phanes) {
  const { atoms, adj } = view,
    { cs, cset, cadj } = skeleton;
  const { ringAtoms, systems } = perceiveRings(cset, adj);
  const heldBy = members =>
    centers.filter(c => members.includes(c) || (attachable && adj[c].some(e => members.includes(e.i))))
      .length;
  // P-44.2.2.2: after the general criteria, a ring assembly comes after the other ring systems
  // (benzo[8]annulene before 1,1′-biphenyl).
  const ringKey = (members, ringCount, multiple, doubles, assembly = false) => {
    const hetero = ringHeteroatomKey(members, atoms);
    return [
      heldBy(members),
      1,
      ...hetero.first,
      ringCount,
      members.length,
      ...hetero.last,
      assembly ? 0 : 1,
      multiple,
      doubles,
      prefixCount(members, adj, atoms, nitrogenPrefixesAt)
    ];
  };
  const candidates = [],
    units = [];
  const monocycles = systems
    .filter(system => system.rank === 1 && system.atoms.size >= 3)
    .map(system => system.cycle);
  for (const system of systems)
    if (system.rank !== 1 || system.atoms.size < 3) {
      // P-52.2.4.3: a fusion name when the system has one, a von Baeyer or spiro name otherwise;
      // a spiro system with a polycyclic component is named from its components (P-24.3, P-24.5)
      // as a template of fused-rings.js.
      const members = [...system.atoms],
        polycyclic = system.rank > 1,
        spiro = system.spiroAtoms.length > 0;
      // P-52.2.5.1 (1), P-44.2.2.2: a cyclophane, before a fused or von Baeyer system.
      const cyclophane =
        system.rank > 2 &&
        cyclophaneOf(system, view, {
          cadj,
          unitOf: part => partUnit(part, view, cadj),
          heteroatomKey: ringHeteroatomKey
        });
      if (cyclophane) {
        candidates.push({
          atoms: members,
          phane: cyclophane.phane,
          unsupported: !cyclophane.phane,
          key: ringKey(members, system.rank, cyclophane.multiple, cyclophane.doubles)
        });
        continue;
      }
      let fused = polycyclic && !spiro ? fusedSystem(system, cadj, atoms) : null;
      const named = polycyclic && !fused ? namedRingSystem(system, cadj, atoms) : null;
      if (polycyclic && spiro && !named) fused = fusedSystem(system, cadj, atoms);
      if (fused) {
        candidates.push({
          atoms: members,
          fused,
          key: ringKey(members, system.rank, fused.multiple, fused.doubles)
        });
        units.push(fusedUnit(members, system.rank, fused, atoms));
      } else if (named) {
        candidates.push({
          atoms: members,
          system: named,
          key: ringKey(members, system.rank, named.multiple, named.doubles)
        });
        const skeletonNamed = namedRingSystem(system, cadj, () => 'C');
        if (skeletonNamed) units.push(namedSystemUnit(members, system.rank, named, skeletonNamed));
      } else candidates.push({ atoms: members, unsupported: true, key: ringKey(members, system.rank, 0, 0) });
    }
  for (const cycle of monocycles) {
    const [multiple, doubles] = ringUnsaturation(cycle, cadj, adj, atoms),
      key = ringKey(cycle, 1, multiple, doubles),
      members = new Set(cycle),
      edgesOf = atom => cadj.get(atom).filter(edge => members.has(edge.i));
    // One with marks of its double bonds is named from a template, as the fused systems are.
    if (isMarkedHeteromonocycle(cycle, edgesOf, atoms)) {
      const fused = fusedSystem({ atoms: members }, cadj, atoms);
      candidates.push({ atoms: cycle, fused, unsupported: !fused, key });
      if (fused) units.push(fusedUnit(cycle, 1, fused, atoms));
      continue;
    }
    candidates.push(
      isMacrocycle(cycle.map(atom => atoms[atom].el))
        ? { atoms: cycle, system: namedRingSystem({ atoms: new Set(cycle) }, cadj, atoms), key }
        : { atoms: cycle, rings: [cycle], key }
    );
    units.push(monocycleUnit(cycle, cadj, adj, atoms, multiple, doubles));
  }
  // P-28.1: identical ring systems joined directly by single bonds form a ring assembly.
  for (const assembly of assemblyCandidates(units, skeleton, atoms))
    candidates.push({
      atoms: assembly.atoms,
      assembly: assembly.supported ? assembly : null,
      unsupported: !assembly.supported,
      key: ringKey(assembly.atoms, assembly.rings, assembly.multiple, assembly.doubles, true)
    });
  for (const tree of treesOf(
    cs.filter(i => !ringAtoms.has(i)),
    cadj
  )) {
    let best = null;
    for (const path of treePaths(tree, cadj)) {
      let multiple = 0,
        doubles = 0;
      for (let p = 0; p < path.length - 1; p++) {
        const order = cadj.get(path[p]).find(edge => edge.i === path[p + 1]).o;
        if (order > 1) multiple++;
        if (order > 1 && order < 2.75) doubles++;
      }
      const key = [
        centers.filter(center => path.includes(center)).length,
        0,
        path.length,
        multiple,
        doubles,
        prefixCount(path, adj, atoms, nitrogenPrefixesAt)
      ];
      if (!best || compareKeys(key, best.key) < 0) best = { key, path };
    }
    if (best) candidates.push({ atoms: best.path, tree, key: best.key });
  }
  // P-52.2.5.3: a linear phane, before every ring it holds.
  const linear = linearPhaneParents(view, {
    ...phanes,
    units,
    cadj,
    heteroatomKey: ringHeteroatomKey,
    prefixCount: members => prefixCount(members, adj, atoms, nitrogenPrefixesAt)
  });
  for (const { atoms: members, phane, held } of linear) {
    const ringMembers = members.filter(atom => ringAtoms.has(atom)),
      hetero = ringHeteroatomKey(ringMembers, atoms);
    candidates.push({
      atoms: members,
      phane,
      unsupported: !phane,
      key: [held, 1, ...hetero.first, systems.length + cs.length, members.length]
    });
  }
  return candidates.sort((left, right) => compareKeys(left.key, right.key));
}
/* The paths between two leaves of a tree (a single atom is a path of one). */
function treePaths(tree, cadj) {
  const inTree = atom => tree.has(atom),
    leaves = [...tree].filter(atom => cadj.get(atom).filter(edge => inTree(edge.i)).length <= 1),
    paths = [];
  for (let i = 0; i < leaves.length; i++) {
    const previous = new Map([[leaves[i], -1]]),
      todo = [leaves[i]];
    for (let p = 0; p < todo.length; p++)
      for (const edge of cadj.get(todo[p]))
        if (inTree(edge.i) && !previous.has(edge.i)) {
          previous.set(edge.i, todo[p]);
          todo.push(edge.i);
        }
    for (let j = i; j < leaves.length; j++) {
      const path = [];
      for (let atom = leaves[j]; atom !== -1; atom = previous.get(atom)) path.push(atom);
      paths.push(path.reverse());
    }
  }
  return paths;
}
/* P-44.3: the parent chain is, in order, the one with the most principal groups, the longest,
   with the most multiple bonds and double bonds, then the one whose numbering gives the lowest
   locants (P-31.1.4); orientationScore supplies that numbering comparison. */
export function selectParentChain(parent, principal, orientationScore, containing = null) {
  const { centers } = principal,
    {
      pathCs,
      skeleton: { cadj }
    } = parent,
    aromatic = false;
  const pathSet = new Set(pathCs),
    pathAdj = new Map(pathCs.map(i => [i, cadj.get(i).filter(e => pathSet.has(e.i))]));
  const leaves = pathCs.filter(i => pathAdj.get(i).length <= 1);
  if (!leaves.length) return false;
  const candidates = [];
  for (let i = 0; i < leaves.length; i++)
    for (let j = i; j < leaves.length; j++) {
      const start = leaves[i],
        end = leaves[j],
        prev = new Map([[start, -1]]),
        todo = [start];
      for (let h = 0; h < todo.length; h++) {
        const u = todo[h];
        if (u === end) break;
        for (const e of pathAdj.get(u))
          if (!prev.has(e.i)) {
            prev.set(e.i, u);
            todo.push(e.i);
          }
      }
      if (!prev.has(end)) continue;
      const path = [];
      let u = end;
      while (u !== -1) {
        path.push(u);
        u = prev.get(u);
      }
      path.reverse();
      if (containsAll(path, containing)) candidates.push(path);
    }
  if (!candidates.length) return false;
  function pathUnsaturation(path) {
    let multiple = 0,
      doubles = 0;
    for (let k = 0; k < path.length - 1; k++) {
      const e = cadj.get(path[k]).find(x => x.i === path[k + 1]);
      if (e && e.o > 1) {
        multiple++;
        if (e.o < 2.75) doubles++;
      }
    }
    return { multiple, doubles };
  }
  function bestPathScore(path) {
    const forward = orientationScore(path),
      reverse = orientationScore(path.slice().reverse());
    return compareNumberingKeys(forward, reverse) <= 0 ? forward : reverse;
  }
  function orientationPriorityScore(path) {
    const suffix = centers
        .filter(center => path.includes(center))
        .map(center => path.indexOf(center) + 1)
        .sort((a, b) => a - b),
      multiple = [],
      doubles = [];
    if (!aromatic) {
      for (let k = 0; k < path.length - 1; k++) {
        const edge = cadj.get(path[k]).find(item => item.i === path[k + 1]);
        if (edge && edge.o > 1) {
          multiple.push(k + 1);
          if (edge.o < 2.75) doubles.push(k + 1);
        }
      }
    }
    return [suffix, multiple, doubles];
  }
  function bestPriorityScore(path) {
    const forward = orientationPriorityScore(path),
      reverse = orientationPriorityScore(path.slice().reverse());
    return compareNumberingKeys(forward, reverse) <= 0 ? forward : reverse;
  }
  // Blue Book order: principal groups, chain length, unsaturation count/type, then locants. Each
  // criterion is computed once per path, and only for paths still tied when it is reached.
  const once = compute => {
    const values = new Map();
    return path => {
      if (!values.has(path)) values.set(path, compute(path));
      return values.get(path);
    };
  };
  const principalGroups = once(path => centers.filter(center => path.includes(center)).length),
    unsaturation = once(pathUnsaturation),
    priorityScore = once(bestPriorityScore),
    pathScore = once(bestPathScore);
  const compareHydrides = (a, b) => {
    const principalGroupsA = principalGroups(a),
      principalGroupsB = principalGroups(b);
    if (principalGroupsA !== principalGroupsB) return principalGroupsB - principalGroupsA;
    const x = unsaturation(a),
      y = unsaturation(b);
    return (
      b.length - a.length ||
      y.multiple - x.multiple ||
      y.doubles - x.doubles ||
      compareNumberingKeys(priorityScore(a), priorityScore(b))
    );
  };
  // P-45.2, P-45.5: the locants of the prefixes, then the prefixes in alphanumerical order, and only
  // then the stereodescriptors (the last members of the score).
  const comparePrefixesOf = (a, b) => {
    const [x, y] = [pathScore(a), pathScore(b)];
    return (
      compareNumberingKeys(constitutionKey(x), constitutionKey(y)) ||
      compareNumberingKeys(lambdaPrefixKey(x.prefixNames ?? []), lambdaPrefixKey(y.prefixNames ?? [])) ||
      comparePrefixNameLists(x.prefixNames ?? [], y.prefixNames ?? []) ||
      compareNumberingKeys(x, y) ||
      // P-45.6.3: R before S in the prefixes.
      comparePrefixNameLists(x.spelledNames ?? [], y.spelledNames ?? [])
    );
  };
  candidates.sort((a, b) => compareHydrides(a, b) || comparePrefixesOf(a, b));
  parent.parentPath = candidates[0];
  // The chains that P-44 does not tell apart; only their prefixes do (P-45.2).
  parent.equalPaths = candidates.filter(path => !compareHydrides(candidates[0], path));
  return true;
}

/* The parent hydride (P-2) as a numbered object: its atoms in the order of one numbering, the
   locant of each position, its skeletal bonds and the numberings it admits. A chain is numbered
   from either end (P-31.1.1); every atom of a monocycle, benzene included, may take locant 1, in
   either direction (P-31.1.4); ring assemblies (P-28.2.1), fused systems (P-25.3.3) and von Baeyer
   systems (P-23.2.5) admit the numberings of their own rules. */
/* P-44.1.2, P-68.3.1.2.1, P-68.3.1.3.1: the hydrazine or diazene parent of a structure without a
   principal characteristic group: undefined when there is none (no acyclic N–N bond, or a ring
   with nitrogen, which is senior), null when there is one that is not provided here. Provided
   for one N–N unit of two neutral nitrogen atoms with carbon groups only; the other atoms are
   substituents. Two units (the parent chosen between them by P-44.3) and other atoms on the
   nitrogen atoms (chloro, nitroso, silyl…) are not provided. `chosen`, the pair that bears the
   principal groups (hydrazineParentAtoms), is the parent whatever other pairs there are. */
function heteroChainParent(view, groups, containing, chosen = null, tieIndex = 0) {
  // The nitrogen atoms of azido groups are a prefix (P-61.4), never the parent.
  const { atoms, adj, heavy } = view,
    azido = chargeSeparatedPrefixAtoms(view),
    nitrogens = heavy.filter(
      atom => atoms[atom].el === 'N' && !azido.has(atom) && !isIsocyanateNitrogen(atom, adj, atoms)
    );
  // A ring with nitrogen is senior to it only without principal groups on the pair.
  if (!chosen && nitrogens.some(atom => groups.cyclicAtoms.has(atom))) return undefined;
  if (!chosen) {
    const units = nitrogenUnits(view, groups, nitrogens);
    if (!units?.length) return units && undefined;
    // P-44.3, P-44.4.1.1: the longest one, then that with more double bonds; those that tie are told apart by
    // their prefixes (P-45): {7-[(antracen-2-il)diazenil]naftalen-2-il}(fenil)diazeno.
    const key = ({ chain }) => [[-chain.elements.length], [-chain.doubles.length]],
      senior = [...units].sort((x, y) => compareNumberingKeys(key(x), key(y)))[0],
      tied = units.filter(unit => !compareNumberingKeys(key(unit), key(senior))),
      { chain, path } = tied[Math.min(tieIndex, tied.length - 1)];
    if (path.length > 2)
      return path.every(atom => isPlainNitrogenChainAtom(atom, path, view)) && containsAll(path, containing)
        ? { ...heteroChainSkeleton(view, chain.name, path), ties: tied.length }
        : null;
    const parent = heteroChainParent(
      view,
      groups,
      containing,
      Object.assign([...path], { order: chain.bond })
    );
    return parent && { ...parent, ties: tied.length };
  }
  const [a, b] = chosen,
    { order } = chosen,
    name = nitrogenChain([order])?.name;
  if (!name) return null;
  for (const atom of [a, b]) {
    if (atoms[atom].q && !isHydraziniumCenter(atom, view, groups)) return null;
    // P-68.3.1.2.1: a hydrazine may bear groups on O and S too (1-hidroxi-2-metilhidrazina).
    const others = adj[atom].filter(edge => edge.i !== a && edge.i !== b);
    if (
      others.some(
        edge =>
          !['C', 'H'].includes(atoms[edge.i].el) &&
          !(order === 1 && isNitrogenChalcogenGroup(edge.i, atom, adj, atoms))
      )
    )
      return null;
  }
  if (!containsAll([a, b], containing)) return null;
  return heteroChainSkeleton(view, name, [a, b]);
}
/* P-68.3.1.4.1: a chain of three nitrogen atoms or more that bears the principal groups (ácido tetraazano-1-carboxílico),
   numbered from the end that gives them, and then its double bonds, the lowest locants. */
function nitrogenChainBearer(view, containing, path, centers) {
  if (!path.every(atom => isPlainNitrogenChainAtom(atom, path, view)) || !containsAll(path, containing))
    return null;
  const forward = { path: [...path], orders: path.orders },
    backward = { path: [...path].reverse(), orders: [...path.orders].reverse() },
    numbered = [forward, backward]
      .map(({ path: order, orders }) => {
        const chain = nitrogenChain(orders, { group: true }),
          held = centers.map(center =>
            order.findIndex(atom => view.adj[center].some(edge => edge.i === atom))
          );
        return { chain, order, key: [held.sort((a, b) => a - b), chain?.doubles ?? []] };
      })
      .filter(({ chain }) => chain)
      .sort((a, b) => compareNumberingKeys(a.key, b.key));
  return numbered.length ? heteroChainSkeleton(view, numbered[0].chain.name, numbered[0].order) : null;
}
/* P-51.4.1, P-44.3, P-44.4.1: the chains named by skeletal replacement that can be the parent, the
   senior ones that tie: [{path, elements, system, centers (the principal groups on it)}]. */
export function replacementChainParents(view, groups, principal, containing = null) {
  // The anion of an acid and an aminium are suffixes too, and so is the "-io" of a cation of the chain; the other
  // ions are not provided.
  if (principal.charge && !['acid', 'amine', 'ium'].includes(principal.kind)) return [];
  const { atoms, adj } = view,
    { kind, attachedGroups, amineGroups = [] } = principal,
    all = principal.allCenters ?? principal.centers,
    auxiliary = new Set(attachedGroups.map(group => group.carbon)),
    chainEnd = suffixForm(kind)?.form === 'chainEnd',
    attachable = Boolean(suffixForm(kind)?.attachedForm),
    // The carbon of a cyano or carboxy group that is not principal is cited with its prefix.
    prefixCarbon = atom =>
      atoms[atom].el === 'C' &&
      !all.includes(atom) &&
      (isCyanoCarbon(atom, adj, atoms) || isCarboxyCarbon(atom, adj, atoms)),
    pathsWithout = nitrogens =>
      replacementChainPaths(
        atoms,
        adj,
        atom =>
          !groups.cyclicAtoms.has(atom) &&
          !auxiliary.has(atom) &&
          !prefixCarbon(atom) &&
          !nitrogens.includes(atom),
        kind === 'ium' ? all : []
      ),
    // P-65.1.2.2.2: a carboxy group and the like may be at an end of the chain or attached to it.
    whole = [...pathsWithout([]), ...(attachable ? pathsWithout(all) : [])];
  if (!whole.length) return [];
  // A chain may also end at the carbon atom that bears an amino group, or at two of them.
  const linking =
      kind === 'amine'
        ? amineGroups.filter(group => group.roots.length > 1).map(group => group.nitrogen)
        : [],
    paths = [
      ...new Map(
        [
          ...whole,
          ...linking.flatMap((nitrogen, k) => [
            ...pathsWithout([nitrogen]),
            ...linking.slice(k + 1).flatMap(other => pathsWithout([nitrogen, other]))
          ])
        ].map(chain => [chain.path.join(','), chain])
      ).values()
    ];
  // P-51.4.1.3: an amino group counts when its nitrogen is outside the chain.
  const bearerOf = (path, center) =>
      path.includes(center) ? center : adj[center].find(edge => edge.o === 1 && path.includes(edge.i))?.i,
    attachedTo = path =>
      attachable && !all.some(center => path.includes(center))
        ? all.filter(center => bearerOf(path, center) !== undefined)
        : null;
  const heldBy = path =>
    attachedTo(path) ??
    (kind === 'amine'
      ? amineGroups
          .filter(group => !path.includes(group.nitrogen))
          .flatMap(group => group.roots.filter(root => path.includes(root)))
      : all.filter(center => (chainEnd ? [path[0], path.at(-1)] : path).includes(center)));
  const keyed = paths
    .filter(({ path }) => containsAll(path, containing))
    .flatMap(({ path, elements }) => {
      const system = replacementChainSystem(path, atom => chainSymbol(atom, atoms, adj)),
        centers = heldBy(path);
      if (!system || (kind && !centers.length)) return [];
      const suffixLocants = system.numberings
        .map(order => centers.map(center => order.indexOf(bearerOf(path, center)) + 1).sort((a, b) => a - b))
        .sort(compareNumberingLists)[0];
      return [
        {
          path,
          elements,
          system,
          centers,
          key: [
            [-centers.length],
            // P-65.1.2.2: -carboxylic acid is for the acids that -oic acid does not cover.
            [Number(attachedTo(path) !== null)],
            ...replacementChainKey({ path, elements }, adj),
            ...replacementKey(system.elements),
            suffixLocants,
            [-prefixCount(path, adj, atoms, () => 0)]
          ]
        }
      ];
    })
    .sort((a, b) => compareNumberingKeys(a.key, b.key));
  // P-44.1.2: the senior atom of the chains with as many principal groups gives them their class.
  const senior = Math.min(
    ...keyed.filter(item => item.key[0][0] === keyed[0].key[0][0]).map(item => seniorityRank(item.elements))
  );
  return keyed
    .filter(item => !compareNumberingKeys(item.key, keyed[0].key))
    .map(item => ({ ...item, senior }));
}
/* The place of the senior atom of a list of elements in P-44.1.2, Infinity with carbon alone. */
const seniorityRank = elements =>
  Math.min(...elements.map(el => SENIORITY.indexOf(baseElement(el))).filter(rank => rank >= 0), Infinity);
const compareNumberingLists = (a, b) => compareNumberingKeys([a], [b]);
/* P-44.1.1, P-44.1.2: whether those chains are senior to the other parents, given as {held (their
   principal groups), ring, members}: more principal groups; with as many, the senior atom is in a chain
   named by skeletal replacement and in no ring (P-44.1.2.2). The other chains of heteroatoms are then
   compared by P-44.3: fewer heteroatoms, or a shorter chain. */
function replacementChainIsSenior(view, [{ centers, elements, senior }], others) {
  const { atoms, adj } = view,
    most = Math.max(0, ...others.map(other => other.held));
  if (most !== centers.length) return centers.length > most;
  const rivals = others.length
      ? others.filter(other => other.held === most)
      : [
          { ring: true, members: skeletalRingHeteroatoms(view) },
          ...heteroChainPaths(atoms, adj).map(({ path }) => ({ ring: false, members: path })),
          ...view.heavy
            .filter(atom => mononuclearSymbol(view, atom))
            .map(atom => ({ ring: false, members: [atom] })),
          ...(hydrazineParentAtoms(view) ? [{ ring: false, members: [...hydrazineParentAtoms(view)] }] : [])
        ],
    heteroatoms = list => list.filter(el => el !== 'C').length;
  return rivals.every(({ ring, members }) => {
    const rival = members.map(atom => atoms[atom].el),
      rank = seniorityRank(rival);
    if (rank === Infinity) return true;
    if (rank < senior) return false;
    return !(rank === senior && (ring || heteroatoms(rival) > heteroatoms(elements)));
  });
}
function replacementChainParent(view, principal, chains, tieIndex) {
  const { path, system, centers } = chains[Math.min(tieIndex, chains.length - 1)];
  principal.centers = centers;
  return {
    ...heteroChainSkeleton(view, null, path),
    ties: chains.length,
    system,
    parentPath: system.numberings[0].slice()
  };
}
/* P-68.3.1.2.1, P-68.3.1.3, P-68.3.1.4: the chains of acyclic nitrogen atoms of a structure, formazans included:
   [{chain (hetero-chains.js), path (its atoms by locant)}]; null when one of them is no such chain. */
function nitrogenUnits({ atoms, adj }, { cyclicAtoms }, nitrogens) {
  const free = new Set(nitrogens),
    linked = atom => adj[atom].filter(edge => free.has(edge.i)),
    orderOf = (a, b) => adj[a].find(edge => edge.i === b).o,
    units = [],
    seen = new Set();
  for (const start of nitrogens) {
    if (seen.has(start) || !linked(start).length) continue;
    const members = [start];
    for (const atom of members) for (const { i } of linked(atom)) if (!members.includes(i)) members.push(i);
    for (const atom of members) seen.add(atom);
    const ends = members.filter(atom => linked(atom).length === 1);
    if (ends.length !== 2 || members.some(atom => linked(atom).length > 2)) return null;
    const path = [ends[0]];
    while (path.length < members.length) path.push(linked(path.at(-1)).find(({ i }) => i !== path.at(-2)).i);
    const found = [path, [...path].reverse()]
      .map(order => ({
        path: order,
        chain: nitrogenChain(order.slice(1).map((atom, k) => orderOf(order[k], atom)))
      }))
      .find(({ chain }) => chain);
    if (!found) return null;
    units.push(found);
  }
  // P-68.3.1.3.5: the diazene and the hydrazine of a formazan, joined by its carbon atom.
  for (const diazene of units.filter(({ chain }) => chain.name === 'diazeno'))
    for (const near of diazene.path) {
      const far = diazene.path.find(atom => atom !== near),
        carbon = adj[near].find(edge => atoms[edge.i].el === 'C' && !cyclicAtoms.has(edge.i))?.i,
        next = carbon === undefined ? null : adj[carbon].find(edge => edge.o === 2)?.i,
        hydrazine = units.find(({ chain, path }) => chain.name === 'hidrazina' && path.includes(next));
      if (!hydrazine || !units.includes(diazene)) continue;
      units.splice(units.indexOf(diazene), 1);
      units.splice(units.indexOf(hydrazine), 1, {
        path: [far, near, carbon, next, hydrazine.path.find(atom => atom !== next)],
        chain: heteroChainNamed('formazano')
      });
    }
  return units;
}
/* Whether an atom of a chain of three nitrogen atoms or more, or of a formazan, has carbon groups only, or the
   group of an isocyanate (1-isocianatotriazano). */
const isPlainNitrogenChainAtom = (atom, path, { atoms, adj }) =>
  !atoms[atom].q &&
  adj[atom].every(
    edge =>
      path.includes(edge.i) ||
      ['C', 'H'].includes(atoms[edge.i].el) ||
      isIsocyanateNitrogen(edge.i, adj, atoms)
  );
/* A chain of heteroatoms as the parent, every other atom in substituents. */
function heteroChainSkeleton(view, name, path) {
  const skeleton = carbonSkeleton(view, path),
    { ringAtoms } = perceiveRings(new Set(view.heavy), view.adj);
  return {
    ties: 1,
    skeleton: { allCs: path, ...skeleton },
    hetero: null,
    mononuclear: null,
    heteroChain: name,
    ringAtoms: new Set(),
    ringCore: [],
    isCycle: false,
    aromatic: false,
    assembly: null,
    fused: null,
    system: null,
    sideRingCore: ringAtoms.size ? [...ringAtoms] : null,
    parentPath: path,
    pathCs: path
  };
}
/* P-44.1.1, P-44.1.2, P-63.1.3, P-68.2.5: the parents of phosphorus, silicon or boron atoms that
   bear principal characteristic groups (trimetilsilanol, dissiloxano-1,3-diol, ácido
   silanocarboxílico): [{name, path, centers, held, element}], those that tie as the senior one:
   the most groups, then the senior atom, then the senior chain (P-44.3). */
function heteroatomSuffixParents(view, groups, { kind, centers }, containing) {
  const { atoms, adj, heavy } = view,
    acyclic = atom => !groups.cyclicAtoms.has(atom),
    attachable = Boolean(suffixForm(kind)?.attachedForm),
    paths = [
      ...heavy
        .filter(atom => acyclic(atom) && mononuclearSymbol(view, atom, groups))
        .map(atom => ({ name: null, path: [atom], elements: [mononuclearSymbol(view, atom, groups)] })),
      ...heteroChainPaths(atoms, adj, acyclic, atom =>
        groups.heteroneCenters.has(atom)
          ? mononuclearSymbol(view, atom, groups)
          : chainAtomSymbol(atom, adj, atoms)
      ).flatMap(({ chain, path }) => orientations(chain, path, view))
    ],
    found = paths.flatMap(({ name, path, elements, doubles }) => {
      if (!containsAll(path, containing)) return [];
      const held = centers.filter(
        center => path.includes(center) || (attachable && adj[center].some(edge => path.includes(edge.i)))
      );
      if (!held.length) return [];
      const element = SENIORITY.indexOf(atoms[path[0]].el),
        chainKey = heteroChainKey(elements);
      // P-31.1.4.3: the suffixes have the lowest locants, and then the double bonds.
      const places = doubles?.length
        ? held.map(center =>
            path.findIndex(atom => atom === center || adj[center].some(edge => edge.i === atom))
          )
        : [];
      return [
        {
          name,
          path,
          centers: held,
          element,
          key: [
            [-held.length],
            [element],
            ...chainKey,
            [-(doubles?.length ?? 0)],
            places.sort((a, b) => a - b),
            doubles ?? []
          ]
        }
      ];
    });
  found.sort((a, b) => compareNumberingKeys(a.key, b.key));
  return found.filter(item => !compareNumberingKeys(item.key, found[0].key));
}
/* A chain of heteroatoms in the directions that its suffixes may choose: both where it has double bonds. */
function orientations(chain, path, { atoms, adj }) {
  const as = ({ name, elements, doubles }, order) => ({ name, path: order, elements, doubles });
  if (!chain.doubles.length) return [as(chain, path)];
  const reversed = [...path].reverse();
  return [
    as(chain, path),
    as(
      heteroChainAlong(reversed, atom => chainAtomSymbol(atom, adj, atoms), adj),
      reversed
    )
  ];
}
/* P-44.1.1, P-44.1.2: whether that parent is senior to the ring and carbon chain candidates: more
   principal groups; with as many, its atom is senior to carbon, but not to a ring with an atom at
   least as senior (P-44.1.2.2). */
function heteroParentIsSenior(view, { centers, element }, candidates) {
  const most = Math.max(0, ...candidates.map(candidate => candidate.key[0]));
  if (most !== centers.length) return centers.length > most;
  return !candidates.some(
    candidate =>
      candidate.key[0] === most &&
      !candidate.tree &&
      candidate.atoms.some(atom => {
        const own = SENIORITY.indexOf(baseElement(view.atoms[atom].el));
        return own >= 0 && own <= element;
      })
  );
}
/* Whether an atom can be in such a parent, the chain `path`: neutral, acyclic, with its standard bonding number and
   single bonds to the atoms outside, and not that of an acid (phosphorus and boron with oxygen, P-67.1, P-68.1; phosphorus
   with nitrogen, its amide; silicon with four oxygen atoms, P-68.2.4). */
function standardSuffixBearer(view, groups, atom, path) {
  const { atoms, adj, hydrogenCount } = view,
    { el, q } = atoms[atom];
  if (groups.heteroneCenters.has(atom)) return true;
  if (!MONONUCLEAR_PARENT_STEMS[el]) return !q;
  const valence = STANDARD_BONDING_NUMBERS[el],
    acidFormer = ['P', 'As', 'Sb', 'B'].includes(el);
  const oxygens = adj[atom].filter(edge => atoms[edge.i].el === 'O').length;
  return !(
    q ||
    adj[atom].reduce((sum, edge) => sum + edge.o, 0) + hydrogenCount(atom) !== valence ||
    adj[atom].some(edge => edge.o !== 1 && !path.includes(edge.i)) ||
    (acidFormer ? oxygens : el === 'Si' && oxygens === 4) ||
    (acidFormer && el !== 'B' && adj[atom].some(edge => atoms[edge.i].el === 'N'))
  );
}
/* P-44.1.2, P-44.3, P-21.2: without a principal characteristic group, and with silicon or
   phosphorus the senior atom, the chains of heteroatoms that can be the parent (dissilano,
   trissiloxano, difosfano): [{name, path}], several when they tie. Those with more heteroatoms
   first, then more of the senior ones (O > S > Se > Te > P > Si). Undefined when the senior atoms
   are not in such chains; null when one of them is not a parent provided here. */
function seniorHeteroChains(view, groups) {
  const { atoms, adj, heavy } = view,
    element = seniorHeteroatom(view);
  if (!element) return undefined;
  const alike = heavy.filter(atom => baseElement(atoms[atom].el) === element),
    ringSkeleton = new Set(skeletalRingHeteroatoms(view));
  if (alike.some(atom => ringSkeleton.has(atom))) return undefined;
  const found = heteroChainPaths(atoms, adj)
    .filter(({ path }) => atoms[path[0]].el === element)
    .map(({ chain, path }) => ({ name: chain.name, elements: chain.elements, path }));
  if (!found.length) return undefined;
  // The other chalcogen atoms are those of ethers, sulfides and the like, prefixes.
  const ends = CHALCOGENS.includes(element) ? found.flatMap(({ path }) => path) : alike;
  const inChain = new Set(found.flatMap(({ path }) => path));
  if (ends.some(atom => !standardSeniorAtom(view, groups, atom, element, inChain))) return null;
  const key = ({ elements }) => heteroChainKey(elements),
    sorted = found
      .map(chain => ({ ...chain, key: key(chain) }))
      .sort((a, b) => compareNumberingKeys(a.key, b.key));
  return sorted.filter(chain => !compareNumberingKeys(chain.key, sorted[0].key));
}
/* P-44.1.2: without a principal characteristic group, the parent has the senior atom (N > P > Si
   > B > O > S > C): a phosphorus, silicon or boron atom senior to every ring heteroatom is a
   mononuclear parent (tetrametilsilano, trimetilfosfano). Its atoms, several when they tie (the
   units of a multiplicative name); undefined when no such atom is the senior one; null when they
   cannot be parents here (bonded to each other, in a ring, charged, or with another bonding
   number). */
const SENIORITY = [
  ...['N', 'P', 'As', 'Sb', 'Bi', 'Si', 'Ge', 'Sn', 'Pb', 'B', 'O', 'S', 'Se', 'Te'],
  ...HALOGENS
];
/* The symbol of an atom that can be a mononuclear parent (fosfan, λ⁴-sulfan; lexicon.js), or null: a
   chalcogen or a halogen only with a nonstandard bonding number, and not in a sulfoxide, a sulfone
   or an acid, whose groups are expressed otherwise. */
function mononuclearSymbol({ atoms, adj }, atom, groups = null) {
  const symbol = baseElement(atoms[atom].el) === atoms[atom].el ? bondingSymbol(atom, adj, atoms) : null;
  if (!symbol || !mononuclearParentStem(symbol)) return null;
  return MONONUCLEAR_PARENT_STEMS[atoms[atom].el] ||
    groups?.heteroneCenters.has(atom) ||
    !adj[atom].some(edge => edge.o > 1 && atoms[edge.i].el !== 'C')
    ? symbol
    : null;
}
function seniorHeteroatom(view) {
  const { atoms, heavy } = view,
    present = new Set(skeletalRingHeteroatoms(view).map(atom => baseElement(atoms[atom].el)));
  for (const atom of heavy) if (mononuclearSymbol(view, atom)) present.add(atoms[atom].el);
  // P-68.4.1.1: chalcogen atoms in chains of their own (dimetiltrissulfano).
  for (const { path } of heteroChainPaths(atoms, view.adj)) present.add(atoms[path[0]].el);
  return SENIORITY.find(el => present.has(el));
}
/* Whether a senior atom can be the parent or part of it: neutral, acyclic, with its standard
   bonding number and single bonds, and without the groups that make another class. */
function standardSeniorAtom(view, groups, atom, senior, inChain = new Set()) {
  const { atoms, adj, hydrogenCount } = view,
    acidFormer = ['P', 'As', 'Sb', 'B'].includes(senior),
    standard =
      adj[atom].reduce((sum, edge) => sum + edge.o, 0) + hydrogenCount(atom) ===
      STANDARD_BONDING_NUMBERS[senior];
  return !(
    atoms[atom].q ||
    groups.cyclicAtoms.has(atom) ||
    adj[atom].some(
      edge => edge.o > 2 || (edge.o === 2 && atoms[edge.i].el !== 'C' && !inChain.has(edge.i))
    ) ||
    // P-67.1, P-68.1: an oxygen on phosphorus, arsenic, antimony or boron belongs to an acid or its
    // ester (not on λ⁵-phosphorus with single bonds only: pentametoxi-λ⁵-fosfano, P-68.3.2.3.2.1).
    // P-68.1: nor on boron when the oxygen atoms are those of the chain (tetrametildiboroxano).
    (acidFormer && standard && adj[atom].some(edge => atoms[edge.i].el === 'O' && !inChain.has(edge.i))) ||
    // P-67.1.3.2, P-68.2.4: four of them on silicon make silicic acid or its ester.
    (senior === 'Si' && adj[atom].filter(edge => atoms[edge.i].el === 'O').length === 4) ||
    // P-68.3.2.3.2.1: the halides of arsenic and antimony are those of their acids.
    (['As', 'Sb'].includes(senior) &&
      standard &&
      adj[atom].some(
        edge => !['C', 'H', 'Si', 'Ge', 'Sn', 'Pb', 'B'].includes(atoms[edge.i].el) && !inChain.has(edge.i)
      )) ||
    // P-64.1.2: a carbonyl group bonded to it is a ketone (1-sililetan-1-ona), the principal
    // characteristic group, not provided here.
    adj[atom].some(
      edge =>
        atoms[edge.i].el === 'C' &&
        adj[edge.i].some(
          next =>
            next.i !== atom &&
            next.o === 2 &&
            !['C', 'H'].includes(atoms[next.i].el) &&
            // P-61.4: a diazo group is a prefix (diazometil)tri(metil)silano.
            !isDiazoGroup(next.i, edge.i, adj, atoms)
        )
    )
  );
}
function seniorMononuclearAtoms(view, groups) {
  const { atoms, adj, heavy } = view,
    senior = seniorHeteroatom(view);
  if (!senior) return undefined;
  const own = heavy.filter(atom => atoms[atom].el === senior && mononuclearSymbol(view, atom)),
    // P-44.4.1.3.1: the highest bonding number, where it is not the standard one.
    highest = Math.max(0, ...own.map(atom => lambdaOf(mononuclearSymbol(view, atom)) ?? 0)),
    candidates = own.filter(atom => (lambdaOf(mononuclearSymbol(view, atom)) ?? 0) === highest);
  if (!candidates.length) return undefined;
  // P-44.1.2.2: within a class, a ring is senior to a chain (1-(trimetilsilil)silinano); the
  // parent is then chosen among all rings (P-44.2).
  const ringSkeleton = new Set(skeletalRingHeteroatoms(view));
  if (candidates.some(atom => ringSkeleton.has(atom))) return undefined;
  for (const atom of candidates) {
    if (
      !standardSeniorAtom(view, groups, atom, senior) ||
      adj[atom].some(edge => atoms[edge.i].el === senior) ||
      // P-21.2.3.1: a chain of alternating atoms has its own name (difosfassulfano), not provided
      // for these elements.
      adj[atom].some(
        edge =>
          !['C', 'H', 'F', 'Cl', 'Br', 'I'].includes(atoms[edge.i].el) &&
          adj[edge.i].some(next => next.i !== atom && atoms[next.i].el === senior)
      )
    )
      return null;
  }
  return candidates;
}
/* A parent of one heteroatom (P-73.1.1.1), with every other atom in substituents. */
function mononuclearParent(view, center, containing) {
  if (!containsAll([center], containing)) return null;
  const skeleton = carbonSkeleton(view, [center]),
    // The rings are all substituents (trifenilfosfânio).
    { ringAtoms } = perceiveRings(new Set(view.heavy), view.adj),
    sideRings = [...ringAtoms].filter(atom => atom !== center);
  return {
    ties: 1,
    skeleton: { allCs: [center], ...skeleton },
    hetero: null,
    mononuclear: bondingSymbol(center, view.adj, view.atoms),
    ringAtoms: new Set(),
    ringCore: [],
    isCycle: false,
    aromatic: false,
    assembly: null,
    fused: null,
    system: null,
    sideRingCore: sideRings.length ? sideRings : null,
    parentPath: [center],
    pathCs: [center]
  };
}
export function parentHydride(parent) {
  return {
    type: parent.phane
      ? 'phane'
      : parent.fused
        ? 'fused'
        : parent.system
          ? 'system'
          : parent.assembly
            ? 'assembly'
            : !parent.isCycle
              ? 'chain'
              : parent.hetero
                ? 'heteromonocycle'
                : parent.aromatic
                  ? 'benzene'
                  : 'monocycle',
    atoms: parent.parentPath,
    cyclic: parent.isCycle,
    aromatic: parent.aromatic,
    hetero: parent.hetero,
    chainElements: parent.heteroChain ? heteroChainNamed(parent.heteroChain).elements : null,
    assembly: parent.assembly ?? null,
    fused: parent.fused ?? null,
    system: parent.system ?? null,
    phane: parent.phane ?? null
  };
}
export function hydrideLocant(hydride, k) {
  if (hydride.type === 'phane') return hydride.phane.locants[k];
  if (hydride.type === 'fused') return hydride.fused.template.locants[k];
  if (hydride.type !== 'assembly') return k + 1;
  // P-28.2.1, P-28.3.1: the locant of the position in its component, primed or composite.
  const { units } = hydride.assembly,
    size = units[0].size;
  return assemblyLocant(units.length, Math.floor(k / size), units[0].locantOf(k % size));
}
/* Whether a double bond between positions k and j may need a descriptor in a ring of fewer than eight members: one of a von
   Baeyer or spiro system (P-93.5.2.3, P-93.5.3.3), or of a hydrogenated ring of a cyclophane of more than seven
   nodes (P-93.5.5.3). */
const MOST_NODES_WITHOUT_DESCRIPTORS = 7;
export function namesSmallRingDoubles(hydride, k, j) {
  if (hydride.type === 'system') return true;
  if (hydride.type === 'fused') return isEndingBond(hydride.fused.template, k, j);
  return (
    hydride.type === 'phane' &&
    hydride.phane.skeleton.type !== 'linear' &&
    hydride.phane.places.length > MOST_NODES_WITHOUT_DESCRIPTORS &&
    Math.abs(j - k) === 1 &&
    phaneAmplificantAt(hydride.phane, k, j)?.saturated.length > 0
  );
}
const phaneAmplificantAt = ({ places }, k, j) =>
  places.find(({ start, size }) => [k, j].every(at => at >= start && at < start + size))?.unit;
/* The locant of the skeletal bond between positions k and j (0-based): that of its first
   position (a ring's closing bond n–1 has locant n), or a compound locant in a ring system
   (P-31.1.4.2.4: 1(8)). */
export function hydrideBondLocant(hydride, k, j) {
  if (hydride.type === 'phane') return phaneBondLocant(hydride.phane, k, j);
  if (hydride.type === 'system') return ringSystemBondLocant(k + 1, j + 1);
  const { type, size } = hydride.assembly?.units[0] ?? {};
  // Of a fused or von Baeyer component, or the bond that joins two components (P-31.1.7.2).
  return hydride.type === 'fused' || type === 'system' || Math.floor(k / size) !== Math.floor(j / size)
    ? componentBondLocant(hydrideLocant(hydride, k), hydrideLocant(hydride, j))
    : hydrideLocant(hydride, k);
}
/* The place of the descriptor of the double bond between positions k and j (P-93.5.2.3): {loc}, the locant of the bond,
   or {loc, to} when it is a compound one, 11(18) in a ring system, 1(1′) between two rings (P-93.5.1.4.2.1). */
export function doubleBondPlace(hydride, k, j) {
  if (!['system', 'fused', 'assembly', 'phane'].includes(hydride.type))
    return { loc: hydrideLocant(hydride, k) };
  const [loc, to] = [k, j].map(at => hydrideLocant(hydride, at)).sort((a, b) => a - b);
  return hydrideBondLocant(hydride, k, j) === loc ? { loc } : { loc, to };
}
/* The skeletal bonds as pairs of positions; the locant of a bond is that of its first position
   (a ring's closing bond n–1 has locant n). */
export function hydrideBonds(hydride) {
  const size = hydride.atoms.length,
    ring = (start, length) =>
      Array.from({ length }, (_, k) => [start + k, start + ((k + 1) % length)]).slice(
        0,
        length > 2 ? length : 1
      );
  if (hydride.type === 'fused') return hydride.fused.template.bonds;
  if (hydride.type === 'system') return hydride.system.bonds;
  if (hydride.type === 'phane') return hydride.phane.bonds;
  if (hydride.type === 'chain') return Array.from({ length: Math.max(0, size - 1) }, (_, k) => [k, k + 1]);
  if (hydride.type === 'assembly') {
    const { units, junctions } = hydride.assembly,
      size = units[0].size;
    return [
      ...units.flatMap((_, place) => units[0].bonds.map(([a, b]) => [place * size + a, place * size + b])),
      ...junctions.map(pair => pair.map(end => hydride.atoms.indexOf(end.atom)))
    ];
  }
  return ring(0, size);
}
const PARENT_NUMBERINGS = Object.freeze({
  // P-44.4.1.3.2, P-68.4.3.2: atoms with nonstandard bonding numbers fix the direction of a chain of
  // heteroatoms, whose name has their locants (1λ⁶,2λ⁴-disselano).
  chain: (atoms, { chainElements }) => {
    const reversed = atoms.slice().reverse();
    return chainElements?.some((symbol, k) => symbol !== chainElements.at(-1 - k))
      ? [atoms]
      : [atoms, reversed];
  },
  monocycle: atoms => ringNumberings(atoms),
  // P-14.4 (a, b): a heteromonocycle keeps its Hantzsch–Widman numbering (heteroatoms), then the
  // lowest locants for indicated hydrogen; the other criteria choose among the numberings left.
  heteromonocycle: (atoms, { hetero }) => {
    const keyed = ringNumberings(atoms).map(path => ({
      path,
      key: heteromonocycleNumberingKey(
        path.map(atom => hetero.elementOf.get(atom)),
        path.map(atom => hetero.indicated.has(atom))
      )
    }));
    const best = keyed.reduce((low, item) => (compareNumberingKeys(item.key, low.key) < 0 ? item : low)).key;
    return keyed.filter(item => !compareNumberingKeys(item.key, best)).map(item => item.path);
  },
  benzene: atoms => ringNumberings(atoms),
  // P-25.3.3: a fused system keeps the numbering of its template; the numberings it admits are
  // the isomorphisms of the system onto the template (its symmetry).
  fused: (atoms, hydride) => hydride.fused.numberings,
  // P-23.2.5, P-23.3.2, P-24.2, P-24.2.4: a von Baeyer or spiro system keeps the numbering its
  // descriptor and heteroatoms fix; the numberings left are those of its symmetry.
  system: (atoms, hydride) => hydride.system.numberings,
  // P-26.4: a phane, by its own rules (phanes.js).
  phane: (atoms, hydride) => hydride.phane.numberings,
  // P-28.2.1, P-28.3.1: each component keeps a numbering of its own; then the junction atoms
  // get the lowest locants, then indicated hydrogen (ring-assemblies.js).
  assembly: (atoms, { assembly }) =>
    assemblyNumberings({
      units: assembly.units,
      junctions: assembly.junctions,
      locantOf: assembly.units[0].locantOf,
      indicatedAtoms: assembly.indicatedAtoms,
      replacedAtoms: assembly.replacedAtoms
    })
});
function ringNumberings(atoms) {
  const size = atoms.length,
    numberings = [];
  for (let first = 0; first < size; first++)
    for (const direction of [1, -1])
      numberings.push(
        Array.from({ length: size }, (_, j) => atoms[(first + direction * j + size * 2) % size])
      );
  return numberings;
}
/* The criteria of the numbering that belong to the parent hydride itself and tell apart candidate
   parents that tie (P-28.6: of the unbranched ring assemblies of a branched one, the one with the
   lowest junction locants, then indicated hydrogen): a numbering key (compareNumberingKeys), empty
   for other parents. */
export function hydrideNumberingKey(hydride) {
  if (hydride.type !== 'assembly') return [];
  const { junctions, indicatedAtoms } = hydride.assembly,
    locant = atom => hydrideLocant(hydride, hydride.atoms.indexOf(atom)),
    size = hydride.assembly.units[0].size,
    place = atom => Math.floor(hydride.atoms.indexOf(atom) / size),
    cited = junctions
      .map(pair => pair.slice().sort((a, b) => place(a.atom) - place(b.atom)))
      .sort((a, b) => place(a[0].atom) - place(b[0].atom))
      .flatMap(pair => pair.map(end => locant(end.atom)));
  return [
    [...cited].sort((a, b) => a - b),
    cited,
    ...replacementKey(
      [...hydride.assembly.replacedAtoms.values()],
      [...hydride.assembly.replacedAtoms.keys()].map(locant)
    ),
    [...indicatedAtoms].map(locant).sort((a, b) => a - b)
  ];
}
export function parentNumberings(hydride) {
  return PARENT_NUMBERINGS[hydride.type](hydride.atoms, hydride);
}
/* The connected trees of a set of carbons, as sets. */
function treesOf(carbons, cadj) {
  const set = new Set(carbons),
    seen = new Set(),
    trees = [];
  for (const start of carbons) {
    if (seen.has(start)) continue;
    const tree = new Set([start]),
      todo = [start];
    seen.add(start);
    for (let p = 0; p < todo.length; p++)
      for (const edge of cadj.get(todo[p]))
        if (set.has(edge.i) && !seen.has(edge.i)) {
          seen.add(edge.i);
          tree.add(edge.i);
          todo.push(edge.i);
        }
    trees.push(tree);
  }
  return trees;
}
