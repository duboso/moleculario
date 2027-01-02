import { heteroChainPaths } from './hetero-chains.js';
import { CHALCOGENS, EL } from '../elements.js';
import { ACYL_HALIDE_CLASSES } from './acyl-halide-groups.js';
import { CARBONIC_CLASSES } from './carbonic-centers.js';
import { bondingSymbol, lambdaPrefixKey } from './bonding-numbers.js';
import { mononuclearParentStem } from './lexicon.js';
import { rethrowUnlessRefusal } from './errors.js';
import {
  cipDoubleDescriptor,
  ringSystemDoubleDescriptor,
  cipGraphContext,
  cipTetraDescriptor,
  doubleBondsLeaving,
  hasEquivalentTetrahedralLigands
} from './cip.js';
import { IUPAC_MAX_NAMED_ATOMS, IUPAC_MAX_STEM_LENGTH } from './lexicon.js';
import { compareNamesAlphanumerically, containsPrefixKind, withYlideneDescriptor } from './name-tree.js';
import { withoutDescriptors } from './stereodescriptors.js';
import {
  chooseParentNumbering,
  createOrientationScorer,
  namesHydrogenation,
  ringHydrogenation,
  unsaturationLocants
} from './numbering.js';
import { describeParent } from './parent-description.js';
import { templateOfStructure } from './fused-rings.js';
import { createNameAccount, describeSuffix, markPrincipalGroups } from './suffix-description.js';
import { compareNumberingKeys, configurationKey, constitutionKey } from './locants.js';
import {
  hydrideBonds,
  hydrideLocant,
  hydrideNumberingKey,
  doubleBondPlace,
  namesSmallRingDoubles,
  parentHydride,
  selectParentChain,
  replacementChainParents,
  selectParentSkeleton
} from './parent-hydride.js';
import { createMoleculeView, fragmentLocalization } from './molecule-view.js';
import {
  hasNitrogenChain,
  collectConnectedAtoms,
  fragmentStereodescriptors,
  stereodescriptorsOf,
  isCarboxyCarbon,
  isDoubleChalcogen
} from './perception.js';
import {
  expressPrincipalGroupOnParent,
  needsReplacementChain,
  acidCentersJoinChains,
  principalHeteroatoms,
  selectPrincipalCharacteristicGroup
} from './principal-group.js';
import { countsAcidCenters, readChainSkeletons, setPrincipalHeteroatoms } from './replacement-chains.js';
import { renderSubstitutiveName } from './render.js';
import { phosphorusParentKind } from './phosphorus-acids.js';
import { anionicGroupAtoms } from './substituents.js';
import { classRank, suffixForm } from './suffixes.js';
import { createIUPACCoverageLedger, namedGraphsEquivalent } from './verification.js';
import { perceiveCharacteristicGroups } from './characteristic-groups.js';
import { createPrefixLabeler } from './prefix-labeler.js';
/* Substitutive nomenclature (P-15.1), in stages:
     perception      characteristic groups present (perception.js)
     P-41            principal characteristic group (principal-group.js)
     P-44            parent hydride: carbon component, ring or chain (parent-hydride.js)
     P-31            numbering of the parent (numbering.js)
     description     parent, suffix, prefixes and stereodescriptors, with every atom and bond
                     accounted for (below)
     rendering       the written name (render.js) */
export function nameSubstitutive(view, namer) {
  const analysis = analyzeCharacteristicGroups(view);
  if (!analysis) return null;
  // P-15.3: several phosphorus acids of the senior class make a multiplicative name (ácido
  // metilenobis(fosfônico)); one that has none, as their esters, is not provided.
  const { kind, centers } = analysis.principal;
  if (phosphorusParentKind(kind) && centers.length > 1) return null;
  const description = describeSubstitutiveStructure(view, analysis, namer);
  if (!description) return null;
  if (description.suffix.esterLocants && organylPlacementIsFree(view, description, namer))
    description.suffix.esterLocants = false;
  return renderSubstitutiveName(description);
}
/* P-65.1.7, P-66.1.1.4.4: the name of an acid or amide whose suffix is the group at `carbon`, the one
   an acyl or acylamino prefix is formed from; its other groups are prefixes, even those that would
   be the principal one of the acid or amide itself (2-(2-aminoacetamido)acetamida,
   3-carboxipropanamida). Undefined when the general rules already choose that group, or when it is
   of another class. */
export function nameSuffixedAt(view, carbon, namer) {
  const description = describeSuffixedAt(view, carbon, namer, { chosen: false });
  return description && renderSubstitutiveName(description);
}
/* The description of the compound of an acyl, acylamino or acylhydrazido group: the acid, amide or hydrazide whose
   suffix is the group of the atom `center`; null when it has none. */
export function describeCompoundOfGroup(view, center, namer) {
  const suffixed = center === null ? undefined : describeSuffixedAt(view, center, namer);
  if (suffixed !== undefined) return suffixed;
  const analysis = analyzeCharacteristicGroups(view);
  if (!analysis) return null;
  const { groups, principal } = analysis,
    [own, ...others] = principal.centers,
    oxoacid = groups.oxoacidGroups.find(group => group.sulfur === center);
  return (center === null || own === (oxoacid ? oxoacid.center : center)) && !others.length
    ? describeSubstitutiveStructure(view, analysis, namer)
    : null;
}
/* Its description; with `chosen`, also when the general rules choose that group. */
function describeSuffixedAt(view, carbon, namer, { chosen: evenChosen = true } = {}) {
  const analysis = analyzeCharacteristicGroups(view),
    group = analysis?.groups.carbonyls.find(item => item.c === carbon && (item.isAcid || item.isAmide)),
    // P-73.1.2.1: the amidine or guanidine whose cation is senior to the other groups.
    amidine = analysis?.groups.nitrogenAnalogues.find(
      item => item.center === carbon && ['guanidine', 'imidamide'].includes(item.kind)
    );
  // P-66.1.1.4.4: the sulfonamide of a sulfonamido group beside an amide, 4-acetamidobenzenossulfonamido.
  const sulfonamide = analysis?.groups.oxoacidGroups.find(
    item => item.sulfur === carbon && ['sulfonamide', 'sulfinamide'].includes(item.kind)
  );
  if (!(group ?? amidine ?? sulfonamide) || group?.charge) return undefined;
  // -CO-COOH and its analogues have prefixes of their own (oxalicPrefix); the others are not provided.
  if (view.adj[carbon].some(edge => isCarboxyCarbon(edge.i, view.adj, view.atoms))) return null;
  const kind = (amidine ?? sulfonamide)?.kind ?? (group.isAcid ? 'acid' : 'amide') + group.replacement,
    { groups, principal } = analysis;
  if (principal.kind === kind && principal.centers.length === 1 && principal.centers[0] === carbon)
    return evenChosen ? describeSubstitutiveStructure(view, analysis, namer) : undefined;
  const chosen = {
    ...principal,
    kind,
    centers: [sulfonamide?.center ?? carbon],
    attachedGroups: [],
    amineGroups: [],
    esters: [],
    formsPrefix: true
  };
  setPrincipalHeteroatoms(
    view.atoms,
    principalHeteroatoms(view, groups, chosen),
    acidCentersJoinChains(chosen)
  );
  return describeSubstitutiveStructure(view, { groups, principal: chosen }, namer);
}
/* The name of a structure by the suffix of the amine, imine, amide or nitrile of the nitrogen atom `nitrogen`, the
   other groups as prefixes, or as a diazene: that of its radical (P-71.3.2) or of its oxide is made from it. Null
   when it has none. */
export function nameSuffixedAtNitrogen(view, nitrogen, namer) {
  const analysis = analyzeCharacteristicGroups(view);
  if (!analysis) return null;
  const { groups, principal } = analysis,
    amine = groups.amineGroups.find(group => group.nitrogen === nitrogen && !group.charge && !group.oxide),
    imine = groups.imines.find(group => group.n === nitrogen && !group.charge),
    nitrile = groups.nitriles.find(group => group.ns.includes(nitrogen) && !group.charge),
    amide = groups.carbonyls.find(group => group.isAmide && group.nSingle.includes(nitrogen)),
    analogue = [...groups.nitrogenAnalogues, ...groups.oxoacidGroups].find(
      group => /amide$/i.test(group.kind ?? '') && group.nitrogens.includes(nitrogen)
    ),
    [kind, centers] = amide
      ? ['amide' + amide.replacement, [amide.c]]
      : analogue
        ? [analogue.kind, [analogue.center]]
        : amine
          ? ['amine', amine.roots]
          : imine
            ? ['imine', [imine.c]]
            : nitrile
              ? ['nitrile', [nitrile.c]]
              : [null, []];
  // P-68.3.1.3.3: a diazene is the parent hydride itself.
  const isDiazene = view.adj[nitrogen].some(edge => edge.o === 2 && view.atoms[edge.i].el === 'N');
  if (!kind && !isDiazene) return null;
  const chosen = {
    ...principal,
    kind,
    centers,
    attachedGroups: [],
    amineGroups: kind === 'amine' ? [amine] : [],
    esters: [],
    formsPrefix: true
  };
  setPrincipalHeteroatoms(
    view.atoms,
    principalHeteroatoms(view, groups, chosen),
    acidCentersJoinChains(chosen)
  );
  const description = describeSubstitutiveStructure(
    view,
    { groups, principal: chosen },
    namer,
    [],
    kind ? {} : { containing: [nitrogen] }
  );
  return description && renderSubstitutiveName(description);
}
/* P-51.1.3, P-51.1.4, P-51.4.1.1: the substitutive name of a structure whose parent hydride is a chain
   named by skeletal replacement, preferred to the multiplicative ones; null when that parent cannot
   be described, undefined when the parent is another. */
export function nameReplacementChain(view, namer) {
  const analysis = analyzeCharacteristicGroups(view);
  return analysis && hasReplacementChainParent(view, analysis) ? nameSubstitutive(view, namer) : undefined;
}
/* Whether the parent hydride chosen for a structure is a chain named by skeletal replacement. */
function hasReplacementChainParent(view, { groups, principal }) {
  if (!replacementChainParents(view, groups, principal).length) return false;
  return Boolean(selectParentSkeleton(view, groups, { ...principal })?.system?.acyclic);
}
/* P-51.4.1.1: whether a name leaves out a chain that is to be named by skeletal replacement. */
export function omitsReplacementChain(view, name) {
  if (!countsAcidCenters()) return false;
  const analysis = analyzeCharacteristicGroups(view);
  if (!analysis || readChainSkeletons(name).length) return false;
  const { groups, principal } = analysis;
  return (
    needsReplacementChain(view, groups, principal, false) ||
    // A chain that ends in a phosphono group, or with the nitrogen of an amine, is the parent only when none bears
    // more of the principal groups (P-44.1.1).
    (needsReplacementChain(view, groups, principal, true) && hasReplacementChainParent(view, analysis))
  );
}
/* P-65.6.3.3.2: whether the locants of the organyl groups of an ester can be left out: every way
   of placing the groups on the acid groups names this same structure (ethyl methyl
   butanedioate, but 1-ethyl 4-methyl 2-methylbutanedioate). */
function organylPlacementIsFree(view, description, namer) {
  const { esterOrganyls } = description.suffix,
    locants = esterOrganyls.map(entry => entry.loc);
  for (const order of distinctPermutations(esterOrganyls.map(entry => entry.prefix))) {
    const placed = order.map((prefix, k) => ({ loc: locants[k], prefix })),
      name = renderSubstitutiveName({
        ...description,
        suffix: { ...description.suffix, esterOrganyls: placed }
      });
    let graph = null;
    try {
      graph = name && namer.parseName(name);
    } catch (error) {
      rethrowUnlessRefusal(error);
    }
    if (!graph || !namedGraphsEquivalent(view.input, graph)) return false;
  }
  return true;
}
function distinctPermutations(items) {
  if (items.length <= 1) return [items];
  const seen = new Set(),
    result = [];
  items.forEach((item, k) => {
    if (seen.has(item)) return;
    seen.add(item);
    for (const rest of distinctPermutations([...items.slice(0, k), ...items.slice(k + 1)]))
      result.push([item, ...rest]);
  });
  return result;
}
/* Perception and P-41: the characteristic groups and the principal one, or null. */
export function analyzeCharacteristicGroups(view) {
  // A carbon skeleton is needed, except for hydrazine and the longer chains of nitrogen themselves (P-68.3.1.2.1).
  // So are the acids of phosphorus themselves (P-67.1.1), functional parents.
  if (view.carbons.length > IUPAC_MAX_NAMED_ATOMS) return null;
  const groups = perceiveCharacteristicGroups(view);
  const isParentAtom = atom => mononuclearParentStem(bondingSymbol(atom, view.adj, view.atoms));
  if (
    !view.carbons.length &&
    !hasNitrogenChain(view) &&
    !view.heavy.some(isParentAtom) &&
    !groups.phosphorusAcids.length &&
    // P-68.4.1.1: trissulfano, ditioxano.
    !heteroChainPaths(view.atoms, view.adj).length
  )
    return null;
  const principal = selectPrincipalCharacteristicGroup(view, groups);
  if (!principal) return null;
  setPrincipalHeteroatoms(
    view.atoms,
    principalHeteroatoms(view, groups, principal),
    acidCentersJoinChains(principal)
  );
  return { groups, principal };
}
/* A carbonyl carbon atom with an acylsulfanyl group or its Se or Te analogue, or with the oxygen atom of an acid of
   another element ([(acetiloxi)sulfonil]metanossulfônico). */
const isThioanhydrideCarbon = (carbon, adj, atoms) =>
  adj[carbon].some(
    edge =>
      edge.o === 1 &&
      CHALCOGENS.includes(atoms[edge.i].el) &&
      adj[edge.i].some(
        x =>
          x.i !== carbon &&
          (atoms[edge.i].el !== 'O' || atoms[x.i].el !== 'C') &&
          adj[x.i].some(y => isDoubleChalcogen(y, adj, atoms))
      )
  );
/* P-44, P-31 and the description: the parent, its numbering, and the name's description.
   attachments: atoms with a free valence (the units and central group of a multiplicative name,
   multiplicative.js); they must lie on the parent, and the description then gives their locants
   in the same order (attachmentLocants). */
export function describeSubstitutiveStructure(
  view,
  { groups, principal },
  namer,
  attachments = [],
  { containing = null } = {}
) {
  // P-45.5: of candidate parents still tied, the name first in alphanumerical order. Identical
  // names on ring parents are identical units, named by multiplicative nomenclature (P-15.3).
  let best = null,
    identical = false;
  for (const { parent, labeler, attempt, stereoKey } of selectNumberedParents(
    view,
    groups,
    principal,
    namer,
    attachments,
    containing
  )) {
    const description = describeSubstitutiveName(view, groups, attempt, parent, labeler, namer),
      name = description && renderSubstitutiveName(description);
    if (!name) continue;
    // A free valence is on the parent or on the nitrogen of a suffix group (P-15.3.2.2).
    if (
      attachments.some(
        atom => !parent.parentPath.includes(atom) && !description.suffix.nitrogenLocants.has(atom)
      )
    )
      continue;
    const comparison = best
      ? compareOrganylSeniority(description, best.description) ||
        compareNamesAlphanumerically(withoutDescriptors(name), withoutDescriptors(best.name)) ||
        compareNumberingKeys(stereoKey, best.stereoKey) ||
        compareNamesAlphanumerically(name, best.name)
      : -1;
    if (comparison < 0) [best, identical] = [{ parent, attempt, description, name, stereoKey }, false];
    // The same name on a parent that shares atoms with the best one is the same parent numbered
    // otherwise (the branches of a symmetric ring assembly, P-28.6), not an identical unit; nor
    // is one that shares a nitrogen atom of its suffix group, which no central group can join
    // (P-66.1.2, P-66.3.3.3: N-benzoilbenzamida, N′-benzoilbenzo-hidrazida).
    else if (
      comparison === 0 &&
      !parent.parentPath.some(atom => best.parent.parentPath.includes(atom)) &&
      ![...description.suffix.nitrogenLocants.keys()].some(atom =>
        best.description.suffix.nitrogenLocants.has(atom)
      )
    )
      identical = true;
  }
  if (!best || (identical && best.parent.isCycle)) return null;
  Object.assign(principal, best.attempt);
  const { parent, description } = best;
  if (!attachments.length) return description;
  const hydride = parentHydride(parent);
  return {
    ...description,
    attachmentLocants: attachments.map(atom =>
      parent.parentPath.includes(atom)
        ? hydrideLocant(hydride, parent.parentPath.indexOf(atom))
        : description.suffix.nitrogenLocants.get(atom)
    ),
    // The locant of each atom of the parent hydride, for descriptors computed outside the
    // fragment (multiplicative.js).
    parentLocants: new Map(parent.parentPath.map((atom, k) => [atom, hydrideLocant(hydride, k)]))
  };
}
/* P-65.6.3.3.4.2: between esters of the same acid, the alcohol component cited as the organyl
   group is the senior one, by the criteria of the parent hydride (P-44): a ring before a chain, a
   nitrogenous heterocycle first, then the larger ring or the longer chain, then more
   substituents. Negative when `left` cites the senior organyl group. */
function compareOrganylSeniority(left, right) {
  const keys = description =>
    (description.suffix.esterOrganyls ?? [])
      .map(entry => organylSeniorityKey(entry.prefix))
      .sort((a, b) => compareSeniorityKeys(b, a));
  const [a, b] = [keys(left), keys(right)];
  for (let k = 0; k < Math.min(a.length, b.length); k++) {
    const difference = compareSeniorityKeys(b[k], a[k]);
    if (difference) return difference;
  }
  return 0;
}
/* Lexicographic comparison of two lists of numbers. */
function compareSeniorityKeys(a, b) {
  for (let k = 0; k < Math.max(a.length, b.length); k++) {
    const difference = (a[k] ?? 0) - (b[k] ?? 0);
    if (difference) return difference;
  }
  return 0;
}
function organylSeniorityKey(prefix) {
  const substituents = prefix.prefixes?.length ?? 0;
  switch (prefix.kind) {
    case 'heteroRing': {
      const { elements } = prefix.hetero;
      return [1, elements.includes('N') ? 1 : 0, elements.length, substituents];
    }
    case 'ring':
      return [1, 0, prefix.size, substituents];
    case 'ringAssembly':
      return [1, 0, prefix.size, substituents];
    case 'alkyl':
      return [0, 0, prefix.length, substituents];
    default:
      return [0, 0, 0, substituents];
  }
}
/* P-44 and P-31: the candidate parent hydrides and their numberings, with the prefix labeler of
   each ([{parent, labeler, attempt}], attempt being the principal group as expressed on that
   parent). Candidates that tie on the criteria of P-44 and P-45.2.1 are told apart by their
   numberings (P-45.2.2, P-45.2.3: lowest locants for the prefixes, then in order of citation);
   those still tied are all returned. */
function selectNumberedParents(view, groups, principal, namer, attachments = [], containing = null) {
  let best = [],
    ties = 1;
  for (let tieIndex = 0; tieIndex < ties; tieIndex++) {
    // allCenters: every principal group, before the parent keeps its own (prefix-labeler.js).
    const attempt = { ...principal, allCenters: principal.allCenters ?? principal.centers },
      parent = selectParentSkeleton(view, groups, attempt, { tieIndex, containing });
    if (!parent) continue;
    ties = parent.ties;
    const labeler = createPrefixLabeler(view, groups, attempt, parent, namer);
    const orientationScore = createOrientationScorer(view, attempt, parent, labeler, attachments);
    if (
      !parent.isCycle &&
      !parent.system &&
      !selectParentChain(parent, attempt, orientationScore, containing)
    )
      continue;
    if (!expressPrincipalGroupOnParent(view, groups, attempt, parent)) continue;
    // The limit on the length of a stem does not apply to a fused system, named by its template.
    if (!parent.fused && parent.parentPath.length > IUPAC_MAX_STEM_LENGTH) continue;
    chooseParentNumbering(parent, orientationScore);
    // The last members of the score, of the stereodescriptors, are compared after the names.
    const score = orientationScore(parent.parentPath),
      key = [
        ...hydrideNumberingKey(parentHydride(parent)),
        ...constitutionKey(score),
        ...lambdaPrefixKey(score.prefixNames ?? [])
      ],
      candidate = { parent, labeler, attempt, key, stereoKey: configurationKey(score) },
      comparison = best.length ? compareNumberingKeys(key, best[0].key) : -1;
    if (comparison < 0) best = [candidate];
    else if (comparison === 0) best.push(candidate);
  }
  return best;
}
/* The atoms of the parent hydride substitutive nomenclature chooses (P-44), one list for each chain
   that ties: a multiplicative name comes before the choice among them by their prefixes (P-45.1.1,
   P-45.2). null without a parent. */
export function substitutiveParentAtoms(view, { groups, principal }, namer) {
  const candidates = [];
  let ties = 1;
  for (let tieIndex = 0; tieIndex < ties; tieIndex++) {
    const attempt = { ...principal },
      parent = selectParentSkeleton(view, groups, attempt, { tieIndex, beforePrefixes: true });
    if (!parent) continue;
    ties = parent.ties ?? 1;
    const labeler = createPrefixLabeler(view, groups, attempt, parent, namer),
      orientationScore = createOrientationScorer(view, attempt, parent, labeler);
    if (!parent.isCycle && !parent.system && !selectParentChain(parent, attempt, orientationScore)) continue;
    candidates.push({ parent, orientationScore });
  }
  const pathsOf = ({ parent }) => parent.equalPaths ?? [parent.parentPath];
  // The numbering of a large ring system takes long, and only tells several parents apart.
  if (candidates.length < 2) return candidates.length ? pathsOf(candidates[0]) : null;
  // P-44.4.1: those with the principal groups and the multiple bonds at the lowest locants.
  const keyed = candidates
    .map(candidate => {
      const { parent, orientationScore } = candidate;
      chooseParentNumbering(parent, orientationScore);
      const key = [
        ...hydrideNumberingKey(parentHydride(parent)),
        ...orientationScore.ofHydride(parent.parentPath)
      ];
      return { candidate, key };
    })
    .sort((a, b) => compareNumberingKeys(a.key, b.key));
  return keyed
    .filter(({ key }) => !compareNumberingKeys(key, keyed[0].key))
    .flatMap(({ candidate }) => pathsOf(candidate));
}
/* The description of a substitutive name, independent of its spelling:
     parent   {length, cyclic, aromatic, doubles, triples,   (locants of multiple bonds)
               hetero}  heteromonocycle: {elements (by locant), indicated (locants), mancude}
     suffix   {kind, locants, nitrogenPrefixes}  nitrogenPrefixes: [{loc: 'N', 'N′', 'N1'…, prefix}]
     prefixes [{loc, prefix}], prefix trees (name-tree.js)
     stereo   [{loc, kind}]  CIP descriptors on the parent
   Every atom and bond must be represented by the parent, the suffix or a prefix (coverage
   ledger); otherwise null. */
function describeSubstitutiveName(view, groups, principal, parent, labeler, namer) {
  const { kind } = principal;
  // Acyl halides are named by functional class nomenclature, from their acyl group (P-65.5.1;
  // nameAcylHalide), not as a suffix; carbonic acids are functional parents (carbonic-acids.js).
  if ([...ACYL_HALIDE_CLASSES, ...CARBONIC_CLASSES, 'polycarbonicAmide'].includes(kind)) return null;
  const { atoms, adj, edges } = view,
    { parentPath } = parent,
    coverage = createIUPACCoverageLedger(atoms, edges, adj),
    hydride = parentHydride(parent),
    bondPairs = hydrideBonds(hydride),
    locant = k => hydrideLocant(hydride, k),
    positions = new Map(parentPath.map((atom, k) => [atom, locant(k)]));
  // A partially hydrogenated heteromonocycle and a fused system name their hydrogenation by
  // indicated hydrogen, added hydrogen and hydro prefixes (P-31.2, P-14.7).
  const namedHydrogenation = namesHydrogenation(parent),
    hydrogenation = namedHydrogenation ? ringHydrogenation(view, principal, parent, parentPath) : null;
  if (namedHydrogenation && !hydrogenation) return null;
  if (parent.fused && !templateOfStructure(parent.fused.template, parentPath, atoms)) return null;
  for (const atom of parentPath) if (!coverage.markAtom(atom)) return null;
  for (const [k, j] of bondPairs) if (!coverage.markBond(parentPath[k], parentPath[j])) return null;
  const tetrahedral = tetrahedralDescriptors(view, positions),
    multipleBonds = tetrahedral && unsaturationLocants(parent, hydride);
  if (!multipleBonds) return null;
  // P-52.2.4.3: an unsaturated ortho-fused system has a fusion name, but fusion perception does not
  // admit a charged skeletal atom; its von Baeyer name would not be the PIN.
  if (
    suffixForm(kind)?.skeletal &&
    parent.system &&
    !parent.system.acyclic &&
    (multipleBonds.doubles.length || multipleBonds.triples.length)
  )
    return null;
  if (hasUnnamedCarbonyl(view, groups, principal, parent)) return null;
  const account = createNameAccount(view, principal, positions, coverage, namer);
  if (!markPrincipalGroups(account, groups)) return null;
  const prefixes = describeSubstituents(account, parentPath, labeler);
  if (!prefixes || !account.isComplete()) return null;
  const stereo = parentStereodescriptors(account, hydride, parentPath, bondPairs, tetrahedral);
  if (!stereo) return null;
  return {
    parent: describeParent(parent, multipleBonds, locant, hydrogenation, view),
    suffix: describeSuffix(account, groups),
    prefixes,
    stereo
  };
}
/* The descriptors of the stereocenters of the parent, [{loc, kind}]; null when a center has none. */
function tetrahedralDescriptors({ atoms, cipGraph, citesStereo }, positions) {
  const tetraDescriptors = [];
  for (let i = 0; i < atoms.length; i++)
    if (atoms[i].stereo) {
      let descriptor;
      try {
        descriptor = cipTetraDescriptor(cipGraphContext(cipGraph), i);
      } catch (error) {
        rethrowUnlessRefusal(error);
        return null;
      }
      if (!descriptor) {
        if (hasEquivalentTetrahedralLigands(cipGraph, i)) continue;
        return null;
      }
      // A center outside the parent is described in its substituent prefix (P-93.5); the
      // read-back check confirms that every center was described.
      if (positions.has(i)) tetraDescriptors.push({ loc: positions.get(i), kind: descriptor });
    }
  // The atoms of a fragment have no marks: their descriptors are those of the whole molecule.
  if (citesStereo)
    for (const [i, loc] of positions) {
      const kind = stereodescriptorsOf(atoms).tetra(i);
      if (kind === undefined) return null;
      if (kind) tetraDescriptors.push({ loc, kind });
    }
  return tetraDescriptors;
}
const isSeniorToHalides = kind => {
  const rank = classRank(suffixForm(kind)?.class ?? kind);
  return rank >= 0 && rank < classRank('acidHalide');
};
/* Whether a carbonyl group is of no class that a suffix or a prefix expresses. */
function hasUnnamedCarbonyl({ atoms, adj }, groups, principal, { mononuclear, system, parentPath }) {
  return groups.carbonyls.some(
    d =>
      !d.isAcid &&
      !d.isPeroxyAcid &&
      !d.peroxyEster &&
      !principal.esters?.some(link => link.carbonyl === d.c) &&
      !d.isEster &&
      !d.isAmide &&
      !d.isHydrazide &&
      !d.isAldehyde &&
      !d.isKetone &&
      !d.isAcidHalide &&
      // P-65.5.4: with a pseudohalogen group, 4-carbonazidoilbenzoico.
      !groups.acylHalides.some(halide => halide.center === d.c) &&
      !d.isUrea &&
      // P-65.7.6.4.2: a thioanhydride below the principal group (5-(acetilsulfanil)-5-oxopentanoico).
      !isThioanhydrideCarbon(d.c, adj, atoms) &&
      // P-65.1.5.3: a peroxy acid with other chalcogen atoms, 4-oxo-4-(sulfaniloxi)butanoico.
      !groups.nitrogenAnalogues.some(group => group.center === d.c && group.kind) &&
      // P-65.2.1.6: carboxiamino, (metoxicarbonil)oxi, carbamoiloxi.
      !groups.carbonicAcids.some(group => group.center === d.c) &&
      // P-65.2.1.5: (carbonocloridoil)amino, beside a class senior to the halide of carbamic acid.
      !(isSeniorToHalides(principal.kind) && d.halides.length === 1 && d.nSingle.length === 1) &&
      // P-73.1.2.1: an acyl group on a mononuclear cation (benzoildi(metil)sulfânio).
      !(mononuclear && adj[d.c].some(edge => edge.i === parentPath[0])) &&
      // P-51.1.3: a carbon atom of a chain named by skeletal replacement, whose oxygen is a prefix below a senior class
      // (3-oxo-…-2-tia…-2-io).
      !(
        (principal.charge !== 0 || isSeniorToHalides(principal.kind)) &&
        system?.acyclic &&
        parentPath.includes(d.c)
      )
  );
}
/* The substituents of the parent, [{loc, prefix}], marked in the account; null when one has no name. */
function describeSubstituents(account, parentPath, labeler) {
  const { view, principal, positions, coverage, consumed, namedAtoms, chargeExpressed } = account,
    { atoms, adj } = view,
    parentSet = new Set(parentPath),
    substituents = [];
  for (const atom of parentPath)
    for (const edge of adj[atom]) {
      if (atoms[edge.i].el === 'H' || positions.has(edge.i) || consumed.has(edge.i)) continue;
      const prefix = labeler.externalLabel(atom, edge, parentPath);
      if (!prefix) return null;
      const fragment = new Set(collectConnectedAtoms(edge.i, parentSet, adj, atoms));
      if (!coverage.markAttachedFragment(fragment, parentSet, atom, edge.i)) return null;
      // P-73.6: a cationic prefix (azanioil) expresses the charge of its cationic center, on an
      // anionic parent (P-74.1.3) or on the parent cation chosen by P-73.7 (principal-group.js).
      const cationic = principal.charge !== 0 && containsPrefixKind(prefix, 'cationyl'),
        // P-72.6: the anionic groups cited as prefixes beside the senior anion.
        anionic = principal.charge < 0 ? anionicGroupAtoms(fragment, adj, atoms) : new Set();
      for (const i of fragment) {
        namedAtoms.add(i);
        if ((cationic && atoms[i].q === 1) || anionic.has(i)) chargeExpressed.add(i);
      }
      substituents.push({ loc: positions.get(atom), prefix });
    }
  return substituents;
}
/* The stereodescriptors cited on the parent, [{loc, kind}]: those of its centers and of the double bonds in it and
   leaving it. Those of the groups on the suffix nitrogen atoms go into the groups; null when one cannot. */
function parentStereodescriptors(account, hydride, parentPath, bondPairs, tetrahedral) {
  const { positions, nitrogenGroups, groupCarbons } = account,
    { atoms, cipGraph, citesStereo } = account.view,
    locant = k => positions.get(parentPath[k]);
  const stereo = [...tetrahedral],
    // The bonds of a fragment have no marks: their descriptors are those of the whole molecule.
    source = citesStereo ? stereodescriptorsOf(atoms) : null,
    descriptorOf = bond => (source ? source.double(bond.a, bond.b) : cipDoubleDescriptor(context, bond)),
    doubleAt = (a, b) =>
      cipGraph.bonds.find(e => e.o === 2 && ((e.a === a && e.b === b) || (e.a === b && e.b === a))),
    doubles = bondPairs.flatMap(([k, next]) => {
      const bond = doubleAt(parentPath[k], parentPath[next]);
      return bond ? [{ k, next, bond }] : [];
    }),
    context = cipGraphContext(cipGraph),
    // Those of the small rings of a cyclophane, only beside another that needs its descriptor (P-31.2.3.3.4,
    // P-93.5.5.3).
    citesSmallRings = hydride.type !== 'phane' || doubles.some(({ bond }) => descriptorOf(bond));
  for (const { k, next, bond } of doubles) {
    const descriptor =
      citesSmallRings && namesSmallRingDoubles(hydride, k, next)
        ? source
          ? source.inSystem(bond.a, bond.b, parentPath)
          : ringSystemDoubleDescriptor(context, bond, parentPath)
        : descriptorOf(bond);
    if (descriptor) stereo.push({ ...doubleBondPlace(hydride, k, next), kind: descriptor });
  }
  // P-93.5.1.4.2.1 (a), P-93.4.2.1.3: a double bond that leaves the parent (ylidene groups, imines)
  // is cited with the locant of its parent atom.
  for (const { from, bond } of doubleBondsLeaving(cipGraph, parentPath)) {
    const descriptor = descriptorOf(bond);
    if (descriptor) stereo.push({ loc: locant(parentPath.indexOf(from)), kind: descriptor });
  }
  // P-93.4.2.1.3: that of an "-ilideno" group on a nitrogen atom of the suffix is cited before the name,
  // without a locant, when it is the only one ((E)-N'-benzilidenoaceto-hidrazida); else in the group.
  const onNitrogen = nitrogenGroups.flatMap(group => {
    const bond = cipGraph.bonds.find(
        ({ a, b, o }) =>
          o === 2 &&
          (a === group.nitrogen || b === group.nitrogen) &&
          ![a, b].some(i => i !== group.nitrogen && (positions.has(i) || groupCarbons.includes(i)))
      ),
      descriptor = bond && cipDoubleDescriptor(cipGraphContext(cipGraph), bond);
    return descriptor ? [{ group, descriptor }] : [];
  });
  if (onNitrogen.length === 1 && !stereo.length) stereo.push({ loc: null, kind: onNitrogen[0].descriptor });
  else
    for (const { group, descriptor } of onNitrogen) {
      group.prefixes = group.prefixes.map(prefix => withYlideneDescriptor(prefix, descriptor));
      if (group.prefixes.some(prefix => !prefix)) return null;
    }
  // That of a suffix with C=N attached to the parent is cited so too: (Z)-N′-hidroxibenzenocarboximidamida.
  const onSuffix = cipGraph.bonds.flatMap(bond => {
    const carbon = [bond.a, bond.b].find(i => groupCarbons.includes(i) && !positions.has(i)),
      nitrogen = nitrogenGroups.some(group => [bond.a, bond.b].includes(group.nitrogen));
    return (
      (bond.o === 2 &&
        carbon !== undefined &&
        nitrogen &&
        cipDoubleDescriptor(cipGraphContext(cipGraph), bond)) ||
      []
    );
  });
  if (onSuffix.length) {
    if (onSuffix.length > 1 || stereo.length || onNitrogen.length) return null;
    stereo.push({ loc: null, kind: onSuffix[0] });
  }
  stereo.sort((a, b) => a.loc - b.loc || a.kind.localeCompare(b.kind));
  return stereo;
}
/* ---------------------------------------------------------------- fragments */

/* A structure of some atoms of the molecule, with the bonds among them; the hydrogen of each
   cut bond is implied. map: molecule index → fragment index. */
function fragmentOf(atomIndices, view) {
  const { atoms, adj, hydrogenCount } = view,
    map = new Map(atomIndices.map((old, i) => [old, i])),
    fragment = {
      atoms: atomIndices.map((old, i) => ({
        el: atoms[old].el,
        q: atoms[old].q || 0,
        id: i,
        x: 0,
        y: 0,
        stereo: null
      })),
      bonds: []
    };
  for (const old of atomIndices) {
    for (const edge of adj[old])
      if (map.has(edge.i) && old < edge.i)
        fragment.bonds.push({ a: map.get(old), b: map.get(edge.i), o: edge.o });
    // The hydrogen atoms of a metal are counted, not implied (trimetilestanano): one for each free valence.
    if (hydrogenCount && EL[atoms[old].el]?.metal && !atoms[old].q) {
      const hydrogens =
        hydrogenCount(old) +
        adj[old].reduce((sum, edge) => sum + (atoms[edge.i].el !== 'H' && !map.has(edge.i) ? edge.o : 0), 0);
      if (hydrogens) fragment.atoms[map.get(old)].hx = hydrogens;
    }
  }
  return { fragment, map };
}
/* The substitutive description of a fragment with free valences at `valences` (molecule indices). */
/* asSubstituent: the fragment is a substituent group, whose characteristic groups are all
   prefixes (no suffix); containing: the atoms the parent hydride must contain (P-29.1:
   a substituent group is derived from the parent hydride that bears its free valences); ketone: a carbonyl
   group at a free valence is a ketone; citesStereo: the description has the descriptors of the parent's centers. */
export function describeFragment(
  atomIndices,
  valences,
  view,
  namer,
  { asSubstituent = false, containing = null, ketone = false, citesStereo = false } = {}
) {
  const { fragment, map } = fragmentOf(atomIndices, view),
    // The groups of the fragment keep the stereodescriptors they have in the whole molecule, and so the symbols Δ.
    fragmentView = createMoleculeView(fragment, {
      stereo: fragmentStereodescriptors(view.atoms, index => atomIndices[index]),
      localization: fragmentLocalization(view.atoms, map)
    });
  if (!fragmentView) return null;
  fragmentView.isFragment = true;
  fragmentView.citesStereo = citesStereo;
  fragmentView.freeValences = new Set(valences.map(atom => map.get(atom)));
  if (ketone) fragmentView.ketoneValences = fragmentView.freeValences;
  const analysis = analyzeCharacteristicGroups(fragmentView);
  if (!analysis) return null;
  const principal = asSubstituent
    ? {
        ...analysis.principal,
        kind: null,
        centers: [],
        attachedGroups: [],
        amineGroups: [],
        esters: [],
        formsPrefix: true
      }
    : analysis.principal;
  const description = describeSubstitutiveStructure(
    fragmentView,
    { groups: analysis.groups, principal },
    namer,
    valences.map(atom => map.get(atom)),
    { containing: containing && containing.map(atom => map.get(atom)) }
  );
  if (!description) return null;
  // The parent atoms' locants, by molecule index.
  const molecule = new Map([...map].map(([old, index]) => [index, old]));
  return {
    ...description,
    parentLocants: new Map([...description.parentLocants].map(([atom, loc]) => [molecule.get(atom), loc]))
  };
}
