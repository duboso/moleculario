import { assemblyNamesBond } from './ring-assemblies.js';
import { ACYL_HALIDE_CLASSES } from './acyl-halide-groups.js';
import { CARBONIC_CLASSES } from './carbonic-centers.js';
import { bondingSymbol, lambdaPrefixKey } from './bonding-numbers.js';
import { mononuclearParentStem } from './lexicon.js';
import { rethrowUnlessRefusal } from './errors.js';
import {
  cipDoubleDescriptor,
  cipGraphContext,
  cipTetraDescriptor,
  doubleBondsLeaving,
  hasEquivalentTetrahedralLigands
} from './cip.js';
import {
  IUPAC_MAX_NAMED_ATOMS,
  IUPAC_MAX_STEM_LENGTH,
  NITROGEN_POSITION_PATTERN,
  nitrogenLocant
} from './lexicon.js';
import {
  comparePrefixNameLists,
  comparePrefixNames,
  containsPrefixKind,
  withYlideneDescriptor
} from './name-tree.js';
import {
  chooseParentNumbering,
  createOrientationScorer,
  namesHydrogenation,
  phaneNamesBond,
  ringHydrogenation
} from './numbering.js';
import { compareSeniority } from './phanes.js';
import { compareNumberingKeys, constitutionKey } from './locants.js';
import {
  hydrideBondLocant,
  hydrideBonds,
  hydrideLocant,
  hydrideNumberingKey,
  parentHydride,
  selectParentChain,
  replacementChainParents,
  selectParentSkeleton
} from './parent-hydride.js';
import {
  collectConnectedAtoms,
  chargeSeparatedPrefixAtoms,
  collectSubstituentAtoms,
  createMoleculeView,
  fragmentStereodescriptors,
  isCarboxyCarbon,
  isDoubleChalcogen,
  perceiveCharacteristicGroups
} from './perception.js';
import {
  expressPrincipalGroupOnParent,
  needsReplacementChain,
  phosphatesJoinChains,
  principalHeteroatoms,
  selectPrincipalCharacteristicGroup
} from './principal-group.js';
import { countsPhosphates, readChainSkeletons, setPrincipalHeteroatoms } from './replacement-chains.js';
import { renderSubstitutiveName } from './render.js';
import { phosphorusParentKind } from './phosphorus-acids.js';
import {
  anionicGroupAtoms,
  createPrefixLabeler,
  describeAlkyl,
  describeGroup,
  describeNitrogenSubstituent
} from './substituents.js';
import { ionicSuffixKind, oxygenKind, suffixForm } from './suffixes.js';
import { createIUPACCoverageLedger, namedGraphsEquivalent } from './verification.js';
import { parseIUPACName } from './parser.js';
/* Substitutive nomenclature (P-15.1), in stages:
     perception      characteristic groups present (perception.js)
     P-41            principal characteristic group (principal-group.js)
     P-44            parent hydride: carbon component, ring or chain (parent-hydride.js)
     P-31            numbering of the parent (numbering.js)
     description     parent, suffix, prefixes and stereodescriptors, with every atom and bond
                     accounted for (below)
     rendering       the written name (render.js) */
export function nameSubstitutive(view) {
  const analysis = analyzeCharacteristicGroups(view);
  if (!analysis) return null;
  // P-15.3: several phosphorus acids of the senior class make a multiplicative name (ácido
  // metilenobis(fosfônico)); one that has none, as their esters, is not provided.
  const { kind, centers } = analysis.principal;
  if (phosphorusParentKind(kind) && centers.length > 1) return null;
  const description = describeSubstitutiveStructure(view, analysis);
  if (!description) return null;
  if (description.suffix.esterLocants && organylPlacementIsFree(view, description))
    description.suffix.esterLocants = false;
  return renderSubstitutiveName(description);
}
/* P-65.1.7, P-66.1.1.4.4: the name of an acid or amide whose suffix is the group at `carbon`, the one
   an acyl or acylamino prefix is formed from; its other groups are prefixes, even those that would
   be the principal one of the acid or amide itself (2-(2-aminoacetamido)acetamida,
   3-carboxipropanamida). Undefined when the general rules already choose that group, or when it is
   of another class. */
export function nameSuffixedAt(view, carbon) {
  const analysis = analyzeCharacteristicGroups(view),
    group = analysis?.groups.carbonyls.find(item => item.c === carbon && (item.isAcid || item.isAmide)),
    // P-73.1.2.1: the amidine or guanidine whose cation is senior to the other groups.
    amidine = analysis?.groups.nitrogenAnalogues.find(
      item => item.center === carbon && ['guanidine', 'imidamide'].includes(item.kind)
    );
  if (!(group ?? amidine) || group?.charge) return undefined;
  // -CO-COOH and its analogues have prefixes of their own (oxalicPrefix); the others are not provided.
  if (view.adj[carbon].some(edge => isCarboxyCarbon(edge.i, view.adj, view.atoms))) return null;
  const kind = amidine ? amidine.kind : (group.isAcid ? 'acid' : 'amide') + group.replacement,
    { groups, principal } = analysis;
  if (principal.kind === kind && principal.centers.length === 1 && principal.centers[0] === carbon)
    return undefined;
  const chosen = {
    ...principal,
    kind,
    centers: [carbon],
    attachedGroups: [],
    amineGroups: [],
    esters: [],
    formsPrefix: true
  };
  setPrincipalHeteroatoms(
    view.atoms,
    principalHeteroatoms(view, groups, chosen),
    phosphatesJoinChains(chosen)
  );
  const description = describeSubstitutiveStructure(view, { groups, principal: chosen });
  return description && renderSubstitutiveName(description);
}
/* The name of a structure by the suffix of the amine, imine, amide or nitrile of the nitrogen atom `nitrogen`, the
   other groups as prefixes: that of its radical is made from it (P-71.3.2). Null when it has none. */
export function nameSuffixedAtNitrogen(view, nitrogen) {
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
  if (!kind) return null;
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
    phosphatesJoinChains(chosen)
  );
  const description = describeSubstitutiveStructure(view, { groups, principal: chosen });
  return description && renderSubstitutiveName(description);
}
/* P-51.1.3, P-51.1.4, P-51.4.1.1: the substitutive name of a structure whose parent hydride is a chain
   named by skeletal replacement, preferred to the multiplicative ones; null when that parent cannot
   be described, undefined when the parent is another. */
export function nameReplacementChain(view) {
  const analysis = analyzeCharacteristicGroups(view);
  if (!analysis || !replacementChainParents(view, analysis.groups, analysis.principal).length)
    return undefined;
  const parent = selectParentSkeleton(view, analysis.groups, { ...analysis.principal });
  return parent?.system?.acyclic ? nameSubstitutive(view) : undefined;
}
/* P-51.4.1.1: whether a name leaves out a chain that is to be named by skeletal replacement. */
export function omitsReplacementChain(view, name) {
  if (!countsPhosphates()) return false;
  const analysis = analyzeCharacteristicGroups(view);
  if (!analysis || readChainSkeletons(name).length) return false;
  const { groups, principal } = analysis;
  return (
    needsReplacementChain(view, groups, principal, false) ||
    // A chain that ends in a phosphono group is the parent only when it bears the principal groups.
    (needsReplacementChain(view, groups, principal, true) &&
      replacementChainParents(view, groups, principal).length > 0)
  );
}
/* P-65.6.3.3.2: whether the locants of the organyl groups of an ester can be left out: every way
   of placing the groups on the acid groups names this same structure (ethyl methyl
   butanedioate, but 1-ethyl 4-methyl 2-methylbutanedioate). */
function organylPlacementIsFree(view, description) {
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
      graph = name && parseIUPACName(name);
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
  // A carbon skeleton is needed, except for hydrazine and diazene themselves (P-68.3.1.2.1).
  // So are the acids of phosphorus themselves (P-67.1.1), functional parents.
  const nitrogenPair = view.heavy.length === 2 && view.heavy.every(atom => view.atoms[atom].el === 'N');
  if (view.carbons.length > IUPAC_MAX_NAMED_ATOMS) return null;
  const groups = perceiveCharacteristicGroups(view);
  const mononuclear = view.heavy.some(atom =>
    mononuclearParentStem(bondingSymbol(atom, view.adj, view.atoms))
  );
  if (!view.carbons.length && !nitrogenPair && !mononuclear && !groups.phosphorusAcids.length) return null;
  const principal = selectPrincipalCharacteristicGroup(view, groups);
  if (!principal) return null;
  setPrincipalHeteroatoms(
    view.atoms,
    principalHeteroatoms(view, groups, principal),
    phosphatesJoinChains(principal)
  );
  return { groups, principal };
}
/* A carbonyl carbon atom with an acylsulfanyl group or its Se or Te analogue, or with the oxygen atom of an acid of
   another element ([(acetiloxi)sulfonil]metanossulfônico). */
const isThioanhydrideCarbon = (carbon, adj, atoms) =>
  adj[carbon].some(
    edge =>
      edge.o === 1 &&
      ['O', 'S', 'Se', 'Te'].includes(atoms[edge.i].el) &&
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
    attachments,
    containing
  )) {
    const description = describeSubstitutiveName(view, groups, attempt, parent, labeler),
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
/* P-45.5: names compared letter by letter, locants (N locants included) aside, then by their
   locants in order of citation. */
const CITED_LOCANT = `(?:N${NITROGEN_POSITION_PATTERN}|\\d+′*)`,
  LOCANT_SET = new RegExp(`${CITED_LOCANT}(?:,${CITED_LOCANT})*-`, 'g');
/* A name without its stereodescriptors: the constitution decides before the configuration (P-45.5,
   P-45.6), so that a structure and its mirror image have the same parent. */
const withoutDescriptors = name => name.replace(/\((?:[\d′]*[a-i]?[¹²³⁴⁵⁶⁷⁸⁹⁰]*′*[RSrsEZ],?)+\)-?/g, '');
function compareNamesAlphanumerically(left, right) {
  const letters = name => name.replace(LOCANT_SET, '');
  return comparePrefixNames(letters(left), letters(right)) || comparePrefixNames(left, right);
}
/* P-44 and P-31: the candidate parent hydrides and their numberings, with the prefix labeler of
   each ([{parent, labeler, attempt}], attempt being the principal group as expressed on that
   parent). Candidates that tie on the criteria of P-44 and P-45.2.1 are told apart by their
   numberings (P-45.2.2, P-45.2.3: lowest locants for the prefixes, then in order of citation);
   those still tied are all returned. */
function selectNumberedParents(view, groups, principal, attachments = [], containing = null) {
  let best = [],
    ties = 1;
  for (let tieIndex = 0; tieIndex < ties; tieIndex++) {
    // allCenters: every principal group, before the parent keeps its own (substituents.js).
    const attempt = { ...principal, allCenters: principal.allCenters ?? principal.centers },
      parent = selectParentSkeleton(view, groups, attempt, { tieIndex, containing });
    if (!parent) continue;
    ties = parent.ties;
    const labeler = createPrefixLabeler(view, groups, attempt, parent);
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
    // The last two members of the score, of the stereodescriptors, are compared after the names.
    const score = orientationScore(parent.parentPath),
      key = [
        ...hydrideNumberingKey(parentHydride(parent)),
        ...constitutionKey(score),
        ...lambdaPrefixKey(score.prefixNames ?? [])
      ],
      candidate = { parent, labeler, attempt, key, stereoKey: score.slice(-2) },
      comparison = best.length ? compareNumberingKeys(key, best[0].key) : -1;
    if (comparison < 0) best = [candidate];
    else if (comparison === 0) best.push(candidate);
  }
  return best;
}
/* The atoms of the parent hydride substitutive nomenclature chooses (P-44), one list for each chain
   that ties: a multiplicative name comes before the choice among them by their prefixes (P-45.1.1,
   P-45.2). null without a parent. */
export function substitutiveParentAtoms(view, { groups, principal }) {
  let best = [],
    ties = 1;
  for (let tieIndex = 0; tieIndex < ties; tieIndex++) {
    const attempt = { ...principal },
      parent = selectParentSkeleton(view, groups, attempt, { tieIndex });
    if (!parent) continue;
    ties = parent.ties ?? 1;
    const labeler = createPrefixLabeler(view, groups, attempt, parent),
      orientationScore = createOrientationScorer(view, attempt, parent, labeler);
    if (!parent.isCycle && !parent.system && !selectParentChain(parent, attempt, orientationScore)) continue;
    chooseParentNumbering(parent, orientationScore);
    // P-44.4.1: those with the principal groups and the multiple bonds at the lowest locants.
    const key = [
        ...hydrideNumberingKey(parentHydride(parent)),
        ...orientationScore.ofHydride(parent.parentPath)
      ],
      comparison = best.length ? compareNumberingKeys(key, best[0].key) : -1,
      candidate = { key, paths: parent.equalPaths ?? [parent.parentPath] };
    if (comparison < 0) best = [candidate];
    else if (comparison === 0) best.push(candidate);
  }
  return best.length ? best.flatMap(candidate => candidate.paths) : null;
}
/* The description of a substitutive name, independent of its spelling:
     parent   {length, cyclic, aromatic, doubles, triples,   (locants of multiple bonds)
               hetero}  heteromonocycle: {elements (by locant), indicated (locants), mancude}
     suffix   {kind, locants, nitrogenPrefixes}  nitrogenPrefixes: [{loc: 'N', 'N′', 'N1'…, prefix}]
     prefixes [{loc, prefix}], prefix trees (name-tree.js)
     stereo   [{loc, kind}]  CIP descriptors on the parent
   Every atom and bond must be represented by the parent, the suffix or a prefix (coverage
   ledger); otherwise null. */
function describeSubstitutiveName(view, groups, principal, parent, labeler) {
  const { atoms, adj, edges, heavy, cipGraph } = view;
  const {
    carbonyls,
    nitriles,
    thiols,
    oxoacidGroups,
    nitrogenAnalogues,
    phosphorusAcids,
    imines,
    peroxols,
    hydrazides,
    hydroxyCarbons,
    olateCarbons = []
  } = groups;
  const { kind, centers, amineGroups, attachedGroups } = principal;
  // Acyl halides are named by functional class nomenclature, from their acyl group (P-65.5.1;
  // nameAcylHalide), not as a suffix; carbonic acids are functional parents (carbonic-acids.js).
  if ([...ACYL_HALIDE_CLASSES, ...CARBONIC_CLASSES, 'polycarbonicAmide'].includes(kind)) return null;
  // The class of the principal group (P-41), whatever suffix expresses it.
  const suffixClass = suffixForm(kind)?.class ?? kind;
  const {
    parentPath,
    isCycle,
    aromatic,
    skeleton: { cadj }
  } = parent;
  const coverage = createIUPACCoverageLedger(atoms, edges, adj),
    hydride = parentHydride(parent),
    bondPairs = hydrideBonds(hydride),
    locant = k => hydrideLocant(hydride, k);
  const pos = new Map(parentPath.map((i, k) => [i, locant(k)]));
  // A partially hydrogenated heteromonocycle and a fused system name their hydrogenation by
  // indicated hydrogen, added hydrogen and hydro prefixes (P-31.2, P-14.7).
  const namedHydrogenation = namesHydrogenation(parent),
    hydrogenation = namedHydrogenation ? ringHydrogenation(view, principal, parent, parentPath) : null;
  if (namedHydrogenation && !hydrogenation) return null;
  for (const atomIndex of parentPath) if (!coverage.markAtom(atomIndex)) return null;
  for (const [k, j] of bondPairs) if (!coverage.markBond(parentPath[k], parentPath[j])) return null;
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
      if (pos.has(i)) tetraDescriptors.push({ loc: pos.get(i), kind: descriptor });
    }
  const doubleLoc = [],
    tripleLoc = [];
  // The double bonds of a mancude heteromonocycle or a fused system are part of its name, like
  // those of benzene.
  if (
    !parent.hetero?.mancude &&
    !parent.fused &&
    (!parent.assembly || ['monocycle', 'system'].includes(parent.assembly.units[0].type))
  )
    for (const [k, j] of bondPairs) {
      if (parent.phane && phaneNamesBond(parent.phane, k, j)) continue;
      if (assemblyNamesBond(parent.assembly, k, j)) continue;
      const e = cadj.get(parentPath[k]).find(x => x.i === parentPath[j]);
      if (!e || e.o < 1.75) continue;
      // A compound locant (1(7)) in an assembly is not provided.
      if (parent.assembly?.units[0].type === 'system' && j !== k + 1) return null;
      (e.o >= 2.75 ? tripleLoc : doubleLoc).push(hydrideBondLocant(hydride, k, j));
    }
  for (const list of [doubleLoc, tripleLoc]) list.sort((a, b) => a - b);
  // P-52.2.4.3: an unsaturated ortho-fused system has a fusion name, but fusion perception does not
  // admit a charged skeletal atom; its von Baeyer name would not be the PIN.
  if (suffixForm(kind)?.skeletal && parent.system && (doubleLoc.length || tripleLoc.length)) return null;
  if (
    carbonyls.some(
      d =>
        !d.isAcid &&
        !d.isPeroxyAcid &&
        !principal.esters?.some(link => link.carbonyl === d.c) &&
        !d.isEster &&
        !d.isAmide &&
        !d.isHydrazide &&
        !d.isAldehyde &&
        !d.isKetone &&
        !d.isAcidHalide &&
        !d.isUrea &&
        // P-65.7.6.4.2: a thioanhydride below the principal group (5-(acetilsulfanil)-5-oxopentanoico).
        !isThioanhydrideCarbon(d.c, adj, atoms) &&
        // P-65.2.1.6: carboxiamino, (metoxicarbonil)oxi, carbamoiloxi.
        !groups.carbonicAcids.some(group => group.center === d.c) &&
        // P-73.1.2.1: an acyl group on a mononuclear cation (benzoildi(metil)sulfânio).
        !(parent.mononuclear && adj[d.c].some(edge => edge.i === parentPath[0]))
    )
  )
    return null;
  // Prefixes on the nitrogen atoms of the suffix groups: [{loc, prefixes}] for amines and amides,
  // one entry per group, located once the parent is numbered (nitrogenPrefixLocants).
  const nitrogenGroups = [],
    esterOrganyls = [];
  const consumed = new Set(),
    namedAtoms = new Set(parentPath),
    // The charged atoms whose charge the name expresses: those of nitro prefixes, and those of the
    // principal groups when the suffix is that of their anion or cation (P-72.2.2.2, P-73.1.2).
    chargeExpressed = new Set(),
    parentSet = new Set(parentPath);
  const markNamed = i => {
    consumed.add(i);
    namedAtoms.add(i);
  };
  // A characteristic group expressed by the suffix is joined to the parent at one point: either it
  // contains the parent atom that carries it (-ol, -imine, -oic acid…) or it is attached to the
  // parent by one bond (-carbonitrile…). A second junction would be a ring closed through the
  // group, which the name does not describe (2-methylpyridine is not a hexadienimine).
  const markNamedGroup = indices => {
    const group = indices instanceof Set ? indices : new Set(indices),
      junctions = edges.filter(
        edge =>
          (group.has(edge.a) && !parentSet.has(edge.a) && parentSet.has(edge.c) && !group.has(edge.c)) ||
          (group.has(edge.c) && !parentSet.has(edge.c) && parentSet.has(edge.a) && !group.has(edge.a))
      );
    if ([...group].filter(i => parentSet.has(i)).length + junctions.length !== 1) return false;
    for (const i of group) {
      markNamed(i);
      if (principal.charge && atoms[i].q === principal.charge) chargeExpressed.add(i);
    }
    if (!coverage.markGroup(group)) return false;
    for (const edge of junctions) if (!coverage.markBond(edge.a, edge.c)) return false;
    return true;
  };
  // A suffix group borne by the parent atom `bearer`, with the groups on its nitrogen atoms:
  // [{nitrogen, roots, primes}], primes telling apart the nitrogen atoms of one group.
  const markSubstitutedGroup = (bearer, group, nitrogens) => {
    const represented = new Set(group);
    for (const { nitrogen, roots, primes } of nitrogens) {
      const prefixes = [];
      for (const root of roots) {
        const prefix = describeNitrogenSubstituent(nitrogen, root, adj, atoms);
        if (!prefix) return false;
        prefixes.push(prefix);
        for (const atom of collectSubstituentAtoms(root, new Set([nitrogen]), adj, atoms))
          represented.add(atom);
      }
      nitrogenGroups.push({ loc: pos.get(bearer), prefixes, nitrogen, primes });
    }
    return markNamedGroup(represented);
  };
  // The carbon atoms of the principal groups: the centers for a chain-end or heteroatom suffix,
  // the attached carbons for an attached suffix (-carboxylic acid, -carbonitrile…).
  const groupCarbons =
    suffixForm(kind)?.form === 'attached'
      ? // A group on another component (the N-acyl group of an amide) is in a prefix.
        attachedGroups.filter(group => parentSet.has(group.attachment)).map(group => group.carbon)
      : centers;
  const principalCarbonyls = new Set(
    ['acid', 'peroxyAcid', 'amide', 'hydrazide', 'aldehyde', 'ketone', 'acidHalide'].includes(
      oxygenKind(suffixClass)
    )
      ? groupCarbons
      : []
  );
  // P-65.1.4.2(2) lets a terminal peroxyacid carbonyl on the selected chain
  // be represented by separate hydroperoxy and oxo prefixes; coverage below
  // still rejects secondary carbonyl groups the name cannot fully describe.
  // P-66.1.1.4.2, P-65.5.3, P-65.6.3.3: an amide, acyl halide or ester carbonyl that is not principal
  // and lies in the parent chain is cited as oxo plus amino, halo or alkoxy on that carbon.
  // An acid group that is not principal (beside the anion of another, P-72.2.2.2.1) is a carboxy
  // prefix, outside the parent.
  if (carbonyls.some(d => d.isAcid && !d.replacement && !principalCarbonyls.has(d.c) && parentSet.has(d.c)))
    return null;
  for (const d of carbonyls)
    if (principalCarbonyls.has(d.c)) {
      const represented = new Set([d.c, ...d.ox]);
      if (d.isAcid) for (const i of d.singleO) represented.add(i);
      if (d.isPeroxyAcid) for (const i of d.peroxyOxygens) represented.add(i);
      if (d.isAcidHalide) for (const i of d.halides) represented.add(i);
      // P-65.6.3.2.1: the organyl group on the oxygen of an ester expressed by the suffix.
      const ester = principal.esters?.find(link => link.carbonyl === d.c);
      if (ester) {
        const organyl = describeGroup(ester.root, ester.oxygen, new Set([ester.oxygen]), adj, atoms),
          side = collectSubstituentAtoms(ester.root, new Set([ester.oxygen]), adj, atoms);
        if (!organyl || side.some(i => parentSet.has(i))) return null;
        for (const i of [ester.oxygen, ...side]) represented.add(i);
        if (d.peroxyEster) represented.add(d.peroxyEster.proximal);
        const bearer = parentSet.has(d.c)
          ? d.c
          : attachedGroups.find(group => group.carbon === d.c)?.attachment;
        esterOrganyls.push({ loc: pos.get(bearer), prefix: organyl });
      }
      if (d.isAmide)
        for (const i of d.nSingle) {
          represented.add(i);
          const prefixes = [];
          for (const edge of adj[i])
            if (edge.i !== d.c && atoms[edge.i].el !== 'H') {
              const alkylName = describeNitrogenSubstituent(i, edge.i, adj, atoms);
              if (!alkylName) return null;
              prefixes.push(alkylName);
              for (const atomIndex of collectSubstituentAtoms(edge.i, new Set([i]), adj, atoms))
                represented.add(atomIndex);
            }
          const bearer = parentSet.has(d.c)
            ? d.c
            : attachedGroups.find(group => group.carbon === d.c)?.attachment;
          nitrogenGroups.push({ loc: pos.get(bearer), prefixes, nitrogen: i });
        }
      // P-66.3.3: the two nitrogen atoms of a hydrazide, N and N′, with their carbon groups.
      const hydrazide = d.isHydrazide && hydrazides.find(group => group.carbonyl === d.c);
      if (hydrazide) {
        const bearer = parentSet.has(d.c)
          ? d.c
          : attachedGroups.find(group => group.carbon === d.c)?.attachment;
        for (const [roots, nitrogen, terminal] of [
          [hydrazide.proximalNSubRoots, hydrazide.nitrogen, false],
          [hydrazide.terminalNSubRoots, hydrazide.terminalNitrogen, true]
        ]) {
          represented.add(nitrogen);
          const prefixes = [];
          for (const root of roots) {
            const prefix = describeNitrogenSubstituent(nitrogen, root, adj, atoms);
            if (!prefix) return null;
            prefixes.push(prefix);
            for (const atom of collectSubstituentAtoms(root, new Set([nitrogen]), adj, atoms))
              represented.add(atom);
          }
          nitrogenGroups.push({ loc: pos.get(bearer), prefixes, nitrogen, terminal });
        }
      }
      if (!markNamedGroup(represented)) return null;
    }
  // Two hydrazide groups on one parent atom (etano-1,1,1-tricarbohidrazida) cannot tell their
  // N-substituents apart by N and N′ with that atom's locant: not provided.
  if (
    oxygenKind(suffixClass) === 'hydrazide' &&
    nitrogenGroups.some(group => group.prefixes.length) &&
    new Set(nitrogenGroups.map(group => group.loc)).size * 2 !== nitrogenGroups.length
  )
    return null;
  // P-65.6.3.2.1: the organyl group on the oxygen atom of an ester of a sulfonic, sulfinic or imidic
  // acid; the atoms it covers, or null.
  const esterOrganyl = ({ ester }, bearer) => {
    if (!ester) return [];
    const from = new Set([ester.oxygen]),
      prefix = describeGroup(ester.root, ester.oxygen, from, adj, atoms),
      side = collectSubstituentAtoms(ester.root, from, adj, atoms);
    if (!prefix || side.some(i => parentSet.has(i))) return null;
    esterOrganyls.push({ loc: pos.get(bearer), prefix });
    return side;
  };
  // P-65.3, P-66.1.1.2, P-66.3.1, P-66.4: the acids of sulfur, selenium and tellurium, their esters,
  // amides and hydrazides.
  for (const group of oxoacidGroups.filter(item => item.kind === kind && centers.includes(item.center))) {
    if (Boolean(group.ester) !== Boolean(principal.esters?.length)) continue;
    const organyl = esterOrganyl(group, group.center),
      several = group.nitrogens.length > 1;
    if (
      !organyl ||
      !markSubstitutedGroup(
        group.center,
        [group.center, ...group.atoms, ...organyl],
        group.nitrogens.map((nitrogen, primes) => ({
          ...{ nitrogen, roots: group.nSubRoots[primes] },
          ...(several ? { primes } : {})
        }))
      )
    )
      return null;
  }
  // P-65.1.3.1, P-66.1.6.1.1, P-66.4.1: imidic acids, amidines, urea and guanidine, their nitrogen
  // atoms located as N, N′ and N′′; of two amino groups the one with the free valence (P-31.1.4.1), with
  // more substituents, then with the one cited first, is N (as in P-62.2.4.1.2).
  const analogues = nitrogenAnalogues.filter(
    group => group.kind === suffixClass && groupCarbons.includes(group.center)
  );
  for (const group of analogues) {
    const bearer = parentSet.has(group.center)
        ? group.center
        : attachedGroups.find(item => item.carbon === group.center)?.attachment,
      organyl = principal.esters?.length || !group.ester ? esterOrganyl(group, bearer) : null,
      nitrogens = group.nitrogens.map((nitrogen, k) => ({
        nitrogen,
        roots: group.nSubRoots[k].map(root => root.i)
      }));
    if (suffixClass === 'guanidine' || oxygenKind(suffixClass) === 'urea') {
      const cited = ({ nitrogen, roots }) =>
          roots
            .map(root => describeNitrogenSubstituent(nitrogen, root, adj, atoms)?.text ?? '')
            .sort(comparePrefixNames),
        isFree = ({ nitrogen }) => Number(view.freeValences?.has(nitrogen) ?? false),
        [a, b] = nitrogens;
      if (
        (isFree(b) - isFree(a) ||
          b.roots.length - a.roots.length ||
          comparePrefixNameLists(cited(a), cited(b))) > 0
      )
        nitrogens.splice(0, 2, b, a);
    }
    if (
      !organyl ||
      !markSubstitutedGroup(
        bearer,
        [group.center, ...group.atoms, ...organyl],
        nitrogens.map((item, primes) => (nitrogens.length > 1 ? { ...item, primes } : item))
      )
    )
      return null;
  }
  // Two such groups on one parent atom would need more primes (P-66.4.1.4.2: N′′′), not provided.
  if (
    nitrogenGroups.some(group => group.prefixes.length) &&
    new Set(nitrogenGroups.map(group => `${group.loc}:${group.primes}`)).size !== nitrogenGroups.length &&
    nitrogenGroups.some(group => group.primes !== undefined)
  )
    return null;
  // P-67.1.1, P-67.1.3.2: an acid of phosphorus, with the organyl groups on its oxygen atoms.
  const phosphorusAcid =
    suffixForm(kind)?.form === 'functionalParent' &&
    phosphorusAcids.find(item => item.phosphorus === centers[0]);
  if (phosphorusAcid) {
    const { phosphorus, oxo, hydroxyls, links } = phosphorusAcid,
      represented = [phosphorus, oxo, ...hydroxyls];
    for (const { oxygen, root } of links) {
      const organyl = describeAlkyl(root, new Set([oxygen]), adj, atoms);
      if (!organyl) return null;
      represented.push(oxygen, ...collectSubstituentAtoms(root, new Set([oxygen]), adj, atoms));
      esterOrganyls.push({ loc: pos.get(phosphorus), prefix: organyl });
    }
    if (new Set(represented).size !== represented.length || !markNamedGroup(represented)) return null;
  }
  if (kind === 'thiol' || kind === 'selenol' || kind === 'tellurol')
    for (const group of thiols.filter(item => item.kind === kind && centers.includes(item.center)))
      if (!markNamedGroup([group.center, group.sulfur])) return null;
  if (kind?.startsWith('hydroperoxide'))
    for (const group of peroxols.filter(item => item.kind === kind && centers.includes(item.center)))
      if (!markNamedGroup([group.center, ...group.oxygens])) return null;
  // P-73.2.2.3: the two nitrogen atoms of a diazonium group.
  if (kind === 'diazonium')
    for (const group of (groups.diazoniums ?? []).filter(item => centers.includes(item.center)))
      if (!markNamedGroup([group.center, ...group.nitrogens])) return null;
  // P-72.2.2.1, P-73.1.1.2: the charged skeletal atoms of -ide and -ium.
  // P-62.5: with the O⁻ of a ring nitrogen oxide (piridina 1-óxido).
  const { ringOxide = null } = principal;
  if (suffixForm(kind)?.skeletal)
    for (const center of centers)
      if (!markNamedGroup(ringOxide === null ? [center] : [center, ringOxide])) return null;
  if (ringOxide !== null) chargeExpressed.add(ringOxide);
  // P-74.1.1, P-74.1.2: the cationic skeletal atoms of a zwitterion, cited before the anionic
  // suffix (piridin-1-io-2-carboxilato); one outside the parent is in a prefix (P-73.6:
  // (piridin-1-io-1-il)acetato).
  const skeletalCations = (principal.skeletalCations ?? []).filter(atom => parentSet.has(atom));
  for (const atom of skeletalCations) chargeExpressed.add(atom);
  if (kind === 'imine')
    // P-62.3.1.1, P-68.3.1.1.2: imines, with the group on the nitrogen of each (N-metiletanimina,
    // N²,N³-di-hidroxibutano-2,3-di-imina).
    for (const group of imines.filter(item => centers.includes(item.c)))
      if (!markSubstitutedGroup(group.c, [group.c, group.n], [{ nitrogen: group.n, roots: group.nSubRoots }]))
        return null;
  if (suffixClass === 'nitrile')
    for (const x of nitriles) if (groupCarbons.includes(x.c) && !markNamedGroup([x.c, ...x.ns])) return null;
  if (kind === 'alcohol')
    for (const c of centers)
      for (const e of adj[c])
        if (
          atoms[e.i].el === 'O' &&
          e.o === 1 &&
          adj[e.i].filter(x => atoms[x.i].el !== 'H').length === 1 &&
          !consumed.has(e.i) &&
          !markNamedGroup([c, e.i])
        )
          return null;
  // P-62.2.4: an amine nitrogen bonded to the parent is expressed by the suffix; its other carbon
  // groups are its N-prefixes. One bonded to the parent at two atoms would close a ring.
  if (kind === 'amine')
    for (const group of amineGroups) {
      const onParent = group.roots.filter(root => parentSet.has(root));
      // P-51.4.1.3: a nitrogen atom of a chain named by skeletal replacement is no amino group.
      if (!onParent.length || parentSet.has(group.nitrogen)) continue;
      if (onParent.length > 1) return null;
      const represented = [group.nitrogen, onParent[0]],
        prefixes = [];
      for (const root of [...group.roots.filter(root => root !== onParent[0]), ...group.others]) {
        const prefix = describeNitrogenSubstituent(group.nitrogen, root, adj, atoms);
        if (!prefix) return null;
        prefixes.push(prefix);
        represented.push(...collectSubstituentAtoms(root, new Set([group.nitrogen]), adj, atoms));
      }
      // P-62.5: the oxide of an amine oxide, expressed by "N-óxido".
      if (group.oxide !== undefined) {
        represented.push(group.oxide);
        chargeExpressed.add(group.nitrogen).add(group.oxide);
      }
      if (!markNamedGroup(represented)) return null;
      nitrogenGroups.push({ loc: pos.get(onParent[0]), prefixes, nitrogen: group.nitrogen });
    }
  // One locant per hydroxy (or olate, P-72.2.2.2.2) oxygen: ethane-1,1-diol.
  const suffixLocs = (kind === 'alcohol' ? (principal.charge ? olateCarbons : hydroxyCarbons) : centers)
    .map(i => pos.get(i))
    .filter(Boolean)
    .sort((a, b) => a - b);
  // Nitro and azido prefixes, wherever they are cited (on the parent, on a nitrogen atom of the suffix
  // or in an ester group), express the charges of their atoms.
  const chargeSeparated = chargeSeparatedPrefixAtoms(view);
  function labelAndAccount(c, e) {
    const label = labeler.externalLabel(c, e, parentPath);
    if (!label) return null;
    const fragment = new Set(collectConnectedAtoms(e.i, parentSet, adj, atoms));
    if (!coverage.markAttachedFragment(fragment, parentSet, c, e.i)) return null;
    // P-73.6: a cationic prefix (azanioil) expresses the charge of its cationic center, on an
    // anionic parent (P-74.1.3) or on the parent cation chosen by P-73.7 (principal-group.js).
    const cationic = principal.charge !== 0 && containsPrefixKind(label, 'cationyl'),
      // P-72.6: the anionic groups cited as prefixes beside the senior anion.
      anionic = principal.charge < 0 ? anionicGroupAtoms(fragment, adj, atoms) : new Set();
    for (const i of fragment) {
      namedAtoms.add(i);
      if ((cationic && atoms[i].q === 1) || anionic.has(i)) chargeExpressed.add(i);
    }
    return label;
  }
  const substituents = [];
  for (let k = 0; k < parentPath.length; k++) {
    const c = parentPath[k];
    for (const e of adj[c])
      if (atoms[e.i].el !== 'H' && !parentPath.includes(e.i) && !consumed.has(e.i)) {
        const label = labelAndAccount(c, e);
        if (!label) return null;
        substituents.push({ loc: locant(k), prefix: label });
      }
  }
  if (
    heavy.some(
      i =>
        !namedAtoms.has(i) || ((atoms[i].q || 0) !== 0 && !chargeExpressed.has(i) && !chargeSeparated.has(i))
    ) ||
    !coverage.complete()
  )
    return null;
  const stereo = tetraDescriptors.map(d => ({ loc: d.loc, kind: d.kind }));
  for (const [k, next] of bondPairs) {
    const a = parentPath[k],
      b = parentPath[next],
      bond = cipGraph.bonds.find(e => e.o === 2 && ((e.a === a && e.b === b) || (e.a === b && e.b === a)));
    if (!bond) continue;
    const descriptor = cipDoubleDescriptor(cipGraphContext(cipGraph), bond);
    if (descriptor) stereo.push({ loc: locant(k), kind: descriptor });
  }
  // P-93.5.1.4.2.1 (a), P-93.4.2.1.3: a double bond that leaves the parent (ylidene groups, imines)
  // is cited with the locant of its parent atom.
  for (const { from, bond } of doubleBondsLeaving(cipGraph, parentPath)) {
    const descriptor = cipDoubleDescriptor(cipGraphContext(cipGraph), bond);
    if (descriptor) stereo.push({ loc: locant(parentPath.indexOf(from)), kind: descriptor });
  }
  // P-93.4.2.1.3: that of an "-ilideno" group on a nitrogen atom of the suffix is cited before the name,
  // without a locant, when it is the only one ((E)-N'-benzilidenoaceto-hidrazida); else in the group.
  const onNitrogen = nitrogenGroups.flatMap(group => {
    const bond = cipGraph.bonds.find(
        ({ a, b, o }) =>
          o === 2 &&
          (a === group.nitrogen || b === group.nitrogen) &&
          ![a, b].some(i => i !== group.nitrogen && (parentSet.has(i) || groupCarbons.includes(i)))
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
  stereo.sort((a, b) => a.loc - b.loc || a.kind.localeCompare(b.kind));
  return {
    parent: {
      length: parentPath.length,
      // P-73.1.1.1: the element of a mononuclear heteroatom parent (sulfânio).
      mononuclear: parent.mononuclear ?? null,
      // P-68.3.1.2.1: an acyclic parent of two heteroatoms (hidrazina, diazeno).
      heteroChain: parent.heteroChain ?? null,
      cyclic: isCycle,
      aromatic,
      doubles: doubleLoc,
      triples: tripleLoc,
      // P-28: a ring assembly, by its component, junctions and indicated hydrogen; a hydrogenated
      // one adds its hydro prefixes and added hydrogen (P-31.2.3.3.5).
      assembly:
        parent.assembly && describeAssembly(parent.assembly, parentPath, locant, atoms, hydrogenation),
      // A heteromonocycle (P-22.2); a partially hydrogenated ring adds its hydro prefixes and added
      // hydrogen (P-31.2, P-14.7).
      hetero: parent.hetero && {
        elements: parentPath.map(atom => atoms[atom].el),
        indicated: hydrogenation
          ? hydrogenation.indicated
          : parentPath.flatMap((atom, k) => (parent.hetero.indicated.has(atom) ? [locant(k)] : [])),
        mancude: parent.hetero.mancude,
        hydro: hydrogenation?.hydro ?? [],
        added: hydrogenation?.added ?? []
      },
      // P-25: a fused system, by the name of its template, with its hydrogenation (P-31.2, P-14.7).
      fused: parent.fused && {
        name: parent.fused.template.name,
        indicated: hydrogenation.indicated,
        hydro: hydrogenation.hydro,
        added: hydrogenation.added,
        // No ring double bond left: the hydro locants are omitted (P-31.1.4.2.4).
        saturated: parent.fused.saturated.size === parent.fused.template.able.length
      },
      // P-26: a phane, by its simplified skeleton and amplificants (phanes.js).
      phane: parent.phane && describePhaneParent(parent.phane, parentPath, atoms, hydrogenation),
      // P-23: a von Baeyer system, by its stem and skeletal replacement prefixes.
      system: parent.system && {
        stem: parent.system.stem,
        replacement: parent.system.replacement
      }
    },
    suffix: {
      // P-72.2.2.2, P-73.1.2: the suffix of the anion or cation of the principal groups.
      kind: ringOxide === null ? ionicSuffixKind(kind, principal.charge ?? 0) : null,
      locants: ringOxide === null ? suffixLocs : [],
      // P-74.1.1, P-74.1.2: the locants of the cationic skeletal atoms (-io) cited before it.
      cations: skeletalCations.map(atom => pos.get(atom)).sort((a, b) => a - b),
      nitrogenPrefixes: nitrogenPrefixLocants(nitrogenGroups, parentPath.length === 1),
      // P-62.5: the N locant of the nitrogen that bears the oxide (N-óxido).
      oxide: principal.oxide
        ? (() => {
            const located = [...nitrogenGroupLocants(nitrogenGroups, parentPath.length === 1)].find(
              ([group]) => group.nitrogen === principal.oxide.nitrogen
            );
            return located ? located[1] : null;
          })()
        : ringOxide === null
          ? null
          : suffixLocs[0],
      // The N locant of each suffix nitrogen, for a free valence there (multiplicative.js).
      nitrogenLocants: new Map(
        [...nitrogenGroupLocants(nitrogenGroups, parentPath.length === 1)].map(([group, loc]) => [
          group.nitrogen,
          loc
        ])
      ),
      esterOrganyls: esterOrganyls.sort((a, b) => a.loc - b.loc),
      // P-65.6.3.3.2: locants for different organyl groups, unless every way of placing them
      // describes this structure (nameSubstitutive drops them then).
      esterLocants: !phosphorusAcid && new Set(esterOrganyls.map(entry => entry.prefix)).size > 1,
      // P-67.1.3.2: the hydroxy groups left in a partial ester (di-hidrogenofosfato de metila).
      acidHydrogens: phosphorusAcid && esterOrganyls.length ? phosphorusAcid.hydroxyls.length : 0
    },
    prefixes: substituents,
    stereo
  };
}
/* P-26: a phane as described for its name (phaneName): {skeleton, amplificants, indicated, hydro, added,
   replaced}. */
function describePhaneParent({ skeleton, places, locants, bonds }, parentPath, atoms, hydrogenation) {
  const placeOf = k => places.findIndex(({ start, size }) => k >= start && k < start + size),
    groups = new Map(),
    replaced = [];
  places.forEach(({ start, size, unit }, n) => {
    const own = parentPath.slice(start, start + size);
    if (!unit || unit.replacement)
      own.forEach((atom, k) => {
        if (atoms[atom].el !== 'C') replaced.push([locants[start + k], atoms[atom].el]);
      });
    if (!unit) return;
    const attachments = bonds
      .flatMap(([k, j]) => [
        [k, j],
        [j, k]
      ])
      .filter(([k, j]) => placeOf(k) === n && placeOf(j) !== n)
      .sort((a, b) => a[1] - b[1])
      .map(([k]) => unit.locantOf(k - start));
    if (!groups.has(unit.name)) groups.set(unit.name, { unit, nodes: [], attachments: [] });
    const group = groups.get(unit.name);
    group.nodes.push(n + 1);
    group.attachments.push(attachments);
  });
  return {
    skeleton,
    amplificants: [...groups.values()]
      .sort((a, b) => compareSeniority(b.unit.seniority, a.unit.seniority))
      .map(({ unit, ...rest }) => ({ unit: unit.description, ...rest })),
    indicated: hydrogenation?.indicated ?? [],
    hydro: hydrogenation?.hydro ?? [],
    added: hydrogenation?.added ?? [],
    replaced
  };
}
/* P-28.2.1, P-28.3.1: a ring assembly as described for its name: {count, unit (the description of
   its component as a parent hydride, without hydrogenation), junctions (the locant pairs, from
   the first component to the last), indicated (the locants of its indicated hydrogen), hydro and
   added (those of its hydro prefixes and added hydrogen, P-31.2.3.3.5), replaced (its heteroatoms
   named by "a" prefixes)}. */
function describeAssembly(assembly, parentPath, locant, atoms, hydrogenation) {
  const { units, junctions, indicatedAtoms, replacedAtoms } = assembly,
    size = units[0].size,
    at = atom => locant(parentPath.indexOf(atom)),
    place = atom => Math.floor(parentPath.indexOf(atom) / size),
    pairs = junctions
      .map(pair => pair.slice().sort((a, b) => place(a.atom) - place(b.atom)))
      .sort((a, b) => place(a[0].atom) - place(b[0].atom))
      .map(pair => pair.map(end => at(end.atom))),
    unit = units[0].description;
  return {
    count: units.length,
    ...(assembly.ylidene ? { ylidene: true } : {}),
    unit:
      unit.type === 'heteromonocycle'
        ? { ...unit, elements: parentPath.slice(0, size).map(atom => atoms[atom].el) }
        : unit,
    junctions: pairs,
    indicated: hydrogenation ? hydrogenation.indicated : [...indicatedAtoms].map(at).sort((a, b) => a - b),
    hydro: hydrogenation?.hydro ?? [],
    added: hydrogenation?.added ?? [],
    // P-28.4: the heteroatoms of components named by skeletal replacement, [[locant, element]].
    replaced: [...replacedAtoms].map(([atom, element]) => [at(atom), element]).sort((a, b) => a[0] - b[0])
  };
}
/* P-62.2.4.1.2, P-66.1.1.3.1: the locants of the prefixes on the nitrogen atoms of the suffix
   groups ([{loc, prefixes}], one entry per group). With one group they are N; with several, the
   parent locant of the group is a superscript (N1-ethyl-N3-methylpropane-1,3-diamine,
   N1,N5-dimethylpentanediamide). Of two groups on one parent atom, the second is primed, the
   more substituted one, then the one whose first prefix is cited first, keeping N
   (N3-ethyl-N′3-methylhexane-3,3-diamine). */
function nitrogenPrefixLocants(groups, oneAtom) {
  const labels = nitrogenGroupLocants(groups, oneAtom);
  return groups.flatMap(group => group.prefixes.map(prefix => ({ loc: labels.get(group), prefix })));
}
/* The N locant of each nitrogen group (Map group → locant): N for the only one; otherwise N with
   the locant of its carbon atom, primed for a second group on the same atom (P-62.2.4.1.2), the
   group with more prefixes, then with the first-cited prefix, taking the unprimed one. On a parent
   of one atom there is no superscript (N,N′-dissililsilanodiamina). */
function nitrogenGroupLocants(groups, oneAtom = false) {
  // P-66.4.1.4.1: N, N′ and N′′ of an amidine, urea or guanidine likewise.
  if (groups.some(group => group.primes !== undefined)) {
    const single = new Set(groups.map(group => group.loc)).size === 1;
    return new Map(groups.map(group => [group, nitrogenLocant(single ? null : group.loc, group.primes)]));
  }
  // P-66.3.3.1, P-66.3.3.2: the nitrogen atoms of hydrazides are N and N′, with the locant of the
  // group's carbon atom when there are several (N¹,N′⁴-dimetilnaftaleno-1,4-dicarbohidrazida).
  if (groups.some(group => group.terminal !== undefined)) {
    const single = groups.length === 2;
    return new Map(
      groups.map(group => [group, nitrogenLocant(single ? null : group.loc, group.terminal ? 1 : 0)])
    );
  }
  if (groups.length === 1) return new Map([[groups[0], nitrogenLocant()]]);
  const cited = group => group.prefixes.map(prefix => prefix.text).sort(comparePrefixNames);
  const ordered = groups
    .slice()
    .sort(
      (a, b) =>
        a.loc - b.loc || b.prefixes.length - a.prefixes.length || comparePrefixNameLists(cited(a), cited(b))
    );
  return new Map(
    ordered.map((group, k) => [
      group,
      nitrogenLocant(
        oneAtom ? null : group.loc,
        ordered.slice(0, k).filter(other => other.loc === group.loc).length
      )
    ])
  );
}

/* ---------------------------------------------------------------- fragments */

/* A structure of some atoms of the molecule, with the bonds among them; the hydrogen of each
   cut bond is implied. map: molecule index → fragment index. */
function fragmentOf(atomIndices, view) {
  const { atoms, adj } = view,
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
  for (const old of atomIndices)
    for (const edge of adj[old])
      if (map.has(edge.i) && old < edge.i)
        fragment.bonds.push({ a: map.get(old), b: map.get(edge.i), o: edge.o });
  return { fragment, map };
}
/* The substitutive description of a fragment with free valences at `valences` (molecule indices). */
/* asSubstituent: the fragment is a substituent group, whose characteristic groups are all
   prefixes (no suffix); containing: the atoms the parent hydride must contain (P-29.1:
   a substituent group is derived from the parent hydride that bears its free valences). */
export function describeFragment(
  atomIndices,
  valences,
  view,
  { asSubstituent = false, containing = null } = {}
) {
  const { fragment, map } = fragmentOf(atomIndices, view),
    // The groups of the fragment keep the stereodescriptors they have in the whole molecule.
    fragmentView = createMoleculeView(fragment, {
      stereo: fragmentStereodescriptors(view.atoms, index => atomIndices[index])
    });
  if (!fragmentView) return null;
  fragmentView.freeValences = new Set(valences.map(atom => map.get(atom)));
  const analysis = analyzeCharacteristicGroups(fragmentView);
  if (!analysis) return null;
  const principal = asSubstituent
    ? {
        ...analysis.principal,
        kind: null,
        centers: [],
        attachedGroups: [],
        amineGroups: [],
        esters: []
      }
    : analysis.principal;
  const description = describeSubstitutiveStructure(
    fragmentView,
    { groups: analysis.groups, principal },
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
