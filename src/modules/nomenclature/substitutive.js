import { rethrowUnlessRefusal } from './errors.js';
import {
  cipDoubleDescriptor,
  cipGraphContext,
  cipTetraDescriptor,
  hasEquivalentTetrahedralLigands
} from './cip.js';
import { IUPAC_MAX_NAMED_ATOMS, IUPAC_MAX_STEM_LENGTH, nitrogenLocant } from './lexicon.js';
import { comparePrefixNames, isPrefix } from './name-tree.js';
import { chooseParentNumbering, createOrientationScorer, ringHydrogenation } from './numbering.js';
import { compareNumberingKeys } from './locants.js';
import {
  hydrideBonds,
  hydrideLocant,
  parentHydride,
  selectParentChain,
  selectParentSkeleton
} from './parent-hydride.js';
import {
  collectConnectedAtoms,
  collectSubstituentAtoms,
  perceiveCharacteristicGroups
} from './perception.js';
import { expressPrincipalGroupOnParent, selectPrincipalCharacteristicGroup } from './principal-group.js';
import { renderSubstitutiveName } from './render.js';
import { createPrefixLabeler, describeAlkyl } from './substituents.js';
import { suffixForm } from './suffixes.js';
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
  const description = describeSubstitutiveStructure(view, analysis);
  if (!description) return null;
  if (description.suffix.esterLocants && organylPlacementIsFree(view, description))
    description.suffix.esterLocants = false;
  return renderSubstitutiveName(description);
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
  if (!view.carbons.length || view.carbons.length > IUPAC_MAX_NAMED_ATOMS) return null;
  const groups = perceiveCharacteristicGroups(view);
  const principal = selectPrincipalCharacteristicGroup(view, groups);
  return principal ? { groups, principal } : null;
}
/* P-44, P-31 and the description: the parent, its numbering, and the name's description.
   attachments: atoms with a free valence (the units and central group of a multiplicative name,
   multiplicative.js); they must lie on the parent, and the description then gives their locants
   in the same order (attachmentLocants). */
export function describeSubstitutiveStructure(view, { groups, principal }, attachments = []) {
  // P-45.5: of candidate parents still tied, the name first in alphanumerical order. Identical
  // names on ring parents are identical units, named by multiplicative nomenclature (P-15.3).
  let best = null,
    identical = false;
  for (const { parent, labeler, attempt } of selectNumberedParents(view, groups, principal, attachments)) {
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
        compareNamesAlphanumerically(name, best.name)
      : -1;
    if (comparison < 0) [best, identical] = [{ parent, attempt, description, name }, false];
    else if (comparison === 0) identical = true;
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
const LOCANT_SET = /(?:N′*[⁰¹²³⁴⁵⁶⁷⁸⁹]*|\d+′*)(?:,(?:N′*[⁰¹²³⁴⁵⁶⁷⁸⁹]*|\d+′*))*-/g;
function compareNamesAlphanumerically(left, right) {
  const letters = name => name.replace(LOCANT_SET, '');
  return comparePrefixNames(letters(left), letters(right)) || comparePrefixNames(left, right);
}
/* P-44 and P-31: the candidate parent hydrides and their numberings, with the prefix labeler of
   each ([{parent, labeler, attempt}], attempt being the principal group as expressed on that
   parent). Candidates that tie on the criteria of P-44 and P-45.2.1 are told apart by their
   numberings (P-45.2.2, P-45.2.3: lowest locants for the prefixes, then in order of citation);
   those still tied are all returned. */
function selectNumberedParents(view, groups, principal, attachments = []) {
  let best = [],
    ties = 1;
  for (let tieIndex = 0; tieIndex < ties; tieIndex++) {
    const attempt = { ...principal },
      parent = selectParentSkeleton(view, groups, attempt, { tieIndex });
    if (!parent) continue;
    ties = parent.ties;
    const labeler = createPrefixLabeler(view, groups, attempt, parent);
    const orientationScore = createOrientationScorer(view, attempt, parent, labeler, attachments);
    if (!parent.isCycle && !selectParentChain(parent, attempt, orientationScore)) continue;
    if (!expressPrincipalGroupOnParent(view, groups, attempt, parent)) continue;
    // The limit on the length of a stem does not apply to a fused system, named by its template.
    if (!parent.fused && parent.parentPath.length > IUPAC_MAX_STEM_LENGTH) continue;
    chooseParentNumbering(parent, orientationScore);
    const key = orientationScore(parent.parentPath),
      comparison = best.length ? compareNumberingKeys(key, best[0].key) : -1;
    if (comparison < 0) best = [{ parent, labeler, attempt, key }];
    else if (comparison === 0) best.push({ parent, labeler, attempt, key });
  }
  return best;
}
/* The atoms of the parent hydride substitutive nomenclature chooses (P-44), or null; of
   candidates that tie, the first (the identical units of a multiplicative name). */
export function substitutiveParentAtoms(view, { groups, principal }) {
  const parent = selectParentSkeleton(view, groups, principal);
  if (!parent) return null;
  if (!parent.isCycle) {
    const labeler = createPrefixLabeler(view, groups, principal, parent);
    if (!selectParentChain(parent, principal, createOrientationScorer(view, principal, parent, labeler)))
      return null;
  }
  return parent.parentPath.slice();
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
    sulfurAcids,
    sulfurAmides,
    phosphonicAcids,
    imines,
    peroxols,
    hydrazides,
    hydroxyCarbons
  } = groups;
  const { kind, centers, amineGroups, principalImine, attachedGroups } = principal;
  // Acyl halides are named by functional class nomenclature, from their acyl group (P-65.5.1;
  // nameAcylHalide), not as a suffix.
  if (kind === 'acidHalide') return null;
  // The class of the principal group (P-41), whatever suffix expresses it.
  const suffixClass = suffixForm(kind)?.class ?? kind;
  const {
    parentPath,
    isCycle,
    aromatic,
    sideRingCore,
    skeleton: { cadj }
  } = parent;
  const coverage = createIUPACCoverageLedger(atoms, edges, adj),
    hydride = parentHydride(parent),
    bondPairs = hydrideBonds(hydride),
    locant = k => hydrideLocant(hydride, k);
  const pos = new Map(parentPath.map((i, k) => [i, locant(k)]));
  // A partially hydrogenated heteromonocycle and a fused system name their hydrogenation by
  // indicated hydrogen, added hydrogen and hydro prefixes (P-31.2, P-14.7).
  const namedHydrogenation = Boolean(parent.hetero?.partial || parent.fused),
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
  if (!parent.hetero?.mancude && !parent.fused)
    for (const [k, j] of bondPairs) {
      const e = cadj.get(parentPath[k]).find(x => x.i === parentPath[j]);
      if (!e || e.o < 1.75) continue;
      // A compound locant (P-31.1.4.2.4: bicyclo[4.2.0]oct-1(8)-ene) is not provided.
      if (hydride.type === 'system' && j !== k + 1) return null;
      (e.o >= 2.75 ? tripleLoc : doubleLoc).push(locant(k));
    }
  if (
    carbonyls.some(
      d =>
        !d.isAcid &&
        !d.isPeroxyAcid &&
        !d.isEster &&
        !d.isAmide &&
        !d.isHydrazide &&
        !d.isAldehyde &&
        !d.isKetone &&
        !d.isAcidHalide
    )
  )
    return null;
  // Prefixes on the nitrogen atoms of the suffix groups: [{loc, prefixes}] for amines and amides,
  // one entry per group, located once the parent is numbered (nitrogenPrefixLocants).
  const nitrogenGroups = [],
    hydrazidePrefixes = [],
    esterOrganyls = [];
  if (suffixClass === 'hydrazide')
    for (const group of hydrazides)
      for (const [roots, nitrogen, loc] of [
        [group.proximalNSubRoots, group.nitrogen, nitrogenLocant()],
        [group.terminalNSubRoots, group.terminalNitrogen, nitrogenLocant(null, 1)]
      ])
        for (const root of roots) {
          const prefix = describeAlkyl(root, new Set([nitrogen]), adj, atoms);
          if (!prefix) return null;
          hydrazidePrefixes.push({ loc, prefix });
        }
  const consumed = new Set(),
    namedAtoms = new Set(parentPath),
    namedNitroAtoms = new Set(),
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
    for (const i of group) markNamed(i);
    if (!coverage.markGroup(group)) return false;
    for (const edge of junctions) if (!coverage.markBond(edge.a, edge.c)) return false;
    return true;
  };
  // The carbon atoms of the principal groups: the centers for a chain-end or heteroatom suffix,
  // the attached carbons for an attached suffix (-carboxylic acid, -carbonitrile…).
  const groupCarbons =
    suffixForm(kind)?.form === 'attached' ? attachedGroups.map(group => group.carbon) : centers;
  const principalCarbonyls = new Set(
    ['acid', 'peroxyAcid', 'amide', 'aldehyde', 'ketone', 'acidHalide'].includes(suffixClass)
      ? groupCarbons
      : []
  );
  // P-65.1.4.2(2) lets a terminal peroxyacid carbonyl on the selected chain
  // be represented by separate hydroperoxy and oxo prefixes; coverage below
  // still rejects secondary carbonyl groups the name cannot fully describe.
  // P-66.1.1.4.2, P-65.5.3, P-65.6.3.3: an amide, acyl halide or ester carbonyl that is not principal
  // and lies in the parent chain is cited as oxo plus amino, halo or alkoxy on that carbon.
  if (carbonyls.some(d => d.isAcid && !principalCarbonyls.has(d.c))) return null;
  for (const d of carbonyls)
    if (principalCarbonyls.has(d.c)) {
      const represented = new Set([d.c, ...d.ox]);
      if (d.isAcid) for (const i of d.singleO) represented.add(i);
      if (d.isPeroxyAcid) for (const i of d.peroxyOxygens) represented.add(i);
      if (d.isAcidHalide) for (const i of d.halides) represented.add(i);
      // P-65.6.3.2.1: the organyl group on the oxygen of an ester expressed by the suffix.
      const ester = principal.esters?.find(link => link.carbonyl === d.c);
      if (ester) {
        const organyl = describeAlkyl(ester.root, new Set([ester.oxygen]), adj, atoms),
          side = collectSubstituentAtoms(ester.root, new Set([ester.oxygen]), adj, atoms);
        if (!organyl || side.some(i => parentSet.has(i))) return null;
        for (const i of [ester.oxygen, ...side]) represented.add(i);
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
            if (edge.i !== d.c && atoms[edge.i].el === 'C') {
              const alkylName = describeAlkyl(edge.i, new Set([i]), adj, atoms);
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
      if (!markNamedGroup(represented)) return null;
    }
  if (kind === 'sulfonicAcid' || kind === 'sulfinicAcid')
    for (const group of sulfurAcids.filter(item => item.kind === kind && centers.includes(item.center)))
      if (!markNamedGroup([group.center, group.sulfur, ...group.oxygens])) return null;
  if (kind === 'sulfonamide' || kind === 'sulfinamide')
    for (const group of sulfurAmides.filter(item => item.kind === kind && centers.includes(item.center)))
      if (!markNamedGroup([group.center, group.sulfur, group.nitrogen, ...group.oxygens])) return null;
  if (suffixClass === 'hydrazide')
    for (const group of hydrazides) {
      const represented = [
        group.attachment,
        group.carbonyl,
        group.ox,
        group.nitrogen,
        group.terminalNitrogen
      ];
      for (const root of group.proximalNSubRoots)
        represented.push(...collectSubstituentAtoms(root, new Set([group.nitrogen]), adj, atoms));
      for (const root of group.terminalNSubRoots)
        represented.push(...collectSubstituentAtoms(root, new Set([group.terminalNitrogen]), adj, atoms));
      if (!markNamedGroup(represented)) return null;
    }
  if (kind === 'phosphonicAcid')
    for (const group of phosphonicAcids.filter(item => centers.includes(item.center)))
      if (!markNamedGroup([group.center, group.phosphorus, ...group.oxygens])) return null;
  if (kind === 'thiol')
    for (const group of thiols.filter(item => centers.includes(item.center)))
      if (!markNamedGroup([group.center, group.sulfur])) return null;
  if (kind === 'hydroperoxide')
    for (const group of peroxols.filter(item => centers.includes(item.center)))
      if (!markNamedGroup([group.center, ...group.oxygens])) return null;
  if (kind === 'imine')
    for (const group of imines.filter(item => centers.includes(item.c))) {
      const represented = [group.c, group.n];
      if (principalImine && principalImine.nitrogen === group.n)
        represented.push(...principalImine.auxiliaryCarbons);
      if (!markNamedGroup(represented)) return null;
    }
  if (suffixClass === 'nitrile')
    for (const x of nitriles) if (groupCarbons.includes(x.c) && !markNamedGroup([x.c, ...x.ns])) return null;
  if (kind === 'alcohol')
    for (const c of centers)
      for (const e of adj[c])
        if (
          atoms[e.i].el === 'O' &&
          e.o === 1 &&
          adj[e.i].filter(x => atoms[x.i].el !== 'H').length === 1 &&
          !markNamedGroup([c, e.i])
        )
          return null;
  // P-62.2.4: an amine nitrogen bonded to the parent is expressed by the suffix; its other carbon
  // groups are its N-prefixes. One bonded to the parent at two atoms would close a ring.
  if (kind === 'amine')
    for (const group of amineGroups) {
      const onParent = group.roots.filter(root => parentSet.has(root));
      if (!onParent.length) continue;
      if (onParent.length > 1) return null;
      const represented = [group.nitrogen, onParent[0]],
        prefixes = [];
      for (const root of group.roots.filter(root => root !== onParent[0])) {
        const prefix = describeAlkyl(root, new Set([group.nitrogen]), adj, atoms);
        if (!prefix) return null;
        prefixes.push(prefix);
        represented.push(...collectSubstituentAtoms(root, new Set([group.nitrogen]), adj, atoms));
      }
      if (!markNamedGroup(represented)) return null;
      nitrogenGroups.push({ loc: pos.get(onParent[0]), prefixes, nitrogen: group.nitrogen });
    }
  const suffixLocs = (kind === 'alcohol' ? hydroxyCarbons : centers)
    .map(i => pos.get(i))
    .filter(Boolean)
    .sort((a, b) => a - b);
  if (
    kind === 'hydrazide' &&
    (isCycle ||
      sideRingCore ||
      doubleLoc.length ||
      tripleLoc.length ||
      suffixLocs.length !== 1 ||
      suffixLocs[0] !== 1)
  )
    return null;
  if (
    kind === 'carbohydrazide' &&
    (!isCycle ||
      (!aromatic && (doubleLoc.length || tripleLoc.length)) ||
      suffixLocs.length !== 1 ||
      suffixLocs[0] !== 1)
  )
    return null;
  function labelAndAccount(c, e) {
    const label = labeler.externalLabel(c, e, parentPath);
    if (!label) return null;
    const fragment = new Set(collectConnectedAtoms(e.i, parentSet, adj, atoms));
    if (!coverage.markAttachedFragment(fragment, parentSet, c, e.i)) return null;
    for (const i of fragment) {
      namedAtoms.add(i);
      if (isPrefix(label, 'nitro')) namedNitroAtoms.add(i);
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
    heavy.some(i => !namedAtoms.has(i) || ((atoms[i].q || 0) !== 0 && !namedNitroAtoms.has(i))) ||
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
  stereo.sort((a, b) => a.loc - b.loc || a.kind.localeCompare(b.kind));
  // A ring assembly is provided without stereodescriptors, and with a suffix only on biphenyl
  // (the elision of a cycloalkane name before a suffix, bi(cyclohexan)-ol, is not settled here).
  const assembly = hydride.type === 'assembly';
  if (assembly && (stereo.length || (kind && !aromatic))) return null;
  // Stereodescriptors on a fused parent (4aR,8aS) are not provided yet.
  if (parent.fused && stereo.length) return null;
  return {
    parent: {
      length: assembly ? hydride.ringSize : parentPath.length,
      cyclic: isCycle,
      aromatic,
      doubles: doubleLoc,
      triples: tripleLoc,
      assembly,
      // A heteromonocycle, or the ring of an assembly of two (elements of one ring; indicated
      // hydrogen of both, primed on the second).
      // A partially hydrogenated ring adds its hydro prefixes and added hydrogen (P-31.2, P-14.7).
      hetero: parent.hetero && {
        elements: parentPath
          .slice(0, assembly ? hydride.ringSize : parentPath.length)
          .map(atom => atoms[atom].el),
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
      // P-23: a von Baeyer system, by its stem and skeletal replacement prefixes.
      system: parent.system && { stem: parent.system.stem, replacement: parent.system.replacement },
      // P-28.2.1: the locants of the junction atoms of an assembly (1,1′; 2,2′-bipyridine).
      junction: assembly
        ? hydride.junction.map(atom => locant(parentPath.indexOf(atom))).sort((a, b) => a - b)
        : null
    },
    suffix: {
      kind,
      locants: suffixLocs,
      nitrogenPrefixes:
        kind === 'imine' && principalImine
          ? [{ loc: nitrogenLocant(), prefix: principalImine.name }]
          : [...hydrazidePrefixes, ...nitrogenPrefixLocants(nitrogenGroups)],
      // The N locant of each suffix nitrogen, for a free valence there (multiplicative.js).
      nitrogenLocants: new Map(
        [...nitrogenGroupLocants(nitrogenGroups)].map(([group, loc]) => [group.nitrogen, loc])
      ),
      esterOrganyls: esterOrganyls.sort((a, b) => a.loc - b.loc),
      // P-65.6.3.3.2: locants for different organyl groups, unless every way of placing them
      // describes this structure (nameSubstitutive drops them then).
      esterLocants: new Set(esterOrganyls.map(entry => entry.prefix)).size > 1
    },
    prefixes: substituents,
    stereo
  };
}
/* P-62.2.4.1.2, P-66.1.1.3.1: the locants of the prefixes on the nitrogen atoms of the suffix
   groups ([{loc, prefixes}], one entry per group). With one group they are N; with several, the
   parent locant of the group is a superscript (N1-ethyl-N3-methylpropane-1,3-diamine,
   N1,N5-dimethylpentanediamide). Of two groups on one parent atom, the second is primed, the
   more substituted one, then the one whose first prefix is cited first, keeping N
   (N3-ethyl-N′3-methylhexane-3,3-diamine). */
function nitrogenPrefixLocants(groups) {
  const labels = nitrogenGroupLocants(groups);
  return groups.flatMap(group => group.prefixes.map(prefix => ({ loc: labels.get(group), prefix })));
}
/* The N locant of each nitrogen group (Map group → locant): N for the only one; otherwise N with
   the locant of its carbon atom, primed for a second group on the same atom (P-62.2.4.1.2), the
   group with more prefixes, then with the first-cited prefix, taking the unprimed one. */
function nitrogenGroupLocants(groups) {
  if (groups.length === 1) return new Map([[groups[0], nitrogenLocant()]]);
  const firstCited = group => group.prefixes.map(prefix => prefix.text).sort(comparePrefixNames)[0] ?? '';
  const ordered = groups
    .slice()
    .sort(
      (a, b) =>
        a.loc - b.loc ||
        b.prefixes.length - a.prefixes.length ||
        comparePrefixNames(firstCited(a), firstCited(b))
    );
  return new Map(
    ordered.map((group, k) => [
      group,
      nitrogenLocant(group.loc, ordered.slice(0, k).filter(other => other.loc === group.loc).length)
    ])
  );
}
