import { rethrowUnlessRefusal } from './errors.js';
import {
  cipDoubleDescriptor,
  cipGraphContext,
  cipTetraDescriptor,
  hasEquivalentTetrahedralLigands
} from './cip.js';
import { IUPAC_MAX_NAMED_ATOMS, IUPAC_MAX_STEM_LENGTH } from './lexicon.js';
import { isPrefix } from './name-tree.js';
import { chooseParentNumbering, createOrientationScorer, ringHydrogenation } from './numbering.js';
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
import { nameSimpleVonBaeyerSystem } from './ring-systems.js';
import { createPrefixLabeler, describeAlkyl } from './substituents.js';
import { suffixForm } from './suffixes.js';
import { createIUPACCoverageLedger } from './verification.js';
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
  // P-23: without a principal group, a von Baeyer ring system can itself be the parent.
  if (!analysis.principal.kind) {
    const vonBaeyer = nameSimpleVonBaeyerSystem(view.atoms, view.adj, view.edges, view.heavy);
    if (vonBaeyer) return vonBaeyer;
  }
  const description = describeSubstitutiveStructure(view, analysis);
  return description ? renderSubstitutiveName(description) : null;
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
  const selected = selectNumberedParent(view, groups, principal, attachments);
  if (!selected) return null;
  const { parent, labeler } = selected;
  if (attachments.some(atom => !parent.parentPath.includes(atom))) return null;
  const description = describeSubstitutiveName(view, groups, principal, parent, labeler);
  if (!description || !attachments.length) return description;
  const hydride = parentHydride(parent);
  return {
    ...description,
    attachmentLocants: attachments.map(atom => hydrideLocant(hydride, parent.parentPath.indexOf(atom)))
  };
}
/* P-44 and P-31: the parent hydride and its numbering, with the prefix labeler; or null. */
function selectNumberedParent(view, groups, principal, attachments = []) {
  const parent = selectParentSkeleton(view, groups, principal);
  if (!parent) return null;
  const labeler = createPrefixLabeler(view, groups, principal, parent);
  const orientationScore = createOrientationScorer(view, principal, parent, labeler, attachments);
  if (!parent.isCycle && !selectParentChain(parent, principal, orientationScore)) return null;
  if (!expressPrincipalGroupOnParent(view, groups, principal, parent)) return null;
  if (parent.parentPath.length > IUPAC_MAX_STEM_LENGTH) return null;
  chooseParentNumbering(parent, orientationScore);
  return { parent, labeler };
}
/* The atoms of the parent hydride substitutive nomenclature chooses (P-44), or null; of rings
   that tie, the first. */
export function substitutiveParentAtoms(view, { groups, principal }) {
  const parent = selectParentSkeleton(view, groups, principal, { acceptRingTie: true });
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
     suffix   {kind, locants, nSubstituents, nPrimeSubstituents}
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
  const { kind, centers, principalAmine, principalImine, attachedGroups } = principal;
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
  const hydrogenation = parent.hetero?.partial
    ? ringHydrogenation(view, principal, parent, parentPath)
    : null;
  if (parent.hetero?.partial && !hydrogenation) return null;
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
  // The double bonds of a mancude heteromonocycle are part of its name, like those of benzene.
  if (!parent.hetero?.mancude)
    for (const [k, j] of bondPairs) {
      const e = cadj.get(parentPath[k]).find(x => x.i === parentPath[j]);
      if (e && e.o >= 2.75) tripleLoc.push(locant(k));
      else if (e && e.o >= 1.75) doubleLoc.push(locant(k));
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
  const hydrazideNSubstituents = [],
    hydrazideNPrimeSubstituents = [];
  if (suffixClass === 'hydrazide')
    for (const group of hydrazides) {
      for (const root of group.proximalNSubRoots) {
        const name = describeAlkyl(root, new Set([group.nitrogen]), adj, atoms);
        if (!name) return null;
        hydrazideNSubstituents.push(name);
      }
      for (const root of group.terminalNSubRoots) {
        const name = describeAlkyl(root, new Set([group.terminalNitrogen]), adj, atoms);
        if (!name) return null;
        hydrazideNPrimeSubstituents.push(name);
      }
    }
  const consumed = new Set(),
    namedAtoms = new Set(parentPath),
    namedNitroAtoms = new Set(),
    parentSet = new Set(parentPath),
    nSubstituents =
      kind === 'amine' && principalAmine
        ? principalAmine.nSubstituents.slice()
        : kind === 'imine' && principalImine
          ? [principalImine.name]
          : suffixClass === 'hydrazide'
            ? hydrazideNSubstituents.slice()
            : [],
    nPrimeSubstituents = suffixClass === 'hydrazide' ? hydrazideNPrimeSubstituents.slice() : [];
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
      if (d.isAmide)
        for (const i of d.nSingle) {
          represented.add(i);
          for (const edge of adj[i])
            if (edge.i !== d.c && atoms[edge.i].el === 'C') {
              const alkylName = describeAlkyl(edge.i, new Set([i]), adj, atoms);
              if (!alkylName) return null;
              nSubstituents.push(alkylName);
              for (const atomIndex of collectSubstituentAtoms(edge.i, new Set([i]), adj, atoms))
                represented.add(atomIndex);
            }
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
  if (kind === 'amine') {
    if (principalAmine) {
      const represented = [principalAmine.nitrogen, principalAmine.attachment];
      for (const root of principalAmine.otherRoots)
        represented.push(...collectSubstituentAtoms(root, new Set([principalAmine.nitrogen]), adj, atoms));
      if (!markNamedGroup(represented)) return null;
    } else
      for (const c of centers)
        for (const e of adj[c])
          // The nitrogen of the suffix is outside the parent (a ring nitrogen is skeletal).
          if (atoms[e.i].el === 'N' && e.o === 1 && !parentSet.has(e.i) && !markNamedGroup([c, e.i]))
            return null;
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
      // P-28.2.1: the locants of the junction atoms of an assembly (1,1′; 2,2′-bipyridine).
      junction: assembly
        ? hydride.junction.map(atom => locant(parentPath.indexOf(atom))).sort((a, b) => a - b)
        : null
    },
    suffix: { kind, locants: suffixLocs, nSubstituents, nPrimeSubstituents },
    prefixes: substituents,
    stereo
  };
}
