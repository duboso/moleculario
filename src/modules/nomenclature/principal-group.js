import { CHALCOGENS } from '../elements.js';
import { STANDARD_BONDING_NUMBERS, baseElement, bondingNumberOf } from './bonding-numbers.js';
import { chalcogenRun, isAcylAtom, isHydraziniumCenter, isHydrideRun } from './hetero-chains.js';
import { MONONUCLEAR_ANION_STEMS, MONONUCLEAR_CATION_STEMS, MONONUCLEAR_YLIUM_STEMS } from './lexicon.js';
import { ACYL_HALIDE_CLASSES } from './acyl-halide-groups.js';
import { CARBONIC_CLASSES } from './carbonic-centers.js';
import { polycarbonicClass } from './polycarbonic-chains.js';
import { perceiveRings } from './ring-perception.js';
import { heterounitCount } from './hetero-chains.js';
import { countsAcidCenters, replacementChainPaths } from './replacement-chains.js';
import { hasClassSeniorToEster } from './functional-class.js';
import {
  acyclicOxides,
  chargeSeparatedPrefixAtoms,
  hasHeteroMultipleBond,
  isEsterRoot,
  collectSubstituentAtoms,
  skeletalRingHeteroatoms,
  heavyEdges
} from './perception.js';
import { ANALOGUE_SUFFIX_FORMS } from './suffix-analogues.js';
import { phosphorusCandidates, phosphorusParentKind } from './phosphorus-acids.js';
import {
  ACID_OF_ESTER,
  esterClass,
  classRank,
  IUPAC_MAX_MULTIPLIER_COUNT,
  PEROXOL_KINDS,
  analogueKind,
  oxygenKind,
  suffixForm
} from './suffixes.js';
/* The candidates of a carbonyl class and of its analogues with =S, =Se and =Te (P-41, Table 4.4):
   {kind: [centers]}. */
function analogueCandidates(kind, groups, centerOf, kindOf = group => analogueKind(kind, group.chalcogen)) {
  const candidates = {};
  for (const group of groups) {
    const own = kindOf(group);
    if (own && oxygenKind(own) === kind) (candidates[own] ??= []).push(centerOf(group));
  }
  return candidates;
}
/* Two guanidines with one =N− between them are a condensed guanidine drawn with the double bond inside
   (P-66.4.1.2.2 gives only the other form): one is the parent and the other a (diaminometilideno) or
   carbamimidoil group on its nitrogen (N′-(diaminometilideno)-N,N-dimetilguanidina, metformin). */
function isIminoLink({ adj }, group, other) {
  const shared = group.nitrogens.filter(nitrogen => other.nitrogens.includes(nitrogen));
  return shared.length === 1 && adj[shared[0]].some(edge => edge.o === 2);
}
/* P-41: the principal characteristic group is the senior class present, cited as the suffix.
   Returns {kind, centers, ...} (kind null when the compound has no principal group), or null
   when the principal group cannot be expressed by the operations provided here. */
export function selectPrincipalCharacteristicGroup(view, groups, { suffixesOnly = false } = {}) {
  if (suffixesOnly) return findPrincipalCharacteristicGroup(view, groups, true);
  let known = PRINCIPAL_GROUPS.get(groups);
  if (!known) PRINCIPAL_GROUPS.set(groups, (known = new Map()));
  if (!known.has(view)) known.set(view, findPrincipalCharacteristicGroup(view, groups, false));
  const principal = known.get(view);
  // A copy: the choice of the parent narrows the centers.
  return principal && { ...principal };
}
/* The principal group of a structure, by its groups. */
const PRINCIPAL_GROUPS = new WeakMap();
/* A group that is not an ion. */
const neutral = group => (group.charge ?? 0) === 0;
/* The place of a class in the order of seniority. */
const seniorityOf = kind => classRank(suffixForm(kind)?.class ?? kind);
/* The neutral groups of the structure by class, as the centers their names take: {candidates: {class: [centers]},
   suffixEsters: {class: [links]} for the esters of the acids whose suffix is formed by functional replacement, and the
   carbonyl groups by class: acids, amides, acidHalides, aldehydes}. */
function neutralCandidates(view, groups, esters, amineGroups) {
  const { atoms, adj } = view,
    {
      carbonyls,
      nitriles,
      thiols,
      oxoacidGroups,
      nitrogenAnalogues,
      phosphorusAcids,
      imines,
      peroxols,
      hydrazides,
      hydroxyCarbons
    } = groups;
  // P-62.2.4: every amine nitrogen is a principal group when amines are the senior class. On the
  // parent it is expressed by the suffix at the carbon atom that bears it, and its other carbon
  // groups are N-prefixes (N-methylethanamine, N1,N1-dimethylethane-1,2-diamine); the parent
  // (P-44) is chosen among the carbon atoms bonded to amine nitrogens (substitutive.js).
  const amines = amineGroups.flatMap(group => group.roots);
  // P-65.2.1.4: cyanoformic acid is carbonocyanidic acid (carbonic-acids.js).
  const ofCarbonicAcid = new Set(groups.carbonicAcids.map(group => group.center)),
    acids = carbonyls.filter(x => x.isAcid && neutral(x) && !ofCarbonicAcid.has(x.c)),
    amides = carbonyls.filter(x => x.isAmide),
    acidHalides = carbonyls.filter(x => x.isAcidHalide);
  const aldehydes = carbonyls.filter(x => x.isAldehyde),
    ketones = carbonyls.filter(x => x.isKetone);
  const analogues = kind => nitrogenAnalogues.filter(group => group.kind === kind).map(group => group.center);
  // The groups whose suffix is formed by functional replacement, by class (suffix-analogues.js).
  // P-65.6.3.2.1: the esters of these acids are named from them as the carboxylic ones.
  const analogueCenters = {},
    suffixEsters = {};
  for (const group of [...nitrogenAnalogues, ...oxoacidGroups]) {
    if (!ANALOGUE_SUFFIX_FORMS[group.kind] || !neutral(group)) continue;
    if (group.ester)
      (suffixEsters[esterClass(group.kind)] ??= []).push({
        center: group.center,
        carbonyl: group.sulfur ?? group.center,
        ...group.ester
      });
    else (analogueCenters[group.kind] ??= []).push(group.center);
  }
  for (const { c, peroxyEster } of carbonyls)
    if (peroxyEster && !ofCarbonicAcid.has(c))
      (suffixEsters[esterClass('peroxyAcid')] ??= []).push({ center: c, carbonyl: c, ...peroxyEster });
  const polycarbonic = own =>
    groups.polycarbonic
      .filter(chain => polycarbonicClass(chain) === own)
      .flatMap(chain => chain.carbons.map(({ atom }) => atom));
  const isEsterified = ({ root }) =>
    root !== null &&
    isEsterRoot(root, atoms, atom => groups.cyclicAtoms.has(atom)) &&
    !hasHeteroMultipleBond(root, adj, atoms);
  const carbonicCenters = test => groups.carbonicAcids.filter(test).map(group => group.center);
  const candidates = {
    ...analogueCenters,
    ...analogueCandidates(
      'acid',
      [...acids, ...esters],
      x => x.c ?? x.carbonyl,
      x => 'acid' + x.replacement
    ),
    // P-65.1.5.3: also the acids -CS-OOH, -CSe-OOH and -CTe-OOH.
    ...analogueCandidates(
      'peroxyAcid',
      carbonyls.filter(x => x.isPeroxyAcid && neutral(x)),
      x => x.c
    ),
    // P-67.1.1, P-67.1.3.2: the acids of phosphorus are functional parent compounds, themselves or
    // as their esters; their center is the phosphorus.
    ...phosphorusCandidates(phosphorusAcids),
    // An acyl group on the oxygen atom makes an anhydride, or a polycarbonic acid.
    carbonicAcid: carbonicCenters(
      group => !group.hydroxyls.some(isEsterified) && group.hydroxyls.some(({ root }) => root === null)
    ),
    carbonicEster: carbonicCenters(group => group.hydroxyls.some(isEsterified)),
    ...Object.fromEntries(
      Object.entries(suffixEsters).map(([group, links]) => [group, links.map(x => x.center)])
    ),
    // Not provided as a principal group (heteroatomGroupsOutrank).
    boronicAcid: [],
    anhydride: [],
    ester: [],
    ...Object.fromEntries(
      ACYL_HALIDE_CLASSES.map(own => [
        own,
        groups.acylHalides.filter(x => x.class === own).map(x => x.center)
      ])
    ),
    ...(polycarbonic('halide').length ? { carbonicHalide: polycarbonic('halide') } : {}),
    polycarbonicAmide: [...polycarbonic('amide'), ...polycarbonic('hydrazide')],
    ...analogueCandidates('amide', amides, x => x.c),
    ...analogueCandidates(
      'urea',
      nitrogenAnalogues,
      x => x.center,
      x => x.kind
    ),
    guanidine: analogues('guanidine'),
    'guanidine/NN': analogues('guanidine/NN'),
    ...analogueCandidates('hydrazide', hydrazides, x => x.carbonyl),
    imide: [],
    nitrile: nitriles.map(x => x.c),
    ...analogueCandidates('aldehyde', aldehydes, x => x.c),
    ...analogueCandidates('ketone', ketones, x => x.c),
    alcohol: hydroxyCarbons,
    thiol: thiols.filter(x => x.kind === 'thiol' && neutral(x)).map(x => x.center),
    selenol: thiols.filter(x => x.kind === 'selenol').map(x => x.center),
    tellurol: thiols.filter(x => x.kind === 'tellurol').map(x => x.center),
    ...peroxolCandidates(peroxols.filter(neutral)),
    amine: amines,
    imine: imines.filter(neutral).map(x => x.c)
  };
  return { candidates, suffixEsters, acids, amides, acidHalides, aldehydes };
}
/* The senior class with candidates: {kind, centers}, the kind null when there is none. P-43.1 (Table 4.3): -CS-OH is
   senior to -CO-SH, which is then a prefix (sulfanilcarbonil). */
function seniorCandidates(candidates) {
  const [kind = null] = Object.keys(candidates)
    .filter(group => candidates[group]?.length && classRank(group) >= 0)
    .sort((a, b) => classRank(a) - classRank(b));
  return { kind, centers: kind ? candidates[kind].slice() : [] };
}
/* P-65.1.2.1, P-66.1.1.1, P-66.5.1.1, P-66.6.1.1: a chain-end suffix expresses at most the two ends of a chain; more
   groups of the class take the attached suffix (-carboxylic acid…) on the carbon atoms that bear them
   (propane-1,2,3-tricarboxylic acid). Null when they cannot. */
function withAttachedSuffix(view, { kind, centers }) {
  const form = suffixForm(kind);
  if (!form?.attachedForm || centers.length <= 2 || mostGroupsOnOneChain(view, centers) <= 2)
    return { kind, centers, attachedGroups: [] };
  const centerSet = new Set(centers),
    attachedGroups = attachGroupsToParent(view, centers, atom => !centerSet.has(atom));
  return (
    attachedGroups && {
      kind: form.attachedForm,
      centers: attachedGroups.map(group => group.attachment),
      attachedGroups
    }
  );
}
/* P-66.1.6.1.4, P-66.4.1.2.2: whether two ureas or two guanidines share a nitrogen atom, outside the chains of those
   names. */
const hasCondensedUreas = (view, { nitrogenAnalogues }) =>
  nitrogenAnalogues.some(
    (group, k) =>
      ['urea', 'guanidine'].includes(oxygenKind(group.kind)) &&
      nitrogenAnalogues.some(
        (other, j) =>
          j > k &&
          oxygenKind(other.kind) === oxygenKind(group.kind) &&
          !(group.kind === 'guanidine' && isIminoLink(view, group, other)) &&
          other.nitrogens.some(nitrogen => group.nitrogens.includes(nitrogen))
      )
  );
/* P-65.1.3.1, P-66.4: an analogue of an acid or amide that is not provided (an imidic ester, an amidrazone, an
   isothiourea) must be below the principal group; so must every one of them beside an ion. Whether one is not. */
const hasUnprovidedAnalogue = ({ atoms }, { nitrogenAnalogues }, { kind, centers, ions }) =>
  nitrogenAnalogues.some(
    group =>
      (ions &&
        !centers.includes(group.center) &&
        [group.center, ...group.atoms].some(atom => atoms[atom].q) &&
        !(ions.charge < 0 && atoms[group.center].q === 0 && !group.atoms.some(atom => atoms[atom].q < 0))) ||
      (group.kind === null && (!kind || classRank(group.seniority) <= seniorityOf(kind)))
  );
function findPrincipalCharacteristicGroup(view, groups, suffixesOnly) {
  const { atoms, adj } = view,
    { carbonyls, olateCarbons = [], amineGroups: allAmineGroups } = groups;
  // P-41, P-72, P-73: an anion is senior to a cation, and a cation to every neutral class; among
  // ions, the class of the neutral group decides. A structure with both (a zwitterion, P-74) and an
  // ionic group of another class than the principal one (an "oxido" or "carboxylato" prefix) are
  // not provided.
  const ions = suffixesOnly ? undefined : ionicCandidates(view, groups, olateCarbons);
  if (ions === null) return null;
  const charge = ions?.charge ?? 0,
    amineGroups = ions?.oxides
      ? ions.oxides
      : allAmineGroups.filter(group => (group.charge ?? 0) === charge && group.oxide === undefined);
  // P-65.6.3.2.1: when esters are the senior class, an ester is named from its acid: the acid
  // component is chosen and numbered as the parent acid would be, and the organyl groups on its
  // oxygen atoms are cited as separate words (butanodioato de dimetila). The other ester groups
  // are prefixes (acyloxy, alkoxycarbonyl; P-65.6.3.3.4.2). Below a senior class, every ester
  // group is a prefix.
  const esters =
    ions || hasClassSeniorToEster(atoms, adj, groups.formicLinks)
      ? []
      : esterLinks(
          view,
          carbonyls.filter(
            x =>
              !groups.carbonicAcids.some(group => group.center === x.c) &&
              !x.esterO.some(oxygen => groups.formicLinks.has(oxygen))
          )
        );
  if (!esters) return null;
  const found = neutralCandidates(view, groups, esters, amineGroups),
    { acids, amides, acidHalides, aldehydes } = found,
    senior = ions ?? seniorCandidates(found.candidates),
    chosen = senior && withAttachedSuffix(view, senior);
  if (!chosen) return null;
  const { centers, attachedGroups } = chosen;
  let { kind } = chosen;
  if (kind && centers.length > IUPAC_MAX_MULTIPLIER_COUNT) return null;
  // An ester is ranked as such, not as the acid it is named from.
  if (
    !ions &&
    !suffixesOnly &&
    heteroatomGroupsOutrank(view, groups, oxygenKind(kind) === 'acid' && esters.length ? 'ester' : kind)
  )
    return null;
  const derived = found.suffixEsters[kind] ?? null;
  if (derived) {
    // Two groups on one atom would need locants of their own.
    if (new Set(centers).size !== centers.length) return null;
    kind = ACID_OF_ESTER[kind];
  }
  // Named by acyl-halides.js, carbonic-acids.js, polycarbonic-acids.js and carbonohydrazonic-amides.js.
  if ([...ACYL_HALIDE_CLASSES, ...CARBONIC_CLASSES, 'polycarbonicAmide', 'guanidine/NN'].includes(kind))
    return {
      ...{ kind, charge, centers, acids: [], amides: [], acidHalides: [], aldehydes: [], amineGroups: [] },
      ...{ oxides: null, ringOxide: null, skeletalIons: [], esters: [], attachedGroups: [] }
    };
  if (seniorityOf(kind) >= seniorityOf('polycarbonicAmide') && hasCondensedUreas(view, groups)) return null;
  if (hasUnprovidedAnalogue(view, groups, { kind, centers, ions })) return null;
  return {
    kind,
    // P-72, P-73: the charge of the principal groups (−1 anions, +1 cations, 0 neutral groups).
    charge,
    centers,
    acids,
    amides,
    acidHalides,
    aldehydes,
    amineGroups: kind === 'amine' ? amineGroups : [],
    // P-62.5: the amine groups whose nitrogen bears an oxide, or null.
    oxides: ions?.oxides ?? null,
    // The O⁻ of a ring nitrogen oxide, whose nitrogen is the center.
    ringOxide: ions?.ringOxide ?? null,
    // P-73.5, P-74.1: the charged skeletal atoms of the parent cited before the suffix, [{kind, atom}].
    skeletalIons: ions?.skeletalIons ?? [],
    // Those of the senior class only: beside an ester, a thioester is a prefix.
    esters: derived ?? esters.filter(link => 'acid' + link.replacement === (suffixForm(kind)?.class ?? kind)),
    attachedGroups
  };
}
/* The O⁻ atom on a cationic ring nitrogen (piridina 1-óxido), or undefined. */
function ringOxideOf({ atoms, adj }, groups, nitrogen) {
  if (atoms[nitrogen].el !== 'N' || !groups.cyclicAtoms.has(nitrogen)) return undefined;
  return adj[nitrogen].find(
    edge =>
      edge.o === 1 &&
      atoms[edge.i].el === 'O' &&
      atoms[edge.i].q === -1 &&
      adj[edge.i].every(other => other.i === nitrogen || atoms[other.i].el === 'H')
  )?.i;
}
/* P-63.4.2: the peroxols and their chalcogen analogues, by class. */
const peroxolCandidates = groups =>
  Object.fromEntries(
    ['hydroperoxide', ...PEROXOL_KINDS].map(kind => [
      kind,
      groups.filter(group => group.kind === kind).map(group => group.center)
    ])
  );
const ANIONIC_PREFIX_KINDS = new Set(['sulfonicAcid', 'sulfinicAcid', 'alcohol', 'thiol']);
/* P-72.2.2.2, P-73.1.2: the ionic groups (charged forms of characteristic groups):
   {kind (the neutral class, P-41), charge, centers} for the senior ones, undefined when there is
   none, null when they cannot be expressed here (anions with cations, or ionic groups of more
   than one class). */
function ionicCandidates(view, groups, olateCarbons) {
  const { carbonyls, oxoacidGroups, thiols, peroxols, amineGroups } = groups,
    charged = group => (group.charge ?? 0) !== 0,
    anions = {
      acid: carbonyls.filter(x => x.isAcid && charged(x)).map(x => x.c),
      peroxyAcid: carbonyls.filter(x => x.isPeroxyAcid && x.chalcogen === 'O' && charged(x)).map(x => x.c),
      sulfonicAcid: oxoacidGroups.filter(x => x.kind === 'sulfonicAcid' && charged(x)).map(x => x.center),
      sulfinicAcid: oxoacidGroups.filter(x => x.kind === 'sulfinicAcid' && charged(x)).map(x => x.center),
      // An O⁻ on a carbonyl carbon belongs to a carboxylate.
      alcohol: olateCarbons.filter(c => !carbonyls.some(x => x.c === c)),
      thiol: thiols.filter(charged).map(x => x.center),
      ...peroxolCandidates(peroxols.filter(charged)),
      amine: amineGroups.filter(group => group.charge < 0).flatMap(group => group.roots),
      imine: groups.imines.filter(group => group.charge < 0).map(x => x.c),
      // P-72.2.2.1: a skeletal atom that has lost a hydron (metaneto, piridin-1(2H)-eto).
      ide: skeletalIons(view, groups, -1),
      // P-72.3: one that has gained a hydride (boranueto).
      uide: skeletalIons(view, groups, -1, { hydrideAdded: true })
    },
    cations = {
      // P-73.1.2.1: cations of amides and nitriles (benzamídio, benzonitrílio).
      amide: carbonyls.filter(x => x.isAmide && x.charge > 0).map(x => x.c),
      nitrile: groups.nitriles.filter(x => x.charge > 0).map(x => x.c),
      amine: amineGroups.filter(group => group.charge > 0).flatMap(group => group.roots),
      imine: groups.imines.filter(group => group.charge > 0).map(x => x.c),
      // P-73.1.1.2: a ring atom that has gained a hydron (piridin-1-io): a cationic heteroatom
      // with one bond more than its standard bonding number. Its locant is that of the suffix.
      ium: skeletalIons(view, groups, 1),
      // P-73.2.2.1: a carbon atom that has lost a hydride (propan-2-ílio).
      ylium: skeletalIons(view, groups, 1, { carbocation: true }),
      // P-73.2.2.3: a diazonium group (benzenodiazônio).
      diazonium: (groups.diazoniums ?? []).map(group => group.center)
    };
  // P-73.1.2.2: an iminium whose carbon also bears an amino or hydroxy group is the cation of an
  // amidine, guanidine, urea or imidic acid (benzamidium, guanidinium, uronium,
  // (1-hidroxietilideno)azânio), not provided: refused rather than an iminium name. Beside an anion it is a
  // prefix (P-74.1.3).
  const { atoms, adj } = view;
  if (
    !Object.values(anions).some(list => list.length) &&
    cations.imine.some(c => adj[c].some(edge => edge.o === 1 && ['N', 'O', 'S'].includes(atoms[edge.i].el)))
  )
    return null;
  // P-62.5, P-68.3.1.3.3.2: the oxide of a ring nitrogen is a zwitterion too, senior to every
  // characteristic group: the ring is the parent, followed by "1-óxido" (4-carboxipiridina
  // 1-óxido), and the groups are prefixes. Two of them, or one with other ions, are not provided.
  const ringOxides = cations.ium.filter(atom => ringOxideOf(view, groups, atom) !== undefined);
  if (ringOxides.length) {
    const others = [anions, cations].flatMap(table => Object.values(table)).flat();
    if (others.length > 1 || amineGroups.some(group => group.oxide !== undefined)) return null;
    return {
      kind: 'ium',
      charge: 1,
      centers: ringOxides,
      ringOxide: ringOxideOf(view, groups, ringOxides[0])
    };
  }
  const present = table => Object.keys(table).filter(kind => table[kind].length),
    anionKinds = present(anions),
    cationKinds = present(cations);
  // P-74.1.3, P-73.6: in a zwitterion the anion is the parent and the cationic part is a prefix
  // (azanioil, (N,N-dimetilmetanaminioil)acetato, 2-(trimetilfosfanioil)propan-2-eto). Provided
  // for cationic centers outside rings that are named as aminium or mononuclear cations. P-74.1.1,
  // P-74.1.2: a cationic ring atom (-io) is cited in the parent before the anionic suffix
  // (piridin-1-io-2-carboxilato), so it must be in the parent (substitutive.js); so must a carbocation.
  const skeletal = [],
    citeInParent = (kind, atoms) => skeletal.push(...atoms.map(atom => ({ kind, atom })));
  if (anionKinds.length && cationKinds.length) {
    if (!cationKinds.every(kind => ['amine', 'imine', 'ium', 'ylium'].includes(kind))) return null;
    citeInParent(
      'ium',
      cations.ium.filter(atom => groups.cyclicAtoms.has(atom))
    );
    citeInParent('ylium', cations.ylium);
    cationKinds.length = 0;
  }
  // P-73.7: with cationic centers that cannot all be in one parent, the parent cation has (a) the
  // most cationic centers, then (c) the senior element (N > P > As > Sb > O > S > Se > Te); the
  // others are cationic prefixes (P-73.6: 6-(dimetilsulfanioil)-N,N,N-trimetil-hexan-1-amínio,
  // [6-(dimetilsulfanioil)hexil]tri(metil)fosfânio). Provided for aminium and mononuclear
  // cations outside rings, and in rings by ringCationParent: an aminium parent holds at least as many centers as a mononuclear one
  // (one) and its nitrogen is the senior element. Two mononuclear centers of the senior element
  // make a multiplicative name (P-73.5.1.1), not provided.
  if (!anionKinds.length && cationKinds.includes('ium')) {
    const acyclic = cations.ium.filter(atom => !groups.cyclicAtoms.has(atom));
    if (cationKinds.length > 1 && !acyclic.length) {
      const parent = cationKinds.length === 2 ? ringCationParent(view, cations, cationKinds) : null;
      if (!parent) return null;
      citeInParent('ium', parent.cited);
      cationKinds.splice(0, cationKinds.length, parent.kind);
      cations[parent.kind] = parent.centers;
    } else if (cationKinds.length > 1) {
      if (
        !cationKinds.every(kind => kind === 'amine' || kind === 'ium') ||
        acyclic.length !== cations.ium.length
      )
        return null;
      cationKinds.splice(0, cationKinds.length, 'amine');
    } else if (
      cations.ium.length > 1 &&
      acyclic.length === cations.ium.length &&
      !areInReplacementChain(view, acyclic)
    ) {
      const rank = atom => CATION_ELEMENT_SENIORITY.indexOf(view.atoms[atom].el),
        best = Math.min(...acyclic.map(rank)),
        senior = acyclic.filter(atom => rank(atom) === best);
      if (best < 0 || senior.length !== 1) return null;
      cations.ium = senior;
    }
  }
  // P-73.7 (a), (d): an amidium or nitrilium parent with aminium centers. All of its centers are
  // nitrogen atoms; the parent has the most cationic centers (a), and among parents with as many,
  // the senior class (d: amidium > nitrilium > aminium; 3-(3-azanioilciclopentil)propanamídio).
  // Amidium and nitrilium groups have no prefix here, so every one must be in the parent: it is
  // the parent cation when it holds at least as many centers as there are aminium groups.
  const nitrogenCation = ['amide', 'nitrile'].find(kind => cationKinds.includes(kind));
  if (!anionKinds.length && nitrogenCation && cationKinds.length > 1) {
    const aminium = amineGroups.filter(group => group.charge > 0).length;
    if (
      cationKinds.length !== 2 ||
      !cationKinds.includes('amine') ||
      cations[nitrogenCation].length < aminium
    )
      return null;
    cationKinds.splice(0, cationKinds.length, nitrogenCation);
  }
  // P-62.5, P-41: an amine oxide is placed with the zwitterions, senior to cations and to every
  // neutral class; it is named as its amine with "N-óxido", the other amino groups as prefixes. So are the
  // oxides that are not on the parent ([dimetil(oxo)-λ⁵-azanil]metil), and all of them below an anion. Those of
  // imines and nitriles are parents of other names (imine-oxides.js). An oxide beside a cation is not provided.
  const oxides = amineGroups.filter(group => group.oxide !== undefined),
    allOxides = acyclicOxides(view, groups.cyclicAtoms);
  if ((oxides.length || allOxides.length) && !anionKinds.length) {
    if (!oxides.length || cationKinds.length) return null;
    return { kind: 'amine', charge: 0, centers: oxides.flatMap(group => group.roots), oxides };
  }
  const [table, kinds, charge] = anionKinds.length ? [anions, anionKinds, -1] : [cations, cationKinds, 1];
  if (!kinds.length) return undefined;
  // P-72.5.2, P-72.5.3: the carbanions and hydride adducts of the parent are cited before its other anionic
  // suffix (ciclo-hexan-1-eto-4-sulfonato), "-ueto" after "-eto".
  if (charge < 0 && kinds.length > 1)
    for (const kind of ['ide', 'uide']) {
      if (!kinds.includes(kind) || kinds.length === 1) continue;
      citeInParent(kind, anions[kind]);
      kinds.splice(kinds.indexOf(kind), 1);
    }
  // P-72.6: the senior anion is the parent; the others are prefixes (4-oxidobenzoato), provided for
  // those of ANIONIC_PREFIX_KINDS. The keys of the table are in the order of the classes (P-41).
  if (kinds.length > 1 && (charge > 0 || !kinds.slice(1).every(kind => ANIONIC_PREFIX_KINDS.has(kind))))
    return null;
  return { kind: kinds[0], charge, centers: table[kinds[0]].slice(), skeletalIons: skeletal };
}
/* P-73.4: whether the cationic atoms are in one chain named by skeletal replacement
   (3,12-dimetil-6,9-dioxa-3,12-ditiatetradecano-3,12-di-io). */
const areInReplacementChain = ({ atoms, adj }, cationic) =>
  replacementChainPaths(atoms, adj, () => true, cationic).some(({ path }) =>
    cationic.every(atom => path.includes(atom))
  );
/* P-73.7: the parent of the cations of rings beside aminium groups or carbocations: {kind, centers, cited (the
   ring atoms that may be cited before the suffix)}, or null. (a) The ring system or the chain with the most
   centers; then (b) that of the carbocations, and (d) that of the suffix, aminium. */
function ringCationParent(view, cations, kinds) {
  const other = kinds.find(kind => kind !== 'ium');
  if (!['amine', 'ylium'].includes(other)) return null;
  const { adj, heavy } = view,
    { isRingBond } = perceiveRings(new Set(heavy), adj),
    units = new Map(),
    // The atoms joined to this one by ring bonds only, or by bonds outside rings only.
    unitOf = start => {
      if (units.has(start)) return units.get(start);
      const cyclic = adj[start].some(edge => isRingBond(start, edge.i)),
        members = [start];
      for (const atom of members)
        for (const edge of adj[atom])
          if (
            isRingBond(atom, edge.i) === cyclic &&
            !members.includes(edge.i) &&
            (cyclic ||
              (view.atoms[edge.i].el === 'C' && !adj[edge.i].some(next => isRingBond(edge.i, next.i))))
          )
            members.push(edge.i);
      const unit = { cyclic, ium: [], others: [] };
      for (const atom of members) units.set(atom, unit);
      return unit;
    };
  for (const atom of cations.ium) unitOf(atom).ium.push(atom);
  for (const atom of cations[other]) unitOf(atom).others.push(atom);
  const all = [...new Set([...cations.ium, ...cations[other]].map(unitOf))],
    size = unit => unit.ium.length + unit.others.length,
    most = Math.max(...all.map(size)),
    // Two centers of an acyclic group are always in one chain; more may not be.
    sure = all.filter(unit => size(unit) === most && (unit.cyclic || size(unit) <= 2)),
    senior = sure.filter(unit => unit.others.length === Math.max(...sure.map(item => item.others.length)));
  if (sure.length !== all.filter(unit => size(unit) === most).length) return null;
  const centers = senior.flatMap(unit => unit.others);
  if (centers.length) return { kind: other, centers, cited: senior.flatMap(unit => unit.ium) };
  return { kind: 'ium', centers: senior.flatMap(unit => unit.ium), cited: [] };
}
/* P-41, P-67.1, P-68.1: hydroxy groups on boron or phosphorus and amino groups on phosphorus make
   acids and amides of their own (ácido dimetilfosfinoso, ácido metilborônico), not provided here
   as the senior class; below one they are prefixes (ácido 3-(hidroxifosfanil)propanoico). So is
   silicic acid, Si(OH)4, with its esters (P-68.2.4). Whether one of them is at least as senior as
   the chosen class: then the structure is refused. */
const HETEROATOM_GROUP_CLASSES = Object.freeze({
  O: { P: 'phosphonicAcid', As: 'phosphonicAcid', Sb: 'phosphonicAcid', B: 'boronicAcid' },
  N: { P: 'amine', As: 'amine', Sb: 'amine' }
});
/* P-68.4.1.1, P-68.4.2.1: whether an atom ends a chain of three or more identical chalcogen atoms, or of alternating
   ones, a parent hydride (metiltrissulfano, metilditioxano), and so is no characteristic group. */
function endsChalcogenChain({ atoms, adj }, atom) {
  if (isHydrideRun(chalcogenRun(atom, adj, atoms), atoms)) return true;
  const next = (from, before) =>
      adj[from].find(edge => edge.i !== before && edge.o === 1 && atoms[edge.i].el === atoms[atom].el)?.i,
    second = next(atom);
  return second !== undefined && next(second, atom) !== undefined;
}
function heteroatomGroupsOutrank(view, groups, kind) {
  const { atoms, adj } = view,
    // The acids of phosphorus(V) and their partial esters are candidates of their own.
    perceived = new Set(groups.phosphorusAcids.map(item => item.phosphorus)),
    chosen = kind ? classRank(kind) : Infinity;
  if (chosen < 0) return false;
  for (const [atom, { el, q }] of atoms.entries()) {
    // P-63.4.2: an analogue of the peroxols on another atom than carbon (metildissulfanol, P-68.4.2).
    if (CHALCOGENS.includes(el) && !q && view.hydrogenCount(atom) === 1) {
      const [link] = heavyEdges(atom, adj, atoms);
      if (
        CHALCOGENS.includes(atoms[link?.i]?.el) &&
        atoms[link.i].el + el !== 'OO' &&
        !endsChalcogenChain(view, atom) &&
        !groups.peroxols.some(({ oxygens }) => oxygens[1] === atom) &&
        heavyEdges(link.i, adj, atoms).every(edge => edge.o === 1) &&
        classRank('hydroperoxide') <= chosen
      )
        return true;
    }
    const classes = HETEROATOM_GROUP_CLASSES[el];
    if (!classes || q || groups.cyclicAtoms.has(atom)) continue;
    const heavy = heavyEdges(atom, adj, atoms);
    // A hydroxy group: one heavy neighbor by a single bond; an amino group: no multiple bond.
    if (heavy.some(edge => edge.o !== 1)) continue;
    if (el === 'O' && (heavy.length !== 1 || view.hydrogenCount(atom) !== 1)) continue;
    for (const edge of heavy) {
      const group = classes[atoms[edge.i].el];
      // On a ring atom it is an alcohol (characteristic-groups.js).
      if (!group || (el === 'O' && (perceived.has(edge.i) || groups.cyclicAtoms.has(edge.i)))) continue;
      // P-42: phosphorus is senior to arsenic and antimony in acids of one type.
      const isJunior = el === 'O' && ['As', 'Sb'].includes(atoms[edge.i].el) && perceived.size > 0;
      if (classRank(group) < chosen + (isJunior ? 0 : 1)) return true;
    }
  }
  return false;
}
/* P-51.4.1.1: the heteroatoms that are part of the principal characteristic groups, those bonded to
   their carbon atoms. The nitrogen atoms of amines are not listed: a chain may hold some of them
   when it bears as many amino groups as a carbon chain would (P-51.4.1.3:
   3,6,9,12-tetraazatetradecane-1,14-diamine; parent-hydride.js). */
export function principalHeteroatoms(view, groups, { kind, centers, attachedGroups = [] }) {
  const { atoms, adj } = view,
    own = oxygenKind(suffixForm(kind)?.class ?? kind),
    beside = (atom, orders) =>
      adj[atom]
        .filter(edge => ['O', 'S', 'Se', 'Te', 'N'].includes(atoms[edge.i].el) && orders.includes(edge.o))
        .map(edge => edge.i);
  // Those of a sulfur, selenium or tellurium group are beyond its central atom.
  const pattern = ANALOGUE_SUFFIX_FORMS[own]?.pattern;
  if (pattern && pattern.element !== 'C')
    return new Set(
      groups.oxoacidGroups.filter(group => group.kind === own).flatMap(group => group.nitrogens)
    );
  if (own === 'imine') return new Set(centers.flatMap(center => beside(center, [2])));
  if (!pattern && !CARBON_GROUP_CLASSES.has(own)) return new Set();
  const carbons = attachedGroups.length ? attachedGroups.map(group => group.carbon) : centers;
  return new Set(carbons.flatMap(carbon => beside(carbon, [1, 2, 3])));
}
/* P-51.4.1.1: whether the phosphorus and sulfur atoms of acids can be heterounits of a chain: the principal
   group of the structure is of another, senior class. */
export const acidCentersJoinChains = ({ kind }) =>
  Boolean(kind) && !phosphorusParentKind(kind) && countsAcidCenters();
/* The classes whose groups hold a carbon atom with their heteroatoms on it. */
const CARBON_GROUP_CLASSES = new Set([
  'acid',
  'peroxyAcid',
  'acidHalide',
  'amide',
  'urea',
  'guanidine',
  'hydrazide'
]);
/* P-51.4.1.1: an acyclic chain with four or more heterounits (hetero-chains.js) is named by
   skeletal replacement (2,4,6,8-tetrassiladecano; replacement-chains.js). Whether some
   path of acyclic atoms holds four of them, with a silicon, phosphorus or boron atom among them,
   and a carbon atom: the substitutive name would not be the preferred one. (Chains of O, S and N alone
   are named substitutively.) A phosphorus acid or ester that is the parent, with
   its oxygen atoms, belongs to no chain: only its organyl groups are examined (P-51.4: dimethyl
   2,4,6,8-tetrasilanonan-1-yl phosphate). `groupsCount`: whether the units of the chain include the atoms that only a
   chain with the principal groups takes, those of phosphono groups and the nitrogen atoms of the amines
   (P-51.4.1.3: N¹,N²-bis(difenilboranil)etano-1,2-diamina, and no diazadiborahexano). */
export function needsReplacementChain(view, groups, principal, groupsCount) {
  const { kind, centers } = principal,
    { atoms, adj, heavy } = view,
    parents = phosphorusParentKind(kind) ? centers : [],
    parentAtoms = new Set(
      groups.phosphorusAcids
        .filter(({ phosphorus }) => parents.includes(phosphorus))
        .flatMap(({ phosphorus, oxo, hydroxyls, links }) => [
          phosphorus,
          oxo,
          ...hydroxyls,
          ...links.map(link => link.oxygen)
        ])
        // Those of the principal groups of carbon too.
        .concat(
          (principal.esters ?? []).map(({ oxygen }) => oxygen),
          [...principalHeteroatoms(view, groups, principal)],
          kind === 'amine' && !groupsCount ? principal.amineGroups.map(({ nitrogen }) => nitrogen) : [],
          kind?.startsWith('carbonic')
            ? groups.carbonicAcids.flatMap(({ center }) =>
                adj[center].filter(edge => atoms[edge.i].el !== 'C').map(edge => edge.i)
              )
            : []
        )
    ),
    special = atom => ['Si', 'P', 'B'].includes(atoms[atom].el),
    // The phosphorus of -P(O)(OH)2 or of its anion, fosfono and fosfonato (P-67.1.4.1.1.1, P-72.6.1), is of
    // a characteristic group, as the sulfur of -SO3H.
    // Below a senior principal group it is a unit of the chain (P-51.4.1.1).
    isPhosphono = atom =>
      !(groupsCount && acidCentersJoinChains(principal)) &&
      atoms[atom].el === 'P' &&
      adj[atom].filter(
        edge => atoms[edge.i].el === 'O' && adj[edge.i].every(({ i }) => i === atom || atoms[i].el === 'H')
      ).length === 3,
    inChain = atom =>
      !parentAtoms.has(atom) &&
      !isPhosphono(atom) &&
      !groups.cyclicAtoms.has(atom) &&
      !['F', 'Cl', 'Br', 'I', 'H'].includes(atoms[atom].el),
    chainHetero = atom =>
      atoms[atom].el !== 'C' &&
      // P-51.4.1.4: a chain may end in silicon, phosphorus or boron, but not in O, S or N, as beside the nitrogen
      // atom of a principal amine.
      (special(atom) || heavyEdges(atom, adj, atoms).filter(edge => inChain(edge.i)).length >= 2);
  if (!heavy.some(atom => special(atom) && inChain(atom))) return false;
  // The units of the runs of heteroatoms before the present one are counted in `units`.
  const walk = (atom, from, units, run, found, carbon) => {
    if (chainHetero(atom)) {
      run = [...run, atoms[atom].el];
      found ||= special(atom);
    } else {
      units += heterounitCount(run);
      run = [];
      carbon ||= atoms[atom].el === 'C';
    }
    if (found && carbon && units + heterounitCount(run) >= 4) return true;
    return adj[atom].some(
      edge => edge.i !== from && inChain(edge.i) && walk(edge.i, atom, units, run, found, carbon)
    );
  };
  return heavy.some(atom => inChain(atom) && walk(atom, -1, 0, [], false, false));
}
/* P-73.7 (c), P-44.1.2: the seniority of the elements of cationic centers. */
const CATION_ELEMENT_SENIORITY = Object.freeze(['N', 'P', 'As', 'Sb', 'Bi', 'O', 'S', 'Se', 'Te']);
/* P-72.2.2.1, P-73.1.1.2, P-73.2.2.1: the skeletal atoms that have lost (charge −1) or gained
   (+1) a hydron, or lost a hydride (+1 on carbon, `carbocation`). A carbon ion has three bonds and
   hydrogens; a heteroatom differs from its standard bonding number by the charge. Anions are
   carbon atoms or ring heteroatoms (not the oxygen or sulfur of an olate, a characteristic group);
   hydron cations are ring heteroatoms. */
const SKELETAL_ION_ELEMENTS = new Set(Object.keys(STANDARD_BONDING_NUMBERS));
function skeletalIons(view, groups, charge, { carbocation = false, hydrideAdded = false } = {}) {
  const { atoms, adj, heavy, hydrogenCount } = view,
    { isRingBond } = perceiveRings(new Set(heavy), adj),
    // The charges of nitro, azido and isocyano prefixes cancel within them (P-61).
    chargeSeparated = chargeSeparatedPrefixAtoms(view);
  return heavy.filter(i => {
    const atom = atoms[i],
      carbon = atom.el === 'C',
      element = baseElement(atom.el),
      standard = bondingNumberOf(atom.el);
    if (atom.q !== charge || !SKELETAL_ION_ELEMENTS.has(element) || chargeSeparated.has(i)) return false;
    const bonds = adj[i].reduce((sum, edge) => sum + edge.o, 0),
      total = bonds + hydrogenCount(i);
    // P-73.3.1: a ring heteroatom with one skeletal bond more than in the neutral heterocycle has lost a
    // hydride from its next bonding number (5λ⁵-quinolizin-5-ílio).
    // P-73.2.2.1: so has an acyclic one with one bond less (trifenilsilílio).
    const hydrideLost =
      charge > 0 &&
      (carbon ||
        (total === standard - 1 &&
          (groups.cyclicAtoms.has(i) ||
            (atom.el in MONONUCLEAR_YLIUM_STEMS &&
              adj[i].every(edge => edge.o === 1 && atoms[edge.i].el !== atom.el)))));
    if (charge > 0 && hydrideLost !== carbocation) return false;
    if (hydrideLost && !carbon) return true;
    // P-73.2.3: a cationic center double-bonded to a chalcogen is an acylium (etenossulfinílio,
    // dimetilfosfinoílio), not provided: not an oxo-substituted sulfânio or fosfânio.
    // Nor is an anion with such a bond: fenil(oxo)-λ⁴-sulfaneto.
    if (
      (charge > 0 || hydrideAdded) &&
      adj[i].some(edge => edge.o === 2 && CHALCOGENS.includes(atoms[edge.i].el))
    )
      return false;
    // An acyclic heteroatom cation is a mononuclear parent (P-73.1.1.1: trimetilsulfânio), unless
    // it is a nitrogen bonded to carbon (an aminium, P-73.1.2) or bonded to an atom of its own
    // element (a chain: trimetiltrissulfan-2-io, heteroatom-ions.js).
    if (!carbon && !groups.cyclicAtoms.has(i)) {
      const stems =
        charge > 0 ? MONONUCLEAR_CATION_STEMS : MONONUCLEAR_ANION_STEMS[hydrideAdded ? 'uide' : 'ide'];
      if (!stems[atom.el]) return false;
      if (isHydraziniumCenter(i, view, groups)) return charge > 0;
      if (adj[i].some(edge => atoms[edge.i].el === atom.el)) return false;
      if (atom.el === 'N' && charge > 0 && adj[i].some(edge => atoms[edge.i].el === 'C')) return false;
      if (atom.el === 'N' && charge < 0 && !adj[i].some(edge => isAcylAtom(edge.i, view))) return false;
    }
    if (!Number.isInteger(bonds) || total !== standard + (carbon ? -1 : hydrideAdded ? 1 : charge))
      return false;
    if (carbon && hydrideAdded) return false;
    // An ion at a fusion atom of an unsaturated ring system (quinolizin-5-io, P-25) is named by
    // fusion nomenclature, which does not admit a charged fusion atom: refused, rather than a
    // von Baeyer name (1-azabiciclo[4.4.0]deca-…-pentaen-1-io) that is not the PIN.
    // Only ring bonds count: a ring substituent on the atom (1-fenilpiperidin-1-io) does not make
    // it a fusion atom.
    const ringNeighbors = adj[i].filter(edge => isRingBond(i, edge.i));
    return !(
      groups.cyclicAtoms.has(i) &&
      ringNeighbors.length > 2 &&
      unsaturatedRingSystem(view, isRingBond, i)
    );
  });
}
/* Whether the ring system of `start` (the atoms it reaches through ring bonds) has a multiple
   ring bond. */
function unsaturatedRingSystem({ adj }, isRingBond, start) {
  const seen = new Set([start]),
    queue = [start];
  for (const atom of queue)
    for (const edge of adj[atom]) {
      if (!isRingBond(atom, edge.i)) continue;
      if (edge.o > 1) return true;
      if (!seen.has(edge.i)) {
        seen.add(edge.i);
        queue.push(edge.i);
      }
    }
  return false;
}
/* P-65.6.1: the ester groups R-CO-O-R′: [{carbonyl, oxygen, root}], root being the atom of
   the organyl group R′ bonded to the oxygen (isEsterRoot). Null when an ester closes a ring through its organyl
   group (lactones are named as heterocycles; macrocyclic ones are not provided). */
function esterLinks(view, carbonyls) {
  const { atoms, adj } = view,
    links = [];
  for (const group of carbonyls.filter(item => item.isEster)) {
    const [oxygen] = group.esterO,
      root = adj[oxygen].find(edge => edge.i !== group.c && atoms[edge.i].el !== 'H')?.i;
    if ((atoms[oxygen].q || 0) !== 0 || root === undefined) return null;
    if (collectSubstituentAtoms(root, new Set([oxygen]), adj, atoms).includes(group.c)) return null;
    // P-65.5.2: an acyl thiocyanate is no ester of a cyano group.
    if (adj[root].some(edge => edge.o === 3 && atoms[edge.i].el === 'N')) return null;
    links.push({ carbonyl: group.c, oxygen, root, replacement: group.replacement });
  }
  return links;
}
/* The class (P-41) of the senior groups expressed by suffixes, those of heteroatoms aside (oxoacids.js):
   undefined when there is none, null when it cannot be told. */
export function seniorSuffixClass(view, groups) {
  const principal = selectPrincipalCharacteristicGroup(view, groups, { suffixesOnly: true });
  if (!principal) return null;
  if (principal.esters.length) return 'ester';
  return principal.kind ? (suffixForm(principal.kind)?.class ?? principal.kind) : undefined;
}
/* P-65.1.2.2.1: the largest number of groups (carbon atoms `centers`) linked to one unbranched
   chain. Groups on a ring, or on chains that a ring or a heteroatom separates, are not on one chain. */
function mostGroupsOnOneChain(view, centers) {
  const { atoms, adj, heavy } = view,
    groupCarbons = new Set(centers),
    { ringAtoms } = perceiveRings(new Set(heavy), adj),
    inChain = atom => atoms[atom].el === 'C' && !groupCarbons.has(atom) && !ringAtoms.has(atom),
    linked = atom => adj[atom].filter(edge => groupCarbons.has(edge.i)).length;
  const mostFrom = (atom, previous) =>
    linked(atom) +
    Math.max(
      0,
      ...adj[atom].filter(edge => edge.i !== previous && inChain(edge.i)).map(edge => mostFrom(edge.i, atom))
    );
  return Math.max(0, ...atoms.map((_, atom) => (inChain(atom) ? mostFrom(atom, -1) : 0)));
}
/* The carbon atoms of principal groups (centers) with the parent atoms they are bonded to:
   [{carbon, attachment}], or null when one has no single-bonded skeletal neighbor that `onParent`
   accepts. A skeletal neighbor is a carbon or a ring heteroatom (perception.js): a group may sit on
   a ring heteroatom (P-65.1.2.2: pyrrolidine-1-carboxylic acid; P-66.1.1.1.1.3:
   piperidine-1-carboxamide). */
function attachGroupsToParent(view, centers, onParent, anyAtom = false) {
  const { adj, atoms } = view,
    ringHeteroatoms = new Set(skeletalRingHeteroatoms(view)),
    skeletal = atom => anyAtom || atoms[atom].el === 'C' || ringHeteroatoms.has(atom);
  const groups = centers.map(carbon => {
    const edge = adj[carbon].find(item => item.o === 1 && skeletal(item.i) && onParent(item.i));
    return edge ? { carbon, attachment: edge.i } : null;
  });
  return groups.every(Boolean) ? groups : null;
}
/* P-65.1.2, P-66.1.1, P-66.5.1, P-66.6.1: a principal group whose carbon is not in the parent but
   attached to a ring parent is expressed by the -carboxylic acid, -carboxamide, -carbonitrile,
   -carbaldehyde, -carboperoxoic acid suffixes; the center becomes the ring atom. Some suffixes
   also restrict where their carbons may sit on a chain. Returns false when not expressible. */
export function expressPrincipalGroupOnParent(view, groups, principal, parent) {
  const { parentPath, ringCore, isCycle } = parent;
  let { kind, centers, attachedGroups } = principal;
  // P-65.1.2.2.3: the groups of a chain parent that are on its side chains are prefixes
  // (ácido 3-(carboximetil)heptanodioico).
  if (!isCycle && !parent.heteroChain && !parent.mononuclear) {
    const onChain = centers.filter(center => parentPath.includes(center));
    if (onChain.length) centers = onChain;
  }
  if (centers.some(c => !parentPath.includes(c))) {
    // A group of a carbon-containing class attached to a ring parent takes the attached suffix
    // (cyclohexanecarboxylic acid, benzene-1,2-dicarbaldehyde); the centers become ring atoms.
    // So does one attached to a hydrazine parent (P-68.3.1.2.4: hidrazinacarboxamida) or to a chain named
    // by skeletal replacement (P-65.1.2.2.2).
    const attachedForm = suffixForm(kind)?.attachedForm;
    if (!(isCycle || parent.heteroChain || parent.mononuclear || parent.system?.acyclic) || !attachedForm)
      return false;
    attachedGroups = !isCycle
      ? attachGroupsToParent(view, centers, atom => parentPath.includes(atom), true)
      : attachGroupsToParent(view, centers, atom => ringCore.includes(atom));
    if (!attachedGroups) return false;
    centers = attachedGroups.map(group => group.attachment);
    kind = attachedForm;
  }
  // P-67.1.1: an acid of phosphorus is a functional parent compound, its phosphorus the parent,
  // with its organyl groups as prefixes (ácido fenilfosfônico).
  const functionalParent = phosphorusParentKind(kind);
  if (functionalParent) {
    if (!parent.mononuclear) return false;
    kind = functionalParent;
  }
  // A chain-end suffix stands at an end of the parent chain (P-65.1.2.1).
  const chainEnds = [parentPath[0], parentPath[parentPath.length - 1]];
  if (suffixForm(kind)?.form === 'chainEnd' && !centers.every(center => chainEnds.includes(center)))
    return false;
  Object.assign(principal, { kind, centers, attachedGroups });
  return true;
}
