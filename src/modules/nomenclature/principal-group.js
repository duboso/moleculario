import { hasClassSeniorToEster } from './functional-class.js';
import { comparePrefixNames } from './name-tree.js';
import { collectSubstituentAtoms, skeletalRingHeteroatoms } from './perception.js';
import { carbonParentGroupInfo, describeAlkyl } from './substituents.js';
import { IUPAC_FUNCTIONAL_GROUP_SENIORITY, IUPAC_MAX_MULTIPLIER_COUNT, suffixForm } from './suffixes.js';
/* P-41: the principal characteristic group is the senior class present, cited as the suffix.
   Returns {kind, centers, ...} (kind null when the compound has no principal group), or null
   when the principal group cannot be expressed by the operations provided here. */
export function selectPrincipalCharacteristicGroup(view, groups) {
  const { atoms, adj } = view;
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
    hydroxyCarbons,
    amineGroups
  } = groups;
  // P-65.6.3.2.1: an ester that is the principal group is named by functional class nomenclature
  // (nameSimpleEster); here it can only be a subordinate group of a more senior class.
  if (carbonyls.some(group => group.isEster) && !hasClassSeniorToEster(atoms, adj)) return null;
  let amines = amineGroups.filter(group => group.roots.length === 1).map(group => group.roots[0]),
    principalAmine = null;
  if (amineGroups.length === 1 && amineGroups[0].roots.length > 1) {
    const ringHeteroatoms = new Set(skeletalRingHeteroatoms(view)),
      group = amineGroups[0],
      options = group.roots.map(root => ({
        root,
        info: carbonParentGroupInfo(root, group.nitrogen, adj, atoms, ringHeteroatoms)
      }));
    const disjoint = options.every((option, i) =>
      options
        .slice(0, i)
        .every(
          previous =>
            !previous.info ||
            ![...(option.info?.component || [])].some(atom => previous.info.component.has(atom))
        )
    );
    if (disjoint && options.every(option => option.info)) {
      // P-44.1.2.2 and P-44.3 (ring, chain length, unsaturation, suffix locant), then P-45.2:
      // more substituent prefixes, lower prefix locants, then the prefix first in alphanumerical order.
      const prefixesOf = option => (option.info.alkylInfo ? option.info.alkylInfo.prefixes : []);
      const prefixLocants = option =>
        prefixesOf(option)
          .map(prefix => prefix.loc)
          .sort((a, b) => a - b);
      const prefixNames = option =>
        prefixesOf(option)
          .map(entry => entry.prefix.text)
          .sort(comparePrefixNames);
      const compareLists = (left, right, compare) => {
        for (let i = 0; i < Math.max(left.length, right.length); i++) {
          if (left[i] === undefined || right[i] === undefined) return left.length - right.length;
          const difference = compare(left[i], right[i]);
          if (difference) return difference;
        }
        return 0;
      };
      const compareParents = (a, b) =>
        Number(b.info.ringParent) - Number(a.info.ringParent) ||
        b.info.parentLength - a.info.parentLength ||
        b.info.unsaturationCount - a.info.unsaturationCount ||
        a.info.attachmentLocant - b.info.attachmentLocant ||
        prefixesOf(b).length - prefixesOf(a).length ||
        compareLists(prefixLocants(a), prefixLocants(b), (x, y) => x - y) ||
        compareLists(prefixNames(a), prefixNames(b), comparePrefixNames);
      options.sort(compareParents);
      const tied = options.filter(option => compareParents(option, options[0]) === 0),
        sameParent = tied.every(option => option.info.alkylName === tied[0].info.alkylName);
      if (sameParent) {
        const selected = options[0],
          sideOptions = options.filter(option => option !== selected);
        if (sideOptions.every(option => option.info.alkylName)) {
          principalAmine = {
            nitrogen: group.nitrogen,
            attachment: selected.root,
            otherRoots: options.filter(option => option !== selected).map(option => option.root),
            nSubstituents: options.filter(option => option !== selected).map(option => option.info.alkylName),
            auxiliaryCarbons: new Set(
              options
                .filter(option => option !== selected)
                .flatMap(option =>
                  collectSubstituentAtoms(option.root, new Set([group.nitrogen]), adj, atoms)
                )
            )
          };
          amines = [selected.root];
        }
      }
    }
  }
  let principalImine = null;
  if (imines.length === 1 && imines[0].nSubRoots.length === 1) {
    const group = imines[0],
      root = group.nSubRoots[0],
      name = describeAlkyl(root, new Set([group.n]), adj, atoms),
      side = collectSubstituentAtoms(root, new Set([group.n]), adj, atoms);
    if (name && !side.includes(group.c))
      principalImine = { nitrogen: group.n, root, name, auxiliaryCarbons: new Set(side) };
  }
  let kind = null,
    centers = [];
  const acids = carbonyls.filter(x => x.isAcid),
    amides = carbonyls.filter(x => x.isAmide),
    acidHalides = carbonyls.filter(x => x.isAcidHalide);
  const aldehydes = carbonyls.filter(x => x.isAldehyde),
    ketones = carbonyls.filter(x => x.isKetone);
  const functionalGroupCandidates = {
    acid: acids.map(x => x.c),
    peroxyAcid: carbonyls.filter(x => x.isPeroxyAcid).map(x => x.c),
    sulfonicAcid: sulfurAcids.filter(x => x.kind === 'sulfonicAcid').map(x => x.center),
    sulfinicAcid: sulfurAcids.filter(x => x.kind === 'sulfinicAcid').map(x => x.center),
    phosphonicAcid: phosphonicAcids.map(x => x.center),
    anhydride: [],
    ester: [],
    acidHalide: acidHalides.map(x => x.c),
    amide: amides.map(x => x.c),
    sulfonamide: sulfurAmides.filter(x => x.kind === 'sulfonamide').map(x => x.center),
    sulfinamide: sulfurAmides.filter(x => x.kind === 'sulfinamide').map(x => x.center),
    hydrazide: hydrazides.map(x => x.attachment),
    imide: [],
    nitrile: nitriles.map(x => x.c),
    aldehyde: aldehydes.map(x => x.c),
    ketone: ketones.map(x => x.c),
    alcohol: hydroxyCarbons,
    thiol: thiols.map(x => x.center),
    hydroperoxide: peroxols.map(x => x.center),
    amine: amines,
    imine: imines.map(x => x.c)
  };
  for (const group of IUPAC_FUNCTIONAL_GROUP_SENIORITY) {
    if (functionalGroupCandidates[group].length) {
      kind = group;
      centers = functionalGroupCandidates[group].slice();
      break;
    }
  }
  // P-41: an amine that outranks the chosen class must be the suffix. Secondary and tertiary
  // amines are expressed as suffixes only through principalAmine; otherwise no name is given.
  const amineSeniority = IUPAC_FUNCTIONAL_GROUP_SENIORITY.indexOf('amine');
  const unexpressedAmine = amineGroups.some(
    group => group.roots.length > 1 && (!principalAmine || principalAmine.nitrogen !== group.nitrogen)
  );
  if (unexpressedAmine && (!kind || IUPAC_FUNCTIONAL_GROUP_SENIORITY.indexOf(kind) >= amineSeniority))
    return null;
  if (kind === 'hydrazide') {
    if (hydrazides.length !== 1 || !centers.includes(hydrazides[0].attachment)) return null;
  }
  // P-65.1.2.1, P-66.1.1.1, P-66.5.1.1, P-66.6.1.1: a chain-end suffix expresses at most the two
  // ends of a chain; more groups of the class take the attached suffix (-carboxylic acid…) on the
  // carbon atoms that bear them (propane-1,2,3-tricarboxylic acid).
  let attachedGroups = [];
  const form = suffixForm(kind);
  if (form?.attachedForm && kind !== 'hydrazide' && centers.length > 2) {
    const centerSet = new Set(centers);
    attachedGroups = attachGroupsToParent(view, centers, atom => !centerSet.has(atom));
    if (!attachedGroups) return null;
    centers = attachedGroups.map(group => group.attachment);
    kind = form.attachedForm;
  }
  if (kind && centers.length > IUPAC_MAX_MULTIPLIER_COUNT) return null;
  return {
    kind,
    centers,
    acids,
    amides,
    acidHalides,
    aldehydes,
    principalAmine,
    principalImine,
    attachedGroups
  };
}
/* The carbon atoms of principal groups (centers) with the parent atoms they are bonded to:
   [{carbon, attachment}], or null when one has no single-bonded carbon neighbor that `onParent`
   accepts. */
function attachGroupsToParent(view, centers, onParent) {
  const { adj, atoms } = view;
  const groups = centers.map(carbon => {
    const edge = adj[carbon].find(item => item.o === 1 && atoms[item.i].el === 'C' && onParent(item.i));
    return edge ? { carbon, attachment: edge.i } : null;
  });
  return groups.every(Boolean) ? groups : null;
}
/* P-65.1.2, P-66.1.1, P-66.5.1, P-66.6.1: a principal group whose carbon is not in the parent but
   attached to a ring parent is expressed by the -carboxylic acid, -carboxamide, -carbonitrile,
   -carbaldehyde, -carboperoxoic acid suffixes; the center becomes the ring atom. Some suffixes
   also restrict where their carbons may sit on a chain. Returns false when not expressible. */
export function expressPrincipalGroupOnParent(view, groups, principal, parent) {
  const { hydrazides } = groups;
  const {
    parentPath,
    ringCore,
    isCycle,
    aromatic,
    sideRingCore,
    skeleton: { cedges },
    hydrazideParentCarbonNeighbors
  } = parent;
  let { kind, centers, attachedGroups } = principal;
  if (kind === 'alcohol' && !isCycle) centers = centers.filter(center => parentPath.includes(center));
  if (centers.some(c => !parentPath.includes(c))) {
    // A group of a carbon-containing class attached to a ring parent takes the attached suffix
    // (cyclohexanecarboxylic acid, benzene-1,2-dicarbaldehyde); the centers become ring atoms.
    const attachedForm = suffixForm(kind)?.attachedForm;
    if (!isCycle || !attachedForm || kind === 'hydrazide') return false;
    attachedGroups = attachGroupsToParent(view, centers, atom => ringCore.includes(atom));
    if (!attachedGroups) return false;
    centers = attachedGroups.map(group => group.attachment);
    kind = attachedForm;
  }
  if (kind === 'hydrazide') {
    const group = hydrazides[0],
      attachedToRing = isCycle && ringCore.includes(group.attachment);
    if (attachedToRing) {
      const ringBonds = cedges.filter(edge => ringCore.includes(edge.a) && ringCore.includes(edge.c));
      if (!aromatic && ringBonds.some(edge => edge.o !== 1)) return false;
      kind = 'carbohydrazide';
    } else if (isCycle || sideRingCore || hydrazideParentCarbonNeighbors.length > 1) return false;
  }
  // A chain-end suffix stands at an end of the parent chain (P-65.1.2.1).
  const chainEnds = [parentPath[0], parentPath[parentPath.length - 1]];
  if (
    suffixForm(kind)?.form === 'chainEnd' &&
    kind !== 'hydrazide' &&
    !centers.every(center => chainEnds.includes(center))
  )
    return false;
  Object.assign(principal, { kind, centers, attachedGroups });
  return true;
}
