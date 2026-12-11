import { hasClassSeniorToEster } from './functional-class.js';
import { collectSubstituentAtoms, skeletalRingHeteroatoms } from './perception.js';
import { describeAlkyl } from './substituents.js';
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
  // P-65.6.3.2.1: when esters are the senior class, an ester is named from its acid: the acid
  // component is chosen and numbered as the parent acid would be, and the organyl groups on its
  // oxygen atoms are cited as separate words (butanodioato de dimetila). The other ester groups
  // are prefixes (acyloxy, alkoxycarbonyl; P-65.6.3.3.4.2). Below a senior class, every ester
  // group is a prefix.
  const esters = hasClassSeniorToEster(atoms, adj) ? [] : esterLinks(view, carbonyls);
  if (!esters) return null;
  // P-62.2.4: every amine nitrogen is a principal group when amines are the senior class. On the
  // parent it is expressed by the suffix at the carbon atom that bears it, and its other carbon
  // groups are N-prefixes (N-methylethanamine, N1,N1-dimethylethane-1,2-diamine); the parent
  // (P-44) is chosen among the carbon atoms bonded to amine nitrogens (substitutive.js).
  const amines = amineGroups.flatMap(group => group.roots);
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
    acid: [...acids.map(x => x.c), ...esters.map(link => link.carbonyl)],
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
  if (kind === 'hydrazide') {
    if (hydrazides.length !== 1 || !centers.includes(hydrazides[0].attachment)) return null;
  }
  // P-65.1.2.1, P-66.1.1.1, P-66.5.1.1, P-66.6.1.1: a chain-end suffix expresses at most the two
  // ends of a chain; more groups of the class take the attached suffix (-carboxylic acid…) on the
  // carbon atoms that bear them (propane-1,2,3-tricarboxylic acid).
  let attachedGroups = [];
  const form = suffixForm(kind);
  // Esters count per acid component: the organyl groups are not part of it.
  const groupsOnOneComponent = esters.length ? largestAcidComponent(view, esters) : centers.length;
  if (form?.attachedForm && kind !== 'hydrazide' && groupsOnOneComponent > 2) {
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
    amineGroups: kind === 'amine' ? amineGroups : [],
    esters,
    principalImine,
    attachedGroups
  };
}
/* P-65.6.1: the ester groups R-CO-O-R′: [{carbonyl, oxygen, root}], root being the carbon atom of
   the organyl group R′ bonded to the oxygen. Null when an ester closes a ring through its organyl
   group (lactones are named as heterocycles; macrocyclic ones are not provided). */
function esterLinks(view, carbonyls) {
  const { atoms, adj } = view,
    links = [];
  for (const group of carbonyls.filter(item => item.isEster)) {
    const [oxygen] = group.esterO,
      root = adj[oxygen].find(edge => edge.i !== group.c && atoms[edge.i].el === 'C')?.i;
    if ((atoms[oxygen].q || 0) !== 0 || root === undefined) return null;
    if (collectSubstituentAtoms(root, new Set([oxygen]), adj, atoms).includes(group.c)) return null;
    links.push({ carbonyl: group.c, oxygen, root });
  }
  return links;
}
/* The largest number of ester groups on one acid component, the part of the structure joined to
   their carbonyl carbons without crossing an ester oxygen-organyl bond. */
function largestAcidComponent(view, esters) {
  const { atoms, adj } = view,
    cut = new Set(esters.flatMap(({ oxygen, root }) => [oxygen + '-' + root, root + '-' + oxygen])),
    component = new Map();
  for (const start of esters.map(link => link.carbonyl)) {
    if (component.has(start)) continue;
    const todo = [start];
    component.set(start, start);
    for (let p = 0; p < todo.length; p++)
      for (const edge of adj[todo[p]])
        if (atoms[edge.i].el !== 'H' && !component.has(edge.i) && !cut.has(todo[p] + '-' + edge.i)) {
          component.set(edge.i, start);
          todo.push(edge.i);
        }
  }
  const counts = new Map();
  for (const { carbonyl } of esters)
    counts.set(component.get(carbonyl), (counts.get(component.get(carbonyl)) || 0) + 1);
  return Math.max(...counts.values());
}
/* The carbon atoms of principal groups (centers) with the parent atoms they are bonded to:
   [{carbon, attachment}], or null when one has no single-bonded skeletal neighbor that `onParent`
   accepts. A skeletal neighbor is a carbon or a ring heteroatom (perception.js): a group may sit on
   a ring heteroatom (P-65.1.2.2: pyrrolidine-1-carboxylic acid; P-66.1.1.1.1.3:
   piperidine-1-carboxamide). */
function attachGroupsToParent(view, centers, onParent) {
  const { adj, atoms } = view,
    ringHeteroatoms = new Set(skeletalRingHeteroatoms(view)),
    skeletal = atom => atoms[atom].el === 'C' || ringHeteroatoms.has(atom);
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
