import { MONONUCLEAR_CATION_STEMS } from './lexicon.js';
import { perceiveRings } from './ring-perception.js';
import { hasClassSeniorToEster } from './functional-class.js';
import {
  chargeSeparatedPrefixAtoms,
  collectSubstituentAtoms,
  skeletalRingHeteroatoms
} from './perception.js';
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
    olateCarbons = [],
    amineGroups: allAmineGroups
  } = groups;
  // P-41, P-72, P-73: an anion is senior to a cation, and a cation to every neutral class; among
  // ions, the class of the neutral group decides. A structure with both (a zwitterion, P-74) and an
  // ionic group of another class than the principal one (an "oxido" or "carboxylato" prefix) are
  // not provided yet.
  const ions = ionicCandidates(view, groups, olateCarbons);
  if (ions === null) return null;
  const charge = ions?.charge ?? 0,
    neutral = group => (group.charge ?? 0) === 0,
    amineGroups = ions?.oxide
      ? [ions.oxide]
      : allAmineGroups.filter(group => (group.charge ?? 0) === charge && group.oxide === undefined);
  // P-65.6.3.2.1: when esters are the senior class, an ester is named from its acid: the acid
  // component is chosen and numbered as the parent acid would be, and the organyl groups on its
  // oxygen atoms are cited as separate words (butanodioato de dimetila). The other ester groups
  // are prefixes (acyloxy, alkoxycarbonyl; P-65.6.3.3.4.2). Below a senior class, every ester
  // group is a prefix.
  const esters = ions || hasClassSeniorToEster(atoms, adj) ? [] : esterLinks(view, carbonyls);
  if (!esters) return null;
  // P-62.2.4: every amine nitrogen is a principal group when amines are the senior class. On the
  // parent it is expressed by the suffix at the carbon atom that bears it, and its other carbon
  // groups are N-prefixes (N-methylethanamine, N1,N1-dimethylethane-1,2-diamine); the parent
  // (P-44) is chosen among the carbon atoms bonded to amine nitrogens (substitutive.js).
  const amines = amineGroups.flatMap(group => group.roots);
  let principalImine = null;
  if (imines.length === 1 && imines[0].nSubRoots.length === 1 && (imines[0].charge ?? 0) === charge) {
    const group = imines[0],
      root = group.nSubRoots[0],
      name = describeAlkyl(root, new Set([group.n]), adj, atoms),
      side = collectSubstituentAtoms(root, new Set([group.n]), adj, atoms);
    if (name && !side.includes(group.c))
      principalImine = { nitrogen: group.n, root, name, auxiliaryCarbons: new Set(side) };
  }
  let kind = null,
    centers = [];
  const acids = carbonyls.filter(x => x.isAcid && neutral(x)),
    amides = carbonyls.filter(x => x.isAmide),
    acidHalides = carbonyls.filter(x => x.isAcidHalide);
  const aldehydes = carbonyls.filter(x => x.isAldehyde),
    ketones = carbonyls.filter(x => x.isKetone);
  const functionalGroupCandidates = {
    acid: [...acids.map(x => x.c), ...esters.map(link => link.carbonyl)],
    peroxyAcid: carbonyls.filter(x => x.isPeroxyAcid && neutral(x)).map(x => x.c),
    sulfonicAcid: sulfurAcids.filter(x => x.kind === 'sulfonicAcid' && neutral(x)).map(x => x.center),
    sulfinicAcid: sulfurAcids.filter(x => x.kind === 'sulfinicAcid' && neutral(x)).map(x => x.center),
    // P-67.1.1: phosphonic acid is a functional parent compound; its center is the phosphorus.
    phosphonicAcid: phosphonicAcids.map(x => x.phosphorus),
    anhydride: [],
    ester: [],
    acidHalide: acidHalides.map(x => x.c),
    amide: amides.map(x => x.c),
    sulfonamide: sulfurAmides.filter(x => x.kind === 'sulfonamide').map(x => x.center),
    sulfinamide: sulfurAmides.filter(x => x.kind === 'sulfinamide').map(x => x.center),
    hydrazide: hydrazides.map(x => x.carbonyl),
    imide: [],
    nitrile: nitriles.map(x => x.c),
    aldehyde: aldehydes.map(x => x.c),
    ketone: ketones.map(x => x.c),
    alcohol: hydroxyCarbons,
    thiol: thiols.filter(neutral).map(x => x.center),
    hydroperoxide: peroxols.filter(neutral).map(x => x.center),
    amine: amines,
    imine: imines.filter(neutral).map(x => x.c)
  };
  if (ions) {
    kind = ions.kind;
    centers = ions.centers;
  } else
    for (const group of IUPAC_FUNCTIONAL_GROUP_SENIORITY) {
      if (functionalGroupCandidates[group].length) {
        kind = group;
        centers = functionalGroupCandidates[group].slice();
        break;
      }
    }
  // P-65.1.2.1, P-66.1.1.1, P-66.5.1.1, P-66.6.1.1: a chain-end suffix expresses at most the two
  // ends of a chain; more groups of the class take the attached suffix (-carboxylic acid…) on the
  // carbon atoms that bear them (propane-1,2,3-tricarboxylic acid).
  let attachedGroups = [];
  const form = suffixForm(kind);
  // Esters count per acid component: the organyl groups are not part of it.
  const groupsOnOneComponent = esters.length ? largestAcidComponent(view, esters) : centers.length;
  if (form?.attachedForm && groupsOnOneComponent > 2) {
    const centerSet = new Set(centers);
    attachedGroups = attachGroupsToParent(view, centers, atom => !centerSet.has(atom));
    if (!attachedGroups) return null;
    centers = attachedGroups.map(group => group.attachment);
    kind = form.attachedForm;
  }
  if (kind && centers.length > IUPAC_MAX_MULTIPLIER_COUNT) return null;
  if (!ions && heteroatomGroupsOutrank(view, groups, kind)) return null;
  if (replacementChain(view, groups)) return null;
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
    // P-62.5: the amine group whose nitrogen bears the oxide.
    oxide: ions?.oxide ?? null,
    // P-74.1.1, P-74.1.2: the cationic skeletal atoms (-io) of a zwitterion, in the parent.
    skeletalCations: ions?.skeletalCations ?? [],
    esters,
    principalImine,
    attachedGroups
  };
}
/* P-72.2.2.2, P-73.1.2: the ionic groups (charged forms of characteristic groups):
   {kind (the neutral class, P-41), charge, centers} for the senior ones, undefined when there is
   none, null when they cannot be expressed here (anions with cations, or ionic groups of more
   than one class). */
function ionicCandidates(view, groups, olateCarbons) {
  const { carbonyls, sulfurAcids, thiols, peroxols, amineGroups } = groups,
    charged = group => (group.charge ?? 0) !== 0,
    anions = {
      acid: carbonyls.filter(x => x.isAcid && charged(x)).map(x => x.c),
      peroxyAcid: carbonyls.filter(x => x.isPeroxyAcid && charged(x)).map(x => x.c),
      sulfonicAcid: sulfurAcids.filter(x => x.kind === 'sulfonicAcid' && charged(x)).map(x => x.center),
      sulfinicAcid: sulfurAcids.filter(x => x.kind === 'sulfinicAcid' && charged(x)).map(x => x.center),
      // An O⁻ on a carbonyl carbon belongs to a carboxylate.
      alcohol: olateCarbons.filter(c => !carbonyls.some(x => x.c === c)),
      thiol: thiols.filter(charged).map(x => x.center),
      hydroperoxide: peroxols.filter(charged).map(x => x.center),
      amine: amineGroups.filter(group => group.charge < 0).flatMap(group => group.roots),
      imine: groups.imines.filter(group => group.charge < 0).map(x => x.c),
      // P-72.2.2.1: a skeletal atom that has lost a hydron (metaneto, piridin-1(2H)-eto).
      ide: skeletalIons(view, groups, -1)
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
      ylium: skeletalIons(view, groups, 1, true),
      // P-73.2.2.3: a diazonium group (benzenodiazônio).
      diazonium: (groups.diazoniums ?? []).map(group => group.center)
    };
  // P-73.1.2.2: an iminium whose carbon also bears an amino or hydroxy group is the cation of an
  // amidine, guanidine, urea or imidic acid (benzamidium, guanidinium, uronium,
  // (1-hidroxietilideno)azânio), not provided: refused rather than an iminium name.
  const { atoms, adj } = view;
  if (
    cations.imine.some(c => adj[c].some(edge => edge.o === 1 && ['N', 'O', 'S'].includes(atoms[edge.i].el)))
  )
    return null;
  const present = table => Object.keys(table).filter(kind => table[kind].length),
    anionKinds = present(anions),
    cationKinds = present(cations);
  // P-74.1.3, P-73.6: in a zwitterion the anion is the parent and the cationic part is a prefix
  // (azaniumil, (N,N-dimetilmetanaminiumil)acetato, 2-(trimetilfosfaniumil)propan-2-eto). Provided
  // for cationic centers outside rings that are named as aminium or mononuclear cations. P-74.1.1,
  // P-74.1.2: a cationic ring atom (-io) is cited in the parent before the anionic suffix
  // (piridin-1-io-2-carboxilato), so it must be in the parent (substitutive.js). An iminium
  // (-ilideno prefixes) and a carbocation are not provided.
  let skeletalCations = [];
  if (anionKinds.length && cationKinds.length) {
    if (!cationKinds.every(kind => kind === 'amine' || kind === 'ium')) return null;
    skeletalCations = cations.ium.filter(atom => groups.cyclicAtoms.has(atom));
    cationKinds.length = 0;
  }
  // P-73.7: with cationic centers that cannot all be in one parent, the parent cation has (a) the
  // most cationic centers, then (c) the senior element (N > P > As > Sb > O > S > Se > Te); the
  // others are cationic prefixes (P-73.6: 6-(dimetilsulfaniumil)-N,N,N-trimetil-hexan-1-amínio,
  // [6-(dimetilsulfaniumil)hexil]tri(metil)fosfânio). Provided for aminium and mononuclear
  // cations outside rings: an aminium parent holds at least as many centers as a mononuclear one
  // (one) and its nitrogen is the senior element. Two mononuclear centers of the senior element
  // make a multiplicative name (P-73.5.1.1), not provided.
  if (!anionKinds.length && cationKinds.includes('ium')) {
    const acyclic = cations.ium.filter(atom => !groups.cyclicAtoms.has(atom));
    if (cationKinds.length > 1) {
      if (
        !cationKinds.every(kind => kind === 'amine' || kind === 'ium') ||
        acyclic.length !== cations.ium.length
      )
        return null;
      cationKinds.splice(0, cationKinds.length, 'amine');
    } else if (cations.ium.length > 1 && acyclic.length === cations.ium.length) {
      const rank = atom => CATION_ELEMENT_SENIORITY.indexOf(view.atoms[atom].el),
        best = Math.min(...acyclic.map(rank)),
        senior = acyclic.filter(atom => rank(atom) === best);
      if (best < 0 || senior.length !== 1) return null;
      cations.ium = senior;
    }
  }
  // P-73.7 (a), (d): an amidium or nitrilium parent with aminium centers. All of its centers are
  // nitrogen atoms; the parent has the most cationic centers (a), and among parents with as many,
  // the senior class (d: amidium > nitrilium > aminium; 3-(3-azaniumilciclopentil)propanamídio).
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
  // neutral class; it is named as its amine with "N-óxido", the other amino groups as prefixes.
  // Two of them, or one with other ions, are not provided (oxo-λ⁵-azanil prefixes, P-74).
  const oxides = amineGroups.filter(group => group.oxide !== undefined);
  if (oxides.length) {
    if (oxides.length > 1 || anionKinds.length || cationKinds.length) return null;
    return { kind: 'amine', charge: 0, centers: oxides[0].roots.slice(), oxide: oxides[0] };
  }
  const [table, kinds, charge] = anionKinds.length ? [anions, anionKinds, -1] : [cations, cationKinds, 1];
  if (!kinds.length) return undefined;
  if (kinds.length > 1) return null;
  return { kind: kinds[0], charge, centers: table[kinds[0]].slice(), skeletalCations };
}
/* P-41, P-63.1, P-67.1, P-68.1, P-68.2: hydroxy and amino groups on boron, silicon or phosphorus
   atoms form classes of their own when they are the senior class (silanol, silanamina, ácido
   dimetilfosfinoso, ácido metilborônico), not provided here; below a senior class they are
   prefixes (ácido 3-(hidroxifosfanil)propanoico). Whether one of them is at least as senior as the
   chosen class: then the structure is refused (for alcohols and amines, P-44.1.2 would make the
   heteroatom the parent). */
const HETEROATOM_GROUP_CLASSES = Object.freeze({
  O: { P: 'phosphonicAcid', B: 'phosphonicAcid', Si: 'alcohol' },
  N: { P: 'amine', B: 'amine', Si: 'amine' }
});
function heteroatomGroupsOutrank(view, groups, kind) {
  const { atoms, adj } = view,
    phosphonic = new Set(groups.phosphonicAcids.map(item => item.phosphorus)),
    rank = group => IUPAC_FUNCTIONAL_GROUP_SENIORITY.indexOf(group),
    chosen = kind ? rank(kind) : Infinity;
  if (chosen < 0) return false;
  for (const [atom, { el, q }] of atoms.entries()) {
    const classes = HETEROATOM_GROUP_CLASSES[el];
    if (!classes || q || groups.cyclicAtoms.has(atom)) continue;
    const heavy = adj[atom].filter(edge => atoms[edge.i].el !== 'H');
    // A hydroxy group: one heavy neighbor by a single bond; an amino group: no multiple bond.
    if (heavy.some(edge => edge.o !== 1)) continue;
    if (el === 'O' && (heavy.length !== 1 || view.hydrogenCount(atom) !== 1)) continue;
    for (const edge of heavy) {
      const group = classes[atoms[edge.i].el];
      if (!group || (el === 'O' && phosphonic.has(edge.i))) continue;
      // Ranked with phosphonic acid, the phosphorus and boron acids are senior to anhydrides.
      if (rank(group) <= chosen) return true;
    }
  }
  return false;
}
/* P-15.4.3.2.1: an acyclic chain with four or more heteroatoms is named by skeletal replacement
   (2,4,6,8-tetrassiladecano), not provided here. Whether some path of acyclic atoms holds four
   chain heteroatoms (bonded to two or more heavy atoms) with a silicon, phosphorus or boron atom
   among them: the substitutive name would not be the preferred one. (Chains of O, S and N alone
   are still named substitutively, as before.) */
function replacementChain(view, groups) {
  const { atoms, adj, heavy } = view,
    inChain = atom => !groups.cyclicAtoms.has(atom) && !['F', 'Cl', 'Br', 'I', 'H'].includes(atoms[atom].el),
    chainHetero = atom =>
      atoms[atom].el !== 'C' && adj[atom].filter(edge => atoms[edge.i].el !== 'H').length >= 2,
    special = atom => ['Si', 'P', 'B'].includes(atoms[atom].el);
  if (!heavy.some(atom => special(atom) && inChain(atom))) return false;
  const walk = (atom, from, count, found) => {
    count += chainHetero(atom) ? 1 : 0;
    found ||= special(atom) && chainHetero(atom);
    if (count >= 4 && found) return true;
    return adj[atom].some(edge => edge.i !== from && inChain(edge.i) && walk(edge.i, atom, count, found));
  };
  return heavy.some(atom => inChain(atom) && walk(atom, -1, 0, false));
}
/* P-73.7 (c), P-44.1.2: the seniority of the elements of cationic centers. */
const CATION_ELEMENT_SENIORITY = Object.freeze(['N', 'P', 'As', 'Sb', 'Bi', 'O', 'S', 'Se', 'Te']);
/* P-72.2.2.1, P-73.1.1.2, P-73.2.2.1: the skeletal atoms that have lost (charge −1) or gained
   (+1) a hydron, or lost a hydride (+1 on carbon, `carbocation`). A carbon ion has three bonds and
   hydrogens; a heteroatom differs from its standard bonding number by the charge. Anions are
   carbon atoms or ring heteroatoms (not the oxygen or sulfur of an olate, a characteristic group);
   hydron cations are ring heteroatoms. */
const STANDARD_BONDING = Object.freeze({ C: 4, N: 3, P: 3, As: 3, O: 2, S: 2, Se: 2 });
function skeletalIons(view, groups, charge, carbocation = false) {
  const { atoms, adj, heavy, hydrogenCount } = view,
    { isRingBond } = perceiveRings(new Set(heavy), adj),
    // The charges of nitro, azido and isocyano prefixes cancel within them (P-61).
    chargeSeparated = chargeSeparatedPrefixAtoms(view);
  return heavy.filter(i => {
    const atom = atoms[i],
      carbon = atom.el === 'C';
    if (atom.q !== charge || !STANDARD_BONDING[atom.el] || chargeSeparated.has(i)) return false;
    if (charge > 0 && carbon !== carbocation) return false;
    // P-73.2.3: a cationic center double-bonded to a chalcogen is an acylium (etenossulfinílio,
    // dimetilfosfinoílio), not provided: not an oxo-substituted sulfânio or fosfânio.
    if (charge > 0 && adj[i].some(edge => edge.o === 2 && ['O', 'S', 'Se', 'Te'].includes(atoms[edge.i].el)))
      return false;
    // An acyclic heteroatom cation is a mononuclear parent (P-73.1.1.1: trimetilsulfânio), unless
    // it is a nitrogen bonded to carbon (an aminium, P-73.1.2) or bonded to an atom of its own
    // element (a chain: trimetiltrissulfan-2-io, not provided).
    if (!carbon && !groups.cyclicAtoms.has(i)) {
      if (charge < 0 || !MONONUCLEAR_CATION_STEMS[atom.el]) return false;
      if (adj[i].some(edge => atoms[edge.i].el === atom.el)) return false;
      if (atom.el === 'N' && adj[i].some(edge => atoms[edge.i].el === 'C')) return false;
    }
    const bonds = adj[i].reduce((sum, edge) => sum + edge.o, 0);
    if (
      !Number.isInteger(bonds) ||
      bonds + hydrogenCount(i) !== STANDARD_BONDING[atom.el] + (carbon ? -1 : charge)
    )
      return false;
    // An ion at a fusion atom of an unsaturated ring system (quinolizin-5-io, P-25) is named by
    // fusion nomenclature, which does not admit a charged fusion atom yet: refused, rather than a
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
  if (kind === 'alcohol' && !isCycle) centers = centers.filter(center => parentPath.includes(center));
  if (centers.some(c => !parentPath.includes(c))) {
    // A group of a carbon-containing class attached to a ring parent takes the attached suffix
    // (cyclohexanecarboxylic acid, benzene-1,2-dicarbaldehyde); the centers become ring atoms.
    // So does one attached to a hydrazine parent (P-68.3.1.2.4: hidrazinacarboxamida).
    const attachedForm = suffixForm(kind)?.attachedForm;
    if (!(isCycle || parent.heteroChain) || !attachedForm) return false;
    attachedGroups = parent.heteroChain
      ? attachGroupsToParent(view, centers, atom => parentPath.includes(atom), true)
      : attachGroupsToParent(view, centers, atom => ringCore.includes(atom));
    if (!attachedGroups) return false;
    centers = attachedGroups.map(group => group.attachment);
    kind = attachedForm;
  }
  // P-67.1.1: phosphonic acid is a functional parent compound, its phosphorus the parent, with
  // its organyl group as a prefix (ácido fenilfosfônico); several phosphonic acid groups make a
  // multiplicative name (ethane-1,2-diylbis(phosphonic acid)), not provided.
  if (kind === 'phosphonicAcid') {
    if (!parent.mononuclear) return false;
    kind = 'phosphonicParent';
  }
  // A chain-end suffix stands at an end of the parent chain (P-65.1.2.1).
  const chainEnds = [parentPath[0], parentPath[parentPath.length - 1]];
  if (suffixForm(kind)?.form === 'chainEnd' && !centers.every(center => chainEnds.includes(center)))
    return false;
  Object.assign(principal, { kind, centers, attachedGroups });
  return true;
}
