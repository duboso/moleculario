/* The suffix of a substitutive name (P-33, P-41): the atoms each principal group stands for, with the groups on its
   nitrogen and oxygen atoms, and the description of the suffix from them. What the name represents so far is kept
   in an account, which every rule below adds to; the substituent prefixes complete it (substitutive.js). */
import { comparePrefixNameLists, comparePrefixNames } from './name-tree.js';
import { nitrogenLocant } from './lexicon.js';
import { chargeSeparatedPrefixAtoms, collectSubstituentAtoms, heavyEdges } from './perception.js';
import { describeAlkyl, describeGroup, describeNitrogenSubstituent } from './substituents.js';
import { ionicSuffixKind, oxygenKind, suffixForm, SKELETAL_ION_KINDS } from './suffixes.js';
/* The account of a name: {positions, …} with
     positions        the parent atoms and their locants (Map)
     namedAtoms       the atoms represented by the parent, the suffix or a prefix
     consumed         those of the suffix groups, which are no substituents
     chargeExpressed  the charged atoms whose charge the name expresses: those of cationic and anionic prefixes, and
                      those of the principal groups when the suffix is that of their ion (P-72.2.2.2, P-73.1.2)
     nitrogenGroups   [{loc, prefixes, nitrogen}], the prefixes on the nitrogen atoms of the suffix groups, one entry
                      for each atom, located once all are known (nitrogenPrefixLocants)
     esterOrganyls    [{loc, prefix}], the organyl groups on the oxygen atoms of esters
     groupCarbons     the carbon atoms of the principal groups: the centers for a chain-end or heteroatom suffix, the
                      attached carbons for an attached suffix (-carboxylic acid, -carbonitrile…)
     suffixClass      the class of the principal group (P-41), whatever suffix expresses it */
export function createNameAccount(view, principal, positions, coverage, namer) {
  const { atoms, adj, edges, heavy } = view,
    { kind, centers, attachedGroups } = principal,
    form = suffixForm(kind),
    namedAtoms = new Set(positions.keys()),
    consumed = new Set(),
    chargeExpressed = new Set(),
    nitrogenGroups = [],
    esterOrganyls = [];
  /* Marks a characteristic group expressed by the suffix, joined to the parent at one point: either it contains the
     parent atom that carries it (-ol, -imine, -oic acid…) or it is attached to the parent by one bond
     (-carbonitrile…). A second junction would be a ring closed through the group, which the name does not describe
     (2-methylpyridine is not a hexadienimine). */
  function markNamedGroup(indices) {
    const group = new Set(indices),
      junctions = edges.filter(
        edge =>
          (group.has(edge.a) && !positions.has(edge.a) && positions.has(edge.c) && !group.has(edge.c)) ||
          (group.has(edge.c) && !positions.has(edge.c) && positions.has(edge.a) && !group.has(edge.a))
      );
    if ([...group].filter(i => positions.has(i)).length + junctions.length !== 1) return false;
    for (const i of group) {
      consumed.add(i);
      namedAtoms.add(i);
      if (principal.charge && atoms[i].q === principal.charge) chargeExpressed.add(i);
    }
    return coverage.markGroup(group) && junctions.every(edge => coverage.markBond(edge.a, edge.c));
  }
  /* The groups `roots` on a nitrogen atom of a suffix group borne by the parent atom `bearer`, cited as its
     N-prefixes: the atoms they cover, or null when one has no name. `marks` tells apart the nitrogen atoms of one
     group (nitrogenGroupLocants). */
  function citeOnNitrogen(bearer, nitrogen, roots, marks = {}) {
    const prefixes = [],
      covered = [];
    for (const root of roots) {
      const prefix = describeNitrogenSubstituent(nitrogen, root, adj, atoms, namer);
      if (!prefix) return null;
      prefixes.push(prefix);
      covered.push(...collectSubstituentAtoms(root, new Set([nitrogen]), adj, atoms));
    }
    nitrogenGroups.push({ loc: positions.get(bearer), prefixes, nitrogen, ...marks });
    return covered;
  }
  /* A suffix group borne by the parent atom `bearer`, with the groups on its nitrogen atoms: [{nitrogen, roots,
     primes}], primes telling apart the nitrogen atoms of one group. */
  function markSubstitutedGroup(bearer, group, nitrogens) {
    const represented = [...group];
    for (const { nitrogen, roots, primes } of nitrogens) {
      const covered = citeOnNitrogen(bearer, nitrogen, roots, { primes });
      if (!covered) return false;
      represented.push(...covered);
    }
    return markNamedGroup(represented);
  }
  /* P-65.6.3.2.1: the organyl group on the oxygen atom of an ester, {oxygen, root}, of the acid group borne by
     `bearer`: the atoms it covers, none without an ester; null when it has no name. */
  function citeOrganyl(ester, bearer) {
    if (!ester) return [];
    const from = new Set([ester.oxygen]),
      prefix = describeGroup(ester.root, ester.oxygen, from, adj, atoms, namer),
      side = collectSubstituentAtoms(ester.root, from, adj, atoms);
    if (!prefix || side.some(i => positions.has(i))) return null;
    esterOrganyls.push({ loc: positions.get(bearer), prefix });
    return side;
  }
  /* Whether the name represents every atom, bond and charge. Nitro and azido prefixes, wherever they are cited (on
     the parent, on a nitrogen atom of the suffix or in an ester group), express the charges of their atoms. */
  function isComplete() {
    const chargeSeparated = chargeSeparatedPrefixAtoms(view);
    return (
      heavy.every(
        i => namedAtoms.has(i) && (!atoms[i].q || chargeExpressed.has(i) || chargeSeparated.has(i))
      ) && coverage.complete()
    );
  }
  return {
    ...{ view, principal, positions, coverage, namer },
    ...{ namedAtoms, consumed, chargeExpressed, nitrogenGroups, esterOrganyls },
    suffixClass: form?.class ?? kind,
    groupCarbons:
      form?.form === 'attached'
        ? // A group on another component (the N-acyl group of an amide) is in a prefix.
          attachedGroups.filter(group => positions.has(group.attachment)).map(group => group.carbon)
        : centers,
    /* The parent atom that bears the group with a carbon atom: that atom, or the one it is attached to. */
    bearerOf: carbon =>
      positions.has(carbon) ? carbon : attachedGroups.find(group => group.carbon === carbon)?.attachment,
    ...{ markNamedGroup, markSubstitutedGroup, citeOnNitrogen, citeOrganyl, isComplete }
  };
}
/* Marks the principal groups, each class by its rule; false when the suffix cannot express one of them. */
export const markPrincipalGroups = (account, groups) =>
  SUFFIX_RULES.every(markGroups => markGroups(account, groups));
const SUFFIX_RULES = [
  markCarbonyls,
  markOxoacidGroups,
  markNitrogenAnalogues,
  markPhosphorusAcid,
  markThiols,
  markPeroxols,
  markDiazoniums,
  markSkeletalCharges,
  markImines,
  markNitriles,
  markAlcohols,
  markAmines
];
const CARBONYL_CLASSES = ['acid', 'peroxyAcid', 'amide', 'hydrazide', 'aldehyde', 'ketone', 'acidHalide'];
/* P-65.1.4.2(2) lets a terminal peroxyacid carbonyl on the selected chain be represented by separate hydroperoxy and
   oxo prefixes; the coverage still rejects secondary carbonyl groups the name cannot fully describe. P-66.1.1.4.2,
   P-65.5.3, P-65.6.3.3: an amide, acyl halide or ester carbonyl that is not principal and lies in the parent chain is
   cited as oxo plus amino, halo or alkoxy on that carbon. An acid group that is not principal (beside the anion of
   another, P-72.2.2.2.1) is a carboxy prefix, outside the parent. */
function markCarbonyls(account, { carbonyls, hydrazides }) {
  const { principal, positions, suffixClass, nitrogenGroups } = account,
    { atoms, adj } = account.view,
    principalCarbonyls = new Set(
      CARBONYL_CLASSES.includes(oxygenKind(suffixClass)) ? account.groupCarbons : []
    );
  if (carbonyls.some(d => d.isAcid && !d.replacement && !principalCarbonyls.has(d.c) && positions.has(d.c)))
    return false;
  for (const d of carbonyls.filter(group => principalCarbonyls.has(group.c))) {
    const bearer = account.bearerOf(d.c),
      represented = [d.c, ...d.ox];
    if (d.isAcid) represented.push(...d.singleO);
    if (d.isPeroxyAcid) represented.push(...d.peroxyOxygens);
    if (d.isAcidHalide) represented.push(...d.halides);
    const ester = principal.esters?.find(link => link.carbonyl === d.c);
    if (ester) {
      const organyl = account.citeOrganyl(ester, bearer);
      if (!organyl) return false;
      represented.push(ester.oxygen, ...organyl);
      if (d.peroxyEster) represented.push(d.peroxyEster.proximal);
    }
    // P-66.3.3: the two nitrogen atoms of a hydrazide, N and N′, with their carbon groups.
    const hydrazide = d.isHydrazide && hydrazides.find(group => group.carbonyl === d.c),
      nitrogens = hydrazide
        ? [
            [hydrazide.nitrogen, hydrazide.proximalNSubRoots, { terminal: false }],
            [hydrazide.terminalNitrogen, hydrazide.terminalNSubRoots, { terminal: true }]
          ]
        : d.isAmide
          ? d.nSingle.map(nitrogen => [
              nitrogen,
              adj[nitrogen].filter(edge => edge.i !== d.c && atoms[edge.i].el !== 'H').map(edge => edge.i)
            ])
          : [];
    for (const [nitrogen, roots, marks] of nitrogens) {
      const covered = account.citeOnNitrogen(bearer, nitrogen, roots, marks);
      if (!covered) return false;
      represented.push(nitrogen, ...covered);
    }
    if (!account.markNamedGroup(represented)) return false;
  }
  // Two hydrazide groups on one parent atom (etano-1,1,1-tricarbohidrazida) cannot tell their
  // N-substituents apart by N and N′ with that atom's locant: not provided.
  return !(
    oxygenKind(suffixClass) === 'hydrazide' &&
    nitrogenGroups.some(group => group.prefixes.length) &&
    new Set(nitrogenGroups.map(group => group.loc)).size * 2 !== nitrogenGroups.length
  );
}
/* P-65.3, P-66.1.1.2, P-66.3.1, P-66.4: the acids of sulfur, selenium and tellurium, their esters, amides and
   hydrazides. */
function markOxoacidGroups({ principal, citeOrganyl, markSubstitutedGroup }, { oxoacidGroups }) {
  const { kind, centers, esters } = principal;
  return oxoacidGroups
    .filter(
      group =>
        group.kind === kind &&
        centers.includes(group.center) &&
        Boolean(group.ester) === Boolean(esters?.length)
    )
    .every(group => {
      const organyl = citeOrganyl(group.ester, group.center),
        several = group.nitrogens.length > 1;
      return (
        organyl &&
        markSubstitutedGroup(
          group.center,
          [group.center, ...group.atoms, ...organyl],
          group.nitrogens.map((nitrogen, k) => ({
            nitrogen,
            roots: group.nSubRoots[k],
            primes: several ? k : undefined
          }))
        )
      );
    });
}
/* P-65.1.3.1, P-66.1.6.1.1, P-66.4.1: imidic acids, amidines, urea and guanidine, their nitrogen atoms located as N,
   N′ and N′′; of two amino groups the one with the free valence (P-31.1.4.1), with more substituents, then with the
   one cited first, is N (as in P-62.2.4.1.2). */
function markNitrogenAnalogues(account, { nitrogenAnalogues }) {
  const { view, principal, suffixClass, groupCarbons, nitrogenGroups, namer } = account,
    { atoms, adj } = view;
  for (const group of nitrogenAnalogues) {
    if (group.kind !== suffixClass || !groupCarbons.includes(group.center)) continue;
    const bearer = account.bearerOf(group.center),
      organyl = principal.esters?.length || !group.ester ? account.citeOrganyl(group.ester, bearer) : null,
      nitrogens = group.nitrogens.map((nitrogen, k) => ({
        nitrogen,
        roots: group.nSubRoots[k].map(root => root.i)
      }));
    if (suffixClass === 'guanidine' || oxygenKind(suffixClass) === 'urea') {
      const cited = ({ nitrogen, roots }) =>
          roots
            .map(root => describeNitrogenSubstituent(nitrogen, root, adj, atoms, namer)?.text ?? '')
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
      !account.markSubstitutedGroup(
        bearer,
        [group.center, ...group.atoms, ...organyl],
        nitrogens.map((item, primes) => (nitrogens.length > 1 ? { ...item, primes } : item))
      )
    )
      return false;
  }
  // Two such groups on one parent atom would need more primes (P-66.4.1.4.2: N′′′), not provided.
  return !(
    nitrogenGroups.some(group => group.prefixes.length) &&
    new Set(nitrogenGroups.map(group => `${group.loc}:${group.primes}`)).size !== nitrogenGroups.length &&
    nitrogenGroups.some(group => group.primes !== undefined)
  );
}
/* The acid of phosphorus that is the parent of the name (P-67.1.1), or undefined. */
const phosphorusParent = ({ kind, centers }, { phosphorusAcids }) =>
  suffixForm(kind)?.form === 'functionalParent'
    ? phosphorusAcids.find(item => item.phosphorus === centers[0])
    : undefined;
/* P-67.1.1, P-67.1.3.2: an acid of phosphorus, with the organyl groups on its oxygen atoms. */
function markPhosphorusAcid({ view, principal, positions, esterOrganyls, namer, markNamedGroup }, groups) {
  const acid = phosphorusParent(principal, groups);
  if (!acid) return true;
  const { atoms, adj } = view,
    { phosphorus, oxo, hydroxyls, links } = acid,
    represented = [phosphorus, oxo, ...hydroxyls];
  for (const { oxygen, root } of links) {
    const organyl = describeAlkyl(root, new Set([oxygen]), adj, atoms, namer);
    if (!organyl) return false;
    represented.push(oxygen, ...collectSubstituentAtoms(root, new Set([oxygen]), adj, atoms));
    esterOrganyls.push({ loc: positions.get(phosphorus), prefix: organyl });
  }
  return new Set(represented).size === represented.length && markNamedGroup(represented);
}
/* The principal groups of a class whose groups are listed by kind and center. */
const ofPrincipalKind = (items, { kind, centers }) =>
  items.filter(item => item.kind === kind && centers.includes(item.center));
function markThiols({ principal, markNamedGroup }, { thiols }) {
  return ofPrincipalKind(thiols, principal).every(({ center, sulfur }) => markNamedGroup([center, sulfur]));
}
function markPeroxols({ principal, markNamedGroup }, { peroxols }) {
  return ofPrincipalKind(peroxols, principal).every(({ center, oxygens }) =>
    markNamedGroup([center, ...oxygens])
  );
}
/* P-73.2.2.3: the two nitrogen atoms of a diazonium group. */
function markDiazoniums({ principal, markNamedGroup }, { diazoniums }) {
  return (
    principal.kind !== 'diazonium' ||
    diazoniums
      .filter(({ center }) => principal.centers.includes(center))
      .every(({ center, nitrogens }) => markNamedGroup([center, ...nitrogens]))
  );
}
/* P-72.2.2.1, P-73.1.1.2: the charged skeletal atoms of -ide and -ium; P-62.5: with the O⁻ of a ring nitrogen oxide
   (piridina 1-óxido). */
function markSkeletalCharges({ principal, positions, chargeExpressed, markNamedGroup }) {
  const { kind, centers, ringOxide = null } = principal;
  if (
    suffixForm(kind)?.skeletal &&
    !centers.every(center => markNamedGroup(ringOxide === null ? [center] : [center, ringOxide]))
  )
    return false;
  if (ringOxide !== null) chargeExpressed.add(ringOxide);
  for (const { atom } of citedSkeletalIons(principal, positions)) chargeExpressed.add(atom);
  return true;
}
/* P-73.5, P-74.1: the charged skeletal atoms cited before the suffix (piridin-1-io-2-carboxilato); one outside
   the parent is in a prefix (P-73.6: (piridin-1-io-1-il)acetato). */
const citedSkeletalIons = (principal, positions) =>
  (principal.skeletalIons ?? []).filter(({ atom }) => positions.has(atom));
/* P-62.3.1.1, P-68.3.1.1.2: imines, with the group on the nitrogen of each (N-metiletanimina,
   N²,N³-di-hidroxibutano-2,3-di-imina). */
function markImines({ principal, markSubstitutedGroup }, { imines }) {
  return (
    principal.kind !== 'imine' ||
    imines
      .filter(({ c }) => principal.centers.includes(c))
      .every(({ c, n, nSubRoots }) => markSubstitutedGroup(c, [c, n], [{ nitrogen: n, roots: nSubRoots }]))
  );
}
function markNitriles({ suffixClass, groupCarbons, markNamedGroup }, { nitriles }) {
  return (
    suffixClass !== 'nitrile' ||
    nitriles.filter(({ c }) => groupCarbons.includes(c)).every(({ c, ns }) => markNamedGroup([c, ...ns]))
  );
}
function markAlcohols({ view, principal, consumed, markNamedGroup }) {
  const { atoms, adj } = view;
  return (
    principal.kind !== 'alcohol' ||
    principal.centers.every(center =>
      adj[center].every(
        ({ i, o }) =>
          atoms[i].el !== 'O' ||
          o !== 1 ||
          heavyEdges(i, adj, atoms).length !== 1 ||
          consumed.has(i) ||
          markNamedGroup([center, i])
      )
    )
  );
}
/* P-62.2.4: an amine nitrogen bonded to the parent is expressed by the suffix; its other carbon groups are its
   N-prefixes. One bonded to the parent at two atoms would close a ring. */
function markAmines({ principal, positions, chargeExpressed, citeOnNitrogen, markNamedGroup }) {
  if (principal.kind !== 'amine') return true;
  for (const { nitrogen, roots, others, oxide } of principal.amineGroups) {
    const onParent = roots.filter(root => positions.has(root));
    // P-51.4.1.3: a nitrogen atom of a chain named by skeletal replacement is no amino group.
    if (!onParent.length || positions.has(nitrogen)) continue;
    if (onParent.length > 1) return false;
    const [bearer] = onParent,
      covered = citeOnNitrogen(bearer, nitrogen, [...roots.filter(root => root !== bearer), ...others]);
    if (!covered) return false;
    const represented = [nitrogen, bearer, ...covered];
    // P-62.5: the oxide of an amine oxide, expressed by "N-óxido".
    if (oxide !== undefined) {
      represented.push(oxide);
      chargeExpressed.add(nitrogen).add(oxide);
    }
    if (!markNamedGroup(represented)) return false;
  }
  return true;
}
/* The suffix of the description, once every group is marked and the prefixes on nitrogen are final. */
export function describeSuffix({ principal, positions, nitrogenGroups, esterOrganyls }, groups) {
  const { kind, centers, oxide, ringOxide = null } = principal,
    charge = principal.charge ?? 0,
    oneAtom = positions.size === 1,
    locantsOf = list =>
      list
        .map(atom => positions.get(atom))
        .filter(Boolean)
        .sort((a, b) => a - b),
    // One locant per hydroxy (or olate, P-72.2.2.2.2) oxygen: ethane-1,1-diol.
    locants = locantsOf(
      kind === 'alcohol' ? (charge ? groups.olateCarbons : groups.hydroxyCarbons) : centers
    ),
    // The N locant of each suffix nitrogen, for a free valence there (multiplicative.js).
    nitrogenLocants = new Map(
      [...nitrogenGroupLocants(nitrogenGroups, oneAtom)].map(([group, loc]) => [group.nitrogen, loc])
    ),
    phosphorusAcid = phosphorusParent(principal, groups);
  return {
    // P-72.2.2.2, P-73.1.2: the suffix of the anion or cation of the principal groups.
    kind: ringOxide === null ? ionicSuffixKind(kind, charge) : null,
    locants: ringOxide === null ? locants : [],
    // P-73.5, P-74.1: the charged skeletal atoms cited before it: [{kind, locants}], in the order of citation.
    skeletalIons: SKELETAL_ION_KINDS.map(own => ({
      kind: own,
      locants: locantsOf(
        citedSkeletalIons(principal, positions)
          .filter(ion => ion.kind === own)
          .map(({ atom }) => atom)
      )
    })).filter(ion => ion.locants.length),
    nitrogenPrefixes: nitrogenPrefixLocants(nitrogenGroups, oneAtom),
    // P-62.5: the N locant of the nitrogen that bears the oxide (N-óxido), or that of a ring nitrogen.
    oxide: oxide ? (nitrogenLocants.get(oxide.nitrogen) ?? null) : ringOxide === null ? null : locants[0],
    nitrogenLocants,
    esterOrganyls: esterOrganyls.sort((a, b) => a.loc - b.loc),
    // P-65.6.3.3.2: locants for different organyl groups, unless every way of placing them
    // describes this structure (nameSubstitutive drops them then).
    esterLocants: !phosphorusAcid && new Set(esterOrganyls.map(entry => entry.prefix)).size > 1,
    // P-67.1.3.2: the hydroxy groups left in a partial ester (di-hidrogenofosfato de metila).
    acidHydrogens: phosphorusAcid && esterOrganyls.length ? phosphorusAcid.hydroxyls.length : 0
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
