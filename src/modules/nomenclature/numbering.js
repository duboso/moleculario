import { groupBy } from '../constants.js';
import { rethrowUnlessRefusal } from './errors.js';
import {
  cipDoubleDescriptor,
  cipGraphContext,
  cipTetraDescriptor,
  doubleBondsLeaving,
  ringSystemDoubleDescriptor
} from './cip.js';
import {
  RING_PREFIX_KINDS,
  comparePrefixNames,
  comparePrefixes,
  prefixBondOrder,
  withoutDescriptors
} from './name-tree.js';
import { hydroDescriptions, hydrogenationSplits } from './heteromonocycles.js';
import { fusedDoubleBonds, lacksSuffixRoom } from './fused-rings.js';
import {
  assemblyComponent,
  assemblyNamesBond,
  componentDoubleBonds,
  fewestIndicated
} from './ring-assemblies.js';
import { COMPOSITE_LOCANT_BASE, ringSystemBondLocant } from './lexicon.js';
import { oxygenKind, suffixForm } from './suffixes.js';
import { compareLocantLists, compareNumberingKeys } from './locants.js';
import {
  hydrideBondLocant,
  hydrideBonds,
  hydrideLocant,
  namesSmallRingDoubles,
  parentHydride,
  parentNumberings
} from './parent-hydride.js';
const CIP_NUMBERING_PREFERENCE = Object.freeze({ Z: 0, R: 0, M: 0, r: 0, E: 1, S: 1, P: 1, s: 1 });
export function stereochemicalDescriptorScore(descriptors) {
  // R and r are alike in the rule; where that leaves a choice, the chirality centers come first, so that
  // the name does not depend on the drawing.
  const chiral = descriptors.filter(
      ({ kind, loc }) => (kind === 'R' || kind === 'S') && Number.isFinite(loc)
    ),
    scored = descriptors
      .map(descriptor => ({
        priority:
          descriptor.priority === undefined ? CIP_NUMBERING_PREFERENCE[descriptor.kind] : descriptor.priority,
        loc: descriptor.loc
      }))
      .filter(descriptor => Number.isFinite(descriptor.loc) && descriptor.priority !== undefined)
      .sort((a, b) => a.priority - b.priority || a.loc - b.loc)
      .flatMap(descriptor => [descriptor.priority, descriptor.loc]);
  return [...scored, ...chiral.map(({ loc }) => loc).sort((a, b) => a - b)];
}
function stereochemicalNumberingScore(descriptors, atomMap, bondMap) {
  const mapped = [];
  for (const descriptor of descriptors) {
    if (!Number.isFinite(descriptor.loc) || CIP_NUMBERING_PREFERENCE[descriptor.kind] === undefined) continue;
    const loc = (descriptor.kind === 'E' || descriptor.kind === 'Z' ? bondMap : atomMap).get(descriptor.loc);
    if (Number.isInteger(loc)) mapped.push({ priority: CIP_NUMBERING_PREFERENCE[descriptor.kind], loc });
  }
  return stereochemicalDescriptorScore(mapped);
}
function numberingScore(parent, prefixes, n, atomMap, bondMap, ignoreUnsaturation = false) {
  const atomLoc = loc => atomMap.get(loc),
    bondLoc = loc => bondMap.get(loc);
  const suffix = (parent.locants || []).map(atomLoc).sort((a, b) => a - b);
  const unsaturation = ignoreUnsaturation
    ? []
    : [...(parent.doubles || []), ...(parent.triples || [])].map(bondLoc).sort((a, b) => a - b);
  const doubleUnsaturation = ignoreUnsaturation
    ? []
    : (parent.doubles || []).map(bondLoc).sort((a, b) => a - b);
  const groups = new Map();
  for (const p of prefixes) {
    if (!groups.has(p.prefix)) groups.set(p.prefix, []);
    groups.get(p.prefix).push(atomLoc(p.loc));
  }
  const names = [...groups.keys()].sort(comparePrefixes),
    allLocants = [...groups.values()].flat().sort((a, b) => a - b);
  const firstPrefix = names.length ? groups.get(names[0]).sort((a, b) => a - b) : [];
  return [...suffix, 0, ...unsaturation, 0, ...doubleUnsaturation, 0, ...allLocants, 0, ...firstPrefix];
}
/* The renumberings of a parent hydride read from a name, as maps from the locants of the name to
   the locants of another numbering the hydride admits, for its atoms and for its bonds (the
   locant of a bond is that of its first atom; parent-hydride.js). */
function renumberings(n, cyclic) {
  const hydride = {
    type: cyclic ? 'monocycle' : 'chain',
    atoms: Array.from({ length: n }, (_, k) => k)
  };
  const locantOf = k => hydrideLocant(hydride, k),
    bondKey = (a, b) => Math.min(a, b) + ':' + Math.max(a, b),
    canonicalBonds = hydrideBonds(hydride);
  return parentNumberings(hydride).map(order => {
    const atomMap = new Map(order.map((position, k) => [locantOf(position), locantOf(k)])),
      renumberedBond = new Map(
        hydrideBonds({ ...hydride, atoms: order }).map(([k, j]) => [bondKey(order[k], order[j]), locantOf(k)])
      ),
      bondMap = new Map(canonicalBonds.map(([a, b]) => [locantOf(a), renumberedBond.get(bondKey(a, b))]));
    return [atomMap, bondMap];
  });
}
export function hasPreferredNumbering(
  parent,
  prefixes,
  n,
  cyclic,
  ignoreUnsaturation = false,
  stereoDescriptors = []
) {
  const [identity, ...maps] = renumberings(n, cyclic);
  const [atomIdentity, bondIdentity] = identity;
  const baseline = numberingScore(parent, prefixes, n, atomIdentity, bondIdentity, ignoreUnsaturation),
    baselineStereo = stereochemicalNumberingScore(stereoDescriptors, atomIdentity, bondIdentity);
  return maps.every(([atomMap, bondMap]) => {
    const structural = compareLocantLists(
      numberingScore(parent, prefixes, n, atomMap, bondMap, ignoreUnsaturation),
      baseline
    );
    return (
      structural > 0 ||
      (structural === 0 &&
        compareLocantLists(
          stereochemicalNumberingScore(stereoDescriptors, atomMap, bondMap),
          baselineStereo
        ) >= 0)
    );
  });
}
/* `skeletonBonds`: the bonds of a ring system as pairs of positions (0-based), whose multiple
   bonds may have compound locants (P-31.1.4.2.4); otherwise a bond locant is a position followed
   by the next. */
export function validNamedParent(parent, n, cyclic, skeletonBonds = null) {
  const maxBond = n - 1 + (cyclic ? 1 : 0),
    allBonds = [...(parent.doubles || []), ...(parent.triples || [])],
    systemBonds =
      skeletonBonds && new Set(skeletonBonds.map(pair => ringSystemBondLocant(pair[0] + 1, pair[1] + 1))),
    validBond = systemBonds ? x => systemBonds.has(x) : x => Number.isInteger(x) && x >= 1 && x <= maxBond;
  if (
    allBonds.some(x => !validBond(x)) ||
    new Set(parent.doubles || []).size !== (parent.doubles || []).length ||
    new Set(parent.triples || []).size !== (parent.triples || []).length
  )
    return false;
  if ((parent.doubles || []).some(x => (parent.triples || []).includes(x))) return false;
  // Suffix locants: 1…n.
  if ((parent.locants || []).some(x => !(x >= 1) || Math.floor(x) > n || !Number.isInteger(x))) return false;
  return true;
}
/* P-64.1: a ketone carbon is bonded to two carbon atoms; at a chain end the second one must come
   from a carbon-attached prefix (1-phenylethan-1-one), otherwise the group is an aldehyde. */
// Prefixes attached through a skeletal atom: a carbon, or any ring atom of a ring group, a ring
// heteroatom included (P-66.1.3: 1-(piperidin-1-yl)ethan-1-one, di(1H-imidazol-1-yl)methanone).
// (Read when called: name-tree.js and this module import each other.)
// So is a group of silicon, phosphorus or boron (1-sililetan-1-ona, P-64.2.2.1).
const isSkeletalPrefix = prefix =>
  ['alkyl', 'mononuclearyl', 'heteroChainyl'].includes(prefix.kind) ||
  RING_PREFIX_KINDS.has(prefix.kind) ||
  // P-64.3, P-68.3.1.1.1: (amino-oxi)(fenil)metanona, 1-(metildissulfanil)etan-1-ona.
  /amino[)\]}]*oxi$|di(?:s?sulfan|s?selan|telan)il$/.test(prefix.text ?? '');
export function ketoneLocantsBondedToSkeleton(parent, prefixes, n, cyclic) {
  if (oxygenKind(parent.kind) !== 'ketone' || cyclic) return true;
  const skeletalPrefixesAt = loc =>
    prefixes
      .filter(entry => entry.loc === loc && isSkeletalPrefix(entry.prefix))
      .reduce((sum, entry) => sum + prefixBondOrder(entry.prefix), 0);
  // An inner carbon has two chain neighbours; a chain end needs one carbon prefix, and the one
  // carbon of methanone two (diphenylmethanone, P-64.2.2.1) or one
  // with a double bond (ciclo-hexilidenometanona). The double bond of a ketene fills its
  // end (P-64.2.2.4: prop-1-en-1-ona).
  const filled = loc => parent.doubles?.includes(loc === 1 ? 1 : n - 1);
  return (parent.locants || []).every(
    loc => (loc > 1 && loc < n) || (n > 1 && filled(loc)) || skeletalPrefixesAt(loc) >= (n === 1 ? 2 : 1)
  );
}
export function hasLongestNamedParent(parent, prefixes, n, cyclic) {
  if (cyclic) return true;
  const suffixLocants = parent.locants || [];
  for (const p of prefixes) {
    const branch = p.prefix;
    if (branch.kind !== 'alkyl') continue;
    const leftKeepsSuffix = suffixLocants.every(loc => loc <= p.loc),
      rightKeepsSuffix = suffixLocants.every(loc => loc >= p.loc);
    if (leftKeepsSuffix && branch.attachment + p.loc > n) return false;
    if (rightKeepsSuffix && branch.length - branch.attachment + 1 + n - p.loc + 1 > n) return false;
  }
  return true;
}
export function sameLocantSet(a, b) {
  const x = a.slice().sort((u, v) => u - v),
    y = b.slice().sort((u, v) => u - v);
  return x.length === y.length && x.every((loc, i) => loc === y[i]);
}
function parentNumberingSymmetries(n, cyclic, doubles, triples, suffixLocs) {
  const candidates = [];
  if (cyclic) {
    for (let shift = 0; shift < n; shift++)
      for (const direction of [1, -1]) {
        const atom = loc => ((((shift + direction * (loc - 1)) % n) + n) % n) + 1;
        const bond = loc => {
          const a = atom(loc),
            b = atom(loc === n ? 1 : loc + 1),
            aNext = a === n ? 1 : a + 1,
            bNext = b === n ? 1 : b + 1;
          return b === aNext ? a : a === bNext ? b : null;
        };
        candidates.push({ atom, bond });
      }
  } else {
    candidates.push({ atom: loc => loc, bond: loc => loc });
    if (n > 1) candidates.push({ atom: loc => n + 1 - loc, bond: loc => n - loc });
  }
  return candidates.filter(
    map =>
      sameLocantSet(suffixLocs.map(map.atom), suffixLocs) &&
      sameLocantSet(doubles.map(map.bond), doubles) &&
      sameLocantSet(triples.map(map.bond), triples)
  );
}
export function parentIsVertexTransitive(n, cyclic, doubles, triples, suffixLocs) {
  if (n <= 1) return true;
  return (
    new Set(parentNumberingSymmetries(n, cyclic, doubles, triples, suffixLocs).map(map => map.atom(1)))
      .size === n
  );
}
export function canOmitSuffixLocantForSymmetry(n, cyclic, doubles, triples, locants) {
  return locants.length === 1 && parentIsVertexTransitive(n, cyclic, doubles, triples, []);
}

/* P-31.1.4: the numbering of a parent is chosen by comparing, in order, the locants of the
   principal characteristic groups, of the multiple bonds (all, then double bonds), of all
   substituent prefixes together, of the prefix cited first in alphanumerical order, and finally
   the CIP stereodescriptors (P-31.1.4.3.4, P-92.1.4). createOrientationScorer returns that
   comparison key for a parent path read in a given direction. */
/* attachments: atoms that carry a free valence of the structure being named (the identical units
   and the central group of a multiplicative name, P-15.3). They take the lowest locants
   consistent with the numbering of the parent, right after the principal characteristic groups
   (P-15.3.2.1: 4,4′-oxydi(butan-2-one), 2,2′-oxydi(ethan-1-ol)). */
export function createOrientationScorer(view, principal, parent, labeler, attachments = []) {
  const { atoms, adj, cipGraph } = view;
  const describedDouble = (bond, system = null) => {
    try {
      const context = cipGraphContext(cipGraph);
      return system ? ringSystemDoubleDescriptor(context, bond, system) : cipDoubleDescriptor(context, bond);
    } catch (error) {
      rethrowUnlessRefusal(error);
      return null; // rejected after parent selection
    }
  };
  function pathStereoDescriptors(path) {
    const hydride = { ...parentHydride(parent), atoms: path },
      descriptors = [];
    path.forEach((atomIndex, k) => {
      if (!atoms[atomIndex].stereo) return;
      let kind = null;
      try {
        kind = cipTetraDescriptor(cipGraphContext(cipGraph), atomIndex);
      } catch (error) {
        rethrowUnlessRefusal(error);
        /* unsupported descriptor is rejected after parent selection */
      }
      if (kind) descriptors.push({ loc: hydrideLocant(hydride, k), kind });
    });
    for (const [k, j] of hydrideBonds(hydride)) {
      const bond = cipGraph.bonds.find(
        edge =>
          edge.o === 2 &&
          ((edge.a === path[k] && edge.b === path[j]) || (edge.b === path[k] && edge.a === path[j]))
      );
      if (!bond) continue;
      const kind = describedDouble(
        bond,
        hydride.type === 'system' && namesSmallRingDoubles(hydride, k, j) ? path : null
      );
      if (kind) descriptors.push({ loc: hydrideLocant(hydride, k), kind });
    }
    for (const { from, bond } of doubleBondsLeaving(cipGraph, path)) {
      const kind = describedDouble(bond);
      if (kind) descriptors.push({ loc: hydrideLocant(hydride, path.indexOf(from)), kind });
    }
    return descriptors.sort((a, b) => a.loc - b.loc);
  }
  /* `known`: the prefixes by the bond that leads to them, shared by the numberings of the same atoms. */
  function orientationScore(path, known = new Map()) {
    const hydride = { ...parentHydride(parent), atoms: path },
      locant = k => hydrideLocant(hydride, k),
      byValue = (a, b) => a - b;
    const suffix = principal.centers
        .filter(i => path.includes(i))
        .map(i => locant(path.indexOf(i)))
        .sort(byValue),
      uns = [],
      doubleUns = [];
    // P-31.1.4.2.4 (1): in a von Baeyer system, a multiple bond between positions that do not
    // follow each other has a compound locant (1(7)); as few of them as possible.
    let compound = 0;
    // The unsaturation of benzene, of a mancude heteromonocycle and of a fused system is part of
    // the hydride's name.
    if (!parent.aromatic && !parent.hetero?.mancude && !parent.fused)
      for (const [k, j] of hydrideBonds(hydride)) {
        if (parent.phane && phaneNamesBond(parent.phane, k, j)) continue;
        if (assemblyNamesBond(parent.assembly, k, j)) continue;
        const e = parent.skeleton.cadj.get(path[k]).find(x => x.i === path[j]);
        if (e && e.o > 1) {
          uns.push(hydrideBondLocant(hydride, k, j));
          if (e.o < 2.75) doubleUns.push(hydrideBondLocant(hydride, k, j));
          if (hydride.type === 'system' ? j !== k + 1 : parent.phane && !Number.isInteger(uns.at(-1)))
            compound++;
        }
      }
    uns.sort(byValue);
    doubleUns.sort(byValue);
    // Prefix locants: numerals on the parent, and the superscripts of the nitrogen locants of the
    // suffix groups (N1, N3). P-14.3.5: letter locants are lower than numerals (P-45.2.2: 'N,2' is lower than
    // '2,5'); between numberings of one parent, with as many N locants, the numerals decide, then the
    // superscripts (N4,2-dimethylpentane-2,4-diamine; N1-ethyl-N3-methylpropane-1,3-diamine).
    const groups = new Map(),
      add = (label, kind, loc) => {
        if (!groups.has(label)) groups.set(label, { numerals: [], nitrogen: [] });
        groups.get(label)[kind].push(loc);
      };
    for (let k = 0; k < path.length; k++)
      for (const e of adj[path[k]])
        if (atoms[e.i].el !== 'H' && !path.includes(e.i)) {
          if (!known.has(e)) {
            const onNitrogen = labeler.suffixNitrogenPrefixes(path[k], e),
              external = onNitrogen ? null : labeler.externalLabel(path[k], e, path);
            known.set(e, {
              onNitrogen,
              label: external && labeler.isDetachablePrefix(path[k], external) ? external : null
            });
          }
          const { onNitrogen, label } = known.get(e);
          if (onNitrogen) {
            // N3 comes before N′3, and both before N4.
            for (const { prefix, primes } of onNitrogen) add(prefix, 'nitrogen', locant(k) + primes / 1000);
            continue;
          }
          if (label) add(label, 'numerals', locant(k));
        }
    const cite = names => ({
        names,
        locantsOf: kind => names.flatMap(({ [kind]: locants }) => locants).sort(byValue),
        // P-31.1.4.3.4, P-45.2.3: the locants in the order the prefixes are cited (an N locant,
        // lower than any numeral, as -1), then the superscripts of the N locants in that order
        // ('N,2' is lower than '2,N').
        order: [
          ...names.flatMap(({ nitrogen, numerals }) => [
            ...nitrogen.map(() => -1),
            ...numerals.slice().sort(byValue)
          ]),
          ...names.flatMap(({ nitrogen }) => nitrogen.slice().sort(byValue))
        ]
      }),
      byName = (a, b) => comparePrefixNames(a.name, b.name),
      spelled = cite([...groups].map(([{ text }, own]) => ({ name: text, ...own })).sort(byName)),
      // Prefixes that differ only in their descriptors are alike until the configuration is compared (P-45.6).
      constitution = cite(
        Array.from(
          groupBy(spelled.names, ({ name }) => withoutDescriptors(name)),
          ([name, alike]) => ({
            name,
            numerals: alike.flatMap(({ numerals }) => numerals),
            nitrogen: alike.flatMap(({ nitrogen }) => nitrogen)
          })
        ).sort(byName)
      ),
      allNitrogenLocants = constitution.locantsOf('nitrogen'),
      allLocants = [...allNitrogenLocants.map(() => -1), ...constitution.locantsOf('numerals')],
      namesOf = ({ names }) =>
        names.flatMap(({ name, numerals, nitrogen }) => Array(numerals.length + nitrogen.length).fill(name));
    const stereoScore = stereochemicalDescriptorScore(pathStereoDescriptors(path));
    // A free valence on a suffix nitrogen counts at the parent atom that bears the nitrogen; one
    // on a carbon atom must be on the parent.
    if (attachments.some(i => !path.includes(i) && atoms[i].el === 'C')) return [[Infinity]];
    const onPath = attachments
        .map(i => (path.includes(i) ? i : adj[i].find(edge => path.includes(edge.i))?.i))
        .filter(i => i !== undefined),
      valences = onPath.map(i => locant(path.indexOf(i))).sort(byValue);
    // P-74.1.2, P-73.5.3.2: the ionic centers of the skeleton before the suffix locants; P-74.1.1:
    // with both in the skeleton, the anionic centers (-ide) first, then the cationic ones (-ium).
    const ionCharge = kind => suffixForm(kind)?.charge ?? 0,
      ions = (principal.skeletalIons ?? [])
        .filter(({ atom }) => path.includes(atom))
        .map(({ kind, atom }) => ({ sign: Math.sign(ionCharge(kind)), loc: locant(path.indexOf(atom)) })),
      ionLocants = test =>
        ions
          .filter(test)
          .map(({ loc }) => loc)
          .sort(byValue),
      ownSign = Math.sign(ionCharge(principal.kind)),
      ionic = !ions.length
        ? [suffix]
        : view.input.asSubstituent
          ? // P-73.6: the suffix stands for a free valence, which comes first (piperazin-4-io-1-il).
            [suffix, ionLocants(() => true)]
          : suffixForm(principal.kind)?.skeletal
            ? // P-73.5.2, P-72.5.2: the centers of one sign together, then those of the last suffix.
              [
                [...suffix, ...ionLocants(({ sign }) => sign === ownSign)].sort(byValue),
                suffix,
                ionLocants(({ sign }) => sign !== ownSign)
              ]
            : [ionLocants(() => true), suffix],
      principalAndValences = attachments.length ? [...ionic, valences] : ionic,
      // Last, between numberings still tied, the free valences in the order given: the first takes
      // the lower locant (the arms of a composite central group are numbered from the unit side,
      // oxybis(ethane-2,1-diyl), P-15.3).
      valenceOrder = onPath.map(i => locant(path.indexOf(i)));
    // The prefixes in order of citation, for chains whose locants are all the same (P-45.5).
    const withNames = key =>
      Object.assign(key, { prefixNames: namesOf(constitution), spelledNames: namesOf(spelled) });
    if (!namesHydrogenation(parent))
      return withNames([
        ...principalAndValences,
        [compound],
        uns,
        doubleUns,
        allLocants,
        allNitrogenLocants,
        constitution.order,
        stereoScore,
        spelled.order,
        valenceOrder
      ]);
    // P-14.4 (b)–(e) for a partially hydrogenated ring, a fused system or a hydrogenated ring
    // assembly (after its junctions, P-31.2.3.3.5): indicated hydrogen, then the principal groups,
    // then added hydrogen, then hydro prefixes.
    const hydrogenation = ringHydrogenation(view, principal, parent, path);
    if (!hydrogenation) return [[Infinity]];
    return withNames([
      hydrogenation.indicated,
      ...principalAndValences,
      hydrogenation.added,
      ...(parent.phane
        ? [[compound], ranked([...hydrogenation.hydro, ...uns]), hydrogenation.hydro, ranked(doubleUns)]
        : [hydrogenation.hydro]),
      allLocants,
      allNitrogenLocants,
      constitution.order,
      stereoScore,
      spelled.order,
      valenceOrder
    ]);
  }
  /* The part of the key that belongs to the parent hydride and its suffix (P-44.4.1), before the
     prefixes: all but the last members, those of the prefixes and the stereodescriptors. */
  orientationScore.ofHydride = path => {
    const key = orientationScore(path);
    return key.length > 6 ? key.slice(0, -6) : key;
  };
  return orientationScore;
}
/* P-26.4.3.3: composite locants compared by their primary locants first, then whole. */
const ranked = locants => {
  const whole = locants.slice().sort((a, b) => a - b);
  return [...whole.map(loc => Math.floor(loc / COMPOSITE_LOCANT_BASE)), ...whole];
};
/* Whether the parent names its hydrogenation from a mancude parent: a partially hydrogenated
   heteromonocycle, a fused system, a hydrogenated ring assembly (P-31.2). */
export function namesHydrogenation(parent) {
  return Boolean(
    parent.phane?.places.some(place => place.unit?.mancude) ||
    parent.hetero?.partial ||
    parent.fused ||
    parent.assembly?.saturated
  );
}
/* P-31.2, P-14.7: how a partially hydrogenated heteromonocycle, a fused system or a hydrogenated
   ring assembly numbered by `path` is named from its mancude parent: {indicated, added, hydro}
   (locants; heteromonocycles.js), or null. */
export function ringHydrogenation(view, principal, parent, path) {
  if (parent.assembly?.saturated) return assemblyHydrogenation(view, principal, parent, path);
  if (parent.phane) return phaneHydrogenation(view, principal, parent, path);
  const { atoms, adj } = view,
    locant = k => hydrideLocant({ ...parentHydride(parent), atoms: path }, k),
    // P-58.2.2: suffix atoms the mancude parent cannot hold without added hydrogen: those with an
    // exocyclic double bond (-one), and a fusion atom of a fused system, which has no hydrogen
    // (naphthalene-4a(2H)-carboxylic acid).
    exo = path.flatMap((atom, k) =>
      principal.centers.includes(atom) &&
      (adj[atom].some(edge => edge.o === 2 && !path.includes(edge.i)) ||
        (parent.fused && lacksSuffixRoom(parent.fused.template, k)) ||
        // quinoline-1(2H)-carboxylic acid.
        (atoms[atom].el === 'N' && !atoms[atom].q))
        ? [locant(k)]
        : []
    );
  if (parent.fused) {
    const { template, saturated } = parent.fused;
    return (
      hydrogenationSplits(
        path.flatMap((atom, k) => (saturated.has(atom) ? [locant(k)] : [])),
        exo,
        template.indicatedCount,
        locants => Boolean(fusedDoubleBonds(template, locants))
      )[0] ?? null
    );
  }
  const elements = path.map(atom => atoms[atom].el),
    saturated = path.flatMap((atom, k) => (parent.hetero.partial.has(atom) ? [k + 1] : []));
  return hydroDescriptions(elements, saturated, exo)[0] ?? null;
}
/* P-31.2.3.3.5: a hydrogenated ring assembly numbered by `path`, named from its mancude
   assembly: each component keeps its indicated hydrogen (the fewest saturated positions its
   junctions allow, P-28.2.3); the other saturated positions are added hydrogen and hydro
   prefixes. */
function assemblyHydrogenation(view, principal, parent, path) {
  const { atoms, adj } = view,
    { units, junctions, saturated } = parent.assembly,
    size = units[0].size,
    count = units.length,
    hydride = { ...parentHydride(parent), atoms: path },
    locant = k => hydrideLocant(hydride, k),
    component = assemblyComponent(
      path.slice(0, size).map(atom => atoms[atom].el),
      units[0].bonds
    ),
    junctionCounts = Array.from({ length: count }, () => new Map());
  for (const end of junctions.flat()) {
    const k = path.indexOf(end.atom),
      counts = junctionCounts[Math.floor(k / size)];
    // A double junction (P-28.2.1) takes two free valences.
    counts.set(k % size, (counts.get(k % size) ?? 0) + (parent.assembly.ylidene ? 2 : 1));
  }
  const indexOf = new Map(path.map((_, k) => [locant(k), k])),
    // P-58.2.2: suffix atoms the mancude parent cannot hold without added hydrogen (see
    // ringHydrogenation).
    exo = path.flatMap((atom, k) =>
      principal.centers.includes(atom) &&
      (adj[atom].some(edge => edge.o === 2 && !path.includes(edge.i)) || component.ringBonds(k % size) > 2)
        ? [locant(k)]
        : []
    ),
    indicatedCount = junctionCounts.reduce((sum, counts) => sum + fewestIndicated(component, counts), 0),
    kekule = locants => {
      const byPlace = junctionCounts.map(() => []);
      for (const loc of locants) {
        const k = indexOf.get(loc);
        byPlace[Math.floor(k / size)].push(k % size);
      }
      return byPlace.every((positions, place) =>
        Boolean(componentDoubleBonds(component, positions, junctionCounts[place]))
      );
    };
  return (
    hydrogenationSplits(
      path.flatMap((atom, k) => (saturated.has(atom) ? [locant(k)] : [])),
      exo,
      indicatedCount,
      kekule
    )[0] ?? null
  );
}
/* Whether the bond between positions k and j belongs to a mancude amplificant, whose name implies it. */
export function phaneNamesBond(phane, k, j) {
  return phane.places.some(
    ({ start, size, unit }) =>
      unit?.mancude && k >= start && k < start + size && j >= start && j < start + size
  );
}
/* P-31.2.3.3.4, P-26.4.3.4: the hydrogenation of the mancude amplificants of a phane, each by itself. */
function phaneHydrogenation(view, principal, parent, path) {
  const { atoms, adj } = view,
    { places, bonds, locants } = parent.phane,
    result = { indicated: [], added: [], hydro: [] },
    // Two numberings may place units of the same name at each other's nodes.
    saturated = new Set(places.flatMap(({ unit }) => unit?.saturated ?? []));
  for (const { start, size, unit } of places) {
    if (!unit?.mancude) continue;
    const own = path.slice(start, start + size),
      component = assemblyComponent(
        own.map(atom => atoms[atom].el),
        unit.bonds
      ),
      junctionCounts = new Map();
    for (const bond of bonds)
      for (const [k, other] of [bond, [bond[1], bond[0]]])
        if (k >= start && k < start + size && !(other >= start && other < start + size))
          junctionCounts.set(k - start, (junctionCounts.get(k - start) ?? 0) + 1);
    const positions = own.flatMap((atom, k) => (saturated.has(atom) ? [k] : []));
    if (!positions.length) continue;
    const exo = own.flatMap((atom, k) =>
        principal.centers.includes(atom) &&
        (adj[atom].some(edge => edge.o === 2 && !path.includes(edge.i)) || component.ringBonds(k) > 2)
          ? [locants[start + k]]
          : []
      ),
      at = new Map(own.map((_, k) => [locants[start + k], k])),
      split = hydrogenationSplits(
        positions.map(k => locants[start + k]),
        exo,
        fewestIndicated(component, junctionCounts),
        list =>
          Boolean(
            componentDoubleBonds(
              component,
              list.map(loc => at.get(loc)),
              junctionCounts
            )
          )
      )[0];
    if (!split) return null;
    for (const key of Object.keys(result)) result[key].push(...split[key]);
  }
  return result;
}
/* Numbers the parent: of the numberings the parent hydride admits, the one P-31.1.4 prefers. */
export function chooseParentNumbering(parent, orientationScore) {
  const prefixes = new Map(),
    scored = parentNumberings(parentHydride(parent)).map(path => ({
      path,
      score: orientationScore(path, prefixes)
    }));
  scored.sort((a, b) => compareNumberingKeys(a.score, b.score));
  parent.parentPath = scored[0].path;
}
