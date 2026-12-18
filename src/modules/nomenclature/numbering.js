import { rethrowUnlessRefusal } from './errors.js';
import { cipDoubleDescriptor, cipGraphContext, cipTetraDescriptor } from './cip.js';
import { RING_PREFIX_KINDS, comparePrefixes } from './name-tree.js';
import { hydroDescriptions, hydrogenationSplits } from './heteromonocycles.js';
import { fusedDoubleBonds } from './fused-rings.js';
import { assemblyComponent, componentDoubleBonds, fewestIndicated } from './ring-assemblies.js';
import { readNitrogenLocant, ringSystemBondLocant } from './lexicon.js';
import { suffixForm } from './suffixes.js';
import { compareLocantLists, compareNumberingKeys } from './locants.js';
import {
  hydrideBondLocant,
  hydrideBonds,
  hydrideLocant,
  parentHydride,
  parentNumberings
} from './parent-hydride.js';
const CIP_NUMBERING_PREFERENCE = Object.freeze({ Z: 0, R: 0, M: 0, r: 0, E: 1, S: 1, P: 1, s: 1 });
export function stereochemicalDescriptorScore(descriptors) {
  return descriptors
    .map(descriptor => ({
      priority:
        descriptor.priority === undefined ? CIP_NUMBERING_PREFERENCE[descriptor.kind] : descriptor.priority,
      loc: descriptor.loc
    }))
    .filter(descriptor => Number.isFinite(descriptor.loc) && descriptor.priority !== undefined)
    .sort((a, b) => a.priority - b.priority || a.loc - b.loc)
    .flatMap(descriptor => [descriptor.priority, descriptor.loc]);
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
/* P-14.3.5: italic letter locants are lower than numerals. Nitrogen locants (N, N′, N1, N′3) are
   ordered by their superscript, then their primes (N1, N1, N′1, N2…); other letter locants come
   next, then numerals. */
function comparePrefixLocantTokens(a, b) {
  const key = locant => {
    if (typeof locant === 'number') return { rank: 3, value: locant };
    const text = String(locant).trim(),
      nitrogen = readNitrogenLocant(text);
    if (nitrogen) return { rank: 1, value: (nitrogen.at ?? 0) * 100 + nitrogen.primes };
    if (/^[a-z]$/i.test(text)) return { rank: 2, value: text.toUpperCase() };
    if (/^\d+$/.test(text)) return { rank: 3, value: Number(text) };
    return { rank: 2, value: text };
  };
  const left = key(a),
    right = key(b),
    rankDifference = left.rank - right.rank;
  if (rankDifference) return rankDifference;
  if (left.value === right.value) return 0;
  if (typeof left.value === 'number' && typeof right.value === 'number') return left.value - right.value;
  return String(left.value).localeCompare(String(right.value), 'pt');
}
export function comparePrefixLocants(a, b) {
  const left = Array.isArray(a) ? a : [a],
    right = Array.isArray(b) ? b : [b];
  for (let i = 0; i < Math.min(left.length, right.length); i++) {
    const difference = comparePrefixLocantTokens(left[i], right[i]);
    if (difference) return difference;
  }
  return left.length - right.length;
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
const isSkeletalPrefix = prefix => prefix.kind === 'alkyl' || RING_PREFIX_KINDS.has(prefix.kind);
export function ketoneLocantsBondedToSkeleton(parent, prefixes, n, cyclic) {
  if (parent.kind !== 'ketone' || cyclic) return true;
  const skeletalPrefixesAt = loc =>
    prefixes.filter(entry => entry.loc === loc && isSkeletalPrefix(entry.prefix)).length;
  // An inner carbon has two chain neighbours; a chain end needs one carbon prefix, and the one
  // carbon of methanone two (diphenylmethanone, P-64.2.2.1).
  return (parent.locants || []).every(
    loc => (loc > 1 && loc < n) || skeletalPrefixesAt(loc) >= (n === 1 ? 2 : 1)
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
      let kind = null;
      try {
        kind = cipDoubleDescriptor(cipGraphContext(cipGraph), bond);
      } catch (error) {
        rethrowUnlessRefusal(error);
        /* unsupported descriptor is rejected after parent selection */
      }
      if (kind) descriptors.push({ loc: hydrideLocant(hydride, k), kind });
    }
    return descriptors.sort((a, b) => a.loc - b.loc);
  }
  function orientationScore(path) {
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
        const e = parent.skeleton.cadj.get(path[k]).find(x => x.i === path[j]);
        if (e && e.o > 1) {
          uns.push(hydrideBondLocant(hydride, k, j));
          if (e.o < 2.75) doubleUns.push(hydrideBondLocant(hydride, k, j));
          if (hydride.type === 'system' && j !== k + 1) compound++;
        }
      }
    uns.sort(byValue);
    doubleUns.sort(byValue);
    // Prefix locants: numerals on the parent, and the superscripts of the nitrogen locants of the
    // suffix groups (N1, N3). P-14.3.5: letter locants are lower than numerals; as all numberings
    // cite the same number of N locants, the numerals decide first, then the superscripts
    // (N4,2-dimethylpentane-2,4-diamine; N1-ethyl-N3-methylpropane-1,3-diamine).
    const groups = new Map(),
      add = (label, kind, loc) => {
        if (!groups.has(label)) groups.set(label, { numerals: [], nitrogen: [] });
        groups.get(label)[kind].push(loc);
      };
    for (let k = 0; k < path.length; k++)
      for (const e of adj[path[k]])
        if (atoms[e.i].el !== 'H' && !path.includes(e.i)) {
          const onNitrogen = labeler.suffixNitrogenPrefixes(path[k], e);
          if (onNitrogen) {
            for (const label of onNitrogen) add(label, 'nitrogen', locant(k));
            continue;
          }
          const label = labeler.externalLabel(path[k], e, path);
          if (label && labeler.isDetachablePrefix(path[k], label)) add(label, 'numerals', locant(k));
        }
    const names = [...groups.keys()].sort(comparePrefixes),
      locantsOf = (kind, labels) => labels.flatMap(label => groups.get(label)[kind]).sort(byValue),
      allLocants = locantsOf('numerals', names),
      allNitrogenLocants = locantsOf('nitrogen', names),
      // P-31.1.4.3.4, P-45.2.3: the locants in the order the prefixes are cited (an N locant,
      // lower than any numeral, as -1), then the superscripts of the N locants in that order
      // ('N,2' is lower than '2,N').
      citationOrder = [
        ...names.flatMap(label => [
          ...groups.get(label).nitrogen.map(() => -1),
          ...groups.get(label).numerals.slice().sort(byValue)
        ]),
        ...names.flatMap(label => groups.get(label).nitrogen.slice().sort(byValue))
      ];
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
    const skeletalCations = (principal.skeletalCations ?? [])
        .filter(i => path.includes(i))
        .map(i => locant(path.indexOf(i)))
        .sort(byValue),
      ionic = !skeletalCations.length
        ? [suffix]
        : suffixForm(principal.kind)?.skeletal
          ? [suffix, skeletalCations]
          : [skeletalCations, suffix],
      principalAndValences = attachments.length ? [...ionic, valences] : ionic,
      // Last, between numberings still tied, the free valences in the order given: the first takes
      // the lower locant (the arms of a composite central group are numbered from the unit side,
      // oxybis(ethane-2,1-diyl), P-15.3).
      valenceOrder = onPath.map(i => locant(path.indexOf(i)));
    if (!namesHydrogenation(parent))
      return [
        ...principalAndValences,
        [compound],
        uns,
        doubleUns,
        allLocants,
        allNitrogenLocants,
        citationOrder,
        stereoScore,
        valenceOrder
      ];
    // P-14.4 (b)–(e) for a partially hydrogenated ring, a fused system or a hydrogenated ring
    // assembly (after its junctions, P-31.2.3.3.5): indicated hydrogen, then the principal groups,
    // then added hydrogen, then hydro prefixes.
    const hydrogenation = ringHydrogenation(view, principal, parent, path);
    if (!hydrogenation) return [[Infinity]];
    return [
      hydrogenation.indicated,
      ...principalAndValences,
      hydrogenation.added,
      hydrogenation.hydro,
      allLocants,
      allNitrogenLocants,
      citationOrder,
      stereoScore,
      valenceOrder
    ];
  }
  return orientationScore;
}
/* Whether the parent names its hydrogenation from a mancude parent: a partially hydrogenated
   heteromonocycle, a fused system, a hydrogenated ring assembly (P-31.2). */
export function namesHydrogenation(parent) {
  return Boolean(parent.hetero?.partial || parent.fused || parent.assembly?.saturated);
}
/* P-31.2, P-14.7: how a partially hydrogenated heteromonocycle, a fused system or a hydrogenated
   ring assembly numbered by `path` is named from its mancude parent: {indicated, added, hydro}
   (locants; heteromonocycles.js), or null. */
export function ringHydrogenation(view, principal, parent, path) {
  if (parent.assembly?.saturated) return assemblyHydrogenation(view, principal, parent, path);
  const { atoms, adj } = view,
    locant = k => hydrideLocant({ ...parentHydride(parent), atoms: path }, k),
    // P-58.2.2: suffix atoms the mancude parent cannot hold without added hydrogen: those with an
    // exocyclic double bond (-one), and a fusion atom of a fused system, which has no hydrogen
    // (naphthalene-4a(2H)-carboxylic acid).
    exo = path.flatMap((atom, k) =>
      principal.centers.includes(atom) &&
      (adj[atom].some(edge => edge.o === 2 && !path.includes(edge.i)) ||
        (parent.fused && parent.fused.template.neighbors[k].length > 2))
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
    counts.set(k % size, (counts.get(k % size) ?? 0) + 1);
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
/* Numbers the parent: of the numberings the parent hydride admits, the one P-31.1.4 prefers. */
export function chooseParentNumbering(parent, orientationScore) {
  const scored = parentNumberings(parentHydride(parent)).map(path => ({
    path,
    score: orientationScore(path)
  }));
  scored.sort((a, b) => compareNumberingKeys(a.score, b.score));
  parent.parentPath = scored[0].path;
}
