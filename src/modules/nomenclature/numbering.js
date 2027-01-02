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
  chalcogenRunLength,
  comparePrefixNames,
  comparePrefixes,
  prefixBondOrder
} from './name-tree.js';
import { stereodescriptorsOf } from './perception.js';
import { withoutDescriptors } from './stereodescriptors.js';
import { hydroDescriptions, hydrogenationSplits } from './heteromonocycles.js';
import { dehydroLocants } from './parent-description.js';
import {
  hasKekuleForm,
  isEndingBond,
  lacksSuffixRoom,
  localizedLocants,
  saturatedPositions,
  templateOfStructure
} from './fused-rings.js';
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
  doubleBondPlace,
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
  // P-68.3.1.3.6: bis(diazenil)metanona.
  (prefix.kind === 'hydrazinyl' && prefix.unit === 'diazen') ||
  // P-64.3, P-68.3.1.1.1: (amino-oxi)(fenil)metanona, 1-(metildissulfanil)etan-1-ona; of three chalcogen atoms or
  // more, any (P-68.4.2.4: 1-[(metilperoxi)sulfanil]butan-1-ona).
  /amino[)\]}]*oxi$|di(?:s?sulfan|s?selan|telan)il$/.test(prefix.text ?? '') ||
  // P-64.3.2: 1-(metanossulfonil)etan-1-ona, 1-nitroetan-1-ona.
  /^nitro(?:so)?$|(?:sulf|selen|telur)[io]n[a-z]*il[)\]}]*$/.test(prefix.text ?? '') ||
  chalcogenRunLength(prefix) > 2;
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

const byValue = (a, b) => a - b;
/* The descriptor that `describe` gives; null for one that is not provided, which is rejected after the choice of the
   parent. */
function descriptorOrNull(describe) {
  try {
    return describe();
  } catch (error) {
    rethrowUnlessRefusal(error);
    return null;
  }
}
/* The stereodescriptors of the atoms of `path`, of its bonds and of the double bonds that leave it, by locant:
   [{loc, to?, kind}]. Those of a fragment, whose atoms have no marks, are the ones they have in the whole molecule. */
function pathStereoDescriptors({ atoms, cipGraph, isFragment }, parent, path) {
  const hydride = { ...parentHydride(parent), atoms: path },
    source = isFragment ? stereodescriptorsOf(atoms) : null,
    descriptors = [],
    add = (place, describe) => {
      const kind = descriptorOrNull(describe);
      if (kind) descriptors.push({ ...place, kind });
    },
    at = k => ({ loc: hydrideLocant(hydride, k) }),
    ofDouble = bond =>
      source ? source.double(bond.a, bond.b) : cipDoubleDescriptor(cipGraphContext(cipGraph), bond);
  path.forEach((atom, k) => {
    if (source) add(at(k), () => source.tetra(atom));
    else if (atoms[atom].stereo) add(at(k), () => cipTetraDescriptor(cipGraphContext(cipGraph), atom));
  });
  for (const [k, j] of hydrideBonds(hydride)) {
    const bond = cipGraph.bonds.find(
      edge =>
        edge.o === 2 &&
        ((edge.a === path[k] && edge.b === path[j]) || (edge.b === path[k] && edge.a === path[j]))
    );
    if (bond)
      add(doubleBondPlace(hydride, k, j), () => {
        if (hydride.type === 'phane' || !namesSmallRingDoubles(hydride, k, j)) return ofDouble(bond);
        return source
          ? source.inSystem(bond.a, bond.b, path)
          : ringSystemDoubleDescriptor(cipGraphContext(cipGraph), bond, path);
      });
  }
  for (const { from, bond } of doubleBondsLeaving(cipGraph, path))
    add(at(path.indexOf(from)), () => ofDouble(bond));
  return descriptors.sort((a, b) => a.loc - b.loc);
}
/* Whether the order of the bond between positions k and j is part of the name of the hydride: that of benzene, of a
   mancude heteromonocycle or component, of a fused system. The others are cited by the endings -eno and -ino. */
function hydrideNamesBond({ aromatic, hetero, fused, phane, assembly }, k, j) {
  if (aromatic || hetero?.mancude) return true;
  if (fused) return !isEndingBond(fused.template, k, j);
  if (phane) return phaneNamesBond(phane, k, j);
  return (
    Boolean(assembly) &&
    (!['monocycle', 'system'].includes(assembly.units[0].type) || assemblyNamesBond(assembly, k, j))
  );
}
/* The locants of the multiple bonds that the endings -eno and -ino of a parent numbered by `hydride` cite:
   {doubles, triples, compound}. P-31.1.4.2.4 (1): a multiple bond between positions that do not follow each other has
   a compound locant (1(7)); `compound` counts them, as few as possible. */
export function unsaturationLocants(parent, hydride) {
  const doubles = [],
    triples = [],
    path = hydride.atoms;
  let compound = 0;
  for (const [k, j] of hydrideBonds(hydride)) {
    const order = parent.skeleton.cadj.get(path[k])?.find(edge => edge.i === path[j])?.o ?? 1;
    if (order === 1 || hydrideNamesBond(parent, k, j)) continue;
    const loc = hydrideBondLocant(hydride, k, j);
    (order < 2.75 ? doubles : triples).push(loc);
    if (loc !== hydrideLocant(hydride, k) && loc !== hydrideLocant(hydride, j)) compound++;
  }
  return { doubles: doubles.sort(byValue), triples: triples.sort(byValue), compound };
}
/* The prefixes of a parent numbered by `hydride`, with their locants: Map prefix → {numerals, nitrogen}, the numerals
   on the parent and the superscripts of the nitrogen locants of the suffix groups (N1, N3). `known`: the prefixes by
   the bond that leads to them, shared by the numberings of the same atoms. */
function locatedPrefixes({ atoms, adj }, labeler, hydride, known) {
  const path = hydride.atoms,
    groups = new Map(),
    add = (label, kind, loc) => {
      if (!groups.has(label)) groups.set(label, { numerals: [], nitrogen: [] });
      groups.get(label)[kind].push(loc);
    };
  path.forEach((atom, k) => {
    for (const e of adj[atom])
      if (atoms[e.i].el !== 'H' && !path.includes(e.i)) {
        if (!known.has(e)) {
          const onNitrogen = labeler.suffixNitrogenPrefixes(atom, e),
            external = onNitrogen ? null : labeler.externalLabel(atom, e, path);
          known.set(e, {
            onNitrogen,
            label: external && labeler.isDetachablePrefix(atom, external) ? external : null
          });
        }
        const { onNitrogen, label } = known.get(e),
          locant = hydrideLocant(hydride, k);
        // N3 comes before N′3, and both before N4.
        if (onNitrogen)
          for (const { prefix, primes } of onNitrogen) add(prefix, 'nitrogen', locant + primes / 1000);
        else if (label) add(label, 'numerals', locant);
      }
  });
  return groups;
}
/* The prefixes [{name, numerals, nitrogen}] in the order of their citation, with what the numberings compare of them.
   P-14.3.5: letter locants are lower than numerals (P-45.2.2: 'N,2' is lower than '2,5'); between numberings of one
   parent, with as many N locants, the numerals decide, then the superscripts (N4,2-dimethylpentane-2,4-diamine;
   N1-ethyl-N3-methylpropane-1,3-diamine). */
function citedInOrder(prefixes) {
  const names = prefixes.sort((a, b) => comparePrefixNames(a.name, b.name));
  return {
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
    ],
    eachName: () =>
      names.flatMap(({ name, numerals, nitrogen }) => Array(numerals.length + nitrogen.length).fill(name))
  };
}
/* The prefixes as they are spelled, and without their stereodescriptors: those that differ only in their descriptors
   are alike until the configuration is compared (P-45.6). */
function prefixCitations(groups) {
  const spelled = citedInOrder([...groups].map(([{ text }, own]) => ({ name: text, ...own }))),
    constitution = citedInOrder(
      Array.from(
        groupBy(spelled.names, ({ name }) => withoutDescriptors(name)),
        ([name, alike]) => ({
          name,
          numerals: alike.flatMap(({ numerals }) => numerals),
          nitrogen: alike.flatMap(({ nitrogen }) => nitrogen)
        })
      )
    );
  return { spelled, constitution };
}
/* P-74.1.2, P-73.5.3.2: the locants of the ionic centers of the skeleton before those of the suffix; P-74.1.1:
   with both in the skeleton, the anionic centers (-ide) first, then the cationic ones (-ium). */
function suffixCriteria(view, principal, path, locant) {
  const ionCharge = kind => suffixForm(kind)?.charge ?? 0,
    suffix = principal.centers
      .filter(i => path.includes(i))
      .map(i => locant(path.indexOf(i)))
      .sort(byValue),
    ions = (principal.skeletalIons ?? [])
      .filter(({ atom }) => path.includes(atom))
      .map(({ kind, atom }) => ({ sign: Math.sign(ionCharge(kind)), loc: locant(path.indexOf(atom)) })),
    ionLocants = test =>
      ions
        .filter(test)
        .map(({ loc }) => loc)
        .sort(byValue),
    ownSign = Math.sign(ionCharge(principal.kind));
  if (!ions.length) return [suffix];
  // P-73.6: the suffix stands for a free valence, which comes first (piperazin-4-io-1-il).
  if (view.input.asSubstituent) return [suffix, ionLocants(() => true)];
  // P-73.5.2, P-72.5.2: the centers of one sign together, then those of the last suffix.
  return suffixForm(principal.kind)?.skeletal
    ? [
        [...suffix, ...ionLocants(({ sign }) => sign === ownSign)].sort(byValue),
        suffix,
        ionLocants(({ sign }) => sign !== ownSign)
      ]
    : [ionLocants(() => true), suffix];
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
  const { atoms, adj } = view;
  function orientationScore(path, known = new Map()) {
    const hydride = { ...parentHydride(parent), atoms: path },
      locant = k => hydrideLocant(hydride, k),
      { doubles, triples, compound } = unsaturationLocants(parent, hydride),
      multiple = [...doubles, ...triples].sort(byValue),
      { spelled, constitution } = prefixCitations(locatedPrefixes(view, labeler, hydride, known)),
      stereoScore = stereochemicalDescriptorScore(pathStereoDescriptors(view, parent, path));
    // A free valence on a suffix nitrogen counts at the parent atom that bears the nitrogen; one
    // on a carbon atom must be on the parent.
    if (attachments.some(i => !path.includes(i) && atoms[i].el === 'C')) return [[Infinity]];
    const hydrogenates = namesHydrogenation(parent),
      // P-14.4 (b)–(e) for a partially hydrogenated ring, a fused system or a hydrogenated ring
      // assembly (after its junctions, P-31.2.3.3.5): indicated hydrogen, then the principal groups,
      // then added hydrogen, then hydro prefixes.
      hydrogenation = hydrogenates ? ringHydrogenation(view, principal, parent, path) : null;
    if (hydrogenates && !hydrogenation) return [[Infinity]];
    const template = parent.fused && templateOfStructure(parent.fused.template, path, atoms);
    if (parent.fused && !template) return [[Infinity]];
    const allNitrogenLocants = constitution.locantsOf('nitrogen'),
      // Last, between numberings still tied, the free valences in the order given: the first takes
      // the lower locant (the arms of a composite central group are numbered from the unit side,
      // oxybis(ethane-2,1-diyl), P-15.3).
      valenceOrder = attachments
        .map(i => (path.includes(i) ? i : adj[i].find(edge => path.includes(edge.i))?.i))
        .filter(i => i !== undefined)
        .map(i => locant(path.indexOf(i))),
      principalAndValences = [
        ...suffixCriteria(view, principal, path, locant),
        ...(attachments.length ? [valenceOrder.slice().sort(byValue)] : [])
      ],
      // P-31.2.1: as low as the hydro prefixes and the endings, all together.
      dehydro = dehydroLocants(path, locant, atoms),
      ofHydride = !hydrogenation
        ? [...principalAndValences, [compound], multiple, doubles, dehydro]
        : [
            hydrogenation.indicated,
            ...principalAndValences,
            hydrogenation.added,
            ...(parent.phane || parent.fused?.template.endingBonds.length
              ? [
                  [compound],
                  ranked([...hydrogenation.hydro, ...dehydro, ...multiple]),
                  dehydro,
                  hydrogenation.hydro,
                  ranked(doubles)
                ]
              : [[...hydrogenation.hydro, ...dehydro].sort(byValue), dehydro])
          ],
      key = [
        ...ofHydride,
        [...allNitrogenLocants.map(() => -1), ...constitution.locantsOf('numerals')],
        allNitrogenLocants,
        constitution.order,
        template ? localizedLocants(template) : [],
        stereoScore,
        spelled.order,
        valenceOrder
      ];
    // The prefixes in order of citation, for chains whose locants are all the same (P-45.5).
    return Object.assign(key, { prefixNames: constitution.eachName(), spelledNames: spelled.eachName() });
  }
  /* The part of the key that belongs to the parent hydride and its suffix (P-44.4.1), before the
     prefixes: all but the last members, those of the prefixes, the symbol Δ and the stereodescriptors. */
  orientationScore.ofHydride = path => {
    const key = orientationScore(path);
    return key.length > 7 ? key.slice(0, -7) : key;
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
    const { template } = parent.fused;
    return (
      hydrogenationSplits(
        saturatedPositions(parent.fused, path).map(locant),
        exo,
        template.indicatedCount,
        locants => hasKekuleForm(template, locants)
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
function phaneNamesBond(phane, k, j) {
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
