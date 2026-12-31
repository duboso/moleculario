import { applyIUPACStereo } from './cip.js';
import { readHeteroatomCenter } from './heteroatom-centers.js';
import {
  iminesFillParent,
  impliedOnNitrogen,
  impliedPrefixLocants,
  ureaPrefixLocants
} from './locant-omission.js';
import { MAX_SEARCH_CHARS, norm } from '../constants.js';
import { NomenclatureError, rethrowUnlessRefusal } from './errors.js';
import { readMultipliedCarbamicAcid } from './carbamic-units.js';
import { oxoacidOfAnion, readOxoacidName } from './oxoacids.js';
import { placesOf } from './locants.js';
import { namedGraphsEquivalent } from './verification.js';
import {
  acidHydroxyls,
  addNameAtom,
  addNameBond,
  addPrefix,
  assemblyHasLocants,
  beginOrganyls,
  buildSubstitutiveStructure,
  completeNamedStructure,
  recordedPrefixes,
  setNamedBondOrder,
  validateNamedGraph,
  completePrefixStereodescriptors
} from './graph-builder.js';
import {
  hydrogenPrefix,
  internalOrder,
  internalSpelling,
  IUPAC_COMPLEX_MULTIPLIERS,
  IUPAC_MULTIPLIERS,
  IUPAC_ROOTS,
  citeLocant,
  LOCANT_PATTERN,
  withoutNestedSuperscripts,
  nitrogenLocant,
  normalizeEnclosingMarks,
  normalizeEnglishIUPACName,
  organylGroupName,
  organylWord,
  protectStereodescriptors,
  readStereodescriptorList,
  readLocant,
  restoreStereodescriptors,
  SUPERSCRIPT_DIGITS
} from './lexicon.js';
import {
  hasLongestNamedParent,
  hasPreferredNumbering,
  ketoneLocantsBondedToSkeleton,
  parentIsVertexTransitive,
  validNamedParent
} from './numbering.js';
import { requirePrefixTree, parsePrefixNames } from './prefixes.js';
import { LAMBDA_PATTERN, markedElement } from './bonding-numbers.js';
import { HANTZSCH_ELEMENTS, HANTZSCH_PREFIXES } from './heteromonocycles.js';
import { nameSimpleCyclicReplacement } from './replacement.js';
import {
  appendGraph,
  readPolyvalentGroup,
  descriptorPiece,
  joinAtoms,
  letteredNitrogen,
  readMultiplicativeName,
  suffixNitrogen
} from './multiplicative.js';
import { readRadicalName, readYliumName } from './radicals.js';
import { readChalcogenChain } from './chalcogen-chains.js';
import { readMultipliedIon } from './multiplied-ions.js';
import { readUronium } from './uronium.js';
import { readLambdaIon } from './lambda-ions.js';
import { readHeteroatomIon } from './heteroatom-ions.js';
import { readOrganometallicName } from './organometallics.js';
import { readAnhydrideName } from './anhydrides.js';
import { isAcylHalideName, readAcylHalideName } from './acyl-halides.js';
import { readCarbonicAcid } from './carbonic-acids.js';
import { readClassWords, readPolycarbonicAcid } from './polycarbonic-acids.js';
import { readHydroxylamineName, readSuffixedHydroxylamine } from './hydroxylamine.js';
import { readCommonHydrideName, readMononuclearHydrideName } from './mononuclear.js';
import { readRetainedName } from './retained-names.js';
import { expandOxamic, expandRetainedYlium } from './render.js';
import { readAcyliumName } from './acylium.js';
import { readPolynuclearOxoacid } from './polynuclear-oxoacids.js';
import { readFunctionalOxide } from './imine-oxides.js';
import { readCyanamide, readCyanate, readCyanicAcid, readCyanicDerivative } from './cyanates.js';
import { readThioateAnion } from './thioate-anions.js';
import { readAmidiniumName } from './amidinium.js';
import { fusedTemplateNamed } from './fused-rings.js';
import { phaneReadLocant } from './phanes.js';
import { assemblyReadLocant, readHydrideEnding, readSubstitutiveParents } from './substitutive-grammar.js';
import { twoAtomLocantsImplied, twoAtomPlacements } from './name-tree.js';
import { chainEndPair, heteroChainNamed } from './hetero-chains.js';
import { readAdduct } from './adducts.js';
import { readWithoutCharge } from './metal-charges.js';
import { readInorganicIon, readSaltName, readUsualAnion } from './salts.js';
import { hasIsotopeDescriptor, readIsotopicName } from './isotopes.js';
import { readGeneralName } from './general-names.js';
import { portugueseFromEnglish } from './english-names.js';
import { bareHydride, composedOf, copyAt } from './name-composition.js';
import { samePrefix } from './implied-locants.js';
import {
  isHalideWord,
  readEsterWords,
  extractNitrogenLocatedPrefixes,
  readOrganylWord
} from './located-prefixes.js';
// The primes of a stereodescriptor's locant say which unit of a multiplicative name it is on, or
// which component of a spiro system; they follow the number (6′aR, P-14.3.5) or the locant (6a′R).
const STEREODESCRIPTOR_PART = new RegExp(
  `^(?:(\\d+)([′']*)((?:[a-i][${SUPERSCRIPT_DIGITS}]*|[${SUPERSCRIPT_DIGITS}]+)?))?([′']*)([RSEZrsez])$`
);
function parseLocantList(raw, expected = null) {
  const locants = raw.split(',').map(Number);
  return locants.every(x => Number.isInteger(x) && x >= 1) && (!expected || locants.length === expected)
    ? locants
    : null;
}
const REPLACEMENT_MULTIPLIERS = Object.fromEntries(
  Object.entries(IUPAC_MULTIPLIERS).map(([count, prefix]) => [prefix, +count])
);
const REPLACEMENT_MULTIPLIER_NAMES = Object.keys(REPLACEMENT_MULTIPLIERS)
  .sort((a, b) => b.length - a.length)
  .join('|');
const REPLACEMENT_ELEMENTS = Object.freeze({
  ...Object.fromEntries(HANTZSCH_ELEMENTS.map(element => [HANTZSCH_PREFIXES[element], element])),
  thia: 'S',
  phospha: 'P'
});
const REPLACEMENT_PREFIX_NAMES = Object.keys(REPLACEMENT_ELEMENTS).join('|');
const REPLACEMENT_PREFIX = new RegExp(`^(${REPLACEMENT_MULTIPLIER_NAMES})?(${REPLACEMENT_PREFIX_NAMES})$`);
const REPLACEMENT_LOCANTS = new RegExp(`^\\d+${LAMBDA_PATTERN}?(?:,\\d+${LAMBDA_PATTERN}?)*$`);
/* Replacement ("a") prefixes with locants (P-15.4, P-31.1.4.2.3): Map locant → element, or null. */
function parseReplacementDescriptors(raw, n, cyclic) {
  const parts = raw.split('-');
  if (!raw || parts.length % 2 || parts.some(part => !part)) return null;
  const replacements = new Map();
  for (let part = 0; part < parts.length; part += 2) {
    if (!REPLACEMENT_LOCANTS.test(parts[part])) return null;
    const match = REPLACEMENT_PREFIX.exec(parts[part + 1]);
    if (!match) return null;
    const items = parts[part].split(','),
      locants = parseLocantList(
        items.map(item => parseInt(item, 10)).join(','),
        REPLACEMENT_MULTIPLIERS[match[1]] || 1
      ),
      element = REPLACEMENT_ELEMENTS[match[2]];
    if (
      !locants ||
      // P-51.4.1.4: a chain ends in carbon, or in phosphorus, silicon or boron.
      locants.some(
        loc =>
          loc > n ||
          (!cyclic && (loc <= 1 || loc >= n) && !['P', 'Si', 'B'].includes(element)) ||
          replacements.has(loc)
      )
    )
      return null;
    items.forEach(item =>
      replacements.set(parseInt(item, 10), markedElement(element, item.replace(/^\d+/, '')))
    );
  }
  return replacements.size ? replacements : null;
}

/* Skeletal replacement ("a") names of monocycles (P-15.4, P-31.1.4.2.3), accepted only when they are
   the name the generator gives. Those of chains are read as substitutive names
   (replacement-chains.js). */
function readReplacementName(name) {
  const { s, finish } = name;
  for (const [root, n] of IUPAC_ROOTS) {
    const cyclicMarker = 'ciclo' + root,
      cyclicAt = s.lastIndexOf(cyclicMarker);
    if (cyclicAt >= 0) {
      const replacementText = s.slice(0, cyclicAt),
        singleUnlocated = new RegExp('^(' + REPLACEMENT_PREFIX_NAMES + ')$').exec(replacementText),
        // P-52.1.5.1: every atom replaced by the same element (dodecassilaciclododecano).
        allReplaced = Object.keys(REPLACEMENT_ELEMENTS).find(
          prefix => replacementText === IUPAC_MULTIPLIERS[n] + prefix
        ),
        replacements =
          parseReplacementDescriptors(replacementText, n, true) ||
          (singleUnlocated ? new Map([[1, REPLACEMENT_ELEMENTS[singleUnlocated[1]]]]) : null) ||
          (allReplaced
            ? new Map(Array.from({ length: n }, (_, k) => [k + 1, REPLACEMENT_ELEMENTS[allReplaced]]))
            : null),
        parent = readHydrideEnding(s.slice(cyclicAt + cyclicMarker.length), {
          length: n,
          cyclic: true,
          aromatic: false
        });
      if (replacements && parent && !parent.kind) {
        const graph = { atoms: [], bonds: [] };
        for (let loc = 1; loc <= n; loc++) addNameAtom(graph, replacements.get(loc) || 'C');
        for (let loc = 1; loc <= n; loc++) addNameBond(graph, loc - 1, loc % n, 1);
        for (const loc of parent.doubles || []) setNamedBondOrder(graph, loc - 1, loc % n, 2);
        for (const loc of parent.triples || []) setNamedBondOrder(graph, loc - 1, loc % n, 3);
        try {
          const named = finish(graph, n, true, parent),
            adjacency = graph.atoms.map(() => []);
          for (const bond of graph.bonds) {
            adjacency[bond.a].push({ i: bond.b, o: bond.o });
            adjacency[bond.b].push({ i: bond.a, o: bond.o });
          }
          const legacySingleLocant =
            replacements.size === 1 &&
            replacements.has(1) &&
            new RegExp('^1-(?:' + REPLACEMENT_PREFIX_NAMES + ')$').test(replacementText);
          if (
            named &&
            (nameSimpleCyclicReplacement(
              graph,
              graph.atoms.map((atom, i) => ({ ...atom, el: replacements.get(i + 1) ?? atom.el })),
              adjacency,
              graph.atoms.map((_, i) => i)
            ) === s ||
              legacySingleLocant)
          )
            return bareHydride(named, {
              hetero: { elements: graph.atoms.map(atom => atom.el) },
              length: n,
              cyclic: true,
              doubles: parent.doubles || [],
              triples: parent.triples || [],
              stereo: name.stereo
            });
        } catch (error) {
          rethrowUnlessRefusal(error);
          continue;
        }
      }
    }
  }
  return undefined;
}
/* von Baeyer polycycles with replacement and substituent prefixes (P-23.2, P-31.1.4.2.4). */
/* P-68.3.2.3.1: with an imine suffix the atom of a mononuclear parent has its symbol for a locant, to
   tell it from N (N-etil-P,P,P-trifenil-λ⁵-fosfanimina); outside enclosing marks it is read as 1. */
const ELEMENT_LOCANTS = /(^|-)((?:N′*,)*)(P|As|Sb|Bi|S|Se|Te)((?:,\3)*)-/y;
function readElementLocants(name) {
  if (!/(?<!hidrox[iy]l)imina$|imine$/i.test(name)) return name;
  let depth = 0,
    out = '';
  for (let at = 0; at < name.length; at++) {
    ELEMENT_LOCANTS.lastIndex = at;
    const match = depth ? null : ELEMENT_LOCANTS.exec(name);
    if (match && (match[1] || at === 0)) {
      out +=
        match[1] +
        match[2] +
        [
          '1',
          ...match[4]
            .split(',')
            .slice(1)
            .map(() => '1')
        ].join(',');
      at += match[0].length - 2;
      continue;
    }
    if ('([{'.includes(name[at])) depth++;
    else if (')]}'.includes(name[at])) depth--;
    out += name[at];
  }
  return out;
}
/* Saturated heteromonocycles: retained and Hantzsch–Widman names (P-22.2.1, P-22.2.2). */
/* Substitutive names: prefixes + parent hydride + unsaturation + suffix (substitutive-grammar.js,
   P-31.1.4). A name whose parent or numbering is not the preferred one is still read, with a
   warning, when no preferred reading exists. */
function readSubstitutiveName(name) {
  const { s, stereo, describe, nitrogenPrefixes } = name;
  // Substitutive names: prefixes + parent hydride + unsaturation + suffix (substitutive-grammar.js).
  let nonPreferredCandidate = null;
  for (const { prefixText, hydride, parent, retained } of readSubstitutiveParents(s)) {
    const { length: n, cyclic, aromatic } = hydride,
      assembly = hydride.assembly ?? null,
      phane = hydride.phane ?? null;
    let prefixes = parsePrefixNames(
      prefixText,
      parseIUPACName,
      true,
      Boolean(assembly || phane || hydride.closing)
    );
    if (!prefixes) continue;
    // P-26.4.3: the locants of a phane, those of its nodes and of the atoms of its amplificants.
    if (phane) {
      if (prefixes.some(entry => entry.unlocated)) continue;
      prefixes = prefixes.map(entry => ({ ...entry, loc: phaneReadLocant(entry.loc) }));
      const graph = buildSubstitutiveStructure(describe(hydride, parent, prefixes), parseIUPACName);
      if (graph) return graph;
      continue;
    }
    // P-28.3.1: the composite locants of an assembly of three or more components.
    if (assembly && assembly.count > 2) {
      prefixes = Object.defineProperty(
        prefixes.map(entry =>
          entry.unlocated ? entry : { ...entry, loc: assemblyReadLocant(assembly.count, entry.loc) }
        ),
        'hasUnlocated',
        { value: prefixes.hasUnlocated }
      );
      if (prefixes.some(entry => Number.isNaN(entry.loc))) continue;
    }
    // P-14.3.4.5: octafluoropropanimidamida, dimetilformamida.
    if (prefixes.length && !nitrogenPrefixes.length && prefixes.every(entry => entry.unlocated)) {
      const placed = impliedOnNitrogen(describe(hydride, parent, prefixes), samePrefix);
      if (placed) {
        const description = describe(hydride, parent, placed.prefixes);
        description.suffix.nitrogenPrefixes = placed.nitrogenPrefixes;
        return buildSubstitutiveStructure(description, parseIUPACName);
      }
    }
    // A retained chain parent admits the substitution its entry allows (suffixes.js); on acetic
    // acid and the like, a prefix without locant is on the one free carbon (chloroacetic acid).
    if (retained) {
      // P-14.3.4.3: metilureia, tetrametilureia.
      const ureaLocants =
        prefixes.length && !nitrogenPrefixes.length && prefixes.every(entry => entry.unlocated)
          ? ureaPrefixLocants(parent.kind, prefixes, samePrefix)
          : null;
      if (ureaLocants) {
        const description = describe(hydride, parent, []);
        description.suffix.nitrogenPrefixes = prefixes.map(({ prefix }, k) => ({
          loc: ureaLocants[k],
          prefix
        }));
        return buildSubstitutiveStructure(description, parseIUPACName);
      }
      if (prefixes.length && retained.substitution !== 'all') continue;
      if (retained.substitution === 'none' && nitrogenPrefixes.length) continue;
      // A retained entry may tell where an unlocated prefix goes (unlocatedAt), or that none is
      // read (null).
      const unlocatedAt = 'unlocatedAt' in retained ? retained.unlocatedAt : n;
      if (unlocatedAt === null && prefixes.some(entry => entry.unlocated)) continue;
      const located = prefixes.map(entry => (entry.unlocated ? { ...entry, loc: unlocatedAt } : entry));
      prefixes = Object.defineProperty(located, 'hasUnlocated', { value: false });
    }
    // P-14.3.4: prefix locants are omitted only on a mononuclear parent, for a lone prefix on a
    // parent whose positions are all equivalent, or where the substitution of the parent implies
    // them (P-14.3.4.5, P-14.3.4.6: hexacloroetano, clorotrioxetano; locant-omission.js); on a
    // ring assembly they are always cited.
    if (prefixes.hasUnlocated && prefixes.length && assembly) continue;
    // P-14.3.4.4: on hydrazine and diazene the prefixes without locants are those that make one
    // isomer only (fenilhidrazina, di(propan-2-ilideno)hidrazina).
    const chain = hydride.heteroChain && heteroChainNamed(hydride.heteroChain),
      endPair = chain && chainEndPair(chain);
    const filled =
      prefixes.hasUnlocated &&
      chain &&
      parent.kind &&
      parent.locants.length === 1 &&
      prefixes.length > 1 &&
      prefixes.every(entry => entry.unlocated) &&
      impliedPrefixLocants(describe(hydride, parent, prefixes), samePrefix, parseIUPACName);
    // P-14.3.4.5: pentametil-hidrazínio.
    if (filled)
      prefixes = Object.defineProperty(
        prefixes.map((entry, k) => ({ ...entry, loc: filled[k] })),
        'hasUnlocated',
        { value: false }
      );
    if (prefixes.hasUnlocated && prefixes.length && endPair) {
      // A suffix takes one place of its atom (fenildiazenocarbonitrila).
      const room = endPair.map(
          k => chain.room[k] - (parent.kind ? parent.locants.filter(loc => loc === k + 1).length : 0)
        ),
        trees = prefixes.map(entry => entry.prefix),
        placements = twoAtomPlacements(room, trees);
      if (!prefixes.every(entry => entry.unlocated) || !placements.length) continue;
      if (!twoAtomLocantsImplied(room, trees, true)) continue;
      prefixes = Object.defineProperty(
        prefixes.map((entry, k) => ({ ...entry, loc: endPair[placements[0][k] - 1] + 1 })),
        'hasUnlocated',
        { value: false }
      );
    }
    // P-62.3.1.4, P-68.4.3.7: diciclo-hexilmetanodiimina.
    if (prefixes.length && !nitrogenPrefixes.length) {
      const description = describe(hydride, parent, []);
      if (iminesFillParent(description.parent, description.suffix)) {
        if (prefixes.length > parent.locants.length || prefixes.some(entry => !entry.unlocated)) continue;
        description.suffix.nitrogenPrefixes = prefixes.map(({ prefix }, k) => ({
          loc: nitrogenLocant(null, k),
          prefix
        }));
        return buildSubstitutiveStructure(description, parseIUPACName);
      }
    }
    if (
      prefixes.hasUnlocated &&
      prefixes.length &&
      !(
        n === 1 ||
        (prefixes.length === 1 &&
          hydride.positionsEquivalent !== false &&
          parentIsVertexTransitive(n, cyclic, parent.doubles, parent.triples, parent.locants))
      )
    ) {
      const implied =
        prefixes.every(entry => entry.unlocated) &&
        impliedPrefixLocants(describe(hydride, parent, prefixes), samePrefix, parseIUPACName);
      if (!implied) continue;
      prefixes = Object.defineProperty(
        prefixes.map((entry, k) => ({ ...entry, loc: implied[k] })),
        'hasUnlocated',
        { value: false }
      );
    }
    // The locants of a fused parent are those of its template (P-25.3.3); those of a ring
    // assembly, the positions of its components (P-28).
    const fusedLocants = hydride.fused ? fusedTemplateNamed(hydride.fused.name).locants : null,
      locantsRead = [...parent.locants, ...prefixes.map(p => p.loc)];
    if (
      assembly
        ? !assemblyHasLocants(assembly, [
            ...locantsRead,
            ...assembly.junctions.flat(),
            ...assembly.indicated,
            ...(assembly.hydro ?? []),
            ...(assembly.added ?? [])
          ])
        : fusedLocants
          ? locantsRead.some(loc => !fusedLocants.includes(loc))
          : !validNamedParent(parent, n, cyclic, hydride.system?.bonds) ||
            prefixes.some(p => Math.floor(p.loc) > n || !Number.isInteger(p.loc))
    )
      continue;
    if (
      !hydride.mononuclear &&
      !hydride.heteroChain &&
      !ketoneLocantsBondedToSkeleton(parent, prefixes, n, cyclic)
    )
      continue;
    // The numbering of a heteromonocycle is fixed by its heteroatoms first (P-14.4), that of a fused
    // or von Baeyer system by its rules; the check of the other criteria on them is not provided,
    // so their names are read as given.
    const longestParent =
        Boolean(hydride.mononuclear || hydride.heteroChain || hydride.system) ||
        hasLongestNamedParent(parent, prefixes, n, cyclic),
      preferredNumbering =
        Boolean(
          hydride.hetero ||
          hydride.fused ||
          hydride.system ||
          hydride.mononuclear ||
          hydride.heteroChain ||
          assembly
        ) || hasPreferredNumbering(parent, prefixes, n, cyclic, aromatic, stereo);
    const graph = buildSubstitutiveStructure(describe(hydride, parent, prefixes), parseIUPACName);
    if (!graph) continue;
    if (!longestParent || !preferredNumbering) {
      if (!nonPreferredCandidate) {
        const reasons = [];
        if (!longestParent) reasons.push('a cadeia principal indicada não é a mais longa');
        if (!preferredNumbering) reasons.push('a numeração não usa os menores locantes');
        graph.parseWarning =
          'Aviso de nomenclatura: ' + reasons.join(' e ') + '. A estrutura foi interpretada e desenhada.';
        nonPreferredCandidate = graph;
      }
      continue;
    }
    return graph;
  }
  return nonPreferredCandidate;
}
/* The nomenclature operations a name may use, tried in order. A reader takes the reading of the name
   and the function that reads a complete name, and returns undefined when the name does not have its form, null when it has the form but describes no valid structure (the
   reading ends there), or the structure. */
// The organyl groups of an ester name (esterOrganyls) are attached only by the readers that build
// through `finish` or `describe`, and by readMultiplicativeEster; the others refuse such a name.
const withoutEsterOrganyls = read => (reading, parseName) =>
  reading.esterOrganyls.length || reading.oxide ? undefined : read(reading, parseName);
const readMultiplicativeReading = withoutEsterOrganyls(readMultiplicativeName);
/* P-51.3.1, P-65.6.3.3.2: the ester of an acid named by multiplicative nomenclature
   (3,3′-oxidibenzoato de dimetila), one organyl group on each acid group; different ones are cited
   without locants, so they must give one structure in any order. */
function readMultiplicativeEster(reading) {
  const { esterOrganyls, acidAtom } = reading;
  if (!esterOrganyls.length || reading.oxide) return undefined;
  const acid =
    readMultipliedCarbamicAcid(reading, parseIUPACName) ??
    readMultiplicativeName({ ...reading, esterOrganyls: [] }, parseIUPACName);
  if (!acid) return undefined;
  const hydroxyls = acidHydroxyls(acid);
  if (acidAtom === 'mixed' || hydroxyls.length !== esterOrganyls.length) return null;
  if (esterOrganyls.some(({ loc }) => loc !== null && loc !== undefined)) return null;
  const kinds = [...new Set(esterOrganyls.map(({ prefix }) => prefix.text))],
    esterWith = places => {
      const graph = { atoms: acid.atoms.map(atom => ({ ...atom })), bonds: [...acid.bonds] };
      beginOrganyls(graph);
      places.forEach((own, k) => {
        const { prefix } = esterOrganyls.find(item => item.prefix.text === kinds[k]);
        for (const at of own) addPrefix(graph, hydroxyls[at], prefix, parseIUPACName);
      });
      const { organyls } = recordedPrefixes(graph);
      return composedOf(validateNamedGraph(graph), [
        { text: reading.s, copies: [copyAt(acid, 0)], organyls }
      ]);
    },
    [first, ...others] = placesOf(
      kinds.map(kind => esterOrganyls.filter(({ prefix }) => prefix.text === kind).length),
      hydroxyls.length
    ).map(esterWith);
  return others.every(other => namedGraphsEquivalent(first, other)) ? first : null;
}
const NAME_READERS = Object.freeze([
  readMononuclearHydrideName,
  readHydroxylamineName,
  withoutEsterOrganyls(readAnhydrideName),
  withoutEsterOrganyls(readAcylHalideName),
  withoutEsterOrganyls(readMultipliedCarbamicAcid),
  readCarbonicAcid,
  readPolycarbonicAcid,
  readMultiplicativeReading,
  readMultiplicativeEster,
  readReplacementName,
  withoutEsterOrganyls(readAcyliumName),
  readSubstitutiveName
]);
/* P-65.6.3.2.1: an English ester name, "<organyl groups> <anion>" (ethyl acetate, ethyl methyl
   propanedioate), in the Portuguese form readEsterWords reads ("acetato de etila"); undefined for
   other names. Without it the words would be read run together, as a substituted anion
   (ethylacetate). */
function englishEsterWords(source) {
  const words = source.trim().split(/\s+/),
    // P-67.1.3.2: a partial ester, "methyl dihydrogen phosphate".
    hydrogens = Math.max(0, ['', 'hydrogen', 'dihydrogen'].indexOf(words.at(-2)?.toLowerCase()));
  if (hydrogens > 0) words.splice(-2, 1);
  if (words.length < 2 || !/ate\)?$/i.test(words.at(-1))) return undefined;
  const organyls = words.slice(0, -1);
  const isOxime = word => /ylidene[)\]}]*amino[)\]}]*$/i.test(word) && /carbamate$/i.test(words.at(-1));
  if (!organyls.every(word => /yl[)\]}]*$/i.test(word) || isOxime(word))) return undefined;
  const anion = normalizeEnglishIUPACName(words.at(-1));
  if (!/ato\)?$/.test(anion ?? '')) return undefined;
  return (
    hydrogenPrefix(hydrogens) +
    anion +
    ' de ' +
    organyls
      .map(word => {
        const [, letters = '', group] = /^((?:Se|Te|O|S)(?:,(?:Se|Te|O|S))*-)?(.*)$/i.exec(word);
        const own = normalizeEnglishIUPACName(group);
        return letters + (isOxime(word) ? own : organylWord(own));
      })
      .join(' e ')
  );
}
/* An organyl word: its own name first (2-cloroetila), then the locants of the acid groups before
   it (3-metila, 1,1-dietila). */
/* P-65.6.3.3.3.1: "<multiplied anion> de <polyvalent organyl group>" (diacetato de
   etano-1,2-di-ila): the polyvalent group with one acid on each free valence, through the oxygen
   of its acid group. Undefined when the name does not have this form. */
function readPolyolEster(source) {
  const match = /^(\S.*[ai]to[)\]}]*)\s+de\s+(\S+)$/i.exec(source.trim());
  if (!match || isHalideWord(match[1])) return undefined;
  const word = normalizeEnclosingMarks(internalSpelling(norm(protectStereodescriptors(match[2])))),
    // P-93.4.2.4: diacetato de (2R)-propano-1,2-di-ila.
    { stereo, rest: organyl } = readStereodescriptorList(word) ?? { stereo: [], rest: word },
    central = readPolyvalentGroup(organylGroupName(organyl), parseIUPACName);
  if (!central) return undefined;
  if (stereo.some(({ loc }) => loc === null)) return null;
  central.stereo = stereo;
  const cited = match[1]
      .trim()
      .split(/,\s+|\s+e\s+/)
      .map(word => normalizeEnclosingMarks(internalSpelling(norm(protectStereodescriptors(word))))),
    placed = placedAnions(cited, central);
  if (placed) return polyolEsterOf(central, organyl, placed);
  // P-65.6.3.3.3.2: without locants, the anions have the same places in either order.
  const counted = countedAnions(cited, central.valences.length);
  if (!counted) return null;
  const [first, ...others] = placesOf(
    counted.map(({ count }) => count),
    central.valences.length
  ).map(places =>
    polyolEsterOf(
      central,
      organyl,
      counted.map(({ word }, k) => ({ word, places: places[k] }))
    )
  );
  return first && others.every(other => other && namedGraphsEquivalent(first, other)) ? first : null;
}
/* The anions of a polyol ester cited with the locants of the organyl group: [{word, places}], the
   positions of each among its free valences; or null when they are not cited so. */
function placedAnions(cited, { locants }) {
  if (!locants) return null;
  const free = new Set(locants.keys()),
    placed = [];
  for (const text of cited) {
    const [, list, anion] = /^(\d+(?:,\d+)*)-(.*)$/.exec(text) ?? [];
    if (!list) return null;
    const places = list.split(',').map(loc => {
        const at = [...free].find(k => locants[k] === +loc);
        free.delete(at);
        return at;
      }),
      word = withoutMultiplier(anion, places.length);
    if (places.includes(undefined) || !word) return null;
    placed.push({ word, places });
  }
  return free.size ? null : placed;
}
/* The same without locants: [{word, count}], the multipliers adding up to `size`; or null. */
function countedAnions(cited, size) {
  const read = ([text, ...others], left) => {
    if (text === undefined) return left === 0 ? [] : null;
    for (let count = left - others.length; count > 0; count--) {
      const word = withoutMultiplier(text, count),
        rest = word && read(others, left - count);
      if (rest) return [{ word, count }, ...rest];
    }
    return null;
  };
  return read(cited, size);
}
function withoutMultiplier(text, count) {
  for (const multiplier of count > 1 ? [IUPAC_COMPLEX_MULTIPLIERS[count], IUPAC_MULTIPLIERS[count]] : ['']) {
    if (multiplier === undefined || !text.startsWith(multiplier)) continue;
    const rest = text.slice(multiplier.length),
      anion = /^\((.*)\)$/.exec(rest)?.[1] ?? rest;
    if (/[ai]to\)?$/.test(anion)) return anion;
  }
  return null;
}
/* The ester of the organyl group `central` with each anion on its free valences. */
function polyolEsterOf(central, organyl, anions) {
  const graph = { atoms: central.graph.atoms.map(atom => ({ ...atom })), bonds: [...central.graph.bonds] },
    pieces = [];
  for (const { word, places } of anions) {
    const copies = [];
    for (const at of places) {
      const [, multiplier, hydrogen, anion] = /^(di|tri)?-?(hidrogeno)?(.*)$/.exec(word),
        acid = hydrogen ? (/^\((.*)\)$/.exec(anion)?.[1] ?? anion) : word,
        unit = parseIUPACName('ácido ' + oxoacidOfAnion(acid)),
        hydroxyls = unit ? acidHydroxyls(unit) : [];
      if (!hydroxyls.length || (hydrogen && hydroxyls.length !== 1 + ({ di: 2, tri: 3 }[multiplier] ?? 1)))
        return null;
      // Bis(fosfato): without "hidrogeno", the other places of the acid keep their charges.
      if (!hydrogen) for (const oxygen of hydroxyls.slice(1)) unit.atoms[oxygen].q = -1;
      const offset = graph.atoms.length;
      copies.push(copyAt(unit, offset));
      // The descriptors of an anion refer to its own atoms.
      const moved = ref => (Number.isInteger(ref) ? ref + offset : ref);
      graph.atoms.push(
        ...unit.atoms.map(atom =>
          atom.stereo ? { ...atom, stereo: { ...atom.stereo, refs: atom.stereo.refs.map(moved) } } : atom
        )
      );
      graph.bonds.push(
        ...unit.bonds.map(bond => ({
          ...bond,
          a: moved(bond.a),
          b: moved(bond.b),
          ...(bond.dir ? { dirFrom: moved(bond.dirFrom) } : {})
        }))
      );
      joinAtoms(graph, central.valences[at], offset + hydroxyls[0], 1);
    }
    pieces.push({ text: word, copies });
  }
  const ester = validateNamedGraph({
      atoms: graph.atoms.map((atom, id) => ({ ...atom, id })),
      bonds: graph.bonds
    }),
    located = central.stereo.map(({ loc, kind }) => {
      const [center, next] = [loc, loc + 1].map(central.atomAt);
      return 'EZez'.includes(kind) ? { kind, bond: [center, next] } : { kind, center };
    });
  if (located.some(({ center, bond }) => (bond ?? [center]).includes(-1))) return null;
  return composedOf(located.length ? applyIUPACStereo(ester, [], 0, false, located) : ester, [
    ...pieces,
    ...central.stereo.map(({ loc, kind }, k) => descriptorPiece(citeLocant(loc), kind, located[k])),
    { text: organyl, copies: [copyAt(central.graph, 0)] }
  ]);
}
/* P-65.6.3.3.4.1: "<multiplied anion of a dibasic acid> de <organyl groups> e <polyvalent organyl group>"
   (dibutanodioato de dimetila e etano-1,2-di-ila): on each free valence of the last group one acid, whose other
   acid group has a monovalent one. Undefined when the name does not have this form; null when it stands for
   more than one structure. */
const MAX_BRIDGED_ACIDS = 3;
function readBridgedEster(source) {
  const match = /^(\S.*[ai]to[)\]}]*)\s+de\s+(\S.*)\s+e\s+(\S+)$/i.exec(source.trim());
  if (!match) return undefined;
  const spelled = word => internalSpelling(norm(protectStereodescriptors(word))),
    organyl = normalizeEnclosingMarks(spelled(match[3])),
    central = readPolyvalentGroup(organylGroupName(organyl), parseIUPACName);
  if (!central) return undefined;
  const count = central.valences.length,
    anion = withoutMultiplier(normalizeEnclosingMarks(spelled(match[1])), count),
    acid = anion && parseIUPACName('ácido ' + oxoacidOfAnion(anion)),
    hydroxyls = acid ? acidHydroxyls(acid) : [],
    groups = match[2]
      .split(/,\s+|\s+e\s+/)
      .map(word => ({ word: spelled(word), read: readOrganylWord(spelled(word), parseIUPACName) }));
  if (hydroxyls.length !== 2 || groups.some(({ read }) => !read)) return null;
  const organyls = groups.flatMap(({ read }, word) => read.map(({ prefix, loc }) => ({ prefix, loc, word })));
  if (count > MAX_BRIDGED_ACIDS || organyls.length !== count || organyls.some(({ loc }) => loc !== null))
    return null;
  const build = (order, turned) => {
    const graph = { atoms: central.graph.atoms.map(atom => ({ ...atom })), bonds: [...central.graph.bonds] },
      copies = [],
      own = groups.map(() => []);
    order.forEach((at, k) => {
      const offset = appendGraph(graph, acid),
        [inner, outer] = turned[k] ? [...hydroxyls].reverse() : hydroxyls;
      copies.push(copyAt(acid, offset));
      joinAtoms(graph, central.valences[k], offset + inner, 1);
      const from = graph.atoms.length;
      addPrefix(graph, offset + outer, organyls[at].prefix, parseIUPACName);
      for (let atom = from; atom < graph.atoms.length; atom++) own[organyls[at].word].push(atom);
    });
    return composedOf(
      validateNamedGraph({
        atoms: graph.atoms.map((atom, id) => ({ ...atom, id })),
        bonds: graph.bonds
      }),
      [
        { text: anion, copies },
        ...groups.map(({ word }, k) => ({ text: word, atoms: own[k] })),
        { text: organyl, copies: [copyAt(central.graph, 0)] }
      ]
    );
  };
  const [first, ...others] = placesOf(
    groups.map(({ read }) => read.length),
    count
  ).flatMap(places => {
    // The organyl group on the acid of each free valence, in either sense of the acids.
    const order = [];
    places.flat().forEach((at, k) => (order[at] = k));
    return Array.from({ length: 2 ** count }, (_, sense) =>
      build(
        order,
        order.map((_, k) => Boolean(sense & (1 << k)))
      )
    );
  });
  return others.every(other => namedGraphsEquivalent(first, other)) ? first : null;
}
// The stereodescriptors that open a name: (2R,3S)-, (E)-.
const LOCATED_DESCRIPTOR = `(?:${LOCANT_PATTERN}[′']*[RSEZrsez]|[RSEZrsez])`,
  LEADING_STEREODESCRIPTORS = new RegExp(
    `^\\(\\s*(${LOCATED_DESCRIPTOR}(?:\\s*,\\s*${LOCATED_DESCRIPTOR})*)\\s*\\)\\s*-`
  );
export function parseIUPACName(name) {
  let refusal = null;
  try {
    const graph = parseWholeName(name);
    if (graph) return graph;
  } catch (error) {
    rethrowUnlessRefusal(error);
    refusal = error;
  }
  // P-93.2: a descriptor without a locant, of an atom outside the parent hydride.
  if (typeof name === 'string') {
    const graph =
      readHeteroatomCenter(internalOrder(name.trim()), parseIUPACName) ??
      // P-74.1.1: 1,2,2-trimetil-hidrazin-2-io-1-eto.
      readHeteroatomIon(name, parseIUPACName);
    if (graph) return graph;
  }
  if (refusal) throw refusal;
  return null;
}
function parseWholeName(name) {
  if (typeof name !== 'string') throw new NomenclatureError('O nome IUPAC deve ser texto.');
  if (name.length > MAX_SEARCH_CHARS)
    throw new NomenclatureError('A entrada excede o limite de ' + MAX_SEARCH_CHARS + ' caracteres.');
  // Double and triple primes may be written as one character (2″, 2‴); names have them as repeated
  // primes (P-16.9.6), and so do all the readers from here on.
  name = withoutNestedSuperscripts(name.replaceAll('″', '′′').replaceAll('‴', '′′′'));
  // P-14.1.3: the λ of a nonstandard bonding number may be written in full (lambda5, lambda^5).
  name = name.replace(/lambda\^?(?=\d)/gi, 'λ');
  // Ácido S-etanotioico, óxido de acetonitrila, 1-óxido de piridina: the readers take the class word in its
  // internal place.
  name = internalOrder(name.trim().replace(/\s+/g, ' ').normalize('NFC'));
  // Two hyphens in a row are what is left of a locant (3,3-dimetil--metoxibutanal).
  if (/[-‐‑]{2}/.test(name)) return null;
  // P-14.8, IR-5.5: sulfato de cobre(2+)—água (1/5), sulfato de cobre(2+) penta-hidratado.
  const adduct = readAdduct(name, parseIUPACName);
  if (adduct !== undefined) return adduct;
  // P-21.1.1.2: amônia, água, sulfeto de hidrogênio.
  const hydride = readCommonHydrideName(name);
  if (hydride) return hydride;
  // Tolueno, anisol, acetileno.
  const retainedWhole = readRetainedName(name, parseIUPACName);
  if (retainedWhole !== undefined) return retainedWhole;
  // P-91/P-93: CIP descriptors are case-sensitive (R/S differ from pseudoasymmetric r/s),
  // so they are read from the original text before the name body is case-folded.
  // A name rebuilt from parts of another (an acyl group's acid) may carry protected descriptors.
  // P-72.2.2.3, P-77.1: a salt, "<ânion> de <cátion>" or "<cation> <anion>", each ion read as a
  // name of its own.
  const ion = readInorganicIon(name);
  if (ion) return ion;
  // Tiossulfato, persulfato.
  const usual = readUsualAnion(name, parseIUPACName);
  if (usual !== undefined) return usual;
  const salt = readSaltName(name, parseIUPACName);
  if (salt !== undefined) return salt;
  // P-82: (2-²H₁)etan-1-ol.
  if (hasIsotopeDescriptor(name)) return readIsotopicName(name, parseIUPACName);
  let source = restoreStereodescriptors(name.trim());
  // P-67.2.1: ácido difosfórico, trifosfato.
  const suffixedHydroxylamine = readSuffixedHydroxylamine(source);
  if (suffixedHydroxylamine) return suffixedHydroxylamine;
  const polynuclear = readPolynuclearOxoacid(source, parseIUPACName);
  if (polynuclear !== undefined) return polynuclear;
  // P-74.2.2.2.1.2, P-68.3.1.3.3: acetonitrila óxido, difenildiazeno óxido.
  const oxideOfNeutral = readFunctionalOxide(source, parseIUPACName);
  if (oxideOfNeutral !== undefined) return oxideOfNeutral;
  // P-72.2.2.2.1.1: etanotioato, etanoperoxoato.
  const thioate = readThioateAnion(source, parseIUPACName);
  if (thioate !== undefined) return thioate;
  // P-73.1.2.1: guanidínio, etanimidamídio.
  const amidinium = readAmidiniumName(source, parseIUPACName);
  if (amidinium !== undefined) return amidinium;
  // P-73.1.2.2: N,N′-dimetil-O-feniluronio.
  const uronium = readUronium(source, parseIUPACName);
  if (uronium !== undefined) return uronium;
  // P-69: metil-lítio, brometo de metilmagnésio, ferroceno.
  const organometallic = readOrganometallicName(source, parseIUPACName);
  if (organometallic !== undefined) return organometallic;
  // P-72.3: hexafluoro-λ⁵-fosfanueto.
  const lambdaIon = readLambdaIon(source, parseIUPACName);
  if (lambdaIon !== undefined) return lambdaIon;
  // P-73.5.1.1: (1,4-fenileno)bis(fosfânio).
  const cations = readMultipliedIon(source, parseIUPACName);
  if (cations !== undefined) return cations;
  // P-68.4.2: metildissulfanol.
  const chalcogenChain = readChalcogenChain(source, parseIUPACName);
  if (chalcogenChain !== undefined) return chalcogenChain;
  // P-71: metila, metanaminila, metoxila.
  const readRadical = text =>
    readRadicalName(
      text,
      parseIUPACName,
      (graph, own) =>
        suffixNitrogen(graph, null) ??
        letteredNitrogen(graph, own, { primes: 0, at: null }, 1, parseIUPACName)
    );
  // P-73.2: metoxílio, etanaminílio.
  const radical = readRadical(source) ?? readYliumName(source, readRadical);
  if (radical !== undefined) return radical;
  // P-65.2.2: tiocianato de benzila.
  const cyanate =
    readCyanicAcid(source) ??
    readCyanicDerivative(source) ??
    readCyanate(source, parseIUPACName) ??
    readCyanamide(source, parseIUPACName);
  if (cyanate) return cyanate;
  // P-67.1: the acids of the elements other than carbon, their esters, halides and amides.
  const oxoacid = readOxoacidName(source, parseIUPACName);
  if (oxoacid) return oxoacid;
  // P-65.1.5.1: "S-ácido", "O-ácido" ("ethanethioic S-acid"): the atom that bears the hydrogen. An
  // acid without the letter is read as the S-acid (Se-, Te-).
  const acidLetter =
      /^((?:Se|Te|O|S)(?:,(?:Se|Te|O|S))*)-(?=[áa]cido\s)|\s(?:((?:Se|Te|O|S)(?:,(?:Se|Te|O|S))*)-)(?=acid$)/i.exec(
        source
      ),
    // One letter for alike acids (S,S-ácido); the letters of different atoms are those of the
    // carbonic acids (O,S-ácido carbonoditioico; carbonic-acids.js).
    acidLetters = (acidLetter?.[1] ?? acidLetter?.[2])
      ?.split(',')
      .map(letter => letter[0].toUpperCase() + letter.slice(1).toLowerCase()),
    acidWord = acidLetters ? (new Set(acidLetters).size > 1 ? 'mixed' : acidLetters[0]) : 'any';
  if (acidLetter) source = source.replace(acidLetter[0], acidLetter[1] ? '' : ' ');
  const acidName = /^[áa]cido\s*/i.exec(source);
  if (acidName) {
    source = source.slice(acidName[0].length);
    // The word belongs to the name of an acid ("-ico", "-oso"), which may be an oxide too.
    if (!/(?:ico|oso)[)\]}]*(?:\s+\S+[óo]xido)?$/i.test(source)) return null;
  }
  const stereo = [];
  const descriptor = LEADING_STEREODESCRIPTORS.exec(source);
  if (descriptor) {
    for (const part of descriptor[1].split(',')) {
      // A fusion atom has a letter locant (4aR, P-25.3.1.3), an interior one a superscript too.
      const m = STEREODESCRIPTOR_PART.exec(part.trim());
      if (!m) return null;
      // E/Z have no lowercase meaning, so their case is normalized; r/s keep theirs.
      const kind = m[5] === 'e' || m[5] === 'z' ? m[5].toUpperCase() : m[5],
        primes = (m[2] ?? '').length + m[4].length;
      // A prime between the number and a superscript is not a locant (8′¹).
      if (m[2] && m[3] && !/^[a-i]/.test(m[3])) return null;
      // Primed locants belong to the units of a multiplicative name (P-15.3).
      stereo.push({ loc: m[1] ? readLocant(m[1] + m[3]) : null, kind, ...(primes ? { primes } : {}) });
    }
    source = source.slice(descriptor[0].length);
  }
  // P-62.5: an amine oxide, "<amine> N-óxido" ("<amine> N-oxide"): the amine with an O⁻ on the
  // suffix nitrogen of the locant; "<hydride> 1-óxido", that of a ring nitrogen.
  const oxideWord = /\s+(n[′']*[0-9⁰¹²³⁴⁵⁶⁷⁸⁹]*[′']*|\d+[a-i]?[′']*)-[óo]xid[oe]$/i.exec(source);
  const oxideLocant = oxideWord ? oxideWord[1].replace(/'/g, '′') : null,
    oxide = /^\d/.test(oxideLocant ?? '') ? readLocant(oxideLocant) : oxideLocant;
  if (oxideWord) source = source.slice(0, oxideWord.index);
  // The descriptors before a polyol ester are those of its first anion ((2E)-but-2-enoato e acetato de …).
  const polyolEster = readPolyolEster((descriptor?.[0] ?? '') + source);
  if (polyolEster !== undefined) return oxide ? null : polyolEster;
  const bridgedEster = readBridgedEster((descriptor?.[0] ?? '') + source);
  if (bridgedEster !== undefined) return oxide ? null : bridgedEster;
  // P-65.6.3.2.1: an ester, "<anion> de <organyl groups>", is read as its acid with the organyl
  // groups on the oxygen atoms of the acid groups.
  const ester = readEsterWords(englishEsterWords(source) ?? source, parseIUPACName);
  if (ester === null) return null;
  if (ester) source = ester.acid;
  // P-66.1.6.1.4, P-65.5.3.2: the class words before the adjective of a polycarbonic acid (diamida
  // 2-imidodicarbônica, dicloreto dicarbônico).
  const derivative = /^(.*\S)\s+(\S*carb\S*[ií]c)[ao]s?$/i.exec(source),
    classWords = derivative && readClassWords(norm(derivative[1]).trim());
  if (classWords) source = derivative[2] + 'o';
  const esterOrganyls = ester?.organyls ?? [],
    acidAtom = ester ? ester.acidAtom : acidWord;
  let raw = normalizeEnglishIUPACName(protectStereodescriptors(readElementLocants(source)));
  if (!raw) return null;
  raw = raw.replace(/^acido/i, '');
  let s = norm(raw);
  if (!s) return null;
  // The nitrogen atoms of an acyl halide are those of its acid, read on its own (cloreto de
  // (1Z)-N-hidroxietanimidoíla).
  const extracted = isAcylHalideName(s)
    ? { rest: s, nitrogen: [] }
    : extractNitrogenLocatedPrefixes(s, parseIUPACName);
  if (!extracted) return null;
  s = expandOxamic(expandRetainedYlium(extracted.rest));
  const nitrogenPrefixes = extracted.nitrogen.map(({ loc, name }) => ({
    loc,
    prefix: requirePrefixTree(name, parseIUPACName)
  }));
  const finish = (g, n, cyclic, parent) =>
    completeNamedStructure(
      g,
      {
        kind: parent?.kind ?? null,
        locants: parent?.locants || [],
        nitrogenPrefixes,
        esterOrganyls,
        oxide,
        acidAtom
      },
      stereo,
      n,
      cyclic,
      parseIUPACName
    );
  // The structure a substitutive name describes, as renderSubstitutiveName writes it: the parent
  // hydride read (substitutive-grammar.js) with its ending, and the prefixes.
  const describe = (hydride, parent, prefixes) => ({
    parent: {
      hetero: hydride.hetero ?? null,
      fused: hydride.fused ?? null,
      system: hydride.system ?? null,
      phane: hydride.phane ?? null,
      mononuclear: hydride.mononuclear ?? null,
      heteroChain: hydride.heteroChain ?? null,
      length: hydride.length,
      cyclic: hydride.cyclic,
      aromatic: hydride.aromatic,
      doubles: hydride.aromatic ? [] : parent.doubles || [],
      triples: hydride.aromatic ? [] : parent.triples || [],
      assembly: hydride.assembly ?? null
    },
    suffix: {
      kind: parent.kind ?? null,
      locants: parent.locants || [],
      skeletalIons: parent.skeletalIons ?? [],
      acidHydrogens: parent.acidHydrogens ?? 0,
      nitrogenPrefixes,
      esterOrganyls,
      oxide,
      acidAtom
    },
    prefixes,
    stereo
  });
  const reading = {
    s,
    stereo,
    finish,
    describe,
    nitrogenPrefixes,
    esterOrganyls,
    oxide,
    acidAtom,
    acidLetters,
    classWords
  };
  if (classWords) return readPolycarbonicAcid(reading, parseIUPACName) ?? null;
  // Primed descriptor locants are those of a multiplicative name's units, or primed locants of a
  // parent with two components (espiro[…], P-24.5.1).
  if (stereo.some(item => item.primes)) {
    const graph = readMultiplicativeReading(reading, parseIUPACName);
    if (graph) return completePrefixStereodescriptors(graph);
    if (stereo.some(item => item.loc === null)) return null;
    stereo.splice(
      0,
      stereo.length,
      ...stereo.map(({ primes, ...item }) =>
        primes ? { ...item, loc: readLocant(citeLocant(item.loc) + '′'.repeat(primes)) } : item
      )
    );
  }
  return readWithReaders(reading);
}
/* The structure of a name typed by the user: read by the rules, then as a name of general use
   (general-names.js) and, when that does not give one, the same as an English name (english-names.js). The first
   refusal stands when nothing is read. */
export function readIUPACName(name) {
  // What is no name at all is refused there.
  if (typeof name !== 'string' || name.length > MAX_SEARCH_CHARS) return parseIUPACName(name);
  // IR-5.4.2.2: the charge or the oxidation number of a metal is often typed apart from it: ferro (III).
  name = name.replace(/(\p{L})\s+\((\d\+|I{1,3}|IV)\)(?=\s|$)/giu, '$1($2)');
  // The components of an adduct may have names of general use, or English ones.
  const adduct = readAdduct(name, readIUPACName);
  if (adduct !== undefined) return adduct;
  let refusal = null;
  const attempt = (read, text) => {
    try {
      return read(text);
    } catch (error) {
      rethrowUnlessRefusal(error);
      refusal ??= error;
      return null;
    }
  };
  const readings = text => attempt(parseIUPACName, text) ?? attempt(readGeneral, text);
  const graph = readings(name);
  if (graph) return graph;
  const portuguese = portugueseFromEnglish(name),
    translated = portuguese && portuguese !== name ? readings(portuguese) : null;
  if (translated) return translated;
  if (refusal) throw refusal;
  return readWithoutCharge(name, readIUPACName);
}
/* n-Butyl is butyl; the capital N- is a locant. */
const readGeneral = name => {
  const text = name.trim().replace(/(^|\s)n-(?=[a-z])/g, '$1');
  return (
    (text !== name.trim() ? parseIUPACName(text) : null) ??
    readGeneralName(text, {
      readOrganyls: word => readOrganylWord(word, parseIUPACName),
      parseName: parseIUPACName
    })
  );
};
function readWithReaders(reading) {
  for (const read of NAME_READERS) {
    const graph = read(reading, parseIUPACName);
    if (graph !== undefined) return graph && completePrefixStereodescriptors(graph);
  }
  return null;
}
