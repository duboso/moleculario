import { CHALCOGEN_ACYLS } from './chalcogen-acyls.js';
import { readOxoacylName, singleInfixes } from './oxoacid-names.js';
import { baseElement } from './bonding-numbers.js';
import { chainEndPair, heteroChainNamed, heteroChainsEnding, impliesAttachment } from './hetero-chains.js';
import { norm } from '../constants.js';
import { NomenclatureError } from './errors.js';
import {
  afterClosing,
  bondLocantPositions,
  internalSpelling,
  IUPAC_MULTIPLIERS,
  IUPAC_STEMS,
  LOCANT_PATTERN,
  MONONUCLEAR_STEMS,
  readStemMark,
  normalizeEnclosingMarks,
  PRIMED_LOCANT_OFFSET,
  readLocant,
  ringSystemBondLocant,
  unenclose,
  IUPAC_COMPLEX_MULTIPLIERS,
  SUPERSCRIPT_DIGITS,
  MAX_PRIMES
} from './lexicon.js';
import { restoreStereodescriptors, readStereodescriptorList } from './stereodescriptors.js';
import {
  IMIDIC_PREFIXES,
  OXALIC_PREFIXES,
  RING_PREFIX_KINDS,
  isPrefix,
  acylPrefix,
  CARBONIC_ACYL_NAMES,
  acylaminoPrefix,
  acyloxyPrefix,
  alkylPrefix,
  alkylidenePrefix,
  aminoPrefix,
  carbamimidoylPrefix,
  carbamoylPrefix,
  sulfamoylPrefix,
  cationylPrefix,
  ringCationylPrefix,
  chalcogenOfPrefix,
  acylLocant,
  chalcogenylPrefix,
  comparePrefixNames,
  heteroRingPrefix,
  fusedRingPrefix,
  ringSystemPrefix,
  CARBAMOYL_NAMES,
  CARBONYL_NAMES,
  oxycarbonylPrefix,
  phanePrefix,
  ringAssemblyPrefix,
  ringPrefix,
  simplePrefix,
  withStereodescriptors,
  ylidenePrefix,
  heteroChainylPrefix,
  heteroChainylRoom,
  hydrazinylPlacements,
  placementIsImplied,
  prefixPlacements,
  hydrazinylPrefix,
  YL_ENDINGS,
  mononuclearylPrefix,
  isNitroGroupPrefix,
  isOxoacylGroup,
  isChalcogenylGroup,
  phosphorylPrefix,
  isCarbonicGroup,
  oxyPrefix,
  withCenterDescriptor,
  isotopicPart,
  withIsotopes
} from './name-tree.js';
import { hasIsotopeToken, isotopesInPrefix } from './isotopes.js';
import {
  readHeteromonocycleHydrides,
  readHydroLocants,
  takeDehydroPrefixes,
  takeHydrogenationPrefixes
} from './heteromonocycles.js';
import { fusedTemplateNamed, readFusedHydrides, readFusedHydrogenations } from './fused-rings.js';
import {
  assemblyReadLocant,
  readChainSubstituents,
  readPhaneGroups,
  readRingAssemblyGroups,
  readRingSystemFreeValenceEnding,
  readWholeUnsaturation
} from './substitutive-grammar.js';
import { compoundOf } from './acyl-prefixes.js';
import { hydroxyAcid } from './suffixes.js';
import { assemblyHasLocants, substitutiveOrigin } from './graph-builder.js';
import { phaneReadLocant } from './phanes.js';
import { readNamedRingSystems } from './ring-system-hydrides.js';
import { rememberByText } from './remember.js';
import { impliedGroupPrefixLocants, samePrefix } from './implied-locants.js';
import {
  IUPAC_SULFUR_ACYL_SUBSTITUENTS,
  IUPAC_SIMPLE_PREFIX_STRUCTURES,
  IUPAC_CHALCOGENYL_LINKS
} from './prefix-structures.js';
import {
  IUPAC_PREFIXES,
  IUPAC_ALKYL_PREFIXES,
  RETAINED_GROUPS,
  IUPAC_ALKYLIDENE_PREFIXES
} from './prefix-spellings.js';
import {
  cationNameOfCationylPrefix,
  acylaminoPrefixNamed,
  acylPrefixNamed,
  MONONUCLEAR_CATION_NAMES
} from './acyl-names.js';
import {
  parseAcylPrefixName,
  parseAcylaminoPrefixName,
  parseAcyloxyPrefixName,
  parseCationylFragment
} from './compound-groups.js';
function splitEnclosedComponents(text) {
  const t = normalizeEnclosingMarks(text),
    parts = [];
  for (let cursor = 0; cursor < t.length;) {
    if (t[cursor] === '(') {
      let depth = 0,
        end = cursor;
      for (; end < t.length; end++) {
        if (t[end] === '(') depth++;
        else if (t[end] === ')' && !--depth) break;
      }
      if (end >= t.length) return null;
      parts.push(t.slice(cursor + 1, end));
      cursor = end + 1;
    } else {
      const end = t.indexOf('(', cursor) < 0 ? t.length : t.indexOf('(', cursor);
      parts.push(t.slice(cursor, end));
      cursor = end;
    }
  }
  return parts;
}
function parseAlkylComponent(text, parseName) {
  const inner = unenclose(text),
    body = readStereodescriptorList(inner)?.rest ?? inner;
  return parseAlkylPrefixName(body, parseName) ? inner : null;
}
function parseAlkylSuffixedPrefixName(name, ending, parseName) {
  const text = normalizeEnclosingMarks(name);
  return text.length > ending.length && text.endsWith(ending)
    ? parseAlkylComponent(text.slice(0, -ending.length), parseName)
    : null;
}
function parseAminoPrefixName(name, parseName) {
  const text = normalizeEnclosingMarks(name);
  if (text === 'amino' || !text.endsWith('amino')) return null;
  const body = text.slice(0, -'amino'.length);
  for (const multiplier of ['bis', 'di'])
    if (body.startsWith(multiplier)) {
      const group = parseAlkylComponent(body.slice(multiplier.length), parseName);
      if (group) return [group, group];
    }
  const parts = splitEnclosedComponents(body);
  if (parts && parts.length <= 2 && parts.every(part => parseAlkylPrefixName(part, parseName)))
    return parts.slice().sort(comparePrefixNames);
  // Unenclosed spellings such as "etilmetilamino" are still read.
  if (!/[()]/.test(body))
    for (let cut = 1; cut < body.length; cut++) {
      const left = body.slice(0, cut),
        right = body.slice(cut);
      if (parseAlkylPrefixName(left, parseName) && parseAlkylPrefixName(right, parseName))
        return [left, right].sort(comparePrefixNames);
    }
  return null;
}
/* The stems of the chains, longest first. */
const CHAIN_STEMS = Object.entries(IUPAC_STEMS)
  .map(([length, stem]) => ({ length: +length, stem }))
  .sort((a, b) => b.stem.length - a.stem.length);
function parseAlkoxyPrefixName(name, parseName) {
  const text = normalizeEnclosingMarks(name);
  if (!text.endsWith('oxi') || text.endsWith('hidroxi') || text.endsWith('peroxi')) return null;
  for (const { length, stem } of CHAIN_STEMS) {
    // Contracted forms; longer chains are also read in this form (pentoxi) though not generated.
    if (!text.endsWith(stem + 'oxi')) continue;
    const rawPrefixes = text.slice(0, -(stem.length + 3)),
      prefixes = readGroupPrefixes(rawPrefixes, { length, attachment: 1 }, parseName);
    if (prefixes && prefixes.every(prefix => prefix.loc <= length))
      return { length, attachment: 1, prefixes };
  }
  const alkyl = parseAlkylComponent(text.slice(0, -3), parseName);
  return alkyl ? parseAlkylPrefixName(alkyl, parseName) : null;
}
/* The names of the cycloalkanes without their ending, longest first: [{length, stem}]. */
const CYCLE_STEMS = Object.entries(IUPAC_STEMS)
  .filter(([length]) => +length >= 3)
  .sort((a, b) => b[1].length - a[1].length)
  .map(([length, stem]) => ({ length: +length, stem: 'ciclo' + stem }));
/* Monocyclic carbocyclic substituent prefixes (P-29.2, P-32.1): phenyl, or cycloalkyl with the free
   valence at locant 1, which is only cited with a multiple bond (ciclo-hex-2-en-1-il); the prefixes are on any position, that of the free valence
   of a cycloalkyl group included (1-metilciclo-hexil), whose atom has room for one. The valences
   are checked when the structure is built. */
function parseRingPrefixName(name, parseName) {
  const text = normalizeEnclosingMarks(name);
  let size = 0,
    aromatic = false,
    raw = null,
    doubles = [],
    triples = [],
    dehydro = [];
  if (text.endsWith('fenil')) {
    size = 6;
    aromatic = true;
    const taken = takeDehydroPrefixes(text.slice(0, -'fenil'.length));
    if (!taken) return null;
    ({ rest: raw, dehydro } = taken);
  } else if (text.includes('ciclo'))
    for (const { length, stem } of CYCLE_STEMS) {
      const at = text.lastIndexOf(stem);
      if (at < 0) continue;
      const ending = text.slice(at + stem.length);
      if (ending === 'il') {
        size = length;
        raw = text.slice(0, at);
        break;
      }
      const unsaturated = readRingSystemFreeValenceEnding(ending, { length, cyclic: true });
      if (!unsaturated || unsaturated.attachment !== 1) continue;
      ({ doubles, triples } = unsaturated);
      // A simple locant names the bond to the position that follows.
      if (![...doubles, ...triples].length || [...doubles, ...triples].some(loc => loc >= length)) continue;
      size = length;
      raw = text.slice(0, at).replace(/-$/, '');
      break;
    }
  if (raw === null) return null;
  const prefixes = readGroupPrefixes(raw, { size, aromatic, doubles, triples, dehydro }, parseName);
  return prefixes && prefixes.every(prefix => prefix.loc >= (aromatic ? 2 : 1) && prefix.loc <= size)
    ? { size, aromatic, prefixes, doubles, triples, dehydro }
    : null;
}
// The free valence of a fused prefix with its indicated hydrogen: -2(1h)-il.
const FUSED_PREFIX_TAIL = new RegExp(
  `^-(${LOCANT_PATTERN})(?:\\((${LOCANT_PATTERN}h(?:,${LOCANT_PATTERN}h)*)\\))?-il$`
);
/* P-29.3, P-25: a fused ring substituent, "<prefixes><hydro prefixes><fused name>-<locant>
   [(<added hydrogen>)]-il": {fused: {name, indicated, hydro, added, saturated}, attachment,
   prefixes, multiple ({doubles, triples} (the bond locants of its endings), dehydro (locants))}, or null; with `double`, the atom of the free valence has no ring double bond. */
function parseFusedRingPrefixName(text, parseName, double = false) {
  for (const { at, end, hydride } of readFusedHydrides(text)) {
    // A name that ends in a bracket closes it before the free valence (espiro(…-inden)-3′-il) and the endings of
    // its multiple bonds.
    const closed = hydride.closing
      ? afterClosing(text.slice(end), hydride.closing)
      : { vowel: '', rest: text.slice(end) };
    if (!closed) continue;
    const ending = closed.vowel + closed.rest,
      unsaturation = hydride.takesEndings ? readWholeUnsaturation(ending, hydride.finalVowel) : null,
      tail = FUSED_PREFIX_TAIL.exec(unsaturation ? unsaturation.rest : ending);
    if (!tail) continue;
    const template = fusedTemplateNamed(hydride.fused.name),
      attachment = readLocant(tail[1]),
      added = tail[2] ? tail[2].split(',').map(item => readLocant(item.slice(0, -1))) : [],
      hydrogenation = takeHydrogenationPrefixes(text.slice(0, at));
    if (!hydrogenation || !template.locants.includes(attachment)) continue;
    // A nitrogen atom with the free valence has no ring double bond (P-31.1.4.3.4), but it may be
    // cited among the hydro prefixes too (1,2,3,4-tetra-hidroquinolin-1-il).
    const onNitrogen = template.elements[template.locants.indexOf(attachment)] === 'N',
      read =
        (onNitrogen && readFusedHydrogenations(hydride, [attachment], true, hydrogenation, added)[0]) ||
        readFusedHydrogenations(hydride, [attachment], double, hydrogenation, added)[0];
    if (!read) continue;
    const { prefixText, dehydro } = hydrogenation,
      prefixes = prefixText ? parsePrefixNames(prefixText, parseName, false, Boolean(hydride.closing)) : [];
    if (!prefixes || prefixes.some(prefix => !template.locants.includes(prefix.loc))) continue;
    return { fused: read.fused, attachment, prefixes, multiple: { ...unsaturation, dehydro } };
  }
  return null;
}
/* P-23, P-24, P-29.3: a von Baeyer or spiro substituent, "<prefixes><replacement prefixes><descriptor><stem>
   <unsaturation>-<locant>-il": {system, attachment, doubles, triples, prefixes}, or null. A
   multiple bond's locant is that of its first atom, which the next position follows. */
function parseRingSystemPrefixName(text, parseName) {
  for (const { at, end, system } of readNamedRingSystems(text)) {
    const ending = readRingSystemFreeValenceEnding(text.slice(end), { length: system.size, cyclic: true });
    if (!ending) continue;
    // The bond locants must name bonds of the skeleton, compound ones included (P-31.1.4.2.4).
    const bonds = new Set(system.bonds.map(([a, b]) => ringSystemBondLocant(a + 1, b + 1)));
    if ([...ending.doubles, ...ending.triples].some(loc => !bonds.has(loc))) continue;
    const raw = text.slice(0, at).replace(/-$/, ''),
      prefixes = raw ? parsePrefixNames(raw, parseName, false) : [];
    if (!prefixes || prefixes.some(prefix => !Number.isInteger(prefix.loc) || prefix.loc > system.size))
      continue;
    return { system, ...ending, prefixes };
  }
  return null;
}
/* P-29.3: a heteromonocycle substituent, "<prefixes><heteromonocycle>-<locant>-il":
   {hetero, dehydro, attachment, prefixes}, or null. */
function parseHeteroRingPrefixName(text, parseName) {
  for (const { at, end, hydride } of readHeteromonocycleHydrides(text)) {
    const tail = /^-(\d+)(?:\((\d+h(?:,\d+h)*)\))?-il$/.exec(text.slice(end)),
      size = hydride.length,
      attachment = tail ? +tail[1] : 0;
    if (attachment < 1 || attachment > size) continue;
    const { elements, indicated, mancude } = hydride.hetero,
      // P-31.1.4.2.4, P-31.1.4.3.4: hydro prefixes and added hydrogen on a mancude ring.
      hydrogenation = mancude
        ? takeHydrogenationPrefixes(text.slice(0, at))
        : { prefixText: text.slice(0, at).replace(/-$/, ''), hydro: null, dehydro: [] },
      hydro = hydrogenation?.hydro ? readHydroLocants(hydrogenation.hydro) : [],
      added = tail[2] ? tail[2].split(',').map(item => parseInt(item, 10)) : [],
      cited = hydro && hydrogenation && [...indicated, ...hydro, ...hydrogenation.dehydro, ...added];
    if (!cited || (added.length && !mancude)) continue;
    if (new Set(cited).size !== cited.length || cited.some(loc => loc < 1 || loc > size)) continue;
    const { prefixText, dehydro } = hydrogenation,
      prefixes = prefixText ? parsePrefixNames(prefixText, parseName, false) : [];
    if (!prefixes || prefixes.some(prefix => prefix.loc < 1 || prefix.loc > size)) continue;
    return { hetero: { elements, indicated, mancude, hydro, added }, dehydro, attachment, prefixes };
  }
  return null;
}
/* Returns the internal name of a substituent prefix, simple or compound, or null if it is not one. */
export function recognizedPrefixName(text, parseName) {
  const t = normalizeEnclosingMarks(text);
  if (!/[()λ\uF000-\uF7FF]/.test(t)) {
    const simple = IUPAC_PREFIXES[t.replace(/[^a-z0-9′]/g, '')];
    if (simple) return simple;
  }
  return readPrefixTree(t, parseName) ? t : null;
}
/* `bond`: the order of the free valence, 2 for the group of an "-ilideno" prefix. */
function parseAlkylPrefixName(name, parseName, bond = 1) {
  if (typeof name !== 'string' || !name) return null;
  const canonical = normalizeEnclosingMarks(internalSpelling(norm(name).replace(/\s+/g, '')));
  const direct = IUPAC_ALKYL_PREFIXES[canonical];
  if (direct)
    return { length: direct.length, attachment: direct.attachment, prefixes: [], doubles: [], triples: [] };
  for (const { prefixText, length, attachment, doubles, triples } of readChainSubstituents(canonical)) {
    const prefixes = readGroupPrefixes(prefixText, { length, attachment, doubles, triples, bond }, parseName);
    if (!prefixes) continue;
    if (prefixes.some(prefix => prefix.loc > length)) continue;
    // P-29.2: the alkyl chain takes in every contiguous carbon from the free valence, so a
    // one-carbon group never carries an alkyl prefix ("ethylmethyl" is not a substituent name).
    if (length === 1 && prefixes.some(entry => entry.prefix.kind === 'alkyl')) continue;
    return { length, attachment, prefixes, doubles, triples };
  }
  return null;
}

/* The own prefixes of an alkyl or carbocyclic group. P-14.3.4: they have no locants on a one-carbon group, or
   where the substitution of the group implies them (pentafluoroetil; implied-locants.js). */
function readGroupPrefixes(text, group, parseName) {
  const prefixes = text ? parsePrefixNames(text, parseName, true) : [];
  if (!prefixes?.hasUnlocated || group.length === 1) return prefixes;
  const implied =
    prefixes.every(entry => entry.unlocated) && impliedGroupPrefixLocants({ ...group, prefixes }, samePrefix);
  return implied ? prefixes.map((entry, k) => ({ prefix: entry.prefix, loc: implied[k] })) : null;
}
function alkylTree(parsed) {
  return alkylPrefix(parsed.length, parsed.attachment, parsed.prefixes, parsed.doubles, parsed.triples);
}
/* A ring group named from its hydride, "…il" (`double`: its free valence a double bond, the name
   read without "ideno"): a cycloalkyl or phenyl, heteromonocyclic, fused, von Baeyer or spiro
   group; null when the text is none of these. */
function readRingGroupPrefix(text, double, parseName) {
  const ring = parseRingPrefixName(text, parseName);
  if (ring) {
    // A double free valence on an atom with a ring multiple bond would make cumulated bonds.
    if (double && [...ring.doubles, ...ring.triples].includes(1)) return null;
    const { size, aromatic, prefixes, doubles, triples, dehydro } = ring,
      prefix = ringPrefix(size, aromatic, prefixes, doubles, triples, dehydro);
    return double ? ylidenePrefix(prefix) : prefix;
  }
  const heteroRing = parseHeteroRingPrefixName(text, parseName);
  // A double free valence on a mancude ring takes indicated hydrogen (4H-piran-4-ilideno).
  if (
    heteroRing &&
    (!double ||
      !heteroRing.hetero.mancude ||
      heteroRing.hetero.hydro.length + heteroRing.hetero.added.length + heteroRing.dehydro.length > 0 ||
      heteroRing.hetero.indicated.includes(heteroRing.attachment))
  ) {
    const { hetero, attachment, prefixes, dehydro } = heteroRing,
      prefix = heteroRingPrefix(hetero, attachment, prefixes, dehydro);
    return double ? ylidenePrefix(prefix) : prefix;
  }
  const fusedRing = parseFusedRingPrefixName(text, parseName, double);
  if (fusedRing) {
    const prefix = fusedRingPrefix(
      fusedRing.fused,
      fusedRing.attachment,
      fusedRing.prefixes,
      fusedRing.multiple
    );
    return double ? ylidenePrefix(prefix) : prefix;
  }
  const ringSystem = parseRingSystemPrefixName(text, parseName);
  if (ringSystem) {
    // A double free valence on an atom with a ring multiple bond would make cumulated bonds.
    const bonds = [...ringSystem.doubles, ...ringSystem.triples];
    if (double && bonds.some(loc => bondLocantPositions(loc).includes(ringSystem.attachment))) return null;
    const prefix = ringSystemPrefix(
      ringSystem.system,
      ringSystem.attachment,
      ringSystem.doubles,
      ringSystem.triples,
      ringSystem.prefixes
    );
    return double ? ylidenePrefix(prefix) : prefix;
  }
  return null;
}
/* The compound an acyl or acylamino group was read through, as its tree has it (acyl-prefixes.js); null for one that is
   not named by substitutive nomenclature. */
function sourceOf(read) {
  const origin = read?.compound && substitutiveOrigin(read.compound);
  if (!origin) return null;
  const { suffix, ...description } = origin.description;
  return compoundOf({ ...description, suffix: { ...suffix, kind: hydroxyAcid(suffix.kind) } });
}
/* Whether the free valence of a group is on an atom other than carbon, named by the group. */
const isCentered = prefix =>
  ['mononuclearyl', 'phosphoryl'].includes(prefix.kind) ||
  (prefix.kind === 'acyl' && /(?:sulf|selen|telur)in[^ ]*il$/.test(prefix.name));
/* Reads a substituent prefix, given by its internal spelling (see recognizedPrefixName), as a
   prefix tree (name-tree.js); null if it is not a prefix this grammar knows. `parseName` reads a complete
   name (parseIUPACName): a group may be named from a compound (acetil, acetamido), at any depth, so every
   reader of prefixes takes it. */
export function readPrefixTree(name, parseName) {
  return prefixTreeOf(normalizeEnclosingMarks(name), parseName);
}
const prefixTreeOf = rememberByText((text, parseName) => {
  // P-93.5: stereodescriptors cited before a substituent prefix, "(1S)-1-cloroetil".
  const described = readStereodescriptorList(text);
  if (described) {
    const prefix = readPrefixTree(described.rest, parseName);
    if (!prefix) return null;
    const [first, ...others] = described.stereo;
    if (!others.length && first.loc === null && 'RSrs'.includes(first.kind)) {
      const centered = isCentered(prefix) && withCenterDescriptor(prefix, first.kind);
      if (centered) return centered;
    }
    // An acyl or acylamino group is read by the name of its acid or amide, descriptors included.
    if (prefix.kind === 'acyl' || prefix.kind === 'acylamino') {
      const name = restoreStereodescriptors(text);
      const isAcyl = prefix.kind === 'acyl',
        read = (isAcyl ? parseAcylPrefixName : parseAcylaminoPrefixName)(name, parseName);
      return read && (isAcyl ? acylPrefix : acylaminoPrefix)(name, true, sourceOf(read));
    }
    const single =
      (['alkyl', 'alkylidene'].includes(prefix.kind) && prefix.length === 1) ||
      ['amino', 'hydrazinyl', 'carbamimidoyl'].includes(prefix.kind);
    if (described.stereo.some(({ loc }) => loc === null) && !(single && described.stereo.length === 1))
      return null;
    return withStereodescriptors(
      prefix,
      described.stereo.map(item => ({ ...item, loc: item.loc ?? (prefix.unit === 'hidrazin' ? 2 : 1) }))
    );
  }
  // P-82.2.1: (2-¹³C)etil; one before a prefix of its own is read with that prefix.
  const isotopic = isotopesInPrefix(text);
  if (isotopic) {
    const plain = readPrefixTree(
        isotopic.before +
          (/^-?\d/.test(isotopic.after) && isotopic.before ? '-' : '') +
          isotopic.after.replace(/^-/, ''),
        parseName
      ),
      part = plain?.kind === 'chalcogenyl' ? isotopic.after : plain && isotopicPart(plain);
    if (plain && internalSpelling(part) === internalSpelling(isotopic.after.replace(/^-/, ''))) {
      const node =
        plain.kind === 'chalcogenyl'
          ? chalcogenylPrefix(withIsotopes(plain.group, isotopic.text), plain.ending)
          : withIsotopes(plain, isotopic.text);
      if (node && (plain.kind !== 'chalcogenyl' || node.text.endsWith(`(${isotopic.text})${isotopic.after}`)))
        return node;
    }
  }
  if (IUPAC_SIMPLE_PREFIX_STRUCTURES[text]) return simplePrefix(text);
  // The name is read in lower case: c-hidroxicarbonimidoil.
  const lettered = /^c(?:,n)?-/.test(text) && text.replace(/^c(,n)?/, letters => letters.toUpperCase());
  if (IUPAC_SIMPLE_PREFIX_STRUCTURES[lettered]) return simplePrefix(lettered);
  const retained = RETAINED_GROUPS.get(text);
  if (retained) return retained;
  const phane = readPhaneGroupPrefix(text, parseName);
  if (phane) return phane;
  const assembly = readRingAssemblyGroupPrefix(text, parseName);
  if (assembly) return assembly;
  const ringGroup = readRingGroupPrefix(text, false, parseName);
  if (ringGroup) return ringGroup;
  // P-29.2: a ring group with a double free valence, "-ilideno" for "-il".
  if (text.endsWith('ilideno')) {
    const ylidene = readRingGroupPrefix(text.slice(0, -'ilideno'.length) + 'il', true, parseName);
    if (ylidene) return ylidene;
  }
  // P-65.6.3.2.3: "<oxy>carbonil" (metoxicarbonil, fenoxicarbonil).
  // P-65.2.1.6: "sulfanilcarbonil", "hidroxicarbonotioil", "(metilsulfanil)carbonotioil".
  for (const [chalcogen, carbonyl] of Object.entries(CARBONYL_NAMES)) {
    if (!text.endsWith(carbonyl) || !/(?:oxi|anil)\)?$/.test(text.slice(0, -carbonyl.length))) continue;
    const oxy = oxycarbonylPrefix(
      readPrefixTree(unenclose(text.slice(0, -carbonyl.length)), parseName),
      chalcogen
    );
    if (oxy) return oxy;
  }
  // P-66.1.1.4.3: N-substituted carbamoyl, "dimetilcarbamoil", "etil(metil)carbamoil".
  for (const [chalcogen, carbamoyl] of Object.entries(CARBAMOYL_NAMES)) {
    if (!text.endsWith(carbamoyl) || text === carbamoyl) continue;
    const substituents = parseAminoPrefixName(text.slice(0, -carbamoyl.length) + 'amino', parseName);
    if (substituents)
      return carbamoylPrefix(
        substituents.map(own => readPrefixTree(own, parseName)),
        chalcogen
      );
    const groups = readNitrogenGroups(text.slice(0, -carbamoyl.length), parseName);
    if (groups) return carbamoylPrefix(groups, chalcogen);
  }
  // P-66.1.1.4.2: N-substituted sulfamoyl.
  if (text.endsWith('sulfamoil') && text !== 'sulfamoil') {
    const substituents = parseAminoPrefixName(text.slice(0, -'sulfamoil'.length) + 'amino', parseName);
    if (substituents) return sulfamoylPrefix(substituents.map(own => readPrefixTree(own, parseName)));
    const groups = readNitrogenGroups(text.slice(0, -'sulfamoil'.length), parseName);
    if (groups) return sulfamoylPrefix(groups);
  }
  // P-65.5.4, P-65.6.3.2.3: "clorossulfonil", "metoxissulfonil", "(2-cloroetoxi)sulfinil".
  // P-65.3.2.3: "sulfanilsulfonotioil", "S-metoxisulfinimidoil".
  for (const ending of CHALCOGEN_ACYL_NAMES) {
    if (!text.endsWith(ending)) continue;
    const locant = acylLocant(ending),
      body = text.slice(0, -ending.length);
    if (
      !body.toUpperCase().startsWith(locant.toUpperCase()) ||
      !/(?:oxi|(?:sulf|sel|tel)anil|fluoro|cloro|bromo|iodo|ciano|azido|isocianato|isotiocianato)\)?$/.test(
        body
      )
    )
      continue;
    const group = readPrefixTree(unenclose(body.slice(locant.length)), parseName);
    if (
      group?.ending === 'oxi' ||
      isChalcogenylGroup(group) ||
      group?.kind === 'acyloxy' ||
      ['sulfanil', 'selanil', 'telanil'].some(name => isPrefix(group, name)) ||
      (isPrefix(group, 'hidroxi') && CHALCOGEN_ACYLS[ending].doubles.some(key => key !== 'O')) ||
      ['fluoro', 'cloro', 'bromo', 'iodo', 'ciano', 'azido', 'isocianato', 'isotiocianato'].some(name =>
        isPrefix(group, name)
      )
    )
      return chalcogenylPrefix(group, ending);
  }
  if (text.endsWith('carbamimidoil')) return readCarbamimidoylPrefix(text, parseName);
  // P-66.1.1.4.2: "aminosulfinil", "(metilamino)sulfinil"; "sulfamoil" for -SO2-NH2.
  for (const ending of CHALCOGEN_ACYL_NAMES) {
    if (ending === 'sulfonil' || !/amino\)?$/.test(text.slice(0, -ending.length)) || !text.endsWith(ending))
      continue;
    const locant = acylLocant(ending),
      body = text.slice(0, -ending.length),
      amino =
        body.toUpperCase().startsWith(locant.toUpperCase()) &&
        readPrefixTree(unenclose(body.slice(locant.length)) || '-', parseName);
    if (amino && (amino.kind === 'amino' || isPrefix(amino, 'amino')))
      return chalcogenylPrefix(amino, ending);
  }
  // P-62.3.1.2, P-68.3.1.1.2: "metilimino", "hidroxiimino", "(4-clorofenil)imino"; also the ending
  // "azanililideno" of multiplicative names.
  for (const ending of ['azanililideno', 'imino'])
    if (text.endsWith(ending) && text.length > ending.length) {
      const group = readPrefixTree(unenclose(text.slice(0, -ending.length)), parseName);
      if (
        group &&
        (IMINO_GROUP_KINDS.has(group.kind) ||
          ['hidroxi', ...OXALIC_PREFIXES].some(name => isPrefix(group, name)))
      )
        return chalcogenylPrefix(group, 'imino');
    }
  const acylamino = parseAcylaminoPrefixName(text, parseName);
  if (acylamino) return acylaminoPrefixNamed(text, sourceOf(acylamino));
  const acyloxy = parseAcyloxyPrefixName(text, parseName);
  if (acyloxy)
    return acyloxyPrefix(acylPrefixNamed(unenclose(text.slice(0, -'oxi'.length)), sourceOf(acyloxy.acyl)));
  const acyl = parseAcylPrefixName(text, parseName);
  if (acyl || IUPAC_SULFUR_ACYL_SUBSTITUENTS[text]) return acylPrefixNamed(text, sourceOf(acyl));
  const amino = parseAminoPrefixName(text, parseName);
  if (amino) return aminoPrefix(amino.map(own => readPrefixTree(own, parseName)));
  const anilino = readAnilinoPrefix(text, parseName);
  if (anilino) return anilino;
  const composite = readCompositeAminoPrefix(text, parseName);
  if (composite) return composite;
  const hydrazinyl = readHydrazinylPrefix(text, parseName);
  if (hydrazinyl) return hydrazinyl;
  const chainyl = readHeteroChainylPrefix(text, parseName);
  if (chainyl) return chainyl;
  const mononuclearyl = readMononuclearylPrefix(text, parseName);
  if (mononuclearyl) return mononuclearyl;
  const phosphoryl = readPhosphorylPrefix(text, parseName);
  if (phosphoryl) return phosphoryl;
  // P-73.6: "azanioil", "(N,N-dimetilmetanaminioil)", "guanidinioil".
  if (parseCationylFragment(text, parseName)) {
    const cation = cationNameOfCationylPrefix(text);
    if (!cation) return ringCationylPrefix(text);
    return cationylPrefix(
      cation,
      !MONONUCLEAR_CATION_NAMES.includes(cation),
      text.endsWith('ilideno') ? 2 : 1
    );
  }
  const alkyl = parseAlkylPrefixName(text, parseName);
  if (alkyl) return alkylTree(alkyl);
  const alkylidene = IUPAC_ALKYLIDENE_PREFIXES[text];
  if (alkylidene) return alkylidenePrefix(alkylidene.length, alkylidene.attachment);
  if (text.endsWith('ilideno')) {
    const group = parseAlkylPrefixName(text.slice(0, -'ideno'.length), parseName, 2);
    if (group)
      return alkylidenePrefix(group.length, group.attachment, group.prefixes, group.doubles, group.triples);
  }
  const alkoxy = parseAlkoxyPrefixName(text, parseName);
  if (alkoxy) return chalcogenylPrefix(alkylTree(alkoxy), 'oxi');
  for (const ending of Object.keys(IUPAC_CHALCOGENYL_LINKS)) {
    if (!text.endsWith(ending)) continue;
    const group = parseAlkylSuffixedPrefixName(text, ending, parseName);
    if (group) return chalcogenylPrefix(readPrefixTree(group, parseName), ending);
    const ring = readRingSuffixedPrefix(text, ending, parseName);
    if (ring) return chalcogenylPrefix(ring, ending);
    // P-65.6.3.3.4.2, P-65.7.5.1: "acetilsulfanil", "(etanotioil)sulfanil", "acetilperoxi", "acetildisulfanil".
    if (ending !== 'oxi' && chalcogenOfPrefix(simplePrefix(ending)) && text.endsWith(ending)) {
      const body = unenclose(text.slice(0, -ending.length));
      const acyl = parseAcylPrefixName(body, parseName);
      if (acyl) return chalcogenylPrefix(acylPrefixNamed(body, sourceOf(acyl)), ending);
      if (OXALIC_PREFIXES.includes(body)) return chalcogenylPrefix(simplePrefix(body), ending);
    }
    // P-65.2.1.6: "(metoxicarbonil)oxi", "carbamoiloxi", "(etoxicarbonotioil)sulfanil".
    if (CHALCOGEN_ENDINGS.includes(ending) && text.endsWith(ending)) {
      const group = readPrefixTree(unenclose(text.slice(0, -ending.length)) || '-', parseName);
      if (isCarbonicGroup(group)) return chalcogenylPrefix(group, ending);
      // P-67.1.4: "fosfonooxi", "(dimetoxifosforil)sulfanil", "sulfooxi", "nitrooxi".
      if (isOxoacylGroup(group) || isNitroGroupPrefix(group)) return chalcogenylPrefix(group, ending);
    }
    // "(trimetilsilil)oxi".
    if (text.endsWith(ending)) {
      const body = unenclose(text.slice(0, -ending.length)),
        group = readHeteroChainylPrefix(body, parseName) ?? readMononuclearylPrefix(body, parseName);
      if (group) return chalcogenylPrefix(group, ending);
    }
    // "[(²H₃)metil]sulfanil".
    if (hasIsotopeToken(text) && text.endsWith(ending)) {
      const group = readPrefixTree(unenclose(text.slice(0, -ending.length)) || '-', parseName);
      if (group?.attachment || group?.kind === 'ring') return chalcogenylPrefix(group, ending);
    }
    const element = chalcogenOfPrefix(simplePrefix(ending));
    // "clorosulfanil", "bromodisulfanil".
    if (
      !['O', null].includes(element) &&
      text.endsWith(ending) &&
      HALOGEN_PREFIXES.includes(text.slice(0, -ending.length))
    )
      return chalcogenylPrefix(simplePrefix(text.slice(0, -ending.length)), ending);
    // P-68.3.1.1.1.5: "aminooxi", "(metilamino)oxi", "aminosulfanil".
    if (['oxi', 'sulfanil'].includes(ending) && text.endsWith(ending)) {
      const amino = readPrefixTree(unenclose(text.slice(0, -ending.length)) || '-', parseName);
      if (amino?.kind === 'amino' || isPrefix(amino, 'amino')) return chalcogenylPrefix(amino, ending);
    }
    // P-63.3.2, P-63.4.2, P-68.4.2.4: "(metilsulfanil)oxi", "metoxisulfanil", "hidroxisulfanil",
    // "(metilperoxi)sulfanil"; two atoms of one element are "peroxi", "disulfanil".
    if (element && text.endsWith(ending)) {
      const group = readPrefixTree(unenclose(text.slice(0, -ending.length)) || '-', parseName),
        inner = chalcogenOfPrefix(group);
      if (inner && inner !== element) return chalcogenylPrefix(group, ending);
    }
    // "oxalooxi".
    if (ending === 'oxi' && text.endsWith(ending)) {
      const body = unenclose(text.slice(0, -ending.length));
      if (OXALIC_PREFIXES.includes(body)) return oxyPrefix(simplePrefix(body));
    }
  }
  return null;
});
const CHALCOGEN_ENDINGS = Object.freeze(['oxi', 'sulfanil', 'selanil', 'telanil']);
/* The groups before "imino" on its nitrogen. */
const CHALCOGEN_ACYL_NAMES = Object.keys(CHALCOGEN_ACYLS);
const IMINO_GROUP_KINDS = new Set(['alkyl', 'acyl', 'acyloxy', 'chalcogenyl', ...RING_PREFIX_KINDS]);
/* The groups cited without locants on the nitrogen of a carbamoyl or sulfamoyl group: "ciclo-hexil",
   "etil(fenil)", "hidroxi", "metil(metoxi)". */
function readNitrogenGroups(text, parseName) {
  const read = parsePrefixNames(text, parseName, true);
  return read?.every(
    ({ unlocated, prefix }) =>
      unlocated &&
      (prefix.kind === 'alkyl' ||
        prefix.kind === 'acyl' ||
        isPrefix(prefix, 'hidroxi') ||
        (prefix.kind === 'chalcogenyl' && prefix.ending === 'oxi') ||
        isCarbonicGroup(prefix) ||
        RING_PREFIX_KINDS.has(prefix.kind))
  )
    ? read.map(entry => entry.prefix)
    : null;
}
/* P-62.2.1.1.1: "anilino", "4-cloroanilino", "N-metilanilino", "4-cloro-N-metilanilino". The
   nitrogen takes the place of locant 1, which the ring keeps for its free valence. */
function readAnilinoPrefix(text, parseName) {
  if (!text.endsWith('anilino')) return null;
  let raw = '';
  for (let i = 0, depth = 0; i < text.length - 'anilino'.length; i++) {
    if (text[i] === '(') depth++;
    else if (text[i] === ')') depth--;
    const locant = !depth && (i === 0 || /[-,]/.test(text[i - 1])) && /^(?:n|1)(?=[-,])/i.exec(text.slice(i));
    if (locant?.[0] === '1') return null;
    raw += locant ? '1' : text[i];
  }
  const prefixes = raw ? parsePrefixNames(raw, parseName, false) : [];
  if (!prefixes || prefixes.some(({ loc }) => !Number.isInteger(loc) || loc > 6)) return null;
  const others = prefixes.filter(({ loc }) => loc === 1).map(entry => entry.prefix);
  return others.every(isAminoGroup)
    ? aminoPrefix([
        ringPrefix(
          6,
          true,
          prefixes.filter(({ loc }) => loc !== 1)
        ),
        ...others
      ])
    : null;
}
/* P-62.2.3, P-62.3.1.1, P-66.4.1.2.1.3: an amino group with carbon groups, rings included, or with
   an alkylidene, carbamoyl or carbamimidoyl group: "ciclo-hexilamino", "metil(piridin-2-il)amino",
   "(diaminometilideno)amino", "carbamimidoilamino". */
const COMPOSITE_AMINO_KINDS = new Set([
  'alkylidene',
  'carbamoyl',
  'carbamimidoyl',
  'oxycarbonyl',
  'mononuclearyl',
  'heteroChainyl'
]);
function readCompositeAminoPrefix(text, parseName) {
  // P-67.1.4.3.2: nitramido, (metilnitramido).
  const nitro = text.endsWith('nitramido'),
    body = text.slice(0, -(nitro ? 'nitramido' : 'amino').length);
  if (nitro && !body) return aminoPrefix([simplePrefix('nitro')]);
  if ((!nitro && !text.endsWith('amino')) || !body) return null;
  const read = parsePrefixNames(body, parseName, true);
  if (!read || read.some(entry => !entry.unlocated)) return null;
  const trees = read.map(entry => entry.prefix);
  if (!trees.every(isAminoGroup)) return null;
  return aminoPrefix(nitro ? [...trees, simplePrefix('nitro')] : trees);
}
const HALOGEN_PREFIXES = ['fluoro', 'cloro', 'bromo', 'iodo'];
const isAminoGroup = prefix =>
  prefix.kind === 'alkyl' ||
  // P-66.1.4.4: (metanossulfinotioil)amino.
  prefix.kind === 'acyl' ||
  RING_PREFIX_KINDS.has(prefix.kind) ||
  COMPOSITE_AMINO_KINDS.has(prefix.kind) ||
  isOxoacylGroup(prefix) ||
  isNitroGroupPrefix(prefix) ||
  // P-68.3.1.1.1.5: hidroxiamino, metoxi(metil)amino.
  (prefix.kind === 'chalcogenyl' && ['oxi', 'sulfanil', 'peroxi', 'disulfanil'].includes(prefix.ending)) ||
  [
    'hidroxi',
    'sulfanil',
    'ciano',
    ...HALOGEN_PREFIXES,
    ...Object.values(CARBAMOYL_NAMES),
    'carbamimidoil',
    'carboxi',
    ...CARBONIC_ACYL_NAMES,
    ...OXALIC_PREFIXES,
    ...Object.values(IMIDIC_PREFIXES)
  ].some(name => isPrefix(prefix, name));
/* P-66.4.1.3.1: "carbamimidoil", "N′-etil-N,N-dimetilcarbamimidoil": each prefix with its
   nitrogen locants. */
function readCarbamimidoylPrefix(text, parseName) {
  const groups = [[], []];
  let rest = text.slice(0, -'carbamimidoil'.length);
  while (rest) {
    const match = /^-?(n′?(?:,n′?)*)-/i.exec(rest);
    if (!match) return null;
    const locants = match[1].split(',').map(locant => (locant.endsWith('′') ? 1 : 0)),
      after = rest.slice(match[0].length),
      next = nextNitrogenLocant(after),
      read = parsePrefixNames(next < 0 ? after : after.slice(0, next), parseName, true);
    if (!read || read.length !== locants.length || read.some(entry => !entry.unlocated)) return null;
    read.forEach((entry, k) => groups[locants[k]].push(entry.prefix));
    rest = next < 0 ? '' : after.slice(next);
  }
  return carbamimidoylPrefix(...groups);
}
/* Where the next prefix with nitrogen locants begins, outside enclosing marks; −1 for none. */
function nextNitrogenLocant(text) {
  for (let i = 0, depth = 0; i < text.length; i++) {
    if (text[i] === '(') depth++;
    else if (text[i] === ')') depth--;
    else if (!depth && /^-n′?(?:,n′?)*-/i.test(text.slice(i))) return i;
  }
  return -1;
}
/* P-68.3.1.2.1, P-68.3.1.3.1: a hydrazine or diazene group, "hidrazinil", "2-fenilhidrazin-1-il",
   "(propan-2-ilideno)hidrazinil", "fenilhidrazinilideno", "fenildiazenil". Without locants, the
   prefixes must have only one placement (P-14.3.4). */
function readHydrazinylPrefix(text, parseName) {
  const match = /^(.*?)(hidrazin|diazen)(-1-)?(ilideno|il)$/.exec(text);
  if (!match) return null;
  const [, raw, unit, cited, ending] = match,
    bond = ending === 'ilideno' ? 2 : 1,
    body = raw.replace(/-$/, ''),
    read = body ? parsePrefixNames(body, parseName, !cited) : [];
  if (!read || (cited && read.hasUnlocated) || (!cited && body && !read.hasUnlocated)) return null;
  if (cited) {
    if (read.some(entry => entry.loc !== 1 && entry.loc !== 2)) return null;
    return hydrazinylPrefix(
      unit,
      bond,
      read.map(({ loc, prefix }) => ({ loc, prefix }))
    );
  }
  const prefixes = read.map(entry => entry.prefix),
    nodes = new Set(
      hydrazinylPlacements(unit, bond, prefixes).map(at =>
        hydrazinylPrefix(
          unit,
          bond,
          prefixes.map((prefix, k) => ({ loc: at[k], prefix }))
        )
      )
    );
  return nodes.size === 1 ? [...nodes][0] : null;
}
/* Whether a prefix is the group of a chain of one element without substituents: dissulfanil, difosfanil, diarsanil. */
function isPlainHeteroChainyl(name, parseName) {
  if (/^di(?:oxidan|sulfan|selan|telan)il$/.test(name)) return true;
  const prefix = name && readHeteroChainylPrefix(name, parseName);
  return (
    Boolean(prefix) &&
    !prefix.prefixes.length &&
    new Set(heteroChainNamed(prefix.chain).elements.map(baseElement)).size === 1
  );
}
/* P-29.3.1: "dissilanil", "pentametildissiloxanil", "2,2,2-trimetildissilanil", "trissilan-2-il". */
function readHeteroChainylPrefix(text, parseName) {
  const ending = /(?:-(\d+)-)?il$/.exec(text);
  if (!ending) return null;
  for (const chain of heteroChainsEnding(text.slice(0, ending.index) + 'o')) {
    const pair = chainEndPair(chain);
    if (chain.elements.length < 3 && chain.elements.includes('N')) continue;
    if (impliesAttachment(chain) === Boolean(ending[1])) continue;
    const attachment = ending[1] ? +ending[1] : pair[0] + 1,
      body = text.slice(0, ending.index - chain.base.length).replace(/-$/, ''),
      read = body ? parsePrefixNames(body, parseName, true) : [];
    if (!read) continue;
    let entries = read;
    if (read.some(entry => entry.unlocated)) {
      const room = heteroChainylRoom({ chain: chain.name, attachment }),
        trees = read.map(entry => entry.prefix);
      if (read.some(entry => !entry.unlocated) || !placementIsImplied(room, trees, false)) continue;
      const [places] = prefixPlacements(room, trees);
      entries = trees.map((prefix, k) => ({ loc: places[k], prefix }));
    }
    const prefix = heteroChainylPrefix(
      chain.name,
      attachment,
      entries.map(({ loc, prefix }) => ({ loc, prefix }))
    );
    if (prefix) return prefix;
  }
  return null;
}
/* P-29.3, P-68: "silil", "trimetilsilil", "dimetilfosfanil", "(clorometil)dimetilsilil": the
   groups on the atom, without locants. */
function readMononuclearylPrefix(text, parseName) {
  const bond = [2, 3].find(order => text.endsWith('il' + YL_ENDINGS[order])) ?? 1,
    whole = bond > 1 ? text.slice(0, -YL_ENDINGS[bond].length) : text;
  for (const entry of MONONUCLEAR_STEMS) {
    if (!whole.endsWith(entry.group)) continue;
    const marked = readStemMark(whole.slice(0, -entry.group.length), entry);
    if (!marked) continue;
    const { before: body, symbol } = marked;
    if (!body) return mononuclearylPrefix(symbol, [], bond);
    const read = parsePrefixNames(body, parseName, true);
    if (!read || read.some(item => !item.unlocated)) continue;
    const prefix = mononuclearylPrefix(
      symbol,
      read.map(item => item.prefix),
      bond
    );
    if (prefix) return prefix;
  }
  return null;
}
/* The enclosure that ends a text: [text, what is before it, its content], or null. */
function lastEnclosure(text) {
  if (!text.endsWith(')')) return null;
  for (let at = text.length - 1, depth = 0; at >= 0; at--) {
    if (text[at] === ')') depth++;
    else if (text[at] === '(' && --depth === 0) return [text, text.slice(0, at), text.slice(at + 1, -1)];
  }
  return null;
}
/* P-67.1.4.1.1: "dimetoxifosforil", "hidroxi(metoxi)fosforil", "dimetilfosfinoil",
   "metoxi(metilfosfonoil)": hydroxy and alkoxy groups before the acyl group, which is enclosed when
   it has organyl groups of its own as well. */
function readPhosphorylPrefix(text, parseName) {
  const enclosed = lastEnclosure(text),
    acyl = readOxoacylName(enclosed ? enclosed[2] : text);
  if (!acyl) return null;
  const read = body => {
      const entries = body ? parsePrefixNames(body, parseName, true) : [];
      return entries?.every(entry => entry.unlocated) ? entries.map(entry => entry.prefix) : null;
    },
    isAdded = prefix =>
      ['hidroxi', 'sulfanil', 'selanil', 'telanil'].some(name => isPrefix(prefix, name)) ||
      prefix.kind === 'chalcogenyl',
    cited = read(enclosed ? enclosed[1] : text.slice(0, acyl.start)),
    own = enclosed ? read(enclosed[2].slice(0, acyl.start)) : [];
  if (!cited || !own || (enclosed && (!own.length || !cited.every(isAdded)))) return null;
  const groups = cited.filter(isAdded),
    organyls = [...own, ...cited.filter(prefix => !isAdded(prefix))],
    { acid, infixes } = acyl;
  if (groups.length + singleInfixes(infixes).length + 1 !== acid.groups) return null;
  // P-67.1.4.1.1.5: outside the enclosing marks only groups on chalcogen atoms are cited.
  if (organyls.some(isAdded) || (!enclosed && groups.length && organyls.length)) return null;
  return phosphorylPrefix(organyls, groups, { element: acid.element, infixes });
}
/* A ring group before a chalcogenyl ending: "(4-clorofenil)sulfanil", "ciclohexiloxi", and the
   contracted phenoxy (P-63.2.2.2: "4-clorofenoxi"). */
function readRingSuffixedPrefix(text, ending, parseName) {
  if (text.length <= ending.length || !text.endsWith(ending)) return null;
  const body = unenclose(text.slice(0, -ending.length)),
    group = ending === 'oxi' && body.endsWith('fen') ? body + 'il' : body,
    tree = readPrefixTree(group, parseName);
  return tree && RING_PREFIX_KINDS.has(tree.kind) ? tree : null;
}
export function requirePrefixTree(name, parseName) {
  const prefix = readPrefixTree(name, parseName);
  if (!prefix) throw new NomenclatureError('O prefixo ' + name + ' ainda não é suportado.');
  return prefix;
}
/* P-26, P-29.3: a phane group, "2,4,6-trioxa-1,7(1),3,5(1,4)-tetrabenzena-heptafan-1⁴-il". */
function readPhaneGroupPrefix(name, parseName) {
  if (!name.includes('fan')) return null;
  for (const { prefixText, phane, doubles, triples, attachment } of readPhaneGroups(
    normalizeEnclosingMarks(name)
  )) {
    const prefixes = prefixText ? parsePrefixNames(prefixText.replace(/-$/, ''), parseName, false, true) : [];
    if (!prefixes) continue;
    const prefix = phanePrefix(
      phane,
      doubles,
      triples,
      attachment,
      prefixes.map(entry => ({ ...entry, loc: phaneReadLocant(entry.loc) }))
    );
    if (prefix) return prefix;
  }
  return null;
}
/* P-28, P-29.3: a ring assembly group, "[1,1′-bifenil]-4-il", "[2,2′-bipiridin]-5-il",
   "[1¹,2¹:2⁴,3¹-terfenil]-1⁴-il" (brackets read as parentheses), with its own prefixes; also
   biphenylyl without the junction locants, as in general use ("bifenil-4-il", English
   biphenyl-4-yl), whose junction can only be 1,1′. */
function readRingAssemblyGroupPrefix(name, parseName) {
  const text = normalizeEnclosingMarks(name),
    general = /^(.*?)bifenil-(\d+′?)-il$/.exec(text),
    readings = readRingAssemblyGroups(text);
  if (general && !/\)$|\d′?-$/.test(general[1]))
    readings.push({
      prefixText: general[1],
      assembly: {
        count: 2,
        unit: { type: 'benzene', size: 6 },
        junctions: [[1, 1 + PRIMED_LOCANT_OFFSET]],
        indicated: [],
        replaced: []
      },
      attachment: readLocant(general[2])
    });
  for (const { prefixText, assembly, attachment } of readings) {
    let prefixes = prefixText ? parsePrefixNames(prefixText.replace(/-$/, ''), parseName, false, true) : [];
    if (!prefixes) continue;
    if (assembly.count > 2) {
      prefixes = prefixes.map(entry => ({ ...entry, loc: assemblyReadLocant(assembly.count, entry.loc) }));
      if (prefixes.some(entry => Number.isNaN(entry.loc))) continue;
    }
    const locants = [attachment, ...prefixes.map(entry => entry.loc)],
      junctionLocants = assembly.junctions.flat();
    if (
      !assemblyHasLocants(assembly, [
        ...locants,
        ...junctionLocants,
        ...assembly.indicated,
        ...(assembly.hydro ?? [])
      ])
    )
      continue;
    const prefix = ringAssemblyPrefix(assembly, attachment, prefixes);
    if (prefix) return prefix;
  }
  return null;
}
/* The multiplying prefixes with their counts, longest first. */
export const MULTIPLIER_COUNTS = Object.freeze(
    Object.fromEntries(
      [...Object.entries(IUPAC_MULTIPLIERS), ...Object.entries(IUPAC_COMPLEX_MULTIPLIERS)].map(
        ([count, prefix]) => [prefix, +count]
      )
    )
  ),
  MULTIPLIERS_BY_LENGTH = Object.freeze(Object.keys(MULTIPLIER_COUNTS).sort((a, b) => b.length - a.length));
/* An enclosed prefix stands in the run as two private-use characters, so it is a single word. */
const ENCLOSED_TOKEN = '\uE000',
  ENCLOSED_TOKEN_INDEX = 0xe100;
/* The locants of a prefix: numerals, with the letter of a fusion atom (4a-metil, P-25.3.1.3) or
   of an interior atom (3a¹-metil, P-25.3.3.3), and primed when allowed. Which locants the parent
   has is checked when the name is assembled. A letter belongs to a locant only before a
   superscript, a comma, a prime or a hyphen. */
// A number with a superscript alone is an interior atom next to a fusion heteroatom (8¹) or a
// composite locant of a ring assembly (2⁵, P-28.3.1).
const PREFIX_LOCANT = `\\d+(?:[a-n](?:[${SUPERSCRIPT_DIGITS}]+|(?=[,′-]))|[${SUPERSCRIPT_DIGITS}]+)?`;
const PREFIX_LOCANTS = new RegExp(`^${PREFIX_LOCANT}(?:,${PREFIX_LOCANT})*`),
  // Primed locants: the primes after the number (4′a, 1′′) or after a letter (4a′), up to MAX_PRIMES.
  PRIMED_PREFIX_LOCANT = `\\d+(?:′{1,${MAX_PRIMES}}[a-n](?:[${SUPERSCRIPT_DIGITS}]+|(?=[,′-]))|[${SUPERSCRIPT_DIGITS}]+|(?:[a-n](?:[${SUPERSCRIPT_DIGITS}]+|(?=[,′-])))?′{0,${MAX_PRIMES}})`,
  PRIMED_PREFIX_LOCANTS = new RegExp(`^${PRIMED_PREFIX_LOCANT}(?:,${PRIMED_PREFIX_LOCANT})*`);
/* P-14.2.2: without locants, "tridecil" is the alkyl group of 13 carbon atoms; three decyl groups are
   "tris(decil)". */
function isLongAlkyl(name, parseName) {
  return isLongAlkylPrefix(name && readPrefixTree(name, parseName));
}
export function isLongAlkylPrefix(prefix) {
  return Boolean(prefix) && prefix.kind === 'alkyl' && prefix.length > 12 && !prefix.prefixes?.length;
}
/* Reads a run of substituent prefixes with their locants and multiplying prefixes: [{loc, prefix}], prefix trees
   (name-tree.js); null if the text is not such a run. Prefixes without locants are accepted when `allowUnlocated`,
   primed locants (4′) when `allowPrimed` (a ring assembly parent, P-28.2.1). */
export function parsePrefixNames(raw, parseName, allowUnlocated = false, allowPrimed = false) {
  let source = normalizeEnclosingMarks(raw);
  const complexNames = new Map();
  // Each enclosed prefix is replaced by a token so that the rest is read as a flat sequence.
  for (let start = 0; start < source.length; start++)
    if (source[start] === '(') {
      let depth = 0,
        end = start;
      for (; end < source.length; end++) {
        if (source[end] === '(') depth++;
        else if (source[end] === ')' && !--depth) break;
      }
      if (end >= source.length) return null;
      const name = recognizedPrefixName(source.slice(start + 1, end), parseName);
      if (!name) continue;
      const token = ENCLOSED_TOKEN + String.fromCharCode(ENCLOSED_TOKEN_INDEX + complexNames.size);
      complexNames.set(token, name);
      source = source.slice(0, start) + token + source.slice(end + 1);
      start += token.length - 1;
    }
  const s = source.trim();
  if (!s) return [];
  let depth = 0;
  for (const ch of s) {
    if (ch === '(') {
      if (depth) return null;
      depth++;
    } else if (ch === ')') {
      if (!depth) return null;
      depth--;
    }
  }
  if (depth) return null;
  // The prefix spelled at `at`: the longest enclosed token, known spelling (kept without hyphens)
  // or word the prefix grammar reads. A prefix ends in a letter; it contains locants only when it
  // is enclosed (P-16.5.1.2), but unenclosed forms such as propan-2-il are still read.
  const prefixAt = at => {
    const run = /^[a-z′\uE000-\uF8FF\d,-]+/.exec(s.slice(at))?.[0] || '';
    for (let end = run.length; end > 0; end--) {
      if (!/[a-z′\uE000-\uF8FF]/.test(run[end - 1])) continue;
      const word = run.slice(0, end),
        name =
          complexNames.get(word) ||
          IUPAC_PREFIXES[word.replace(/-/g, '')] ||
          (readPrefixTree(word, parseName) && word);
      if (name) return { word, name };
    }
    return null;
  };
  const out = [];
  let at = 0,
    unlocated = 0;
  while (at < s.length) {
    if (s[at] === '-') {
      at++;
      continue;
    }
    const locantText = (allowPrimed ? PRIMED_PREFIX_LOCANTS : PREFIX_LOCANTS).exec(s.slice(at))?.[0] || '';
    if (!locantText && !allowUnlocated) return null;
    at += locantText.length;
    if (locantText && s[at] === '-') at++;
    // A multiplier is read when a prefix follows it and the locants agree; otherwise the letters
    // belong to the prefix ("tridecil" is tri + decil or one prefix, by its number of locants).
    let reading = null;
    const multipliers = [...MULTIPLIERS_BY_LENGTH.filter(m => s.startsWith(m, at)), ''];
    if (!locantText) {
      // P-16.3.6: "dissulfanil" is -SSH; two -SH groups are bis(sulfanil).
      const whole = prefixAt(at)?.name;
      if (isLongAlkyl(whole, parseName) || isPlainHeteroChainyl(whole, parseName)) multipliers.unshift('');
    }
    for (const multiplier of multipliers) {
      let cursor = at + multiplier.length;
      const opened = s[cursor] === '(';
      if (opened) cursor++;
      const prefix = prefixAt(cursor);
      if (!prefix) continue;
      const expected = multiplier ? MULTIPLIER_COUNTS[multiplier] : 1;
      if (locantText && locantText.split(',').length !== expected) continue;
      cursor += prefix.word.length;
      if (opened && s[cursor] === ')') cursor++;
      reading = { expected, name: prefix.name, end: cursor };
      break;
    }
    if (!reading) return null;
    const prefix = readPrefixTree(reading.name, parseName),
      locs = locantText ? locantText.split(',').map(readLocant) : Array(reading.expected).fill(1);
    if (!prefix || locs.some(x => !(x >= 1))) return null;
    if (!locantText) unlocated++;
    for (const loc of locs) out.push(locantText ? { loc, prefix } : { loc, prefix, unlocated: true });
    at = reading.end;
  }
  if (unlocated && !allowUnlocated) return null;
  Object.defineProperty(out, 'hasUnlocated', { value: unlocated > 0 });
  return out;
}
