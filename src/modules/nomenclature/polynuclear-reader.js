import { CHALCOGENS } from '../elements.js';
import { HALIDE_STRUCTURES } from './acyl-halide-groups.js';
import {
  addNameAtom,
  addNameBond,
  addPrefix,
  beginOrganyls,
  completePrefixStereodescriptors,
  validateNamedGraph
} from './graph-builder.js';
import { IUPAC_MULTIPLIERS, nitrogenLocant, readSuperscript, unenclose } from './lexicon.js';
import { readNitrogenPrefixes, readOrganylWord } from './located-prefixes.js';
import { functionalName } from './name-composition.js';
import { CYANATE_STRUCTURES, isHydroxyl } from './oxoacid-centers.js';
import { normalizedOxoacidText, readClassGroups } from './oxoacid-reader.js';
import { GROUP_LETTERS, groupOfLetters, isPeroxyPair } from './peroxy-groups.js';
import {
  MOST_CENTERS,
  POLYACIDS,
  centerLocant,
  groupPlaces,
  linkLocant,
  polyacidWord
} from './polynuclear-centers.js';
import { readReplacements } from './polynuclear-names.js';
import { placementOf } from './polynuclear-placements.js';
import { parsePrefixNames } from './prefixes.js';
/* P-67.2: name reader of the acids of several central atoms (polynuclear-oxoacids.js), their esters, anions, halides,
   amides and hydrazides. */
const SUPERSCRIPT = '[⁰¹²³⁴⁵⁶⁷⁸⁹]*',
  LETTERS = `(?:${GROUP_LETTERS})${SUPERSCRIPT}(?:,(?:${GROUP_LETTERS})${SUPERSCRIPT})*`,
  ACID_NAME = new RegExp(`^(?:(${LETTERS})-)?[áa]cido\\s+(\\S+)$`, 'i'),
  ANION_NAME = /^(\S+[ai]to[)\]}]*)(?:\s+de\s+(\S.*))?$/i,
  ORGANYL = new RegExp(`^(?:(${LETTERS})-)?(.+)$`, 'i'),
  HYDROGENS = new RegExp(
    `^(?:(\\d+(?:,\\d+)*)-)?(${Object.values(IUPAC_MULTIPLIERS)
      .sort((a, b) => b.length - a.length)
      .join('|')})?-?hidrogeno(.+)$`
  );
/* The last word of these names, by the longest first: {polyacid, count, isAnion}. */
const ENDINGS = POLYACIDS.flatMap(polyacid =>
  Array.from({ length: polyacid.hypo ? 1 : MOST_CENTERS - 1 }, (_, k) => k + 2).flatMap(count => [
    { polyacid, count, isAnion: false, word: polyacidWord(polyacid, count, polyacid.stem) },
    { polyacid, count, isAnion: true, word: polyacidWord(polyacid, count, polyacid.anion) }
  ])
).sort((a, b) => b.word.length - a.word.length);
/* Reads a name of this family; undefined for another name, null when it does not tell one structure. */
export function readPolynuclearOxoacid(source, parseName) {
  const text = source.trim(),
    acid = ACID_NAME.exec(text);
  if (acid) {
    const parts = readWord(normalizedOxoacidText(acid[2]), false);
    if (!parts) return undefined;
    const isUntold = !acid[1] && parts.replaced.some(({ loc }) => loc === null);
    return build({ ...parts, letters: isUntold ? null : readLetters(acid[1]) }, parseName);
  }
  const normalized = normalizedOxoacidText(text),
    [, classWords, adjective] = /^((?:\S+ e )?\S+) (\S+)$/.exec(normalized) ?? [],
    classes = classWords && readClasses(classWords);
  if (classes) {
    const parts =
      readWord(adjective, false) ??
      readWord(
        adjective.replace(/(?:a|(?<=o)s)$/, end => (end === 'a' ? 'o' : '')),
        false
      );
    return parts && build({ ...parts, classes, derivative: true }, parseName);
  }
  const [, anion, others] = ANION_NAME.exec(text) ?? [];
  if (!anion) return undefined;
  const [, locants, multiplier, rest] = HYDROGENS.exec(normalizedOxoacidText(anion)) ?? [],
    parts = readWord(rest ? unenclose(rest) : normalizedOxoacidText(anion), true);
  if (!parts) return undefined;
  const count = rest ? countOf(multiplier) : 0,
    cited = locants?.split(',').map(Number),
    hydrogens = Array.from({ length: count }, (_, k) => ({ loc: cited?.[k] ?? null }));
  if (cited && (cited.length !== count || !others)) return null;
  if (!others) return build({ ...parts, hydrogens, charged: true }, parseName);
  const organyls = readOrganyls(others, parseName);
  return organyls && build({ ...parts, hydrogens, organyls }, parseName);
}
const countOf = multiplier =>
  multiplier
    ? Number(Object.keys(IUPAC_MULTIPLIERS).find(count => IUPAC_MULTIPLIERS[count] === multiplier))
    : 1;
/* {polyacid, count, replaced, prefixText} of an adjective or the name of an anion; undefined for another word. */
function readWord(text, isAnion) {
  const ending = ENDINGS.find(entry => entry.isAnion === isAnion && text.endsWith(entry.word));
  if (!ending) return undefined;
  const { polyacid, count, word } = ending,
    read = readReplacements(text.slice(0, -word.length));
  return read ? { polyacid, count, replaced: read.replaced, prefixText: read.rest } : undefined;
}
const readLetters = text => text?.split(',').map(readLetter) ?? [];
function readLetter(text) {
  const [, letters, at] = new RegExp(`^(${GROUP_LETTERS})(${SUPERSCRIPT})$`, 'i').exec(text);
  return { key: groupOfLetters(letters), loc: at ? readSuperscript(at) : null };
}
/* The class words of a halide, an amide or a hydrazide, each with its locants: [[{key, loc}]], or null. */
function readClasses(text) {
  const words = text.split(' e ').map(word => {
    const [, locants, own] = /^(?:(\d+(?:,\d+)*)-)?(.+)$/.exec(word),
      keys = readClassGroups(own)?.[0],
      cited = locants?.split(',').map(Number);
    return keys && (!cited || cited.length === keys.length)
      ? keys.map((key, k) => ({ key, loc: cited?.[k] ?? null }))
      : null;
  });
  return words.every(Boolean) ? words : null;
}
/* The organyl groups of an ester: [{prefix, on, key, loc}], or null. */
function readOrganyls(text, parseName) {
  const organyls = [];
  for (const cited of text.trim().split(/,\s+|\s+e\s+/)) {
    const [, letters, word] = ORGANYL.exec(cited),
      bearers = letters ? readLetters(letters) : null,
      read = readOrganylWord(normalizedOxoacidText(word), parseName);
    if (!read || (bearers && bearers.length !== read.length)) return null;
    organyls.push(
      ...read.map(({ prefix, loc }, k) => ({
        ...{ prefix, on: prefix.text },
        key: bearers?.[k].key ?? null,
        loc: bearers ? bearers[k].loc : loc
      }))
    );
  }
  return organyls;
}
/* The structure of the parts of a name. */
function build(parts, parseName) {
  const { polyacid, count, replaced, prefixText, classes = [], organyls = [], hydrogens = [] } = parts,
    places = Array.from({ length: count }, (_, k) => groupPlaces(polyacid, count, k)),
    acidic =
      places.reduce((sum, own) => sum + own, 0) - replaced.filter(({ key }) => !isReplacement(key)).length,
    charged = parts.charged ?? (organyls.length > 0 && organyls.length + hydrogens.length < acidic),
    structure = placementOf({
      ...{
        polyacid,
        count,
        organyls,
        hydrogens,
        charged,
        letters: parts.letters,
        derivative: parts.derivative
      },
      replaced: [...replaced, ...classes.flat()]
    });
  if (!structure) return null;
  const graph = { atoms: [], bonds: [] },
    bearers = [],
    groupAtoms = [],
    numbered = new Map(),
    nitrogens = new Map(),
    { hypo, acid } = polyacid,
    centers = structure.centers.map(() => addNameAtom(graph, acid.element));
  structure.centers.forEach(({ doubles, groups }, k) => {
    const center = centers[k],
      loc = centerLocant(hypo, k),
      amides = [],
      imides = [];
    numbered.set(loc, center);
    for (const key of doubles) {
      const atom = addNameAtom(graph, CHALCOGENS.includes(key) ? key : 'N');
      addNameBond(graph, center, atom, 2);
      if (key === 'imide') imides.push(atom);
      if (key === 'hydrazone') addNameBond(graph, atom, addNameAtom(graph, 'N'));
    }
    for (const { key, on } of groups) {
      const own = addGroup(center, key);
      groupAtoms.push({ key, loc, atoms: own });
      if (key === 'amide') amides.push(own[0]);
      if (on === '-') graph.atoms[own.at(-1)].q = -1;
      else if (on && on !== 'H') bearers.push({ atom: own.at(-1), on });
    }
    [...amides, ...imides].forEach((atom, primes) => nitrogens.set(nitrogenLocant(loc, primes), atom));
  });
  centers.slice(1).forEach((center, k) => {
    if (hypo) return addNameBond(graph, centers[k], center);
    const key = structure.links[k],
      own = addGroup(centers[k], key === 'imide' ? 'amide' : key);
    addNameBond(graph, own.at(-1), center);
    if (key === 'imide') numbered.set(linkLocant(k), own[0]);
  });
  if (prefixText && !attachSubstituents()) return null;
  beginOrganyls(graph);
  for (const { prefix, on } of organyls) {
    const at = bearers.findIndex(bearer => bearer.on === on);
    addPrefix(graph, bearers.splice(at, 1)[0].atom, prefix, parseName);
  }
  return functionalName(
    completePrefixStereodescriptors(validateNamedGraph(graph)),
    classes.map(word =>
      word.flatMap(({ key, loc }) => {
        const at = groupAtoms.findIndex(group => group.key === key && (loc === null || group.loc === loc));
        return groupAtoms.splice(at, 1)[0].atoms;
      })
    )
  );

  /* The atoms of a group on a central atom, the last one being that which bears an organyl group. */
  function addGroup(center, key) {
    const own = [],
      structureOf = CYANATE_STRUCTURES[key] ?? HALIDE_STRUCTURES[key],
      add = (element, at, order = 1, q = 0) => {
        const atom = addNameAtom(graph, element);
        graph.atoms[atom].q = q;
        addNameBond(graph, at, atom, order);
        own.push(atom);
      };
    if (structureOf)
      for (const [element, at, order, q] of structureOf) add(element, at < 0 ? center : own[at], order, q);
    else
      for (const element of key === 'amide' ? ['N'] : key === 'hydrazide' ? ['N', 'N'] : key.split('-'))
        add(element, own.at(-1) ?? center);
    return own;
  }
  /* The prefixes on the central atoms and on the nitrogen atoms; without locants, on every place of these. */
  function attachSubstituents() {
    const extracted = readNitrogenPrefixes(prefixText, parseName),
      read = extracted && (extracted.rest ? parsePrefixNames(extracted.rest, parseName, true) : []);
    if (!read) return false;
    const unlocated = read.filter(item => item.unlocated);
    if (unlocated.length) {
      const everywhere = [...nitrogens.values()].flatMap(atom =>
        graph.bonds.some(({ a, b, o }) => o === 2 && (a === atom || b === atom)) ? [atom] : [atom, atom]
      );
      if (read.length !== everywhere.length || unlocated.length !== read.length || extracted.nitrogen.length)
        return false;
      read.forEach(({ prefix }, k) => addPrefix(graph, everywhere[k], prefix, parseName));
      return true;
    }
    for (const [list, atomOf] of [
      [read, numbered],
      [extracted.nitrogen, nitrogens]
    ])
      for (const { loc, prefix } of list) {
        if (!atomOf.has(loc)) return false;
        addPrefix(graph, atomOf.get(loc), prefix, parseName);
      }
    return true;
  }
}
/* Whether a replacement prefix leaves the number of acid groups as it is. */
const isReplacement = key =>
  isHydroxyl({ key }) || isPeroxyPair(key) || key === 'imide' || key === 'hydrazone';
