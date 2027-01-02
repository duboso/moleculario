import { assignChalcogens } from './replacement-infixes.js';
import { norm } from '../constants.js';
import { CHALCOGENS, HALOGENS } from '../elements.js';
import { HALIDE_STRUCTURES, HALIDE_WORDS } from './acyl-halide-groups.js';
import {
  addNameAtom,
  addNameBond,
  addPrefix,
  beginOrganyls,
  completePrefixStereodescriptors,
  setBondingNumber,
  validateNamedGraph
} from './graph-builder.js';
import { internalSpelling, nitrogenLocant, normalizeEnclosingMarks, unenclose } from './lexicon.js';
import { readEsterWords, readNitrogenPrefixes } from './located-prefixes.js';
import { functionalName } from './name-composition.js';
import { IUPAC_MULTIPLIERS } from './lexicon.js';
import { CYANATE_STRUCTURES } from './oxoacid-centers.js';
import {
  ACYL_STEMS,
  SULFAMIC,
  hydrazideLocant,
  oxoacidOfAnion,
  readAdjective,
  takesPrefixes
} from './oxoacid-names.js';
import { GROUP_LETTERS, groupOfLetters, isPeroxyPair } from './peroxy-groups.js';
import { parsePrefixNames } from './prefixes.js';
import { protectStereodescriptors } from './stereodescriptors.js';
/* P-67.1: name reader of the mononuclear acids of the elements other than carbon (oxoacids.js), their esters, anions,
   halides, amides and hydrazides. */
const PSEUDOHALIDES = Object.keys(HALIDE_WORDS).filter(key => !HALOGENS.includes(key));
const CLASS_WORD =
  '(?:' +
  Object.values(IUPAC_MULTIPLIERS).join('|') +
  ')?(?:amida|hidrazida|' +
  Object.values(HALIDE_WORDS).join('|') +
  ')';
const DERIVATIVE = new RegExp(`^(${CLASS_WORD}(?: e ${CLASS_WORD})?) (?:de )?(\\S+)$`);
const ACID_WORDS = new RegExp(
  `^(?:((?:${GROUP_LETTERS})(?:,(?:${GROUP_LETTERS}))*)-)?[áa]cido\\s+(\\S+)$`,
  'i'
);
/* Reads a name of this family; undefined for another name. */
export function readOxoacidName(source, parseName) {
  const text = source.trim();
  const acid = ACID_WORDS.exec(text);
  if (acid)
    return build(
      normalizedOxoacidText(acid[2]),
      {
        kind: 'acid',
        letters: acid[1]?.split(',').map(groupOfLetters)
      },
      parseName
    );
  const nitramide = /^(\S*)nitramida$/.exec(normalizedOxoacidText(text));
  if (nitramide)
    return build(nitramide[1] + 'nitrico', { kind: 'derivative', replaced: ['amide'] }, parseName);
  const derivative = DERIVATIVE.exec(normalizedOxoacidText(text));
  if (derivative) return readDerivative(derivative[1], derivative[2], parseName);
  const [, anion, others] = /^(\S+[ai]to[)\]}]*)(\s+de\s+\S.*)?$/i.exec(text) ?? [],
    { acidText, hydrogens } = anion ? acidOfHydrogenAnion(normalizedOxoacidText(anion)) : {};
  if (!anion || !readAdjective(acidText)) return undefined;
  if (!others) return build(acidText, { kind: 'anion', hydrogens }, parseName);
  const ester = readEsterWords(text, parseName);
  return ester && build(acidText, { kind: 'ester', hydrogens, organyls: ester.organyls }, parseName);
}
export const normalizedOxoacidText = text =>
  normalizeEnclosingMarks(internalSpelling(norm(protectStereodescriptors(text))));
/* The groups of each class word of a halide, an amide or a hydrazide: [[key…]], or null. */
export function readClassGroups(classWords) {
  const words = classWords.split(' e ').map(word => {
    for (const [count, multiplier] of [[1, ''], ...Object.entries(IUPAC_MULTIPLIERS)])
      for (const key of ['amide', 'hydrazide', ...HALOGENS, ...PSEUDOHALIDES])
        if (word === multiplier + classWordOf(key)) return Array(+count).fill(key);
    return null;
  });
  return words.every(Boolean) ? words : null;
}
const classWordOf = key => ({ amide: 'amida', hydrazide: 'hidrazida' })[key] ?? HALIDE_WORDS[key];
/* The class words of one of `count` acids alike, from those of all of them (tetracloreto: dicloreto); null for another
   text. */
export function readClassWords(text, count) {
  const words = readClassGroups(text)?.map(keys => [classWordOf(keys[0]), keys.length / count]);
  if (!words?.every(([, each]) => Number.isInteger(each))) return null;
  return words.map(([word, each]) => (each > 1 ? IUPAC_MULTIPLIERS[each] : '') + word).join(' e ');
}
function readDerivative(classWords, body, parseName) {
  const words = readClassGroups(classWords);
  if (!words) return undefined;
  const acyl = /^(.*?)(fosforil|sulfuril|selenonil|teluronil|sulfamoil)a$/.exec(body);
  if (acyl) {
    const stem = Object.keys(ACYL_STEMS).find(key => ACYL_STEMS[key] === acyl[2]) ?? SULFAMIC.stem;
    return build(acyl[1] + stem + 'ico', { kind: 'derivative', replaced: words.flat(), words }, parseName);
  }
  return build(
    body.replace(/(?:as?|(?<=[cs]o)s)$/, end => (end[0] === 'a' ? 'o' : '')),
    { kind: 'derivative', replaced: words.flat(), words },
    parseName
  );
}
/* The acid of an anion name and the hydrogen atoms cited before it (di-hidrogenofosfato). */
function acidOfHydrogenAnion(text) {
  const [, multiplier, rest] = /^(di|tri)?-?hidrogeno(.+)$/.exec(text) ?? [];
  return {
    acidText: oxoacidOfAnion(rest ? unenclose(rest) : text),
    hydrogens: rest ? ({ di: 2, tri: 3 }[multiplier] ?? 1) : 0
  };
}
/* The structure of an adjective: its acid with the infixes, the groups `replaced` of a class word, the
   organyl groups of an ester or the letters of its -OH groups; `words`, the groups of each class word. */
function build(
  text,
  { kind, letters = null, replaced = [], words = [], organyls = [], hydrogens = 0 },
  parseName
) {
  const parts = readAdjective(text);
  if (!parts) return undefined;
  // Read by the substitutive rules, as they are named (phosphorus-acids.js).
  const isIon = kind === 'anion' || (kind === 'ester' && organyls.length + hydrogens < parts.acid.groups);
  if (
    parts.acid.element === 'P' &&
    parts.acid.doubles &&
    !parts.infixes.length &&
    kind !== 'derivative' &&
    !isIon &&
    !(kind === 'ester' && hydrogens && parts.prefixText)
  )
    return undefined;
  const { acid } = parts,
    keys = parts.infixes.slice(),
    doubles = [],
    groups = [...replaced];
  for (const key of keys.filter(key => !CHALCOGENS.includes(key) && !isPeroxyPair(key)))
    (['imide', 'hydrazone', 'nitride'].includes(key) ? doubles : groups).push(key);
  // P-67.1.2.3.2: ≡N is in place of both =O and -OH.
  const places = acid.groups - groups.length - doubles.filter(key => key === 'nitride').length,
    told =
      (kind === 'derivative' ? places === 0 : places > 0) &&
      assignChalcogens(
        keys.filter(key => CHALCOGENS.includes(key) || isPeroxyPair(key)),
        {
          ...{ places, doubles: acid.doubles - doubles.length },
          cited: letters ?? organyls.map(({ atom }) => atom).filter(Boolean),
          isIon: isIon && !hydrogens
        }
      );
  if (!told || (takesPrefixes(acid.stem) && told.atDoubles.some(key => key !== 'O'))) return null;
  const { bearers, atDoubles } = told;
  doubles.push(...atDoubles);
  const graph = { atoms: [], bonds: [] },
    center = addNameAtom(graph, acid.element),
    amides = [],
    imides = [],
    hydrazides = [],
    groupAtoms = [],
    free = [];
  // The amides of the class word take the first locants, with those of the infixes.
  for (const key of groups) {
    const first = graph.atoms.length;
    if (key === 'amide' || key === 'hydrazide') {
      const nitrogen = addNameAtom(graph, 'N');
      addNameBond(graph, center, nitrogen);
      if (key === 'amide') amides.push(nitrogen);
      else {
        hydrazides.push([nitrogen, addNameAtom(graph, 'N')]);
        addNameBond(graph, ...hydrazides.at(-1));
      }
    } else addHalide(key);
    groupAtoms.push(graph.atoms.slice(first).map((_, k) => first + k));
  }
  for (const key of doubles) {
    const nitrogenous = ['imide', 'hydrazone', 'nitride'].includes(key);
    // Nitric acid has its N⁺ and O⁻ form, and the aci-nitro compounds.
    if (
      acid.element === 'N' &&
      (acid.doubles === 2 || acid.hydrogens) &&
      doubles.indexOf(key) >= 0 &&
      graph.atoms[center].q !== 1
    ) {
      graph.atoms[center].q = 1;
      const oxide = addNameAtom(graph, 'O');
      graph.atoms[oxide].q = -1;
      addNameBond(graph, center, oxide);
      continue;
    }
    const atom = addNameAtom(graph, nitrogenous ? 'N' : key);
    addNameBond(graph, center, atom, key === 'nitride' ? 3 : 2);
    if (key === 'imide') imides.push(atom);
    if (key === 'hydrazone') addNameBond(graph, atom, addNameAtom(graph, 'N'));
  }
  for (const key of bearers) {
    let bearer = center;
    for (const element of key.split('-')) {
      const atom = addNameAtom(graph, element);
      addNameBond(graph, bearer, atom);
      bearer = atom;
    }
    free.push({ atom: bearer, key });
  }
  // P-67.1.1.1: the =O groups of the halogen acids are beyond the usual bonds of the halogen atom.
  if (HALOGENS.includes(acid.element) && acid.doubles) setBondingNumber(graph, center, 2 * acid.doubles + 1);
  if (!attachPrefixes()) return null;
  if (kind === 'ester' && organyls.length + hydrogens > free.length) return null;
  beginOrganyls(graph);
  for (const { prefix, atom } of organyls) {
    const at = free.findIndex(({ key }) => !atom || key === atom);
    if (at < 0) return null;
    addPrefix(graph, free[at].atom, prefix, parseName);
    free.splice(at, 1);
  }
  if (kind === 'ester' || kind === 'anion')
    for (const { atom } of free.slice(hydrogens)) graph.atoms[atom].q = -1;
  if (kind === 'anion' && free.length <= hydrogens) return null;
  return functionalName(
    completePrefixStereodescriptors(validateNamedGraph(graph)),
    words.map(word => groupAtoms.splice(0, word.length).flat())
  );

  function addHalide(key) {
    const own = [];
    for (const [element, at, order, q = 0] of CYANATE_STRUCTURES[key] ?? HALIDE_STRUCTURES[key]) {
      const atom = addNameAtom(graph, element);
      graph.atoms[atom].q = q;
      addNameBond(graph, at < 0 ? center : own[at], atom, order);
      own.push(atom);
    }
  }
  function attachPrefixes() {
    if (!parts.prefixText) return true;
    const symbol = acid.element.toLowerCase(),
      // The locant of the central atom is read as 1, or as one that no nitrogen atom of a hydrazide has.
      central = hydrazides.length ? 3 : 1,
      located = !acid.hydrogens
        ? parts.prefixText
        : parts.prefixText.replace(
            new RegExp(`(^|[-,])${symbol}(?=[-,])`, 'g'),
            (match, before, at, whole) => (depthAt(whole, at) ? match : before + central)
          ),
      extracted = readNitrogenPrefixes(located, parseName);
    if (!extracted) return false;
    if (hydrazides.length) return attachWithHydrazides(extracted);
    const read = extracted.rest ? parsePrefixNames(extracted.rest, parseName, true) : [],
      nitrogens = [...amides, ...imides];
    if (!read) return false;
    for (const { loc, prefix } of extracted.nitrogen) {
      const k = nitrogens.findIndex((_, place) => nitrogenLocant(null, place) === loc);
      if (k < 0) return false;
      addPrefix(graph, nitrogens[k], prefix, parseName);
    }
    if (acid.hydrogens) {
      for (const { prefix } of read) addPrefix(graph, center, prefix, parseName);
      return read.length <= acid.hydrogens;
    }
    if (!read.length) return true;
    if (acid.element === 'N' || HALOGENS.includes(acid.element)) {
      for (const { prefix } of read) addPrefix(graph, amides[0], prefix, parseName);
      return amides.length === 1 && read.length <= 2 && !extracted.nitrogen.length;
    }
    // Every place on the nitrogen atoms has the same group, cited without locants.
    const places = [...amides, ...amides, ...imides];
    if (read.length !== places.length || nitrogens.length < 2 || extracted.nitrogen.length) return false;
    read.forEach(({ prefix }, k) => addPrefix(graph, places[k], prefix, parseName));
    return true;

    /* The prefixes of a name with hydrazides: located on their nitrogen atoms, on the central atom or on the nitrogen
       atoms of the amides, or without locants on the central atom. */
    function attachWithHydrazides({ rest, nitrogen }) {
      const read = rest ? parsePrefixNames(rest, parseName, true, true) : [],
        places = new Map([[central, center]]);
      if (!read) return false;
      if (acid.element === 'N')
        hydrazides[0].forEach((atom, end) => places.set(hydrazideLocant(acid, 0, end), atom));
      else
        hydrazides.forEach((ends, k) =>
          ends.forEach((atom, end) => places.set(hydrazideLocant(acid, k, end), atom))
        );
      [...amides, ...imides].forEach((atom, k) => places.set(nitrogenLocant(null, k), atom));
      const own = [
        ...read.map(({ loc, prefix, unlocated }) => ({ prefix, atom: unlocated ? center : places.get(loc) })),
        ...nitrogen.map(({ loc, prefix }) => ({ prefix, atom: places.get(loc) }))
      ];
      if (own.some(({ atom }) => atom === undefined)) return false;
      for (const { atom, prefix } of own) addPrefix(graph, atom, prefix, parseName);
      return own.filter(({ atom }) => atom === center).length <= acid.hydrogens;
    }
  }
}
const depthAt = (text, at) =>
  (text.slice(0, at).match(/[([{]/g) ?? []).length - (text.slice(0, at).match(/[)\]}]/g) ?? []).length;
