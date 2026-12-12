/* Grammar of the parent hydride and suffix of a substitutive name (P-31.1.4.2.4, P-33), read on
   the internal spelling (normalized, English translated):

     name          = prefixes hydride
     hydride       = retained                       benzoic acid, phenol, aniline… (P-34, P-6x)
                   | stem ending
     stem          = "ciclo"? alkane-stem           met, et, prop… (P-21.2, P-22.2.1)
                   | named-stem                     benzen (P-22.1.1), oxan, piperidin… (P-22.2):
                                                    their hydrogenation state is part of the name
     ending        = unsaturation? linking suffix?  (no unsaturation after a named stem)
     unsaturation  = "an"                                               saturated
                   | "a"? "-" locants "-" multiplier? "en"
                         ("-" locants "-" multiplier? "in")?            but-2-en, buta-1,3-dien
                   | "a"? "-" locants "-" multiplier? "in"              but-1-in
                   | multiplier? ("en" | "in")                          eten, propin: locant implied
     linking       = the final vowel of the hydride name ("o", or "a" in piperidina), kept before
                     a suffix beginning with a consonant and at the end of the name, elided
                     before one beginning with a vowel (propan-2-ol, propanodial, oxano-3,4-diol)
     suffix        = ("-" locants "-")? suffix-spelling                 (IUPAC_SUFFIX_BY_KIND)

   A locant may be left out only where it is implied (P-14.3.4, P-31.1.4.2.4): a chain-end suffix
   sits at locant 1 (two of them at both ends), a suffix on a parent whose positions are all
   equivalent at locant 1, the ketone of propanone and butanone at 2, the lone multiple bond of
   ethene, propene, ethyne, propyne and of a monocycle at 1.

   A hydride is {length, cyclic, aromatic, namedSaturation?, finalVowel?, positionsEquivalent?}:
   namedSaturation marks a stem whose name fixes its hydrogenation (benzene, heterocycles),
   finalVowel defaults to "o", and positionsEquivalent (whether every position may take locant 1)
   is computed from the carbon skeleton unless the hydride states it.

   A substituent group named from a chain (P-29.2, P-32.1) ends instead in the free-valence
   suffix "il":

     substituent-ending = "il"                                    propil: valence at the chain end
                        | unsaturation "-" locant "-il"           propan-2-il, prop-2-en-1-il
                        | unsaturation "il"                       etenil, etinil: every locant
                                                                  implied (P-31.1.4.2.4)

   The result is the parent part of a name description (see describeSubstitutiveName):
   {kind, doubles, triples, locants}. */
import {
  IUPAC_MULTIPLIERS,
  IUPAC_ROOTS,
  LOCANT_PATTERN,
  PRIMED_LOCANT_OFFSET,
  readBondLocant,
  readLocant
} from './lexicon.js';
import { parentIsVertexTransitive } from './numbering.js';
import {
  HYDRO_PREFIXES,
  readHeteromonocycleHydrides,
  readHydroLocants,
  ringDoubleLocants
} from './heteromonocycles.js';
import { readFusedHydrides, readFusedHydrogenation } from './fused-rings.js';
import { readNamedRingSystems } from './ring-system-hydrides.js';
import {
  IUPAC_RETAINED_BENZENE_PARENTS,
  IUPAC_SUFFIX_BY_KIND,
  IUPAC_SUFFIX_FORMS,
  IUPAC_SUFFIX_STRUCTURES,
  suffixForm,
  suffixNeedsLinkingVowel
} from './suffixes.js';

const BENZENE = Object.freeze({ length: 6, cyclic: true, aromatic: true, namedSaturation: true });
/* Parent hydride stems: [spelling, hydride]. */
export const IUPAC_HYDRIDE_STEMS = Object.freeze(
  [
    ...IUPAC_ROOTS.flatMap(([root, length]) => [
      [root, { length, cyclic: false, aromatic: false }],
      ...(length >= 3 ? [['ciclo' + root, { length, cyclic: true, aromatic: false }]] : [])
    ]),
    ['benzen', BENZENE]
  ].sort((a, b) => b[0].length - a[0].length)
);
/* Retained parents named with their principal group (P-34, P-65.1.1.1…):
   [spelling, hydride, parent, retained]; `retained` is the retainedChain entry of a chain parent,
   telling the substitution it admits (suffixes.js). */
const RETAINED_PARENTS = Object.freeze([
  ...Object.entries(IUPAC_SUFFIX_FORMS).flatMap(([kind, form]) =>
    (form.retainedChain || []).map(retained => [
      retained.name,
      { length: retained.length, cyclic: false, aromatic: false },
      {
        kind,
        doubles: [],
        triples: [],
        locants: retained.count === 2 ? [1, retained.length] : [1]
      },
      retained
    ])
  ),
  ...Object.entries(IUPAC_RETAINED_BENZENE_PARENTS).map(([kind, spelling]) => [
    spelling,
    BENZENE,
    { kind, doubles: [], triples: [], locants: [1] }
  ]),
  // P-66.3.1.1: acetohydrazide.
  [
    'acetohidrazida',
    { length: 1, cyclic: false, aromatic: false },
    { kind: 'hydrazide', doubles: [], triples: [], locants: [1] }
  ]
]);

// A locant may carry the letter of a fusion atom (4a, P-25.3.1.3) and the superscript of an
// interior one (3a¹, P-25.3.3.3).
const LOCANTS = `${LOCANT_PATTERN}(?:,${LOCANT_PATTERN})*`;
const MULTIPLIER_COUNTS = Object.freeze(
  Object.fromEntries(Object.entries(IUPAC_MULTIPLIERS).map(([count, multiplier]) => [multiplier, +count]))
);
const MULTIPLIER =
  '(?:' +
  Object.keys(MULTIPLIER_COUNTS)
    .sort((a, b) => b.length - a.length)
    .join('|') +
  ')';
// A bond locant may be compound in a ring system (P-31.1.4.2.4: oct-1(8)-eno).
const BOND_LOCANTS = '\\d+(?:\\(\\d+\\))?(?:,\\d+(?:\\(\\d+\\))?)*';
const LOCATED_UNSATURATION = new RegExp(
  `^a?-(${BOND_LOCANTS})-(${MULTIPLIER})?(en|in)(?:-(${BOND_LOCANTS})-(${MULTIPLIER})?in)?`
);
const UNLOCATED_UNSATURATION = new RegExp(`^a?(${MULTIPLIER})?(en|in)`);
/* Every suffix spelling with its kind and number of groups. */
const SUFFIX_SPELLINGS = new Map(
  Object.entries(IUPAC_SUFFIX_BY_KIND).flatMap(([kind, spellings]) =>
    Object.entries(spellings).map(([count, spelling]) => [spelling, { kind, count: +count }])
  )
);
const SUFFIX = '(' + [...SUFFIX_SPELLINGS.keys()].sort((a, b) => b.length - a.length).join('|') + ')';
const SUFFIX_PART = new RegExp(`^([aeiou]?)(?:-(${LOCANTS})-)?${SUFFIX}$`);

function readLocants(text, count) {
  const locants = text.split(',').map(readLocant);
  return locants.length === count && locants.every(loc => loc >= 1) ? locants : null;
}
function readBondLocants(text, count) {
  const locants = text.split(',').map(readBondLocant);
  return locants.length === count && locants.every(loc => loc >= 1) ? locants : null;
}
/* The unsaturation part: {doubles, triples, rest, implied} or null. */
function readUnsaturation(text, hydride) {
  if (hydride.namedSaturation) return { doubles: [], triples: [], rest: text, implied: false };
  if (text.startsWith('an')) return { doubles: [], triples: [], rest: text.slice(2), implied: false };
  const located = LOCATED_UNSATURATION.exec(text);
  if (located) {
    const first = readBondLocants(located[1], MULTIPLIER_COUNTS[located[2]] || 1),
      second = located[4] ? readBondLocants(located[4], MULTIPLIER_COUNTS[located[5]] || 1) : [];
    if (!first || !second) return null;
    const firstIsDouble = located[3] === 'en';
    if (!firstIsDouble && located[4]) return null; // "-in-…-in" is one group
    return {
      doubles: firstIsDouble ? first : [],
      triples: firstIsDouble ? second : first,
      rest: text.slice(located[0].length),
      implied: false
    };
  }
  const unlocated = UNLOCATED_UNSATURATION.exec(text);
  if (!unlocated) return null;
  const count = MULTIPLIER_COUNTS[unlocated[1]] || 1,
    { length, cyclic } = hydride;
  // P-31.1.4.2.4: locants are implied for one multiple bond in ethene, propene, ethyne, propyne
  // and a monocycle, and for buta-1,3-diene; never on a parent whose positions differ.
  let locants = null;
  if (hydride.positionsEquivalent === false) return null;
  if (count === 1 && (cyclic || length <= 3)) locants = [1];
  else if (count === 2 && !cyclic && length === 4 && unlocated[2] === 'en') locants = [1, 3];
  if (!locants) return null;
  return {
    doubles: unlocated[2] === 'en' ? locants : [],
    triples: unlocated[2] === 'in' ? locants : [],
    rest: text.slice(unlocated[0].length),
    implied: true
  };
}
/* Locants of a suffix whose locants are not cited, or null when they are not implied. */
function impliedSuffixLocants(kind, count, hydride, doubles, triples) {
  const { length, cyclic } = hydride,
    equivalent =
      hydride.positionsEquivalent ?? parentIsVertexTransitive(length, cyclic, doubles, triples, []);
  if (suffixForm(kind).form === 'chainEnd') {
    if (count === 1) return [1];
    return count === 2 && !cyclic && length > 1 ? [1, length] : null;
  }
  if (kind === 'ketone' && !cyclic && (length === 3 || length === 4)) return count === 1 ? [2] : null;
  return count === 1 && equivalent ? [1] : null;
}
/* Reads the ending of a name after the stem of `hydride`: {kind, doubles, triples, locants}. */
export function readHydrideEnding(text, hydride) {
  const unsaturation = readUnsaturation(text, hydride);
  if (!unsaturation) return null;
  const { doubles, triples, rest } = unsaturation,
    finalVowel = hydride.finalVowel ?? 'o';
  if (rest === finalVowel) return { kind: null, doubles, triples, locants: [] };
  const suffixPart = SUFFIX_PART.exec(rest);
  if (!suffixPart || unsaturation.implied) return null;
  const [, linking, citedLocants, spelling] = suffixPart,
    { kind, count } = SUFFIX_SPELLINGS.get(spelling);
  if (linking !== (suffixNeedsLinkingVowel(spelling) ? finalVowel : '')) return null;
  const form = suffixForm(kind);
  // A chain-end suffix includes a chain carbon, so it cannot end the name of a ring (P-65.1.2.1);
  // a mancude ring atom has no hydrogen pair for a double-bonded suffix (=O, =NH).
  if (hydride.cyclic && form.form === 'chainEnd') return null;
  if (hydride.aromatic && IUPAC_SUFFIX_STRUCTURES[kind][0][2] !== 1) return null;
  const locants = citedLocants
    ? readLocants(citedLocants, count)
    : impliedSuffixLocants(kind, count, hydride, doubles, triples);
  return locants ? { kind, doubles, triples, locants } : null;
}
/* Every way to read `text` as prefixes + parent hydride + ending: [{prefixText, hydride, parent}],
   in order of trial (longer stems first, then from left to right). */
/* P-14.7.2: added hydrogen after the suffix locants, "-2(1h)-ona", "-2,4(1h,3h)-diona" (read
   as "-2-ona" and 1H). */
const ADDED_HYDROGEN = new RegExp(`(-${LOCANTS})\\((${LOCANT_PATTERN}h(?:,${LOCANT_PATTERN}h)*)\\)`);
export function readSubstitutiveParents(text) {
  const readings = readRingAssemblyParents(text);
  // Heteromonocycles (P-22.2): the name, with its indicated hydrogen and heteroatom locants, then
  // the ending; a mancude ring atom has no hydrogen pair for a double-bonded suffix.
  for (const { at, end, hydride } of [...readHeteromonocycleHydrides(text), ...readFusedHydrides(text)]) {
    const added = ADDED_HYDROGEN.exec(text.slice(end)),
      parent = readHydrideEnding(
        added ? text.slice(end).replace(added[0], added[1]) : text.slice(end),
        hydride
      ),
      hydro = HYDRO_PREFIXES.exec(text.slice(0, at));
    if (!parent) continue;
    const prefixText = (hydro ? text.slice(0, at - hydro[0].length) : text.slice(0, at)).replace(/-$/, ''),
      reading = { prefixText, hydride, parent };
    // A suffix double-bonded to a ring atom (-one) takes the atom out of the mancude system, as do
    // hydro prefixes and added hydrogen (P-31.2, P-14.7): the double bonds left are recomputed.
    const doubleBonded = parent.kind && IUPAC_SUFFIX_STRUCTURES[parent.kind][0][2] !== 1,
      addedLocants = added ? added[2].split(',').map(item => readLocant(item.slice(0, -1))) : [];
    if (hydride.fused) {
      reading.hydride = readFusedHydrogenation(
        hydride,
        parent.locants || [],
        doubleBonded,
        hydro,
        addedLocants
      );
      if (!reading.hydride) continue;
    } else if (hydride.hetero.mancude && (doubleBonded || hydro || added)) {
      const hydroLocants = hydro ? readHydroLocants(hydro) : [];
      if (!hydroLocants) continue;
      const saturated = [
          ...hydride.hetero.indicated,
          ...hydroLocants,
          ...addedLocants,
          ...(doubleBonded ? parent.locants || [] : [])
        ],
        doubles = ringDoubleLocants(hydride.hetero.elements, saturated);
      if (!doubles) continue;
      reading.hydride = { ...hydride, hetero: { ...hydride.hetero, doubles } };
    }
    readings.push(reading);
  }
  // Von Baeyer and spiro systems (P-23, P-24): skeletal replacement prefixes, descriptor and stem,
  // then the ending with its unsaturation (P-31.1.4.2.4, P-31.1.5.1) and suffix.
  for (const { at, end, system } of readNamedRingSystems(text)) {
    const hydride = {
        length: system.size,
        cyclic: true,
        aromatic: false,
        positionsEquivalent: false,
        system
      },
      parent = readHydrideEnding(text.slice(end), hydride);
    if (parent) readings.push({ prefixText: text.slice(0, at).replace(/-$/, ''), hydride, parent });
  }
  for (const [spelling, hydride, parent, retained] of RETAINED_PARENTS)
    if (text.endsWith(spelling))
      readings.push({ prefixText: text.slice(0, -spelling.length), hydride, parent, retained });
  for (const [stem, hydride] of IUPAC_HYDRIDE_STEMS)
    for (let at = text.indexOf(stem); at >= 0; at = text.indexOf(stem, at + 1)) {
      // An acyclic stem preceded by "ciclo" belongs to the cyclic reading.
      if (!hydride.cyclic && text.slice(Math.max(0, at - 5), at) === 'ciclo') continue;
      const parent = readHydrideEnding(text.slice(at + stem.length), hydride);
      if (parent) readings.push({ prefixText: text.slice(0, at), hydride, parent });
    }
  return readings;
}
/* Reads the ending of a substituent prefix after the stem of an acyclic `hydride`:
   {attachment, doubles, triples}, or null. */
export function readFreeValenceEnding(text, hydride) {
  if (hydride.cyclic) return null;
  if (text === 'il') return { attachment: 1, doubles: [], triples: [] };
  const unsaturation = readUnsaturation(text, hydride);
  if (!unsaturation) return null;
  const { doubles, triples, rest } = unsaturation;
  if (unsaturation.implied)
    return rest === 'il' && parentIsVertexTransitive(hydride.length, false, doubles, triples, [])
      ? { attachment: 1, doubles, triples }
      : null;
  const located = /^-(\d+)-il$/.exec(rest);
  if (!located) return null;
  const attachment = +located[1];
  return attachment >= 1 && attachment <= hydride.length ? { attachment, doubles, triples } : null;
}
/* Reads the ending of a substituent prefix after the stem of a ring system named by its own
   rules (P-23: "an-2-il", "-5-en-2-il"): {attachment, doubles, triples}, or null. The locants are
   always cited (P-31.1.4.2.4). */
export function readRingSystemFreeValenceEnding(text, hydride) {
  const unsaturation = readUnsaturation(text, { ...hydride, positionsEquivalent: false });
  const located = unsaturation && /^-(\d+)-il$/.exec(unsaturation.rest);
  if (!located) return null;
  const attachment = +located[1];
  return attachment >= 1 && attachment <= hydride.length
    ? { attachment, doubles: unsaturation.doubles, triples: unsaturation.triples }
    : null;
}
/* Every way to read `text` as prefixes + acyclic stem + free-valence ending:
   [{prefixText, length, attachment, doubles, triples}], longer stems first. */
export function readChainSubstituents(text) {
  const readings = [];
  for (const [stem, hydride] of IUPAC_HYDRIDE_STEMS) {
    if (hydride.cyclic) continue;
    for (let at = text.indexOf(stem); at >= 0; at = text.indexOf(stem, at + 1)) {
      if (text.slice(Math.max(0, at - 5), at) === 'ciclo') continue;
      const ending = readFreeValenceEnding(text.slice(at + stem.length), hydride);
      if (ending) readings.push({ prefixText: text.slice(0, at), length: hydride.length, ...ending });
    }
  }
  return readings;
}
/* P-28.2.1: a ring assembly of two identical monocycles, "1,1′-bifenila" or
   "1,1′-bi(cicloalcano)"; with a suffix the assembly name is enclosed, "(1,1′-bifenil)-4-ol"
   (brackets are read as parentheses). The English "biphenyl" reaches here as "bifenil". The
   second ring has primed locants (lexicon.js, readLocant). */
const ASSEMBLY_JUNCTION = '1,1′-';
const PRIMED_LOCANTS = '\\d+′?(?:,\\d+′?)*';
const ASSEMBLY_SUFFIX = new RegExp(`^-(${PRIMED_LOCANTS})-${SUFFIX}$`);
function readAssemblyRing(text) {
  if (text === 'bifenil' || text === 'bifenila') return BENZENE;
  const enclosed = /^bi\((ciclo[a-z]+)\)$/.exec(text);
  if (!enclosed) return null;
  for (const [stem, hydride] of IUPAC_HYDRIDE_STEMS) {
    if (!hydride.cyclic || hydride.aromatic || !enclosed[1].startsWith(stem)) continue;
    const ending = readHydrideEnding(enclosed[1].slice(stem.length), hydride);
    if (ending && !ending.kind && !ending.doubles.length && !ending.triples.length) return hydride;
  }
  return null;
}
/* P-28.2.1: an assembly of two identical heteromonocycles, "<prefixes>[<indicated hydrogen>-]
   <j>,<j′>-bi<ring>", the ring enclosed when its name begins with locants: 2,2′-bipiridina,
   1h,1′h-2,2′-bipirrol, 2,2′-bi(1,3-tiazol). */
const HETERO_ASSEMBLY = /^(.*?)((?:\d+′?h,)*\d+′?h-)?(\d+),(\d+)′-bi(?:\(([^()]+)\)|([a-z]+))$/;
function readHeteroRingAssemblyParent(text) {
  const match = HETERO_ASSEMBLY.exec(text);
  if (!match) return null;
  const ringText = match[5] ?? match[6],
    ring = readHeteromonocycleHydrides(ringText).find(
      item => item.at === 0 && ringText.slice(item.end) === item.hydride.finalVowel
    );
  if (!ring) return null;
  const { elements, mancude } = ring.hydride.hetero,
    indicated = match[2]
      ? match[2]
          .slice(0, -1)
          .split(',')
          .map(item => readLocant(item.slice(0, -1)))
      : [],
    junction = [+match[3], +match[4] + PRIMED_LOCANT_OFFSET];
  if (indicated.some(Number.isNaN)) return null;
  return {
    prefixText: match[1].replace(/-$/, ''),
    hydride: {
      length: elements.length,
      cyclic: true,
      aromatic: false,
      assembly: 2,
      hetero: { elements, indicated, mancude },
      junction
    },
    parent: { kind: null, doubles: [], triples: [], locants: [] }
  };
}
function readRingAssemblyParents(text) {
  const readings = [],
    assemblyOf = ring => ({ ...ring, assembly: 2 });
  const heteroAssembly = readHeteroRingAssemblyParent(text);
  if (heteroAssembly) readings.push(heteroAssembly);
  // "Biphenyl" without the junction locants, as in general use: the junction can only be 1,1′.
  const unlocated = /(bifenila?)$/.exec(text);
  if (unlocated && !text.endsWith(ASSEMBLY_JUNCTION + unlocated[1]))
    readings.push({
      prefixText: text.slice(0, -unlocated[1].length),
      hydride: assemblyOf(BENZENE),
      parent: { kind: null, doubles: [], triples: [], locants: [] }
    });
  for (let at = text.indexOf(ASSEMBLY_JUNCTION); at >= 0; at = text.indexOf(ASSEMBLY_JUNCTION, at + 1)) {
    const prefixText = text.slice(0, at),
      rest = text.slice(at + ASSEMBLY_JUNCTION.length);
    const ring = readAssemblyRing(rest);
    if (ring) {
      readings.push({
        prefixText,
        hydride: assemblyOf(ring),
        parent: { kind: null, doubles: [], triples: [], locants: [] }
      });
      continue;
    }
    // "(1,1′-bifenil)-4-ol": the enclosing parenthesis opens just before the junction locants.
    if (!prefixText.endsWith('(')) continue;
    const close = rest.indexOf(')'),
      enclosedRing = close > 0 && readAssemblyRing(rest.slice(0, close)),
      suffixPart = enclosedRing && ASSEMBLY_SUFFIX.exec(rest.slice(close + 1));
    if (!suffixPart || !enclosedRing.aromatic) continue;
    const { kind, count } = SUFFIX_SPELLINGS.get(suffixPart[2]),
      locants = suffixPart[1].split(',').map(readLocant);
    if (locants.length !== count || suffixForm(kind).form === 'chainEnd') continue;
    if (IUPAC_SUFFIX_STRUCTURES[kind][0][2] !== 1) continue;
    readings.push({
      prefixText: prefixText.slice(0, -1),
      hydride: assemblyOf(enclosedRing),
      parent: { kind, doubles: [], triples: [], locants }
    });
  }
  return readings;
}
