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
  MONONUCLEAR_CATION_STEMS,
  MONONUCLEAR_PARENT_STEMS,
  PRIMED_LOCANT_OFFSET,
  readBondLocant,
  readLocant,
  HETERO_CHAIN_PARENTS
} from './lexicon.js';
import { compositeFromRead } from './ring-assemblies.js';
import { parentIsVertexTransitive } from './numbering.js';
import {
  HYDRO_PREFIXES,
  readHeteromonocycleHydrides,
  readHydroLocants,
  ringDoubleLocants
} from './heteromonocycles.js';
import { readFusedHydrides, readFusedHydrogenation } from './fused-rings.js';
import { readNamedRingSystems, replacementReadings } from './ring-system-hydrides.js';
import {
  IUPAC_RETAINED_BENZENE_PARENTS,
  IUPAC_SUFFIX_BY_KIND,
  IUPAC_SUFFIX_FORMS,
  suffixDoubleBonded,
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
  // P-73.2.2.1, P-29.2: the contracted carbocations of saturated chains and monocycles, with the
  // cation at position 1 (metílio, propílio, ciclobutílio); a prefix without locant is only read
  // on the mononuclear one.
  ...IUPAC_ROOTS.flatMap(([stem, length]) =>
    [false, true]
      .filter(cyclic => !cyclic || length >= 3)
      .map(cyclic => [
        (cyclic ? 'ciclo' : '') + stem + IUPAC_SUFFIX_BY_KIND.ylium[1],
        { length, cyclic, aromatic: false },
        { kind: 'ylium', doubles: [], triples: [], locants: [1] },
        { substitution: 'all', unlocatedAt: length === 1 ? 1 : null }
      ])
  )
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
// Spellings may contain parentheses (bis(olato), P-16.9.2): they are escaped.
const SUFFIX =
  '(' +
  [...SUFFIX_SPELLINGS.keys()]
    .sort((a, b) => b.length - a.length)
    .map(spelling => spelling.replace(/[()]/g, '\\$&'))
    .join('|') +
  ')';
const SUFFIX_PART = new RegExp(`^([aeiou]?)(?:-(${LOCANTS})-)?${SUFFIX}$`);
const CATIONIC_SKELETAL_PART = new RegExp(`^([aeiou]?)-(${LOCANTS})-${SUFFIX}-(${LOCANTS})-${SUFFIX}$`);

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
  const { doubles, triples } = unsaturation,
    finalVowel = hydride.finalVowel ?? 'o';
  let { rest } = unsaturation;
  // A name that ends in a bracket (espiro(…-indeno), read with parentheses) closes it after the
  // final vowel, elided or not: the bracket is taken out of the ending.
  if (hydride.closing) {
    const closed = /^([aeiou]?)\)/.exec(rest);
    if (!closed) return null;
    rest = closed[1] + rest.slice(closed[0].length);
  }
  if (rest === finalVowel) return { kind: null, doubles, triples, locants: [] };
  // P-74.1.1, P-74.1.2: a zwitterion cites its cationic skeletal atoms first, then the anionic
  // suffix with its locants, unelided (piridin-1-io-2-carboxilato, -1-io-3-olato).
  const zwitterion = CATIONIC_SKELETAL_PART.exec(rest);
  if (zwitterion && !unsaturation.implied) {
    const [, linking, cationLocants, cationSpelling, anionLocants, anionSpelling] = zwitterion,
      cation = SUFFIX_SPELLINGS.get(cationSpelling),
      anion = SUFFIX_SPELLINGS.get(anionSpelling);
    if (
      cation?.kind !== 'ium' ||
      suffixForm(anion?.kind)?.charge !== -1 ||
      linking !== (suffixNeedsLinkingVowel(cationSpelling) ? finalVowel : '') ||
      !hydride.cyclic
    )
      return null;
    const cations = readLocants(cationLocants, cation.count),
      locants = readLocants(anionLocants, anion.count);
    if (!cations || !locants || suffixForm(anion.kind).form === 'chainEnd') return null;
    if (hydride.aromatic && suffixDoubleBonded(anion.kind)) return null;
    return { kind: anion.kind, doubles, triples, locants, cations };
  }
  const suffixPart = SUFFIX_PART.exec(rest);
  // An implied multiple-bond locant takes a suffix only in a dinuclear chain (P-14.3.4.2 (d):
  // etenol, 2-cloroeten-1-ol).
  if (!suffixPart || (unsaturation.implied && (hydride.cyclic || hydride.length !== 2))) return null;
  const [, linking, citedLocants, spelling] = suffixPart,
    { kind, count } = SUFFIX_SPELLINGS.get(spelling);
  if (linking !== (suffixNeedsLinkingVowel(spelling) ? finalVowel : '')) return null;
  const form = suffixForm(kind);
  // A chain-end suffix includes a chain carbon, so it cannot end the name of a ring (P-65.1.2.1);
  // a mancude ring atom has no hydrogen pair for a double-bonded suffix (=O, =NH).
  if (hydride.cyclic && form.form === 'chainEnd') return null;
  if (hydride.aromatic && suffixDoubleBonded(kind)) return null;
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
    const doubleBonded = suffixDoubleBonded(parent.kind),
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
  // P-68.3.1.2.1, P-68.3.1.3.1: hydrazine and diazene, their prefixes with locants 1 and 2 or
  // none (fenilhidrazina, 1,1-dimetilhidrazina, difenildiazeno).
  // P-68.3.1.2.4: a hydrazine also takes suffixes in their attached form (ácido
  // hidrazinacarboxílico, hidrazina-1,2-dicarboxamida).
  for (const [name, chain] of Object.entries(HETERO_CHAIN_PARENTS)) {
    const hydride = {
      length: 2,
      cyclic: false,
      aromatic: false,
      heteroChain: name,
      positionsEquivalent: true
    };
    if (text.endsWith(name))
      readings.push({
        prefixText: text.slice(0, -name.length),
        hydride,
        parent: { kind: null, doubles: chain.bond === 2 ? [1] : [], triples: [], locants: [] }
      });
    else if (chain.bond === 1)
      for (let at = text.indexOf(chain.base); at >= 0; at = text.indexOf(chain.base, at + 1)) {
        const parent = readHydrideEnding(text.slice(at + chain.base.length), {
          ...hydride,
          namedSaturation: true,
          finalVowel: chain.vowel
        });
        if (parent?.kind && suffixForm(parent.kind).form !== 'chainEnd')
          readings.push({ prefixText: text.slice(0, at).replace(/-$/, ''), hydride, parent });
      }
  }
  // P-67.1.1: phosphonic acid as a functional parent, its organyl group a prefix without locant
  // (fenilfosfonico, after the class word).
  if (text.endsWith(IUPAC_SUFFIX_FORMS.phosphonicParent.suffix))
    readings.push({
      prefixText: text.slice(0, -IUPAC_SUFFIX_FORMS.phosphonicParent.suffix.length),
      hydride: { length: 1, cyclic: false, aromatic: false, mononuclear: 'P', positionsEquivalent: true },
      parent: { kind: 'phosphonicParent', doubles: [], triples: [], locants: [1] }
    });
  // P-21.1, P-44.1.2: a substituted mononuclear parent senior to carbon, its prefixes without
  // locants (tetrametilsilano, trimetilfosfano).
  for (const [el, stem] of Object.entries(MONONUCLEAR_PARENT_STEMS))
    if (text.endsWith(stem + 'o') && text.length > stem.length + 1)
      readings.push({
        prefixText: text.slice(0, -(stem.length + 1)),
        hydride: { length: 1, cyclic: false, aromatic: false, mononuclear: el, positionsEquivalent: true },
        parent: { kind: null, doubles: [], triples: [], locants: [] }
      });
  // P-73.1.1.1: a mononuclear parent cation, its prefixes without locants (trimetilsulfânio).
  for (const [el, stem] of Object.entries(MONONUCLEAR_CATION_STEMS))
    if (text.endsWith(stem + 'io'))
      readings.push({
        prefixText: text.slice(0, -(stem.length + 'io'.length)),
        hydride: { length: 1, cyclic: false, aromatic: false, mononuclear: el, positionsEquivalent: true },
        parent: { kind: 'ium', doubles: [], triples: [], locants: [1] }
      });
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
  if (unsaturation.implied) {
    if (rest === 'il' && parentIsVertexTransitive(hydride.length, false, doubles, triples, []))
      return { attachment: 1, doubles, triples };
    // P-14.3.4.4: a substituted ethenyl or ethynyl group locates its free valence
    // (2-cloroeten-1-il); its multiple bond stays implied (P-14.3.4.2 (d)).
    return hydride.length === 2 && rest === '-1-il' ? { attachment: 1, doubles, triples } : null;
  }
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
/* P-28.2.1, P-28.3: a ring assembly, "<prefixes>[<indicated hydrogen>-]<junctions>-<bi|ter|…>
   <component>": 1,1′-bifenila, 2,2′-bipiridina, 1H,1′H-2,2′-bipirrol, 1,1′-bi(ciclopropano),
   1¹,2¹:2⁴,3¹-terfenila. With a suffix the assembly name is enclosed, the indicated hydrogen
   before it: "(1,1′-bifenil)-4-ol", "(1,1′-bi(ciclo-hexan))-4-ol" (brackets are read as
   parentheses). The English "biphenyl" reaches here as "bifenil". Locants of the second component
   are primed; with three or more, composite locants (2⁵) are read as interior locants and kept as
   component × COMPOSITE_LOCANT_BASE + locant (ring-assemblies.js). */
const ASSEMBLY_LOCANT = `(?:${LOCANT_PATTERN})`;
const ASSEMBLY_HEAD = new RegExp(
  `(?:((?:${ASSEMBLY_LOCANT}h,)*${ASSEMBLY_LOCANT}h)-)?(\\()?(${ASSEMBLY_LOCANT},${ASSEMBLY_LOCANT}(?::${ASSEMBLY_LOCANT},${ASSEMBLY_LOCANT})*)-(bi|ter|quater|quinque|sexi)`,
  'g'
);
const ASSEMBLY_COUNTS = Object.freeze({ bi: 2, ter: 3, quater: 4, quinque: 5, sexi: 6 });
const ASSEMBLY_SUFFIX = new RegExp(`^-(${ASSEMBLY_LOCANT}(?:,${ASSEMBLY_LOCANT})*)-${SUFFIX}$`);
const INDICATED_HYDROGEN_START = new RegExp(`^(?:${ASSEMBLY_LOCANT}h,)*${ASSEMBLY_LOCANT}h-`);
/* The component of a ring assembly named by `text` (without indicated hydrogen; its final vowel
   may be elided before a suffix): the description of its parent hydride, or null. */
function readAssemblyComponent(text) {
  const enclosed = /^\((.+)\)$/.exec(text),
    name = enclosed ? enclosed[1] : text;
  if (name === 'fenil' || name === 'fenila') return { type: 'benzene', size: 6 };
  if (INDICATED_HYDROGEN_START.test(name)) return null;
  for (const [stem, hydride] of IUPAC_HYDRIDE_STEMS)
    if (hydride.cyclic && !hydride.aromatic && (name === stem + 'ano' || name === stem + 'an'))
      return { type: 'monocycle', size: hydride.length };
  for (const { at, end, hydride } of readHeteromonocycleHydrides(name))
    if (at === 0 && ['', hydride.finalVowel].includes(name.slice(end)))
      return {
        type: 'heteromonocycle',
        size: hydride.length,
        elements: hydride.hetero.elements,
        mancude: hydride.hetero.mancude
      };
  for (const { at, end, hydride } of readFusedHydrides(name)) {
    const closing = hydride.closing ?? '';
    if (at === 0 && [closing, hydride.finalVowel + closing].includes(name.slice(end)))
      return { type: 'fused', name: hydride.fused.name };
  }
  for (const { at, end, system } of readNamedRingSystems(name))
    if (at === 0 && ['ano', 'an'].includes(name.slice(end)))
      return { type: 'system', stem: system.stem, replacement: system.replacement };
  return null;
}
/* The value of a locant of an assembly of `count` components, as read (composite locants come as
   interior locants), or NaN. */
export function assemblyReadLocant(count, loc) {
  return count === 2 ? loc : compositeFromRead(loc);
}
function readRingAssemblyParents(text) {
  const readings = [],
    noSuffix = { kind: null, doubles: [], triples: [], locants: [] },
    assemblyHydride = assembly => ({
      length: 0,
      cyclic: true,
      aromatic: false,
      positionsEquivalent: false,
      assembly
    });
  // "Biphenyl" without the junction locants, as in general use: the junction can only be 1,1′.
  const unlocated = /(bifenila?)$/.exec(text);
  if (unlocated && !/\d′?-bifenila?$/.test(text))
    readings.push({
      prefixText: text.slice(0, -unlocated[1].length),
      hydride: assemblyHydride({
        count: 2,
        unit: { type: 'benzene', size: 6 },
        junctions: [[1, 1 + PRIMED_LOCANT_OFFSET]],
        indicated: []
      }),
      parent: noSuffix
    });
  for (const { prefixText, assembly, tail } of readAssemblyNames(text)) {
    let parent = noSuffix,
      added = [];
    if (tail !== null) {
      // P-14.7.2: added hydrogen after the suffix locants (P-31.2.3.3.5).
      const addedText = ADDED_HYDROGEN.exec(tail),
        suffixPart = ASSEMBLY_SUFFIX.exec(addedText ? tail.replace(addedText[0], addedText[1]) : tail);
      if (!suffixPart) continue;
      added = addedText
        ? addedText[2]
            .split(',')
            .map(item => assemblyReadLocant(assembly.count, readLocant(item.slice(0, -1))))
        : [];
      const { kind, count: groups } = SUFFIX_SPELLINGS.get(suffixPart[2]),
        locants = suffixPart[1].split(',').map(item => assemblyReadLocant(assembly.count, readLocant(item)));
      if (
        locants.length !== groups ||
        [...locants, ...added].some(Number.isNaN) ||
        suffixForm(kind).form === 'chainEnd'
      )
        continue;
      parent = { kind, doubles: [], triples: [], locants };
    }
    readings.push({ prefixText, hydride: assemblyHydride({ ...assembly, added }), parent });
  }
  return readings;
}
/* P-29.3: a ring assembly group, "<prefixes>[<indicated hydrogen>-](<assembly>)-<locant>-il"
   ([1,1′-bifenil]-4-il, [2,2′-bipiridin]-5-il, brackets read as parentheses):
   [{prefixText, assembly, attachment}]. */
export function readRingAssemblyGroups(text) {
  const readings = [];
  for (const { prefixText, assembly, tail } of readAssemblyNames(text)) {
    const located = tail !== null && new RegExp(`^-(${ASSEMBLY_LOCANT})-il$`).exec(tail),
      attachment = located ? assemblyReadLocant(assembly.count, readLocant(located[1])) : NaN;
    if (!Number.isNaN(attachment)) readings.push({ prefixText, assembly, attachment });
  }
  return readings;
}
/* The ring assembly names in `text`, with what precedes them and, for an assembly name enclosed
   (before a suffix or a free valence), what follows the enclosure (`tail`; null when the name
   ends the text): [{prefixText, assembly: {count, unit, junctions, indicated, hydro, replaced},
   tail}]. Hydro prefixes just before the assembly name belong to it (P-31.2.3.3.5). */
function readAssemblyNames(text) {
  const readings = [];
  for (const match of text.matchAll(ASSEMBLY_HEAD)) {
    const [head, hydrogenText, open, junctionText, multiplier] = match,
      count = ASSEMBLY_COUNTS[multiplier],
      before = text.slice(0, match.index).replace(/-$/, ''),
      rest = text.slice(match.index + head.length);
    const value = item => assemblyReadLocant(count, readLocant(item)),
      junctions = junctionText.split(':').map(pair => pair.split(',').map(value)),
      indicated = hydrogenText ? hydrogenText.split(',').map(item => value(item.slice(0, -1))) : [];
    if (junctions.length !== count - 1 || [...junctions.flat(), ...indicated].some(Number.isNaN)) continue;
    let componentText = rest,
      tail = null;
    if (open) {
      // The enclosing parenthesis closes before the suffix: its match, counting the inner ones.
      let depth = 1,
        close = -1;
      for (let k = 0; k < rest.length && close < 0; k++)
        if (rest[k] === '(') depth++;
        else if (rest[k] === ')' && --depth === 0) close = k;
      if (close <= 0) continue;
      componentText = rest.slice(0, close);
      tail = rest.slice(close + 1);
    }
    const unit = readAssemblyComponent(componentText);
    if (!unit) continue;
    // P-31.2.3.3.5: hydro prefixes before the assembly name, each locant cited.
    const hydroMatch = HYDRO_PREFIXES.exec(before),
      hydro =
        hydroMatch && hydroMatch[1]
          ? readHydroLocants(hydroMatch)?.map(loc => assemblyReadLocant(count, loc))
          : [];
    if (!hydro || hydro.some(Number.isNaN)) continue;
    const outside =
      hydroMatch && hydroMatch[1] ? before.slice(0, before.length - hydroMatch[0].length) : before;
    // P-28.4: "a" prefixes in front of a hydrocarbon assembly of von Baeyer or spiro systems or of
    // monocycles of more than ten members.
    const replaceable = unit.type === 'system' || (unit.type === 'monocycle' && unit.size > 10);
    for (const reading of replaceable ? replacementReadings(outside) : [{ text: '', atoms: [] }]) {
      const replaced = reading.atoms.map(([loc, element]) => [assemblyReadLocant(count, loc), element]);
      if (replaced.some(([loc]) => Number.isNaN(loc))) continue;
      readings.push({
        prefixText: outside.slice(0, outside.length - reading.text.length).replace(/-$/, ''),
        assembly: { count, unit, junctions, indicated, hydro, replaced },
        tail
      });
    }
  }
  return readings;
}
