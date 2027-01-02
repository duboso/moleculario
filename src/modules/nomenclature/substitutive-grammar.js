import { ringFormsOfDoubledSuffixes } from './bonding-numbers.js';
import { PHOSPHORUS_ACIDS } from './phosphorus-acids.js';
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
  afterClosing,
  IUPAC_MULTIPLIERS,
  IUPAC_ROOTS,
  LOCANT_PATTERN,
  MONONUCLEAR_ANION_STEMS,
  MONONUCLEAR_YLIUM_STEMS,
  MONONUCLEAR_CATION_STEMS,
  MONONUCLEAR_STEMS,
  readStemMark,
  PRIMED_LOCANT_OFFSET,
  isCyclicCumulene,
  readBondLocant,
  readComponentBond,
  readLocant,
  hydrogenPrefix
} from './lexicon.js';
import {
  hasLonePlaces,
  heteroChainsIn,
  NITROGEN_CHAIN_LIST,
  SUFFIXED_NITROGEN_CHAINS
} from './hetero-chains.js';
import { compositeFromRead } from './ring-assemblies.js';
import { amplificantName, phaneReadBondLocant, phaneReadLocant, phaneStem } from './phanes.js';
import { loneSuffixLocant, suffixFillsRing } from './locant-omission.js';
import { parentIsVertexTransitive } from './numbering.js';
import {
  HYDRO_PREFIXES,
  takeDehydroPrefixes,
  takeHydrogenationPrefixes,
  readHeteromonocycleHydrides,
  readHydroLocants,
  ringDoubleLocants
} from './heteromonocycles.js';
import { readFusedHydrides, readFusedHydrogenations } from './fused-rings.js';
import { readNamedRingSystems, replacementReadings } from './ring-system-hydrides.js';
import {
  IUPAC_RETAINED_BENZENE_PARENTS,
  IUPAC_SUFFIX_BY_KIND,
  IUPAC_SUFFIX_FORMS,
  suffixDoubleBonded,
  suffixForm,
  suffixNeedsLinkingVowel,
  isLetteredSuffix,
  oxygenKind,
  SKELETAL_ION_KINDS
} from './suffixes.js';

const BENZENE = Object.freeze({ length: 6, cyclic: true, aromatic: true, namedSaturation: true });
/* Parent hydride stems: [spelling, hydride]. */
const IUPAC_HYDRIDE_STEMS = Object.freeze(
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
  // P-63.8.1: the other name of phenoxide, only read.
  ['fenolato', BENZENE, { kind: 'olate', doubles: [], triples: [], locants: [1] }],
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
/* The suffix of `rest`, with its linking vowel and its locants: {linking, locants, kind, count}, or null.
   The spelling is looked up, as the table has thousands of them. */
const LOCATED_SUFFIX = new RegExp(`^([aeiou]?)-(${LOCANTS})-(.+)$`);
function readSuffixPart(rest) {
  const located = LOCATED_SUFFIX.exec(rest);
  const [linking, locants, text] = located ? located.slice(1) : ['', undefined, rest];
  if (!located && /^[aeiou]/.test(rest)) {
    const linked = SUFFIX_SPELLINGS.get(rest.slice(1));
    if (linked) return { linking: rest[0], locants, spelling: rest.slice(1), ...linked };
  }
  // Metano-SO-tioperoxol.
  const lettered = located ? null : /^([aeiou]?)-(.+)$/.exec(rest);
  if (lettered && isLetteredSuffix(lettered[2]) && SUFFIX_SPELLINGS.has(lettered[2]))
    return { linking: lettered[1], locants, spelling: lettered[2], ...SUFFIX_SPELLINGS.get(lettered[2]) };
  const found = SUFFIX_SPELLINGS.get(text);
  return found ? { linking, locants, spelling: text, ...found } : null;
}
// Spellings may contain parentheses (bis(olato), P-16.9.2): they are escaped.
const spellingPattern = test =>
  '(' +
  [...SUFFIX_SPELLINGS]
    .filter(([, { kind }]) => test(kind))
    .map(([spelling]) => spelling)
    .sort((a, b) => b.length - a.length)
    .map(spelling => spelling.replace(/[()]/g, '\\$&'))
    .join('|') +
  ')';
// P-73.5, P-74.1: the suffix of charged skeletal atoms, before another; the last one of such a name.
const CITED_SKELETAL_ION = new RegExp(
    `^-(${LOCANTS})-${spellingPattern(kind => Boolean(suffixForm(kind).skeletal))}(?=-${LOCANTS}-)`
  ),
  LAST_IONIC_SUFFIX = new RegExp(
    `^-(${LOCANTS})-${spellingPattern(kind => Boolean(suffixForm(kind).charge))}$`
  );
/* The ionic suffixes of a name with several, cited unelided, each with its locants (piridin-1-io-2-carboxilato,
   piperazin-4-io-1-ilio): {kind, locants, skeletalIons: [{kind, locants}]}; null when they are not valid,
   undefined for another ending. */
function readIonicSuffixes(text, finalVowel) {
  const linking = /^[aeiou]?/.exec(text)[0],
    skeletalIons = [];
  let rest = text.slice(linking.length),
    first = null;
  const suffixAt = pattern => {
    const [whole, locants, spelling] = pattern.exec(rest) ?? [];
    if (!whole) return null;
    first ??= spelling;
    rest = rest.slice(whole.length);
    const { kind, count } = SUFFIX_SPELLINGS.get(spelling);
    return { kind, locants: readLocants(locants, count) };
  };
  for (let ion = suffixAt(CITED_SKELETAL_ION); ion; ion = suffixAt(CITED_SKELETAL_ION))
    skeletalIons.push(ion);
  const last = skeletalIons.length ? suffixAt(LAST_IONIC_SUFFIX) : null;
  if (!last) return undefined;
  const all = [...skeletalIons, last],
    order = all.map(({ kind }) => SKELETAL_ION_KINDS.indexOf(kind));
  if (
    linking !== (suffixNeedsLinkingVowel(first) ? finalVowel : '') ||
    all.some(({ locants }) => !locants) ||
    order.some((rank, k) => k && rank >= 0 && rank <= order[k - 1])
  )
    return null;
  return { ...last, skeletalIons };
}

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
  // P-31.1.3.3: cicloundecaundecaeno.
  if (unlocated[2] === 'en' && isCyclicCumulene(cyclic ? 'ciclo' : '', count, length) && !hydride.fused)
    return {
      doubles: Array.from({ length }, (_, k) => k + 1),
      triples: [],
      rest: text.slice(unlocated[0].length),
      implied: true
    };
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
  // On one atom several groups take no locants (metanodiamina, metanodiol, metanodiimina).
  if (length === 1 && !cyclic && (!suffixDoubleBonded(kind) || kind === 'imine')) return Array(count).fill(1);
  // P-14.3.4.6: the suffixes of a ketene (etenona) and of diazene (diazenodicarboxamida).
  if (oxygenKind(kind) === 'ketone' && !cyclic && length === 2 && doubles.length === 1)
    return count <= 2 ? [1, 2].slice(0, count) : null;
  if (hydride.places === 1) return count <= 2 ? [1, 2].slice(0, count) : null;
  if (oxygenKind(kind) === 'ketone' && !cyclic && (length === 3 || length === 4))
    return count === 1 ? [2] : null;
  if (oxygenKind(kind) === 'ketone' && !cyclic && length === 2 && count === 2) return [1, 2];
  if (suffixFillsRing(count, hydride, triples)) return Array.from({ length }, (_, k) => k + 1);
  if (count === 1 && equivalent) return [1];
  const lone =
    count === 1 && !suffixDoubleBonded(kind) ? loneSuffixLocant({ ...hydride, doubles, triples }) : null;
  return lone === null ? null : [lone];
}
/* P-31.1.5.2.1, P-31.1.7.1: the multiple bonds cited after the closing bracket of a whole name, with its final vowel
   before a multiplier only: {doubles, triples, rest} of "-5-eno", "o-6,6′-dien-2-ol"; null for another text.
   `locantOf` reads each locant. */
const WHOLE_BOND_LOCANT = `${LOCANT_PATTERN}(?:\\(${LOCANT_PATTERN}\\))?`,
  WHOLE_BOND_LOCANTS = `${WHOLE_BOND_LOCANT}(?:,${WHOLE_BOND_LOCANT})*`,
  WHOLE_UNSATURATION = new RegExp(
    `^([aeiou]?)-(${WHOLE_BOND_LOCANTS})-(${MULTIPLIER})?(en|in)(?:-(${WHOLE_BOND_LOCANTS})-(${MULTIPLIER})?in)?(?=o|-|il)`
  );
export function readWholeUnsaturation(text, finalVowel, locantOf = readLocant) {
  const [whole, vowel, first, count, word, second, secondCount] = WHOLE_UNSATURATION.exec(text) ?? [];
  if (!whole || vowel !== (count ? finalVowel : '') || (word === 'in' && second)) return null;
  const read = (list, multiplier) => {
      const locants = (list ? list.split(',') : []).map(item => {
        const [, one, other = null] = /^([^()]+)(?:\(([^()]+)\))?$/.exec(item);
        return readComponentBond(locantOf(one), other && locantOf(other));
      });
      return locants.length === (list ? MULTIPLIER_COUNTS[multiplier] || 1 : 0) &&
        !locants.some(Number.isNaN) &&
        new Set(locants).size === locants.length
        ? locants
        : null;
    },
    lists = [read(first, count), read(second, secondCount)];
  if (lists.includes(null)) return null;
  const [doubles, triples] = word === 'en' ? lists : lists.reverse();
  return { doubles, triples, rest: text.slice(whole.length) };
}
/* Reads the ending of a name after the stem of `hydride`: {kind, doubles, triples, locants}. */
export function readHydrideEnding(text, hydride) {
  const unsaturation = readUnsaturation(text, hydride);
  if (!unsaturation) return null;
  let { doubles, triples, rest } = unsaturation,
    finalVowel = hydride.finalVowel ?? 'o';
  // The brackets that end a name are taken out of the ending.
  if (hydride.closing) {
    const closed = afterClosing(rest, hydride.closing);
    if (!closed) return null;
    rest = closed.vowel + closed.rest;
  }
  const ending = hydride.takesEndings && readWholeUnsaturation(rest, finalVowel);
  if (ending) {
    ({ doubles, triples, rest } = ending);
    finalVowel = 'o';
  }
  if (rest === finalVowel) return { kind: null, doubles, triples, locants: [] };
  const ionic = unsaturation.implied ? undefined : readIonicSuffixes(rest, finalVowel);
  if (ionic !== undefined) {
    if (!ionic || (hydride.cyclic && suffixForm(ionic.kind).form === 'chainEnd')) return null;
    if (hydride.aromatic && suffixDoubleBonded(ionic.kind)) return null;
    return { doubles, triples, ...ionic };
  }
  const suffixPart = readSuffixPart(rest);
  // An implied multiple-bond locant takes a suffix only in a dinuclear chain (P-14.3.4.2 (d):
  // etenol, 2-cloroeten-1-ol).
  if (!suffixPart || (unsaturation.implied && (hydride.cyclic || hydride.length !== 2))) return null;
  const { linking, locants: citedLocants, spelling, kind, count } = suffixPart;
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
/* The names of the mononuclear parent ions (P-73.1.1.1, P-72.2.2.1, P-72.3): [{word, kind, el}]. */
const MONONUCLEAR_ION_WORDS = Object.freeze(
  [
    ['ium', MONONUCLEAR_CATION_STEMS],
    ['ylium', MONONUCLEAR_YLIUM_STEMS],
    ...Object.entries(MONONUCLEAR_ANION_STEMS)
  ].flatMap(([kind, stems]) =>
    Object.entries(stems).map(([el, stem]) => ({ word: stem + suffixForm(kind).suffix, kind, el }))
  )
);
/* P-14.7.2: added hydrogen after the suffix locants, "-2(1h)-ona", "-2,4(1h,3h)-diona" (read
   as "-2-ona" and 1H). */
const ADDED_HYDROGEN = new RegExp(`(-${LOCANTS})\\((${LOCANT_PATTERN}h(?:,${LOCANT_PATTERN}h)*)\\)`);
/* The same as readFusedHydrogenations (fused-rings.js), for a mancude heteromonocycle. */
function readRingHydrogenations(hydride, locants, doubleBonded, { hydro, dehydro }, added) {
  const { elements, indicated } = hydride.hetero,
    hydroLocants = hydro ? readHydroLocants(hydro) : [];
  if (!hydroLocants || locants.some(loc => !elements[loc - 1])) return [];
  const formWithout = suffixed => {
    const doubles = ringDoubleLocants(elements, [
      ...indicated,
      ...hydroLocants,
      ...dehydro,
      ...added,
      ...suffixed
    ]);
    return doubles && { ...hydride, hetero: { ...hydride.hetero, doubles, hydro: hydroLocants, added } };
  };
  if (doubleBonded)
    return ringFormsOfDoubledSuffixes(
      locants,
      loc => ({ element: elements[loc - 1], bonds: 2 }),
      formWithout
    );
  // pyridine-1(2H)-carboxylic acid.
  const form = formWithout(
    locants.filter(
      loc => added.length && elements[loc - 1] === 'N' && ![...indicated, ...hydroLocants].includes(loc)
    )
  );
  return form ? [form] : [];
}
/* Every way to read `text` as prefixes + parent hydride + ending: [{prefixText, hydride, parent, hasOtherForm?}],
   in order of trial (longer stems first, then from left to right); hasOtherForm when the next one is the same reading
   with other ring double bonds. */
export function readSubstitutiveParents(text) {
  const readings = [...readPhaneParents(text), ...readRingAssemblyParents(text)];
  // Heteromonocycles (P-22.2): the name, with its indicated hydrogen and heteroatom locants, then
  // the ending; a mancude ring atom has no hydrogen pair for a double-bonded suffix.
  for (const { at, end, hydride } of [...readHeteromonocycleHydrides(text), ...readFusedHydrides(text)]) {
    const added = ADDED_HYDROGEN.exec(text.slice(end)),
      parent = readHydrideEnding(
        added ? text.slice(end).replace(added[0], added[1]) : text.slice(end),
        hydride
      ),
      hydrogenation = takeHydrogenationPrefixes(text.slice(0, at));
    if (!parent || !hydrogenation) continue;
    const { prefixText, hydro, dehydro } = hydrogenation,
      // A suffix double-bonded to a ring atom (-one) takes the atom out of the mancude system, as do
      // hydro prefixes and added hydrogen (P-31.2, P-14.7): the double bonds left are recomputed.
      doubleBonded = suffixDoubleBonded(parent.kind),
      addedLocants = added ? added[2].split(',').map(item => readLocant(item.slice(0, -1))) : [],
      locants = parent.locants || [];
    let hydrides = [hydride];
    if (hydride.fused)
      hydrides = readFusedHydrogenations(hydride, locants, doubleBonded, hydrogenation, addedLocants);
    else if (hydride.hetero.mancude && (doubleBonded || hydro || added || dehydro.length))
      hydrides = readRingHydrogenations(hydride, locants, doubleBonded, { hydro, dehydro }, addedLocants);
    else if (dehydro.length) continue;
    hydrides.forEach((form, k) =>
      readings.push({
        prefixText,
        hydride: dehydro.length ? { ...form, dehydro } : form,
        parent,
        hasOtherForm: k < hydrides.length - 1
      })
    );
  }
  // Von Baeyer and spiro systems (P-23, P-24): skeletal replacement prefixes, descriptor and stem,
  // then the ending with its unsaturation (P-31.1.4.2.4, P-31.1.5.1) and suffix.
  for (const { at, end, system } of readNamedRingSystems(text)) {
    const hydride = {
        length: system.size,
        // An acyclic chain named by skeletal replacement (P-51.4.1) takes chain-end suffixes too.
        cyclic: !system.acyclic,
        aromatic: false,
        positionsEquivalent: false,
        system
      },
      parent = readHydrideEnding(text.slice(end), hydride);
    if (parent) readings.push({ prefixText: text.slice(0, at).replace(/-$/, ''), hydride, parent });
  }
  // P-68.3.1.2.1, P-68.3.1.3.1, P-21.2: hydrazine, diazene and the chains of silicon or phosphorus
  // (dissilano, trissiloxano), their prefixes with locants 1 and 2 or
  // none (fenilhidrazina, 1,1-dimetilhidrazina, difenildiazeno).
  // P-68.3.1.2.4: a hydrazine also takes suffixes in their attached form (ácido
  // hidrazinacarboxílico, hidrazina-1,2-dicarboxamida).
  for (const chain of new Set([...heteroChainsIn(text), ...SUFFIXED_NITROGEN_CHAINS])) {
    const { name } = chain;
    const hydride = {
      length: chain.elements.length,
      cyclic: false,
      aromatic: false,
      heteroChain: name,
      positionsEquivalent: true
    };
    if (
      text.endsWith(name) &&
      (!SUFFIXED_NITROGEN_CHAINS.includes(chain) || NITROGEN_CHAIN_LIST.includes(chain))
    )
      readings.push({
        prefixText: text.slice(0, -name.length),
        hydride,
        parent: { kind: null, doubles: [...chain.doubles], triples: [], locants: [] }
      });
    // P-68.3.1.3: so does diazene, whose atoms have one free valence each.
    else
      for (let at = text.indexOf(chain.base); at >= 0; at = text.indexOf(chain.base, at + 1)) {
        const parent = readHydrideEnding(text.slice(at + chain.base.length), {
          ...hydride,
          namedSaturation: true,
          finalVowel: chain.vowel,
          ...(hasLonePlaces(chain) ? { places: 1 } : {})
        });
        if (parent?.kind && suffixForm(parent.kind).form !== 'chainEnd')
          readings.push({
            prefixText: text.slice(0, at).replace(/-$/, ''),
            hydride,
            parent: { ...parent, ...(chain.doubles.length ? { doubles: [...chain.doubles] } : {}) }
          });
      }
  }
  // P-67.1.1: an acid of phosphorus as a functional parent, its organyl groups prefixes without
  // locants (fenilfosfonico, after the class word). P-67.1.3.2: the anion of a partial ester cites
  // its hydrogen atoms (dihidrogenofosforico, for di-hidrogenofosfato).
  for (const { parent: kind } of PHOSPHORUS_ACIDS) {
    const { suffix } = IUPAC_SUFFIX_FORMS[kind];
    if (!text.endsWith(suffix)) continue;
    const before = text.slice(0, -suffix.length),
      acidHydrogens = [1, 2].find(count => before === hydrogenPrefix(count)) ?? 0;
    readings.push({
      prefixText: acidHydrogens ? '' : before,
      hydride: { length: 1, cyclic: false, aromatic: false, mononuclear: 'P', positionsEquivalent: true },
      parent: { kind, doubles: [], triples: [], locants: [1], acidHydrogens }
    });
  }
  // P-21.1, P-44.1.2: a substituted mononuclear parent senior to carbon, its prefixes without
  // locants (tetrametilsilano, trimetilfosfano).
  for (const entry of MONONUCLEAR_STEMS) {
    const stem = entry.parent;
    if (!text.endsWith(stem + 'o') || text.length <= stem.length + 1) continue;
    const marked = readStemMark(text.slice(0, -(stem.length + 1)), entry);
    if (!marked) continue;
    readings.push({
      prefixText: marked.before,
      hydride: {
        length: 1,
        cyclic: false,
        aromatic: false,
        mononuclear: marked.symbol,
        positionsEquivalent: true
      },
      parent: { kind: null, doubles: [], triples: [], locants: [] }
    });
  }
  // P-62.2.1.3, P-63.1.3, P-68.2.5: with a suffix (trimetilsilanol, 1,1,1-trimetilsilanamina, ácido
  // silanocarboxílico).
  for (const entry of MONONUCLEAR_STEMS)
    for (let at = text.indexOf(entry.parent); at >= 0; at = text.indexOf(entry.parent, at + 1)) {
      const marked = readStemMark(text.slice(0, at), entry);
      if (!marked) continue;
      const stem = entry.parent,
        hydride = {
          length: 1,
          cyclic: false,
          aromatic: false,
          mononuclear: marked.symbol,
          positionsEquivalent: true
        },
        after = text.slice(at + stem.length),
        // On one atom several suffixes take no locants (metilsilanotriol).
        lone = /^o?/.exec(after)[0],
        spelled = SUFFIX_SPELLINGS.get(after) ?? SUFFIX_SPELLINGS.get(after.slice(lone.length)),
        spelling = SUFFIX_SPELLINGS.has(after) ? after : after.slice(lone.length);
      if (
        !spelled ||
        !['attached', 'heteroatom'].includes(suffixForm(spelled.kind).form) ||
        suffixForm(spelled.kind).charge ||
        suffixForm(spelled.kind).skeletal ||
        (spelling === after ? '' : 'o') !== (suffixNeedsLinkingVowel(spelling) ? 'o' : '')
      )
        continue;
      readings.push({
        prefixText: marked.before.replace(/-$/, ''),
        hydride,
        parent: { kind: spelled.kind, doubles: [], triples: [], locants: Array(spelled.count).fill(1) }
      });
    }
  // P-73.1.1.1, P-72.2.2.1, P-72.3: a mononuclear parent ion, its prefixes without locants
  // (trimetilsulfânio, difenilfosfaneto, tetrafenilboranueto).
  for (const { word, kind, el } of MONONUCLEAR_ION_WORDS)
    if (text.endsWith(word))
      readings.push({
        prefixText: text.slice(0, -word.length),
        hydride: { length: 1, cyclic: false, aromatic: false, mononuclear: el, positionsEquivalent: true },
        parent: { kind, doubles: [], triples: [], locants: [1] }
      });
  for (const [spelling, hydride, parent, retained] of RETAINED_PARENTS)
    if (text.endsWith(spelling))
      pushChainReading({ prefixText: text.slice(0, -spelling.length), hydride, parent, retained });
  for (const [stem, hydride] of IUPAC_HYDRIDE_STEMS)
    for (let at = text.indexOf(stem); at >= 0; at = text.indexOf(stem, at + 1)) {
      // An acyclic stem preceded by "ciclo" belongs to the cyclic reading.
      if (!hydride.cyclic && text.slice(Math.max(0, at - 5), at) === 'ciclo') continue;
      const parent = readHydrideEnding(text.slice(at + stem.length), hydride);
      if (parent) pushChainReading({ prefixText: text.slice(0, at), hydride, parent });
    }
  return readings;
  // P-31.2.4.1: benzene takes the prefixes "desidro" (1,2-didesidrobenzeno, 3,4-didesidrofenol).
  function pushChainReading(reading) {
    const taken = reading.hydride.aromatic ? takeDehydroPrefixes(reading.prefixText) : null;
    readings.push(
      taken?.dehydro.length
        ? {
            ...reading,
            prefixText: taken.rest,
            hydride: { ...reading.hydride, dehydro: taken.dehydro, positionsEquivalent: false }
          }
        : reading
    );
  }
}
/* Reads the ending of a substituent prefix after the stem of an acyclic `hydride`:
   {attachment, doubles, triples}, or null. */
function readFreeValenceEnding(text, hydride) {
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
const ASSEMBLY_SUFFIX = new RegExp(`^-(${ASSEMBLY_LOCANT}(?:,${ASSEMBLY_LOCANT})*)-(.+)$`);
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
    else if (hydride.cyclic && !hydride.aromatic && (name === stem + 'ilideno' || name === stem + 'iliden'))
      return { type: 'monocycle', size: hydride.length, ylidene: true };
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
  // 2′H,3H-2,3′-bifuranilideno.
  const ylidene = /^(.+)ilideno?$/.exec(name);
  if (ylidene)
    for (const vowel of ['o', 'a', '']) {
      const unit = readAssemblyComponent(ylidene[1] + vowel);
      if (unit && ['heteromonocycle', 'fused'].includes(unit.type)) return { ...unit, ylidene: true };
    }
  for (const { at, end, system } of readNamedRingSystems(name)) {
    const ending = name.slice(end),
      // 2,2′-bi(biciclo[2.2.1]heptanilideno), 1,1′-bi(ciclododecilideno).
      free = system.stem.startsWith('ciclo') ? 'iliden' : 'aniliden';
    if (at === 0 && ['ano', 'an', free + 'o', free].includes(ending))
      return {
        type: 'system',
        stem: system.stem,
        replacement: system.replacement,
        ...(ending.startsWith(free) ? { ylidene: true } : {})
      };
  }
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
    // [1,1′-bi(ciclo-hexan)]-1-eno, [1,1′-bi(ciclo-hexan)]-3-en-1-ol.
    const unsaturation =
      tail &&
      ['monocycle', 'system'].includes(assembly.unit.type) &&
      readWholeUnsaturation(tail, '', item => assemblyReadLocant(assembly.count, readLocant(item)));
    if (unsaturation) {
      const { doubles, triples, rest } = unsaturation;
      let ending = { kind: null, locants: [] };
      if (rest !== 'o') {
        const suffixPart = ASSEMBLY_SUFFIX.exec(rest.replace(/^o/, '')),
          found = suffixPart && SUFFIX_SPELLINGS.get(suffixPart[2]),
          locants =
            found &&
            suffixPart[1].split(',').map(item => assemblyReadLocant(assembly.count, readLocant(item)));
        if (
          !found ||
          locants.length !== found.count ||
          locants.some(Number.isNaN) ||
          suffixForm(found.kind).form === 'chainEnd' ||
          rest.startsWith('o') !== suffixNeedsLinkingVowel(suffixPart[2])
        )
          continue;
        ending = { kind: found.kind, locants };
      }
      readings.push({
        prefixText,
        hydride: assemblyHydride({ ...assembly, added }),
        parent: { ...ending, doubles, triples }
      });
      continue;
    }
    if (tail !== null) {
      // P-14.7.2: added hydrogen after the suffix locants (P-31.2.3.3.5).
      const addedText = ADDED_HYDROGEN.exec(tail),
        suffixPart = ASSEMBLY_SUFFIX.exec(addedText ? tail.replace(addedText[0], addedText[1]) : tail);
      if (!suffixPart || !SUFFIX_SPELLINGS.has(suffixPart[2])) continue;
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
/* P-26: a phane, "<prefixes><hydro><indicated hydrogen>-<"a" prefixes>-<amplificants><skeleton>fan<ending>":
   1,7(1),3,5(1,4)-tetrabenzena-heptafano, 1¹H-1(2)-azepina-7(4)-piridina-3,5(1,4)-dibenzena-heptafano,
   2,6-dioxa-…-fano-1⁴,7²-diol. The locants are read as phaneReadLocant gives them. */
const PHANE_NODES = `\\d+(?:,\\d+)*\\(${LOCANTS}\\)`;
const PHANE_NODE_SETS = new RegExp(`(\\d+(?:,\\d+)*)\\((${LOCANTS})\\)`, 'g');
const PHANE_HEAD = new RegExp(`(?<![\\d⁰¹²³⁴⁵⁶⁷⁸⁹′,(])(${PHANE_NODES}(?:,${PHANE_NODES})*)-`, 'g');
const PHANE_BOND_LOCANT = `${LOCANT_PATTERN}(?:\\(${LOCANT_PATTERN}\\))?`,
  PHANE_BOND_LOCANTS = `${PHANE_BOND_LOCANT}(?:,${PHANE_BOND_LOCANT})*`;
const PHANE_UNSATURATION = new RegExp(
  `^(?:o?-(${PHANE_BOND_LOCANTS})-(${MULTIPLIER})?en)?(?:o?-(${PHANE_BOND_LOCANTS})-(${MULTIPLIER})?in)?(?=o|-|il)`
);
const INDICATED_HYDROGEN_END = new RegExp(`(?:^|-)(${LOCANT_PATTERN}h(?:,${LOCANT_PATTERN}h)*)$`);
/* The unit of an amplificant by its name, without the multiplying prefix: {unit, count} for the `count`
   its nodes give, or null. */
function readAmplificant(text, count) {
  const names = [text];
  if (count > 1) {
    const multiplier = IUPAC_MULTIPLIERS[count],
      complex = [{ 2: 'bis', 3: 'tris' }[count], multiplier + 'quis', multiplier + 'cis'];
    names.length = 0;
    if (text.startsWith(multiplier)) names.push(text.slice(multiplier.length));
    for (const word of complex)
      if (word && text.startsWith(word)) names.push(text.slice(word.length).replace(/^\((.+)\)$/, '$1'));
  }
  for (const name of names) {
    if (!name.endsWith('a')) continue;
    // The locants of a heteromonocycle are in brackets (P-26.4.2.2), read as parentheses.
    const base = name.slice(0, -1).replace(/^[([](\d[^()[\]]*)[)\]]/, '$1-');
    if (base === 'benzen') return { type: 'benzene', size: 6 };
    for (const vowel of ['o', 'a', '']) {
      const unit = readAssemblyComponent(base + vowel);
      if (unit && unit.type !== 'benzene' && amplificantName(unit)) return unit;
    }
  }
  return null;
}
function readPhaneNames(text) {
  const readings = [];
  for (let end = text.indexOf('fan'); end >= 0; end = text.indexOf('fan', end + 1)) {
    const body = text.slice(0, end);
    if (!phaneStemsAt(body).length) continue;
    // The heads at the level of the name, not inside a prefix.
    const depths = [];
    let depth = 0;
    for (const ch of body) {
      depths.push(depth);
      if (ch === '(') depth++;
      else if (ch === ')') depth--;
    }
    if (depth) continue;
    const heads = [...body.matchAll(PHANE_HEAD)].filter(match => !depths[match.index]);
    for (let first = 0; first < heads.length; first++) {
      const amplificants = [],
        own = heads.slice(first);
      let skeleton = null;
      const valid = own.every((head, k) => {
        const last = k === own.length - 1,
          whole = body.slice(head.index + head[0].length, last ? body.length : own[k + 1].index),
          nodes = [],
          attachments = [];
        for (const [, at, cited] of head[1].matchAll(PHANE_NODE_SETS))
          for (const node of at.split(',')) {
            nodes.push(+node);
            attachments.push(cited.split(',').map(readLocant));
          }
        // The last amplificant is followed by the skeleton, whose stem may be read in more than one way.
        for (const stemAt of last ? phaneStemsAt(whole) : [{ at: whole.length }]) {
          if (last) skeleton = stemAt.skeleton;
          const unit = readAmplificant(whole.slice(0, stemAt.at).replace(/-$/, ''), nodes.length);
          if (!unit) continue;
          amplificants.push({ unit, nodes, attachments });
          return true;
        }
        return false;
      });
      if (!valid || !skeleton) continue;
      const before = body.slice(0, own[0].index).replace(/-$/, '');
      const rest = text.slice(end + 'fan'.length);
      for (const reading of replacementReadings(before)) {
        const replaced = reading.atoms.map(([loc, element]) => [phaneReadLocant(loc), element]),
          outside = before.slice(0, before.length - reading.text.length).replace(/-$/, ''),
          hydrogenMatch = INDICATED_HYDROGEN_END.exec(outside),
          indicated = hydrogenMatch
            ? hydrogenMatch[1].split(',').map(item => phaneReadLocant(readLocant(item.slice(0, -1))))
            : [],
          beforeHydrogen = hydrogenMatch ? outside.slice(0, hydrogenMatch.index) : outside,
          hydroMatch = HYDRO_PREFIXES.exec(beforeHydrogen),
          hydro = hydroMatch?.[1] ? readHydroLocants(hydroMatch)?.map(phaneReadLocant) : [];
        if (!hydro || [...replaced.map(([loc]) => loc), ...indicated, ...hydro].some(Number.isNaN)) continue;
        readings.push({
          prefixText: (hydroMatch?.[1]
            ? beforeHydrogen.slice(0, beforeHydrogen.length - hydroMatch[0].length)
            : beforeHydrogen
          ).replace(/-$/, ''),
          phane: { skeleton, amplificants, indicated, hydro, added: [], replaced },
          rest
        });
      }
    }
  }
  return readings;
}
/* The skeletons that may end `text`: [{at, skeleton}]. */
function phaneStemsAt(text) {
  const found = [];
  for (const [root, size] of IUPAC_ROOTS)
    if (text.endsWith(root + 'a')) {
      const at = text.length - root.length - 1,
        before = text.slice(0, at);
      if (before.endsWith('ciclo'))
        found.push({ at: at - 'ciclo'.length, skeleton: { type: 'cyclic', size } });
      const system = /[a-z]*(?:ciclo|espiro)[([]([^()[\]]*)[)\]]$/.exec(before);
      if (system)
        for (const { at: from, end, system: read } of readNamedRingSystems(
          text.slice(system.index, -1).replace('(', '[').replace(')', ']')
        ))
          if (end === text.length - 1 - system.index && !read.replacement)
            found.push({ at: system.index + from, skeleton: { type: 'system', size, stem: read.stem } });
      found.push({ at, skeleton: { type: 'linear', size } });
    }
  return found.filter(({ skeleton }) => phaneStem(skeleton));
}
function readPhaneParents(text) {
  if (!text.includes('fan')) return [];
  return readPhaneNames(text).flatMap(({ prefixText, phane, rest: whole }) => {
    const added = ADDED_HYDROGEN.exec(whole),
      rest = added ? whole.replace(added[0], added[1]) : whole,
      multiple = PHANE_UNSATURATION.exec(rest),
      locantsOf = (cited, multiplier) => {
        const locants = cited ? cited.split(',').map(phaneReadBondLocant) : [];
        return locants.length === (cited ? MULTIPLIER_COUNTS[multiplier] || 1 : 0) ? locants : null;
      },
      doubles = multiple ? locantsOf(multiple[1], multiple[2]) : [],
      triples = multiple ? locantsOf(multiple[3], multiple[4]) : [],
      hydride = {
        length: 0,
        cyclic: true,
        aromatic: false,
        namedSaturation: true,
        positionsEquivalent: false,
        phane: {
          ...phane,
          added: added ? added[2].split(',').map(item => phaneReadLocant(readLocant(item.slice(0, -1)))) : []
        }
      },
      parent = doubles && triples && readHydrideEnding(rest.slice(multiple?.[0].length ?? 0), hydride);
    if (!parent) return [];
    const locants = parent.locants.map(phaneReadLocant);
    if ([...doubles, ...triples, ...locants, ...hydride.phane.added].some(Number.isNaN)) return [];
    return [{ prefixText, hydride, parent: { ...parent, doubles, triples, locants } }];
  });
}
/* P-29.3, P-26: a phane group, "<phane>-<locant>-il": [{prefixText, phane, doubles, triples,
   attachment}]. */
export function readPhaneGroups(text) {
  if (!text.includes('fan')) return [];
  return readPhaneNames(text).flatMap(({ prefixText, phane, rest }) => {
    const multiple = PHANE_UNSATURATION.exec(rest),
      located = new RegExp(`^-(${LOCANT_PATTERN})-il$`).exec(rest.slice(multiple?.[0].length ?? 0));
    if (!located) return [];
    const locantsOf = cited => (cited ? cited.split(',').map(phaneReadBondLocant) : []);
    return [
      {
        prefixText,
        phane,
        doubles: locantsOf(multiple?.[1]),
        triples: locantsOf(multiple?.[3]),
        attachment: phaneReadLocant(readLocant(located[1]))
      }
    ];
  });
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
    const { ylidene, ...unit } = readAssemblyComponent(componentText) ?? {};
    if (!unit.type || (ylidene && count > 2)) continue;
    // P-31.2.3.3.5: hydro prefixes before the assembly name, each locant cited.
    const taken = takeHydrogenationPrefixes(before);
    if (!taken || (taken.hydro && !taken.hydro[1])) continue;
    const own = locants => locants?.map(loc => assemblyReadLocant(count, loc)),
      hydro = own(taken.hydro ? readHydroLocants(taken.hydro) : []),
      dehydro = own(taken.dehydro),
      outside = taken.prefixText;
    if (!hydro || [...hydro, ...dehydro].some(Number.isNaN)) continue;
    // P-28.4: "a" prefixes in front of a hydrocarbon assembly of von Baeyer or spiro systems or of
    // monocycles of more than ten members.
    const replaceable = unit.type === 'system' || (unit.type === 'monocycle' && unit.size > 10);
    for (const reading of replaceable ? replacementReadings(outside) : [{ text: '', atoms: [] }]) {
      const replaced = reading.atoms.map(([loc, element]) => [assemblyReadLocant(count, loc), element]);
      if (replaced.some(([loc]) => Number.isNaN(loc))) continue;
      readings.push({
        prefixText: outside.slice(0, outside.length - reading.text.length).replace(/-$/, ''),
        assembly: {
          ...{ count, unit, junctions, indicated, hydro, dehydro, replaced },
          ...(ylidene ? { ylidene } : {})
        },
        tail
      });
    }
  }
  return readings;
}
