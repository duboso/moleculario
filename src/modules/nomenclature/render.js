import { GROUP_LETTERS } from './peroxy-groups.js';
import { chainEndPair, hasLonePlaces, heteroChainNamed, isReversible } from './hetero-chains.js';
import { baseElement, lambdaOf } from './bonding-numbers.js';
import {
  MONONUCLEAR_ANION_STEMS,
  MONONUCLEAR_CATION_STEMS,
  MONONUCLEAR_YLIUM_STEMS,
  mononuclearParentStem,
  withMultipleBonds,
  citeComponentBond,
  CHALCOGENIDE_WORDS
} from './lexicon.js';
import { citeStereodescriptor, enclosingStereodescriptors } from './stereodescriptors.js';
import {
  IUPAC_MULTIPLIERS,
  anionName,
  citeLocant,
  hydrogenPrefix,
  parentBase,
  unsaturatedHydrideBase
} from './lexicon.js';
import { heteromonocycleHydrideName, hydroPrefix, withDehydroPrefixes } from './heteromonocycles.js';
import { fusedHydrideSpelling } from './fused-rings.js';
import { ringAssemblyName } from './ring-assemblies.js';
import { phaneName } from './phanes.js';
import {
  fullySubstituted,
  iminesFillParent,
  loneSuffixLocant,
  prefixLocantsImplied,
  suffixFillsPair,
  suffixFillsRing,
  ureaPrefixLocants
} from './locant-omission.js';
import {
  citeOrganylGroup,
  citePrefix,
  citeUnlocatedLaterPrefix,
  comparePrefixes,
  enclose,
  groupPrefixLocants,
  multipliedPrefix,
  placementIsImplied
} from './name-tree.js';
import { canOmitSuffixLocantForSymmetry, parentIsVertexTransitive, sameLocantSet } from './numbering.js';
import {
  IUPAC_ACID_SUFFIX_KINDS,
  acidClassWord,
  groupEnding,
  isLetteredSuffix,
  IUPAC_MAX_MULTIPLIER_COUNT,
  IUPAC_N_SUBSTITUTABLE_SUFFIX_KINDS,
  IUPAC_RETAINED_BENZENE_PARENTS,
  IUPAC_SUFFIX_BY_KIND,
  oxygenKind,
  retainedChainParent,
  suffixDoubleBonded,
  suffixForm,
  suffixNeedsLinkingVowel
} from './suffixes.js';
import { samePrefix } from './implied-locants.js';
import { comparePrefixLocants, beginsWithLocant } from './locants.js';
function linkedSuffix(base, locants, suffix, vowel = 'o', cite = citeLocant, closing = '') {
  return (
    base +
    (suffixNeedsLinkingVowel(suffix) ? vowel : '') +
    closing +
    '-' +
    locants.map(cite).join(',') +
    '-' +
    suffix
  );
}
/* Cites the prefixes of a name in alphanumerical order (P-14.5) with their locants, including
   those on a suffix nitrogen (nitrogenPrefixes: [{loc: 'N', 'N′', 'N1'…, prefix}]). When locants
   are omitted, P-16.5.1.3 encloses every prefix after the first. `spans`, when given, receives the
   place of each prefix in the text (see renderSubstitutiveNameParts). */
export function citeNamePrefixes(groups, nitrogenPrefixes, omitPrefixLocants, spans = null) {
  const locants = new Map(),
    add = (prefix, locant) => {
      if (!locants.has(prefix)) locants.set(prefix, []);
      locants.get(prefix).push(locant);
    };
  for (const [prefix, numeric] of groups) for (const locant of numeric) add(prefix, locant);
  for (const { loc, prefix } of nitrogenPrefixes) add(prefix, loc);
  if ([...locants.values()].some(list => list.length > IUPAC_MAX_MULTIPLIER_COUNT)) return null;
  const entries = [...locants]
    .map(([prefix, list]) => [prefix, list.sort(comparePrefixLocants)])
    .sort((a, b) => comparePrefixes(a[0], b[0]) || comparePrefixLocants(a[1], b[1]));
  let text = '',
    previousUnlocated = false,
    unlocatedCount = 0;
  for (const [prefix, list] of entries) {
    const unlocated = omitPrefixLocants && list.every(locant => typeof locant === 'number');
    const part = unlocated
      ? unlocatedCount++
        ? citeUnlocatedLaterPrefix(prefix, list.length)
        : multipliedPrefix(prefix, list.length)
      : citePrefix(prefix, list);
    if (!part) return null;
    text += (text && !(unlocated && previousUnlocated) ? '-' : '') + part;
    spans?.push({ part: 'prefix', prefix, start: text.length - part.length, end: text.length });
    previousUnlocated = unlocated;
  }
  return text;
}
/* Table 7.5 (P-73.3.2): the retained cations, by their λ names, which take prefixes in the same positions
   (2,4,6-trifenilpirílio). */
const RETAINED_YLIUM_CATIONS = new Map([
  ['1λ⁴-piran-1-ilio', 'pirilio'],
  ['1λ⁴-tiopiran-1-ilio', 'tiopirilio'],
  ['1λ⁴-selenopiran-1-ilio', 'selenopirilio'],
  ['1λ⁴-teluropiran-1-ilio', 'teluropirilio'],
  ['10λ⁴-xanten-10-ilio', 'xantilio'],
  ['10λ⁴-tioxanten-10-ilio', 'tioxantilio'],
  ['10λ⁴-selenoxanten-10-ilio', 'selenoxantilio'],
  ['10λ⁴-teluroxanten-10-ilio', 'teluroxantilio']
]);
/* P-65.1.1.1: oxamic acid and its anion, by their systematic names. With substituents the names are systematic, as in
   P-65.1.6.2: anilino(oxo)acetic acid. */
const OXAMIC_NAMES = new Map([
  ['amino(oxo)acetico', 'oxamico'],
  ['amino(oxo)acetato', 'oxamato']
]);
/* The name of one of them with its systematic name instead, for the reader. */
export const expandOxamic = name => [...OXAMIC_NAMES].find(([, retained]) => retained === name)?.[0] ?? name;
const RETAINED_YLIUM_WORD = new RegExp(
  `-?(${[...RETAINED_YLIUM_CATIONS.values()].sort((a, b) => b.length - a.length).join('|')})$`
);
/* A name that ends in one of them, with its λ name instead, for the reader. */
export function expandRetainedYlium(name) {
  return name.replace(RETAINED_YLIUM_WORD, (_, word, at) => {
    const [systematic] = [...RETAINED_YLIUM_CATIONS].find(([, retained]) => retained === word);
    return (at ? '-' : '') + systematic;
  });
}
/* P-14.3.4.6, P-64.2.2.4: the suffix of a ketene has one possible place (etenona, dibromoetenona). */
const suffixFillsKetene = (kind, length, cyclic, doubles, locants) =>
  oxygenKind(kind) === 'ketone' && !cyclic && length === 2 && doubles.length === 1 && locants.length <= 2;
function contractedYlium(kind, suffixLocs, base, doubles, triples, aromatic, plain) {
  return (
    kind === 'ylium' &&
    plain &&
    !aromatic &&
    !doubles.length &&
    !triples.length &&
    suffixLocs.length === 1 &&
    suffixLocs[0] === 1 &&
    base.endsWith('an') &&
    !Object.values(MONONUCLEAR_YLIUM_STEMS).includes(base)
  );
}
/* `isotopes` of a description is {parent, suffix}, their texts; with `uncited`, the name has the locants they make
   necessary but not the descriptors themselves (name-parts.js).
   P-82.2.1: the isotope descriptors before the parent hydride, after its hydro prefixes, and before the suffix,
   after its locants: 2,3-di-hidro(¹⁵N)-1H-indol, etan-1-(²H)ol. */
function citeIsotopesIn(body, suffixStart, { parent, suffix }, prefix) {
  let text = body;
  if (suffix) {
    const at = suffixStart + (/^-?(?:[^a-z]*-)?/.exec(body.slice(suffixStart))?.[0].length ?? 0);
    text = body.slice(0, at) + `(${suffix})` + body.slice(at);
  }
  const leading = prefix && beginsWithLocant(text) ? '-' : '';
  if (!parent) return leading + text;
  const hydro = /^(?:\d[^-]*-)?[a-z]+hidro/.exec(text)?.[0] ?? '',
    rest = text.slice(hydro.length);
  return (hydro && leading) + hydro + `(${parent})` + (/^\d/.test(rest) ? '-' : '') + rest;
}
const NO_SUFFIX = Object.freeze({ kind: null, locants: [], nitrogenPrefixes: [] });
/* Whether an isotope descriptor in the parent has a locant. P-82.6.1.1: one cited locant makes the others cited,
   1-(⁷⁹Br)bromo(2-¹³C)benzeno, (2-¹³C)etan-1-ol. */
const citesIsotopeLocant = isotopes => /\d-/.test(isotopes?.parent ?? '');
/* Retained names of chains with their suffix (acetic acid, formamide…), within the substitution each one admits; an
   acid halide is named from the acyl group of the acid (acetyl chloride). Null for another parent. */
function retainedChainWithin({ prefixes, suffix, skeleton, isotopes, suffixLocantsCited }) {
  const { kind, locants, nitrogenPrefixes = [] } = suffix,
    { length, cyclic, aromatic, doubles, triples } = skeleton;
  if (cyclic || aromatic || doubles.length || triples.length || suffixLocantsCited || isotopes?.suffix)
    return null;
  const retained = retainedChainParent(kind, length, locants.length || 1);
  return retained &&
    // Propoxide is propan-1-olate.
    (locants[0] ?? 1) === 1 &&
    (retained.substitution === 'all' ||
      (retained.substitution === 'nitrogen' && !prefixes.length) ||
      !(prefixes.length + nitrogenPrefixes.length))
    ? retained
    : null;
}
/* P-14.3.4: locants are omitted on a mononuclear parent and on the one free carbon of a retained
   chain (chloroacetic acid), except that with a suffix bearing a substitutable nitrogen the
   carbon locant is cited to tell it from N (1-phenylmethanamine, 2-chloroacetamide).
   P-14.3.4.5, P-14.3.4.6: and where the substitution of the parent implies them
   (heptafluorobutanoic acid, chlorotrioxetane; locant-omission.js). */
function omitsPrefixLocants(name, retained) {
  const { prefixes, suffix, skeleton, isotopes, positionsEquivalent = true } = name,
    { kind, locants, nitrogenPrefixes = [] } = suffix,
    { length, cyclic, doubles, triples } = skeleton,
    nitrogenSuffix = IUPAC_N_SUBSTITUTABLE_SUFFIX_KINDS.includes(kind);
  if (citesIsotopeLocant(isotopes)) return false;
  return (
    name.prefixLocantsImplied ||
    ((length === 1 || retained?.substitution === 'all') && !cyclic && !nitrogenSuffix) ||
    // P-14.3.3: not beside cited suffix locants (1-feniletano-1,2-diol).
    (prefixes.length + nitrogenPrefixes.length === 1 &&
      !nitrogenSuffix &&
      locants.length < 2 &&
      positionsEquivalent &&
      parentIsVertexTransitive(length, cyclic, doubles, triples, locants))
  );
}
/* The parent hydride with its suffix: {body, suffixStart}, the place where the suffix begins, with its locants; null
   when there are too many suffixes. */
function suffixedHydride(name) {
  const { prefixes, suffix, skeleton, base, vowel = 'o', closing = '', isotopes } = name,
    { positionsEquivalent = true, addedHydrogen = [] } = name,
    { length, cyclic, doubles, triples } = skeleton,
    { kind } = suffix,
    form = suffixForm(kind)?.form;
  // A name that ends in a bracket keeps it after the final vowel, elided or not
  // (espiro[ciclo-hexano-1,1′-inden]-3′-ol, P-24.5.1).
  if (!form) {
    const hydride = base + vowel + closing;
    return { body: hydride, suffixStart: hydride.length };
  }
  const locants = suffix.locants.length ? suffix.locants : [1],
    ending = IUPAC_SUFFIX_BY_KIND[kind][locants.length];
  if (!ending) return null;
  const hydride = base + (suffixNeedsLinkingVowel(ending) ? vowel : '') + closing,
    joined = () => hydride + (isLetteredSuffix(ending) ? '-' : '') + ending,
    // P-14.7.2: added hydrogen in parentheses after the suffix locants, 2(1H), 2,4(1H,3H).
    citeSuffixLocant = (loc, k, all) =>
      citeLocant(loc) +
      (addedHydrogen.length && k === all.length - 1
        ? '(' + addedHydrogen.map(added => citeLocant(added) + 'H').join(',') + ')'
        : '');
  let body;
  if (form === 'chainEnd') {
    // These suffixes include the chain-end carbon, so on an acyclic chain two of them can
    // only occupy both ends and need no locants (hexanedioic acid, hexanedial; P-31.1.4.2.4).
    const terminalPair = !cyclic && locants.length === 2 && length > 1 && sameLocantSet(locants, [1, length]);
    body =
      !name.suffixLocantsCited && (locants.length === 1 || terminalPair)
        ? joined()
        : linkedSuffix(base, locants, ending, vowel, citeLocant, closing);
  } else {
    // P-14.3.4: a lone suffix on a parent whose positions are all equivalent needs no locant,
    // unless substituent prefixes are also cited (ethanol, benzenethiol; 2-chloroethan-1-ol).
    // On a mononuclear parent no locant is ever cited (P-14.3.4.1: fenilmetanol).
    const mononuclear = !cyclic && length === 1;
    body =
      mononuclear ||
      name.suffixPlacesImplied ||
      suffixFillsKetene(kind, length, cyclic, doubles, locants) ||
      (!prefixes.length &&
        positionsEquivalent &&
        !citesIsotopeLocant(isotopes) &&
        canOmitSuffixLocantForSymmetry(length, cyclic, doubles, triples, locants))
        ? joined()
        : linkedSuffix(base, locants, ending, vowel, citeSuffixLocant, closing);
  }
  // Without the hyphen between them.
  return { body, suffixStart: hydride.length + (body[hydride.length] === '-' ? 1 : 0) };
}
/* The retained name of a parent and its suffix, one word: benzoic acid, phenol, aniline…; acetic acid, formamide…
   (`retainedChain`); null for the others. */
function retainedWordFor(
  { suffix, skeleton, base, isotopes, positionsEquivalent = true },
  retainedChain,
  body
) {
  const { kind, locants } = suffix,
    { aromatic, doubles, triples, dehydro = [] } = skeleton,
    benzene =
      aromatic && !isotopes?.suffix && locants.length === 1 && locants[0] === 1
        ? IUPAC_RETAINED_BENZENE_PARENTS[kind]
        : null;
  // 3,4-didesidrofenol.
  if (benzene) return withDehydroPrefixes(dehydro, benzene);
  if (retainedChain) return retainedChain.name;
  // P-73.2.2.1, P-29.2: a saturated chain or monocycle with the cation at position 1 takes the
  // contracted form of its substituent group (metílio, propílio, ciclobutílio).
  if (contractedYlium(kind, locants, base, doubles, triples, aromatic, positionsEquivalent))
    return base.slice(0, -'an'.length) + IUPAC_SUFFIX_BY_KIND.ylium[1];
  return RETAINED_YLIUM_CATIONS.get(body) ?? null;
}
/* The name without its class word and its stereodescriptors. `name`:
     prefixes, suffix, isotopes   as in the description
     skeleton                     {length, cyclic, aromatic, doubles, triples, dehydro}
     base, vowel, closing         the spelling of the parent hydride, without its final vowel
     positionsEquivalent          false when the positions of the hydride are told apart by something not in `skeleton`
     addedHydrogen                the locants of the added hydrogen
     prefixLocantsImplied, suffixPlacesImplied, nitrogenLocantsImplied   the locants the structure implies
     suffixLocantsCited           the locants of the suffix are cited even at the ends of a chain
     centerLocant                 the symbol that is the locant of a mononuclear parent beside N
   `spans` as in renderSubstitutiveNameParts. */
function renderName(name, spans = null) {
  const { prefixes, suffix, isotopes = null, centerLocant = null, nitrogenLocantsImplied = false } = name,
    { nitrogenPrefixes = [], forms = null } = suffix,
    groups = groupPrefixLocants(prefixes);
  if ([...groups.values()].some(locs => locs.length > IUPAC_MAX_MULTIPLIER_COUNT)) return null;
  const retainedChain = retainedChainWithin(name),
    omitPrefixLocants = omitsPrefixLocants(name, retainedChain);
  // P-68.3.2.3.1, P-74.2.1.5: beside N, the atom of a mononuclear parent takes its symbol
  // (N-etil-P,P,P-trifenil-λ⁵-fosfanimina).
  if (centerLocant && !omitPrefixLocants)
    for (const [cited, locants] of groups) groups.set(cited, Array(locants.length).fill(centerLocant));
  // P-62.3.1.4, P-68.4.3.7: no locants when the prefixes can only be on the nitrogen atoms.
  if (nitrogenLocantsImplied)
    for (const { prefix: cited } of nitrogenPrefixes) groups.set(cited, [...(groups.get(cited) ?? []), 1]);
  let prefix = citeNamePrefixes(
    groups,
    nitrogenLocantsImplied ? [] : nitrogenPrefixes,
    omitPrefixLocants || nitrogenLocantsImplied,
    spans
  );
  if (prefix === null) return null;
  const written = suffixedHydride(name);
  if (!written) return null;
  const { suffixStart } = written,
    retainedWord = retainedWordFor(name, retainedChain, written.body);
  let body = retainedWord ?? written.body;
  // P-65.1.7, P-66.1.1.4.4: the group formed from the acid, amide or hydrazide (acetil, propanamido).
  if (forms) {
    body = groupEnding(body, forms);
    if (!body) return null;
  }
  // P-65.1.1.1: oxamic acid, a retained name of the two prefixes and the acid together.
  let included = [];
  if (!isotopes && OXAMIC_NAMES.has(prefix + body)) {
    included = spans?.splice(0).map(span => span.prefix) ?? [];
    body = OXAMIC_NAMES.get(prefix + body);
    prefix = '';
  }
  // A hydride name that begins with locants (1H-pirrol, 1,3-tiazol) is separated by a hyphen.
  const start = prefix.length + (prefix && beginsWithLocant(body) ? 1 : 0),
    end = start + body.length;
  if (retainedWord !== null) spans?.push({ part: 'whole', included, start, end });
  else
    spans?.push(
      { part: 'parent', start, end: start + suffixStart },
      { part: 'suffix', start: start + suffixStart, end }
    );
  if ((isotopes?.parent || isotopes?.suffix) && !isotopes.uncited)
    return prefix + citeIsotopesIn(body, suffixStart, isotopes, prefix);
  return prefix + (start > prefix.length ? '-' : '') + body;
}
/* Writes a substitutive name from its description (see describeSubstitutiveName):
   stereodescriptors, prefixes, parent hydride with its unsaturation, suffix, and the class word
   "ácido" for acids (P-65.1.1). */
export function renderSubstitutiveName(description) {
  return renderDescription(description);
}
/* The name of a description with the place of its parts: {name, spans: [{part, start, end}]}, part
   being 'prefix' (with the prefix node), 'parent', 'suffix', 'whole' (a retained name of parent
   and suffix together, and of the prefix nodes in `included`), 'class' (the word "ácido"), 'oxide' or 'stereo' (with the descriptor). The
   spans of an ester are those of its acid: `ester` has the name of the acid and the organyl words
   of the ester, {acidName, organyls: [{prefix, start, end}]}. */
export function renderSubstitutiveNameParts(description) {
  const spans = [],
    ester = description.suffix.esterOrganyls?.length ? { acidName: null, organyls: [] } : null,
    name = renderDescription(description, spans, ester);
  return name && { name, ester, spans: spans.filter(({ start, end }) => end > start) };
}
function renderDescription(description, spans = null, ester = null) {
  const body = renderSubstitutiveBody(description, spans),
    { esterOrganyls = [], esterLocants = false, acidHydrogens = 0 } = description.suffix,
    { oxides = [], oxideElement = 'O' } = description.suffix;
  // P-62.5: an amine oxide, its amine followed by the class name with its N locant
  // (N,N-dimetilmetanamina N-óxido).
  const isOxide = Boolean(body) && oxides.length > 0,
    multiplier = oxides.length > 1 ? IUPAC_MULTIPLIERS[oxides.length] : '',
    name = isOxide
      ? `${body} ${oxides.map(citeLocant).join(',')}-${multiplier}${CHALCOGENIDE_WORDS[oxideElement]}`
      : body;
  if (isOxide) spans?.push({ part: 'oxide', start: body.length + 1, end: name.length });
  if (!name || !esterOrganyls.length) return name;
  if (ester) ester.acidName = name;
  return renderEsterName(name, esterOrganyls, esterLocants, acidHydrogens, ester?.organyls);
}
/* Whether a name has locants outside its enclosing marks. */
function hasOwnLocants(name) {
  let depth = 0;
  return Array.from(name).some(letter => {
    if ('([{'.includes(letter)) depth++;
    else if (')]}'.includes(letter)) depth--;
    return !depth && /[\dN]/.test(letter);
  });
}
/* P-14.3.4.4: on a chain of heteroatoms the prefix locants are left out when no other isomer has these
   prefixes (fenilhidrazina, metildissiloxano, octametiltrissiloxano, etilideno(metilideno)trifosfoxano). */
function chainPrefixLocantsImplied(chain, description) {
  return isReversible(chain)
    ? placementIsImplied(
        chain.room,
        description.prefixes.map(entry => entry.prefix),
        true
      )
    : prefixLocantsImplied({ ...description, stereo: [] }, samePrefix);
}
/* The name of an acid: the letters of its groups, all alike, and its adjective. */
const ACID_NAME = new RegExp(`^(?:(${GROUP_LETTERS})(?:,\\1)*-)?ácido (.*ico\\)*)$`);
/* P-65.6.3.2.1: an ester is named as its acid, with the anion name (-ic acid → -ate) followed by
   "de" and the organyl groups as separate words in alphanumerical order, listed with "e", with
   multiplying prefixes and, when they are needed, the locants of the acid groups they are on
   (P-65.6.3.3.2: butanodioato de dimetila, butano-1,1,3-tricarboxilato de 1,1-dietila e
   3-metila). P-67.1.3.2: the hydrogen atoms left in a partial ester are cited with the anion
   (di-hidrogenofosfato de metila); with an anion name that has prefixes (methyl hydrogen
   phenylphosphonate), the name is refused. */
function renderEsterName(acidName, organyls, citeLocants, acidHydrogens, spans = null) {
  // P-65.6.3.3.5: the letter of a thioic acid passes to the organyl groups (etanotioato de S-metila,
  // butanobis(tioato) de S,S-dimetila); it is not combined with numerical locants here.
  const [, letter, acid] = ACID_NAME.exec(acidName) ?? [];
  if (!acid || (letter && citeLocants)) return null;
  if (acidHydrogens && acid !== 'fosforico' && acid !== 'fosfonico') return null;
  const anion = hydrogenPrefix(acidHydrogens) + anionName(acid),
    groups = [...groupPrefixLocants(organyls)].sort(([left], [right]) => comparePrefixes(left, right)),
    words = groups.map(([prefix, locants]) => {
      const word = citeOrganylGroup(prefix, locants, citeLocants);
      // S-(2-hidroxietila), but S-metila (P-65.6.3.3.5: S-(2-cyanoethyl)…).
      return word && letter
        ? locants.map(() => letter).join(',') +
            '-' +
            (locants.length === 1 && (prefix.compound || /\d/.test(word)) ? enclose(word) : word)
        : word;
    });
  if (!words.every(Boolean)) return null;
  const name = anion + ' de ' + words.join(', ').replace(/, (?=[^ ]+$)/, ' e ');
  let from = (anion + ' de ').length;
  words.forEach((word, k) => {
    const start = name.indexOf(word, from);
    from = start + word.length;
    spans?.push({ prefix: groups[k][0], start, end: from });
  });
  return name;
}
/* Writes what comes before the prefixes of a name, the class word and the stereodescriptors
   (`unlocated`: without their locants), moving the spans already recorded past it. */
function withLeadingWords(name, classWord, stereo, unlocated, spans) {
  const [open, close] = stereo.length ? enclosingStereodescriptors(stereo) : ['', ''],
    opening = classWord + open,
    citations = stereo.map(item => citeStereodescriptor(item, { unlocated })),
    leading = opening + citations.join(',') + close;
  if (spans) {
    for (const span of spans) {
      span.start += leading.length;
      span.end += leading.length;
    }
    let start = opening.length;
    citations.forEach((text, k) => {
      spans.push({ part: 'stereo', descriptor: stereo[k], start, end: start + text.length });
      start += text.length + 1;
    });
    spans.push({ part: 'class', start: 0, end: classWord.trimEnd().length });
  }
  return leading + name;
}
/* The word before the name of an acid; a group formed from it has none. */
const classWordOf = ({ kind, locants, forms }) =>
  IUPAC_ACID_SUFFIX_KINDS.includes(kind) && !forms ? acidClassWord(kind, locants.length) : '';
/* P-14.3.4.2 (d): the locant of a lone multiple bond is omitted in any dinuclear chain, also
   substituted (chloroethene, ethenol, ethene-1,2-diyl), and in unsubstituted propene and
   propyne; P-31.1.3.1: and in an unsubstituted monocycle, where it is 1 (cyclohexene, but
   3-bromocyclohex-1-ene, P-14.4(e)). */
function omitsUnsaturationLocant({ parent, suffix, prefixes, isotopes }, freeValences) {
  const { length, cyclic, doubles, triples } = parent,
    unsubstituted = !suffix.kind && !prefixes.length && !freeValences;
  return (
    doubles.length + triples.length === 1 &&
    !citesIsotopeLocant(isotopes) &&
    (cyclic ? unsubstituted : length === 2 || (length === 3 && unsubstituted))
  );
}
/* The spelling of a parent hydride that is not a carbon chain or monocycle: {base, vowel, closing?}; undefined for one
   that is, null when it has no name. */
function hydrideSpelling(parent, suffixed) {
  const { length, doubles, triples } = parent;
  // A heteromonocycle is named by its own rules (P-22.2, heteromonocycles.js).
  if (parent.hetero) {
    const { elements, indicated, mancude } = parent.hetero;
    return (
      heteromonocycleHydrideName(
        elements,
        elements.map((_, k) => indicated.includes(k + 1)),
        mancude
      ) || null
    );
  }
  // A fused system (P-25), with its indicated hydrogen and hydro prefixes.
  if (parent.fused) {
    const spelling = fusedHydrideSpelling(parent.fused);
    return spelling && withMultipleBonds(spelling, doubles, triples, citeComponentBond);
  }
  // A von Baeyer system (P-23): skeletal replacement prefixes, stem and unsaturation endings
  // (P-31.1.4.2.4: 7-oxabiciclo[2.2.1]hept-2-eno).
  if (parent.system) {
    const base = unsaturatedHydrideBase(parent.system.stem, doubles, triples, { highestLocant: length });
    return base ? { base: parent.system.replacement + base, vowel: 'o' } : null;
  }
  // A ring assembly (P-28), enclosed in brackets before a suffix.
  if (parent.assembly) return ringAssemblyName({ ...parent.assembly, doubles, triples }, suffixed) || null;
  // A phane (P-26), its multiple bonds in its name.
  return parent.phane ? phaneName(parent.phane, doubles, triples) || null : undefined;
}
/* P-73.1.1.1: a mononuclear heteroatom parent (sulfan-, of sulfânio). */
function mononuclearBase(element, kind) {
  if (kind === 'ium') return MONONUCLEAR_CATION_STEMS[element];
  if (kind === 'ylium') return MONONUCLEAR_YLIUM_STEMS[element];
  return MONONUCLEAR_ANION_STEMS[kind]?.[element] ?? mononuclearParentStem(element);
}
/* P-73.5, P-74.1: the charged skeletal atoms are cited first, each suffix with its locants, and the last
   suffix follows them unelided (piridin-1-io-2-carboxilato, piperazin-4-io-1-ilio). The spelling of a hydride with
   them; null when one has no multiple. */
function withSkeletalIons({ base, vowel, closing = '' }, ions = []) {
  if (!ions.length) return { base, vowel, closing };
  const spellings = ions.map(ion => IUPAC_SUFFIX_BY_KIND[ion.kind][ion.locants.length]);
  if (spellings.some(spelling => !spelling)) return null;
  return {
    base:
      base +
      (suffixNeedsLinkingVowel(spellings[0]) ? vowel : '') +
      closing +
      ions.map(({ locants }, k) => `-${locants.map(citeLocant).join(',')}-${spellings[k]}`).join(''),
    vowel: '',
    closing: ''
  };
}
/* P-14.3.4.5: one prefix in every place, those of a suffix nitrogen included. */
const isFullySubstituted = (description, freeValences) =>
  Boolean(description.suffix.kind) &&
  !freeValences &&
  !description.stereo.length &&
  fullySubstituted(description, samePrefix);
/* P-68.3.1.2.1, P-21.2: an acyclic parent of heteroatoms, its multiple bond in its name
   (hidrazina, diazeno, dissilano, dissiloxano); P-14.3.4.4: its prefix locants are left out when no other isomer has
   these prefixes (fenilhidrazina, difenildiazeno, but 1,1-dimetilhidrazina).
   P-68.3.1.2.4: a hydrazine bears its suffixes in their attached form, with locants unless
   they and its positions are all equivalent (ácido hidrazinacarboxílico,
   N-fenilhidrazinacarboxamida, 2-metilhidrazina-1-carboxamida, hidrazina-1,2-dicarboxamida). */
function renderHeteroChainName(description, chain, freeValences, spans) {
  const { suffix, prefixes, stereo, isotopes } = description,
    { kind } = suffix;
  if (kind && suffixForm(kind)?.form === 'chainEnd') return null;
  if (stereo.some(d => !['E', 'Z'].includes(d.kind))) return null;
  const full = isFullySubstituted(description, freeValences),
    nitrogenSuffix = IUPAC_N_SUBSTITUTABLE_SUFFIX_KINDS.includes(kind);
  const name = renderName(
    {
      prefixes,
      suffix: kind ? suffix : NO_SUFFIX,
      skeleton: {
        length: chain.elements.length,
        cyclic: false,
        aromatic: false,
        doubles: [],
        triples: []
      },
      isotopes,
      base: chain.base,
      vowel: chain.vowel,
      positionsEquivalent: Boolean(kind) && !freeValences,
      // P-14.3.4.6, P-68.3.1.3: each atom of diazene has one place (fenildiazenocarbonitrila). P-14.3.4.3,
      // P-14.3.4.5: a lone suffix on one of two equivalent atoms, without other groups on them (ácido
      // dissiloxanocarboxílico) or with the same one in every place (pentametil-hidrazínio).
      suffixPlacesImplied:
        Boolean(kind) &&
        (hasLonePlaces(chain) ||
          (suffix.locants.length === 1 &&
            !freeValences &&
            !stereo.length &&
            !citesIsotopeLocant(isotopes) &&
            chainEndPair(chain) !== null &&
            (full || !prefixes.length))),
      nitrogenLocantsImplied: full && nitrogenSuffix,
      // P-68.4.3.2: beside several suffixes they are cited (1,2-dimetil-1λ⁴,2λ⁴-dissulfano-1,2-diona).
      prefixLocantsImplied: freeValences
        ? false
        : kind
          ? // P-66.6.1.1.3: beside the locants of the chain, those of its prefixes (1,4,4-trimetiltetraaz-2-eno-1-carbaldeído).
            !(/\d/.test(chain.base) && chain.doubles.length) &&
            ((full && suffix.locants.length === 1) || (hasLonePlaces(chain) && !nitrogenSuffix))
          : chainPrefixLocantsImplied(chain, description)
    },
    spans
  );
  // P-93.5.1.4.1, P-14.3.4.2(d): the E/Z descriptor of the one double bond of diazene is cited
  // without its locant ((Z)-difenildiazeno).
  const unlocated = !kind && stereo.length <= 1 && chain.doubles.length <= 1;
  return name && withLeadingWords(name, classWordOf(suffix), stereo, unlocated, spans);
}
/* P-67.1.1: an acid of phosphorus as a functional parent, its organyl groups cited as prefixes
   without locants (ácido fenilfosfônico, ácido (2-cloroetil)fosfônico, ácido dimetilfosfínico). */
function renderFunctionalParentName({ suffix, prefixes, stereo }, freeValences, spans) {
  // As the unit of a multiplicative name it has no prefix (etano-1,2-di-ilbis(ácido fosfônico)).
  if (stereo.length || (freeValences && prefixes.length)) return null;
  const parentName = suffixForm(suffix.kind).suffix;
  if (freeValences) return 'ácido ' + parentName;
  const cited = citeNamePrefixes(groupPrefixLocants(prefixes), [], true, spans);
  if (cited === null) return null;
  const acid = cited + parentName;
  spans?.push({ part: 'whole', start: cited.length, end: acid.length });
  return withLeadingWords(acid, 'ácido ', [], d => d.kind, spans);
}
/* P-14.3.4.3, P-14.3.4.5: whether the suffixes have one possible place: ácido pirazinacarboxílico, benzeno-hexol,
   difeniletanodiona. `plain`: the parent is a carbon chain or monocycle. */
function suffixPlacesAreImplied({ parent, suffix, prefixes, stereo, isotopes }, { full, plain, added }) {
  const { kind, locants, nitrogenPrefixes, skeletalIons } = suffix,
    { length, cyclic, doubles, triples } = parent;
  if (!kind || stereo.length || skeletalIons?.length || added.length || citesIsotopeLocant(isotopes))
    return false;
  return (
    suffixFillsPair(kind, locants, parent) ||
    // P-14.3.4.5: pentafluoroetanol, pentafluorobenzenotiol.
    (full && plain && canOmitSuffixLocantForSymmetry(length, cyclic, doubles, triples, locants)) ||
    (!prefixes.length &&
      !nitrogenPrefixes?.length &&
      (suffixFillsRing(locants.length, parent, triples) ||
        (locants.length === 1 && !suffixDoubleBonded(kind) && loneSuffixLocant(parent) !== null)))
  );
}
/* Whether the stereodescriptors of a name take no locants. */
function omitsDescriptorLocants({ parent, suffix, stereo, attachmentLocants }, name) {
  const { length, cyclic } = parent,
    [first] = stereo,
    hasFreeValences = Boolean(attachmentLocants?.length);
  // P-91.2, P-14.3.4.1: on a parent of one atom, whose prefixes take no locants, neither does the
  // descriptor ((R)-metil(propil)silanol).
  if (length === 1 && !cyclic && !IUPAC_N_SUBSTITUTABLE_SUFFIX_KINDS.includes(suffix.kind)) return true;
  if (stereo.length !== 1) return false;
  return (
    // P-93.5.1.4.1: (E)-cicloocteno, as the locant of its only double bond.
    (cyclic && 'EZ'.includes(first.kind) && !/\d/.test(name)) ||
    // P-93.4.1.1: without other locants in the name, the center takes none ((S)-ciclopropil(hidroxi)acetaldeído).
    (length === 2 && !cyclic && !hasFreeValences && 'RS'.includes(first.kind) && !hasOwnLocants(name))
  );
}
function renderSubstitutiveBody(description, spans = null) {
  const { parent, suffix, prefixes, stereo, attachmentLocants, isotopes = null } = description,
    { length, cyclic, aromatic, doubles, triples } = parent,
    { kind } = suffix;
  // A structure with free valences (a unit or the central group of a multiplicative name) is
  // substituted at them: its positions are no longer equivalent (2,2′-oxydi(ethan-1-ol),
  // prop-1-ene-1,3-diyl).
  const freeValences = Boolean(attachmentLocants?.length),
    named = hydrideSpelling(parent, Boolean(kind));
  if (named === null) return null;
  // P-31.2.1: hydro prefixes just before the parent name, after the alphabetized prefixes.
  const hydro = hydroPrefix(parent.hetero?.hydro ?? []);
  if (hydro === null) return null;
  const chain = parent.heteroChain && heteroChainNamed(parent.heteroChain);
  if (chain) return renderHeteroChainName(description, chain, freeValences, spans);
  if (parent.mononuclear && suffixForm(kind)?.form === 'functionalParent')
    return renderFunctionalParentName(description, freeValences, spans);
  const hydride = parent.mononuclear
    ? mononuclearBase(parent.mononuclear, kind)
    : named
      ? hydro + (hydro && beginsWithLocant(named.base) ? '-' : '') + named.base
      : parentBase(
          length,
          cyclic,
          aromatic,
          doubles,
          triples,
          omitsUnsaturationLocant(description, freeValences)
        );
  // P-31.2.4: the prefixes "desidro" in front of the hydro prefixes.
  const dehydro = parent.dehydro ?? [],
    base = hydride && withDehydroPrefixes(dehydro, hydride);
  if (!base) return null;
  const spelling = withSkeletalIons(
    { base, vowel: named ? named.vowel : 'o', closing: named?.closing },
    suffix.skeletalIons
  );
  if (!spelling) return null;
  const ionic = Boolean(suffix.skeletalIons?.length),
    full = isFullySubstituted(description, freeValences),
    addedHydrogen = (parent.hetero ?? parent.fused ?? parent.assembly ?? parent.phane)?.added ?? [];
  const name = renderName(
    {
      ...{ prefixes, suffix, isotopes, ...spelling, addedHydrogen },
      skeleton: { length, cyclic, aromatic: aromatic && !parent.assembly, doubles, triples, dehydro },
      // One on a suffix nitrogen atom leaves them so: N,N′-…bis(N-etiletanamina).
      positionsEquivalent:
        !named && !attachmentLocants?.some(locant => typeof locant !== 'string') && !ionic && !dehydro.length,
      // P-62.3.1.3: the numeral for an atom with its standard bonding number (1-metilfosfanimina).
      centerLocant:
        kind === 'imine' && parent.mononuclear && lambdaOf(parent.mononuclear) !== null
          ? baseElement(parent.mononuclear)
          : null,
      nitrogenLocantsImplied:
        !freeValences &&
        (iminesFillParent(parent, suffix) ||
          (full && IUPAC_N_SUBSTITUTABLE_SUFFIX_KINDS.includes(kind)) ||
          (!stereo.length &&
            !isotopes &&
            Boolean(ureaPrefixLocants(kind, suffix.nitrogenPrefixes ?? [], samePrefix)))),
      suffixPlacesImplied:
        !freeValences &&
        suffixPlacesAreImplied(description, {
          full,
          plain: !named && !dehydro.length,
          added: addedHydrogen
        }),
      // P-65.1.2.1, P-72.5.3: a chain named by skeletal replacement, or with a charged atom, cites the locants of its
      // suffix (pent-1-in-1-eto-5-oato).
      suffixLocantsCited: Boolean(parent.system) || ionic,
      prefixLocantsImplied: prefixLocantsImplied(
        { parent, suffix, prefixes, stereo, attachmentLocants },
        samePrefix
      )
    },
    spans
  );
  if (!name) return null;
  return withLeadingWords(
    name,
    classWordOf(suffix),
    stereo,
    omitsDescriptorLocants(description, name),
    spans
  );
}
