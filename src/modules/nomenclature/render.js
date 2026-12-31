import { chainEndPair, heteroChainNamed } from './hetero-chains.js';
import { baseElement, lambdaOf } from './bonding-numbers.js';
import {
  MONONUCLEAR_ANION_STEMS,
  MONONUCLEAR_CATION_STEMS,
  MONONUCLEAR_YLIUM_STEMS,
  mononuclearParentStem
} from './lexicon.js';
import { anionName, citeLocant, hydrogenPrefix, parentBase, unsaturatedHydrideBase } from './lexicon.js';
import { heteromonocycleHydrideName, hydroPrefix } from './heteromonocycles.js';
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
  twoAtomLocantsImplied
} from './name-tree.js';
import { canOmitSuffixLocantForSymmetry, parentIsVertexTransitive, sameLocantSet } from './numbering.js';
import {
  IUPAC_ACID_SUFFIX_KINDS,
  acidClassWord,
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
function renderName(
  subs,
  base,
  kind,
  suffixLocs,
  doubles,
  triples,
  cyclic = false,
  aromatic = false,
  parentLength = 0,
  nitrogenPrefixes = [],
  {
    vowel = 'o',
    closing = '',
    positionsEquivalent = true,
    addedHydrogen = [],
    prefixLocantsImplied = false,
    suffixLocantsCited = false,
    centerLocant = null,
    nitrogenLocantsImplied = false,
    suffixPlacesImplied = false,
    isotopes = null,
    spans = null
  } = {}
) {
  // P-14.7.2: added hydrogen in parentheses after the suffix locants, 2(1H), 2,4(1H,3H).
  const citeSuffixLocant = (loc, k, all) =>
    citeLocant(loc) +
    (addedHydrogen.length && k === all.length - 1
      ? '(' + addedHydrogen.map(added => citeLocant(added) + 'H').join(',') + ')'
      : '');
  const groups = new Map();
  for (const { loc, prefix } of subs) {
    if (!groups.has(prefix)) groups.set(prefix, []);
    groups.get(prefix).push(loc);
  }
  if ([...groups.values()].some(locs => locs.length > IUPAC_MAX_MULTIPLIER_COUNT)) return null;
  const prefixCount =
    [...groups.values()].reduce((count, locants) => count + locants.length, 0) + nitrogenPrefixes.length;
  const nitrogenSuffix = IUPAC_N_SUBSTITUTABLE_SUFFIX_KINDS.includes(kind),
    parentPositionPrefixes = prefixCount - nitrogenPrefixes.length;
  // Retained names of chains with their suffix (acetic acid, formamide…), within the substitution
  // each one admits; an acid halide is named from the acyl group of the acid (acetyl chloride).
  const retained =
    !cyclic && !aromatic && !doubles.length && !triples.length && !suffixLocantsCited && !isotopes?.suffix
      ? retainedChainParent(kind, parentLength, suffixLocs.length || 1)
      : null;
  const retainedUsable =
    retained &&
    // Propoxide is propan-1-olate.
    (suffixLocs[0] ?? 1) === 1 &&
    (retained.substitution === 'all' ||
      (retained.substitution === 'nitrogen' && parentPositionPrefixes === 0) ||
      prefixCount === 0);
  // P-14.3.4: locants are omitted on a mononuclear parent and on the one free carbon of a retained
  // chain (chloroacetic acid), except that with a suffix bearing a substitutable nitrogen the
  // carbon locant is cited to tell it from N (1-phenylmethanamine, 2-chloroacetamide).
  // P-14.3.4.5, P-14.3.4.6: and where the substitution of the parent implies them
  // (heptafluorobutanoic acid, chlorotrioxetane; locant-omission.js).
  const omitPrefixLocants =
    // P-82.6.1.1: one cited locant makes the others cited, 1-(⁷⁹Br)bromo(2-¹³C)benzeno.
    !/\d-/.test(isotopes?.parent ?? '') &&
    (prefixLocantsImplied ||
      ((parentLength === 1 || (retainedUsable && retained.substitution === 'all')) &&
        !cyclic &&
        !nitrogenSuffix) ||
      // P-14.3.3: not beside cited suffix locants (1-feniletano-1,2-diol).
      (prefixCount === 1 &&
        !nitrogenSuffix &&
        suffixLocs.length < 2 &&
        positionsEquivalent &&
        parentIsVertexTransitive(parentLength, cyclic, doubles, triples, suffixLocs)));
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
  // A name that ends in a bracket keeps it after the final vowel, elided or not
  // (espiro[ciclo-hexano-1,1′-inden]-3′-ol, P-24.5.1).
  const hydride = base + vowel + closing,
    // The length of the hydride in a body that ends with the suffix, without the hyphen between them.
    hydrideLength = (body, suffix) => {
      const length = base.length + (suffixNeedsLinkingVowel(suffix) ? vowel.length : 0) + closing.length;
      return body[length] === '-' ? length + 1 : length;
    },
    joined = suffix =>
      base +
      (suffixNeedsLinkingVowel(suffix) ? vowel : '') +
      closing +
      (isLetteredSuffix(suffix) ? '-' : '') +
      suffix;
  let body = hydride,
    // Where the suffix begins in the body, with its locants; null when the parent and the suffix
    // are one word (benzoic acid, acetamide).
    suffixStart = body.length;
  const retainedBenzene =
    aromatic && !isotopes?.suffix && suffixLocs.length === 1 && suffixLocs[0] === 1
      ? IUPAC_RETAINED_BENZENE_PARENTS[kind]
      : null;
  const form = suffixForm(kind)?.form;
  if (form === 'chainEnd') {
    const loc = suffixLocs.length ? suffixLocs : [1],
      suffix = IUPAC_SUFFIX_BY_KIND[kind][loc.length];
    if (!suffix) return null;
    // These suffixes include the chain-end carbon, so on an acyclic chain two of them can
    // only occupy both ends and need no locants (hexanedioic acid, hexanedial; P-31.1.4.2.4).
    const terminalPair =
      !cyclic && loc.length === 2 && parentLength > 1 && sameLocantSet(loc, [1, parentLength]);
    body =
      !suffixLocantsCited && (loc.length === 1 || terminalPair)
        ? joined(suffix)
        : linkedSuffix(base, loc, suffix, vowel, citeLocant, closing);
    suffixStart = hydrideLength(body, suffix);
  } else if (form) {
    const loc = suffixLocs.length ? suffixLocs : [1],
      suffix = IUPAC_SUFFIX_BY_KIND[kind][loc.length];
    if (!suffix) return null;
    // P-14.3.4: a lone suffix on a parent whose positions are all equivalent needs no locant,
    // unless substituent prefixes are also cited (ethanol, benzenethiol; 2-chloroethan-1-ol).
    // On a mononuclear parent no locant is ever cited (P-14.3.4.1: fenilmetanol).
    const mononuclear = !cyclic && parentLength === 1;
    body =
      mononuclear ||
      suffixPlacesImplied ||
      suffixFillsKetene(kind, parentLength, cyclic, doubles, loc) ||
      (parentPositionPrefixes === 0 &&
        positionsEquivalent &&
        // P-82.6.1.1: a cited locant of the parent makes the others cited ((2-¹³C)etan-1-ol).
        !/\d-/.test(isotopes?.parent ?? '') &&
        canOmitSuffixLocantForSymmetry(parentLength, cyclic, doubles, triples, loc))
        ? joined(suffix)
        : linkedSuffix(base, loc, suffix, vowel, citeSuffixLocant, closing);
    suffixStart = hydrideLength(body, suffix);
  }
  let retainedWord = true;
  // Retained parents: benzoic acid, phenol, aniline…; acetic acid, formamide…
  if (retainedBenzene) body = retainedBenzene;
  else if (retainedUsable) body = retained.name;
  // P-73.2.2.1, P-29.2: a saturated chain or monocycle with the cation at position 1 takes the
  // contracted form of its substituent group (metílio, propílio, ciclobutílio).
  else if (contractedYlium(kind, suffixLocs, base, doubles, triples, aromatic, positionsEquivalent))
    body = base.slice(0, -'an'.length) + IUPAC_SUFFIX_BY_KIND.ylium[1];
  else if (RETAINED_YLIUM_CATIONS.has(body)) body = RETAINED_YLIUM_CATIONS.get(body);
  else retainedWord = false;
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
  if (retainedWord) spans?.push({ part: 'whole', included, start, end });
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
    { esterOrganyls = [], esterLocants = false, acidHydrogens = 0, oxide = null } = description.suffix;
  // P-62.5: an amine oxide, its amine followed by the class name with its N locant
  // (N,N-dimetilmetanamina N-óxido).
  const name = body && oxide ? body + ' ' + citeLocant(oxide) + '-óxido' : body;
  if (body && oxide) spans?.push({ part: 'oxide', start: body.length + 1, end: name.length });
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
/* P-14.3.4.4: on a chain of heteroatoms with two equivalent positions the prefix locants are left
   out when no other isomer has these prefixes (fenilhidrazina, metildissiloxano); on a longer one,
   when every hydrogen is replaced by the same prefix (P-14.3.4.5: octametiltrissiloxano). */
function chainPrefixLocantsImplied(chain, description) {
  const pair = chainEndPair(chain);
  return pair
    ? twoAtomLocantsImplied(
        pair.map(k => chain.room[k]),
        description.prefixes.map(entry => entry.prefix),
        true
      )
    : prefixLocantsImplied({ ...description, stereo: [] }, samePrefix);
}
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
  const [, letter, acid] = /^(?:(O|S|Se|Te)(?:,\1)*-)?ácido (.*ico\)?)$/.exec(acidName) ?? [];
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
   (`cite`: the text of each), moving the spans already recorded past it. */
function withLeadingWords(name, classWord, stereo, cite, spans) {
  const opening = classWord + (stereo.length ? '(' : ''),
    citations = stereo.map(cite),
    leading = opening + citations.join(',') + (stereo.length ? ')-' : '');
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
function renderSubstitutiveBody(
  { parent, suffix, prefixes, stereo, attachmentLocants, isotopes = null },
  spans = null
) {
  const { length, cyclic, aromatic, doubles, triples } = parent,
    { kind } = suffix;
  // A structure with free valences (a unit or the central group of a multiplicative name) is
  // substituted at them: its positions are no longer equivalent (2,2′-oxydi(ethan-1-ol),
  // prop-1-ene-1,3-diyl).
  const freeValences = Boolean(attachmentLocants?.length),
    // P-14.3.4.5: one prefix in every place, those of a suffix nitrogen included.
    full =
      Boolean(kind) &&
      !freeValences &&
      !stereo.length &&
      fullySubstituted({ parent, suffix, prefixes, attachmentLocants, isotopes }, samePrefix);
  // P-14.3.4.2 (d): the locant of a lone multiple bond is omitted in any dinuclear chain, also
  // substituted (chloroethene, ethenol, ethene-1,2-diyl), and in unsubstituted propene and
  // propyne; P-31.1.3.1: and in an unsubstituted monocycle, where it is 1 (cyclohexene, but
  // 3-bromocyclohex-1-ene, P-14.4(e)).
  const omitSimpleUnsaturationLocant =
    doubles.length + triples.length === 1 &&
    !/\d-/.test(isotopes?.parent ?? '') &&
    (cyclic
      ? !kind && prefixes.length === 0 && !freeValences
      : length === 2 || (length === 3 && !kind && prefixes.length === 0 && !freeValences));
  // A heteromonocycle is named by its own rules (P-22.2, heteromonocycles.js).
  const heteroName =
    parent.hetero &&
    heteromonocycleHydrideName(
      parent.hetero.elements,
      parent.hetero.elements.map((_, k) => parent.hetero.indicated.includes(k + 1)),
      parent.hetero.mancude
    );
  if (parent.hetero && !heteroName) return null;
  // A fused system (P-25), with its indicated hydrogen and hydro prefixes.
  const fusedName = parent.fused && fusedHydrideSpelling(parent.fused);
  if (parent.fused && !fusedName) return null;
  // A von Baeyer system (P-23): skeletal replacement prefixes, stem and unsaturation endings
  // (P-31.1.4.2.4: 7-oxabiciclo[2.2.1]hept-2-eno).
  const systemBase =
    parent.system && unsaturatedHydrideBase(parent.system.stem, doubles, triples, { highestLocant: length });
  if (parent.system && !systemBase) return null;
  const systemName = parent.system && { base: parent.system.replacement + systemBase, vowel: 'o' };
  // A ring assembly (P-28), enclosed in brackets before a suffix.
  const assemblyName =
    parent.assembly && ringAssemblyName({ ...parent.assembly, doubles, triples }, Boolean(kind));
  if (parent.assembly && !assemblyName) return null;
  // A phane (P-26), its multiple bonds in its name.
  const phane = parent.phane && phaneName(parent.phane, doubles, triples);
  if (parent.phane && !phane) return null;
  const named = heteroName || fusedName || systemName || assemblyName || phane;
  // P-31.2.1: hydro prefixes just before the parent name, after the alphabetized prefixes.
  const hydrogenation = parent.hetero ?? parent.fused ?? parent.assembly ?? parent.phane,
    hydro = fusedName ? '' : hydroPrefix(parent.hetero?.hydro ?? []);
  if (hydro === null) return null;
  // P-68.3.1.2.1, P-21.2: an acyclic parent of heteroatoms, its multiple bond in its name
  // (hidrazina, diazeno, dissilano, dissiloxano); P-14.3.4.4: its prefix locants are left out when no other isomer has these prefixes
  // (fenilhidrazina, difenildiazeno, but 1,1-dimetilhidrazina).
  const chain = parent.heteroChain && heteroChainNamed(parent.heteroChain);
  if (chain) {
    // P-93.5.1.4.1, P-14.3.4.2(d): the E/Z descriptor of the one double bond of diazene is cited
    // without its locant ((Z)-difenildiazeno).
    // P-68.3.1.2.4: a hydrazine bears its suffixes in their attached form, with locants unless
    // they and its positions are all equivalent (ácido hidrazinacarboxílico,
    // N-fenilhidrazinacarboxamida, 2-metilhidrazina-1-carboxamida, hidrazina-1,2-dicarboxamida).
    if (kind && suffixForm(kind)?.form === 'chainEnd') return null;
    if (stereo.some(d => !['E', 'Z'].includes(d.kind))) return null;
    const name = renderName(
      prefixes,
      chain.base,
      kind,
      kind ? suffix.locants : [],
      [],
      [],
      false,
      false,
      chain.elements.length,
      kind ? suffix.nitrogenPrefixes : [],
      {
        spans,
        isotopes,
        vowel: chain.vowel,
        positionsEquivalent: Boolean(kind) && !freeValences,
        // P-14.3.4.6, P-68.3.1.3: each atom of diazene has one place (fenildiazenocarbonitrila). P-14.3.4.3,
        // P-14.3.4.5: a lone suffix on one of two equivalent atoms, without other groups on them (ácido
        // dissiloxanocarboxílico) or with the same one in every place (pentametil-hidrazínio).
        suffixPlacesImplied:
          Boolean(kind) &&
          (chain.bond === 2 ||
            (suffix.locants.length === 1 &&
              !freeValences &&
              !stereo.length &&
              // P-82.6.1.1: one cited locant makes the others cited.
              !/\d-/.test(isotopes?.parent ?? '') &&
              chainEndPair(chain) !== null &&
              (full || !prefixes.length))),
        nitrogenLocantsImplied: full && IUPAC_N_SUBSTITUTABLE_SUFFIX_KINDS.includes(kind),
        // P-68.4.3.2: beside several suffixes they are cited (1,2-dimetil-1λ⁴,2λ⁴-dissulfano-1,2-diona).
        prefixLocantsImplied: freeValences
          ? false
          : kind
            ? (full && suffix.locants.length === 1) ||
              (chain.bond === 2 && !IUPAC_N_SUBSTITUTABLE_SUFFIX_KINDS.includes(kind))
            : chainPrefixLocantsImplied(chain, { parent, suffix, prefixes, attachmentLocants })
      }
    );
    return (
      name &&
      withLeadingWords(
        name,
        IUPAC_ACID_SUFFIX_KINDS.includes(kind) ? acidClassWord(kind, suffix.locants.length) : '',
        stereo,
        d =>
          (d.loc !== null && (kind || stereo.length > 1 || chain.doubles.length > 1)
            ? citeLocant(d.loc)
            : '') + d.kind,
        spans
      )
    );
  }
  // P-67.1.1: an acid of phosphorus as a functional parent, its organyl groups cited as prefixes
  // without locants (ácido fenilfosfônico, ácido (2-cloroetil)fosfônico, ácido dimetilfosfínico).
  if (parent.mononuclear && suffixForm(kind)?.form === 'functionalParent') {
    // As the unit of a multiplicative name it has no prefix (etano-1,2-di-ilbis(ácido fosfônico)).
    if (stereo.length || (freeValences && prefixes.length)) return null;
    if (freeValences) return 'ácido ' + suffixForm(kind).suffix;
    const cited = renderName(prefixes, '', null, [], [], [], false, false, 1, [], {
      spans,
      vowel: '',
      prefixLocantsImplied: true
    });
    if (cited === null) return null;
    const acid = cited + suffixForm(kind).suffix;
    spans?.push({ part: 'whole', start: cited.length, end: acid.length });
    return withLeadingWords(acid, 'ácido ', [], d => d.kind, spans);
  }
  // P-73.1.1.1: a mononuclear heteroatom parent (sulfan-, of sulfânio).
  const base = parent.mononuclear
    ? kind === 'ium'
      ? MONONUCLEAR_CATION_STEMS[parent.mononuclear]
      : kind === 'ylium'
        ? MONONUCLEAR_YLIUM_STEMS[parent.mononuclear]
        : (MONONUCLEAR_ANION_STEMS[kind]?.[parent.mononuclear] ?? mononuclearParentStem(parent.mononuclear))
    : named
      ? hydro + (hydro && beginsWithLocant(named.base) ? '-' : '') + named.base
      : parentBase(length, cyclic, aromatic, doubles, triples, omitSimpleUnsaturationLocant);
  if (!base) return null;
  // P-73.5, P-74.1: the charged skeletal atoms are cited first, each suffix with its locants, and the last
  // suffix follows them unelided (piridin-1-io-2-carboxilato, piperazin-4-io-1-ilio).
  const ions = suffix.skeletalIons ?? [],
    ionSpellings = ions.map(ion => IUPAC_SUFFIX_BY_KIND[ion.kind][ion.locants.length]);
  if (ionSpellings.some(spelling => !spelling)) return null;
  const vowel = named ? named.vowel : 'o',
    closing = named?.closing ?? '';
  const ionBase = ions.length
    ? base +
      (suffixNeedsLinkingVowel(ionSpellings[0]) ? vowel : '') +
      closing +
      ions.map(({ locants }, k) => `-${locants.map(citeLocant).join(',')}-${ionSpellings[k]}`).join('')
    : base;
  const name = renderName(
    prefixes,
    ionBase,
    kind,
    suffix.locants,
    doubles,
    triples,
    cyclic,
    aromatic && !parent.assembly,
    length,
    suffix.nitrogenPrefixes,
    {
      spans,
      isotopes,
      vowel: ions.length ? '' : vowel,
      closing: ions.length ? '' : closing,
      positionsEquivalent: !named && !freeValences && !ions.length,
      addedHydrogen: hydrogenation?.added ?? [],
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
      // P-14.3.4.3, P-14.3.4.5: ácido pirazinacarboxílico, benzeno-hexol, difeniletanodiona.
      suffixPlacesImplied:
        Boolean(kind) &&
        !freeValences &&
        !stereo.length &&
        !ions.length &&
        !hydrogenation?.added?.length &&
        !/\d-/.test(isotopes?.parent ?? '') &&
        (suffixFillsPair(kind, suffix.locants, parent) ||
          // P-14.3.4.5: pentafluoroetanol, pentafluorobenzenotiol.
          (full &&
            !named &&
            canOmitSuffixLocantForSymmetry(length, cyclic, doubles, triples, suffix.locants)) ||
          (!prefixes.length &&
            !suffix.nitrogenPrefixes?.length &&
            (suffixFillsRing(suffix.locants.length, parent, triples) ||
              (suffix.locants.length === 1 &&
                !suffixDoubleBonded(kind) &&
                loneSuffixLocant(parent) !== null)))),
      // P-65.1.2.1, P-72.5.3: a chain named by skeletal replacement, or with a charged atom, cites the locants of its
      // suffix (pent-1-in-1-eto-5-oato).
      suffixLocantsCited: Boolean(parent.system) || ions.length > 0,
      prefixLocantsImplied: prefixLocantsImplied(
        { parent, suffix, prefixes, stereo, attachmentLocants },
        samePrefix
      )
    }
  );
  if (!name) return null;
  // P-91.2, P-14.3.4.1: on a parent of one atom, whose prefixes take no locants, neither does the
  // descriptor ((R)-metil(propil)silanol).
  const oneAtom = length === 1 && !cyclic && !IUPAC_N_SUBSTITUTABLE_SUFFIX_KINDS.includes(kind),
    // P-93.5.1.4.1: (E)-cicloocteno, as the locant of its only double bond.
    onlyRingDouble = cyclic && stereo.length === 1 && 'EZ'.includes(stereo[0].kind) && !/\d/.test(name),
    // P-93.4.1.1: without other locants in the name, the center takes none ((S)-ciclopropil(hidroxi)acetaldeído).
    onlyCenter =
      length === 2 && !cyclic && stereo.length === 1 && 'RS'.includes(stereo[0].kind) && !hasOwnLocants(name),
    unlocated = oneAtom || onlyRingDouble || onlyCenter;
  return withLeadingWords(
    name,
    IUPAC_ACID_SUFFIX_KINDS.includes(kind) ? acidClassWord(kind, suffix.locants.length) : '',
    stereo,
    d => (unlocated || d.loc === null ? '' : citeLocant(d.loc)) + d.kind,
    spans
  );
}
