import { IUPAC_MULTIPLIERS, IUPAC_STEMS } from './lexicon.js';
import { citePrefix, citeUnlocatedLaterPrefix, comparePrefixes, multipliedPrefix } from './name-tree.js';
import {
  canOmitSuffixLocantForSymmetry,
  comparePrefixLocants,
  parentIsVertexTransitive,
  sameLocantSet
} from './numbering.js';
import {
  IUPAC_ACID_SUFFIX_KINDS,
  IUPAC_MAX_MULTIPLIER_COUNT,
  IUPAC_N_SUBSTITUTABLE_SUFFIX_KINDS,
  IUPAC_RETAINED_BENZENE_PARENTS,
  IUPAC_SUFFIX_BY_KIND,
  suffixForm,
  suffixNeedsLinkingVowel
} from './suffixes.js';
export function parentBase(n, cyclic, aromatic, doubles, triples, omitSimpleUnsaturationLocant = false) {
  if (aromatic) return 'benzen';
  const stem = IUPAC_STEMS[n] || 'pent',
    pre = cyclic ? 'ciclo' : '',
    total = doubles.length + triples.length;
  if (
    doubles.some(loc => !Number.isInteger(loc) || loc < 1 || loc > (cyclic ? n : n - 1)) ||
    triples.some(loc => !Number.isInteger(loc) || loc < 1 || loc > (cyclic ? n : n - 1))
  )
    return null;
  if (new Set([...doubles, ...triples]).size !== total) return null;
  const ending = (kind, count) => {
    const end = kind === 'double' ? 'en' : 'in';
    if (count === 1) return end;
    const multiplier = IUPAC_MULTIPLIERS[count];
    return multiplier ? multiplier + end : null;
  };
  if (doubles.length && triples.length) {
    const doubleEnding = ending('double', doubles.length),
      tripleEnding = ending('triple', triples.length);
    if (!doubleEnding || !tripleEnding) return null;
    // P-31.1.4.2.4: the euphonic "a" is added only before a consonant (buta-1,3-dien-, but but-1-en-3-yne).
    return (
      pre +
      stem +
      (doubles.length > 1 ? 'a' : '') +
      '-' +
      doubles.join(',') +
      '-' +
      doubleEnding +
      '-' +
      triples.join(',') +
      '-' +
      tripleEnding
    );
  }
  if (doubles.length) {
    const doubleEnding = ending('double', doubles.length);
    if (!doubleEnding) return null;
    if (doubles.length === 1 && (omitSimpleUnsaturationLocant || (cyclic && doubles[0] === 1)))
      return pre + stem + doubleEnding;
    return pre + stem + (doubles.length === 1 ? '-' : 'a-') + doubles.join(',') + '-' + doubleEnding;
  }
  if (triples.length) {
    const tripleEnding = ending('triple', triples.length);
    if (!tripleEnding) return null;
    if (triples.length === 1 && (omitSimpleUnsaturationLocant || (cyclic && triples[0] === 1)))
      return pre + stem + tripleEnding;
    return pre + stem + (triples.length === 1 ? '-' : 'a-') + triples.join(',') + '-' + tripleEnding;
  }
  return pre + stem + 'an';
}
function linkedSuffix(base, locants, suffix) {
  return base + (suffixNeedsLinkingVowel(suffix) ? 'o' : '') + '-' + locants.join(',') + '-' + suffix;
}
/* Cites the prefixes of a name in alphanumerical order (P-14.5) with their locants, including
   N/N′. When locants are omitted, P-16.5.1.3 encloses every prefix after the first. */
export function citeNamePrefixes(groups, nSubstituents, nPrimeSubstituents, omitPrefixLocants) {
  const locants = new Map(),
    add = (prefix, locant) => {
      if (!locants.has(prefix)) locants.set(prefix, []);
      locants.get(prefix).push(locant);
    };
  for (const [prefix, numeric] of groups) for (const locant of numeric) add(prefix, locant);
  for (const prefix of nSubstituents) add(prefix, 'N');
  for (const prefix of nPrimeSubstituents) add(prefix, 'N′');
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
    previousUnlocated = unlocated;
  }
  return text;
}
export function renderName(
  subs,
  base,
  kind,
  suffixLocs,
  doubles,
  triples,
  cyclic = false,
  aromatic = false,
  parentLength = 0,
  nSubstituents = [],
  acidHalideName = '',
  nPrimeSubstituents = []
) {
  const groups = new Map();
  for (const { loc, prefix } of subs) {
    if (!groups.has(prefix)) groups.set(prefix, []);
    groups.get(prefix).push(loc);
  }
  if ([...groups.values()].some(locs => locs.length > IUPAC_MAX_MULTIPLIER_COUNT)) return null;
  const prefixCount =
    [...groups.values()].reduce((count, locants) => count + locants.length, 0) +
    nSubstituents.length +
    nPrimeSubstituents.length;
  // P-14.3.4: locants are omitted on a mononuclear parent, except that with a suffix bearing a
  // substitutable nitrogen the carbon locant is cited to tell it from N (1-phenylmethanamine).
  const nitrogenSuffix = IUPAC_N_SUBSTITUTABLE_SUFFIX_KINDS.includes(kind);
  const omitPrefixLocants =
    (parentLength === 1 && !cyclic && !nitrogenSuffix) ||
    (prefixCount === 1 &&
      !nitrogenSuffix &&
      parentIsVertexTransitive(parentLength, cyclic, doubles, triples, suffixLocs));
  const prefix = citeNamePrefixes(groups, nSubstituents, nPrimeSubstituents, omitPrefixLocants);
  if (prefix === null) return null;
  const hydride = base + 'o';
  let body = hydride;
  const retainedBenzene =
    aromatic && suffixLocs.length === 1 && suffixLocs[0] === 1 ? IUPAC_RETAINED_BENZENE_PARENTS[kind] : null;
  const form = suffixForm(kind)?.form;
  if (kind === 'acidHalide') body = acidHalideName + ' de ' + base + 'oila';
  else if (kind === 'hydrazide' && parentLength === 1 && groups.size === 0)
    body = 'acetohidrazida'; // P-66.3.1.1: retained acetohydrazide
  else if (form === 'chainEnd') {
    const loc = suffixLocs.length ? suffixLocs : [1],
      suffix = IUPAC_SUFFIX_BY_KIND[kind][loc.length];
    if (!suffix) return null;
    // These suffixes include the chain-end carbon, so on an acyclic chain two of them can
    // only occupy both ends and need no locants (hexanedioic acid, hexanedial; P-31.1.4.2.4).
    const terminalPair =
      !cyclic && loc.length === 2 && parentLength > 1 && sameLocantSet(loc, [1, parentLength]);
    body =
      loc.length === 1 || terminalPair
        ? base + (suffixNeedsLinkingVowel(suffix) ? 'o' : '') + suffix
        : linkedSuffix(base, loc, suffix);
  } else if (form) {
    const loc = suffixLocs.length ? suffixLocs : [1],
      suffix = IUPAC_SUFFIX_BY_KIND[kind][loc.length];
    if (!suffix) return null;
    // P-14.3.4: a lone suffix on a parent whose positions are all equivalent needs no locant,
    // unless substituent prefixes are also cited (ethanol, benzenethiol; 2-chloroethan-1-ol).
    // On a mononuclear parent no locant is ever cited (P-14.3.4.1: fenilmetanol).
    const parentPositionPrefixes = prefixCount - nSubstituents.length - nPrimeSubstituents.length;
    const mononuclear = !cyclic && parentLength === 1;
    body =
      mononuclear ||
      (parentPositionPrefixes === 0 &&
        canOmitSuffixLocantForSymmetry(parentLength, cyclic, doubles, triples, loc))
        ? base + (suffixNeedsLinkingVowel(suffix) ? 'o' : '') + suffix
        : linkedSuffix(base, loc, suffix);
  }
  // Retained benzene parents (benzoic acid, phenol, aniline…).
  if (retainedBenzene) body = retainedBenzene;
  return kind === 'acidHalide' && prefix ? prefix + '-' + body : prefix + body;
}
/* Writes a substitutive name from its description (see describeSubstitutiveName):
   stereodescriptors, prefixes, parent hydride with its unsaturation, suffix, and the class word
   "ácido" for acids (P-65.1.1). */
export function renderSubstitutiveName({ parent, suffix, prefixes, stereo }) {
  const { length, cyclic, aromatic, doubles, triples } = parent,
    { kind } = suffix;
  // P-31.1.4.2.4: the locant of a lone multiple bond is omitted in unsubstituted ethene, propene,
  // ethyne and propyne.
  const omitSimpleUnsaturationLocant =
    !cyclic && !kind && prefixes.length === 0 && length <= 3 && doubles.length + triples.length === 1;
  const base = parentBase(length, cyclic, aromatic, doubles, triples, omitSimpleUnsaturationLocant);
  if (!base) return null;
  const name = renderName(
    prefixes,
    base,
    kind,
    suffix.locants,
    doubles,
    triples,
    cyclic,
    aromatic,
    length,
    suffix.nSubstituents,
    suffix.acidHalideName,
    suffix.nPrimeSubstituents
  );
  if (!name) return null;
  const described = stereo.length ? '(' + stereo.map(d => d.loc + d.kind).join(',') + ')-' + name : name;
  return (IUPAC_ACID_SUFFIX_KINDS.includes(kind) ? 'ácido ' : '') + described;
}
