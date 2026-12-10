import { citeLocant, parentBase } from './lexicon.js';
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
  retainedChainParent,
  suffixForm,
  suffixNeedsLinkingVowel
} from './suffixes.js';
function linkedSuffix(base, locants, suffix) {
  return (
    base +
    (suffixNeedsLinkingVowel(suffix) ? 'o' : '') +
    '-' +
    locants.map(citeLocant).join(',') +
    '-' +
    suffix
  );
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
  const nitrogenSuffix = IUPAC_N_SUBSTITUTABLE_SUFFIX_KINDS.includes(kind),
    parentPositionPrefixes = prefixCount - nSubstituents.length - nPrimeSubstituents.length;
  // Retained names of chains with their suffix (acetic acid, formamide…), within the substitution
  // each one admits; an acid halide is named from the acyl group of the acid (acetyl chloride).
  const retained =
    !cyclic && !aromatic && !doubles.length && !triples.length
      ? retainedChainParent(kind, parentLength, suffixLocs.length || 1)
      : null;
  const retainedUsable =
    retained &&
    (retained.substitution === 'all' ||
      (retained.substitution === 'nitrogen' && parentPositionPrefixes === 0) ||
      prefixCount === 0);
  // P-14.3.4: locants are omitted on a mononuclear parent and on the one free carbon of a retained
  // chain (chloroacetic acid), except that with a suffix bearing a substitutable nitrogen the
  // carbon locant is cited to tell it from N (1-phenylmethanamine, 2-chloroacetamide).
  const omitPrefixLocants =
    ((parentLength === 1 || (retainedUsable && retained.substitution === 'all')) &&
      !cyclic &&
      !nitrogenSuffix) ||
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
  if (kind === 'hydrazide' && parentLength === 1 && groups.size === 0)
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
    const mononuclear = !cyclic && parentLength === 1;
    body =
      mononuclear ||
      (parentPositionPrefixes === 0 &&
        canOmitSuffixLocantForSymmetry(parentLength, cyclic, doubles, triples, loc))
        ? base + (suffixNeedsLinkingVowel(suffix) ? 'o' : '') + suffix
        : linkedSuffix(base, loc, suffix);
  }
  // Retained parents: benzoic acid, phenol, aniline…; acetic acid, formamide…
  if (retainedBenzene) body = retainedBenzene;
  else if (retainedUsable) body = retained.name;
  return prefix + body;
}
/* Writes a substitutive name from its description (see describeSubstitutiveName):
   stereodescriptors, prefixes, parent hydride with its unsaturation, suffix, and the class word
   "ácido" for acids (P-65.1.1). */
export function renderSubstitutiveName({ parent, suffix, prefixes, stereo }) {
  const { length, cyclic, aromatic, doubles, triples } = parent,
    { kind } = suffix;
  if (parent.assembly) return renderRingAssemblyName(parent, suffix, prefixes);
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
    suffix.nPrimeSubstituents
  );
  if (!name) return null;
  const described = stereo.length
    ? '(' + stereo.map(d => citeLocant(d.loc) + d.kind).join(',') + ')-' + name
    : name;
  return (IUPAC_ACID_SUFFIX_KINDS.includes(kind) ? 'ácido ' : '') + described;
}
/* P-28.2.1: a ring assembly of two identical rings, "bi" before the name of the ring, in
   parentheses when it is not a single word (1,1′-bi(cyclohexane)), with the junction locants
   always cited; biphenyl is retained for two benzene rings (1,1′-bifenila). With a suffix, the
   assembly name is enclosed in brackets before the suffix locants ([1,1′-bifenil]-4-ol). Locants
   of the second ring are primed. */
function renderRingAssemblyName(
  { length, aromatic },
  { kind, locants, nSubstituents, nPrimeSubstituents },
  prefixes
) {
  const groups = new Map();
  for (const { loc, prefix } of prefixes) {
    if (!groups.has(prefix)) groups.set(prefix, []);
    groups.get(prefix).push(loc);
  }
  const prefix = citeNamePrefixes(groups, nSubstituents, nPrimeSubstituents, false);
  if (prefix === null) return null;
  const junction = '1,1′-',
    hydride = aromatic ? 'bifenil' : 'bi(' + parentBase(length, true, false, [], []) + 'o)';
  let body;
  if (!kind) body = junction + hydride + (aromatic ? 'a' : '');
  else {
    const suffix = IUPAC_SUFFIX_BY_KIND[kind]?.[locants.length];
    if (!suffix || suffixForm(kind)?.form === 'chainEnd') return null;
    body = '[' + junction + hydride + ']-' + locants.map(citeLocant).join(',') + '-' + suffix;
  }
  const name = prefix + (prefix && !body.startsWith('[') ? '-' : '') + body;
  return (IUPAC_ACID_SUFFIX_KINDS.includes(kind) ? 'ácido ' : '') + name;
}
