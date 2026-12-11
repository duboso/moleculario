import { citeLocant, parentBase, unsaturatedHydrideBase } from './lexicon.js';
import { heteromonocycleHydrideName, hydroPrefix } from './heteromonocycles.js';
import { fusedHydrideSpelling } from './fused-rings.js';
import {
  citeOrganylGroup,
  citePrefix,
  citeUnlocatedLaterPrefix,
  comparePrefixes,
  groupPrefixLocants,
  multipliedPrefix
} from './name-tree.js';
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
function linkedSuffix(base, locants, suffix, vowel = 'o', cite = citeLocant) {
  return (
    base + (suffixNeedsLinkingVowel(suffix) ? vowel : '') + '-' + locants.map(cite).join(',') + '-' + suffix
  );
}
/* Cites the prefixes of a name in alphanumerical order (P-14.5) with their locants, including
   those on a suffix nitrogen (nitrogenPrefixes: [{loc: 'N', 'N′', 'N1'…, prefix}]). When locants
   are omitted, P-16.5.1.3 encloses every prefix after the first. */
export function citeNamePrefixes(groups, nitrogenPrefixes, omitPrefixLocants) {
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
  nitrogenPrefixes = [],
  { vowel = 'o', positionsEquivalent = true, addedHydrogen = [] } = {}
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
      positionsEquivalent &&
      parentIsVertexTransitive(parentLength, cyclic, doubles, triples, suffixLocs));
  const prefix = citeNamePrefixes(groups, nitrogenPrefixes, omitPrefixLocants);
  if (prefix === null) return null;
  const hydride = base + vowel;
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
        ? base + (suffixNeedsLinkingVowel(suffix) ? vowel : '') + suffix
        : linkedSuffix(base, loc, suffix, vowel);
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
        positionsEquivalent &&
        canOmitSuffixLocantForSymmetry(parentLength, cyclic, doubles, triples, loc))
        ? base + (suffixNeedsLinkingVowel(suffix) ? vowel : '') + suffix
        : linkedSuffix(base, loc, suffix, vowel, citeSuffixLocant);
  }
  // Retained parents: benzoic acid, phenol, aniline…; acetic acid, formamide…
  if (retainedBenzene) body = retainedBenzene;
  else if (retainedUsable) body = retained.name;
  // A hydride name that begins with locants (1H-pirrol, 1,3-tiazol) is separated by a hyphen.
  return prefix + (prefix && /^\d/.test(body) ? '-' : '') + body;
}
/* Writes a substitutive name from its description (see describeSubstitutiveName):
   stereodescriptors, prefixes, parent hydride with its unsaturation, suffix, and the class word
   "ácido" for acids (P-65.1.1). */
export function renderSubstitutiveName(description) {
  const name = renderSubstitutiveBody(description),
    { esterOrganyls = [], esterLocants = false } = description.suffix;
  return name && esterOrganyls.length ? renderEsterName(name, esterOrganyls, esterLocants) : name;
}
/* P-65.6.3.2.1: an ester is named as its acid, with the anion name (-ic acid → -ate) followed by
   "de" and the organyl groups as separate words in alphanumerical order, joined by "e", with
   multiplying prefixes and, when they are needed, the locants of the acid groups they are on
   (P-65.6.3.3.2: butanodioato de dimetila, butano-1,1,3-tricarboxilato de 1,1-dietila e
   3-metila). */
function renderEsterName(acidName, organyls, citeLocants) {
  if (!acidName.startsWith('ácido ') || !acidName.endsWith('ico')) return null;
  const anion = acidName.slice('ácido '.length, -'ico'.length) + 'ato',
    groups = [...groupPrefixLocants(organyls)].sort(([left], [right]) => comparePrefixes(left, right)),
    words = groups.map(([prefix, locants]) => citeOrganylGroup(prefix, locants, citeLocants));
  return words.every(Boolean) ? anion + ' de ' + words.join(' e ') : null;
}
function renderSubstitutiveBody({ parent, suffix, prefixes, stereo, attachmentLocants }) {
  const { length, cyclic, aromatic, doubles, triples } = parent,
    { kind } = suffix;
  if (parent.assembly) return renderRingAssemblyName(parent, suffix, prefixes);
  // A structure with free valences (a unit or the central group of a multiplicative name) is
  // substituted at them: its positions are no longer equivalent (2,2′-oxydi(ethan-1-ol),
  // prop-1-ene-1,3-diyl).
  const freeValences = Boolean(attachmentLocants?.length);
  // P-31.1.4.2.4: the locant of a lone multiple bond is omitted in unsubstituted ethene, propene,
  // ethyne and propyne; P-31.1.3.1: and in an unsubstituted monocycle, where it is 1
  // (cyclohexene, but 3-bromocyclohex-1-ene, P-14.4(e)).
  const omitSimpleUnsaturationLocant =
    !kind &&
    prefixes.length === 0 &&
    doubles.length + triples.length === 1 &&
    (cyclic ? !freeValences : length <= (freeValences ? 2 : 3));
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
  const systemName = parent.system && { base: parent.system.replacement + systemBase, vowel: 'o' },
    named = heteroName || fusedName || systemName;
  // P-31.2.1: hydro prefixes just before the parent name, after the alphabetized prefixes.
  const hydrogenation = parent.hetero ?? parent.fused,
    hydro = fusedName ? '' : hydroPrefix(parent.hetero?.hydro ?? []);
  if (hydro === null) return null;
  const base = named
    ? hydro + (hydro && /^\d/.test(named.base) ? '-' : '') + named.base
    : parentBase(length, cyclic, aromatic, doubles, triples, omitSimpleUnsaturationLocant);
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
    suffix.nitrogenPrefixes,
    {
      vowel: named ? named.vowel : 'o',
      positionsEquivalent: !named && !freeValences,
      addedHydrogen: hydrogenation?.added ?? []
    }
  );
  if (!name) return null;
  const described = stereo.length
    ? '(' + stereo.map(d => citeLocant(d.loc) + d.kind).join(',') + ')-' + name
    : name;
  return (IUPAC_ACID_SUFFIX_KINDS.includes(kind) ? 'ácido ' : '') + described;
}
/* P-28.2.1: an assembly of two identical heteromonocycles: indicated hydrogen of both rings,
   the junction locants, "bi" and the name of the ring, enclosed when it begins with locants:
   2,2′-bipiridina, 1H,1′H-2,2′-bipirrol, 2,2′-bi(1,3-tiazol). With a suffix: not provided. */
function renderHeteroRingAssemblyName(hetero, junction, kind, prefix) {
  if (kind) return null;
  const ring = heteromonocycleHydrideName(
    hetero.elements,
    hetero.elements.map(() => false),
    hetero.mancude
  );
  if (!ring) return null;
  const ringName = ring.base + ring.vowel,
    hydrogen = hetero.indicated.length
      ? hetero.indicated.map(loc => citeLocant(loc) + 'H').join(',') + '-'
      : '',
    body =
      hydrogen +
      junction.map(citeLocant).join(',') +
      '-bi' +
      (/^\d/.test(ringName) ? '(' + ringName + ')' : ringName);
  return prefix + (prefix ? '-' : '') + body;
}
/* P-28.2.1: a ring assembly of two identical rings, "bi" before the name of the ring, in
   parentheses when it is not a single word (1,1′-bi(cyclohexane)), with the junction locants
   always cited; biphenyl is retained for two benzene rings (1,1′-bifenila). With a suffix, the
   assembly name is enclosed in brackets before the suffix locants ([1,1′-bifenil]-4-ol). Locants
   of the second ring are primed. */
function renderRingAssemblyName(
  { length, aromatic, hetero, junction },
  { kind, locants, nitrogenPrefixes },
  prefixes
) {
  const groups = new Map();
  for (const { loc, prefix } of prefixes) {
    if (!groups.has(prefix)) groups.set(prefix, []);
    groups.get(prefix).push(loc);
  }
  const prefix = citeNamePrefixes(groups, nitrogenPrefixes, false);
  if (prefix === null) return null;
  if (hetero) return renderHeteroRingAssemblyName(hetero, junction, kind, prefix);
  const junctionLocants = '1,1′-',
    hydride = aromatic ? 'bifenil' : 'bi(' + parentBase(length, true, false, [], []) + 'o)';
  let body;
  if (!kind) body = junctionLocants + hydride + (aromatic ? 'a' : '');
  else {
    const suffix = IUPAC_SUFFIX_BY_KIND[kind]?.[locants.length];
    if (!suffix || suffixForm(kind)?.form === 'chainEnd') return null;
    body = '[' + junctionLocants + hydride + ']-' + locants.map(citeLocant).join(',') + '-' + suffix;
  }
  const name = prefix + (prefix && !body.startsWith('[') ? '-' : '') + body;
  return (IUPAC_ACID_SUFFIX_KINDS.includes(kind) ? 'ácido ' : '') + name;
}
