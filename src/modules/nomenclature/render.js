import { HETERO_CHAIN_PARENTS, MONONUCLEAR_CATION_STEMS, MONONUCLEAR_PARENT_STEMS } from './lexicon.js';
import { twoAtomLocantsImplied } from './name-tree.js';
import { citeLocant, parentBase, unsaturatedHydrideBase } from './lexicon.js';
import { heteromonocycleHydrideName, hydroPrefix } from './heteromonocycles.js';
import { fusedHydrideSpelling } from './fused-rings.js';
import { ringAssemblyName } from './ring-assemblies.js';
import { prefixLocantsImplied, samePrefix } from './locant-omission.js';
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
function contractedYlium(kind, suffixLocs, base, doubles, triples, aromatic, plain) {
  return (
    kind === 'ylium' &&
    plain &&
    !aromatic &&
    !doubles.length &&
    !triples.length &&
    suffixLocs.length === 1 &&
    suffixLocs[0] === 1 &&
    base.endsWith('an')
  );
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
  {
    vowel = 'o',
    closing = '',
    positionsEquivalent = true,
    addedHydrogen = [],
    prefixLocantsImplied = false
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
  // P-14.3.4.5, P-14.3.4.6: and where the substitution of the parent implies them
  // (heptafluorobutanoic acid, chlorotrioxetane; locant-omission.js).
  const omitPrefixLocants =
    prefixLocantsImplied ||
    ((parentLength === 1 || (retainedUsable && retained.substitution === 'all')) &&
      !cyclic &&
      !nitrogenSuffix) ||
    (prefixCount === 1 &&
      !nitrogenSuffix &&
      positionsEquivalent &&
      parentIsVertexTransitive(parentLength, cyclic, doubles, triples, suffixLocs));
  const prefix = citeNamePrefixes(groups, nitrogenPrefixes, omitPrefixLocants);
  if (prefix === null) return null;
  // A name that ends in a bracket keeps it after the final vowel, elided or not
  // (espiro[ciclo-hexano-1,1′-inden]-3′-ol, P-24.5.1).
  const hydride = base + vowel + closing,
    joined = suffix => base + (suffixNeedsLinkingVowel(suffix) ? vowel : '') + closing + suffix;
  let body = hydride;
  const retainedBenzene =
    aromatic && suffixLocs.length === 1 && suffixLocs[0] === 1 ? IUPAC_RETAINED_BENZENE_PARENTS[kind] : null;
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
      loc.length === 1 || terminalPair
        ? joined(suffix)
        : linkedSuffix(base, loc, suffix, vowel, citeLocant, closing);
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
        ? joined(suffix)
        : linkedSuffix(base, loc, suffix, vowel, citeSuffixLocant, closing);
  }
  // Retained parents: benzoic acid, phenol, aniline…; acetic acid, formamide…
  if (retainedBenzene) body = retainedBenzene;
  else if (retainedUsable) body = retained.name;
  // P-73.2.2.1, P-29.2: a saturated chain or monocycle with the cation at position 1 takes the
  // contracted form of its substituent group (metílio, propílio, ciclobutílio).
  else if (contractedYlium(kind, suffixLocs, base, doubles, triples, aromatic, positionsEquivalent))
    body = base.slice(0, -'an'.length) + IUPAC_SUFFIX_BY_KIND.ylium[1];
  // A hydride name that begins with locants (1H-pirrol, 1,3-tiazol) is separated by a hyphen.
  return prefix + (prefix && /^\d/.test(body) ? '-' : '') + body;
}
/* Writes a substitutive name from its description (see describeSubstitutiveName):
   stereodescriptors, prefixes, parent hydride with its unsaturation, suffix, and the class word
   "ácido" for acids (P-65.1.1). */
export function renderSubstitutiveName(description) {
  const body = renderSubstitutiveBody(description),
    { esterOrganyls = [], esterLocants = false, oxide = null } = description.suffix;
  // P-62.5: an amine oxide, its amine followed by the class name with its N locant
  // (N,N-dimetilmetanamina N-óxido).
  const name = body && oxide ? body + ' ' + citeLocant(oxide) + '-óxido' : body;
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
  // A structure with free valences (a unit or the central group of a multiplicative name) is
  // substituted at them: its positions are no longer equivalent (2,2′-oxydi(ethan-1-ol),
  // prop-1-ene-1,3-diyl).
  const freeValences = Boolean(attachmentLocants?.length);
  // P-14.3.4.2 (d): the locant of a lone multiple bond is omitted in any dinuclear chain, also
  // substituted (chloroethene, ethenol, ethene-1,2-diyl), and in unsubstituted propene and
  // propyne; P-31.1.3.1: and in an unsubstituted monocycle, where it is 1 (cyclohexene, but
  // 3-bromocyclohex-1-ene, P-14.4(e)).
  const omitSimpleUnsaturationLocant =
    doubles.length + triples.length === 1 &&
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
  const assemblyName = parent.assembly && ringAssemblyName(parent.assembly, Boolean(kind));
  if (parent.assembly && !assemblyName) return null;
  const named = heteroName || fusedName || systemName || assemblyName;
  // P-31.2.1: hydro prefixes just before the parent name, after the alphabetized prefixes.
  const hydrogenation = parent.hetero ?? parent.fused ?? parent.assembly,
    hydro = fusedName ? '' : hydroPrefix(parent.hetero?.hydro ?? []);
  if (hydro === null) return null;
  // P-68.3.1.2.1: an acyclic parent of two heteroatoms, its multiple bond in its name (hidrazina,
  // diazeno); P-14.3.4.4: its prefix locants are left out when no other isomer has these prefixes
  // (fenilhidrazina, difenildiazeno, but 1,1-dimetilhidrazina).
  const chain = parent.heteroChain && HETERO_CHAIN_PARENTS[parent.heteroChain];
  if (chain) {
    // P-93.5.1.4.1, P-14.3.4.2(d): the E/Z descriptor of the one double bond of diazene is cited
    // without its locant ((Z)-difenildiazeno).
    // P-68.3.1.2.4: a hydrazine bears its suffixes in their attached form, with locants unless
    // they and its positions are all equivalent (ácido hidrazinacarboxílico,
    // N-fenilhidrazinacarboxamida, 2-metilhidrazina-1-carboxamida, hidrazina-1,2-dicarboxamida).
    if (kind && (suffixForm(kind)?.form === 'chainEnd' || stereo.length)) return null;
    if (freeValences || stereo.some(d => !['E', 'Z'].includes(d.kind))) return null;
    const described = stereo.length ? '(' + stereo.map(d => d.kind).join(',') + ')-' : '';
    const name = renderName(
      prefixes,
      chain.base,
      kind,
      kind ? suffix.locants : [],
      [],
      [],
      false,
      false,
      2,
      kind ? suffix.nitrogenPrefixes : [],
      {
        vowel: chain.vowel,
        positionsEquivalent: Boolean(kind),
        prefixLocantsImplied:
          !kind &&
          twoAtomLocantsImplied(
            chain.room,
            prefixes.map(entry => entry.prefix),
            true
          )
      }
    );
    return name && (IUPAC_ACID_SUFFIX_KINDS.includes(kind) ? 'ácido ' : '') + described + name;
  }
  // P-67.1.1: phosphonic acid as a functional parent, its organyl group cited as a prefix without
  // a locant (ácido fenilfosfônico, ácido (2-cloroetil)fosfônico).
  if (parent.mononuclear && kind === 'phosphonicParent') {
    // As the unit of a multiplicative name it has no prefix (etano-1,2-di-ilbis(ácido fosfônico)).
    if (stereo.length || prefixes.length > (freeValences ? 0 : 1)) return null;
    if (freeValences) return 'ácido ' + suffixForm(kind).suffix;
    const cited = renderName(prefixes, '', null, [], [], [], false, false, 1, [], {
      vowel: '',
      prefixLocantsImplied: true
    });
    return cited === null ? null : 'ácido ' + cited + suffixForm(kind).suffix;
  }
  // P-73.1.1.1: a mononuclear heteroatom parent (sulfan-, of sulfânio).
  const base = parent.mononuclear
    ? (kind ? MONONUCLEAR_CATION_STEMS : MONONUCLEAR_PARENT_STEMS)[parent.mononuclear]
    : named
      ? hydro + (hydro && /^\d/.test(named.base) ? '-' : '') + named.base
      : parentBase(length, cyclic, aromatic, doubles, triples, omitSimpleUnsaturationLocant);
  if (!base) return null;
  // P-74.1.1, P-74.1.2: the cationic skeletal atoms of a zwitterion are cited first, "-io" with
  // its locants, and the anionic suffix follows it unelided (piridin-1-io-2-carboxilato).
  const cations = suffix.cations ?? [],
    cationSpelling = cations.length && IUPAC_SUFFIX_BY_KIND.ium[cations.length];
  if (cations.length && !cationSpelling) return null;
  const vowel = named ? named.vowel : 'o',
    closing = named?.closing ?? '';
  const ionBase = cations.length
    ? base +
      (suffixNeedsLinkingVowel(cationSpelling) ? vowel : '') +
      closing +
      '-' +
      cations.map(citeLocant).join(',') +
      '-' +
      cationSpelling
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
      vowel: cations.length ? '' : vowel,
      closing: cations.length ? '' : closing,
      positionsEquivalent: !named && !freeValences && !cations.length,
      addedHydrogen: hydrogenation?.added ?? [],
      prefixLocantsImplied: prefixLocantsImplied(
        { parent, suffix, prefixes, stereo, attachmentLocants },
        samePrefix
      )
    }
  );
  if (!name) return null;
  const described = stereo.length
    ? '(' + stereo.map(d => citeLocant(d.loc) + d.kind).join(',') + ')-' + name
    : name;
  return (IUPAC_ACID_SUFFIX_KINDS.includes(kind) ? 'ácido ' : '') + described;
}
