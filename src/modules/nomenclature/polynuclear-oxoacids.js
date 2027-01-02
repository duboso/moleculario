import { HALOGENS } from '../elements.js';
import { HALIDE_WORDS } from './acyl-halide-groups.js';
import { perceiveCharacteristicGroups } from './characteristic-groups.js';
import { IUPAC_MULTIPLIERS, hydrogenPrefix, nitrogenLocant } from './lexicon.js';
import { compareNumberingKeys } from './locants.js';
import { citeOrganylGroup, comparePrefixes, enclose, groupPrefixLocants } from './name-tree.js';
import { RANKED_AFTER, classOf, isHydroxyl } from './oxoacid-centers.js';
import { describeOxoacid, oxoacidAtoms } from './oxoacids.js';
import { collectSubstituentAtoms } from './perception.js';
import { compareGroupLetters, isPeroxyPair, peroxyLetters } from './peroxy-groups.js';
import { centerLocant, linkLocant, polyacidOf, polyacidWord } from './polynuclear-centers.js';
import { writeLocatedLetters, writeReplacements } from './polynuclear-names.js';
import { areSamePlacement, lettersOfPolyacid, placementOf } from './polynuclear-placements.js';
import { seniorSuffixClass } from './principal-group.js';
import { citeNamePrefixes } from './render.js';
import { classRank } from './suffixes.js';
import { describeNitrogenSubstituent } from './substituents.js';
/* P-67.2: the names of the acids of several central atoms (ácido difosfórico, hipodifosfônico, ditiônico), functional
   parent compounds, of their esters, anions, halides, amides and hydrazides, and of those with other atoms and groups
   in place of their oxygen atoms and -OH groups, which are prefixes (ácido 1,3-di-imidodifosfórico, tetracloreto
   2-tiodifosfórico). The central atoms are 1, 3, 5… and the atoms between them 2, 4…; in the hypo acids, 1 and 2.
   An acid cites every locant of its prefixes; its derivatives omit those without which the name still has one
   structure (ditio-hipodifosfonito). */

/* The name of a compound that is one of these; undefined when no two acids are joined in this way, null when it has no
   name here. */
export function namePolynuclearOxoacid(view, namer) {
  const chain = polyacidOf(view);
  if (!chain) return undefined;
  const { atoms, adj, heavy } = view,
    groups = chain.centers.flatMap(center => center.groups),
    kind = classOf({ groups }),
    charged = groups.some(({ charge }) => charge),
    owned = new Set([
      ...chain.centers.flatMap(oxoacidAtoms),
      ...chain.links.flatMap(({ atoms: own }) => own)
    ]);
  // P-74.1.3: a cationic group of an anion is a prefix of its organyl group.
  if (
    heavy.some(
      atom =>
        !owned.has(atom) &&
        atoms[atom].q &&
        !(atoms[atom].q === 1 && charged) &&
        !adj[atom].some(edge => atoms[edge.i].q)
    )
  )
    return null;
  if (!charged) {
    // P-41, P-67.2.6: beside a senior class the acid is a prefix.
    const senior = seniorSuffixClass(view, perceiveCharacteristicGroups(view));
    if (senior === null) return null;
    if (senior && classRank(senior) <= classRank(RANKED_AFTER[kind])) return undefined;
  }
  const described = describeChain(chain, view, namer, owned);
  if (!described || heavy.some(atom => !owned.has(atom))) return null;
  // P-31.1.4, P-67.2.2.1: from the end that gives the lowest locants.
  const [best] = [described, turned(described)]
    .map(own => citedParts(chain.polyacid, own, kind, charged))
    .sort((a, b) => compareNumberingKeys(a.key, b.key));
  return writeName(best, kind, charged);
}
/* The chain with the prefixes of its groups: {centers: [{doubles, groups: [{key, on ('H', '-' or a prefix), …}], center,
   nitrogens}], links: [{key, prefixes}]}, or null. */
function describeChain({ centers, links }, view, namer, covered) {
  const { atoms, adj } = view,
    own = centers.map(found => {
      const described = describeOxoacid(found, view, namer, covered);
      if (!described || described.hydrazides.flat(2).length) return null;
      const organyls = described.organyls.slice();
      return {
        doubles: found.doubles.map(({ key }) => key),
        groups: found.groups.map(({ key, root = null, charge }) => ({
          key,
          on: !isHydroxyl({ key }) ? null : root !== null ? organyls.shift().prefix : charge ? '-' : 'H'
        })),
        center: described.center,
        nitrogens: described.nitrogens,
        places: described.places
      };
    }),
    joined = links.map(({ key, atoms: [nitrogen], roots }) => ({
      key,
      prefixes: roots.map(root => {
        for (const atom of collectSubstituentAtoms(root, new Set([nitrogen]), adj, atoms)) covered.add(atom);
        return describeNitrogenSubstituent(nitrogen, root, adj, atoms, namer);
      })
    }));
  return own.every(Boolean) && joined.every(({ prefixes }) => prefixes.every(Boolean))
    ? { centers: own, links: joined }
    : null;
}
const turned = ({ centers, links }) => ({
  centers: centers.slice().reverse(),
  links: links
    .slice()
    .reverse()
    .map(link => ({
      ...link,
      key: isPeroxyPair(link.key ?? '') ? link.key.split('-').reverse().join('-') : link.key
    }))
});
/* What the name cites, numbered from one end: {polyacid, count, replaced, classes, letters, organyls [{prefix, key, loc}],
   hydrogens, substituents, key}, where `key` ranks the numbering: the principal groups, the replacement prefixes all
   together and in their order, the class words, the letters, the organyl groups, the hydrogen atoms, the substituents. */
function citedParts(polyacid, { centers, links }, kind, charged) {
  const { hypo } = polyacid,
    groups = centers.flatMap(({ groups: own }, k) =>
      own.map(group => ({ ...group, loc: centerLocant(hypo, k) }))
    ),
    isPrincipal = principalTest(groups, kind),
    replaced = [
      ...centers.flatMap(({ doubles }, k) => doubles.map(key => ({ key, loc: centerLocant(hypo, k) }))),
      ...groups.filter(group => !isPrincipal(group) || (isHydroxyl(group) && group.key !== 'O')),
      ...links.map(({ key }, k) => ({ key, loc: linkLocant(k) }))
    ]
      .filter(({ key }) => key !== null && key !== 'O')
      .map(({ key, loc }) => ({ key, loc })),
    isAcidKind = kind === 'acid' || kind === 'ester',
    classes = isAcidKind ? [] : groups.filter(isPrincipal).map(({ key, loc }) => ({ key, loc })),
    organyls = groups
      .filter(({ on }) => on && typeof on === 'object')
      .map(({ key, on, loc }) => ({ prefix: on, on: on.text, key, loc }))
      .sort((a, b) => comparePrefixes(a.prefix, b.prefix) || a.loc - b.loc),
    hydrogens = groups.filter(({ on }) => on === 'H').map(({ loc }) => ({ loc })),
    letters = kind === 'acid' && !charged ? lettersOfPolyacid({ centers }, hypo) : [],
    // `center`: the locant of the atom that bears it, itself or by its nitrogen atom.
    cited = (prefix, loc) => ({ prefix, loc, center: loc }),
    substituents = {
      numeric: [
        ...centers.flatMap(({ center }, k) => center.map(prefix => cited(prefix, centerLocant(hypo, k)))),
        ...links.flatMap(({ prefixes }, k) => prefixes.map(prefix => cited(prefix, linkLocant(k))))
      ],
      nitrogen: centers.flatMap(({ nitrogens }, k) =>
        nitrogens.flatMap((list, primes) =>
          list.map(prefix => ({
            ...cited(prefix, centerLocant(hypo, k)),
            loc: nitrogenLocant(centerLocant(hypo, k), primes)
          }))
        )
      ),
      places: centers.reduce((sum, { places }) => sum + places, 0)
    },
    structure = {
      centers: centers.map(({ doubles, groups: own }) => ({
        doubles,
        groups: own.map(({ key, on }) => ({ key, on: on?.text ?? on ?? undefined }))
      })),
      links: hypo ? [] : links.map(({ key }) => key)
    },
    locants = list => list.map(({ loc }) => loc),
    sorted = list => locants(list).sort((a, b) => a - b),
    inOrder = (list, textOf) =>
      locants(
        list.slice().sort((a, b) => (textOf(a) < textOf(b) ? -1 : textOf(a) > textOf(b) ? 1 : a.loc - b.loc))
      );
  return {
    ...{
      polyacid,
      count: centers.length,
      replaced,
      classes,
      letters,
      organyls,
      hydrogens,
      substituents,
      structure
    },
    key: [
      sorted(groups.filter(isPrincipal)),
      sorted(replaced),
      inOrder(replaced, ({ key }) => writeReplacements([{ key, loc: null }])),
      inOrder(classes, ({ key }) => HALIDE_WORDS[key] ?? key),
      locants(letters.slice().sort((a, b) => compareGroupLetters(a.key, b.key) || a.loc - b.loc)),
      sorted(organyls),
      locants(organyls),
      organyls.length ? sorted(hydrogens) : [],
      sorted(substituents.numeric),
      substituents.nitrogen.map(({ center }) => center),
      // P-31.1.4.3.4: the lowest locants to the prefix cited first.
      substituents.numeric
        .concat(substituents.nitrogen)
        .sort((a, b) => comparePrefixes(a.prefix, b.prefix) || a.center - b.center)
        .map(({ center }) => center)
    ]
  };
}
/* Whether a group is one of the principal class: the acid and ester groups, or those of the class words, which are the
   halogens where there are some beside pseudohalogen groups. */
function principalTest(groups, kind) {
  if (kind === 'acid' || kind === 'ester') return isHydroxyl;
  if (kind !== 'halide') return ({ key }) => key === kind;
  const withHalogens = groups.some(({ key }) => HALOGENS.includes(key));
  return ({ key }) => (withHalogens ? HALOGENS.includes(key) : Boolean(HALIDE_WORDS[key]));
}
/* The name that cites the fewest locants and still has one structure. */
function writeName(parts, kind, charged) {
  const isAcid = kind === 'acid' && !charged,
    isDerivative = !['acid', 'ester'].includes(kind),
    prefixes = citeSubstituents(parts);
  if (prefixes === null) return null;
  const isLettered = parts.replaced.some(isHydroxyl),
    isUniform = new Set(parts.organyls.map(({ on }) => on)).size < 2,
    forms = [
      ...(isAcid || prefixes.located ? [] : [{}]),
      ...(isAcid || prefixes.located || !isLettered || parts.replaced.length > 1
        ? []
        : [{ bearers: 'letters' }]),
      ...(new Set(parts.classes.map(({ key }) => key)).size > 1 ? [] : [{ replaced: true }]),
      ...(isLettered ? [{ replaced: true, bearers: 'letters' }] : []),
      { replaced: true, classes: true, bearers: 'located' },
      { replaced: true, classes: true, bearers: 'located', hydrogens: true }
    ].filter(({ bearers }) => bearers || isUniform);
  for (const form of forms) {
    const without = (list, isCited) => (isCited ? list : list.map(item => ({ ...item, loc: null }))),
      isLocated = form.bearers === 'located',
      cited = {
        ...parts,
        replaced: without(parts.replaced, form.replaced),
        classes: without(parts.classes, form.classes),
        organyls: without(parts.organyls, isLocated).map(organyl => ({
          ...organyl,
          key: form.bearers && isLettered ? organyl.key : null
        })),
        hydrogens: without(parts.hydrogens, form.hydrogens)
      };
    const placement = placementOf({
      ...cited,
      replaced: [...cited.replaced, ...cited.classes],
      derivative: isDerivative,
      charged
    });
    // Where the name leaves it untold, the hydrogen atoms of an anion can be on other atoms.
    if (placement && (!parts.organyls.length || areSamePlacement(placement, parts.structure)))
      return writeForm(cited, kind, charged, prefixes.text);
  }
  return null;
}
/* The prefixes of the substituents: {text, located}; without locants where every place on the nitrogen atoms has the same
   group (tetra-amida octametildifosfórica); null when they cannot be cited. */
function citeSubstituents({ replaced, substituents: { numeric, nitrogen, places } }) {
  const isUniform =
      !numeric.length &&
      // The nitrogen atoms of the prefixes have locants, as these do.
      !replaced.some(({ key }) => key === 'amide' || key === 'imide') &&
      nitrogen.length === places &&
      nitrogen.every(({ prefix }) => prefix.text === nitrogen[0].prefix.text),
    text = isUniform
      ? citeNamePrefixes(groupPrefixLocants(nitrogen.map(({ prefix }) => ({ prefix, loc: 1 }))), [], true)
      : citeNamePrefixes(groupPrefixLocants(numeric), nitrogen, false);
  return text === null ? null : { text, located: Boolean(text) && !isUniform };
}
function writeForm(cited, kind, charged, substituents) {
  const { polyacid, count, replaced, classes, letters, organyls, hydrogens } = cited,
    replacements = writeReplacements(replaced),
    prefixes = substituents + (substituents && /^\d/.test(replacements) ? '-' : '') + replacements,
    name = word => prefixes + polyacidWord(polyacid, count, word);
  if (classes.length) return writeDerivative(classes, name(polyacid.stem));
  if (kind === 'acid' && !charged)
    return (letters.length ? writeLocatedLetters(letters) + '-' : '') + 'ácido ' + name(polyacid.stem);
  const hydrogenLocants = organyls.length ? hydrogens.map(({ loc }) => loc).filter(loc => loc !== null) : [],
    anion =
      (hydrogenLocants.length ? hydrogenLocants.sort((a, b) => a - b).join(',') + '-' : '') +
      hydrogenPrefix(hydrogens.length) +
      (hydrogens.length && prefixes ? enclose(name(polyacid.anion)) : name(polyacid.anion));
  if (!organyls.length) return anion;
  const words = [...groupPrefixLocants(organyls.map(({ prefix, ...rest }) => ({ prefix, loc: rest })))]
    .sort(([a], [b]) => comparePrefixes(a, b))
    .map(([prefix, bearers]) => {
      const word = citeOrganylGroup(
          prefix,
          bearers.map(() => 1),
          false
        ),
        locants = writeBearers(bearers);
      if (!word || !locants) return word;
      return (
        locants + '-' + (bearers.length === 1 && (prefix.compound || /\d/.test(word)) ? enclose(word) : word)
      );
    });
  return words.every(Boolean) ? anion + ' de ' + words.join(', ').replace(/, (?=[^ ]+$)/, ' e ') : null;
}
/* The locants of the groups that bear an organyl group: 1,3 or O¹,S³ or O,S; '' without any. */
function writeBearers(bearers) {
  if (bearers.every(({ key }) => key !== null))
    return bearers.some(({ loc }) => loc !== null)
      ? writeLocatedLetters(bearers)
      : bearers
          .map(({ key }) => key)
          .sort(compareGroupLetters)
          .map(peroxyLetters)
          .join(',');
  return bearers
    .map(({ loc }) => loc)
    .filter(loc => loc !== null)
    .sort((a, b) => a - b)
    .join(',');
}
/* P-67.2.3, P-67.2.4: the class words of a halide, an amide or a hydrazide before the adjective, which agrees with them:
   1-brometo e 3-cloreto 2-imidodifosfônicos, tetra-amida difosfórica. */
function writeDerivative(classes, adjective) {
  const words = new Map();
  for (const { key, loc } of classes) {
    const word = { amide: 'amida', hydrazide: 'hidrazida' }[key] ?? HALIDE_WORDS[key];
    words.set(word, [...(words.get(word) ?? []), loc]);
  }
  const isFeminine = words.size === 1 && /ida$/.test([...words.keys()][0]);
  return (
    [...words]
      .sort(([a], [b]) => (a < b ? -1 : 1))
      .map(([word, locants]) => {
        const cited = locants.filter(loc => loc !== null).sort((a, b) => a - b);
        return (
          (cited.length ? cited.join(',') + '-' : '') +
          (locants.length > 1 ? IUPAC_MULTIPLIERS[locants.length] : '') +
          word
        );
      })
      .join(' e ') +
    ' ' +
    (isFeminine ? adjective.replace(/o$/, 'a') : adjective) +
    (words.size > 1 ? 's' : '')
  );
}
