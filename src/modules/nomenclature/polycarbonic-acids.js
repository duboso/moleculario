import { HALIDE_STRUCTURES, HALIDE_WORDS } from './acyl-halide-groups.js';
import { addNameAtom, addNameBond, addPrefix, beginOrganyls, validateNamedGraph } from './graph-builder.js';
import {
  IUPAC_MULTIPLIERS,
  anionName,
  hydrogenPrefix,
  nitrogenLocant,
  readNitrogenLocant,
  unenclose
} from './lexicon.js';
import { functionalName } from './name-composition.js';
import { citeOrganylGroup, comparePrefixes, enclose, groupPrefixLocants } from './name-tree.js';
import { compareNumberingKeys } from './locants.js';
import { collectSubstituentAtoms } from './perception.js';
import {
  CLASS_WORDS,
  DOUBLES,
  END_PREFIXES,
  HYDROXYL_PREFIXES,
  LINKS,
  polycarbonicClass
} from './polycarbonic-chains.js';
import { estersTakeLetters, lettersOfAcid, peroxyLetters } from './peroxy-groups.js';
import { writeLocatedLetters } from './polynuclear-names.js';
import { selectPrincipalCharacteristicGroup } from './principal-group.js';
import { citeNamePrefixes } from './render.js';
import { describeAlkyl, describeNitrogenSubstituent } from './substituents.js';
import { REPLACEMENT_CHALCOGENS } from './replacement-chalcogens.js';
import { perceiveCharacteristicGroups } from './characteristic-groups.js';
import { parsePrefixNames } from './prefixes.js';
/* P-65.2.3, P-66.1.6.1.4, P-66.1.6.3, P-66.4.1.2.2: di-, tri- and tetracarbonic acids, HO-[CO-O]n-H, and
   what is made of them: esters, halides (P-65.5.3.2), diamides (condensed ureas and guanidines) and
   dihydrazides. The chain is numbered from one carbon atom to the other, C1, link 2, C3, link 4…; the
   groups in place of its oxygen atoms are prefixes in alphabetical order with those locants (ácido
   2-imidodicarbônico, diamida 2-imido-1-tiodicarbônica); with =NH in place of every =O the acid is
   "carbonimídico" (diamida imidodicarbonimídica). */
const MAX_CARBONS = 4;

/* ---------------------------------------------------------------- structure → name */

/* P-65.5.3.2, P-66.1.6.1.4, P-66.1.6.3: the halides, diamides and dihydrazides, when they are the senior
   class; undefined when they are not. */
export function namePolycarbonicDerivative(view, namer) {
  const groups = perceiveCharacteristicGroups(view),
    chains = groups.polycarbonic.filter(chain =>
      ['halide', 'amide', 'hydrazide'].includes(polycarbonicClass(chain))
    );
  if (!chains.length) return undefined;
  const kind = selectPrincipalCharacteristicGroup(view, groups)?.kind;
  if (!['carbonicHalide', 'polycarbonicAmide'].includes(kind)) return undefined;
  return chains.length === 1 ? namePolycarbonicChain(chains[0], view, namer) : null;
}
/* The name of a structure that is one such chain with its groups; null when it cannot be given. */
export function namePolycarbonicChain(chain, view, namer) {
  const kind = polycarbonicClass(chain);
  if (!kind || chain.carbons.length > MAX_CARBONS) return null;
  const mirrored = {
      carbons: chain.carbons.slice().reverse(),
      links: chain.links.slice().reverse(),
      ends: chain.ends.slice().reverse()
    },
    named = [chain, mirrored].map(order => describeChain(order, kind, view, namer)).filter(Boolean);
  if (!named.length) return null;
  return named.sort((a, b) => compareNumberingKeys(a.key, b.key) || (a.name < b.name ? -1 : 1))[0].name;
}
function describeChain({ carbons, links, ends }, kind, view, namer) {
  const { adj, atoms, heavy } = view,
    covered = new Set([
      ...carbons.flatMap(({ atom, double }) => [atom, ...double.atoms]),
      ...links.flatMap(link => link.atoms),
      ...ends.flatMap(end => end.atoms)
    ]),
    last = 2 * carbons.length - 1,
    replaced = [],
    located = [],
    allImido = carbons.every(({ double }) => double.kind === 'N') && ['amide', 'hydrazide'].includes(kind),
    allHydrazono =
      carbons.every(({ double }) => double.kind === 'NN') && ['amide', 'hydrazide'].includes(kind),
    describe = (nitrogen, root, loc) => {
      for (const atom of collectSubstituentAtoms(root, new Set([nitrogen]), adj, atoms)) covered.add(atom);
      const prefix = describeNitrogenSubstituent(nitrogen, root, adj, atoms, namer);
      if (prefix) located.push({ loc, prefix });
      return Boolean(prefix);
    };
  for (const [k, { double }] of carbons.entries()) {
    const at = 2 * k + 1;
    if (DOUBLES[double.kind] && !allImido && !allHydrazono) replaced.push([DOUBLES[double.kind], at]);
    if (!double.roots.every(root => describe(double.atoms[0], root, nitrogenLocant(at, 1)))) return null;
  }
  for (const [k, link] of links.entries()) {
    if (LINKS[link.kind].prefix) replaced.push([LINKS[link.kind].prefix, 2 * k + 2]);
    if (!link.roots.every(root => describe(link.atoms[0], root, 2 * k + 2))) return null;
  }
  const isAcid = kind === 'acid' || kind === 'ester',
    // P-65.2.3.1.2.2: the acid groups and those of the esters whose letters are cited.
    letters = [],
    lettered = new Set();
  for (const [k, end] of ends.entries()) {
    const at = k ? last : 1;
    if (end.kind === 'hydroxy') {
      const { kind: double } = carbons[k ? carbons.length - 1 : 0].double,
        // What the locants of the replacement prefixes do not tell: =S and -SH.
        atDoubles = ['O', ...Object.keys(REPLACEMENT_CHALCOGENS)].filter(element => element === double);
      if (HYDROXYL_PREFIXES[end.key]) replaced.push([HYDROXYL_PREFIXES[end.key], at]);
      if (end.root === null)
        letters.push(...lettersOfAcid([end.key], atDoubles).map(key => ({ key, loc: at })));
      else if (estersTakeLetters([end.key], atDoubles, true)) lettered.add(at);
    } else if (isAcid) replaced.push([END_PREFIXES[end.kind], at]);
    if (!end.roots.every(root => describe(end.atoms[0], root, nitrogenLocant(at, 0)))) return null;
  }
  const organyls = [];
  for (const [k, end] of ends.entries()) {
    if (end.kind !== 'hydroxy' || end.root === null) continue;
    const from = new Set(end.atoms),
      prefix = describeAlkyl(end.root, from, adj, atoms, namer);
    if (!prefix) return null;
    for (const atom of collectSubstituentAtoms(end.root, from, adj, atoms)) covered.add(atom);
    organyls.push({ prefix, loc: k ? last : 1, key: end.key });
  }
  if (heavy.some(atom => !covered.has(atom))) return null;
  // P-65.6.3.3: the hydrogen atom of a partial ester has no letter.
  if (organyls.length && letters.length) return null;
  const grouped = new Map();
  for (const [word, at] of replaced) {
    if (!grouped.has(word)) grouped.set(word, []);
    grouped.get(word).push(at);
  }
  for (const at of grouped.values()) at.sort((a, b) => a - b);
  const words = [...grouped].sort(([a], [b]) => (a < b ? -1 : 1)),
    linksOnly =
      (allImido || allHydrazono) &&
      words.length === 1 &&
      words[0][0] === 'imido' &&
      words[0][1].length === links.length,
    single =
      words.length === 1 &&
      words[0][1].length === 1 &&
      isAcid &&
      !located.length &&
      ends.some(end => end.kind !== 'hydroxy'),
    // P-14.3.4.5: ácido pentatiodicarbônico; its amides cite them (diamida 1,2,3-tritiodicarbônica).
    everyOxygen = isAcid && words.length === 1 && words[0][1].length === oxygenPlaces(carbons.length).length,
    cited = words
      .map(([word, at]) => {
        const text = (at.length > 1 ? IUPAC_MULTIPLIERS[at.length] : '') + word;
        return linksOnly || single || everyOxygen ? text : at.join(',') + '-' + text;
      })
      .join('-'),
    prefixes = citeNamePrefixes(
      new Map([...groupPrefixLocants(located.filter(({ loc }) => typeof loc === 'number'))]),
      located.filter(({ loc }) => typeof loc !== 'number'),
      false
    );
  if (prefixes === null) return null;
  const stem =
      prefixes +
      (prefixes && /^\d/.test(cited) ? '-' : '') +
      cited +
      IUPAC_MULTIPLIERS[carbons.length] +
      (allImido ? 'carbonimidico' : allHydrazono ? 'carbonohidrazonico' : 'carbonico'),
    key = [
      replaced.map(([, at]) => at).sort((a, b) => a - b),
      words.flatMap(([, at]) => at),
      located
        .map(({ loc }) => (typeof loc === 'number' ? loc : readNitrogenLocant(loc).at))
        .sort((a, b) => a - b),
      located
        .slice()
        .sort((a, b) => comparePrefixes(a.prefix, b.prefix))
        .map(({ loc }) => (typeof loc === 'number' ? loc : readNitrogenLocant(loc).at))
    ];
  const name = nameOf();
  return name && { name, key };
  function nameOf() {
    if (!organyls.length && isAcid)
      return (letters.length ? writeLocatedLetters(letters) + '-' : '') + 'ácido ' + stem;
    if (isAcid) {
      const groups = [...groupPrefixLocants(organyls)].sort(([a], [b]) => comparePrefixes(a, b)),
        hydrogens = ends.filter(end => end.root === null && end.kind === 'hydroxy').length,
        symmetric =
          compareNumberingKeys(
            [replaced.map(([word, at]) => word + at).sort()],
            [replaced.map(([word, at]) => word + (last + 1 - at)).sort()]
          ) === 0 && !located.length,
        // P-65.6.3.3: 1-tiodicarbonato de 3-etila e 1-S-metila.
        isLocated = lettered.size > 0 || (groups.length + hydrogens > 1 && !symmetric),
        withLetter = loc => loc + '-' + peroxyLetters(organyls.find(organyl => organyl.loc === loc).key),
        text = groups.map(([prefix, locants]) =>
          citeOrganylGroup(
            prefix,
            locants,
            isLocated,
            locants.some(loc => lettered.has(loc)) ? withLetter : undefined
          )
        ),
        anion = anionName(stem);
      if (!text.every(Boolean)) return null;
      return (
        hydrogenPrefix(hydrogens) +
        (hydrogens && /^[\dN(]/.test(anion) ? enclose(anion) : anion) +
        ' de ' +
        text.join(' e ')
      );
    }
    const feminine = stem.slice(0, -1) + 'a',
      isHalide = kind === 'halide',
      kinds = ends.map(end => end.kind);
    if (!isHalide || kinds[0] === kinds[1])
      return 'di' + CLASS_WORDS[kinds[0]] + ' ' + (isHalide && !kinds[0].startsWith('az') ? stem : feminine);
    const ordered = kinds
      .map((group, k) => ({ word: HALIDE_WORDS[group], at: k ? last : 1 }))
      .sort((a, b) => (a.word < b.word ? -1 : 1));
    // P-65.5.3.2: their locants when the two ends of the acid differ.
    const cite = replaced.some(
      ([word, at]) => !replaced.some(([other, to]) => other === word && to === last + 1 - at)
    );
    return ordered.map(({ word, at }) => (cite ? at + '-' : '') + word).join(' e ') + ' ' + stem + 's';
  }
}

/* ---------------------------------------------------------------- name → structure */

/* The locants of the oxygen atoms of an acid of `count` carbon atoms: 1,1,2,3,3 in dicarbonic acid. */
const oxygenPlaces = count => [1, ...Array.from({ length: 2 * count - 1 }, (_, k) => k + 1), 2 * count - 1];
const COUNTS = Object.freeze({ di: 2, tri: 3, tetra: 4 });
const REPLACEMENTS = [
  ...new Set([
    ...Object.values(HYDROXYL_PREFIXES).filter(Boolean),
    'imido',
    'hidrazono',
    ...Object.values(END_PREFIXES)
  ])
].sort((a, b) => b.length - a.length);
const multipliers = '(?:di|tri|tetra|penta|hexa|hepta)?',
  REPLACEMENT = `(?:(?:\\d(?:,\\d)*-)?${multipliers}(?:${REPLACEMENTS.join('|')}))`;
const POLYCARBONIC = new RegExp(
  `^(.*?)-?(${REPLACEMENT}(?:-?${REPLACEMENT})*)?(di|tri|tetra)(carbonico|carbonimidico|carbonohidrazonico)$`
);
/* The class word before the name of an acid (diamida 2-imidodicarbônica, 1-cloreto e 5-brometo …):
   [{group, at}] for the two ends (at null without a locant); null for another word. */
export function readClassWords(text) {
  const words = text.split(/\s+e\s+/),
    double = /^di-?(.+)$/.exec(words[0]),
    groupOf = word => Object.keys(CLASS_WORDS).find(key => CLASS_WORDS[key] === word);
  if (words.length === 1) {
    const group = double && groupOf(double[1]);
    return group ? [group, group].map(own => ({ group: own, at: null })) : null;
  }
  const read = words
    .map(word => /^(?:(\d)-)?(.+)$/.exec(word))
    .map(([, at, word]) => ({ group: groupOf(word), at: at ? +at : null }));
  return read.length === 2 && read.every(({ group }) => HALIDE_WORDS[group]) ? read : null;
}
/* Name reader; `classWords` those of readClassWords, null for the acids and their esters. */
export function readPolycarbonicAcid(
  { s, stereo, nitrogenPrefixes, esterOrganyls, oxide, acidLetters, acidLocants, classWords = null },
  parseName
) {
  const [, hydrogen, anion] = /^(hidrogeno)(.+)$/.exec(s) ?? [],
    match = POLYCARBONIC.exec(hydrogen ? unenclose(anion) : s);
  if (!match || stereo.length || oxide) return undefined;
  const [, prefixText, replacementText = '', multiplier, ending] = match,
    count = COUNTS[multiplier],
    last = 2 * count - 1,
    chain = {
      doubles: Array(count).fill(
        ending === 'carbonimidico' ? 'N' : ending === 'carbonohidrazonico' ? 'NN' : 'O'
      ),
      links: Array(count - 1).fill('O'),
      ends: ['hydroxy', 'hydroxy'],
      keys: ['O', 'O'],
      // The replacement prefixes at an end, to be put on its =O or its -OH.
      untold: [[], []]
    };
  for (const [, locants, times, word] of replacementText.matchAll(
    new RegExp(`(\\d(?:,\\d)*)?-?(${multipliers})(${REPLACEMENTS.join('|')})`, 'g')
  )) {
    const cited = locants?.split(',').map(Number),
      // 2-ditioperoxi is one -S-S-.
      isOnePair = times === 'di' && REPLACEMENTS.includes(times + word) && cited?.length !== 2,
      written = isOnePair ? times + word : word,
      number =
        times && !isOnePair ? [null, null, 'di', 'tri', 'tetra', 'penta', 'hexa', 'hepta'].indexOf(times) : 1,
      isEnd = Object.values(END_PREFIXES).includes(word),
      at = cited
        ? cited
        : isEnd && number === 1
          ? [1]
          : word === 'imido' && ending !== 'carbonico' && number === count - 1
            ? chain.links.map((_, k) => 2 * k + 2)
            : !classWords && number === oxygenPlaces(count).length
              ? oxygenPlaces(count)
              : null;
    if (!at || at.length !== number) return null;
    for (const locant of at) if (!replace(written, locant, isEnd)) return null;
  }
  function replace(word, locant, isEnd) {
    if (locant < 1 || locant > last) return false;
    if (locant % 2 === 0) {
      const link = Object.keys(LINKS).find(key => LINKS[key].prefix === word);
      if (!link || chain.links[locant / 2 - 1] !== 'O') return false;
      chain.links[locant / 2 - 1] = link;
      return true;
    }
    const carbon = (locant - 1) / 2,
      end = locant === 1 ? 0 : locant === last ? 1 : null;
    if (isEnd) {
      if (end === null || chain.ends[end] !== 'hydroxy') return false;
      chain.ends[end] = Object.keys(END_PREFIXES).find(key => END_PREFIXES[key] === word);
      return true;
    }
    if (end !== null && Object.values(HYDROXYL_PREFIXES).includes(word)) {
      chain.untold[end].push(word);
      return true;
    }
    const element = Object.keys(DOUBLES).find(key => DOUBLES[key] === word);
    if (!element || chain.doubles[carbon] !== 'O') return false;
    chain.doubles[carbon] = element;
    return true;
  }
  // The ends each class word names (both, for a single one).
  const wordEnds = [];
  if (classWords) {
    if (chain.ends.some(end => end !== 'hydroxy')) return null;
    for (const [k, { group, at }] of classWords.entries()) {
      const end = at === null ? k : at === 1 ? 0 : at === last ? 1 : null;
      if (end === null) return null;
      chain.ends[end] = group;
      wordEnds.push(end);
    }
  }
  const letters = readLetters();
  if (!letters || ![0, 1].every(placeUntold)) return null;
  return build();

  /* The letter cited for each end, by the word of the acid or the organyl groups of its ester; null when one is of no end. */
  function readLetters() {
    const found = [null, null],
      cited = esterOrganyls.length
        ? esterOrganyls.filter(({ atom }) => atom).map(({ loc, atom }) => ({ loc, key: atom }))
        : (acidLetters ?? []).map((key, k) => ({ loc: acidLocants[k], key })),
      free = [0, 1].filter(end => chain.ends[end] === 'hydroxy');
    for (const { loc, key } of cited) {
      const end = loc === null ? (free.length === 1 ? free[0] : -1) : [1, last].indexOf(loc);
      if (end < 0 || !key || found[end]) return null;
      found[end] = key;
    }
    return found;
  }
  /* P-65.2.3.1.2.2: puts the atoms of the replacement prefixes at an end on its =O and its -OH; false when the name does
     not tell where one of them is. */
  function placeUntold(end) {
    const words = chain.untold[end],
      carbon = end ? count - 1 : 0,
      letter = letters[end],
      isHydroxy = chain.ends[end] === 'hydroxy',
      keysOf = word => Object.keys(HYDROXYL_PREFIXES).filter(key => HYDROXYL_PREFIXES[key] === word),
      elementOf = word => Object.keys(DOUBLES).find(key => DOUBLES[key] === word) ?? null,
      ways = [];
    if (words.length > 2) return false;
    for (const onHydroxyl of [null, ...words.keys()])
      for (const key of onHydroxyl === null ? ['O'] : keysOf(words[onHydroxyl])) {
        const others = words.filter((_, k) => k !== onHydroxyl).map(elementOf);
        if (others.length > 1 || others.includes(null) || (!isHydroxy && key !== 'O')) continue;
        if (others.length && chain.doubles[carbon] !== 'O') continue;
        if (!letter || letter === key) ways.push({ key, double: others[0] ?? chain.doubles[carbon] });
      }
    const [way, ...more] = ways;
    if (!way || more.some(other => other.key !== way.key || other.double !== way.double)) return false;
    chain.keys[end] = way.key;
    chain.doubles[carbon] = way.double;
    return true;
  }
  function build() {
    const graph = { atoms: [], bonds: [] },
      carbons = [],
      imino = [],
      linkAtoms = [],
      amino = [null, null],
      hydroxyls = [null, null],
      endAtoms = [];
    for (let k = 0; k < count; k++) {
      const carbon = addNameAtom(graph, 'C'),
        double = addNameAtom(graph, chain.doubles[k] === 'NN' ? 'N' : chain.doubles[k]);
      carbons.push(carbon);
      addNameBond(graph, carbon, double, 2);
      if (chain.doubles[k] === 'NN') addNameBond(graph, double, addNameAtom(graph, 'N'));
      imino.push(chain.doubles[k] === 'N' ? double : null);
      if (!k) continue;
      let previous = carbons[k - 1];
      const own = LINKS[chain.links[k - 1]].atoms.map(element => {
        const atom = addNameAtom(graph, element);
        addNameBond(graph, previous, atom);
        return (previous = atom);
      });
      addNameBond(graph, previous, carbon);
      linkAtoms.push(own);
    }
    chain.ends.forEach((kind, end) => {
      const carbon = carbons[end ? count - 1 : 0],
        structure =
          kind === 'hydroxy'
            ? chain.keys[end].split('-').map((element, k) => [element, k - 1, 1])
            : kind === 'amide'
              ? [['N', -1, 1]]
              : kind === 'hydrazide'
                ? [
                    ['N', -1, 1],
                    ['N', 0, 1]
                  ]
                : HALIDE_STRUCTURES[kind],
        own = [];
      for (const [element, to, order, q = 0] of structure) {
        const atom = addNameAtom(graph, element);
        graph.atoms[atom].q = q;
        addNameBond(graph, to < 0 ? carbon : own[to], atom, order);
        own.push(atom);
      }
      endAtoms.push(own);
      if (kind === 'amide') amino[end] = own[0];
      if (kind === 'hydroxy') hydroxyls[end] = own.at(-1);
    });
    const endAt = at => (at === 1 ? 0 : at === last ? 1 : null);
    for (const { loc, prefix } of nitrogenPrefixes) {
      const { at, primes } = readNitrogenLocant(loc),
        target = primes === 0 ? amino[endAt(at)] : primes === 1 ? imino[(at - 1) / 2] : null;
      if (at === null || target === null || target === undefined) return null;
      addPrefix(graph, target, prefix, parseName);
    }
    const read = prefixText ? parsePrefixNames(prefixText, parseName, true) : [];
    if (!read) return null;
    for (const { loc, prefix } of read) {
      if (loc % 2 || chain.links[loc / 2 - 1] !== 'N') return null;
      addPrefix(graph, linkAtoms[loc / 2 - 1][0], prefix, parseName);
    }
    const free = hydroxyls.filter(atom => atom !== null);
    if (esterOrganyls.length) {
      if (esterOrganyls.length + (hydrogen ? 1 : 0) !== free.length) return null;
      const isSymmetric = ['ends', 'keys', 'doubles', 'links'].every(
          part => chain[part].join() === chain[part].slice().reverse().join()
        ),
        isUniform = !hydrogen && new Set(esterOrganyls.map(({ prefix }) => prefix.text)).size === 1;
      if (!isSymmetric && !isUniform && esterOrganyls.some(({ loc }) => loc === null)) return null;
      beginOrganyls(graph);
      for (const [k, { loc, prefix }] of esterOrganyls.entries()) {
        const target = loc === null ? free[k] : hydroxyls[endAt(loc)];
        if (target === null || target === undefined) return null;
        addPrefix(graph, target, prefix, parseName);
      }
    } else if (hydrogen) return null;
    const single = chain.ends[0] === chain.ends[1];
    return functionalName(
      validateNamedGraph(graph),
      !wordEnds.length ? [] : single ? [endAtoms.flat()] : wordEnds.map(end => endAtoms[end])
    );
  }
}
