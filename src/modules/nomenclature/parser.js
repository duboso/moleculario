import { impliedPrefixLocants, samePrefix } from './locant-omission.js';
import { MAX_SEARCH_CHARS, norm } from '../constants.js';
import { NomenclatureError, rethrowUnlessRefusal } from './errors.js';
import {
  addNameAtom,
  addNameBond,
  addPrefix,
  assemblyHasLocants,
  buildSubstitutiveStructure,
  completeNamedStructure,
  setNamedBondOrder,
  validateNamedGraph,
  completePrefixStereodescriptors
} from './graph-builder.js';
import {
  internalSpelling,
  IUPAC_COMPLEX_MULTIPLIERS,
  IUPAC_MULTIPLIERS,
  IUPAC_ROOTS,
  citeLocant,
  LOCANT_PATTERN,
  nitrogenLocant,
  normalizeEnclosingMarks,
  normalizeEnglishIUPACName,
  organylGroupName,
  organylWord,
  protectStereodescriptors,
  readLocant,
  readNitrogenLocant,
  restoreStereodescriptors,
  SUPERSCRIPT_DIGITS,
  MAX_PRIMES,
  HETERO_CHAIN_PARENTS
} from './lexicon.js';
import {
  hasLongestNamedParent,
  hasPreferredNumbering,
  ketoneLocantsBondedToSkeleton,
  parentIsVertexTransitive,
  validNamedParent
} from './numbering.js';
import {
  acidNameFromAcylPrefix,
  IUPAC_PREFIXES,
  readPrefixTree,
  recognizedPrefixName,
  requirePrefixTree
} from './prefixes.js';
import { nameSimpleAcyclicReplacement, nameSimpleCyclicReplacement } from './replacement.js';
import { buildCentralGroup, readMultiplicativeName } from './multiplicative.js';
import { readMononuclearHydrideName } from './mononuclear.js';
import { readAcyliumName } from './acylium.js';
import { fusedTemplateNamed } from './fused-rings.js';
import { assemblyReadLocant, readHydrideEnding, readSubstitutiveParents } from './substitutive-grammar.js';
import { namedGraphsEquivalent } from './verification.js';
import { twoAtomLocantsImplied, twoAtomPlacements } from './name-tree.js';
import { readSaltName } from './salts.js';
/* Whether a word of letters is a prefix the prefix grammar reads (readPrefixTree), memoized:
   prefix runs are scanned for their longest prefix word at each position. */
const prefixWords = new Map();
/* An enclosed prefix stands in the run as two private-use characters, so it is a single word. */
const ENCLOSED_TOKEN = '\uE000',
  ENCLOSED_TOKEN_INDEX = 0xe100;
function readPrefixWord(word) {
  if (!prefixWords.has(word)) prefixWords.set(word, Boolean(readPrefixTree(word)));
  return prefixWords.get(word);
}
/* Reads a run of substituent prefixes with their locants and multiplying prefixes:
   [{loc, prefix}], prefix trees (name-tree.js); null if the text is not such a run. */
/* Reads a sequence of substituent prefixes with their locants; primed locants (4′) only when
   `allowPrimed` (a ring assembly parent, P-28.2.1). */
/* The locants of a prefix: numerals, with the letter of a fusion atom (4a-metil, P-25.3.1.3) or
   of an interior atom (3a¹-metil, P-25.3.3.3), and primed when allowed. Which locants the parent
   has is checked when the name is assembled. A letter belongs to a locant only before a
   superscript, a comma, a prime or a hyphen. */
// A number with a superscript alone is an interior atom next to a fusion heteroatom (8¹) or a
// composite locant of a ring assembly (2⁵, P-28.3.1).
const PREFIX_LOCANT = `\\d+(?:[a-i](?:[${SUPERSCRIPT_DIGITS}]+|(?=[,′-]))|[${SUPERSCRIPT_DIGITS}]+)?`;
// The primes of a stereodescriptor's locant say which unit of a multiplicative name it is on, or
// which component of a spiro system; they follow the number (6′aR, P-14.3.5) or the locant (6a′R).
const STEREODESCRIPTOR_PART = new RegExp(
  `^(?:(\\d+)([′']*)((?:[a-i][${SUPERSCRIPT_DIGITS}]*|[${SUPERSCRIPT_DIGITS}]+)?))?([′']*)([RSEZrsez])$`
);
const PREFIX_LOCANTS = new RegExp(`^${PREFIX_LOCANT}(?:,${PREFIX_LOCANT})*`),
  // Primed locants: the primes after the number (4′a, 1′′) or after a letter (4a′), up to MAX_PRIMES.
  PRIMED_PREFIX_LOCANT = `\\d+(?:′{1,${MAX_PRIMES}}[a-i](?:[${SUPERSCRIPT_DIGITS}]+|(?=[,′-]))|[${SUPERSCRIPT_DIGITS}]+|(?:[a-i](?:[${SUPERSCRIPT_DIGITS}]+|(?=[,′-])))?′{0,${MAX_PRIMES}})`,
  PRIMED_PREFIX_LOCANTS = new RegExp(`^${PRIMED_PREFIX_LOCANT}(?:,${PRIMED_PREFIX_LOCANT})*`);
export function parsePrefixNames(raw, allowUnlocated = false, allowPrimed = false) {
  let source = normalizeEnclosingMarks(raw);
  const complexNames = new Map();
  // Each enclosed prefix is replaced by a token so that the rest is read as a flat sequence.
  for (let start = 0; start < source.length; start++)
    if (source[start] === '(') {
      let depth = 0,
        end = start;
      for (; end < source.length; end++) {
        if (source[end] === '(') depth++;
        else if (source[end] === ')' && !--depth) break;
      }
      if (end >= source.length) return null;
      const name = recognizedPrefixName(source.slice(start + 1, end));
      if (!name) continue;
      const token = ENCLOSED_TOKEN + String.fromCharCode(ENCLOSED_TOKEN_INDEX + complexNames.size);
      complexNames.set(token, name);
      source = source.slice(0, start) + token + source.slice(end + 1);
      start += token.length - 1;
    }
  const s = source.trim();
  if (!s) return [];
  let depth = 0;
  for (const ch of s) {
    if (ch === '(') {
      if (depth) return null;
      depth++;
    } else if (ch === ')') {
      if (!depth) return null;
      depth--;
    }
  }
  if (depth) return null;
  const counts = Object.fromEntries(
    [...Object.entries(IUPAC_MULTIPLIERS), ...Object.entries(IUPAC_COMPLEX_MULTIPLIERS)].map(
      ([count, prefix]) => [prefix, +count]
    )
  );
  const multipliers = Object.keys(counts).sort((a, b) => b.length - a.length);
  // The prefix spelled at `at`: the longest enclosed token, known spelling (kept without hyphens)
  // or word the prefix grammar reads. A prefix ends in a letter; it contains locants only when it
  // is enclosed (P-16.5.1.2), but unenclosed forms such as propan-2-il are still read.
  const prefixAt = at => {
    const run = /^[a-z′\uE000-\uF8FF\d,-]+/.exec(s.slice(at))?.[0] || '';
    for (let end = run.length; end > 0; end--) {
      if (!/[a-z′\uE000-\uF8FF]/.test(run[end - 1])) continue;
      const word = run.slice(0, end),
        name =
          complexNames.get(word) || IUPAC_PREFIXES[word.replace(/-/g, '')] || (readPrefixWord(word) && word);
      if (name) return { word, name };
    }
    return null;
  };
  const out = [];
  let at = 0,
    unlocated = 0;
  while (at < s.length) {
    if (s[at] === '-') {
      at++;
      continue;
    }
    const locantText = (allowPrimed ? PRIMED_PREFIX_LOCANTS : PREFIX_LOCANTS).exec(s.slice(at))?.[0] || '';
    if (!locantText && !allowUnlocated) return null;
    at += locantText.length;
    if (locantText && s[at] === '-') at++;
    // A multiplier is read when a prefix follows it and the locants agree; otherwise the letters
    // belong to the prefix ("tridecil" is tri + decil or one prefix, by its number of locants).
    let reading = null;
    for (const multiplier of [...multipliers.filter(m => s.startsWith(m, at)), '']) {
      let cursor = at + multiplier.length;
      const opened = s[cursor] === '(';
      if (opened) cursor++;
      const prefix = prefixAt(cursor);
      if (!prefix) continue;
      const expected = multiplier ? counts[multiplier] : 1;
      if (locantText && locantText.split(',').length !== expected) continue;
      cursor += prefix.word.length;
      if (opened && s[cursor] === ')') cursor++;
      reading = { expected, name: prefix.name, end: cursor };
      break;
    }
    if (!reading) return null;
    const prefix = readPrefixTree(reading.name),
      locs = locantText ? locantText.split(',').map(readLocant) : Array(reading.expected).fill(1);
    if (!prefix || locs.some(x => !(x >= 1))) return null;
    if (!locantText) unlocated++;
    for (const loc of locs) out.push(locantText ? { loc, prefix } : { loc, prefix, unlocated: true });
    at = reading.end;
  }
  if (unlocated && !allowUnlocated) return null;
  Object.defineProperty(out, 'hasUnlocated', { value: unlocated > 0 });
  return out;
}
export function parseLocantList(raw, expected = null) {
  const locants = raw.split(',').map(Number);
  return locants.every(x => Number.isInteger(x) && x >= 1) && (!expected || locants.length === expected)
    ? locants
    : null;
}
const isNitrogenLocantText = text => readNitrogenLocant(text) !== null;
/* Takes the prefixes located at a suffix nitrogen (N, N′, N1…) out of a name, leaving the carbon-located ones in place.
   A compound prefix is read from its enclosing marks, a simple one by the longest known spelling
   (P-16.5.1); a multiplier must match the number of locants (P-16.3). */
function extractNitrogenLocatedPrefixes(name) {
  const multipliers = Object.fromEntries(
    [...Object.entries(IUPAC_MULTIPLIERS), ...Object.entries(IUPAC_COMPLEX_MULTIPLIERS)].map(
      ([count, prefix]) => [prefix, +count]
    )
  );
  const multiplierNames = Object.keys(multipliers).sort((a, b) => b.length - a.length);
  const simpleSpellings = Object.keys(IUPAC_PREFIXES).sort((a, b) => b.length - a.length);
  const locantSet = /(^|-)((?:n′*[0-9⁰¹²³⁴⁵⁶⁷⁸⁹]*|\d+)(?:,(?:n′*[0-9⁰¹²³⁴⁵⁶⁷⁸⁹]*|\d+))*)-/g,
    nitrogen = [];
  let rest = name,
    match;
  while ((match = locantSet.exec(rest))) {
    const locants = match[2].split(',');
    if (!locants.some(isNitrogenLocantText)) continue;
    // A locant inside an enclosed prefix belongs to that prefix ((2-cloro-N,N-dimetiletan-1-
    // aminiumil)acetato), not to the parent.
    const before = rest.slice(0, match.index);
    if ((before.match(/\(/g) ?? []).length !== (before.match(/\)/g) ?? []).length) continue;
    let at = match.index + match[0].length;
    const multiplier =
      multiplierNames.find(
        candidate =>
          rest.startsWith(candidate, at) &&
          (rest[at + candidate.length] === '(' ||
            simpleSpellings.some(spelling => rest.startsWith(spelling, at + candidate.length)))
      ) || '';
    const count = multiplier ? multipliers[multiplier] : 1;
    at += multiplier.length;
    let substituent, end;
    if (rest[at] === '(') {
      let depth = 0;
      for (end = at; end < rest.length; end++) {
        if (rest[end] === '(') depth++;
        else if (rest[end] === ')' && !--depth) break;
      }
      if (end >= rest.length) return null;
      substituent = recognizedPrefixName(rest.slice(at + 1, end));
      end++;
    } else {
      const spelling = simpleSpellings.find(candidate => rest.startsWith(candidate, at));
      substituent = spelling ? IUPAC_PREFIXES[spelling] : null;
      end = at + (spelling || '').length;
    }
    // Prefixes outside this grammar (N-acyl, for instance) are left for the rules that read them.
    if (!substituent) continue;
    if (locants.length !== count) return null;
    for (const locant of locants)
      if (isNitrogenLocantText(locant)) {
        const { at, primes } = readNitrogenLocant(locant);
        nitrogen.push({ loc: nitrogenLocant(at, primes), name: substituent });
      }
    const carbonLocants = locants.filter(locant => !isNitrogenLocantText(locant));
    const kept = carbonLocants.length
      ? match[1] +
        carbonLocants.join(',') +
        '-' +
        (carbonLocants.length > 1
          ? (IUPAC_COMPLEX_MULTIPLIERS[count] === multiplier ? IUPAC_COMPLEX_MULTIPLIERS : IUPAC_MULTIPLIERS)[
              carbonLocants.length
            ]
          : '') +
        rest.slice(at, end)
      : match[1];
    rest = rest.slice(0, match.index) + kept + rest.slice(end);
    locantSet.lastIndex = match.index + kept.length;
  }
  return { rest: rest.replace(/^-+/, '').replace(/--+/g, '-'), nitrogen };
}
const REPLACEMENT_MULTIPLIERS = Object.fromEntries(
  Object.entries(IUPAC_MULTIPLIERS).map(([count, prefix]) => [prefix, +count])
);
const REPLACEMENT_MULTIPLIER_NAMES = Object.keys(REPLACEMENT_MULTIPLIERS)
  .sort((a, b) => b.length - a.length)
  .join('|');
const REPLACEMENT_ELEMENTS = Object.freeze({ oxa: 'O', tia: 'S', thia: 'S', aza: 'N' });
/* Replacement ("a") prefixes with locants (P-15.4, P-31.1.4.2.3): Map locant → element, or null. */
function parseReplacementDescriptors(raw, n, cyclic) {
  const parts = raw.split('-');
  if (!raw || parts.length % 2 || parts.some(part => !part)) return null;
  const replacements = new Map();
  for (let part = 0; part < parts.length; part += 2) {
    if (!/^\d+(?:,\d+)*$/.test(parts[part])) return null;
    const match = new RegExp('^(' + REPLACEMENT_MULTIPLIER_NAMES + ')?(oxa|tia|thia|aza)$').exec(
      parts[part + 1]
    );
    if (!match) return null;
    const locants = parseLocantList(parts[part], REPLACEMENT_MULTIPLIERS[match[1]] || 1),
      element = REPLACEMENT_ELEMENTS[match[2]];
    if (
      !locants ||
      locants.some(loc => loc > n || (!cyclic && (loc <= 1 || loc >= n)) || replacements.has(loc))
    )
      return null;
    for (const loc of locants) replacements.set(loc, element);
  }
  return replacements.size ? replacements : null;
}

/* Skeletal replacement ("a") names of chains and monocycles (P-15.4, P-31.1.4.2.3), accepted
   only when they are the name the generator gives (a heteroatom chain is otherwise named
   substitutively). */
function readReplacementName(name) {
  const { s, finish } = name;
  for (const [root, n] of IUPAC_ROOTS) {
    const cyclicMarker = 'ciclo' + root,
      cyclicAt = s.lastIndexOf(cyclicMarker);
    if (cyclicAt >= 0) {
      const replacementText = s.slice(0, cyclicAt),
        singleUnlocated = /^(oxa|tia|thia|aza)$/.exec(replacementText),
        replacements =
          parseReplacementDescriptors(replacementText, n, true) ||
          (singleUnlocated ? new Map([[1, REPLACEMENT_ELEMENTS[singleUnlocated[1]]]]) : null),
        parent = readHydrideEnding(s.slice(cyclicAt + cyclicMarker.length), {
          length: n,
          cyclic: true,
          aromatic: false
        });
      if (replacements && parent && !parent.kind) {
        const graph = { atoms: [], bonds: [] };
        for (let loc = 1; loc <= n; loc++) addNameAtom(graph, replacements.get(loc) || 'C');
        for (let loc = 1; loc <= n; loc++) addNameBond(graph, loc - 1, loc % n, 1);
        for (const loc of parent.doubles || []) setNamedBondOrder(graph, loc - 1, loc % n, 2);
        for (const loc of parent.triples || []) setNamedBondOrder(graph, loc - 1, loc % n, 3);
        try {
          const named = finish(graph, n, true, parent),
            adjacency = graph.atoms.map(() => []);
          for (const bond of graph.bonds) {
            adjacency[bond.a].push({ i: bond.b, o: bond.o });
            adjacency[bond.b].push({ i: bond.a, o: bond.o });
          }
          const legacySingleLocant =
            replacements.size === 1 &&
            replacements.has(1) &&
            /^1-(?:oxa|tia|thia|aza)$/.test(replacementText);
          if (
            named &&
            (nameSimpleCyclicReplacement(
              graph,
              graph.atoms,
              adjacency,
              graph.atoms.map((_, i) => i)
            ) === s ||
              legacySingleLocant)
          )
            return named;
        } catch (error) {
          rethrowUnlessRefusal(error);
          continue;
        }
      }
    }
    const chainAt = s.lastIndexOf(root);
    if (chainAt < 0) continue;
    const chainPrefixParts = s.slice(0, chainAt).split('-'),
      chainReplacementParts = [],
      isReplacementToken = token =>
        new RegExp('^(?:' + REPLACEMENT_MULTIPLIER_NAMES + ')?(?:oxa|tia|thia|aza)$').test(token);
    while (chainPrefixParts.length >= 2 && isReplacementToken(chainPrefixParts.at(-1))) {
      const token = chainPrefixParts.pop(),
        locants = chainPrefixParts.pop();
      chainReplacementParts.unshift(locants, token);
    }
    const chainReplacements = parseReplacementDescriptors(chainReplacementParts.join('-'), n, false),
      chainPrefixes = parsePrefixNames(chainPrefixParts.join('-'), true),
      chainParent = readHydrideEnding(s.slice(chainAt + root.length), {
        length: n,
        cyclic: false,
        aromatic: false
      });
    if (!chainReplacements || !chainPrefixes || !chainParent || chainParent.kind) continue;
    const graph = { atoms: [], bonds: [] };
    for (let loc = 1; loc <= n; loc++) addNameAtom(graph, chainReplacements.get(loc) || 'C');
    for (let loc = 1; loc < n; loc++) addNameBond(graph, loc - 1, loc, 1);
    for (const loc of chainParent.doubles || []) setNamedBondOrder(graph, loc - 1, loc, 2);
    for (const loc of chainParent.triples || []) setNamedBondOrder(graph, loc - 1, loc, 3);
    for (const { loc, prefix } of chainPrefixes) addPrefix(graph, loc - 1, prefix);
    try {
      const named = finish(graph, n, false, chainParent),
        adjacency = graph.atoms.map(() => []);
      for (const bond of graph.bonds) {
        adjacency[bond.a].push({ i: bond.b, o: bond.o });
        adjacency[bond.b].push({ i: bond.a, o: bond.o });
      }
      if (
        named &&
        nameSimpleAcyclicReplacement(
          graph,
          graph.atoms,
          adjacency,
          graph.atoms.map((_, i) => i)
        ) === s
      )
        return named;
    } catch (error) {
      rethrowUnlessRefusal(error);
      continue;
    }
  }
  return undefined;
}
/* N-acyl amides read as an amide whose nitrogen carries an acyl group (P-66.1.2). */
function readAcylAmideName(name) {
  const { s, stereo } = name;
  /* P-66.1.2: rebuild an N-acyl primary amide by joining its acid-derived acyl fragment to the amide nitrogen. */
  if (s.startsWith('n-') && !stereo.length) {
    const body = s.slice(2),
      imideGraphs = [];
    for (let cut = 1; cut < body.length; cut++) {
      const acylName = body.slice(0, cut),
        amideName = body.slice(cut);
      if (!acylName.endsWith('oil') || !amideName.endsWith('amida')) continue;
      const acidGraph = parseIUPACName('ácido ' + acylName.slice(0, -3) + 'oico'),
        amideGraph = parseIUPACName(amideName);
      if (!acidGraph || !amideGraph) continue;
      const graphAdj = graph => {
        const result = graph.atoms.map(() => []);
        for (const bond of graph.bonds) {
          result[bond.a].push({ i: bond.b, o: bond.o });
          result[bond.b].push({ i: bond.a, o: bond.o });
        }
        return result;
      };
      const acidAdj = graphAdj(acidGraph),
        amideAdj = graphAdj(amideGraph),
        acidEnds = [];
      for (let atom = 0; atom < acidGraph.atoms.length; atom++)
        if (acidGraph.atoms[atom].el === 'C') {
          const oxo = acidAdj[atom].filter(edge => acidGraph.atoms[edge.i].el === 'O' && edge.o >= 1.75),
            hydroxy = acidAdj[atom].filter(
              edge => acidGraph.atoms[edge.i].el === 'O' && edge.o === 1 && acidAdj[edge.i].length === 1
            );
          if (oxo.length === 1 && hydroxy.length === 1)
            acidEnds.push({ carbonyl: atom, hydroxy: hydroxy[0].i });
        }
      const amideNitrogens = [];
      for (let atom = 0; atom < amideGraph.atoms.length; atom++)
        if (amideGraph.atoms[atom].el === 'N' && (amideGraph.atoms[atom].q || 0) === 0) {
          const neighbors = amideAdj[atom].filter(edge => amideGraph.atoms[edge.i].el !== 'H');
          if (
            neighbors.length === 1 &&
            neighbors[0].o === 1 &&
            amideGraph.atoms[neighbors[0].i].el === 'C' &&
            amideAdj[neighbors[0].i].some(edge => amideGraph.atoms[edge.i].el === 'O' && edge.o >= 1.75)
          )
            amideNitrogens.push(atom);
        }
      if (acidEnds.length !== 1 || amideNitrogens.length !== 1) continue;
      const { carbonyl, hydroxy } = acidEnds[0],
        nitrogen = amideNitrogens[0],
        joined = {
          atoms: amideGraph.atoms.map((atom, id) => ({ ...atom, id })),
          bonds: amideGraph.bonds.map(bond => ({ ...bond }))
        },
        acidMap = new Map();
      for (let atom = 0; atom < acidGraph.atoms.length; atom++)
        if (atom !== hydroxy) {
          acidMap.set(atom, joined.atoms.length);
          joined.atoms.push({ ...acidGraph.atoms[atom], id: joined.atoms.length });
        }
      for (const bond of acidGraph.bonds)
        if (bond.a !== hydroxy && bond.b !== hydroxy)
          joined.bonds.push({
            a: acidMap.get(bond.a),
            b: acidMap.get(bond.b),
            o: bond.o,
            dir: bond.dir,
            dirFrom: bond.dirFrom === undefined ? undefined : acidMap.get(bond.dirFrom)
          });
      joined.bonds.push({ a: nitrogen, b: acidMap.get(carbonyl), o: 1 });
      try {
        imideGraphs.push(validateNamedGraph(joined));
      } catch (error) {
        rethrowUnlessRefusal(error);
        /* invalid valence or unsupported parent combination */
      }
    }
    if (imideGraphs.length) {
      const unique = imideGraphs.filter((graph, index) =>
        imideGraphs.slice(0, index).every(previous => !namedGraphsEquivalent(previous, graph))
      );
      return unique.length === 1 ? unique[0] : null;
    }
  }
  return undefined;
}
/* Acid anhydrides, functional class names "anidrido …" (P-65.7.1). */
function readAnhydrideName(name) {
  const { s } = name;
  if (s.startsWith('anidrido')) {
    const parts = s.slice('anidrido'.length),
      acidPairs = [];
    const single = parseIUPACName('ácido ' + parts);
    if (single) acidPairs.push([single, single]);
    for (let cut = 1; cut < parts.length; cut++) {
      const left = parts.slice(0, cut),
        right = parts.slice(cut);
      // Each part is an acid name (-oico, -carboxilico, or a retained name such as acetico).
      if (!left.endsWith('ico') || !right.endsWith('ico')) continue;
      const a = parseIUPACName('ácido ' + left),
        b = parseIUPACName('ácido ' + right);
      if (a && b) acidPairs.push([a, b]);
    }
    const acidEnds = graph => {
      const adj = graph.atoms.map(() => []);
      for (const bond of graph.bonds) {
        adj[bond.a].push({ i: bond.b, o: bond.o });
        adj[bond.b].push({ i: bond.a, o: bond.o });
      }
      for (let i = 0; i < graph.atoms.length; i++)
        if (graph.atoms[i].el === 'C') {
          const oxo = adj[i].find(edge => graph.atoms[edge.i].el === 'O' && edge.o >= 1.75),
            hydroxy = adj[i].find(
              edge => graph.atoms[edge.i].el === 'O' && edge.o === 1 && adj[edge.i].length === 1
            );
          if (oxo && hydroxy) return { carbonyl: i, hydroxy: hydroxy.i };
        }
      return null;
    };
    const combineAcids = (a, b) => {
      const endsA = acidEnds(a),
        endsB = acidEnds(b);
      if (!endsA || !endsB) return null;
      const graph = {
          atoms: a.atoms.map((atom, i) => ({ ...atom, id: i })),
          bonds: a.bonds.map(bond => ({ ...bond }))
        },
        bridge = endsA.hydroxy,
        mapB = new Map();
      for (let i = 0; i < b.atoms.length; i++)
        if (i !== endsB.hydroxy) {
          mapB.set(i, graph.atoms.length);
          graph.atoms.push({ ...b.atoms[i], id: graph.atoms.length });
        }
      // The OH of the second acid becomes the bridging oxygen of the first; the stereo references
      // of its atoms follow the renumbering.
      mapB.set(endsB.hydroxy, bridge);
      for (const [from, to] of mapB) {
        const { stereo } = b.atoms[from];
        if (from !== endsB.hydroxy && stereo?.refs)
          graph.atoms[to].stereo = {
            ...stereo,
            refs: stereo.refs.map(ref => (ref === null || ref === undefined ? ref : mapB.get(ref)))
          };
      }
      for (const bond of b.bonds)
        if (bond.a !== endsB.hydroxy && bond.b !== endsB.hydroxy)
          graph.bonds.push({
            a: mapB.get(bond.a),
            b: mapB.get(bond.b),
            o: bond.o,
            dir: bond.dir,
            dirFrom: bond.dirFrom === undefined ? undefined : mapB.get(bond.dirFrom)
          });
      graph.bonds.push({ a: bridge, b: mapB.get(endsB.carbonyl), o: 1 });
      try {
        return validateNamedGraph(graph);
      } catch (error) {
        rethrowUnlessRefusal(error);
        return null;
      }
    };
    const graphs = acidPairs.map(([a, b]) => combineAcids(a, b)).filter(Boolean);
    return graphs.length === 1 ? graphs[0] : null;
  }
  return undefined;
}
/* Acyl halides, functional class names "<haleto> de <acila>" (P-65.5.1). */
function readAcylHalideName(name) {
  const { s, stereo } = name;
  // "<halide> de <acyl group>": cloreto de acetila, cloreto de 3-cloropropanoíla, dicloreto de
  // butanodioíla; the acyl group gives the acid, whose OH groups become the halide (P-65.5.1).
  const acylHalide = new RegExp(
    '^(' + Object.values(IUPAC_MULTIPLIERS).join('|') + ')?(fluoreto|cloreto|brometo|iodeto)de(.+)a$'
  ).exec(s);
  if (!acylHalide) return undefined;
  if (stereo.length) return null;
  const count = acylHalide[1]
      ? Number(Object.keys(IUPAC_MULTIPLIERS).find(n => IUPAC_MULTIPLIERS[n] === acylHalide[1]))
      : 1,
    halide = { fluoreto: 'F', cloreto: 'Cl', brometo: 'Br', iodeto: 'I' }[acylHalide[2]],
    acidName = acidNameFromAcylPrefix(acylHalide[3]),
    graph = acidName && parseIUPACName(acidName);
  if (!graph) return null;
  const hydroxyls = carboxylicHydroxyls(graph);
  if (hydroxyls.length !== count) return null;
  for (const hydroxyl of hydroxyls) graph.atoms[hydroxyl].el = halide;
  return validateNamedGraph(graph);
}
/* The OH oxygens of the carboxy groups of a structure: the atoms a functional replacement of an
   acid (acyl halide, amide) puts its group in place of. */
export function carboxylicHydroxyls(graph) {
  const adj = graph.atoms.map(() => []);
  for (const bond of graph.bonds) {
    adj[bond.a].push({ i: bond.b, o: bond.o });
    adj[bond.b].push({ i: bond.a, o: bond.o });
  }
  const isCarbonyl = atom =>
    graph.atoms[atom].el === 'C' && adj[atom].some(edge => graph.atoms[edge.i].el === 'O' && edge.o >= 1.75);
  return graph.atoms.flatMap((atom, i) =>
    atom.el === 'O' && !atom.q && adj[i].length === 1 && adj[i][0].o === 1 && isCarbonyl(adj[i][0].i)
      ? [i]
      : []
  );
}
/* von Baeyer polycycles with replacement and substituent prefixes (P-23.2, P-31.1.4.2.4). */
/* Saturated heteromonocycles: retained and Hantzsch–Widman names (P-22.2.1, P-22.2.2). */
/* Substitutive names: prefixes + parent hydride + unsaturation + suffix (substitutive-grammar.js,
   P-31.1.4). A name whose parent or numbering is not the preferred one is still read, with a
   warning, when no preferred reading exists. */
function readSubstitutiveName(name) {
  const { s, stereo, describe, nitrogenPrefixes } = name;
  // Substitutive names: prefixes + parent hydride + unsaturation + suffix (substitutive-grammar.js).
  let nonPreferredCandidate = null;
  for (const { prefixText, hydride, parent, retained } of readSubstitutiveParents(s)) {
    const { length: n, cyclic, aromatic } = hydride,
      assembly = hydride.assembly ?? null;
    let prefixes = parsePrefixNames(prefixText, true, Boolean(assembly || hydride.closing));
    if (!prefixes) continue;
    // P-28.3.1: the composite locants of an assembly of three or more components.
    if (assembly && assembly.count > 2) {
      prefixes = Object.defineProperty(
        prefixes.map(entry =>
          entry.unlocated ? entry : { ...entry, loc: assemblyReadLocant(assembly.count, entry.loc) }
        ),
        'hasUnlocated',
        { value: prefixes.hasUnlocated }
      );
      if (prefixes.some(entry => Number.isNaN(entry.loc))) continue;
    }
    // A retained chain parent admits the substitution its entry allows (suffixes.js); on acetic
    // acid and the like, a prefix without locant is on the one free carbon (chloroacetic acid).
    if (retained) {
      if (prefixes.length && retained.substitution !== 'all') continue;
      if (retained.substitution === 'none' && nitrogenPrefixes.length) continue;
      // A retained entry may tell where an unlocated prefix goes (unlocatedAt), or that none is
      // read (null).
      const unlocatedAt = 'unlocatedAt' in retained ? retained.unlocatedAt : n;
      if (unlocatedAt === null && prefixes.some(entry => entry.unlocated)) continue;
      const located = prefixes.map(entry => (entry.unlocated ? { ...entry, loc: unlocatedAt } : entry));
      prefixes = Object.defineProperty(located, 'hasUnlocated', { value: false });
    }
    // P-14.3.4: prefix locants are omitted only on a mononuclear parent, for a lone prefix on a
    // parent whose positions are all equivalent, or where the substitution of the parent implies
    // them (P-14.3.4.5, P-14.3.4.6: hexacloroetano, clorotrioxetano; locant-omission.js); on a
    // ring assembly they are always cited.
    if (prefixes.hasUnlocated && prefixes.length && assembly) continue;
    // P-14.3.4.4: on hydrazine and diazene the prefixes without locants are those that make one
    // isomer only (fenilhidrazina, di(propan-2-ilideno)hidrazina).
    if (prefixes.hasUnlocated && prefixes.length && hydride.heteroChain) {
      const room = HETERO_CHAIN_PARENTS[hydride.heteroChain].room,
        trees = prefixes.map(entry => entry.prefix),
        placements = twoAtomPlacements(room, trees);
      if (!prefixes.every(entry => entry.unlocated) || !placements.length) continue;
      if (!twoAtomLocantsImplied(room, trees, true)) continue;
      prefixes = Object.defineProperty(
        prefixes.map((entry, k) => ({ ...entry, loc: placements[0][k] })),
        'hasUnlocated',
        { value: false }
      );
    }
    if (
      prefixes.hasUnlocated &&
      prefixes.length &&
      !(
        n === 1 ||
        (prefixes.length === 1 &&
          hydride.positionsEquivalent !== false &&
          parentIsVertexTransitive(n, cyclic, parent.doubles, parent.triples, parent.locants))
      )
    ) {
      const implied =
        prefixes.every(entry => entry.unlocated) &&
        impliedPrefixLocants(describe(hydride, parent, prefixes), samePrefix);
      if (!implied) continue;
      prefixes = Object.defineProperty(
        prefixes.map((entry, k) => ({ ...entry, loc: implied[k] })),
        'hasUnlocated',
        { value: false }
      );
    }
    // The locants of a fused parent are those of its template (P-25.3.3); those of a ring
    // assembly, the positions of its components (P-28).
    const fusedLocants = hydride.fused ? fusedTemplateNamed(hydride.fused.name).locants : null,
      locantsRead = [...parent.locants, ...prefixes.map(p => p.loc)];
    if (
      assembly
        ? !assemblyHasLocants(assembly, [
            ...locantsRead,
            ...assembly.junctions.flat(),
            ...assembly.indicated,
            ...(assembly.hydro ?? []),
            ...(assembly.added ?? [])
          ])
        : fusedLocants
          ? locantsRead.some(loc => !fusedLocants.includes(loc))
          : !validNamedParent(parent, n, cyclic, hydride.system?.bonds) ||
            prefixes.some(p => Math.floor(p.loc) > n || !Number.isInteger(p.loc))
    )
      continue;
    if (!ketoneLocantsBondedToSkeleton(parent, prefixes, n, cyclic)) continue;
    // The numbering of a heteromonocycle is fixed by its heteroatoms first (P-14.4), that of a fused
    // or von Baeyer system by its rules; the check of the other criteria on them is not provided,
    // so their names are read as given.
    const longestParent =
        Boolean(hydride.mononuclear || hydride.heteroChain) ||
        hasLongestNamedParent(parent, prefixes, n, cyclic),
      preferredNumbering =
        Boolean(
          hydride.hetero ||
          hydride.fused ||
          hydride.system ||
          hydride.mononuclear ||
          hydride.heteroChain ||
          assembly
        ) || hasPreferredNumbering(parent, prefixes, n, cyclic, aromatic, stereo);
    const graph = buildSubstitutiveStructure(describe(hydride, parent, prefixes));
    if (!longestParent || !preferredNumbering) {
      if (!nonPreferredCandidate) {
        const reasons = [];
        if (!longestParent) reasons.push('a cadeia principal indicada não é a mais longa');
        if (!preferredNumbering) reasons.push('a numeração não usa os menores locantes');
        graph.parseWarning =
          'Aviso de nomenclatura: ' + reasons.join(' e ') + '. A estrutura foi interpretada e desenhada.';
        nonPreferredCandidate = graph;
      }
      continue;
    }
    return graph;
  }
  return nonPreferredCandidate;
}
/* The nomenclature operations a name may use, tried in order. A reader returns undefined when the
   name does not have its form, null when it has the form but describes no valid structure (the
   reading ends there), or the structure. */
// The organyl groups of an ester name (esterOrganyls) are attached only by the readers that build
// through `finish` or `describe`; the others refuse such a name (a multiplicative ester,
// 3,3′-oxidibenzoato de dimetila, is not provided yet).
const withoutEsterOrganyls = read => reading =>
  reading.esterOrganyls.length || reading.oxide ? undefined : read(reading);
const readMultiplicativeReading = withoutEsterOrganyls(reading =>
  readMultiplicativeName(reading, parseIUPACName)
);
const NAME_READERS = Object.freeze([
  readMononuclearHydrideName,
  readMultiplicativeReading,
  readReplacementName,
  withoutEsterOrganyls(readAcylAmideName),
  withoutEsterOrganyls(readAnhydrideName),
  withoutEsterOrganyls(readAcylHalideName),
  withoutEsterOrganyls(reading => readAcyliumName(reading, parseIUPACName)),
  readSubstitutiveName
]);
/* P-65.6.3.2.1, P-65.6.3.3.2: "<anion> de <organyl groups>": {acid, organyls: [{loc, prefix}]},
   the acid name (-ato → -ico) and each organyl group with the locant of its acid group (null when
   not cited); undefined when the name is not an ester's, null when its organyl groups cannot be
   read. Organyl groups are joined by "e" and multiplied like prefixes: "1,1-dietila e 3-metila",
   "bis(2-cloroetila)". */
function readEsterWords(source) {
  const match = /^(\S+)ato\s+de\s+(\S.*)$/i.exec(source.trim());
  if (!match) return undefined;
  const organyls = [];
  for (const word of match[2].trim().split(/\s+e\s+/)) {
    const read = readOrganylWord(internalSpelling(norm(protectStereodescriptors(word))));
    if (!read) return null;
    organyls.push(...read);
  }
  return { acid: match[1] + 'ico', organyls };
}
/* P-65.6.3.2.1: an English ester name, "<organyl groups> <anion>" (ethyl acetate, ethyl methyl
   propanedioate), in the Portuguese form readEsterWords reads ("acetato de etila"); undefined for
   other names. Without it the words would be read run together, as a substituted anion
   (ethylacetate). */
function englishEsterWords(source) {
  const words = source.trim().split(/\s+/);
  if (words.length < 2 || !/ate$/i.test(words.at(-1))) return undefined;
  const organyls = words.slice(0, -1);
  if (!organyls.every(word => /yl[)\]}]*$/i.test(word))) return undefined;
  const anion = normalizeEnglishIUPACName(words.at(-1));
  if (!anion?.endsWith('ato')) return undefined;
  return anion + ' de ' + organyls.map(word => organylWord(normalizeEnglishIUPACName(word))).join(' e ');
}
/* An organyl word: its own name first (2-cloroetila), then the locants of the acid groups before
   it (3-metila, 1,1-dietila). */
/* P-65.6.3.3.3.1: "<multiplied anion> de <polyvalent organyl group>" (diacetato de
   etano-1,2-di-ila): the polyvalent group with one acid on each free valence, through the oxygen
   of its acid group. Undefined when the name does not have this form. */
function readPolyolEster(source) {
  const match = /^(\S+)\s+de\s+(\S+)$/i.exec(source.trim());
  if (!match) return undefined;
  const organyl = normalizeEnclosingMarks(internalSpelling(norm(match[2]))),
    central = buildCentralGroup(organylGroupName(organyl), parseIUPACName);
  if (!central) return undefined;
  const count = central.valences.length,
    anions = normalizeEnclosingMarks(internalSpelling(norm(match[1])));
  let acid = null;
  for (const multiplier of [IUPAC_COMPLEX_MULTIPLIERS[count], IUPAC_MULTIPLIERS[count]]) {
    if (!multiplier || !anions.startsWith(multiplier)) continue;
    const rest = anions.slice(multiplier.length),
      anion = /^\((.*)\)$/.exec(rest)?.[1] ?? rest;
    if (anion.endsWith('ato')) {
      acid = anion.slice(0, -'ato'.length);
      break;
    }
  }
  if (!acid) return null;
  const graph = { atoms: [...central.graph.atoms], bonds: [...central.graph.bonds] };
  for (const valence of central.valences) {
    const unit = parseIUPACName('ácido ' + acid + 'ico'),
      hydroxyls = unit ? carboxylicHydroxylAtoms(unit) : [];
    if (hydroxyls.length !== 1) return null;
    const offset = graph.atoms.length;
    graph.atoms.push(...unit.atoms);
    graph.bonds.push(...unit.bonds.map(bond => ({ ...bond, a: bond.a + offset, b: bond.b + offset })));
    graph.bonds.push({ a: valence, b: offset + hydroxyls[0], o: 1 });
  }
  return validateNamedGraph({
    atoms: graph.atoms.map((atom, id) => ({ ...atom, id })),
    bonds: graph.bonds
  });
}
/* The OH oxygen atoms of the carboxylic acid groups of a graph. */
function carboxylicHydroxylAtoms(graph) {
  const bondsOf = atom => graph.bonds.filter(bond => bond.a === atom || bond.b === atom),
    other = (bond, atom) => (bond.a === atom ? bond.b : bond.a);
  return graph.atoms.flatMap((atom, i) => {
    if (atom.el !== 'O' || bondsOf(i).length !== 1 || bondsOf(i)[0].o !== 1) return [];
    const carbon = other(bondsOf(i)[0], i);
    return graph.atoms[carbon].el === 'C' &&
      bondsOf(carbon).some(bond => bond.o === 2 && graph.atoms[other(bond, carbon)].el === 'O')
      ? [i]
      : [];
  });
}
function readOrganylWord(word) {
  const located = /^((?:\d+′*)(?:,\d+′*)*)-(.+)$/.exec(word);
  return (
    readMultipliedOrganyl(word, null) ??
    (located && readMultipliedOrganyl(located[2], located[1].split(',').map(readLocant)))
  );
}
function readMultipliedOrganyl(body, locants) {
  const organyl = text => {
    const inner = normalizeEnclosingMarks(text).replace(/^\((.*)\)$/, '$1');
    if (!inner.endsWith('a')) return null;
    const name = recognizedPrefixName(inner.slice(0, -1));
    return name && readPrefixTree(name);
  };
  const readings = [];
  for (const multipliers of [IUPAC_COMPLEX_MULTIPLIERS, IUPAC_MULTIPLIERS])
    for (const [count, multiplier] of Object.entries(multipliers))
      if (+count > 1 && body.startsWith(multiplier)) readings.push([+count, body.slice(multiplier.length)]);
  readings.push([1, body]);
  for (const [count, text] of readings) {
    if (locants && locants.length !== count) continue;
    const prefix = organyl(text);
    if (prefix)
      return Array.from({ length: count }, (_, k) => ({ loc: locants ? locants[k] : null, prefix }));
  }
  return null;
}
export function parseIUPACName(name) {
  if (typeof name !== 'string') throw new NomenclatureError('O nome IUPAC deve ser texto.');
  if (name.length > MAX_SEARCH_CHARS)
    throw new NomenclatureError('A entrada excede o limite de ' + MAX_SEARCH_CHARS + ' caracteres.');
  // P-91/P-93: CIP descriptors are case-sensitive (R/S differ from pseudoasymmetric r/s),
  // so they are read from the original text before the name body is case-folded.
  // A name rebuilt from parts of another (an acyl group's acid) may carry protected descriptors.
  // P-72.2.2.3, P-77.1: a salt, "<ânion> de <cátion>" or "<cation> <anion>", each ion read as a
  // name of its own.
  const salt = readSaltName(name, parseIUPACName);
  if (salt !== undefined) return salt;
  let source = restoreStereodescriptors(name.trim()).replace(/^[áa]cido\s*/i, '');
  const stereo = [];
  const descriptor = source.match(
    new RegExp(
      `^\\(\\s*((?:${LOCANT_PATTERN}[′']*[RSEZrsez]|[RSEZrsez])(?:\\s*,\\s*(?:${LOCANT_PATTERN}[′']*[RSEZrsez]|[RSEZrsez]))*)\\s*\\)\\s*-`
    )
  );
  if (descriptor) {
    for (const part of descriptor[1].split(',')) {
      // A fusion atom has a letter locant (4aR, P-25.3.1.3), an interior one a superscript too.
      const m = STEREODESCRIPTOR_PART.exec(part.trim());
      if (!m) return null;
      // E/Z have no lowercase meaning, so their case is normalized; r/s keep theirs.
      const kind = m[5] === 'e' || m[5] === 'z' ? m[5].toUpperCase() : m[5],
        primes = (m[2] ?? '').length + m[4].length;
      // A prime between the number and a superscript is not a locant (8′¹).
      if (m[2] && m[3] && !/^[a-i]/.test(m[3])) return null;
      // Primed locants belong to the units of a multiplicative name (P-15.3).
      stereo.push({ loc: m[1] ? readLocant(m[1] + m[3]) : null, kind, ...(primes ? { primes } : {}) });
    }
    source = source.slice(descriptor[0].length);
  }
  // P-62.5: an amine oxide, "<amine> N-óxido" ("<amine> N-oxide"): the amine with an O⁻ on the
  // suffix nitrogen of the locant.
  const oxideWord = /\s+(n[′']*[0-9⁰¹²³⁴⁵⁶⁷⁸⁹]*)-[óo]xid[oe]$/i.exec(source);
  const oxide = oxideWord ? oxideWord[1].replace(/'/g, '′') : null;
  if (oxideWord) source = source.slice(0, oxideWord.index);
  const polyolEster = readPolyolEster(source);
  if (polyolEster !== undefined) return oxide ? null : polyolEster;
  // P-65.6.3.2.1: an ester, "<anion> de <organyl groups>", is read as its acid with the organyl
  // groups on the oxygen atoms of the acid groups.
  const ester = readEsterWords(englishEsterWords(source) ?? source);
  if (ester === null) return null;
  if (ester) source = ester.acid;
  const esterOrganyls = ester?.organyls ?? [];
  let raw = normalizeEnglishIUPACName(protectStereodescriptors(source));
  if (!raw) return null;
  raw = raw.replace(/^acido/i, '');
  let s = norm(raw);
  if (!s) return null;
  const extracted = extractNitrogenLocatedPrefixes(s);
  if (!extracted) return null;
  s = extracted.rest;
  const nitrogenPrefixes = extracted.nitrogen.map(({ loc, name }) => ({
    loc,
    prefix: requirePrefixTree(name)
  }));
  const finish = (g, n, cyclic, parent) =>
    completeNamedStructure(
      g,
      { kind: parent?.kind ?? null, locants: parent?.locants || [], nitrogenPrefixes, esterOrganyls, oxide },
      stereo,
      n,
      cyclic
    );
  // The structure a substitutive name describes, as renderSubstitutiveName writes it: the parent
  // hydride read (substitutive-grammar.js) with its ending, and the prefixes.
  const describe = (hydride, parent, prefixes) => ({
    parent: {
      hetero: hydride.hetero ?? null,
      fused: hydride.fused ?? null,
      system: hydride.system ?? null,
      mononuclear: hydride.mononuclear ?? null,
      heteroChain: hydride.heteroChain ?? null,
      length: hydride.length,
      cyclic: hydride.cyclic,
      aromatic: hydride.aromatic,
      doubles: hydride.aromatic ? [] : parent.doubles || [],
      triples: hydride.aromatic ? [] : parent.triples || [],
      assembly: hydride.assembly ?? null
    },
    suffix: {
      kind: parent.kind ?? null,
      locants: parent.locants || [],
      cations: parent.cations ?? [],
      nitrogenPrefixes,
      esterOrganyls,
      oxide
    },
    prefixes,
    stereo
  });
  const reading = { s, stereo, finish, describe, nitrogenPrefixes, esterOrganyls, oxide };
  // Primed descriptor locants are those of a multiplicative name's units, or primed locants of a
  // parent with two components (espiro[…], P-24.5.1).
  if (stereo.some(item => item.primes)) {
    const graph = readMultiplicativeReading(reading);
    if (graph) return completePrefixStereodescriptors(graph);
    if (stereo.some(item => item.loc === null)) return null;
    stereo.splice(
      0,
      stereo.length,
      ...stereo.map(({ primes, ...item }) =>
        primes ? { ...item, loc: readLocant(citeLocant(item.loc) + '′'.repeat(primes)) } : item
      )
    );
  }
  return readWithReaders(reading);
}
function readWithReaders(reading) {
  for (const read of NAME_READERS) {
    const graph = read(reading);
    if (graph !== undefined) return graph && completePrefixStereodescriptors(graph);
  }
  return null;
}
