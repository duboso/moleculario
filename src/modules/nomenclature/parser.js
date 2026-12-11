import { MAX_SEARCH_CHARS, norm } from '../constants.js';
import { NomenclatureError, rethrowUnlessRefusal } from './errors.js';
import {
  addNameAtom,
  addNameBond,
  addPrefix,
  buildSubstitutiveStructure,
  completeNamedStructure,
  setNamedBondOrder,
  validateNamedGraph,
  completePrefixStereodescriptors
} from './graph-builder.js';
import {
  IUPAC_COMPLEX_MULTIPLIERS,
  IUPAC_MAX_STEM_LENGTH,
  IUPAC_MULTIPLIERS,
  IUPAC_ROOTS,
  IUPAC_STEMS,
  normalizeEnclosingMarks,
  nitrogenLocant,
  normalizeEnglishIUPACName,
  protectStereodescriptors,
  readLocant,
  readNitrogenLocant,
  restoreStereodescriptors
} from './lexicon.js';
import {
  hasLongestNamedParent,
  hasPreferredNumbering,
  ketoneLocantsBondedToCarbon,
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
import { allHeterocycleParents, readMancudeHeteromonocycleName } from './heteromonocycles.js';
import { buildCentralGroup, readMultiplicativeName } from './multiplicative.js';
import {
  buildNamedSaturatedHeterocycle,
  buildNamedVonBaeyer,
  parseSystematicHantzschName,
  parseVonBaeyerDescriptor,
  readHeterocycleSuffix
} from './ring-systems.js';
import { readMononuclearHydrideName } from './mononuclear.js';
import { readHydrideEnding, readSubstitutiveParents } from './substitutive-grammar.js';
import { namedGraphsEquivalent } from './verification.js';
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
    const locantText = (allowPrimed ? /^\d+′?(?:,\d+′?)*/ : /^\d+(?:,\d+)*/).exec(s.slice(at))?.[0] || '';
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

/* Retained names that are not parent hydrides with a suffix: formohydrazide (P-66.3.1.1). */
function readRetainedName(name) {
  const { s, finish } = name;
  if (s === 'formohidrazida') {
    const graph = { atoms: [], bonds: [] },
      carbonyl = addNameAtom(graph, 'C'),
      oxo = addNameAtom(graph, 'O'),
      nitrogen = addNameAtom(graph, 'N'),
      terminalNitrogen = addNameAtom(graph, 'N');
    addNameBond(graph, carbonyl, oxo, 2);
    addNameBond(graph, carbonyl, nitrogen);
    addNameBond(graph, nitrogen, terminalNitrogen);
    return finish(graph, 1, false, { kind: null, doubles: [], triples: [], locants: [] });
  }
  return undefined;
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
function readVonBaeyerName(name) {
  const { s, finish } = name;
  const vonBaeyer = s.match(
    /^(.*?)(biciclo|bicyclo|triciclo|tricyclo|tetraciclo|tetracyclo|pentaciclo|pentacyclo|hexaciclo|hexacyclo)\[([^\]]+)\]([a-z]+?)(?:ano|ane)$/
  );
  if (vonBaeyer) {
    const ranks = {
        biciclo: 2,
        bicyclo: 2,
        triciclo: 3,
        tricyclo: 3,
        tetraciclo: 4,
        tetracyclo: 4,
        pentaciclo: 5,
        pentacyclo: 5,
        hexaciclo: 6,
        hexacyclo: 6
      },
      parsed = parseVonBaeyerDescriptor(vonBaeyer[3]),
      stem = IUPAC_STEMS[parsed?.total];
    if (
      parsed &&
      parsed.cycleRank === ranks[vonBaeyer[2]] &&
      parsed.total <= IUPAC_MAX_STEM_LENGTH &&
      stem === vonBaeyer[4]
    ) {
      const prefixParts = vonBaeyer[1].split('-'),
        replacementParts = [],
        substituentParts = [];
      const replacementToken =
        /^(?:(?:di|tri|tetra|penta|hexa|hepta|octa|nona|deca|undeca|dodeca|trideca|tetradeca|pentadeca|hexadeca|heptadeca|octadeca))?(?:oxa|tia|thia|aza)$/;
      let prefixValid = prefixParts.length === 1 && prefixParts[0] === '';
      if (!prefixValid && prefixParts.length % 2 === 0) {
        prefixValid = true;
        for (let partIndex = 0; partIndex < prefixParts.length; partIndex += 2) {
          if (!/^\d+(?:,\d+)*$/.test(prefixParts[partIndex])) {
            prefixValid = false;
            break;
          }
          const pair = prefixParts.slice(partIndex, partIndex + 2);
          (replacementToken.test(pair[1]) ? replacementParts : substituentParts).push(...pair);
        }
      }
      const replacementRaw = replacementParts.join('-'),
        replacementDescriptors = replacementRaw
          ? parseReplacementDescriptors(replacementRaw, parsed.total, true)
          : null;
      const substituentText = substituentParts.join('-'),
        prefixes = parsePrefixNames(substituentText, true);
      if (
        prefixValid &&
        (!replacementRaw || replacementDescriptors) &&
        prefixes &&
        prefixes.every(
          prefix => Number.isInteger(prefix.loc) && prefix.loc >= 1 && prefix.loc <= parsed.total
        )
      ) {
        const graph = buildNamedVonBaeyer(parsed);
        if (graph) {
          for (const [loc, element] of replacementDescriptors || []) graph.atoms[loc - 1].el = element;
          for (const { loc, prefix } of prefixes) addPrefix(graph, loc - 1, prefix);
          try {
            return finish(graph, parsed.total, true, { doubles: [], triples: [], locants: [] });
          } catch (error) {
            rethrowUnlessRefusal(error);
            /* invalid valence or unsupported substituent */
          }
        }
      }
    }
  }
  return undefined;
}
/* Saturated heteromonocycles: retained and Hantzsch–Widman names (P-22.2.1, P-22.2.2). */
function readHeterocycleName(name) {
  const { s, finish } = name;
  for (const heterocycle of allHeterocycleParents()) {
    const read = readHeterocycleSuffix(
      s,
      heterocycle.name,
      heterocycle.hydride.slice(heterocycle.name.length),
      heterocycle.size
    );
    if (!read) continue;
    const heteroAt = new Map([[1, heterocycle.hetero]]),
      graph = buildNamedSaturatedHeterocycle(heterocycle.size, heteroAt, read.parent, read.prefixes);
    if (graph) return finish(graph, heterocycle.size, true, read.parent);
  }
  const systematicHantzsch = parseSystematicHantzschName(s);
  if (systematicHantzsch) {
    const { size, heteroAt, read } = systematicHantzsch,
      graph = buildNamedSaturatedHeterocycle(size, heteroAt, read.parent, read.prefixes);
    return graph ? finish(graph, size, true, read.parent) : null;
  }
  return undefined;
}
/* Substitutive names: prefixes + parent hydride + unsaturation + suffix (substitutive-grammar.js,
   P-31.1.4). A name whose parent or numbering is not the preferred one is still read, with a
   warning, when no preferred reading exists. */
function readSubstitutiveName(name) {
  const { s, stereo, describe, nitrogenPrefixes } = name;
  // Substitutive names: prefixes + parent hydride + unsaturation + suffix (substitutive-grammar.js).
  let nonPreferredCandidate = null;
  for (const { prefixText, hydride, parent, retained } of readSubstitutiveParents(s)) {
    const { length: n, cyclic, aromatic, assembly = 0 } = hydride;
    let prefixes = parsePrefixNames(prefixText, true, Boolean(assembly));
    if (!prefixes) continue;
    // A retained chain parent admits the substitution its entry allows (suffixes.js); on acetic
    // acid and the like, a prefix without locant is on the one free carbon (chloroacetic acid).
    if (retained) {
      if (prefixes.length && retained.substitution !== 'all') continue;
      if (retained.substitution === 'none' && nitrogenPrefixes.length) continue;
      const located = prefixes.map(entry => (entry.unlocated ? { ...entry, loc: n } : entry));
      prefixes = Object.defineProperty(located, 'hasUnlocated', { value: false });
    }
    // P-14.3.4: prefix locants are omitted only on a mononuclear parent or for a lone prefix on a
    // parent whose positions are all equivalent; on a ring assembly they are always cited.
    if (prefixes.hasUnlocated && prefixes.length && assembly) continue;
    if (
      prefixes.hasUnlocated &&
      prefixes.length &&
      !(
        n === 1 ||
        (prefixes.length === 1 &&
          parentIsVertexTransitive(n, cyclic, parent.doubles, parent.triples, parent.locants))
      )
    )
      continue;
    if (
      !validNamedParent(parent, n, cyclic, assembly) ||
      !ketoneLocantsBondedToCarbon(parent, prefixes, n, cyclic) ||
      prefixes.some(p => Math.floor(p.loc) > n || (!assembly && !Number.isInteger(p.loc)))
    )
      continue;
    // The numbering of a heteromonocycle is fixed by its heteroatoms first (P-14.4); the check of
    // the other criteria on it is not provided, so its names are read as given.
    const longestParent = hasLongestNamedParent(parent, prefixes, n, cyclic),
      preferredNumbering =
        Boolean(hydride.hetero) ||
        hasPreferredNumbering(parent, prefixes, n, cyclic, aromatic, stereo, assembly);
    const graph = buildSubstitutiveStructure(
      describe(n, cyclic, aromatic, parent, prefixes, assembly, hydride.hetero, hydride.junction)
    );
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
const NAME_READERS = Object.freeze([
  readRetainedName,
  readMononuclearHydrideName,
  reading => readMultiplicativeName(reading, parseIUPACName),
  readReplacementName,
  readAcylAmideName,
  readAnhydrideName,
  readAcylHalideName,
  readVonBaeyerName,
  readMancudeHeteromonocycleName,
  readHeterocycleName,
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
    const read = readOrganylWord(norm(protectStereodescriptors(word)));
    if (!read) return null;
    organyls.push(...read);
  }
  return { acid: match[1] + 'ico', organyls };
}
/* An organyl word: its own name first (2-cloroetila), then the locants of the acid groups before
   it (3-metila, 1,1-dietila). */
/* P-65.6.3.3.3.1: "<multiplied anion> de <polyvalent organyl group>" (diacetato de
   etano-1,2-di-ila): the polyvalent group with one acid on each free valence, through the oxygen
   of its acid group. Undefined when the name does not have this form. */
function readPolyolEster(source) {
  const match = /^(\S+)\s+de\s+(\S+)$/i.exec(source.trim());
  if (!match) return undefined;
  const organyl = normalizeEnclosingMarks(norm(match[2])),
    central = buildCentralGroup(organyl.endsWith('ila') ? organyl.slice(0, -1) : organyl, parseIUPACName);
  if (!central) return undefined;
  const count = central.valences.length,
    anions = normalizeEnclosingMarks(norm(match[1]));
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
  let source = restoreStereodescriptors(name.trim()).replace(/^[áa]cido\s*/i, '');
  const stereo = [];
  const descriptor = source.match(
    /^\(\s*((?:\d+[′']*[RSEZrsez]|[RSEZrsez])(?:\s*,\s*(?:\d+[′']*[RSEZrsez]|[RSEZrsez]))*)\s*\)\s*-/
  );
  if (descriptor) {
    for (const part of descriptor[1].split(',')) {
      const m = /^(\d+)?([′']*)([RSEZrsez])$/.exec(part.trim());
      if (!m) return null;
      // E/Z have no lowercase meaning, so their case is normalized; r/s keep theirs.
      const kind = m[3] === 'e' || m[3] === 'z' ? m[3].toUpperCase() : m[3];
      // Primed locants belong to the units of a multiplicative name (P-15.3).
      stereo.push({ loc: m[1] ? +m[1] : null, kind, ...(m[2] ? { primes: m[2].length } : {}) });
    }
    source = source.slice(descriptor[0].length);
  }
  const polyolEster = readPolyolEster(source);
  if (polyolEster !== undefined) return polyolEster;
  // P-65.6.3.2.1: an ester, "<anion> de <organyl groups>", is read as its acid with the organyl
  // groups on the oxygen atoms of the acid groups.
  const ester = readEsterWords(source);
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
      { kind: parent?.kind ?? null, locants: parent?.locants || [], nitrogenPrefixes, esterOrganyls },
      stereo,
      n,
      cyclic
    );
  // The structure a substitutive name describes, as renderSubstitutiveName writes it.
  const describe = (n, cyclic, aromatic, parent, prefixes, assembly = 0, hetero = null, junction = null) => ({
    parent: {
      hetero,
      junction,
      length: n,
      cyclic,
      aromatic,
      doubles: aromatic ? [] : parent.doubles || [],
      triples: aromatic ? [] : parent.triples || [],
      assembly: Boolean(assembly)
    },
    suffix: { kind: parent.kind ?? null, locants: parent.locants || [], nitrogenPrefixes, esterOrganyls },
    prefixes,
    stereo
  });
  const reading = { s, stereo, finish, describe, nitrogenPrefixes };
  // Primed descriptor locants are those of a multiplicative name's units.
  const readers = stereo.some(item => item.primes) ? [NAME_READERS[2]] : NAME_READERS;
  for (const read of readers) {
    const graph = read(reading);
    if (graph !== undefined) return graph && completePrefixStereodescriptors(graph);
  }
  return null;
}
