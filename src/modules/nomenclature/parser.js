import { MAX_SEARCH_CHARS, norm } from '../constants.js';
import {
  addNameAtom,
  addNameBond,
  addNamedPrefix,
  addPrefix,
  buildSubstitutiveStructure,
  completeNamedStructure,
  setNamedBondOrder,
  validateNamedGraph
} from './graph-builder.js';
import {
  IUPAC_COMPLEX_MULTIPLIERS,
  IUPAC_MAX_STEM_LENGTH,
  IUPAC_MULTIPLIERS,
  IUPAC_ROOTS,
  IUPAC_STEMS,
  normalizeEnglishIUPACName
} from './lexicon.js';
import {
  hasLongestNamedParent,
  hasPreferredNumbering,
  ketoneLocantsBondedToCarbon,
  parentIsVertexTransitive,
  validNamedParent
} from './numbering.js';
import {
  IUPAC_PREFIXES,
  normalizeEnclosingMarks,
  readPrefixTree,
  recognizedPrefixName,
  requirePrefixTree
} from './prefixes.js';
import { nameSimpleAcyclicReplacement, nameSimpleCyclicReplacement } from './replacement.js';
import {
  allHeterocycleParents,
  buildNamedSaturatedHeterocycle,
  buildNamedVonBaeyer,
  parseSystematicHantzschName,
  parseVonBaeyerDescriptor,
  readHeterocycleSuffix
} from './ring-systems.js';
import { readHydrideEnding, readSubstitutiveParents } from './substitutive-grammar.js';
import { namedGraphsEquivalent } from './verification.js';
/* Reads a run of substituent prefixes with their locants and multiplying prefixes:
   [{loc, prefix}], prefix trees (name-tree.js); null if the text is not such a run. */
export function parsePrefixNames(raw, allowUnlocated = false) {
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
      const token = 'zzcomplex' + complexNames.size + 'zz';
      complexNames.set(token, name);
      source = source.slice(0, start) + token + source.slice(end + 1);
      start += token.length - 1;
    }
  source = source.replace(/-/g, '');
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
  const tokens = [...Object.keys(IUPAC_PREFIXES), ...complexNames.keys()]
    .sort((a, b) => b.length - a.length)
    .join('|');
  const multipliers = [...Object.values(IUPAC_COMPLEX_MULTIPLIERS), ...Object.values(IUPAC_MULTIPLIERS)]
    .sort((a, b) => b.length - a.length)
    .join('|');
  const re = new RegExp(
    '(\\d+(?:,\\d+)*)' + (allowUnlocated ? '?' : '') + '(' + multipliers + ')?\\(?(' + tokens + ')\\)?',
    'g'
  );
  const counts = Object.fromEntries(
    [...Object.entries(IUPAC_MULTIPLIERS), ...Object.entries(IUPAC_COMPLEX_MULTIPLIERS)].map(
      ([count, prefix]) => [prefix, +count]
    )
  );
  const out = [];
  let last = 0,
    m,
    unlocated = 0;
  while ((m = re.exec(s))) {
    if (s.slice(last, m.index)) return null;
    let rawName = m[3],
      expected = m[2] ? counts[m[2]] : 1;
    const hasLocants = Boolean(m[1]),
      locantCount = hasLocants ? m[1].split(',').length : expected;
    // A token such as "tridecil" can read as tri + decil or as one prefix; the locant count decides.
    if (m[2] && locantCount !== expected && IUPAC_PREFIXES[m[2] + rawName]) {
      rawName = m[2] + rawName;
      expected = 1;
    }
    const name = complexNames.get(rawName) || IUPAC_PREFIXES[rawName],
      prefix = name && readPrefixTree(name);
    if (!hasLocants) unlocated++;
    const locs = hasLocants ? m[1].split(',').map(Number) : Array(expected).fill(1);
    if (!prefix || locs.some(x => !Number.isInteger(x) || x < 1) || locs.length !== expected) return null;
    for (const loc of locs) out.push({ loc, prefix });
    last = re.lastIndex;
  }
  if (s.slice(last) || (unlocated && !allowUnlocated)) return null;
  Object.defineProperty(out, 'hasUnlocated', { value: unlocated > 0 });
  return out;
}
export function parseLocantList(raw, expected = null) {
  const locants = raw.split(',').map(Number);
  return locants.every(x => Number.isInteger(x) && x >= 1) && (!expected || locants.length === expected)
    ? locants
    : null;
}
/* Takes the prefixes located at N or N′ out of a name, leaving the carbon-located ones in place.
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
  const locantSet = /(^|-)((?:n′?|\d+)(?:,(?:n′?|\d+))*)-/g,
    n = [],
    nPrime = [];
  let rest = name,
    match;
  while ((match = locantSet.exec(rest))) {
    const locants = match[2].split(',');
    if (!locants.some(locant => locant === 'n' || locant === 'n′')) continue;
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
      if (locant === 'n') n.push(substituent);
      else if (locant === 'n′') nPrime.push(substituent);
    const carbonLocants = locants.filter(locant => locant !== 'n' && locant !== 'n′');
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
  return { rest: rest.replace(/^-+/, '').replace(/--+/g, '-'), n, nPrime };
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
      if (!left.endsWith('oico') || !right.endsWith('oico')) continue;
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
  const acylHalide = s.match(/^(.*?)(fluoretode|cloretode|brometode|iodetode)(.+?)oila$/);
  if (acylHalide) {
    if (stereo.length) return null;
    const halide = { fluoretode: 'F', cloretode: 'Cl', brometode: 'Br', iodetode: 'I' }[acylHalide[2]],
      acidName = 'ácido ' + acylHalide[1].replace(/-$/, '') + acylHalide[3] + 'oico';
    const graph = parseIUPACName(acidName);
    if (!graph) return null;
    const adj = graph.atoms.map(() => []);
    for (const bond of graph.bonds) {
      adj[bond.a].push({ i: bond.b, o: bond.o });
      adj[bond.b].push({ i: bond.a, o: bond.o });
    }
    const carbonyl = graph.atoms.findIndex(
      (atom, i) =>
        atom.el === 'C' &&
        adj[i].some(edge => graph.atoms[edge.i].el === 'O' && edge.o >= 1.75) &&
        adj[i].some(edge => graph.atoms[edge.i].el === 'O' && edge.o === 1)
    );
    const hydroxy =
      carbonyl < 0
        ? null
        : adj[carbonyl].find(
            edge => graph.atoms[edge.i].el === 'O' && edge.o === 1 && adj[edge.i].length === 1
          );
    if (!hydroxy) return null;
    graph.atoms[hydroxy.i].el = halide;
    return validateNamedGraph(graph);
  }
  return undefined;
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
            /* invalid valence or unsupported substituent */
          }
        }
      }
    }
  }
  return undefined;
}
/* Esters, "<acid anion> de <organyl>" (P-65.6.3.2.1), read as the acid whose OH carries the
   organyl group. */
function readEsterName(name) {
  const { s, stereo } = name;
  // P-65.6.3.2.1: "<acid anion> de <organyl>", read back as the acid whose OH carries the organyl group.
  const esterName = /^(.*?)atode(.+?)a$/i.exec(s);
  if (esterName) {
    const organyl = recognizedPrefixName(esterName[2]);
    const descriptor = stereo.length
      ? '(' + stereo.map(item => (item.loc ?? '') + item.kind).join(',') + ')-'
      : '';
    const acidGraph = organyl ? parseIUPACName('ácido ' + descriptor + esterName[1] + 'ico') : null;
    if (acidGraph) {
      const acidAdj = acidGraph.atoms.map(() => []);
      for (const b of acidGraph.bonds) {
        acidAdj[b.a].push({ i: b.b, o: b.o });
        acidAdj[b.b].push({ i: b.a, o: b.o });
      }
      const hydroxyls = acidGraph.atoms.flatMap((atom, i) =>
        atom.el === 'C' && acidAdj[i].some(e => acidGraph.atoms[e.i].el === 'O' && e.o >= 1.75)
          ? acidAdj[i]
              .filter(e => acidGraph.atoms[e.i].el === 'O' && e.o === 1 && acidAdj[e.i].length === 1)
              .map(e => e.i)
          : []
      );
      if (hydroxyls.length === 1) {
        addNamedPrefix(acidGraph, hydroxyls[0], organyl);
        return validateNamedGraph(acidGraph);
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
  const { s, stereo, describe } = name;
  // Substitutive names: prefixes + parent hydride + unsaturation + suffix (substitutive-grammar.js).
  let nonPreferredCandidate = null;
  for (const { prefixText, hydride, parent } of readSubstitutiveParents(s)) {
    const { length: n, cyclic, aromatic } = hydride,
      prefixes = parsePrefixNames(prefixText, true);
    if (!prefixes) continue;
    // P-14.3.4: prefix locants are omitted only on a mononuclear parent or for a lone prefix on a
    // parent whose positions are all equivalent.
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
      !validNamedParent(parent, n, cyclic) ||
      !ketoneLocantsBondedToCarbon(parent, prefixes, n, cyclic) ||
      prefixes.some(p => p.loc > n)
    )
      continue;
    const longestParent = hasLongestNamedParent(parent, prefixes, n, cyclic),
      preferredNumbering = hasPreferredNumbering(parent, prefixes, n, cyclic, aromatic, stereo);
    const graph = buildSubstitutiveStructure(describe(n, cyclic, aromatic, parent, prefixes));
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
  readReplacementName,
  readAcylAmideName,
  readAnhydrideName,
  readAcylHalideName,
  readVonBaeyerName,
  readEsterName,
  readHeterocycleName,
  readSubstitutiveName
]);
export function parseIUPACName(name) {
  if (typeof name !== 'string') throw new Error('O nome IUPAC deve ser texto.');
  if (name.length > MAX_SEARCH_CHARS)
    throw new Error('A entrada excede o limite de ' + MAX_SEARCH_CHARS + ' caracteres.');
  // P-91/P-93: CIP descriptors are case-sensitive (R/S differ from pseudoasymmetric r/s),
  // so they are read from the original text before the name body is case-folded.
  let source = name.trim().replace(/^[áa]cido\s*/i, '');
  const stereo = [];
  const descriptor = source.match(
    /^\(\s*((?:\d+[RSEZrsez]|[RSEZrsez])(?:\s*,\s*(?:\d+[RSEZrsez]|[RSEZrsez]))*)\s*\)\s*-/
  );
  if (descriptor) {
    for (const part of descriptor[1].split(',')) {
      const m = /^(\d+)?([RSEZrsez])$/.exec(part.trim());
      if (!m) return null;
      // E/Z have no lowercase meaning, so their case is normalized; r/s keep theirs.
      const kind = m[2] === 'e' || m[2] === 'z' ? m[2].toUpperCase() : m[2];
      stereo.push({ loc: m[1] ? +m[1] : null, kind });
    }
    source = source.slice(descriptor[0].length);
  }
  let raw = normalizeEnglishIUPACName(source);
  if (!raw) return null;
  raw = raw.replace(/^acido/i, '');
  let s = norm(raw);
  if (!s) return null;
  const nSubstituents = [],
    nPrimeSubstituents = [];
  let invalidNPrefix = false;
  {
    const extracted = extractNitrogenLocatedPrefixes(s);
    if (!extracted) invalidNPrefix = true;
    else {
      s = extracted.rest;
      nSubstituents.push(...extracted.n.map(requirePrefixTree));
      nPrimeSubstituents.push(...extracted.nPrime.map(requirePrefixTree));
    }
  }
  if (invalidNPrefix) return null;
  const finish = (g, n, cyclic, parent) =>
    completeNamedStructure(
      g,
      { kind: parent?.kind ?? null, locants: parent?.locants || [], nSubstituents, nPrimeSubstituents },
      stereo,
      n,
      cyclic
    );
  // The structure a substitutive name describes, as renderSubstitutiveName writes it.
  const describe = (n, cyclic, aromatic, parent, prefixes) => ({
    parent: {
      length: n,
      cyclic,
      aromatic,
      doubles: aromatic ? [] : parent.doubles || [],
      triples: aromatic ? [] : parent.triples || []
    },
    suffix: { kind: parent.kind ?? null, locants: parent.locants || [], nSubstituents, nPrimeSubstituents },
    prefixes,
    stereo
  });
  const reading = { s, stereo, finish, describe, nSubstituents, nPrimeSubstituents };
  for (const read of NAME_READERS) {
    const graph = read(reading);
    if (graph !== undefined) return graph;
  }
  return null;
}
