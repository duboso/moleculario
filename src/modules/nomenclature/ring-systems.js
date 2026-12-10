import { rethrowUnlessRefusal } from './errors.js';
import { cipGraphContext, cipTetraDescriptor } from './cip.js';
import { addNameAtom, addNameBond, addPrefix } from './graph-builder.js';
import { IUPAC_MAX_NAMED_ATOMS, IUPAC_MAX_STEM_LENGTH, IUPAC_MULTIPLIERS, IUPAC_STEMS } from './lexicon.js';
import {
  citePrefixGroups,
  comparePrefixNames,
  oxyPrefix,
  prefixAlphaKey,
  simplePrefix
} from './name-tree.js';
import { compareLocantLists, compareNumberingKeys } from './numbering.js';
import { parsePrefixNames } from './parser.js';
import { collectConnectedAtoms } from './perception.js';
import { bondKey, perceiveRings } from './ring-perception.js';
import { readHydrideEnding } from './substitutive-grammar.js';
import { describeAlkyl, describeAlkylidene } from './substituents.js';
import { IUPAC_MAX_MULTIPLIER_COUNT, IUPAC_SUFFIX_BY_KIND, suffixNeedsLinkingVowel } from './suffixes.js';
import { createIUPACCoverageLedger } from './verification.js';
/* Retained parent hydrides for common small saturated heterocycles. Larger
   rings use the systematic Hantzsch-Widman size stem and heteroatom prefix. */
const HETEROCYCLE_PARENTS = Object.freeze({
  'O:3': { name: 'oxiran', hydride: 'oxirano', size: 3, hetero: 'O' },
  'O:4': { name: 'oxetan', hydride: 'oxetano', size: 4, hetero: 'O' },
  'O:5': { name: 'oxolan', hydride: 'oxolano', size: 5, hetero: 'O' },
  'O:6': { name: 'oxan', hydride: 'oxano', size: 6, hetero: 'O' },
  'N:3': { name: 'aziridin', hydride: 'aziridina', size: 3, hetero: 'N' },
  'N:4': { name: 'azetidin', hydride: 'azetidina', size: 4, hetero: 'N' },
  'N:5': { name: 'pirrolidin', hydride: 'pirrolidina', size: 5, hetero: 'N' },
  'N:6': { name: 'piperidin', hydride: 'piperidina', size: 6, hetero: 'N' },
  'S:3': { name: 'tiiran', hydride: 'tiirano', size: 3, hetero: 'S' },
  'S:4': { name: 'tietan', hydride: 'tietano', size: 4, hetero: 'S' },
  'S:5': { name: 'tiolan', hydride: 'tiolano', size: 5, hetero: 'S' },
  'S:6': { name: 'tian', hydride: 'tiano', size: 6, hetero: 'S' }
});
const HETEROCYCLE_SIZE_STEMS = Object.freeze({ 7: 'ep', 8: 'oc', 9: 'on', 10: 'ec' });
const HETEROCYCLE_PREFIXES = Object.freeze({ N: 'az', O: 'ox', S: 'ti' });
function heterocycleParent(element, size) {
  const retained = HETEROCYCLE_PARENTS[element + ':' + size];
  if (retained) return retained;
  const stem = HETEROCYCLE_SIZE_STEMS[size],
    prefix = HETEROCYCLE_PREFIXES[element];
  if (!stem || !prefix) return null;
  const name = prefix + stem + 'an';
  return { name, hydride: name + 'o', size, hetero: element };
}
export function allHeterocycleParents() {
  const parents = Object.values(HETEROCYCLE_PARENTS);
  for (const element of Object.keys(HETEROCYCLE_PREFIXES))
    for (const size of Object.keys(HETEROCYCLE_SIZE_STEMS)) parents.push(heterocycleParent(element, +size));
  return parents;
}
/* Suffix groups a saturated monocycle may carry in this module, in P-41 order of seniority. */
const HETEROCYCLE_SUFFIX_KINDS = Object.freeze(['ketone', 'alcohol', 'amine']);
/* Reads "<prefixes><heterocycle name>[<suffix>]" with the substitutive grammar: the heterocycle
   is a named hydride whose final vowel is `ending` and whose positions are not all equivalent. */
export function readHeterocycleSuffix(name, stem, ending, size) {
  const hydride = {
    length: size,
    cyclic: true,
    aromatic: false,
    namedSaturation: true,
    finalVowel: ending,
    positionsEquivalent: false
  };
  for (let at = name.indexOf(stem); at >= 0; at = name.indexOf(stem, at + 1)) {
    const parent = readHydrideEnding(name.slice(at + stem.length), hydride);
    if (!parent || (parent.kind && !HETEROCYCLE_SUFFIX_KINDS.includes(parent.kind))) continue;
    if (new Set(parent.locants).size !== parent.locants.length || parent.locants.some(loc => loc > size))
      continue;
    const prefixes = parsePrefixNames(name.slice(0, at).replace(/-$/, ''), true);
    if (!prefixes || prefixes.some(prefix => prefix.loc > size)) continue;
    return { prefixes, parent };
  }
  return null;
}
export function buildNamedSaturatedHeterocycle(size, heteroAt, parent, prefixes) {
  const g = { atoms: [], bonds: [] },
    cycle = [];
  for (let loc = 1; loc <= size; loc++) cycle.push(addNameAtom(g, heteroAt.get(loc) || 'C'));
  for (let loc = 0; loc < size; loc++) addNameBond(g, cycle[loc], cycle[(loc + 1) % size]);
  for (const loc of parent.locants) {
    const atom = cycle[loc - 1];
    if (parent.kind === 'ketone') {
      if (heteroAt.has(loc)) return null;
      addNameBond(g, atom, addNameAtom(g, 'O'), 2);
    } else if (parent.kind === 'alcohol') addNameBond(g, atom, addNameAtom(g, 'O'));
    else if (parent.kind === 'amine') addNameBond(g, atom, addNameAtom(g, 'N'));
    else return null;
  }
  for (const { loc, prefix } of prefixes) addPrefix(g, cycle[loc - 1], prefix);
  return g;
}
/* P-31.1.4.2.4 / P-23.2.5.1: bicyclo[a.b.c] skeleton, numbered from a main bridgehead. */
function buildNamedBicyclo(lengths) {
  const [a, b, c] = lengths,
    total = a + b + c + 2,
    g = { atoms: [], bonds: [] };
  if (a < 1 || b < 1 || c < 0 || a < b || b < c || total > IUPAC_MAX_STEM_LENGTH) return null;
  for (let i = 0; i < total; i++) addNameAtom(g, 'C');
  const bridgeA = 0,
    bridgeB = a + 1,
    path1 = [bridgeA],
    path2 = [bridgeB],
    path3 = [bridgeA];
  for (let i = 0; i < a; i++) path1.push(i + 1);
  path1.push(bridgeB);
  for (let i = 0; i < b; i++) path2.push(a + 2 + i);
  path2.push(bridgeA);
  for (let i = 0; i < c; i++) path3.push(a + b + 2 + i);
  path3.push(bridgeB);
  for (const path of [path1, path2, path3])
    for (let i = 0; i < path.length - 1; i++) addNameBond(g, path[i], path[i + 1]);
  return g;
}
/* Hantzsch–Widman names of saturated monocycles (P-22.2.2): prefixes in O > S > N order
   (P-22.2.2.1.1) and the saturated stem ending by ring size and presence of nitrogen. */
export const HANTZSCH_ELEMENTS = Object.freeze(['O', 'S', 'N']);
export const HANTZSCH_PREFIXES = Object.freeze({ O: 'oxa', S: 'tia', N: 'aza' });
function hantzschSaturatedEnding(size, heteroElements) {
  const hasNitrogen = heteroElements.includes('N');
  if (size === 3) return hasNitrogen ? 'iridina' : 'irano';
  if (size === 4) return hasNitrogen ? 'etidina' : 'etano';
  if (size === 5) return hasNitrogen ? 'olidina' : 'olano';
  if (size === 6) return hasNitrogen ? 'inano' : 'ano';
  return { 7: 'epano', 8: 'ocano', 9: 'onano', 10: 'ecano' }[size] || null;
}
function hantzschHydrideName(size, locantsByElement) {
  const elements = HANTZSCH_ELEMENTS.filter(element => (locantsByElement.get(element) || []).length);
  const total = elements.reduce((sum, element) => sum + locantsByElement.get(element).length, 0);
  if (total < 2 || size < 3 || size > 10) return null;
  const ending = hantzschSaturatedEnding(size, elements);
  if (!ending) return null;
  const locants = elements.flatMap(element =>
    locantsByElement
      .get(element)
      .slice()
      .sort((a, b) => a - b)
  );
  const terms = elements.map(element => {
    const count = locantsByElement.get(element).length,
      multiplier = count === 1 ? '' : IUPAC_MULTIPLIERS[count];
    return multiplier === undefined ? null : (multiplier || '') + HANTZSCH_PREFIXES[element];
  });
  if (terms.some(term => !term)) return null;
  let prefix = '';
  for (let i = 0; i < terms.length; i++) {
    let term = terms[i];
    if (term.endsWith('a') && ((terms[i + 1] || ending)[0] || '').match(/[aeiou]/)) term = term.slice(0, -1);
    prefix += term;
  }
  return locants.join(',') + '-' + prefix + ending;
}
export function parseSystematicHantzschName(name) {
  if (!/\d+,\d+(?:,\d+)*-/.test(name)) return null;
  const candidates = [];
  for (let size = 3; size <= 10; size++)
    for (let oxygens = 0; oxygens <= size; oxygens++)
      for (let sulfurs = 0; sulfurs + oxygens <= size; sulfurs++)
        for (let nitrogens = 0; nitrogens + sulfurs + oxygens <= size; nitrogens++) {
          const counts = { O: oxygens, S: sulfurs, N: nitrogens },
            total = oxygens + sulfurs + nitrogens;
          if (total < 2) continue;
          const placeholder = new Map(
            HANTZSCH_ELEMENTS.map(element => [
              element,
              Array.from({ length: counts[element] }, (_, index) => index + 1)
            ])
          );
          const generated = hantzschHydrideName(size, placeholder);
          if (!generated) continue;
          const hydride = generated.slice(generated.indexOf('-') + 1),
            stem = hydride.slice(0, -1),
            ending = hydride.slice(-1);
          for (const match of name.matchAll(/(\d+(?:,\d+)*)-/g)) {
            const rest = name.slice(match.index + match[0].length);
            if (!rest.startsWith(stem)) continue;
            const read = readHeterocycleSuffix(rest, stem, ending, size);
            if (!read || read.prefixes.length) continue;
            const locants = match[1].split(',').map(Number);
            if (
              locants.length !== total ||
              new Set(locants).size !== total ||
              locants.some(loc => loc < 1 || loc > size)
            )
              continue;
            const prefixes = parsePrefixNames(name.slice(0, match.index).replace(/-$/, ''), true);
            if (!prefixes || prefixes.some(prefix => prefix.loc > size)) continue;
            let offset = 0;
            const heteroAt = new Map();
            for (const element of HANTZSCH_ELEMENTS)
              for (let count = 0; count < counts[element]; count++) heteroAt.set(locants[offset++], element);
            candidates.push({ size, heteroAt, read: { prefixes, parent: read.parent } });
          }
        }
  if (!candidates.length) return null;
  const signature = candidate =>
    candidate.size +
    '|' +
    [...candidate.heteroAt]
      .sort((a, b) => a[0] - b[0])
      .map(([loc, element]) => loc + ':' + element)
      .join(',') +
    '|' +
    JSON.stringify(candidate.read);
  return new Set(candidates.map(signature)).size === 1 ? candidates[0] : null;
}
export function parseVonBaeyerDescriptor(descriptor) {
  const parts = descriptor.split('.');
  if (parts.length < 3) return null;
  const first = parts.slice(0, 3).map(Number);
  if (
    first.some(value => !Number.isInteger(value) || value < 0) ||
    first[0] < first[1] ||
    first[1] < first[2] ||
    first[0] < 1 ||
    first[1] < 1
  )
    return null;
  const bridges = [];
  for (const part of parts.slice(3)) {
    const match = /^(\d+)\^\{?(\d+),(\d+)\}?$/.exec(part);
    if (!match) return null;
    const length = +match[1],
      a = +match[2],
      b = +match[3];
    if (a < 1 || b <= a) return null;
    bridges.push({ length, a, b });
  }
  if (bridges.some((bridge, index) => index && bridges[index - 1].length < bridge.length)) return null;
  return {
    first,
    bridges,
    cycleRank: bridges.length + 2,
    total:
      first.reduce((sum, value) => sum + value, 2) + bridges.reduce((sum, bridge) => sum + bridge.length, 0)
  };
}
export function buildNamedVonBaeyer(parsed) {
  if (!parsed || parsed.total > IUPAC_MAX_STEM_LENGTH || parsed.cycleRank > 6) return null;
  const graph = buildNamedBicyclo(parsed.first);
  if (!graph) return null;
  // This path handles independent secondary bridges, whose heads belong to the numbered bicyclic base.
  const bicyclicSize = graph.atoms.length;
  for (const bridge of parsed.bridges) {
    if (bridge.a > bicyclicSize || bridge.b > bicyclicSize || bridge.a === bridge.b) return null;
    let previous = bridge.a - 1;
    for (let i = 0; i < bridge.length; i++) {
      const atom = addNameAtom(graph, 'C');
      addNameBond(graph, previous, atom);
      previous = atom;
    }
    addNameBond(graph, previous, bridge.b - 1);
  }
  return graph.atoms.length === parsed.total ? graph : null;
}
/* P-23: enumerate maximal simple rings, a main bridge, then independent secondary bridges. */
/* Bound on the numberings examined for one von Baeyer system (P-23.2.5), a guard on search cost. */
const VON_BAEYER_MAX_NUMBERING_STATES = 20000;
export function nameSimpleVonBaeyerSystem(atoms, adj, edges, heavy) {
  if (
    heavy.length < 4 ||
    heavy.length > IUPAC_MAX_NAMED_ATOMS ||
    heavy.some(
      i => !['C', 'N', 'O', 'S', 'F', 'Cl', 'Br', 'I'].includes(atoms[i].el) || (atoms[i].q || 0) !== 0
    ) ||
    edges.some(edge => edge.o !== 1)
  )
    return null;
  // P-23.2.1: a von Baeyer system is one polycyclic ring system; everything else is substituents.
  const { systems } = perceiveRings(new Set(heavy), adj);
  if (systems.length !== 1) return null;
  const core = systems[0].atoms;
  if (
    core.size < 4 ||
    core.size > IUPAC_MAX_STEM_LENGTH ||
    [...core].some(atom => !['C', 'N', 'O', 'S'].includes(atoms[atom].el))
  )
    return null;
  if (heavy.some(atom => atoms[atom].stereo && !core.has(atom))) return null;
  const stereocenters = [...core].filter(atom => atoms[atom].stereo),
    cipGraph = {
      atoms,
      bonds: edges.map(edge => ({ a: edge.a, b: edge.c, o: edge.o, dir: edge.dir, dirFrom: edge.dirFrom }))
    };
  const coreEdges = [];
  for (const atom of core)
    for (const edge of adj[atom])
      if (core.has(edge.i) && atom < edge.i) coreEdges.push({ a: atom, b: edge.i, o: edge.o });
  const cycleRank = systems[0].rank;
  if (cycleRank < 2 || cycleRank > 6) return null;
  const coreAdj = new Map([...core].map(atom => [atom, adj[atom].filter(edge => core.has(edge.i))]));
  const cycles = [],
    cycleKeys = new Set();
  let searchStates = 0,
    searchOverflow = false;
  for (const start of [...core].sort((x, y) => x - y)) {
    const path = [start],
      visited = new Set(path);
    const walk = current => {
      if (searchOverflow) return;
      if (++searchStates > 100000) {
        searchOverflow = true;
        return;
      }
      for (const edge of coreAdj.get(current)) {
        if (edge.i === start && path.length >= 3) {
          const edgeKeys = path.map((atom, index) => bondKey(atom, path[(index + 1) % path.length])).sort(),
            signature = edgeKeys.join('|');
          if (!cycleKeys.has(signature)) {
            cycleKeys.add(signature);
            cycles.push({ path: path.slice(), edgeKeys: new Set(edgeKeys) });
          }
          continue;
        }
        if (edge.i <= start || visited.has(edge.i) || path.length >= core.size) continue;
        visited.add(edge.i);
        path.push(edge.i);
        walk(edge.i);
        path.pop();
        visited.delete(edge.i);
      }
    };
    walk(start);
    if (searchOverflow) return null;
  }
  if (!cycles.length) return null;
  const bridgePaths = cycle => {
    const ring = new Set(cycle.path),
      found = [],
      signatures = new Set();
    let states = 0,
      overflow = false;
    const save = path => {
      const edgeKeys = path
          .slice(0, -1)
          .map((atom, index) => bondKey(atom, path[index + 1]))
          .sort(),
        signature = edgeKeys.join('|');
      if (!signatures.has(signature)) {
        signatures.add(signature);
        found.push(path.slice());
      }
    };
    for (const start of cycle.path) {
      const path = [start],
        seen = new Set(path);
      const walk = current => {
        if (overflow) return;
        if (++states > 50000) {
          overflow = true;
          return;
        }
        for (const edge of coreAdj.get(current)) {
          if (ring.has(edge.i)) {
            if (edge.i !== start && !cycle.edgeKeys.has(bondKey(current, edge.i))) save([...path, edge.i]);
            continue;
          }
          if (seen.has(edge.i) || path.length >= core.size) continue;
          seen.add(edge.i);
          path.push(edge.i);
          walk(edge.i);
          path.pop();
          seen.delete(edge.i);
        }
      };
      walk(start);
      if (overflow) return null;
    }
    return found;
  };
  const ringRoutes = (cycle, start, end) => {
    const index = cycle.path.indexOf(start),
      target = cycle.path.indexOf(end),
      routes = [];
    for (const direction of [1, -1]) {
      const route = [start];
      let cursor = index;
      while (cursor !== target && route.length <= cycle.path.length) {
        cursor = (cursor + direction + cycle.path.length) % cycle.path.length;
        route.push(cycle.path[cursor]);
      }
      if (route.at(-1) === end) routes.push(route);
    }
    return routes;
  };
  const extractSecondaryBridges = (baseAtoms, baseEdges) => {
    const remaining = coreEdges.filter(edge => !baseEdges.has(bondKey(edge.a, edge.b))),
      residualAdj = new Map([...core].map(atom => [atom, []]));
    for (const edge of remaining) {
      residualAdj.get(edge.a).push(edge);
      residualAdj.get(edge.b).push(edge);
    }
    const used = new Set(),
      bridges = [];
    for (const endpoint of baseAtoms)
      for (const firstEdge of residualAdj.get(endpoint)) {
        const firstKey = bondKey(firstEdge.a, firstEdge.b);
        if (used.has(firstKey)) continue;
        const path = [endpoint];
        let current = endpoint,
          edge = firstEdge,
          guard = 0;
        while (guard++ <= core.size) {
          const edgeKey = bondKey(edge.a, edge.b);
          if (used.has(edgeKey)) return null;
          used.add(edgeKey);
          const next = edge.a === current ? edge.b : edge.a;
          path.push(next);
          if (baseAtoms.has(next)) {
            if (next === endpoint) return null;
            bridges.push(path.slice());
            break;
          }
          const options = residualAdj.get(next);
          if (!options || options.length !== 2) return null;
          const nextEdge = options.find(candidate => bondKey(candidate.a, candidate.b) !== edgeKey);
          if (!nextEdge) return null;
          current = next;
          edge = nextEdge;
        }
        if (guard > core.size + 1) return null;
      }
    if (used.size !== remaining.length) return null;
    const covered = new Set(baseAtoms);
    for (const bridge of bridges)
      for (const atom of bridge.slice(1, -1)) {
        if (covered.has(atom)) return null;
        covered.add(atom);
      }
    return covered.size === core.size ? bridges : null;
  };
  const branchLabel = (attachment, edge, blocked) => {
    const atom = atoms[edge.i];
    if (edge.o !== 1) return null;
    if (atom.el === 'C') return describeAlkyl(edge.i, blocked, adj, atoms);
    if (atom.el === 'O') {
      const other = adj[edge.i].filter(item => item.i !== attachment && atoms[item.i].el !== 'H');
      if (!other.length) return simplePrefix('hidroxi');
      if (other.length === 1 && atoms[other[0].i].el === 'C' && other[0].o === 1) {
        const alkyl = describeAlkyl(other[0].i, new Set([...blocked, edge.i]), adj, atoms);
        return oxyPrefix(alkyl);
      }
    }
    if (atom.el === 'N' && adj[edge.i].filter(item => atoms[item.i].el !== 'H').length === 1)
      return simplePrefix('amino');
    if (
      { F: 1, Cl: 1, Br: 1, I: 1 }[atom.el] &&
      adj[edge.i].filter(item => atoms[item.i].el !== 'H').length === 1
    )
      return simplePrefix({ F: 'fluoro', Cl: 'cloro', Br: 'bromo', I: 'iodo' }[atom.el]);
    return null;
  };
  const rankNames = { 2: 'biciclo', 3: 'triciclo', 4: 'tetraciclo', 5: 'pentaciclo', 6: 'hexaciclo' },
    candidates = [];
  let assignmentStates = 0;
  for (const cycle of cycles) {
    const mains = bridgePaths(cycle);
    if (!mains) continue;
    for (const mainBridge of mains) {
      const first = mainBridge[0],
        last = mainBridge.at(-1),
        baseAtoms = new Set([...cycle.path, ...mainBridge.slice(1, -1)]),
        baseEdges = new Set([
          ...cycle.edgeKeys,
          ...mainBridge.slice(0, -1).map((atom, index) => bondKey(atom, mainBridge[index + 1]))
        ]);
      const secondary = extractSecondaryBridges(baseAtoms, baseEdges);
      if (!secondary || secondary.length !== cycleRank - 2) continue;
      for (const start of [first, last]) {
        const end = start === first ? last : first,
          orientedMain = mainBridge[0] === start ? mainBridge : mainBridge.slice().reverse(),
          routes = ringRoutes(cycle, start, end);
        if (routes.length !== 2) continue;
        for (let longIndex = 0; longIndex < 2; longIndex++) {
          const longRoute = routes[longIndex],
            otherRoute = routes[1 - longIndex];
          if (longRoute.length < otherRoute.length) continue;
          const baseOrder = [
            ...longRoute,
            ...otherRoute.slice(1, -1).reverse(),
            ...orientedMain.slice(1, -1)
          ];
          if (baseOrder.length !== baseAtoms.size || new Set(baseOrder).size !== baseOrder.length) continue;
          if (++assignmentStates > VON_BAEYER_MAX_NUMBERING_STATES) return null;
          const baseLocants = new Map(baseOrder.map((atom, index) => [atom, index + 1]));
          // P-23 separates bridge citation order from the order used to number bridge atoms.
          const bridgeLocants = bridge =>
            [baseLocants.get(bridge[0]), baseLocants.get(bridge.at(-1))].sort((a, b) => a - b);
          const citedBridges = secondary.slice().sort((left, right) => {
            const difference = right.length - 2 - (left.length - 2);
            if (difference) return difference;
            return compareLocantLists(bridgeLocants(left), bridgeLocants(right));
          });
          const numberedBridges = secondary.slice().sort((left, right) => {
            const leftLocants = bridgeLocants(left),
              rightLocants = bridgeLocants(right);
            return (
              rightLocants[1] - leftLocants[1] ||
              right.length - left.length ||
              leftLocants[0] - rightLocants[0]
            );
          });
          const bridgeDescriptors = citedBridges.map(bridge => ({
              length: bridge.length - 2,
              locants: bridgeLocants(bridge)
            })),
            order = baseOrder.slice();
          let numberingValid = true;
          for (const bridge of numberedBridges) {
            const locants = bridgeLocants(bridge);
            if (locants.some(loc => !loc)) {
              numberingValid = false;
              break;
            }
            const length = bridge.length - 2;
            if (length) {
              const oriented =
                baseLocants.get(bridge[0]) > baseLocants.get(bridge.at(-1))
                  ? bridge
                  : bridge.slice().reverse();
              order.push(...oriented.slice(1, -1));
            }
          }
          if (!numberingValid || order.length !== core.size || new Set(order).size !== core.size) continue;
          const positions = new Map(order.map((atom, index) => [atom, index + 1])),
            groups = new Map(),
            coverage = createIUPACCoverageLedger(atoms, edges, adj),
            accounted = new Set(core);
          let valid = true;
          for (const atom of core) if (!coverage.markAtom(atom)) valid = false;
          for (const edge of coreEdges) if (!coverage.markBond(edge.a, edge.b)) valid = false;
          for (const atom of core)
            for (const edge of adj[atom])
              if (!core.has(edge.i) && atoms[edge.i].el !== 'H') {
                const label = branchLabel(atom, edge, core);
                if (!label) {
                  valid = false;
                  break;
                }
                if (!groups.has(label)) groups.set(label, []);
                groups.get(label).push(positions.get(atom));
                const fragment = new Set(collectConnectedAtoms(edge.i, core, adj, atoms));
                if (!coverage.markAttachedFragment(fragment, core, atom, edge.i)) {
                  valid = false;
                  break;
                }
                for (const index of fragment) accounted.add(index);
              }
          if (!valid || heavy.some(atom => !accounted.has(atom)) || !coverage.complete()) continue;
          const heteroByElement = new Map(
            HANTZSCH_ELEMENTS.map(element => [
              element,
              order
                .map((atom, index) => (atoms[atom].el === element ? index + 1 : null))
                .filter(Number.isInteger)
            ])
          );
          const allHeteroLocants = HANTZSCH_ELEMENTS.flatMap(element => heteroByElement.get(element)).sort(
              (a, b) => a - b
            ),
            perElementLocants = HANTZSCH_ELEMENTS.flatMap(element => heteroByElement.get(element));
          const ringLengths = routes.map(route => route.length - 2).sort((a, b) => b - a),
            mainLength = mainBridge.length - 2,
            secondaryLengths = bridgeDescriptors.map(item => item.length);
          const structuralScore = [
            -cycle.path.length,
            -mainLength,
            Math.abs(ringLengths[0] - ringLengths[1]),
            ...secondaryLengths.map(length => -length)
          ];
          const substituentLocants = [...groups.values()].flat().sort((a, b) => a - b),
            alpha = [...groups.keys()]
              .map(prefix => prefix.text)
              .sort(comparePrefixNames)
              .map(prefixAlphaKey)
              .join('|');
          const bridgeLocantSet = bridgeDescriptors.flatMap(item => item.locants).sort((a, b) => a - b),
            bridgeLocantSequence = bridgeDescriptors.flatMap(item => item.locants);
          const descriptorScore = [
            bridgeLocantSet,
            bridgeLocantSequence,
            allHeteroLocants,
            perElementLocants,
            substituentLocants
          ];
          const citedGroups = citePrefixGroups(groups);
          if (citedGroups === null) continue;
          const groupPrefix = citedGroups ? [citedGroups] : [];
          const stereo = [];
          if (stereocenters.length) {
            try {
              for (const atom of stereocenters) {
                const kind = cipTetraDescriptor(cipGraphContext(cipGraph), atom);
                if (!kind) {
                  valid = false;
                  break;
                }
                stereo.push({ loc: positions.get(atom), kind });
              }
            } catch (error) {
              rethrowUnlessRefusal(error);
              valid = false;
            }
          }
          if (!valid) continue;
          candidates.push({
            structuralScore,
            descriptorScore,
            alpha,
            order,
            heteroByElement,
            bridgeDescriptors,
            mainLengths: ringLengths.concat(mainLength).sort((a, b) => b - a),
            groupPrefix,
            stereo
          });
        }
      }
    }
  }
  if (!candidates.length) return null;
  candidates.sort(
    (left, right) =>
      compareLocantLists(left.structuralScore, right.structuralScore) ||
      compareNumberingKeys(left.descriptorScore, right.descriptorScore) ||
      left.alpha.localeCompare(right.alpha, 'pt')
  );
  const chosen = candidates[0],
    stem = IUPAC_STEMS[core.size];
  if (!stem) return null;
  const replacement = HANTZSCH_ELEMENTS.filter(element => chosen.heteroByElement.get(element).length).map(
    element => {
      const locants = chosen.heteroByElement.get(element),
        multiplier = locants.length > 1 ? IUPAC_MULTIPLIERS[locants.length] : '';
      if (locants.length > 1 && !multiplier) return null;
      return locants.join(',') + '-' + (multiplier || '') + HANTZSCH_PREFIXES[element];
    }
  );
  if (replacement.some(part => !part)) return null;
  const secondary = chosen.bridgeDescriptors.map(item => item.length + '^' + item.locants.join(','));
  const descriptor = [...chosen.mainLengths, ...secondary].join('.');
  const prefix = [...chosen.groupPrefix, ...replacement].join('-');
  const stereo = chosen.stereo.length
    ? '(' +
      chosen.stereo
        .sort((a, b) => a.loc - b.loc)
        .map(item => item.loc + item.kind)
        .join(',') +
      ')-'
    : '';
  return stereo + prefix + rankNames[cycleRank] + '[' + descriptor + ']' + stem + 'ano';
}
export function nameSimpleHeterocycle(atoms, adj, heavy, edges) {
  const degree = atoms.map((_, i) => adj[i].filter(e => atoms[e.i].el !== 'H').length),
    alive = new Set(heavy),
    queue = heavy.filter(i => degree[i] <= 1);
  for (let p = 0; p < queue.length; p++) {
    const u = queue[p];
    if (!alive.delete(u)) continue;
    for (const e of adj[u]) if (alive.has(e.i) && --degree[e.i] === 1) queue.push(e.i);
  }
  const ring = [...alive];
  if (ring.length < 3) return null;
  const ringSet = new Set(ring),
    ringEdges = ring.reduce((n, i) => n + adj[i].filter(e => ringSet.has(e.i)).length, 0) / 2;
  if (ringEdges !== ring.length || ring.some(i => adj[i].filter(e => ringSet.has(e.i)).length !== 2))
    return null;
  const hetero = ring.filter(i => ['O', 'N', 'S'].includes(atoms[i].el));
  if (!hetero.length || ring.some(i => !['C', 'O', 'N', 'S'].includes(atoms[i].el))) return null;
  const polyheterocycle = hetero.length > 1;
  if (polyheterocycle && ring.length > 10) return null;
  const parent = polyheterocycle ? null : heterocycleParent(atoms[hetero[0]].el, ring.length);
  if (!polyheterocycle && !parent) return null;
  // P-41: the senior characteristic group expressible as a suffix is the principal group;
  // P-44.1.1: the parent must carry the most of them, otherwise another parent applies.
  const terminal = (edge, el, order) =>
    atoms[edge.i].el === el &&
    (order === 2 ? edge.o >= 1.75 : edge.o === 1) &&
    (atoms[edge.i].q || 0) === 0 &&
    adj[edge.i].filter(x => atoms[x.i].el !== 'H').length === 1;
  const ringGroups = {
    ketone: ring.flatMap(r =>
      atoms[r].el === 'C' ? adj[r].filter(e => terminal(e, 'O', 2)).map(e => e.i) : []
    ),
    alcohol: ring.flatMap(r => adj[r].filter(e => terminal(e, 'O', 1)).map(e => e.i)),
    amine: ring.flatMap(r => adj[r].filter(e => terminal(e, 'N', 1)).map(e => e.i))
  };
  const sideHydroxyCounts = [];
  for (const r of ring)
    for (const edge of adj[r])
      if (!ringSet.has(edge.i) && atoms[edge.i].el !== 'H' && !ringGroups.alcohol.includes(edge.i)) {
        const fragment = collectConnectedAtoms(edge.i, ringSet, adj, atoms);
        sideHydroxyCounts.push(
          fragment.filter(
            i =>
              atoms[i].el === 'O' &&
              adj[i].filter(x => atoms[x.i].el !== 'H').length === 1 &&
              adj[i].every(x => x.o === 1)
          ).length
        );
      }
  const principalKind =
    HETEROCYCLE_SUFFIX_KINDS.find(
      kind => ringGroups[kind].length || (kind === 'alcohol' && sideHydroxyCounts.some(Boolean))
    ) || null;
  if (principalKind === 'alcohol' && ringGroups.alcohol.length < Math.max(0, ...sideHydroxyCounts))
    return null;
  const suffixAtoms = new Set(principalKind ? ringGroups[principalKind] : []);
  if (
    suffixAtoms.size > IUPAC_MAX_MULTIPLIER_COUNT ||
    heavy.some(i => (atoms[i].q || 0) !== 0) ||
    ring.some(i => adj[i].some(e => ringSet.has(e.i) && e.o !== 1)) ||
    heavy.some(i => atoms[i].stereo && !ringSet.has(i))
  )
    return null;
  const routes = [];
  const seniority = { O: 0, S: 1, N: 2 },
    seniorHetero = hetero.reduce(
      (best, index) => (seniority[atoms[index].el] < seniority[atoms[best].el] ? index : best),
      hetero[0]
    );
  const preferredStarts = hetero.filter(i => atoms[i].el === atoms[seniorHetero].el);
  for (const start of preferredStarts)
    for (const first of adj[start].filter(e => ringSet.has(e.i))) {
      const order = [start];
      let prev = start,
        cur = first.i;
      while (cur !== start && order.length < ring.length) {
        order.push(cur);
        const next = adj[cur].find(e => ringSet.has(e.i) && e.i !== prev);
        if (!next) break;
        prev = cur;
        cur = next.i;
      }
      if (order.length === ring.length && cur === start) routes.push(order);
    }
  if (routes.length < 2) return null;
  const candidates = [];
  for (const order of routes) {
    const coverage = createIUPACCoverageLedger(atoms, edges, adj),
      groups = new Map(),
      accounted = new Set(),
      suffixLocants = [],
      heteroByElement = new Map(
        HANTZSCH_ELEMENTS.map(element => [
          element,
          order.map((atom, loc) => (atoms[atom].el === element ? loc + 1 : null)).filter(Number.isInteger)
        ])
      ),
      heteroLocants = HANTZSCH_ELEMENTS.flatMap(element => heteroByElement.get(element)),
      allHeteroLocants = heteroLocants.slice().sort((a, b) => a - b);
    let valid = true;
    for (const atomIndex of order) if (!coverage.markAtom(atomIndex)) valid = false;
    for (let p = 0; p < order.length; p++)
      if (!coverage.markBond(order[p], order[(p + 1) % order.length])) valid = false;
    for (let loc = 0; loc < order.length && valid; loc++)
      for (const edge of adj[order[loc]])
        if (!ringSet.has(edge.i) && atoms[edge.i].el !== 'H') {
          const atom = atoms[edge.i];
          let label = null;
          if (suffixAtoms.has(edge.i)) {
            label = '__suffix';
            suffixLocants.push(loc + 1);
            accounted.add(edge.i);
            if (!coverage.markAtom(edge.i) || !coverage.markBond(order[loc], edge.i)) {
              valid = false;
              break;
            }
          } else if (atom.el === 'C' && edge.o === 1) label = describeAlkyl(edge.i, ringSet, adj, atoms);
          else if (atom.el === 'C' && edge.o === 2)
            label = describeAlkylidene(edge.i, order[loc], ringSet, adj, atoms);
          else if (atom.el === 'O' && edge.o === 1) {
            const other = adj[edge.i].filter(x => x.i !== order[loc] && atoms[x.i].el !== 'H');
            if (!other.length) label = simplePrefix('hidroxi');
            else if (other.length === 1 && atoms[other[0].i].el === 'C' && other[0].o === 1) {
              const alkyl = describeAlkyl(other[0].i, new Set([...ringSet, edge.i]), adj, atoms);
              label = oxyPrefix(alkyl);
            }
          } else if (
            atom.el === 'N' &&
            edge.o === 1 &&
            adj[edge.i].filter(x => atoms[x.i].el !== 'H').length === 1
          )
            label = simplePrefix('amino');
          else if (edge.o === 1 && adj[edge.i].filter(x => atoms[x.i].el !== 'H').length === 1)
            label = simplePrefix({ F: 'fluoro', Cl: 'cloro', Br: 'bromo', I: 'iodo' }[atom.el]);
          if (!label) {
            valid = false;
            break;
          }
          if (label !== '__suffix') {
            if (!groups.has(label)) groups.set(label, []);
            groups.get(label).push(loc + 1);
            const fragment = new Set(collectConnectedAtoms(edge.i, ringSet, adj, atoms));
            if (!coverage.markAttachedFragment(fragment, ringSet, order[loc], edge.i)) {
              valid = false;
              break;
            }
            for (const i of fragment) accounted.add(i);
          }
        }
    if (!valid) continue;
    if (heavy.some(i => !ringSet.has(i) && !accounted.has(i)) || !coverage.complete()) continue;
    const locants = [...groups.values()].flat().sort((a, b) => a - b),
      score = [allHeteroLocants, heteroLocants, suffixLocants.sort((a, b) => a - b), locants];
    const stereocenters = order.filter(i => atoms[i].stereo),
      stereo = [];
    if (stereocenters.length) {
      const cipGraph = {
        atoms,
        bonds: edges.map(e => ({ a: e.a, b: e.c, o: e.o, dir: e.dir, dirFrom: e.dirFrom }))
      };
      try {
        for (const i of stereocenters)
          stereo.push({ loc: order.indexOf(i) + 1, kind: cipTetraDescriptor(cipGraphContext(cipGraph), i) });
      } catch (error) {
        rethrowUnlessRefusal(error);
        continue;
      }
      if (stereo.some(item => !item.kind)) continue;
    }
    candidates.push({ groups, suffixLocants, heteroLocants, score, stereo, order });
  }
  if (!candidates.length) return null;
  candidates.sort((a, b) => compareNumberingKeys(a.score, b.score));
  const chosen = candidates[0],
    prefix = citePrefixGroups(chosen.groups);
  if (prefix === null) return null;
  let hydride;
  if (polyheterocycle) {
    const byElement = new Map(
      HANTZSCH_ELEMENTS.map(element => [
        element,
        chosen.order
          .map((atom, loc) => (atoms[atom].el === element ? loc + 1 : null))
          .filter(Number.isInteger)
      ])
    );
    hydride = hantzschHydrideName(ring.length, byElement);
    if (!hydride) return null;
  } else hydride = parent.hydride;
  let parentName = hydride;
  if (principalKind) {
    // P-31.1.4.2.4: the final vowel of the hydride is elided only before a vowel.
    const suffix = IUPAC_SUFFIX_BY_KIND[principalKind][chosen.suffixLocants.length];
    if (!suffix) return null;
    parentName =
      (suffixNeedsLinkingVowel(suffix) ? hydride : hydride.slice(0, -1)) +
      '-' +
      chosen.suffixLocants.join(',') +
      '-' +
      suffix;
  }
  const stereo = chosen.stereo.length
    ? '(' +
      chosen.stereo
        .sort((a, b) => a.loc - b.loc)
        .map(item => item.loc + item.kind)
        .join(',') +
      ')-'
    : '';
  return stereo + prefix + (prefix && polyheterocycle ? '-' : '') + parentName;
}
