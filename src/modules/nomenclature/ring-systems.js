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
import { compareLocantLists, compareNumberingKeys } from './locants.js';
import { parsePrefixNames } from './parser.js';
import { collectConnectedAtoms } from './perception.js';
import { bondKey, perceiveRings } from './ring-perception.js';
import { readHydrideEnding } from './substitutive-grammar.js';
import { describeAlkyl } from './substituents.js';
import { HANTZSCH_ELEMENTS, HANTZSCH_PREFIXES, hantzschHydrideName } from './heteromonocycles.js';
import { createIUPACCoverageLedger } from './verification.js';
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
