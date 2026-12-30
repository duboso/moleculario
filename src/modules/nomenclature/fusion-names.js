import { citeLocant, fusionLocant, IUPAC_STEMS } from './lexicon.js';
import { compareNumberingKeys } from './locants.js';
import {
  componentNumberings,
  HANTZSCH_ELEMENTS,
  heteromonocycleComponentName,
  isHeteromonocycleStem,
  readHeteromonocycleComponent
} from './heteromonocycles.js';
/* Systematic fusion names (P-25.3) of ortho-fused bicyclic systems that have no retained name:
   benzo names (P-25.2.2.4: 1-benzofurano, 2H-1-benzopirano, 1,3-benzoxazol), names of two
   monocyclic components, a prefix and a base component joined by a fusion descriptor
   (P-25.3.1.3: tieno[2,3-b]piridina, imidazo[1,2-a]piridina, pirido[2,3-d]pirimidina), and names
   of two monocyclic hydrocarbons, the larger an [n]annulene, without descriptor (P-25.3.8.1:
   5H-benzo[7]anuleno, 1H-ciclopenta[8]anuleno), with the numbering of the fused system (P-25.3.3). Gives the name and the numbering as a template
   (periphery and fusion bond, as in fused-rings.js), and reads such names back. Depends on no
   naming operation. */

/* P-25.3.2.2.1: prefixes of monocyclic hydrocarbon components, from the name of the cycloalkane
   (ciclopenta, ciclohepta, cicloocta); benzo for benzene. */
export const carbocyclePrefix = size => (size === 6 ? 'benzo' : 'ciclo' + IUPAC_STEMS[size] + 'a');
export function carbocyclePrefixSize(prefix) {
  if (prefix === 'benzo') return 6;
  const stem = /^ciclo([a-z]+)a$/.exec(prefix)?.[1],
    size = Object.keys(IUPAC_STEMS).find(count => IUPAC_STEMS[count] === stem);
  return size && +size !== 6 && +size >= 3 ? +size : null;
}
/* P-22.1.2, P-25.3.2.1.1: a mancude monocyclic hydrocarbon of seven or more members as a base
   component (benzene below it): [7]anuleno, [8]anuleno. */
export const MIN_ANNULENE = 7;
export const annuleneName = size => '[' + size + ']anuleno';
/* P-25.3.2.2.3: prefixes of the retained components (Table 2.2); other heteromonocycles take the
   name with its final "a" changed to "o", or "o" added after "ol" (P-25.3.2.2.2: [1,3]oxazolo,
   [1,4]oxazino, tiepino). */
const RETAINED_PREFIXES = Object.freeze({
  furano: 'furo',
  tiofeno: 'tieno',
  pirrol: 'pirrolo',
  pirazol: 'pirazolo',
  imidazol: 'imidazo',
  piridina: 'pirido',
  piridazina: 'piridazino',
  pirimidina: 'pirimido',
  pirazina: 'pirazino',
  pirano: 'pirano',
  tiopirano: 'tiopirano',
  // P-25.3.2.2.3: selenopheno, telluropheno.
  selenofeno: 'selenofeno',
  telurofeno: 'telurofeno',
  selenopirano: 'selenopirano',
  teluropirano: 'teluropirano'
});
export const prefixStem = stem =>
  RETAINED_PREFIXES[stem] ??
  (stem.endsWith('a') ? stem.slice(0, -1) + 'o' : stem.endsWith('ol') ? stem + 'o' : stem);
export function stemOfPrefix(prefix) {
  const retained = Object.keys(RETAINED_PREFIXES).find(stem => RETAINED_PREFIXES[stem] === prefix);
  if (retained) return [retained];
  return [prefix.replace(/o$/, 'a'), prefix.replace(/olo$/, 'ol'), prefix].filter(
    (stem, k, all) => all.indexOf(stem) === k
  );
}
export const LETTERS = 'abcdefghijklmnopqrstuvwxyz';
// The ring atoms these fusion names provide.
export const FUSION_ELEMENTS = Object.freeze(['C', ...HANTZSCH_ELEMENTS]);
export const bracket = locants => (locants ? '[' + locants.join(',') + ']' : '');
// P-25.3.1.3 (a), (f): seniority of ring heteroatoms for the base component.
export const BASE_SENIORITY = Object.freeze(['N', ...HANTZSCH_ELEMENTS.filter(element => element !== 'N')]);
/* Ring sizes provided: two rings of five or more members (smaller ones take von Baeyer names,
   P-52.2.4.3), up to the ten-membered Hantzsch–Widman rings. */
const MIN_RING = 5,
  MAX_RING = 10;
/* Whether an ortho-fused bicycle with rings of `ringSizes` and atoms of `elements` is within what
   these names provide; outside it, a system without a name here may have one. */
export const inBicyclicFusionScope = (ringSizes, elements) =>
  elements.every(element => FUSION_ELEMENTS.includes(element)) &&
  ringSizes.every(size => size >= MIN_RING && size <= MAX_RING);

/* ---------------------------------------------------------------- structure → name */

/* The two rings of an ortho-fused bicyclic system: {fusion: [f, g], rings: [path, path]}, each path
   going from f to g round its ring, or null. */
function bicyclicRings(atoms, neighbors) {
  const bondCount = atoms.reduce((sum, atom) => sum + neighbors(atom).length, 0) / 2;
  if (bondCount !== atoms.length + 1) return null;
  const fusion = atoms.filter(atom => neighbors(atom).length === 3);
  if (fusion.length !== 2 || atoms.some(atom => neighbors(atom).length < 2)) return null;
  const [f, g] = fusion;
  if (!neighbors(f).includes(g)) return null;
  const rings = neighbors(f)
    .filter(atom => atom !== g)
    .map(first => {
      const path = [f, first];
      while (path.at(-1) !== g) {
        const next = neighbors(path.at(-1)).find(atom => atom !== path.at(-2));
        if (next === undefined || (next !== g && path.includes(next))) return null;
        path.push(next);
      }
      return path;
    });
  if (rings.some(ring => !ring || ring.length < MIN_RING || ring.length > MAX_RING)) return null;
  if (rings[0].length + rings[1].length - 2 !== atoms.length) return null;
  return { fusion, rings };
}
/* A ring as a component: {atoms (ring order), elements, size, hetero, numberings (orders of atoms),
   name: {stem, locants}}. */
function component(ring, elementOf) {
  const elements = ring.map(elementOf),
    hetero = elements.some(el => el !== 'C');
  if (!hetero) return { atoms: ring, elements, size: ring.length, hetero, numberings: [], name: null };
  const numberings = componentNumberings(elements).map(order => order.map(p => ring[p])),
    name = heteromonocycleComponentName(numberings[0].map(elementOf));
  return name && { atoms: ring, elements, size: ring.length, hetero, numberings, name };
}
/* P-25.3.1.3 (a)–(i), for monocycles: a key, lower for the senior base component. */
function baseKey(part, elementOf) {
  const hetero = part.elements.filter(el => el !== 'C'),
    order = part.numberings[0] || [];
  return [
    [part.hetero ? Math.min(...hetero.map(el => BASE_SENIORITY.indexOf(el))) : BASE_SENIORITY.length],
    [-part.size],
    [-hetero.length],
    [-new Set(hetero).size],
    BASE_SENIORITY.map(el => -hetero.filter(e => e === el).length),
    order.flatMap((atom, k) => (elementOf(atom) !== 'C' ? [k + 1] : [])),
    HANTZSCH_ELEMENTS.flatMap(el => order.flatMap((atom, k) => (elementOf(atom) === el ? [k + 1] : [])))
  ];
}
/* P-25.3.1.3: the fusion descriptor of `prefix` fused to `base` at the atoms `fusion`: the side of
   the base lettered as low as possible (a for 1,2), then the prefix locants as low as possible, cited
   in the direction of the lettering. {letter, locants (null for a hydrocarbon prefix), key}. */
function fusionDescriptor(base, prefix, fusion) {
  let best = null;
  for (const order of base.numberings) {
    const n = order.length,
      [l1, l2] = fusion.map(atom => order.indexOf(atom) + 1).sort((a, b) => a - b),
      side = l2 - l1 === 1 ? l1 : n,
      first = order[side - 1],
      second = order[side % n];
    const prefixOrders = prefix.hetero ? prefix.numberings : [null];
    for (const prefixOrder of prefixOrders) {
      const locants = prefixOrder && [first, second].map(atom => prefixOrder.indexOf(atom) + 1),
        key = [[side], locants ? [...locants].sort((a, b) => a - b) : [], locants || []];
      if (!best || compareNumberingKeys(key, best.key) < 0)
        best = { letter: LETTERS[side - 1], locants, key };
    }
  }
  return best;
}
/* The candidate numberings of an ortho-fused bicycle (P-25.3.3.1.1): drawn with both rings in a
   horizontal row, the numbering starts in the right-hand ring at the non-fusion atom next to the
   upper fusion atom and runs clockwise, fusion heteroatoms numbered, fusion carbon atoms taking
   the locant before them with a letter. Each candidate: [{atom, locant}] in peripheral order. */
function bicycleNumberings({ fusion, rings }, elementOf) {
  const candidates = [];
  for (const [first, other] of [
    [rings[0], rings[1]],
    [rings[1], rings[0]]
  ])
    for (const forward of [true, false]) {
      const a = forward ? first : [...first].reverse(),
        b = forward ? [...other].reverse() : other,
        sequence = [...a.slice(1), ...b.slice(1)];
      let number = 0,
        letter = 0;
      candidates.push({
        startRing: first,
        positions: sequence.map(atom => {
          if (fusion.includes(atom) && elementOf(atom) === 'C')
            return { atom, locant: fusionLocant(number, LETTERS[letter++]) };
          letter = 0;
          return { atom, locant: ++number };
        })
      });
    }
  return candidates;
}
/* P-25.3.3.1.2 (a)–(d): lowest locants for the heteroatoms together, then in the order O, S, N,
   then for fusion carbon atoms, then for fusion heteroatoms. */
function numberingKey(positions, fusion, elementOf) {
  const locants = test => positions.filter(test).map(item => item.locant);
  return [
    locants(item => elementOf(item.atom) !== 'C'),
    HANTZSCH_ELEMENTS.flatMap(el => locants(item => elementOf(item.atom) === el)),
    locants(item => fusion.includes(item.atom) && elementOf(item.atom) === 'C'),
    locants(item => fusion.includes(item.atom) && elementOf(item.atom) !== 'C')
  ];
}

/* The fusion name of a bicyclic ring system (atoms, `neighbors(atom)` its ring neighbors,
   `elementOf(atom)`): {name, periphery, fusion} with the periphery and fusion bond written as in
   fused-rings.js, or null when the system is not an ortho-fused bicycle of two monocycles of five
   to ten members, with a heteroatom, named here. */
export function bicyclicFusionName(atoms, neighbors, elementOf) {
  if (atoms.some(atom => !FUSION_ELEMENTS.includes(elementOf(atom)))) return null;
  const system = bicyclicRings(atoms, neighbors);
  if (!system) return null;
  const parts = system.rings.map(ring => component(ring, elementOf));
  if (parts.some(part => !part)) return null;
  if (parts.every(part => !part.hetero)) return carbocyclicBicycleName(system, parts, elementOf);
  const heteroPart = parts.find(part => part.hetero),
    benzo = parts.some(part => !part.hetero && part.size === 6);
  // P-25.2.2.4: benzene and a heteromonocycle are one component, the 1 of the numbering in the
  // heterocycle.
  let candidates = bicycleNumberings(system, elementOf);
  if (benzo) candidates = candidates.filter(candidate => candidate.startRing === heteroPart.atoms);
  const best = lowestBicycleNumbering(system, candidates, elementOf);
  const locantOf = atom => best.positions.find(item => item.atom === atom).locant;
  let name,
    benzoName = null,
    components = null;
  if (benzo) {
    const heteroLocants = HANTZSCH_ELEMENTS.flatMap(el =>
        heteroPart.atoms
          .filter(atom => elementOf(atom) === el)
          .map(locantOf)
          .sort((a, b) => a - b)
      ),
      stem = heteroPart.name.stem;
    name = heteroLocants.map(citeLocant).join(',') + '-benz' + (/^[aeiou]/.test(stem) ? '' : 'o') + stem;
    benzoName = { locants: heteroLocants, stem };
  } else {
    const keys = parts.map(part => baseKey(part, elementOf)),
      d = compareNumberingKeys(keys[0], keys[1]),
      options =
        d < 0
          ? [[0, 1]]
          : d > 0
            ? [[1, 0]]
            : [
                [0, 1],
                [1, 0]
              ];
    let chosen = null;
    for (const [b, p] of options) {
      const descriptor = fusionDescriptor(parts[b], parts[p], system.fusion);
      if (!chosen || compareNumberingKeys(descriptor.key, chosen.descriptor.key) < 0)
        chosen = { base: parts[b], prefix: parts[p], descriptor };
    }
    const { base, prefix, descriptor } = chosen,
      prefixName = prefix.hetero
        ? bracket(prefix.name.locants) + prefixStem(prefix.name.stem)
        : carbocyclePrefix(prefix.size);
    name =
      prefixName +
      '[' +
      (descriptor.locants ? descriptor.locants.join(',') + '-' : '') +
      descriptor.letter +
      ']' +
      bracket(base.name.locants) +
      base.name.stem;
    components = () => bicycleComponents(name, prefix, base, best.positions);
  }
  return {
    ...describedNumbering(best.positions, system.fusion, elementOf),
    name,
    benzo: benzoName,
    components
  };
}
/* The two components in the name (see fused-rings.js): the attached one with its descriptor, then the base,
   whose name is the last one of the text. */
function bicycleComponents(name, prefix, base, positions) {
  const at = base.name
      ? name.length - (bracket(base.name.locants) + base.name.stem).length
      : name.length - annuleneName(base.size).length,
    positionsOf = part => part.atoms.map(atom => positions.findIndex(item => item.atom === atom));
  return [
    { spans: [[0, at]], positions: positionsOf(prefix) },
    { spans: [[at, name.length]], positions: positionsOf(base) }
  ];
}
/* The numbering that is lowest by P-25.3.3.1.2 among the candidates of the bicycle. */
function lowestBicycleNumbering(system, candidates, elementOf) {
  let best = null,
    bestKey = null;
  for (const candidate of candidates) {
    const key = numberingKey(candidate.positions, system.fusion, elementOf);
    if (!best || compareNumberingKeys(key, bestKey) < 0) {
      best = candidate;
      bestKey = key;
    }
  }
  return best;
}
/* The periphery and fusion bond of a numbering, written as in fused-rings.js. */
function describedNumbering(positions, fusion, elementOf) {
  const locantOf = atom => positions.find(item => item.atom === atom).locant;
  return {
    periphery: positions
      .map(({ atom, locant }) => (elementOf(atom) === 'C' ? '' : elementOf(atom)) + citeLocant(locant))
      .join(' '),
    fusion: fusion.map(atom => citeLocant(locantOf(atom))).join('-')
  };
}
/* Two monocyclic hydrocarbons of different sizes without a name of their own (pentaleno, indeno,
   azuleno: fused-rings.js): the larger an [n]annulene as the base component (P-25.3.2.4 (c)), the
   smaller cited as a prefix, without fusion descriptor (P-25.3.8.1). */
function carbocyclicBicycleName(system, parts, elementOf) {
  const [prefix, base] = [...parts].sort((a, b) => a.size - b.size);
  if (prefix.size === base.size || base.size < MIN_ANNULENE) return null;
  const best = lowestBicycleNumbering(system, bicycleNumberings(system, elementOf), elementOf),
    name = carbocyclePrefix(prefix.size) + annuleneName(base.size);
  return {
    ...describedNumbering(best.positions, system.fusion, elementOf),
    name,
    benzo: null,
    components: () => bicycleComponents(name, prefix, base, best.positions)
  };
}

/* ---------------------------------------------------------------- name → structure */

/* Two rings, each [elements in its own locant order], fused at the positions `at` of the first and
   `to` of the second (pairs, fused in that order), as a graph {atoms, neighbors, elementOf}; null
   when the fused atoms differ in element. */
function fuseRings(first, second, at, to) {
  const elements = [...first],
    ids = second.map((el, k) => {
      const shared = to.indexOf(k);
      if (shared >= 0) return el === first[at[shared]] ? at[shared] : -1;
      elements.push(el);
      return elements.length - 1;
    });
  if (ids.includes(-1)) return null;
  const neighbors = elements.map(() => new Set()),
    link = (a, b) => {
      neighbors[a].add(b);
      neighbors[b].add(a);
    };
  first.forEach((_, k) => link(k, (k + 1) % first.length));
  second.forEach((_, k) => link(ids[k], ids[(k + 1) % second.length]));
  return {
    atoms: elements.map((_, k) => k),
    neighbors: atom => [...neighbors[atom]],
    elementOf: atom => elements[atom]
  };
}
const readList = text => (text ? text.split(',').map(Number) : null);
/* The ring system a fusion name (internal spelling, without indicated hydrogen) describes, as
   bicyclicFusionName gives it ({name, periphery, fusion}), or null. Only the name this module
   generates for that system is read. */
const READ_CACHE = new Map();
export function readBicyclicFusionName(text) {
  if (READ_CACHE.has(text)) return READ_CACHE.get(text);
  let found = null;
  for (const graph of fusionNameGraphs(text)) {
    const named = graph && bicyclicFusionName(graph.atoms, graph.neighbors, graph.elementOf);
    if (named && named.name === text) {
      found = named;
      break;
    }
  }
  READ_CACHE.set(text, found);
  return found;
}
function* fusionNameGraphs(text) {
  const annulene = /^([a-z]+)\[(\d+)\]anuleno$/.exec(text),
    prefixSize = annulene && carbocyclePrefixSize(annulene[1]);
  if (annulene) {
    if (prefixSize)
      yield fuseRings(Array(+annulene[2]).fill('C'), Array(prefixSize).fill('C'), [0, 1], [0, 1]);
    return;
  }
  const benzo = /^(\d+(?:,\d+)*)-benz([a-z]+)$/.exec(text);
  if (benzo) {
    const locants = readList(benzo[1]);
    for (const stem of [benzo[2], benzo[2].replace(/^o/, '')].filter(isHeteromonocycleStem)) {
      for (let size = MIN_RING; size <= MAX_RING; size++) {
        // The heterocycle numbered 1 to size − 2 before the first fusion atom; its heteroatoms
        // in the order the name cites them.
        const counted = readHeteromonocycleComponent(stem, null) ?? readAnyComponent(stem, size);
        if (!counted || counted.length !== size) continue;
        const heteroElements = HANTZSCH_ELEMENTS.flatMap(el => counted.filter(e => e === el));
        if (heteroElements.length !== locants.length || locants.some(loc => loc < 1 || loc > size - 2))
          continue;
        const ring = Array(size).fill('C');
        locants.forEach((loc, k) => (ring[loc - 1] = heteroElements[k]));
        // Ring order: 1 … size − 2, then the two fusion atoms.
        yield fuseRings(ring, Array(6).fill('C'), [size - 2, size - 1], [0, 1]);
      }
    }
    return;
  }
  const fused =
    /^(?:\[(\d+(?:,\d+)*)\])?([a-z]+)\[(?:(\d+),(\d+)-)?([a-z])\](?:\[(\d+(?:,\d+)*)\])?([a-z]+)$/.exec(text);
  if (!fused) return;
  const [, prefixLocants, prefixText, p1, p2, letter, baseLocants, baseStem] = fused,
    base = readHeteromonocycleComponent(baseStem, readList(baseLocants));
  if (!base) return;
  const side = LETTERS.indexOf(letter),
    at = [side, (side + 1) % base.length];
  if (side >= base.length) return;
  const carbocycle = carbocyclePrefixSize(prefixText);
  if (carbocycle) {
    if (p1 || prefixLocants) return;
    yield fuseRings(base, Array(carbocycle).fill('C'), at, [0, 1]);
    return;
  }
  if (!p1) return;
  for (const stem of stemOfPrefix(prefixText)) {
    const prefix = readHeteromonocycleComponent(stem, readList(prefixLocants));
    if (prefix) yield fuseRings(base, prefix, at, [+p1 - 1, +p2 - 1]);
  }
}
/* The elements of a Hantzsch–Widman stem whose heteroatom locants are cited (the benzo name cites
   those of the fused system instead): one arrangement of its heteroatoms. */
function readAnyComponent(stem, size) {
  const heteroCount = Math.min(size, 4);
  for (let count = 1; count <= heteroCount; count++)
    for (const locants of combinations(size, count)) {
      const elements = readHeteromonocycleComponent(stem, locants);
      if (elements) return elements;
    }
  return null;
}
function combinations(size, count, from = 1) {
  if (!count) return [[]];
  const result = [];
  for (let first = from; first <= size - count + 1; first++)
    for (const rest of combinations(size, count - 1, first + 1)) result.push([first, ...rest]);
  return result;
}
