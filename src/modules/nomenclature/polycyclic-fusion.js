import { citeLocant, readLocant } from './lexicon.js';
import { compareNumberingKeys } from './locants.js';
import {
  componentNumberings,
  HANTZSCH_ELEMENTS,
  heteromonocycleComponentName,
  readHeteromonocycleComponent
} from './heteromonocycles.js';
import {
  bicyclicFusionName,
  bracket,
  CARBOCYCLE_PREFIXES,
  LETTERS,
  prefixStem,
  stemOfPrefix
} from './fusion-names.js';
import { numberOrthoFusedSystem } from './fusion-numbering.js';
/* Fusion names of ortho-fused systems of three or more rings with a heteroatom (P-25.3.1 to
   P-25.3.5): a base component, the senior by P-25.3.1.3 among the monocycles, the systems with
   retained names and the benzo names (P-25.3.5) the system contains, and first-order attached
   components, each fused to the base by one bond, cited in alphabetical order as prefixes with
   their descriptors (dibenzo[b,d]furano, [1]benzofuro[2,3-b]piridina, 9H-pirido[3,4-b]indol,
   benzo[g]quinolina, furo[3,2-g][1]benzopirano). The numbering of the whole system comes from its
   orientation (fusion-numbering.js). Systems that need higher-order attached components
   (P-25.3.4.1.2), or bridges, are not named here. The retained templates come from fused-rings.js
   through `retained`: {templates, isomorphisms(template, atoms, neighbors, elementOf),
   templateNamed(name), templateOf({name, periphery, fusion})}. */

const MIN_RING = 5,
  MAX_RING = 8;
const BASE_SENIORITY = ['N', 'O', 'S'];
// P-25.3.2.2.3: prefixes of retained polycyclic components; others change a final "a" to "o" or
// add "o" after "ol" (quinolino, indolo, carbazolo), and keep a final "eno" (indeno, azuleno).
const RETAINED_POLYCYCLE_PREFIXES = Object.freeze({
  naftaleno: 'nafto',
  antraceno: 'antra',
  fenantreno: 'fenantro'
});
function retainedPrefix(name) {
  if (RETAINED_POLYCYCLE_PREFIXES[name]) return RETAINED_POLYCYCLE_PREFIXES[name];
  const locants = /^(\d+(?:,\d+)*)-(.*)$/.exec(name),
    stem = locants ? locants[2] : name,
    prefix = stem.endsWith('a') ? stem.slice(0, -1) + 'o' : stem.endsWith('ol') ? stem + 'o' : stem;
  return (locants ? '[' + locants[1] + ']' : '') + prefix;
}
// A retained name with heteroatom locants as a base component: [1,5]naftiridina.
const retainedBase = name => name.replace(/^(\d+(?:,\d+)*)-/, '[$1]');
const benzoPrefix = ({ locants, stem }) =>
  '[' +
  locants.map(citeLocant).join(',') +
  ']benz' +
  (/^[aeiou]/.test(prefixStem(stem)) ? '' : 'o') +
  prefixStem(stem);
const benzoBase = ({ locants, stem }) =>
  '[' + locants.map(citeLocant).join(',') + ']benz' + (/^[aeiou]/.test(stem) ? '' : 'o') + stem;
const MULTIPLIERS = { 2: 'di', 3: 'tri', 4: 'tetra' };
const PRIMES = ['', '′', '″', '‴'];

/* ---------------------------------------------------------------- structure → name */

/* The components a system may be split into: {rings (indices), atoms (Set), kind, numberings
   ([{atom, locant}] in peripheral order), baseName, prefixName, elements, sizes}. */
function systemComponents(rings, adjacent, neighbors, elementOf, retained) {
  const components = [],
    ringSet = list => new Set(list.flatMap(r => rings[r]));
  // Monocycles.
  rings.forEach((ring, r) => {
    const elements = ring.map(elementOf),
      hetero = elements.some(el => el !== 'C');
    if (!hetero) {
      const prefixName = CARBOCYCLE_PREFIXES[ring.length];
      if (prefixName)
        components.push({
          rings: [r],
          atoms: new Set(ring),
          kind: 'carbocycle',
          numberings: [ring.map(atom => ({ atom, locant: null }))],
          baseName: null,
          prefixName
        });
      return;
    }
    const numberings = componentNumberings(elements).map(order =>
        order.map((p, k) => ({ atom: ring[p], locant: k + 1 }))
      ),
      name = heteromonocycleComponentName(numberings[0].map(item => elementOf(item.atom)));
    if (!name) return;
    components.push({
      rings: [r],
      atoms: new Set(ring),
      kind: 'monocycle',
      numberings,
      baseName: bracket(name.locants) + name.stem,
      prefixName: bracket(name.locants) + prefixStem(name.stem)
    });
  });
  // Connected sets of rings with a retained name, and benzo names (P-25.3.5).
  const n = rings.length;
  for (let mask = 1; mask < 1 << n; mask++) {
    const members = rings.map((_, r) => r).filter(r => mask & (1 << r));
    if (members.length < 2 || members.length === n || !connected(members, adjacent)) continue;
    const atoms = [...ringSet(members)],
      inside = new Set(atoms),
      bondsIn = new Set(
        members.flatMap(r => rings[r].map((atom, k) => key(atom, rings[r][(k + 1) % rings[r].length])))
      ),
      subNeighbors = atom =>
        neighbors(atom).filter(other => inside.has(other) && bondsIn.has(key(atom, other)));
    let found = false;
    for (const template of retained.templates) {
      if (template.size !== atoms.length) continue;
      const images = retained.isomorphisms(template, atoms, subNeighbors, elementOf);
      if (!images.length) continue;
      found = true;
      components.push({
        rings: members,
        atoms: inside,
        kind: 'retained',
        numberings: images.map(image => image.map((atom, k) => ({ atom, locant: template.locants[k] }))),
        baseName: retainedBase(template.name),
        prefixName: retainedPrefix(template.name)
      });
    }
    if (found || members.length !== 2) continue;
    // P-25.3.5: benzene and a heteromonocycle as a benzo name, unless the benzene ring belongs to
    // a system with a retained name or the heterocycle has two benzo rings (dibenzo, P-25.3.5).
    const named = bicyclicFusionName(atoms, subNeighbors, elementOf);
    if (!named?.benzo) continue;
    const [benzene, heterocycle] = [...members].sort(
      (a, b) =>
        rings[a].filter(atom => elementOf(atom) !== 'C').length -
        rings[b].filter(atom => elementOf(atom) !== 'C').length
    );
    const isBenzene = r => rings[r].length === 6 && rings[r].every(atom => elementOf(atom) === 'C');
    if (adjacent(heterocycle).filter(isBenzene).length > 1) continue;
    if (
      adjacent(benzene).some(
        other =>
          other !== heterocycle &&
          components.some(
            c =>
              c.kind === 'retained' &&
              c.rings.length === 2 &&
              c.rings.includes(benzene) &&
              c.rings.includes(other)
          )
      )
    )
      continue;
    const template = retained.templateOf(named);
    components.push({
      rings: members,
      atoms: inside,
      kind: 'benzo',
      numberings: retained
        .isomorphisms(template, atoms, subNeighbors, elementOf)
        .map(image => image.map((atom, k) => ({ atom, locant: template.locants[k] }))),
      baseName: benzoBase(named.benzo),
      prefixName: benzoPrefix(named.benzo)
    });
  }
  return components;
}
const key = (a, b) => (a < b ? a + ',' + b : b + ',' + a);
function connected(members, adjacent) {
  const seen = new Set([members[0]]),
    queue = [members[0]];
  while (queue.length)
    for (const next of adjacent(queue.shift()))
      if (members.includes(next) && !seen.has(next)) {
        seen.add(next);
        queue.push(next);
      }
  return seen.size === members.length;
}
/* P-25.3.1.3 (a)–(i): a key, lower for the senior base component. */
function baseKey(component, rings, elementOf) {
  const hetero = [...component.atoms].map(elementOf).filter(el => el !== 'C'),
    sizes = component.rings.map(r => rings[r].length).sort((a, b) => b - a),
    numbering = component.numberings[0];
  return [
    [hetero.length ? Math.min(...hetero.map(el => BASE_SENIORITY.indexOf(el))) : BASE_SENIORITY.length],
    [-component.rings.length],
    sizes.map(size => -size),
    [-hetero.length],
    [-new Set(hetero).size],
    BASE_SENIORITY.map(el => -hetero.filter(e => e === el).length),
    numbering.filter(item => elementOf(item.atom) !== 'C').map(item => item.locant),
    HANTZSCH_ELEMENTS.flatMap(el =>
      numbering.filter(item => elementOf(item.atom) === el).map(item => item.locant)
    )
  ];
}

/* The fusion name of a base and its attached components: the descriptors with the lowest letters,
   then the lowest prefix locants, cited in the direction of the lettering (P-25.3.1.3). */
function nameWithBase(base, attached, fusionBondOf) {
  let best = null;
  for (const numbering of base.numberings) {
    const atomsInOrder = numbering.map(item => item.atom),
      size = atomsInOrder.length,
      parts = [];
    for (const component of attached) {
      const [a, b] = fusionBondOf(component),
        i = atomsInOrder.indexOf(a),
        j = atomsInOrder.indexOf(b),
        side = (j - i + size) % size === 1 ? i : (i - j + size) % size === 1 ? j : -1;
      if (side < 0) return null;
      const first = atomsInOrder[side],
        second = atomsInOrder[(side + 1) % size];
      let chosen = null;
      for (const own of component.numberings) {
        const locants =
            component.kind === 'carbocycle'
              ? null
              : [first, second].map(atom => own.find(item => item.atom === atom).locant),
          partKey = locants ? [[...locants].sort((x, y) => x - y), locants] : [[], []];
        if (!chosen || compareNumberingKeys(partKey, chosen.key) < 0) chosen = { locants, key: partKey };
      }
      parts.push({ prefix: component.prefixName, side, locants: chosen.locants });
    }
    // P-25.3.4.2.2: prefixes in alphabetical order; identical ones multiplied (dibenzo, difuro).
    const groups = new Map();
    for (const part of parts) groups.set(part.prefix, [...(groups.get(part.prefix) || []), part]);
    const order = [...groups.keys()].sort((x, y) => alphabetic(x).localeCompare(alphabetic(y)));
    const cited = order.flatMap(prefix => groups.get(prefix).sort((x, y) => x.side - y.side));
    const nameKey = [
      parts.map(part => part.side).sort((x, y) => x - y),
      cited.flatMap(part => (part.locants ? [...part.locants].sort((x, y) => x - y) : [])),
      cited.flatMap(part => part.locants || [])
    ];
    if (best && compareNumberingKeys(nameKey, best.key) >= 0) continue;
    const text = order
      .map(prefix => {
        const list = groups.get(prefix).sort((x, y) => x.side - y.side),
          multiplier = list.length > 1 ? MULTIPLIERS[list.length] : '';
        if (multiplier === undefined) return null;
        const descriptor = list[0].locants
          ? list
              .map(
                (part, k) =>
                  part.locants.map(loc => citeLocant(loc) + PRIMES[k]).join(',') + '-' + LETTERS[part.side]
              )
              .join(':')
          : list.map(part => LETTERS[part.side]).join(',');
        return multiplier + prefix + '[' + descriptor + ']';
      })
      .join('');
    if (text.includes('null')) return null;
    best = { key: nameKey, name: text + base.baseName };
  }
  return best;
}
const alphabetic = prefix => prefix.replace(/\[[^\]]*\]/g, '');

/* P-25.3.4.1.1: two or more base components of the same seniority fused to one interparent
   component make a multiparent name, the base multiplied (benzo[1,2-b:4,5-c′]difurano): the
   interparent locants and the letters of each parent as low as possible, the letters of the second
   parent primed. Benzo names are not base components here (P-25.3.5: benzo[1,2-b:4,5-c′]difuran).
   {name, key} or null. */
function multiparentName(rings, components, fusionBonds, elementOf) {
  const bases = components
    .filter(c => c.baseName && c.kind !== 'benzo')
    .map(c => ({ component: c, key: baseKey(c, rings, elementOf) }))
    .sort((x, y) => compareNumberingKeys(x.key, y.key));
  if (!bases.length) return null;
  const top = bases[0],
    parents = bases
      .filter(item => compareNumberingKeys(item.key.slice(0, 6), top.key.slice(0, 6)) === 0)
      .map(item => item.component)
      .filter(c => c.baseName === top.component.baseName);
  if (
    parents.length < 2 ||
    parents.some((p, k) => parents.some((q, j) => j > k && p.rings.some(r => q.rings.includes(r))))
  )
    return null;
  const rest = rings.map((_, r) => r).filter(r => !parents.some(p => p.rings.includes(r))),
    inter = components.find(c => c.rings.length === rest.length && rest.every(r => c.rings.includes(r)));
  if (!inter || parents.length > 4) return null;
  const bondOf = parent => {
    const bonds = fusionBonds.filter(
      ([a, b]) => parent.atoms.has(a) && parent.atoms.has(b) && inter.atoms.has(a) && inter.atoms.has(b)
    );
    return bonds.length === 1 ? bonds[0] : null;
  };
  const bonds = parents.map(bondOf);
  if (bonds.includes(null)) return null;
  // The interparent numbered like any component; a benzene ring in any of its ring orders.
  const interNumberings =
    inter.kind === 'carbocycle'
      ? ringOrders(rings[inter.rings[0]]).map(order => order.map((atom, k) => ({ atom, locant: k + 1 })))
      : inter.numberings;
  let best = null;
  for (const own of interNumberings) {
    const parts = [];
    for (const [p, parent] of parents.entries()) {
      let chosen = null;
      for (const numbering of parent.numberings) {
        const order = numbering.map(item => item.atom),
          size = order.length,
          [a, b] = bonds[p],
          i = order.indexOf(a),
          j = order.indexOf(b),
          side = (j - i + size) % size === 1 ? i : j,
          first = order[side],
          second = order[(side + 1) % size],
          locants = [first, second].map(atom => own.find(item => item.atom === atom).locant),
          partKey = [[side], [...locants].sort((x, y) => x - y), locants];
        if (!chosen || compareNumberingKeys(partKey, chosen.key) < 0)
          chosen = { side, locants, key: partKey };
      }
      parts.push(chosen);
    }
    parts.sort((x, y) =>
      compareNumberingKeys([[...x.locants].sort((m, n) => m - n)], [[...y.locants].sort((m, n) => m - n)])
    );
    const key = [
      parts.map(part => part.side).sort((x, y) => x - y),
      parts.flatMap(part => [...part.locants].sort((x, y) => x - y)),
      parts.flatMap(part => part.locants)
    ];
    if (best && compareNumberingKeys(key, best.key) >= 0) continue;
    const descriptor = parts
      .map((part, k) => part.locants.map(citeLocant).join(',') + '-' + LETTERS[part.side] + PRIMES[k])
      .join(':');
    best = {
      key,
      name: inter.prefixName + '[' + descriptor + ']' + MULTIPLIERS[parents.length] + top.component.baseName
    };
  }
  return best;
}
function ringOrders(ring) {
  const n = ring.length,
    orders = [];
  for (let start = 0; start < n; start++)
    for (const step of [1, n - 1])
      orders.push(Array.from({ length: n }, (_, k) => ring[(start + k * step) % n]));
  return orders;
}

/* The fusion name of a system of three or more ortho-fused rings with a heteroatom: {name,
   periphery, fusion} as in fused-rings.js, or null. */
export function polycyclicFusionName(atoms, neighbors, elementOf, retained) {
  if (atoms.some(atom => !['C', 'N', 'O', 'S'].includes(elementOf(atom)))) return null;
  if (atoms.every(atom => elementOf(atom) === 'C')) return null;
  const numbered = numberOrthoFusedSystem(atoms, neighbors, elementOf);
  if (!numbered || numbered.rings.length < 3) return null;
  const { rings, positions, fusionBonds } = numbered;
  if (rings.some(ring => ring.length < MIN_RING || ring.length > MAX_RING)) return null;
  const ringBonds = rings.map(ring => new Set(ring.map((atom, k) => key(atom, ring[(k + 1) % ring.length])))),
    adjacent = r =>
      rings.map((_, o) => o).filter(o => o !== r && [...ringBonds[r]].some(b => ringBonds[o].has(b)));
  const components = systemComponents(rings, adjacent, neighbors, elementOf, retained),
    bases = components
      .filter(c => c.baseName)
      .map(c => ({ component: c, key: baseKey(c, rings, elementOf) }))
      .sort((x, y) => compareNumberingKeys(x.key, y.key));
  let named = multiparentName(rings, components, fusionBonds, elementOf);
  for (const { component: base, key: baseRank } of named ? [] : bases) {
    if (named && compareNumberingKeys(baseRank, named.rank) > 0) break;
    // The other rings, as connected sets, each one component fused to the base by one bond.
    const rest = rings.map((_, r) => r).filter(r => !base.rings.includes(r)),
      sets = [];
    for (const r of rest) {
      if (sets.some(set => set.includes(r))) continue;
      const set = [r];
      for (let i = 0; i < set.length; i++)
        for (const o of adjacent(set[i])) if (rest.includes(o) && !set.includes(o)) set.push(o);
      sets.push(set);
    }
    const attached = [];
    for (const set of sets) {
      const component =
        components.find(
          c => c.rings.length === set.length && set.every(r => c.rings.includes(r)) && c.kind !== 'benzo'
        ) ?? components.find(c => c.rings.length === set.length && set.every(r => c.rings.includes(r)));
      if (!component) break;
      const bonds = fusionBonds.filter(
        ([a, b]) => base.atoms.has(a) && base.atoms.has(b) && component.atoms.has(a) && component.atoms.has(b)
      );
      if (bonds.length !== 1) break;
      attached.push({ ...component, bond: bonds[0] });
    }
    if (attached.length !== sets.length) continue;
    const result = nameWithBase(base, attached, component => component.bond);
    if (result && (!named || compareNumberingKeys(result.key, named.key) < 0))
      named = { ...result, rank: baseRank };
  }
  if (!named) return null;
  const locantOf = atom => positions.find(item => item.atom === atom).locant;
  return {
    name: named.name,
    periphery: positions
      .map(({ atom, locant }) => (elementOf(atom) === 'C' ? '' : elementOf(atom)) + citeLocant(locant))
      .join(' '),
    fusion: fusionBonds
      .map(([a, b]) => [a, b].map(locantOf).sort((x, y) => x - y))
      // A peripheral bond between two fusion atoms is not a fusion bond of the template.
      .map(pair => pair.map(citeLocant).join('-'))
      .join(' ')
  };
}

/* ---------------------------------------------------------------- name → structure */

/* The component a prefix or base name stands for: {elements, bonds (pairs), locants (per atom,
   in peripheral order), carbocycle} or null. */
function componentGraph(text, locants, asPrefix, retained) {
  const carbocycle = Object.keys(CARBOCYCLE_PREFIXES).find(size => CARBOCYCLE_PREFIXES[size] === text);
  if (asPrefix && carbocycle) {
    if (locants) return null;
    const size = +carbocycle;
    return ring(Array(size).fill('C'), true);
  }
  const stems = asPrefix ? stemOfPrefix(text) : [text];
  for (const stem of stems) {
    const elements = readHeteromonocycleComponent(stem, locants);
    if (elements) return ring(elements, false);
  }
  // Retained names and benzo names.
  const names = [];
  if (asPrefix) {
    for (const [name, prefix] of Object.entries(RETAINED_POLYCYCLE_PREFIXES))
      if (prefix === text) names.push(name);
    names.push(text.replace(/o$/, 'a'), text.replace(/olo$/, 'ol'), text);
  } else names.push(text);
  for (const candidate of names) {
    const benzo = /^benz(o?)(.+)$/.exec(candidate);
    const tries = [];
    if (benzo && locants) {
      for (const stem of asPrefix ? stemOfPrefix(benzo[2]) : [benzo[2]])
        tries.push(locants.join(',') + '-benz' + benzo[1] + stem, locants.join(',') + '-benz' + stem);
    } else if (locants) tries.push(locants.join(',') + '-' + candidate);
    else tries.push(candidate);
    for (const name of tries) {
      const template = retained.templateNamed(name);
      if (
        template &&
        (!asPrefix ||
          retainedPrefix(template.name) === (locants && !benzo ? '[' + locants.join(',') + ']' : '') + text ||
          benzo)
      )
        return {
          elements: template.elements,
          bonds: template.bonds,
          locants: template.locants,
          carbocycle: false
        };
    }
  }
  return null;
}
function ring(elements, carbocycle) {
  return {
    elements,
    bonds: elements.map((_, k) => [k, (k + 1) % elements.length]),
    locants: elements.map((_, k) => k + 1),
    carbocycle
  };
}
const READ_CACHE = new Map();
/* The ring system a polycyclic fusion name (internal spelling, without indicated hydrogen)
   describes, as polycyclicFusionName names it ({name, periphery, fusion}), or null. */
export function readPolycyclicFusionName(text, retained) {
  if (READ_CACHE.has(text)) return READ_CACHE.get(text);
  let found = null;
  for (const graph of polycyclicGraphs(text, retained)) {
    const named = polycyclicFusionName(graph.atoms, graph.neighbors, graph.elementOf, retained);
    if (named && named.name === text) {
      found = named;
      break;
    }
  }
  READ_CACHE.set(text, found);
  return found;
}
function* polycyclicGraphs(text, retained) {
  // Prefixes: [multiplier][[locants]]stem[descriptor], then the base: [[locants]]stem.
  const prefixes = [];
  let at = 0;
  const item = /(di|tri|tetra)?(?:\[(\d+(?:,\d+)*)\])?([a-z]+?)\[([^\]]+)\]/y;
  for (;;) {
    item.lastIndex = at;
    const match = item.exec(text);
    if (!match) break;
    prefixes.push(match);
    at = item.lastIndex;
  }
  const baseMatch = /^(?:\[(\d+(?:,\d+)*)\])?([a-z]+)$/.exec(text.slice(at));
  if (!prefixes.length || !baseMatch) return;
  const multiparent = /^(di|tri|tetra)(.+)$/.exec(baseMatch[2]);
  if (multiparent && prefixes.length === 1 && !prefixes[0][1]) {
    const graph = multiparentGraph(prefixes[0], multiparent, baseMatch[1], retained);
    if (graph) yield graph;
  }
  const base = componentGraph(
    baseMatch[2],
    baseMatch[1] ? baseMatch[1].split(',').map(Number) : null,
    false,
    retained
  );
  if (!base || base.carbocycle) return;
  // Build: the base atoms first, then each attached component.
  const elements = [...base.elements],
    bonds = base.bonds.map(pair => [...pair]),
    sides = base.locants.length;
  for (const match of prefixes) {
    const [, multiplier, locantText, stem, descriptorText] = match,
      count = multiplier ? { di: 2, tri: 3, tetra: 4 }[multiplier] : 1,
      groups = descriptorText.includes('-')
        ? descriptorText.split(':').map(group => {
            const [locs, letter] = group.split('-');
            return { letter, locants: locs.split(',').map(loc => readLocant(loc.replace(/[′″‴]/g, ''))) };
          })
        : descriptorText.split(',').map(letter => ({ letter, locants: null }));
    if (groups.length !== count) return;
    const component = componentGraph(
      stem,
      locantText ? locantText.split(',').map(Number) : null,
      true,
      retained
    );
    if (!component) return;
    for (const group of groups) {
      const side = LETTERS.indexOf(group.letter);
      if (side < 0 || side >= sides || !group.letter || group.letter.length !== 1) return;
      const baseAtoms = [side, (side + 1) % sides];
      let own;
      if (component.carbocycle) {
        if (group.locants) return;
        own = [0, 1];
      } else {
        if (!group.locants || group.locants.length !== 2) return;
        own = group.locants.map(loc => component.locants.indexOf(loc));
        if (own.includes(-1)) return;
      }
      const ids = component.elements.map((el, k) => {
        const shared = own.indexOf(k);
        if (shared >= 0) return el === elements[baseAtoms[shared]] ? baseAtoms[shared] : -1;
        elements.push(el);
        return elements.length - 1;
      });
      if (ids.includes(-1)) return;
      if (!component.bonds.some(([a, b]) => (a === own[0] && b === own[1]) || (a === own[1] && b === own[0])))
        return;
      for (const [a, b] of component.bonds)
        if (!(
          (ids[a] === baseAtoms[0] && ids[b] === baseAtoms[1]) ||
          (ids[a] === baseAtoms[1] && ids[b] === baseAtoms[0])
        ))
          bonds.push([ids[a], ids[b]]);
    }
  }
  const neighborSets = elements.map(() => new Set());
  for (const [a, b] of bonds) {
    neighborSets[a].add(b);
    neighborSets[b].add(a);
  }
  yield {
    atoms: elements.map((_, k) => k),
    neighbors: atom => [...neighborSets[atom]],
    elementOf: atom => elements[atom]
  };
}

/* A multiparent name: the interparent component (the prefix) with each parent fused at its
   locants, `[, , locants, stem, descriptor]` the prefix match. */
function multiparentGraph(prefix, [, multiplier, stem], baseLocants, retained) {
  const count = { di: 2, tri: 3, tetra: 4 }[multiplier],
    [, , interLocants, interStem, descriptorText] = prefix,
    inter = componentGraph(
      interStem,
      interLocants ? interLocants.split(',').map(Number) : null,
      true,
      retained
    ),
    parent = componentGraph(stem, baseLocants ? baseLocants.split(',').map(Number) : null, false, retained);
  if (!inter || !parent || parent.carbocycle) return null;
  const groups = descriptorText
    .split(':')
    .map(group => /^(\d+[a-z]?),(\d+[a-z]?)-([a-z])[′″‴]?$/.exec(group));
  if (groups.length !== count || groups.includes(null)) return null;
  const interLocantsOf = inter.carbocycle ? inter.elements.map((_, k) => k + 1) : inter.locants;
  const elements = [...inter.elements],
    bonds = inter.bonds.map(pair => [...pair]),
    sides = parent.locants.length;
  for (const [, l1, l2, letter] of groups) {
    const shared = [l1, l2].map(loc => interLocantsOf.indexOf(readLocant(loc))),
      side = LETTERS.indexOf(letter);
    if (shared.includes(-1) || side >= sides) return null;
    const own = [side, (side + 1) % sides],
      ids = parent.elements.map((el, k) => {
        const at = own.indexOf(k);
        if (at >= 0) return el === elements[shared[at]] ? shared[at] : -1;
        elements.push(el);
        return elements.length - 1;
      });
    if (ids.includes(-1)) return null;
    for (const [a, b] of parent.bonds)
      if (!(own.includes(a) && own.includes(b))) bonds.push([ids[a], ids[b]]);
  }
  const neighborSets = elements.map(() => new Set());
  for (const [a, b] of bonds) {
    neighborSets[a].add(b);
    neighborSets[b].add(a);
  }
  return {
    atoms: elements.map((_, k) => k),
    neighbors: atom => [...neighborSets[atom]],
    elementOf: atom => elements[atom]
  };
}
