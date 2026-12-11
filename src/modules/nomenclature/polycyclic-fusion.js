import { citeLocant, readLocant } from './lexicon.js';
import { compareNumberingKeys } from './locants.js';
import {
  componentNumberings,
  HANTZSCH_ELEMENTS,
  heteromonocycleComponentName,
  readHeteromonocycleComponent
} from './heteromonocycles.js';
import {
  annuleneName,
  bicyclicFusionName,
  bracket,
  carbocyclePrefix,
  carbocyclePrefixSize,
  LETTERS,
  MIN_ANNULENE,
  prefixStem,
  stemOfPrefix
} from './fusion-names.js';
import { numberOrthoFusedSystem } from './fusion-numbering.js';
/* Fusion names of ortho-fused systems of three or more rings (P-25.3.1 to P-25.3.5): a base
   component, the senior by P-25.3.2.4 among the monocycles ([n]annulenes as hydrocarbons), the
   systems with names of their own (retained, P-25.1.2) and the benzo names (P-25.3.5) the system
   contains, and first-order attached components, each fused to the base by one bond, cited in
   alphabetical order as prefixes with their descriptors (dibenzo[b,d]furano,
   [1]benzofuro[2,3-b]piridina, 9H-pirido[3,4-b]indol, benzo[g]quinolina, furo[3,2-g][1]benzopirano,
   benzo[a]tetraceno, dibenzo[a,e][8]anuleno); hydrocarbon prefixes are cited with letters only
   (P-25.3.8.1). The numbering of the whole system comes from its
   orientation (fusion-numbering.js). Systems that need higher-order attached components
   (P-25.3.4.1.2), or bridges, are not named here. The named templates come from fused-rings.js
   through `retained`: {templatesOf(size, bondCount), rowLength(template),
   isomorphisms(template, atoms, neighbors, elementOf), templateNamed(name),
   templateOf({name, periphery, fusion})}. */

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
   ([{atom, locant}] in peripheral order), baseName, prefixName, rowLength}. */
function systemComponents(rings, adjacent, neighbors, elementOf, retained) {
  const components = [],
    ringSet = list => new Set(list.flatMap(r => rings[r]));
  // Monocycles.
  rings.forEach((ring, r) => {
    const elements = ring.map(elementOf),
      hetero = elements.some(el => el !== 'C');
    if (!hetero) {
      components.push({
        rings: [r],
        atoms: new Set(ring),
        kind: 'carbocycle',
        numberings: ringOrders(ring).map(order => order.map((atom, k) => ({ atom, locant: k + 1 }))),
        baseName: ring.length >= MIN_ANNULENE ? annuleneName(ring.length) : null,
        prefixName: carbocyclePrefix(ring.length),
        rowLength: 1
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
      prefixName: bracket(name.locants) + prefixStem(name.stem),
      rowLength: 1
    });
  });
  // Connected sets of rings with a name of their own; then, pairs of rings without one, as benzo
  // names (P-25.3.5), once every named set is known.
  const n = rings.length,
    unnamedPairs = [];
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
    for (const template of retained.templatesOf(atoms.length, bondsIn.size)) {
      const images = retained.isomorphisms(template, atoms, subNeighbors, elementOf);
      if (!images.length) continue;
      found = true;
      components.push({
        rings: members,
        atoms: inside,
        kind: 'retained',
        numberings: images.map(image => image.map((atom, k) => ({ atom, locant: template.locants[k] }))),
        baseName: retainedBase(template.name),
        prefixName: retainedPrefix(template.name),
        rowLength: retained.rowLength(template)
      });
    }
    if (!found && members.length === 2) unnamedPairs.push({ members, atoms, inside, subNeighbors });
  }
  for (const { members, atoms, inside, subNeighbors } of unnamedPairs) {
    // P-25.3.5: benzene and a heteromonocycle as a benzo name, unless the benzene ring belongs to
    // a component with a name of its own (P-25.3.5.4) or the heterocycle has two benzo rings
    // (dibenzo, P-25.3.5).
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
      components.some(
        c => c.kind === 'retained' && c.rings.includes(benzene) && !c.rings.includes(heterocycle)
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
      prefixName: benzoPrefix(named.benzo),
      rowLength: 2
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
/* P-25.3.2.4 (a)–(j): a key, lower for the senior base component; its first six entries are
   criteria (a)–(f), those of the component's rings and atoms. */
const RING_AND_ATOM_CRITERIA = 6;
function baseKey(component, rings, elementOf) {
  const hetero = [...component.atoms].map(elementOf).filter(el => el !== 'C'),
    sizes = component.rings.map(r => rings[r].length).sort((a, b) => b - a),
    numbering = component.numberings[0],
    // Fusion atoms of the component itself: in two of its rings.
    inRings = atom => component.rings.filter(r => rings[r].includes(atom)).length;
  return [
    [hetero.length ? Math.min(...hetero.map(el => BASE_SENIORITY.indexOf(el))) : BASE_SENIORITY.length],
    [-component.rings.length],
    sizes.map(size => -size),
    [-hetero.length],
    [-new Set(hetero).size],
    BASE_SENIORITY.map(el => -hetero.filter(e => e === el).length),
    [-component.rowLength],
    numbering.filter(item => elementOf(item.atom) !== 'C').map(item => item.locant),
    HANTZSCH_ELEMENTS.flatMap(el =>
      numbering.filter(item => elementOf(item.atom) === el).map(item => item.locant)
    ),
    numbering
      .filter(item => elementOf(item.atom) === 'C' && inRings(item.atom) > 1)
      .map(item => item.locant)
      .sort((a, b) => a - b)
  ];
}

/* P-25.3.4.2.2: the ways to attach the rings `set`, fused to the component `parent`: a component
   fused to `parent` by one bond, as senior as possible (P-25.3.2.4), then the rest of the rings
   attached to it in turn as higher-order components. A list of equally senior trees
   {component, bond (the atoms it shares with `parent`), children}, empty when the rings cannot be
   attached so (a component fused by more than one bond, or rings fused to two components: peri-
   fusion, not provided). */
function attachments(set, parent, system) {
  const { components, fusionBonds, adjacent, rings, elementOf } = system,
    sharedBonds = component =>
      fusionBonds.filter(pair => pair.every(atom => component.atoms.has(atom) && parent.atoms.has(atom))),
    ranked = components
      .filter(c => c.rings.every(r => set.includes(r)) && sharedBonds(c).length === 1)
      .map(c => ({ component: c, key: baseKey(c, rings, elementOf) }))
      .sort((x, y) => compareNumberingKeys(x.key, y.key)),
    found = [];
  let foundKey = null;
  for (const { component, key } of ranked) {
    if (foundKey && compareNumberingKeys(key, foundKey) > 0) break;
    const rest = set.filter(r => !component.rings.includes(r));
    if (rest.some(r => adjacent(r).some(o => parent.rings.includes(o)))) continue;
    const options = connectedSets(rest, adjacent).map(subset => attachments(subset, component, system));
    if (options.some(list => !list.length)) continue;
    for (const children of combinations(options))
      found.push({ component, bond: sharedBonds(component)[0], children });
    foundKey = key;
  }
  return found;
}
/* The connected sets of the rings `members`. */
function connectedSets(members, adjacent) {
  const sets = [];
  for (const r of members) {
    if (sets.some(set => set.includes(r))) continue;
    const set = [r];
    for (let i = 0; i < set.length; i++)
      for (const o of adjacent(set[i])) if (members.includes(o) && !set.includes(o)) set.push(o);
    sets.push(set);
  }
  return sets;
}
/* Every choice of one item from each list. */
function combinations(lists) {
  return lists.reduce((chosen, list) => chosen.flatMap(items => list.map(item => [...items, item])), [[]]);
}

/* A component cites its own locants unless it is a monocyclic hydrocarbon with nothing attached
   to it (P-25.3.8.1, P-25.3.8.2: benzo[a], ciclopenta[4,5]); one with attached components cites
   them (P-25.3.8.3: dibenzo[4,5:6,7]cicloocta[1,2-c]furano). */
const citesOwnLocants = node => node.component.kind !== 'carbocycle' || node.children.length > 0;
/* P-25.3.4.2.3: the prefixes of the components fused to one component, as groups of identical
   ones (multiplied: dibenzo, difuro), in alphabetical order of the prefixes they and the
   components attached to them make (furo[2′,3′:4,5]pirrolo before imidazo). */
function citationGroups(nodes) {
  const spelled = node => node.children.map(spelled).join('') + node.component.prefixName,
    groups = new Map();
  for (const node of nodes) groups.set(spelled(node), [...(groups.get(spelled(node)) || []), node]);
  return [...groups.entries()]
    .sort(([x], [y]) => alphabetic(x).localeCompare(alphabetic(y)))
    .map(([, members]) => members);
}

/* P-25.3.4: the fusion name of a base and the trees of its attached components. The numberings of
   the base and of each component are those that give, by P-25.3.4.2.4, the lowest letters of the
   base (as a set, then in order of citation), then the lowest locants of the first-order
   components, then of the second-order ones, and so on (each as a set, then in order of
   citation), the locants of a component cited in the direction of the lettering, or of the
   locants, of the one it is fused to. Second-order locants are primed, third-order ones double
   primed (P-25.3.4.1.1: pirido[1″,2″:1′,2′]imidazo[4′,5′:5,6]pirazino[2,3-b]fenazina). {name, key}
   or null. */
function nameWithBase(base, attached) {
  const levels = [];
  (function walk(nodes, order) {
    for (const node of nodes) {
      (levels[order] ??= []).push(node);
      walk(node.children, order + 1);
    }
  })(attached, 0);
  // The citation order of the components, outermost first within each group.
  const cited = [];
  (function cite(nodes) {
    for (const group of citationGroups(nodes))
      for (const node of group) {
        cite(node.children);
        cited.push(node);
      }
  })(attached);
  const parentOf = new Map();
  (function link(nodes, parent) {
    for (const node of nodes) {
      parentOf.set(node, parent);
      link(node.children, node);
    }
  })(attached, null);

  /* The descriptor parts of a node given the numberings chosen: {side} for a first-order
     component, {parentLocants} for a higher-order one, and {own} (its locants, or null). */
  const locantIn = (numbering, atom) => numbering.find(item => item.atom === atom)?.locant;
  function describe(node, chosen) {
    const parent = parentOf.get(node),
      [a, b] = node.bond,
      own = citesOwnLocants(node) ? chosen.get(node) : null;
    if (!parent) {
      const order = chosen.get(base).map(item => item.atom),
        size = order.length,
        i = order.indexOf(a),
        j = order.indexOf(b),
        side = (j - i + size) % size === 1 ? i : (i - j + size) % size === 1 ? j : -1;
      if (side < 0) return null;
      const pair = [order[side], order[(side + 1) % size]];
      return { side, own: own && pair.map(atom => locantIn(own, atom)) };
    }
    const pair = [a, b].sort((x, y) => locantIn(chosen.get(parent), x) - locantIn(chosen.get(parent), y));
    return {
      parentLocants: pair.map(atom => locantIn(chosen.get(parent), atom)),
      own: own && pair.map(atom => locantIn(own, atom))
    };
  }
  const levelKey = (nodes, parts) => {
    const inOrder = cited.filter(node => nodes.includes(node)).map(node => parts.get(node)),
      locants = part => [...(part.parentLocants || []), ...(part.own || [])];
    return [inOrder.flatMap(part => [...locants(part)].sort((x, y) => x - y)), inOrder.flatMap(locants)];
  };

  // Level by level, the numberings that give the lowest key so far.
  let states = base.numberings.map(numbering => ({
    chosen: new Map([[base, numbering]]),
    parts: new Map(),
    key: []
  }));
  for (const nodes of levels) {
    const next = [];
    let bestKey = null;
    for (const state of states)
      for (const numberings of combinations(
        nodes.map(node => (citesOwnLocants(node) ? node.component.numberings : [null]))
      )) {
        const chosen = new Map(state.chosen),
          parts = new Map(state.parts);
        nodes.forEach((node, k) => chosen.set(node, numberings[k]));
        let valid = true;
        for (const node of nodes) {
          const part = describe(node, chosen);
          if (!part) valid = false;
          parts.set(node, part);
        }
        if (!valid) continue;
        const sides = cited
            .filter(node => nodes.includes(node) && !parentOf.get(node))
            .map(node => parts.get(node).side),
          key = [
            ...state.key,
            ...(state.key.length ? [] : [[...sides].sort((x, y) => x - y), sides]),
            ...levelKey(nodes, parts)
          ],
          d = bestKey ? compareNumberingKeys(key, bestKey) : -1;
        if (d > 0) continue;
        if (d < 0) {
          next.length = 0;
          bestKey = key;
        }
        next.push({ chosen, parts, key });
      }
    states = next;
    if (!states.length) return null;
  }
  const [{ parts, key }] = states;
  const name = spellAttached(attached, parts, 0);
  return name && { key, name: name + base.baseName };
}
/* The prefixes of the components fused to one component (at `order`, 0 for the base), each after
   the prefixes of those fused to it. */
function spellAttached(nodes, parts, order) {
  let text = '';
  for (const group of citationGroups(nodes)) {
    const multiplier = group.length > 1 ? MULTIPLIERS[group.length] : '';
    if (multiplier === undefined) return null;
    // Identical components with components attached to them would be multiplied as bis(…).
    if (group.length > 1 && group[0].children.length) return null;
    const list = group.map(node => parts.get(node));
    let descriptor;
    if (order === 0) {
      list.sort((x, y) => x.side - y.side);
      descriptor = list[0].own
        ? list
            .map(
              (part, k) =>
                part.own.map(loc => citeLocant(loc) + PRIMES[k]).join(',') + '-' + LETTERS[part.side]
            )
            .join(':')
        : list.map(part => LETTERS[part.side]).join(',');
    } else {
      // Identical higher-order components citing their own locants are not provided.
      if (group.length > 1 && list[0].own) return null;
      list.sort((x, y) => compareNumberingKeys([x.parentLocants], [y.parentLocants]));
      descriptor = list
        .map(
          part =>
            (part.own ? part.own.map(loc => citeLocant(loc) + PRIMES[order]).join(',') + ':' : '') +
            part.parentLocants.map(loc => citeLocant(loc) + PRIMES[order - 1]).join(',')
        )
        .join(':');
    }
    const children = group.length === 1 ? spellAttached(group[0].children, parts, order + 1) : '';
    if (children === null) return null;
    text += children + multiplier + group[0].component.prefixName + '[' + descriptor + ']';
  }
  return text;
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
      .filter(
        item =>
          compareNumberingKeys(
            item.key.slice(0, RING_AND_ATOM_CRITERIA),
            top.key.slice(0, RING_AND_ATOM_CRITERIA)
          ) === 0
      )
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
  // The interparent numbered like any component; a hydrocarbon ring in any of its ring orders.
  const parentIsAnnulene = top.component.kind === 'carbocycle';
  let best = null;
  for (const own of inter.numberings) {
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
      .map(
        (part, k) =>
          part.locants.map(citeLocant).join(',') +
          (parentIsAnnulene ? '' : '-' + LETTERS[part.side] + PRIMES[k])
      )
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

/* The fusion name of a system of three or more ortho-fused rings: {name, periphery, fusion} as in
   fused-rings.js, or null. */
export function polycyclicFusionName(atoms, neighbors, elementOf, retained) {
  if (atoms.some(atom => !['C', 'N', 'O', 'S'].includes(elementOf(atom)))) return null;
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
  // P-25.3.4.2.1: the senior base component (several when identical ones lie at different places),
  // the other rings attached to it; a multiparent name first (P-25.3.4.1.1).
  let named = multiparentName(rings, components, fusionBonds, elementOf);
  const system = { components, fusionBonds, adjacent, rings, elementOf };
  for (const { component: base, key: baseRank } of named ? [] : bases) {
    if (compareNumberingKeys(baseRank, bases[0].key) > 0) break;
    const rest = rings.map((_, r) => r).filter(r => !base.rings.includes(r)),
      options = connectedSets(rest, adjacent).map(set => attachments(set, base, system));
    for (const attached of combinations(options)) {
      const result = nameWithBase(base, attached);
      if (result && (!named || compareNumberingKeys(result.key, named.key) < 0)) named = result;
    }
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
  const carbocycle = asPrefix ? carbocyclePrefixSize(text) : /^\[(\d+)\]anuleno$/.exec(text)?.[1];
  if (carbocycle) {
    if (locants || (!asPrefix && +carbocycle < MIN_ANNULENE)) return null;
    return ring(Array(+carbocycle).fill('C'), true);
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
  // The base: [locants]stem, or [n]anuleno; a multiparent base multiplied (difurano, di[7]anuleno).
  const baseMatch = /^((?:di|tri|tetra)(?=\[))?(?:\[(\d+(?:,\d+)*)\])?([a-z]+)$/.exec(text.slice(at));
  if (!prefixes.length || !baseMatch) return;
  const [, annuleneMultiplier, baseLocantText, baseStem] = baseMatch,
    annulene = baseStem === 'anuleno' && baseLocantText && !baseLocantText.includes(','),
    baseText = annulene ? '[' + baseLocantText + ']anuleno' : baseStem,
    baseLocants = annulene || !baseLocantText ? null : baseLocantText.split(',').map(Number);
  if (annuleneMultiplier && !annulene) return;
  const multiparent = annuleneMultiplier
    ? [annuleneMultiplier, baseText]
    : /^(di|tri|tetra)(.+)$/.exec(baseText)?.slice(1);
  if (multiparent && prefixes.length === 1 && !prefixes[0][1]) {
    const graph = multiparentGraph(prefixes[0], multiparent, baseLocants, retained);
    if (graph) yield graph;
  }
  if (annuleneMultiplier) return;
  const base = componentGraph(baseText, baseLocants, false, retained);
  if (!base) return;
  // Build: the base atoms first, then the attached components from the base outward, each fused to
  // the component cited after it of one order lower (P-25.3.4.2.3).
  const elements = [...base.elements],
    bonds = base.bonds.map(pair => [...pair]),
    sides = base.locants.length,
    parsed = prefixes.map(readPrefix);
  if (parsed.includes(null)) return;
  // `component` fused by its positions `own` to the atoms `target`, a bond: its atom ids or null.
  const bonded = ([a, b]) => bonds.some(([x, y]) => (x === a && y === b) || (x === b && y === a)),
    fuse = (component, own, target) => {
      if (own.includes(-1) || target.some(atom => !(atom >= 0)) || !bonded(target)) return null;
      if (!component.bonds.some(([a, b]) => (a === own[0] && b === own[1]) || (a === own[1] && b === own[0])))
        return null;
      const ids = component.elements.map((el, k) => {
        const shared = own.indexOf(k);
        if (shared >= 0) return el === elements[target[shared]] ? target[shared] : -1;
        elements.push(el);
        return elements.length - 1;
      });
      if (ids.includes(-1)) return null;
      for (const [a, b] of component.bonds)
        if (!(own.includes(a) && own.includes(b))) bonds.push([ids[a], ids[b]]);
      return ids;
    };
  // The atoms of each component placed, by its locants (a multiplied one has none attached).
  const placed = [];
  for (let p = parsed.length - 1; p >= 0; p--) {
    const { order, groups, stem, locantText } = parsed[p],
      component = componentGraph(stem, locantText ? locantText.split(',').map(Number) : null, true, retained);
    if (!component) return;
    const parentAt = placed.findIndex((entry, q) => q > p && entry?.order === order - 1),
      parent = order > 1 ? placed[parentAt] : null;
    if (order > 1 && !parent) return;
    let ids = null;
    for (const group of groups) {
      // Only a monocyclic hydrocarbon leaves its own locants out (P-25.3.8.1).
      if (!group.own && !component.carbocycle) return;
      const own = group.own ? group.own.map(loc => component.locants.indexOf(loc)) : [0, 1];
      let target;
      if (order === 1) {
        const side = LETTERS.indexOf(group.letter);
        if (side < 0 || side >= sides) return;
        target = [side, (side + 1) % sides];
      } else target = group.parentLocants.map(parent.atomOf);
      ids = fuse(component, own, target);
      if (!ids) return;
    }
    placed[p] = groups.length === 1 && {
      order,
      atomOf: loc => ids[component.locants.indexOf(loc)]
    };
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

/* A prefix of a fusion name, `[, multiplier, locants, stem, descriptor]`, as {order, stem,
   locantText, groups}: one group per component it stands for, each {letter, own} for a first-order
   component ([2,3-b], [b]) and {own, parentLocants} for a higher-order one ([4′,5′:5,6], [4,5]),
   `own` its own locants or null (P-25.3.8.1). The order follows from the primes: own locants
   carry one less than the order, those of the component fused to one less than that. */
function readPrefix([, multiplier, locantText, stem, descriptor]) {
  const count = multiplier ? { di: 2, tri: 3, tetra: 4 }[multiplier] : 1,
    locantList = text => {
      const items = text.split(',').map(item => /^(\d+[a-z]?)([′″‴]*)$/.exec(item));
      if (items.includes(null)) return null;
      return {
        locants: items.map(item => readLocant(item[1])),
        // ″ and ‴ stand for two and three primes.
        primes: new Set(items.map(item => [...item[2]].reduce((sum, mark) => sum + PRIMES.indexOf(mark), 0)))
      };
    };
  let order, groups;
  if (/^[a-z](?:,[a-z])*$/.test(descriptor)) {
    order = 1;
    groups = descriptor.split(',').map(letter => ({ letter, own: null }));
  } else if (descriptor.includes('-')) {
    order = 1;
    groups = descriptor.split(':').map(group => {
      const [locs, letter] = group.split('-'),
        list = locantList(locs);
      return list && /^[a-z]$/.test(letter) && { letter, own: list.locants };
    });
  } else {
    const parts = descriptor.split(':').map(locantList);
    if (parts.includes(null) || parts.some(part => part.primes.size !== 1)) return null;
    const primes = parts.map(part => [...part.primes][0]);
    if (parts.length === 2 && primes[0] === primes[1] + 1) {
      order = primes[1] + 2;
      groups = [{ own: parts[0].locants, parentLocants: parts[1].locants }];
    } else {
      if (primes.some(p => p !== primes[0])) return null;
      order = primes[0] + 2;
      groups = parts.map(part => ({ own: null, parentLocants: part.locants }));
    }
  }
  if (
    groups.length !== count ||
    groups.includes(null) ||
    groups.some(group => (group.own || [0, 0]).length !== 2)
  )
    return null;
  return { order, stem, locantText, groups };
}

/* A multiparent name: the interparent component (the prefix) with each parent fused at its
   locants, `[, , locants, stem, descriptor]` the prefix match; an [n]annulene parent has no
   letters (P-25.3.8.1: benzo[1,2:4,5]di[7]anuleno). */
function multiparentGraph(prefix, [multiplier, stem], baseLocants, retained) {
  const count = { di: 2, tri: 3, tetra: 4 }[multiplier],
    [, , interLocants, interStem, descriptorText] = prefix,
    inter = componentGraph(
      interStem,
      interLocants ? interLocants.split(',').map(Number) : null,
      true,
      retained
    ),
    parent = componentGraph(stem, baseLocants, false, retained);
  if (!inter || !parent) return null;
  const groups = descriptorText
    .split(':')
    .map(group => /^(\d+[a-z]?),(\d+[a-z]?)(?:-([a-z])[′″‴]?)?$/.exec(group));
  if (groups.length !== count || groups.some(group => !group || !group[3] !== parent.carbocycle)) return null;
  const interLocantsOf = inter.carbocycle ? inter.elements.map((_, k) => k + 1) : inter.locants;
  const elements = [...inter.elements],
    bonds = inter.bonds.map(pair => [...pair]),
    sides = parent.locants.length;
  for (const [, l1, l2, letter = 'a'] of groups) {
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
