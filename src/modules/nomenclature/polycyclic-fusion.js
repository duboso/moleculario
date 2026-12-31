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
  BASE_SENIORITY,
  FUSION_ELEMENTS,
  stemOfPrefix
} from './fusion-names.js';
import { numberFusedSystem } from './fusion-numbering.js';
/* Fusion names of ortho-fused and ortho- and peri-fused systems of three or more rings (P-25.3.1
   to P-25.3.5, P-25.3.8): a base component, the senior by P-25.3.2.4 among the monocycles
   ([n]annulenes as hydrocarbons), the systems with names of their own (retained, P-25.1.2) and the
   benzo names (P-25.3.5) the system contains, and attached components cited in alphabetical order
   as prefixes with their descriptors (dibenzo[b,d]furano, [1]benzofuro[2,3-b]piridina,
   9H-pirido[3,4-b]indol, benzo[a]tetraceno, dibenzo[a,e][8]anuleno), of first and higher order
   (P-25.3.4: pirido[1′′,2′′:1′,2′]imidazo[4′,5′:5,6]pirazino[2,3-b]fenazina). A component is fused
   to the one it is attached to along a path of bonds: one bond in ortho-fusion, two or more in
   peri-fusion, all the letters of the sides cited (P-25.3.1.3: nafto[2,1,8-def]quinolina,
   benzo[pqr]tetrafeno, dibenzo[cd,lm]perileno) and the locants of the fusion carbon atoms of the
   attached component left out (P-25.3.8.4). Hydrocarbon prefixes are cited with letters only
   (P-25.3.8.1). The numbering of the whole system, interior atoms included, comes from its
   orientation (fusion-numbering.js). Bridged fused systems (P-25.4) are not named here. The named
   templates come from fused-rings.js through `retained`: {templatesOf(size, bondCount),
   rowLength(template), isomorphisms(template, atoms, neighbors, elementOf), templateNamed(name),
   templateOf({name, periphery, interior, fusion})}. */

// P-25.0: a fusion name needs at least two rings of five or more members; smaller rings are
// components too (ciclopropa[de]antraceno, nafto[1,8a-b]azirina).
const MIN_RING = 3,
  MIN_FUSION_RINGS = 2,
  MIN_FUSION_RING = 5,
  // With a larger ring only the systems fusion-numbering.js can orient are named.
  MAX_SMALL_RING = 8,
  MAX_RING = LETTERS.length;
/* Whether a system of three or more fused rings of `ringSizes` with atoms of `elements` is within
   what these names provide; outside it, a system without a name here may have one. */
export const inPolycyclicFusionScope = (ringSizes, elements) =>
  elements.every(element => FUSION_ELEMENTS.includes(element)) &&
  ringSizes.every(size => size >= MIN_RING && size <= MAX_SMALL_RING) &&
  ringSizes.filter(size => size >= MIN_FUSION_RING).length >= MIN_FUSION_RINGS;
// P-25.3.2.2.3: prefixes of retained polycyclic components; others change a final "a" to "o" or
// add "o" after "ol" (quinolino, indolo, carbazolo), and keep a final "eno" (indeno, azuleno).
const RETAINED_POLYCYCLE_PREFIXES = Object.freeze({
  naftaleno: 'nafto',
  antraceno: 'antra',
  fenantreno: 'fenantro'
});
export function retainedPrefix(name) {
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
const MULTIPLIERS = { 2: 'di', 3: 'tri', 4: 'tetra' },
  COMPOUND_MULTIPLIERS = { 2: 'bis', 3: 'tris', 4: 'tetrakis' };
const PRIMES = ['', '′', '′′', '′′′'];

/* ---------------------------------------------------------------- structure → name */

/* The components a system may be split into: {rings (indices), atoms (Set), kind, numberings
   ([{atom, locant}]: the `peripheral` peripheral atoms of the component in ring order, then its
   interior ones), baseName, prefixName, rowLength}. */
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
        rowLength: 1,
        peripheral: ring.length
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
      rowLength: 1,
      peripheral: ring.length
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
      neighborsIn = new Map(
        atoms.map(atom => [
          atom,
          neighbors(atom).filter(other => inside.has(other) && bondsIn.has(key(atom, other)))
        ])
      ),
      subNeighbors = atom => neighborsIn.get(atom);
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
        rowLength: retained.rowLength(template),
        peripheral: template.peripheralCount
      });
    }
    if (!found && members.length === 2) unnamedPairs.push({ members, atoms, inside, subNeighbors });
  }
  for (const { members, atoms, inside, subNeighbors } of unnamedPairs) {
    // P-25.3.5: benzene and a heteromonocycle as a benzo name. It is no base component when the
    // benzene ring belongs to a component with a name of its own (P-25.3.5.4: nafto[2,1-b]furano,
    // not benzo[e][1]benzofurano) or the heterocycle has two benzo rings (dibenzo[b,d]pirano); as
    // an attached component it is (2H,9H-bis([1,3]benzodioxolo)[4,5,6-cd:5′,6′-f]indol).
    const named = bicyclicFusionName(atoms, subNeighbors, elementOf);
    if (!named?.benzo) continue;
    const [benzene, heterocycle] = [...members].sort(
      (a, b) =>
        rings[a].filter(atom => elementOf(atom) !== 'C').length -
        rings[b].filter(atom => elementOf(atom) !== 'C').length
    );
    // An isolated benzene ring: in no component with a name of its own apart from the heterocycle.
    const isBenzo = r =>
        rings[r].length === 6 &&
        rings[r].every(atom => elementOf(atom) === 'C') &&
        !components.some(c => c.kind === 'retained' && c.rings.includes(r) && !c.rings.includes(heterocycle)),
      isolated = isBenzo(benzene),
      asBase = isolated && adjacent(heterocycle).filter(isBenzo).length === 1;
    const template = retained.templateOf(named);
    components.push({
      rings: members,
      atoms: inside,
      kind: 'benzo',
      numberings: retained
        .isomorphisms(template, atoms, subNeighbors, elementOf)
        .map(image => image.map((atom, k) => ({ atom, locant: template.locants[k] }))),
      baseName: asBase ? benzoBase(named.benzo) : null,
      // One of several identical parents may have its heterocycle between two benzo rings
      // (benzo[1,2-b:4,5-b′]bis([1]benzotiofeno)).
      parentName: isolated ? benzoBase(named.benzo) : null,
      prefixName: benzoPrefix(named.benzo),
      rowLength: 2,
      peripheral: template.peripheralCount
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

/* P-25.3.4.2.1 (b)–(d): among the locations of the base component, the one with no attached
   component of higher order than first (cyclopenta[h]indeno[2,1-f]nafto[2,3-a]azuleno), then
   with the most first-order attached components, then second-order ones… (dibenzo[c,g]fenantreno,
   not nafto[2,1-c]fenantreno), then with the most identical attached components, multiplied
   (dinafto[1,2-c:2′,1′-m]piceno). As key criteria, lower first. */
function locationKey(attached) {
  const counts = [];
  let identical = 0;
  (function walk(nodes, order) {
    if (!nodes.length) return;
    counts[order] = (counts[order] || 0) + nodes.length;
    for (const group of citationGroups(nodes)) if (group.length > 1) identical += group.length;
    for (const node of nodes) walk(node.children, order + 1);
  })(attached, 0);
  return [[counts.length > 1 ? 1 : 0], counts.map(count => -count), [-identical]];
}
/* P-25.3.4.2.2: the ways to attach the rings `set`, fused to the component `parent`: a component
   fused to `parent` along one path of bonds, as senior as possible (P-25.3.2.4), then the rest of
   the rings attached to it in turn as higher-order components. A list of equally senior trees
   {component, path (the atoms it shares with `parent`), children}, empty when the rings cannot be
   attached so (a component fused to `parent` at two places, or rings fused to two components). */
function attachments(set, parent, system) {
  const { components, adjacent, rings, elementOf } = system,
    ranked = components
      .filter(c => c.rings.every(r => set.includes(r)))
      .map(c => ({ component: c, path: sharedPath(c, parent, system.ringBonds) }))
      .filter(item => item.path)
      .map(item => ({ ...item, key: baseKey(item.component, rings, elementOf) }))
      .sort((x, y) => compareNumberingKeys(x.key, y.key)),
    found = [];
  let foundKey = null;
  for (const { component, path, key } of ranked) {
    if (foundKey && compareNumberingKeys(key, foundKey) > 0) break;
    const rest = set.filter(r => !component.rings.includes(r));
    if (rest.some(r => adjacent(r).some(o => parent.rings.includes(o)))) continue;
    const options = connectedSets(rest, adjacent).map(subset => attachments(subset, component, system));
    if (options.some(list => !list.length)) continue;
    for (const children of combinations(options)) found.push({ component, path, children });
    foundKey = key;
  }
  return found;
}
/* P-25.3.1.3: the atoms two components share, as a path: one bond in ortho-fusion, two or more
   consecutive ones in peri-fusion (naphtho[2,1,8-def]quinoline); null when they share no bond or
   bonds that do not make one path. */
function sharedPath(component, parent, ringBonds) {
  const bondsOf = c => new Set(c.rings.flatMap(r => [...ringBonds[r]])),
    parentBonds = bondsOf(parent),
    shared = [...bondsOf(component)]
      .filter(bond => parentBonds.has(bond))
      .map(bond => bond.split(',').map(Number)),
    degree = new Map();
  for (const pair of shared) for (const atom of pair) degree.set(atom, (degree.get(atom) || 0) + 1);
  const ends = [...degree].filter(([, d]) => d === 1).map(([atom]) => atom);
  if (!shared.length || ends.length !== 2 || [...degree.values()].some(d => d > 2)) return null;
  const path = [ends[0]];
  for (;;) {
    const last = path.at(-1),
      next = shared
        .flatMap(([a, b]) => (a === last ? [b] : b === last ? [a] : []))
        .find(atom => !path.includes(atom));
    if (next === undefined) break;
    path.push(next);
  }
  return path.length === shared.length + 1 ? path : null;
}
/* The sides of a component, numbered by `numbering` (its first `peripheral` positions in ring
   order), that the path `atoms` runs along: {sides, atoms} with the path oriented in the direction
   of the lettering, or null when they are not consecutive peripheral sides with letters. */
function sidesAlong(numbering, peripheral, atoms) {
  const order = numbering.slice(0, peripheral).map(item => item.atom);
  for (const oriented of [atoms, [...atoms].reverse()]) {
    const sides = oriented.slice(0, -1).map(atom => order.indexOf(atom));
    if (sides.every((side, k) => side >= 0 && order[(side + 1) % peripheral] === oriented[k + 1]))
      return sides.every(side => side < LETTERS.length) ? { sides, atoms: oriented } : null;
  }
  return null;
}
/* P-25.3.8.4: in peri-fusion the locants of the fusion carbon atoms of a component (those with a
   letter or a superscript) are left out; in ortho-fusion both atoms are cited (naphtho[1,8a-b]azirine). */
const citedLocants = locants => (locants.length > 2 ? locants.filter(Number.isInteger) : locants);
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
   components attached to them make (furo[2′,3′:4,5]pirrolo before imidazo). Like a compound
   substituent prefix (P-14.5.2), a component with others attached is alphabetized at the first
   letter of its whole prefix, multipliers included (ciclopenta[b]dibenzo[3,4:6,7]ciclohepta[1,2-e]
   piridina); the multiplier of a group itself is not. */
function citationGroups(nodes) {
  const groups = new Map();
  for (const node of nodes)
    groups.set(spelledPrefix(node), [...(groups.get(spelledPrefix(node)) || []), node]);
  // P-25.3.4.2.3.4: prefixes that differ only in their heteroatom locants, lower locants first
  // (2H-[1,2]oxazolo[5,4-c][1,3]oxazolo[3,2-a]piridina).
  const heteroLocants = prefix =>
    [...prefix.matchAll(/\[([\d,]+)\]/g)].map(([, list]) => list.split(',').map(Number));
  return [...groups.entries()]
    .sort(
      ([x], [y]) =>
        alphabetic(x).localeCompare(alphabetic(y)) || compareNumberingKeys(heteroLocants(x), heteroLocants(y))
    )
    .map(([, members]) => members);
}
/* The prefix of a component with those attached to it, without descriptors. */
function spelledPrefix(node) {
  return (
    citationGroups(node.children)
      .map(group => (group.length > 1 ? MULTIPLIERS[group.length] : '') + spelledPrefix(group[0]))
      .join('') + node.component.prefixName
  );
}

/* P-25.3.4: the fusion name of a base and the trees of its attached components. The numberings of
   the base and of each component are those that give, by P-25.3.4.2.4, the lowest letters of the
   base (as a set, then in order of citation), then the lowest locants of the first-order
   components, then of the second-order ones, and so on (each as a set, then in order of
   citation), the locants of a component cited in the direction of the lettering, or of the
   locants, of the one it is fused to. Second-order locants are primed, third-order ones double
   primed (P-25.3.4.1.1: pirido[1′′,2′′:1′,2′]imidazo[4′,5′:5,6]pirazino[2,3-b]fenazina). {name, key}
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

  /* The descriptor parts of a node given the numberings chosen: {sides} for a first-order
     component (the sides of the base it is fused to, in the direction of the lettering),
     {parentLocants} for a higher-order one, and {own} (its locants, or null); null when the base
     sides are not consecutive peripheral sides with letters. */
  const locantIn = (numbering, atom) => numbering.find(item => item.atom === atom)?.locant;
  function describe(node, chosen) {
    const parent = parentOf.get(node),
      ownNumbering = citesOwnLocants(node) ? chosen.get(node) : null,
      own = atoms => ownNumbering && citedLocants(atoms.map(atom => locantIn(ownNumbering, atom))),
      orientations = [node.path, [...node.path].reverse()];
    if (!parent) {
      const along = sidesAlong(chosen.get(base), base.peripheral, node.path);
      return along && { sides: along.sides, own: own(along.atoms) };
    }
    const parentLocants = atoms => citedLocants(atoms.map(atom => locantIn(chosen.get(parent), atom))),
      [atoms] = orientations.sort((x, y) => compareNumberingKeys([parentLocants(x)], [parentLocants(y)]));
    return { parentLocants: parentLocants(atoms), own: own(atoms) };
  }
  // Identical components in the order they are written in, that of their letters or locants.
  const written = (nodes, parts) => {
    const list = cited.filter(node => nodes.includes(node)),
      place = node => [parts.get(node).sides ?? parts.get(node).parentLocants],
      sameGroup = (x, y) => parentOf.get(x) === parentOf.get(y) && spelledPrefix(x) === spelledPrefix(y);
    return list
      .map((node, k) => ({ node, first: list.findIndex(other => sameGroup(other, node)), k }))
      .sort((x, y) => x.first - y.first || compareNumberingKeys(place(x.node), place(y.node)) || x.k - y.k)
      .map(({ node }) => parts.get(node));
  };
  const levelKey = (nodes, parts) => {
    const inOrder = written(nodes, parts),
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
        const sides = written(
            nodes.filter(node => !parentOf.get(node)),
            parts
          ).flatMap(part => part.sides),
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
  return (
    name && {
      key,
      name: name + base.baseName,
      cited: () => {
        const cited = [];
        spellAttached(attached, parts, 0, { cited, at: 0 });
        cited.push({ spans: [[name.length, name.length + base.baseName.length]], atoms: base.atoms });
        return cited;
      }
    }
  );
}
/* The prefixes of the components fused to one component (at `order`, 0 for the base), each after
   the prefixes of those fused to it. `record`, when given, is {cited, at}: `cited` receives, for each
   component, {spans, atoms}, its name with multiplying prefix and descriptor (without those fused to it),
   the text beginning at `at`; identical components have the same spans. */
function spellAttached(nodes, parts, order, record = null) {
  let text = '';
  for (const group of citationGroups(nodes)) {
    const list = group.map(node => parts.get(node));
    let sets, separator;
    if (order === 0) {
      // The letters of one component are not separated (P-25.3.1.3: [def], benzo[pqr]); the
      // locants of identical components are primed one more each (P-25.3.6.1).
      const letters = part => part.sides.map(side => LETTERS[side]).join('');
      list.sort((x, y) => compareNumberingKeys([x.sides], [y.sides]));
      sets = list.map((part, k) => {
        const own = part.own && primed(part.own, k);
        return part.own && !own ? null : (own ? own + '-' : '') + letters(part);
      });
      separator = list[0].own ? ':' : ',';
    } else {
      // P-25.3.6.1: complete locant sets of identical higher-order components are separated by
      // semicolons, the own locants of each primed once more than those of the one before
      // (ditieno[2′,3′:3,4;2′′,3′′:6,7]ciclohepta[1,2-d]imidazol); abbreviated ones by colons.
      list.sort((x, y) => compareNumberingKeys([x.parentLocants], [y.parentLocants]));
      sets = list.map((part, k) => {
        const own = part.own && primed(part.own, order + k),
          parent = primed(part.parentLocants, order - 1);
        return part.own && !own ? null : parent && (own ? own + ':' : '') + parent;
      });
      separator = list[0].own ? ';' : ':';
    }
    if (sets.includes(null)) return null;
    const descriptor = sets.join(separator);
    // Each member with the components attached to it; identical ones spelled alike.
    const inner = group.map(node => spellAttached(node.children, parts, order + 1));
    if (inner.includes(null) || inner.some(text => text !== inner[0])) return null;
    const prefix = inner[0] + group[0].component.prefixName,
      start = text.length;
    // P-25.3.6.3: a composite component, or one whose name begins with locants, is multiplied
    // with bis, tris…, in parentheses (bis(pirimido[5′,4′:4,5]pirrolo), bis([1,3]benzodioxolo)).
    if (group.length === 1) text += prefix;
    else if (inner[0] || prefix.startsWith('[')) {
      if (!COMPOUND_MULTIPLIERS[group.length]) return null;
      text += COMPOUND_MULTIPLIERS[group.length] + '(' + prefix + ')';
    } else {
      if (!MULTIPLIERS[group.length]) return null;
      text += MULTIPLIERS[group.length] + prefix;
    }
    if (record) {
      const from = record.at + start,
        innerAt = record.at + text.indexOf(prefix, start),
        ownAt = innerAt + inner[0].length,
        end = record.at + text.length + descriptor.length + 2;
      for (const node of group) {
        spellAttached(node.children, parts, order + 1, { cited: record.cited, at: innerAt });
        record.cited.push({
          spans: inner[0]
            ? [
                [from, innerAt],
                [ownAt, end]
              ].filter(([a, b]) => b > a)
            : [[from, end]],
          atoms: node.component.atoms
        });
      }
    }
    text += '[' + descriptor + ']';
  }
  return text;
}
/* Locants with `count` primes, or null beyond three. */
function primed(locants, count) {
  return count < PRIMES.length ? locants.map(loc => citeLocant(loc) + PRIMES[count]).join(',') : null;
}
const alphabetic = prefix => prefix.replace(/\[[^\]]*\]/g, '');

/* P-25.3.4.1.1: two or more base components of the same seniority fused to one interparent
   component make a multiparent name, the base multiplied (benzo[1,2-b:4,5-c′]difurano): the
   letters of the parents as low as possible, then the interparent locants, the letters of the
   second parent primed, of the third double primed. A parent may be peri-fused, its sides cited
   together and the fusion carbons of the interparent left out as in any peri-fusion (P-25.3.8.4:
   antra[2,1,9-def:6,5,10-d′e′f′]di-isoquinolina). Benzo names are base components when the system has two
   of them ([1,3]diazeto[1,2-a:3,4-a′]bis([1,3]benzimidazol)), and otherwise give way to their
   heterocycle (P-25.3.5.3: benzo[1,2-b:4,5-c′]difurano). {name, key} or null. */
const multiparentName = (components, system) =>
  multiparentOf(
    components.flatMap(c => (c.parentName ? { ...c, baseName: c.parentName } : c.baseName ? c : [])),
    components,
    system
  ) ??
  multiparentOf(
    components.filter(c => c.baseName && c.kind !== 'benzo'),
    components,
    system
  );
function multiparentOf(parents, components, system) {
  const { rings, elementOf } = system,
    bases = parents
      .map(c => ({ component: c, key: baseKey(c, rings, elementOf) }))
      .sort((x, y) => compareNumberingKeys(x.key, y.key));
  if (!bases.length) return null;
  const top = bases[0],
    candidates = bases
      .filter(
        item =>
          compareNumberingKeys(
            item.key.slice(0, RING_AND_ATOM_CRITERIA),
            top.key.slice(0, RING_AND_ATOM_CRITERIA)
          ) === 0
      )
      .map(item => item.component)
      .filter(c => c.baseName === top.component.baseName);
  // The most parents that do not overlap, the rest of the rings one component (that may be
  // identical to them: furo[3,2-b:4,5-b′]difurano, P-25.3.7.1); then the lowest descriptor.
  let best = null;
  for (const set of disjointSets(candidates, system.ringBonds)) {
    const rest = rings.map((_, r) => r).filter(r => !set.some(p => p.rings.includes(r))),
      inter = components.find(c => c.rings.length === rest.length && rest.every(r => c.rings.includes(r))),
      named = inter && multiparentWith(set, inter, system);
    if (named && (!best || compareNumberingKeys(named.key, best.key) < 0)) best = named;
  }
  return best;
}
/* A multiparent base: difurano, di[7]anuleno; bis([1,2,5]oxadiazol) for a name that begins with
   locants (P-25.3.7.1). */
const multipliedName = (name, count) =>
  /^\[\d+(?:,\d+)*\](?!anuleno)/.test(name)
    ? COMPOUND_MULTIPLIERS[count] + '(' + name + ')'
    : MULTIPLIERS[count] + name;
/* The sets of two to four of `components` that share no bond: the parents of a multiparent name
   are fused to the interparent component, not to one another (P-25.3.7.1); they may meet at an atom of
   it (ciclopenta[1,2-b:5,1-b′]difurano). */
function disjointSets(components, ringBonds) {
  const sets = [];
  (function grow(set, from) {
    if (set.length >= 2) sets.push(set);
    if (set.length === 4) return;
    for (let k = from; k < components.length; k++)
      if (!set.some(c => sharesBond(c, components[k]))) grow([...set, components[k]], k + 1);
  })([], 0);
  function sharesBond(a, b) {
    return a.rings.some(r =>
      b.rings.some(o => r === o || [...ringBonds[r]].some(bond => ringBonds[o].has(bond)))
    );
  }
  return sets;
}
/* The multiparent name of the `parents` fused to `inter`: {name, key}, the key beginning with the
   number of parents (more first), or null. */
function multiparentWith(parents, inter, { ringBonds }) {
  const paths = parents.map(parent => sharedPath(inter, parent, ringBonds));
  if (paths.includes(null)) return null;
  // An [n]annulene parent has no letters (P-25.3.8.1: benzo[1,2:4,5]di[7]anuleno).
  const parentIsAnnulene = parents[0].kind === 'carbocycle',
    locantIn = (numbering, atom) => numbering.find(item => item.atom === atom).locant,
    sortedNumbers = list => [...list].sort((x, y) => x - y);
  let best = null;
  for (const own of inter.numberings) {
    // Each parent in the numbering that gives it the lowest letters, then interparent locants.
    const parts = parents.map((parent, p) => {
      let chosen = null;
      for (const numbering of parent.numberings) {
        const along = sidesAlong(numbering, parent.peripheral, paths[p]);
        if (!along) continue;
        const locants = citedLocants(along.atoms.map(atom => locantIn(own, atom))),
          partKey = [sortedNumbers(along.sides), sortedNumbers(locants), locants];
        if (!chosen || compareNumberingKeys(partKey, chosen.key) < 0)
          chosen = { sides: along.sides, locants, key: partKey };
      }
      return chosen;
    });
    if (parts.includes(null)) continue;
    // P-25.3.4.2.4: the lowest letters as a set, then in order of citation (fenantro[4,5-bcd:1,2-c′]
    // difurano), then the lowest interparent locants.
    parts.sort(
      (x, y) =>
        compareNumberingKeys([x.sides], [y.sides]) ||
        compareNumberingKeys([sortedNumbers(x.locants), x.locants], [sortedNumbers(y.locants), y.locants])
    );
    const key = [
      [-parents.length],
      sortedNumbers(parts.flatMap(part => part.sides)),
      parts.flatMap(part => part.sides),
      parts.flatMap(part => sortedNumbers(part.locants)),
      parts.flatMap(part => part.locants)
    ];
    if (best && compareNumberingKeys(key, best.key) >= 0) continue;
    const descriptor = parts
      .map(
        (part, k) =>
          part.locants.map(citeLocant).join(',') +
          (parentIsAnnulene ? '' : '-' + part.sides.map(side => LETTERS[side] + PRIMES[k]).join(''))
      )
      .join(':');
    const prefix = inter.prefixName + '[' + descriptor + ']',
      name = prefix + multipliedName(parents[0].baseName, parents.length);
    best = {
      key,
      name,
      cited: () => [
        { spans: [[0, prefix.length]], atoms: inter.atoms },
        { spans: [[prefix.length, name.length]], atoms: parents.flatMap(parent => [...parent.atoms]) }
      ]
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

/* The fusion name of a system of three or more ortho- or ortho- and peri-fused rings: {name,
   periphery, interior, fusion} as in fused-rings.js, or null. */
export function polycyclicFusionName(atoms, neighbors, elementOf, retained) {
  if (atoms.some(atom => !FUSION_ELEMENTS.includes(elementOf(atom)))) return null;
  const numbered = numberFusedSystem(atoms, neighbors, elementOf, { peri: true });
  if (!numbered || numbered.rings.length < 3) return null;
  const { rings, positions, peripheralCount, fusionBonds } = numbered;
  if (
    rings.some(ring => ring.length < MIN_RING || ring.length > MAX_RING) ||
    rings.filter(ring => ring.length >= MIN_FUSION_RING).length < MIN_FUSION_RINGS
  )
    return null;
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
  const system = { components, ringBonds, adjacent, rings, elementOf };
  let named = multiparentName(components, system);
  let namedRank = null;
  for (const { component: base, key: baseRank } of named ? [] : bases) {
    // A base the other rings cannot be attached to, as two of them fused to it are fused to each other
    // too, leaves the place to the next one (strychnine: quinoline, not carbazole).
    if (namedRank && compareNumberingKeys(baseRank, namedRank) > 0) break;
    const rest = rings.map((_, r) => r).filter(r => !base.rings.includes(r)),
      options = connectedSets(rest, adjacent).map(set => attachments(set, base, system));
    // At one location the attached components are chosen by P-25.3.4.2.2 (the senior ones, then
    // the lowest letters and locants); the locations, by P-25.3.4.2.1 first.
    let atLocation = null;
    for (const attached of combinations(options)) {
      const result = nameWithBase(base, attached);
      if (result && (!atLocation || compareNumberingKeys(result.key, atLocation.key) < 0))
        atLocation = { ...result, location: locationKey(attached) };
    }
    if (
      atLocation &&
      (!named ||
        compareNumberingKeys([...atLocation.location, ...atLocation.key], [...named.location, ...named.key]) <
          0)
    )
      named = atLocation;
    if (named) namedRank = baseRank;
  }
  if (!named) return null;
  const locantOf = atom => positions.find(item => item.atom === atom).locant,
    written = list =>
      list
        .map(({ atom, locant }) => (elementOf(atom) === 'C' ? '' : elementOf(atom)) + citeLocant(locant))
        .join(' ');
  return {
    name: named.name,
    periphery: written(positions.slice(0, peripheralCount)),
    interior: written(positions.slice(peripheralCount)),
    fusion: fusionBonds
      .map(([a, b]) => [a, b].map(locantOf).sort((x, y) => x - y))
      // A peripheral bond between two fusion atoms is not a fusion bond of the template.
      .map(pair => pair.map(citeLocant).join('-'))
      .join(' '),
    components: () => citedComponents(named.cited(), positions)
  };
}
/* The components as fused-rings.js has them, identical ones, cited together, as one. */
function citedComponents(cited, positions) {
  const bySpans = new Map();
  for (const { spans, atoms } of cited) {
    const place = spans.join(';'),
      known = bySpans.get(place) ?? { spans, positions: new Set() };
    for (const atom of atoms) known.positions.add(positions.findIndex(item => item.atom === atom));
    bySpans.set(place, known);
  }
  return [...bySpans.values()].map(item => ({ spans: item.spans, positions: [...item.positions] }));
}

/* ---------------------------------------------------------------- name → structure */

/* The component a prefix or base name stands for: {elements, bonds (pairs), locants (per atom:
   the `peripheral` peripheral ones in ring order, then the interior ones), peripheral, carbocycle}
   or null. */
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
          peripheral: template.peripheralCount,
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
    peripheral: elements.length,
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
  // Prefixes: [multiplier][[locants]]stem[descriptor], or bis(<component with the prefixes
  // attached to it>)[descriptor] (P-25.3.6.3); then the base: [[locants]]stem.
  const prefixes = [];
  let at = 0;
  for (;;) {
    PREFIX_ITEM.lastIndex = at;
    const match = PREFIX_ITEM.exec(text);
    if (match) {
      prefixes.push(match);
      at = PREFIX_ITEM.lastIndex;
      continue;
    }
    COMPOUND_ITEM.lastIndex = at;
    const compound = COMPOUND_ITEM.exec(text),
      expanded = compound && expandCompoundPrefix(compound);
    if (!expanded) break;
    prefixes.push(...expanded);
    at = COMPOUND_ITEM.lastIndex;
  }
  if (!prefixes.length) return;
  // A multiparent base (P-25.3.7.1): difurano, di[7]anuleno, bis([1,2,5]oxadiazol).
  const baseText = text.slice(at),
    multiplied = /^(bis|tris|tetrakis)\((.+)\)$/.exec(baseText) ?? /^(di|tri|tetra)(.+)$/.exec(baseText),
    parentSpec = multiplied && baseComponent(multiplied[2]);
  if (parentSpec && prefixes.length === 1 && !prefixes[0][1])
    yield* multiparentGraphs(prefixes[0], MULTIPLIER_COUNTS[multiplied[1]], parentSpec, retained);
  const baseSpec = baseComponent(baseText);
  if (!baseSpec) return;
  const base = componentGraph(baseSpec.stem, baseSpec.locants, false, retained),
    parsed = prefixes.map(readPrefix);
  if (!base || parsed.includes(null)) return;
  const components = parsed.map(({ stem, locantText }) =>
    componentGraph(stem, locantText ? locantText.split(',').map(Number) : null, true, retained)
  );
  if (components.includes(null)) return;
  yield* fusedGraphs(base, parsed, components);
}

/* Every structure a base and its parsed prefixes may stand for. The base atoms come first, then the
   attached components from the base outward, each fused to the component cited after it of one
   order lower (P-25.3.4.2.3); a component is fused along a path of bonds, its atoms found from the
   locants cited (P-25.3.8.4 leaves fusion carbon atoms out in peri-fusion). */
function* fusedGraphs(base, parsed, components) {
  // The groups to fuse, in building order: [prefix index, group].
  const steps = [];
  for (let p = parsed.length - 1; p >= 0; p--) for (const group of parsed[p].groups) steps.push([p, group]);
  const start = {
    elements: [...base.elements],
    bonds: new Set(base.bonds.map(([a, b]) => key(a, b))),
    placed: []
  };
  yield* fuseFrom(0, start);

  function* fuseFrom(step, state) {
    if (step === steps.length) {
      yield graphOf(state);
      return;
    }
    const [p, group] = steps[step],
      { order, groups } = parsed[p],
      component = components[p];
    // Only a monocyclic hydrocarbon leaves its own locants out (P-25.3.8.1).
    if (!group.own && !component.carbocycle) return;
    for (const { own, target } of fusionPlaces(p, group, component, state)) {
      const fused = fuse(state, component, own, target);
      if (!fused) continue;
      const last = step + 1 === steps.length || steps[step + 1][0] !== p;
      // The atoms of each component placed, by position (a multiplied one has none attached).
      if (last) fused.state.placed[p] = groups.length === 1 && { order, component, ids: fused.ids };
      yield* fuseFrom(step + 1, fused.state);
    }
  }
  /* The ways to fuse a group: {own (positions of the component), target (atoms)}, paths alike. */
  function* fusionPlaces(p, group, component, state) {
    const { order } = parsed[p];
    if (order === 1) {
      const sides = [...group.letters].map(letter => LETTERS.indexOf(letter)),
        size = base.peripheral;
      if (sides.some((side, k) => side < 0 || side >= size || (k && side !== (sides[k - 1] + 1) % size)))
        return;
      const target = [...sides, (sides.at(-1) + 1) % size];
      for (const own of componentPaths(component, group.own, sides.length)) yield { own, target };
      return;
    }
    const parent = state.placed.find((entry, q) => q > p && entry?.order === order - 1);
    if (!parent) return;
    const longest = Math.max(group.own?.length ?? 0, group.parentLocants.length);
    for (
      let bondCount = longest - 1;
      bondCount < Math.min(component.elements.length, parent.component.elements.length);
      bondCount++
    )
      for (const path of componentPaths(parent.component, group.parentLocants, bondCount))
        for (const own of componentPaths(component, group.own, bondCount))
          yield { own, target: path.map(position => parent.ids[position]) };
  }
}
/* The paths of `bondCount` bonds of a component whose cited locants are `cited` (P-25.3.8.4), as
   lists of positions; a monocyclic hydrocarbon citing none takes any of its paths, all alike. */
function componentPaths(component, cited, bondCount) {
  if (!cited)
    return bondCount < component.elements.length ? [Array.from({ length: bondCount + 1 }, (_, k) => k)] : [];
  const neighbors = component.elements.map(() => []);
  for (const [a, b] of component.bonds) {
    neighbors[a].push(b);
    neighbors[b].push(a);
  }
  const found = [],
    walk = path => {
      if (path.length === bondCount + 1) {
        const locants = citedLocants(path.map(position => component.locants[position]));
        if (locants.length === cited.length && locants.every((loc, k) => loc === cited[k])) found.push(path);
        return;
      }
      for (const next of neighbors[path.at(-1)]) if (!path.includes(next)) walk([...path, next]);
    };
  component.elements.forEach((_, position) => walk([position]));
  return found;
}
/* `component` fused by its positions `own` to the atoms `target` (a path of the structure built so
   far): {state, ids (the atom of each position)} or null. */
function fuse(state, component, own, target) {
  if (
    own.length !== target.length ||
    target.some((atom, k) => k && !state.bonds.has(key(target[k - 1], atom)))
  )
    return null;
  const elements = [...state.elements],
    bonds = new Set(state.bonds),
    ids = component.elements.map((el, k) => {
      const shared = own.indexOf(k);
      if (shared >= 0) return el === elements[target[shared]] ? target[shared] : -1;
      elements.push(el);
      return elements.length - 1;
    });
  if (ids.includes(-1)) return null;
  for (const [a, b] of component.bonds) bonds.add(key(ids[a], ids[b]));
  return { state: { elements, bonds, placed: [...state.placed] }, ids };
}
function graphOf({ elements, bonds }) {
  const neighborSets = elements.map(() => new Set());
  for (const bond of bonds) {
    const [a, b] = bond.split(',').map(Number);
    neighborSets[a].add(b);
    neighborSets[b].add(a);
  }
  return {
    atoms: elements.map((_, k) => k),
    neighbors: atom => [...neighborSets[atom]],
    elementOf: atom => elements[atom]
  };
}

// Not the "di[7]" of di[7]anuleno.
const PREFIX_ITEM = /(di|tri|tetra)?(?:\[(\d+(?:,\d+)*)\])?([a-z]+?)\[([^\]]+)\](?!anuleno)/y,
  COMPOUND_ITEM = /(bis|tris|tetrakis)\(((?:[^()])+)\)\[([^\]]+)\]/y;
/* P-25.3.6.3: bis(X)[descriptor], X a component with the components attached to it, as the
   prefix matches it stands for: X's attached prefixes and its component once per descriptor set,
   each copy fused at its own set (the copies of the attached prefixes are found in building from
   the nearest component after them). Null when X is not such a chain. */
function expandCompoundPrefix([, multiplier, inner, descriptor]) {
  const count = MULTIPLIER_COUNTS[multiplier],
    attached = [];
  let at = 0;
  for (;;) {
    PREFIX_ITEM.lastIndex = at;
    const match = PREFIX_ITEM.exec(inner);
    if (!match) break;
    attached.push(match);
    at = PREFIX_ITEM.lastIndex;
  }
  const component = /^(?:\[(\d+(?:,\d+)*)\])?([a-z]+)$/.exec(inner.slice(at)),
    // Letters only are separated by commas, complete sets by colons or semicolons (P-25.3.6.1).
    sets = /^[a-z,]+$/.test(descriptor) ? descriptor.split(',') : descriptor.split(/[:;]/);
  if (!component || sets.length !== count) return null;
  // Each copy: its attached prefixes, then the component with one descriptor set, unprimed as
  // the first set is (the primes of the other sets only tell them apart, P-25.3.6.1).
  const unprimed = set => set.replace(/′/g, '');
  return sets.flatMap(set => [...attached, [null, undefined, component[1], component[2], unprimed(set)]]);
}
/* A prefix of a fusion name, `[, multiplier, locants, stem, descriptor]`, as {order, stem,
   locantText, groups}: one group per component it stands for, each {letters, own} for a
   first-order component ([2,3-b], [b], [2,1,8-def], [pqr]) and {own, parentLocants} for a
   higher-order one ([4′,5′:5,6], [4,5]), `own` its own locants or null (P-25.3.8.1). The order
   follows from the primes: own locants carry one less than the order, those of the component fused
   to one less than that. */
function readPrefix([, multiplier, locantText, stem, descriptor]) {
  const count = multiplier ? { di: 2, tri: 3, tetra: 4 }[multiplier] : 1,
    locantList = text => {
      const items = text.split(',').map(item => /^(\d+[a-z]?)(′*)$/.exec(item));
      if (items.length < 2 || items.includes(null)) return null;
      return {
        locants: items.map(item => readLocant(item[1])),
        primes: new Set(items.map(item => item[2].length))
      };
    };
  let order, groups;
  if (/^[a-z]+(?:,[a-z]+)*$/.test(descriptor)) {
    order = 1;
    groups = descriptor.split(',').map(letters => ({ letters, own: null }));
  } else if (descriptor.includes('-')) {
    order = 1;
    groups = descriptor.split(':').map(group => {
      const [locs, letters] = group.split('-'),
        list = locantList(locs);
      return (
        list &&
        /^[a-z]+$/.test(letters) &&
        list.locants.length <= letters.length + 1 && { letters, own: list.locants }
      );
    });
  } else if (descriptor.includes(';')) {
    // P-25.3.6.1: identical higher-order components, the own locants of each primed once more.
    const sets = descriptor.split(';').map(set => set.split(':').map(locantList)),
      primesOf = list => (list?.primes.size === 1 ? [...list.primes][0] : NaN);
    if (sets.some(set => set.length !== 2)) return null;
    const parentPrimes = primesOf(sets[0][1]);
    if (
      sets.some(
        ([own, parent], k) => primesOf(parent) !== parentPrimes || primesOf(own) !== parentPrimes + 1 + k
      )
    )
      return null;
    order = parentPrimes + 2;
    groups = sets.map(([own, parent]) => ({ own: own.locants, parentLocants: parent.locants }));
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
  if (groups.length !== count || groups.includes(null)) return null;
  return { order, stem, locantText, groups };
}

/* The base component of a fusion name, [locants]stem or [n]anuleno: {stem, locants} or null. */
function baseComponent(text) {
  const match = /^(?:\[(\d+(?:,\d+)*)\])?([a-z]+)$/.exec(text);
  if (!match) return null;
  const [, locantText, stem] = match,
    annulene = stem === 'anuleno' && locantText && !locantText.includes(',');
  if (annulene) return { stem: '[' + locantText + ']anuleno', locants: null };
  return { stem, locants: locantText ? locantText.split(',').map(Number) : null };
}
/* A multiparent name: the interparent component (the prefix) with each parent fused along its
   sides, `[, , locants, stem, descriptor]` the prefix match; the k-th set of letters carries k − 1
   primes. The interparent locants are those of a path, its peri-fusion carbons left out
   (antra[2,1,9-def:…]: 2, 1, 9a, 9); an [n]annulene parent has no letters (P-25.3.8.1:
   benzo[1,2:4,5]di[7]anuleno). Every structure the descriptor admits. */
function* multiparentGraphs(prefix, count, parentSpec, retained) {
  const [, , interLocants, interStem, descriptorText] = prefix,
    inter = componentGraph(
      interStem,
      interLocants ? interLocants.split(',').map(Number) : null,
      true,
      retained
    ),
    parent = componentGraph(parentSpec.stem, parentSpec.locants, false, retained);
  if (!inter || !parent) return;
  const located = inter.carbocycle ? { ...inter, locants: inter.elements.map((_, k) => k + 1) } : inter,
    groups = descriptorText.split(':').map((group, k) => {
      const match = /^([^-]+?)(?:-((?:[a-z]′*)+))?$/.exec(group),
        locants = match?.[1].split(',').map(readLocant),
        letters = match?.[2] ? [...match[2].matchAll(/([a-z])(′*)/g)] : null;
      if (!match || locants.some(Number.isNaN) || !letters !== Boolean(parent.carbocycle)) return null;
      if (letters?.some(([, , primes]) => primes !== PRIMES[k])) return null;
      // Consecutive sides of the parent, the next position closing the path.
      const sides = letters ? letters.map(([, letter]) => LETTERS.indexOf(letter)) : [0],
        size = parent.peripheral;
      if (sides.some((side, j) => side >= size || (j && side !== (sides[j - 1] + 1) % size))) return null;
      return { locants, own: [...sides, (sides.at(-1) + 1) % size] };
    });
  if (groups.length !== count || groups.includes(null)) return;
  function* place(state, k) {
    if (k === groups.length) {
      yield graphOf(state);
      return;
    }
    const { locants, own } = groups[k];
    for (const path of componentPaths(located, locants, own.length - 1)) {
      const fused = fuse(state, parent, own, path);
      if (fused) yield* place(fused.state, k + 1);
    }
  }
  yield* place(
    {
      elements: [...inter.elements],
      bonds: new Set(inter.bonds.map(([a, b]) => key(a, b))),
      placed: []
    },
    0
  );
}
const MULTIPLIER_COUNTS = { di: 2, tri: 3, tetra: 4, bis: 2, tris: 3, tetrakis: 4 };
