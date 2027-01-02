import { permutations } from './permutations.js';
import { citeLocant } from './lexicon.js';
import { compareNumberingKeys } from './locants.js';
import { componentNumberings, HANTZSCH_ELEMENTS, heteromonocycleComponentName } from './heteromonocycles.js';
import {
  annuleneName,
  bicyclicFusionName,
  bracket,
  carbocyclePrefix,
  LETTERS,
  MIN_ANNULENE,
  prefixStem,
  BASE_SENIORITY,
  FUSION_ELEMENTS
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
export const RETAINED_POLYCYCLE_PREFIXES = Object.freeze({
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
export const PRIMES = ['', '′', '′′', '′′′'];
/* `word` after `text`: a name that begins with italic letters is joined by a hyphen (-s-indaceno). */
const joined = (text, word) => (text && /^a?s-/.test(word) ? '-' : '') + word;

/* ---------------------------------------------------------------- structure → name */

/* The components a system may be split into: {rings (indices), atoms (Set), kind, numberings
   ([{atom, locant}]: the `peripheral` peripheral atoms of the component in ring order, then its
   interior ones), baseName, prefixName, rowLength, benzo (the two rings of a benzo name: {benzene, heterocycle})}. */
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
      benzo: { benzene, heterocycle },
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
export const key = (a, b) => (a < b ? a + ',' + b : b + ',' + a);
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
const RING_AND_ATOM_CRITERIA = 6,
  HETEROATOM_AND_RINGS = 2;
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
   the rings attached to it in turn as higher-order components. Where the senior one leaves rings that cannot be
   attached, the next one of its kind takes its place (benzo[3,4]pentaleno[2,1,6,5-jklm]fluoreno, not by way of
   indene), but not one with fewer rings (P-25.5.2: 10-azaciclobuta[1,7]indeno[5,6-b]antraceno, its
   naphthalene not divided). A list of equally senior trees
   {component, path (the atoms it shares with `parent`), children, on (`parent`)}, empty when the rings cannot be
   attached so (a component fused to `parent` at two places, or rings fused to two components). */
function attachments(set, parent, system) {
  const { components, adjacent, rings, elementOf } = system,
    within = components.filter(c => c.rings.every(r => set.includes(r))),
    // P-25.3.5.4: a benzo name does not take its benzene ring from a component with a name of its own
    // (nafto[1,8-bc]furano).
    breaksRetained = ({ benzo }) =>
      benzo &&
      within.some(
        c => c.kind === 'retained' && c.rings.includes(benzo.benzene) && !c.rings.includes(benzo.heterocycle)
      ),
    ranked = within
      .filter(c => !breaksRetained(c))
      .map(c => ({ component: c, path: sharedPath(c, parent, system.ringBonds) }))
      .filter(item => item.path)
      .map(item => ({ ...item, key: baseKey(item.component, rings, elementOf) }))
      .sort((x, y) => compareNumberingKeys(x.key, y.key)),
    kind = ({ key }) => key.slice(0, HETEROATOM_AND_RINGS);
  let foundKey = null;
  const found = [];
  for (const item of ranked) {
    if (foundKey && compareNumberingKeys(item.key, foundKey) > 0) break;
    if (!system.lessSenior && compareNumberingKeys(kind(item), kind(ranked[0])) > 0) break;
    const { component, path } = item,
      rest = set.filter(r => !component.rings.includes(r));
    if (rest.some(r => adjacent(r).some(o => parent.rings.includes(o)))) continue;
    const options = connectedSets(rest, adjacent).map(subset => attachments(subset, component, system));
    if (options.some(list => !list.length)) continue;
    foundKey = item.key;
    for (const children of combinations(options)) found.push({ component, path, children, on: parent });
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
export const citedLocants = locants => (locants.length > 2 ? locants.filter(Number.isInteger) : locants);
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
   them (P-25.3.8.3: dibenzo[4,5:6,7]cicloocta[1,2-c]furano), and so does an interparent component. */
const citesOwnLocants = node =>
  Boolean(node.joins) || node.component.kind !== 'carbocycle' || node.children.length > 0;
/* P-25.3.4.2.3: the prefixes of the components fused to one component, as groups of identical
   ones (multiplied: dibenzo, difuro), in alphabetical order of the prefixes they and the
   components attached to them make (furo[2′,3′:4,5]pirrolo before imidazo). Like a compound
   substituent prefix (P-14.5.2), a component with others attached is alphabetized at the first
   letter of its whole prefix, multipliers included (ciclopenta[b]dibenzo[3,4:6,7]ciclohepta[1,2-e]
   piridina); the multiplier of a group itself is not. An interparent component comes last, next to the
   parents (P-25.3.7.2). */
function citationGroups(nodes) {
  const groups = new Map();
  for (const node of nodes.filter(node => !node.joins))
    groups.set(spelledPrefix(node), [...(groups.get(spelledPrefix(node)) || []), node]);
  // P-25.3.4.2.3.4: prefixes that differ only in their heteroatom locants, lower locants first
  // (2H-[1,2]oxazolo[5,4-c][1,3]oxazolo[3,2-a]piridina).
  const heteroLocants = prefix =>
    [...prefix.matchAll(/\[([\d,]+)\]/g)].map(([, list]) => list.split(',').map(Number));
  const inOrder = [...groups.entries()]
    .sort(
      ([x], [y]) =>
        withoutItalics(x).localeCompare(withoutItalics(y)) ||
        alphabetic(x).localeCompare(alphabetic(y)) ||
        compareNumberingKeys(heteroLocants(x), heteroLocants(y))
    )
    .map(([, members]) => members);
  return [...inOrder, ...nodes.filter(node => node.joins).map(node => [node])];
}
/* The prefix of a component with those attached to it, without descriptors. */
function spelledPrefix(node) {
  return (
    citationGroups(node.children)
      .map(group => (group.length > 1 ? MULTIPLIERS[group.length] : '') + spelledPrefix(group[0]))
      .join('') + node.component.prefixName
  );
}

/* P-25.3.4: the fusion name of `parents`, one base component or the several of a multiparent name (P-25.3.7), and the
   trees of the components attached to them (see `attachments`). With several parents one of the trees is the
   interparent component, {component, joins ([{on, path}], one for each parent), children}. The numberings of the
   parents and of each component are those that give, by P-25.3.4.2.4, the lowest letters of the parents
   (as a set, then in order of citation), then the lowest locants of the first-order
   components, then of the second-order ones, and so on (each as a set, then in order of
   citation), the locants of a component cited in the direction of the lettering, or of the
   locants, of the one it is fused to. Second-order locants are primed, third-order ones double
   primed (P-25.3.4.1.1: pirido[1′′,2′′:1′,2′]imidazo[4′,5′:5,6]pirazino[2,3-b]fenazina). {name, key}
   or null. */
function nameWithParents(parents, attached) {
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
     component (the sides of the parent it is fused to, in the direction of the lettering, with the
     `primes` of that parent), {parentLocants} for a higher-order one, and {own} (its locants, or null); for the
     interparent component, {pairs ({sides, own} for each parent)}; null when the
     sides are not consecutive peripheral sides with letters. */
  const locantIn = (numbering, atom) => numbering.find(item => item.atom === atom)?.locant;
  function describe(node, { chosen, order }) {
    const parent = parentOf.get(node),
      ownNumbering = citesOwnLocants(node) ? chosen.get(node) : null,
      own = atoms => ownNumbering && citedLocants(atoms.map(atom => locantIn(ownNumbering, atom))),
      onParent = ({ on, path }) => {
        const along = sidesAlong(chosen.get(on), on.peripheral, path);
        return along && { sides: along.sides, primes: order.indexOf(on), own: own(along.atoms) };
      };
    if (node.joins) {
      const pairs = order.map(on => onParent(node.joins.find(join => join.on === on)));
      return pairs.includes(null) ? null : { pairs };
    }
    if (!parent) return onParent(node);
    const parentLocants = atoms => citedLocants(atoms.map(atom => locantIn(chosen.get(parent), atom))),
      [atoms] = [node.path, [...node.path].reverse()].sort((x, y) =>
        compareNumberingKeys([parentLocants(x)], [parentLocants(y)])
      );
    return { parentLocants: parentLocants(atoms), own: own(atoms) };
  }
  // Identical components in the order they are written in, that of their letters or locants.
  const written = (nodes, parts) => {
    const list = cited.filter(node => nodes.includes(node)),
      place = node => placeKey(parts.get(node)),
      sameGroup = (x, y) => parentOf.get(x) === parentOf.get(y) && spelledPrefix(x) === spelledPrefix(y);
    return list
      .map((node, k) => ({ node, first: list.findIndex(other => sameGroup(other, node)), k }))
      .sort((x, y) => x.first - y.first || compareNumberingKeys(place(x.node), place(y.node)) || x.k - y.k)
      .map(({ node }) => parts.get(node));
  };
  const levelKey = (nodes, parts) => {
    const pieces = written(nodes, parts).flatMap(part => part.pairs ?? [part]),
      locants = part => [...(part.parentLocants || []), ...(part.own || [])];
    return [pieces.flatMap(part => sortedNumbers(locants(part))), pieces.flatMap(locants)];
  };
  /* P-25.3.4.2.4 (a), (b): the letters as a set, then in order of citation; with several parents, first those of the
     interparent component, and on a tie the unprimed parent (P-25.3.7.2). */
  const lettersKey = (nodes, parts) => {
    const inOrder = written(nodes, parts),
      own = inOrder.filter(part => !part.pairs),
      asSetThenInOrder = list => {
        const sides = list.flatMap(part => part.sides);
        return [sortedNumbers(sides), sides];
      };
    return [
      ...inOrder.flatMap(part => (part.pairs ? asSetThenInOrder(part.pairs) : [])),
      ...asSetThenInOrder(own),
      own.map(part => part.primes)
    ];
  };

  // Level by level, the numberings that give the lowest key so far.
  let states = parentStates(parents, attached);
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
          const part = describe(node, { chosen, order: state.order });
          if (!part) valid = false;
          parts.set(node, part);
        }
        if (!valid) continue;
        const key = [
            ...state.key,
            ...(state.key.length ? [] : lettersKey(nodes, parts)),
            ...levelKey(nodes, parts)
          ],
          d = bestKey ? compareNumberingKeys(key, bestKey) : -1;
        if (d > 0) continue;
        if (d < 0) {
          next.length = 0;
          bestKey = key;
        }
        next.push({ chosen, parts, key, order: state.order });
      }
    states = next;
    if (!states.length) return null;
  }
  const [{ parts, key }] = states;
  // An [n]annulene parent has no letters when nothing else is attached (P-25.3.8.1: benzo[1,2:4,5]di[7]anuleno).
  if (parents.length > 1 && parents[0].kind === 'carbocycle' && cited.length === 1)
    for (const pair of parts.get(cited[0]).pairs) pair.sides = null;
  const name = spellAttached(attached, parts, 0),
    baseName = parents.length > 1 ? multipliedName(parents[0].baseName, parents.length) : parents[0].baseName;
  return (
    name && {
      key,
      name: name + joined(name, baseName),
      cited: () => {
        const cited = [];
        spellAttached(attached, parts, 0, { cited, at: 0 });
        cited.push({
          spans: [[name.length, name.length + joined(name, baseName).length]],
          atoms: parents.flatMap(parent => [...parent.atoms])
        });
        return cited;
      }
    }
  );
}
const sortedNumbers = list => [...list].sort((x, y) => x - y);
/* Where a component is fused, as a key: its letters, the unprimed parent first, or the locants. */
const placeKey = part => (part.sides ? [part.sides, [part.primes]] : [part.parentLocants ?? []]);
/* The parents in the order of their primes, with their numberings, as the states nameWithParents begins with. Of
   several parents, the numberings of each that give it the lowest letters, first those of the
   interparent component. */
function parentStates(parents, attached) {
  const state = (order, numberings) => ({
    order,
    chosen: new Map(order.map((parent, k) => [parent, numberings[k]])),
    parts: new Map(),
    key: []
  });
  if (parents.length === 1) return parents[0].numberings.map(numbering => state(parents, [numbering]));
  const lowest = new Map(
    parents.map(parent => {
      const paths = attached
          .flatMap(node => node.joins ?? [node])
          .filter(({ on }) => on === parent)
          .map(({ path }) => path),
        joint = attached.find(node => node.joins).joins.find(({ on }) => on === parent).path;
      let best = null,
        found = [];
      for (const numbering of parent.numberings) {
        const along = path => sidesAlong(numbering, parent.peripheral, path)?.sides,
          sides = paths.map(along);
        if (sides.includes(undefined)) continue;
        const key = [along(joint), sortedNumbers(sides.flat())],
          d = best ? compareNumberingKeys(key, best) : -1;
        if (d < 0) {
          best = key;
          found = [];
        }
        if (d <= 0) found.push(numbering);
      }
      return [parent, found];
    })
  );
  return permutations(parents).flatMap(order =>
    combinations(order.map(parent => lowest.get(parent))).map(numberings => state(order, numberings))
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
    // The letters of one component are not separated (P-25.3.1.3: [def], benzo[pqr]), each with the primes of its parent.
    const letters = part => part.sides.map(side => LETTERS[side] + PRIMES[part.primes]).join('');
    if (list[0].pairs) {
      // P-25.3.7.1: the fusion of the interparent component to each parent.
      sets = list[0].pairs.map(pair => primed(pair.own, 0) + (pair.sides ? '-' + letters(pair) : ''));
      separator = ':';
    } else if (order === 0) {
      // The locants of identical components are primed one more each (P-25.3.6.1).
      list.sort((x, y) => compareNumberingKeys(placeKey(x), placeKey(y)));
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
    const prefix = inner[0] + joined(inner[0], group[0].component.prefixName),
      start = text.length;
    // P-25.3.6.3: a composite component, or one whose name begins with locants, is multiplied
    // with bis, tris…, in parentheses (bis(pirimido[5′,4′:4,5]pirrolo), bis([1,3]benzodioxolo)).
    if (group.length === 1) text += joined(text, prefix);
    else if (inner[0] || prefix.startsWith('[')) {
      if (!COMPOUND_MULTIPLIERS[group.length]) return null;
      text += COMPOUND_MULTIPLIERS[group.length] + '(' + prefix + ')';
    } else {
      if (!MULTIPLIERS[group.length]) return null;
      text += MULTIPLIERS[group.length] + joined(MULTIPLIERS[group.length], prefix);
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
/* P-25.3.4.2.3.1: a prefix as alphabetized: the italic letters of s-indaceno and as-indaceno count only between them. */
const alphabetic = prefix => prefix.replace(/\[[^\]]*\]/g, ''),
  withoutItalics = prefix => alphabetic(prefix).replace(/a?s-/g, '');

/* P-25.3.7.1: two or more base components of the same seniority that do not overlap, fused to one interparent
   component, make a multiparent name, the base multiplied (benzo[1,2-b:4,5-c′]difurano); the other components are
   attached to any of them (P-25.3.7.2: tribenzo[c,d′,e]benzo[1,2-a:4,5-a′]di[7]anuleno). The letters of the second
   parent are primed, of the third double primed. A parent may be peri-fused, its sides cited
   together and the fusion carbons of the interparent left out as in any peri-fusion (P-25.3.8.4:
   antra[2,1,9-def:6,5,10-d′e′f′]di-isoquinolina). Benzo names are base components when the system has two
   of them ([1,3]diazeto[1,2-a:3,4-a′]bis([1,3]benzimidazol)), and otherwise give way to their
   heterocycle (P-25.3.5.3: benzo[1,2-b:4,5-c′]difurano). So do the retained names of a benzene ring and a
   heteromonocycle, when all the others are fused to that ring: benzo[1,2-c:4,5-c′]dipirrol, not
   pirrolo[3,4-f]isoindol (P-72.2.2.2.4). {name, cited} or null. */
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
const multiparentOnBenzene = (components, system) =>
  multiparentOf(
    components.filter(c => c.kind === 'monocycle'),
    components.filter(c => c.kind === 'carbocycle' && c.atoms.size === BENZENE_SIZE),
    system,
    true
  );
const BENZENE_SIZE = 6;
/* The name of the senior of `parents` with one of `interparents` between them; `alone`: with no other component.
   The most parents, then the location by P-25.3.4.2.1 (b) – (e), then the lowest descriptor. */
function multiparentOf(parents, interparents, system, alone = false) {
  const bases = parents
    .map(c => ({ component: c, key: baseKey(c, system.rings, system.elementOf) }))
    .sort((x, y) => compareNumberingKeys(x.key, y.key));
  if (!bases.length) return null;
  const top = bases[0],
    criteria = item => item.key.slice(0, RING_AND_ATOM_CRITERIA),
    candidates = bases
      .filter(item => compareNumberingKeys(criteria(item), criteria(top)) === 0)
      .map(item => item.component)
      .filter(c => c.baseName === top.component.baseName);
  let best = null;
  for (const set of disjointSets(candidates, system.ringBonds)) {
    if (best && set.length < best.count) continue;
    const named =
      multiparentWith(set, interparents, system, alone) ?? (alone ? null : symmetricMultiparent(set, system));
    if (!named) continue;
    const key = [[-set.length], ...named.location, ...named.key];
    if (!best || compareNumberingKeys(key, best.key) < 0) best = { ...named, key, count: set.length };
  }
  return best;
}
/* A multiparent base: difurano, di[7]anuleno; bis([1,2,5]oxadiazol) for a name that begins with
   locants (P-25.3.7.1). */
const multipliedName = (name, count) =>
  /^\[\d+(?:,\d+)*\](?!anuleno)/.test(name)
    ? COMPOUND_MULTIPLIERS[count] + '(' + name + ')'
    : MULTIPLIERS[count] + joined(MULTIPLIERS[count], name);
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
/* The multiparent name of `parents` with the senior of `interparents` fused to all of them, the other rings attached
   to any of these: {name, key, cited, location (criteria (b) – (e) of P-25.3.4.2.1)}, or null. */
function multiparentWith(parents, interparents, system, alone) {
  const { rings, ringBonds, adjacent, elementOf } = system,
    rest = rings.map((_, r) => r).filter(r => !parents.some(parent => parent.rings.includes(r))),
    ranked = interparents
      .filter(c => c.rings.every(r => rest.includes(r)) && (!alone || c.rings.length === rest.length))
      .map(c => ({
        component: c,
        joins: parents.map(parent => ({ on: parent, path: sharedPath(c, parent, ringBonds) }))
      }))
      .filter(({ joins }) => joins.every(({ path }) => path))
      .map(item => ({ ...item, key: baseKey(item.component, rings, elementOf) }))
      .sort((x, y) => compareNumberingKeys(x.key, y.key));
  let best = null;
  for (const { component: inter, joins, key: interKey } of ranked) {
    if (best && compareNumberingKeys(interKey, best.interKey) > 0) break;
    const options = connectedSets(
      rest.filter(r => !inter.rings.includes(r)),
      adjacent
    ).map(set => {
      // Rings fused to two of the components have no name as attached ones.
      const touched = [...parents, inter].filter(c =>
        set.some(r => adjacent(r).some(o => c.rings.includes(o)))
      );
      return touched.length === 1 ? attachments(set, touched[0], system) : [];
    });
    for (const trees of combinations(options)) {
      const onInter = trees.filter(tree => tree.on === inter),
        attached = [
          ...trees.filter(tree => tree.on !== inter),
          { component: inter, joins, children: onInter }
        ],
        named = nameWithParents(parents, attached);
      if (named && (!best || compareNumberingKeys(named.key, best.key) < 0))
        best = { ...named, interKey, location: [...locationKey(attached), ...interKey] };
    }
  }
  return best;
}
/* P-25.3.7.3: two parents separated by three interparent components, two of them identical, each between a parent and
   the third one: benzo[1′′,2′′:3,4;4′′,5′′:3′,4′]diciclobuta[1,2-b:1′,2′-c′]difurano. As multiparentWith gives it. */
function symmetricMultiparent(parents, { components, rings, ringBonds, adjacent, elementOf }) {
  if (parents.length !== 2) return null;
  const rest = rings.map((_, r) => r).filter(r => !parents.some(parent => parent.rings.includes(r)));
  let best = null;
  for (const center of components) {
    if (!center.rings.every(r => rest.includes(r))) continue;
    const sides = connectedSets(
      rest.filter(r => !center.rings.includes(r)),
      adjacent
    );
    if (sides.length !== 2) continue;
    const branches = parents.map(parent => {
      const set = sides.find(list => list.some(r => adjacent(r).some(o => parent.rings.includes(o)))),
        inter =
          set && components.find(c => c.rings.length === set.length && set.every(r => c.rings.includes(r)));
      return (
        inter && {
          parent,
          inter,
          outer: sharedPath(inter, parent, ringBonds),
          inner: sharedPath(center, inter, ringBonds)
        }
      );
    });
    if (branches.some(branch => !branch?.outer || !branch.inner)) continue;
    const [one, other] = branches;
    if (one.inter === other.inter || one.inter.prefixName !== other.inter.prefixName) continue;
    if (parents.some(parent => center.rings.some(r => adjacent(r).some(o => parent.rings.includes(o)))))
      continue;
    const named = symmetricName(center, branches);
    if (!named) continue;
    const location = [...baseKey(one.inter, rings, elementOf), ...baseKey(center, rings, elementOf)];
    if (!best || compareNumberingKeys([...location, ...named.key], [...best.location, ...best.key]) < 0)
      best = { ...named, location };
  }
  return best;
}
/* The name of such a system: the lowest letters, then the lowest locants outwards from the parents (P-25.3.4.2.4). */
function symmetricName(center, branches) {
  const locantsIn = (numbering, atoms) =>
      citedLocants(atoms.map(atom => numbering.find(item => item.atom === atom).locant)),
    // The ways to number each branch: {sides, own (the locants at the parent), inner ({atoms, locants} at the center)}.
    ways = branches.map(({ parent, inter, outer, inner }) =>
      parent.numberings.flatMap(numbering => {
        const along = sidesAlong(numbering, parent.peripheral, outer);
        if (!along) return [];
        return inter.numberings.map(own => {
          const [atoms] = [inner, [...inner].reverse()].sort((x, y) =>
            compareNumberingKeys([locantsIn(own, x)], [locantsIn(own, y)])
          );
          return {
            sides: along.sides,
            own: locantsIn(own, along.atoms),
            inner: { atoms, locants: locantsIn(own, atoms) }
          };
        });
      })
    );
  let best = null;
  for (const order of permutations(ways))
    for (const pair of combinations(order))
      for (const numbering of center.numberings) {
        const central = pair.map(way => locantsIn(numbering, way.inner.atoms)),
          key = [
            pair.flatMap(way => way.sides),
            pair.flatMap(way => way.own),
            pair.flatMap(way => way.inner.locants),
            central.flat()
          ].flatMap(list => [sortedNumbers(list), list]);
        if (!best || compareNumberingKeys(key, best.key) < 0) best = { key, pair, central };
      }
  if (!best) return null;
  const { key, pair, central } = best,
    [{ inter }] = branches,
    outerText =
      center.prefixName +
      '[' +
      pair.map((way, k) => primed(central[k], 2) + ':' + primed(way.inner.locants, k)).join(';') +
      ']',
    composite = inter.prefixName.startsWith('['),
    innerText =
      (composite ? COMPOUND_MULTIPLIERS[2] + '(' : MULTIPLIERS[2]) +
      joined(MULTIPLIERS[2], inter.prefixName) +
      (composite ? ')' : '') +
      '[' +
      pair
        .map((way, k) => primed(way.own, k) + '-' + way.sides.map(side => LETTERS[side] + PRIMES[k]).join(''))
        .join(':') +
      ']',
    name = outerText + innerText + multipliedName(branches[0].parent.baseName, 2),
    at = outerText.length + innerText.length;
  return {
    key,
    name,
    cited: () => [
      { spans: [[0, outerText.length]], atoms: center.atoms },
      { spans: [[outerText.length, at]], atoms: branches.flatMap(branch => [...branch.inter.atoms]) },
      { spans: [[at, name.length]], atoms: branches.flatMap(branch => [...branch.parent.atoms]) }
    ]
  };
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
   periphery, interior, fusion} as in fused-rings.js, or null. Two other names are only read: `singleBase`, with one base
   component where a multiparent name is preferred (P-25.3.5.3, P-25.3.7: pirrolo[3,4-f]isoindol), and `lessSenior`,
   with a base or attached components less senior than P-25.5.2 admits. */
export function polycyclicFusionName(
  atoms,
  neighbors,
  elementOf,
  retained,
  { singleBase = false, lessSenior = false } = {}
) {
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
  // A hydrocarbon is no base component of a heterocyclic system: that is named by "a" prefixes (P-25.5.2).
  const isHetero = atom => elementOf(atom) !== 'C',
    heterocyclic = atoms.some(isHetero),
    components = systemComponents(rings, adjacent, neighbors, elementOf, retained),
    bases = components
      .filter(c => c.baseName && (lessSenior || !heterocyclic || [...c.atoms].some(isHetero)))
      .map(c => ({ component: c, key: baseKey(c, rings, elementOf) }))
      .sort((x, y) => compareNumberingKeys(x.key, y.key));
  // P-25.3.4.2.1: the senior base component (several when identical ones lie at different places),
  // the other rings attached to it; a multiparent name first (P-25.3.4.1.1).
  const system = { components, ringBonds, adjacent, rings, elementOf, lessSenior };
  let named = singleBase
    ? null
    : (multiparentName(components, system) ?? multiparentOnBenzene(components, system));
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
      const result = nameWithParents([base], attached);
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
