import { permutations } from './permutations.js';
import {
  IUPAC_COMPLEX_MULTIPLIERS,
  IUPAC_MULTIPLIERS,
  MAX_PRIMES,
  PRIMED_LOCANT_OFFSET,
  citeLocant,
  readLocant
} from './lexicon.js';
import { bondingNumberOf } from './bonding-numbers.js';
import { compareNumberingKeys } from './locants.js';
import { blocks } from './spiro.js';
import {
  replacementKey,
  replacementPrefix,
  replacementReadings,
  replacementTerms
} from './ring-system-hydrides.js';
import { componentNamed, componentOf, unitOf } from './spiro-components.js';
/* Spiro ring systems with a polycyclic component (P-24.3 – P-24.8): ring components joined by atoms
   in common, named from their own names (spiro-components.js). Different components are cited in
   alphanumerical order, "espiro[ciclo-hexano-1,1′-indeno]" (P-24.5.1), from one end to the other when they
   form a chain (P-24.6), around the central one when they branch from it (P-24.7):
   "trispiro[ciclo-hexano-1,2′-[1,5]ditiocano-6′,1′′-ciclopentano-4′,2′′′-indeno]"; identical ones are named once,
   "1,1′-espirobi[indeno]" (P-24.3.1). Each component keeps its own numbering; of the numberings, the
   spiro atoms take the lowest locants as a set, then in order of citation (P-24.3.3, P-24.5.1).

   The whole is a skeleton like that of a fused system (fused-rings.js): its positions are those of the
   components in the order of their primes, without the spiro atoms of those before, and the system is made
   mancude after the skeleton is built (P-24.3.2): a mancude component (a fused system, a mancude
   heteromonocycle) takes part in the hydrogenation, its indicated hydrogen and hydro prefixes cited before
   the whole name; the multiple bonds of a component named as saturated (a cycloalkane, a von Baeyer system)
   are cited by endings after the whole name, "4,5-di-hidro-3H-espiro[[1]benzofurano-2,1′-ciclo-hexan]-2′-eno"
   (P-31.1.5.2.1, P-31.2.3.3.3); a saturated heteromonocycle such as piperidina has none. A component whose
   heteroatoms take skeletal replacement ("a") prefixes, a von Baeyer system or a monocycle of more than
   ten members (P-22.2.4), is cited by the name of its hydrocarbon, the prefixes before the whole name with
   the locants of the system; the numbering gives low locants to the spiro atoms, then to those heteroatoms
   (P-24.3.4, P-24.5.2, P-24.5.4: "3-tiaespiro[biciclo[2.2.2]octano-2,9′-fluoreno]").
   Depends on no naming operation: `context` is that of spiro-components.js. */

/* ------------------------------------------------------------------------- order of names */

const letters = name => name.replace(/[^a-z]/g, '');
const compareText = (a, b) => (a < b ? -1 : a > b ? 1 : 0);
/* The numbers of a component name, for the alphanumerical order (P-14.5.4, P-24.5.3): those of a
   von Baeyer descriptor in the order cited ([2.2.2] before [3.2.1]); heteroatom and fusion locants
   as a set, lowest first ([3,1]benzoxazina before [2,3]benzoxazina), then in the order cited
   (tieno[2,3-b] before tieno[3,2-b]). */
function nameNumbers(name) {
  const groups = [...name.matchAll(/\[([^\]]*)\]/g)].map(match => match[1]),
    numbers = group => (group.match(/\d+/g) ?? []).map(Number);
  return [
    groups.flatMap(group =>
      group.includes('.') ? numbers(group) : [...numbers(group)].sort((x, y) => x - y)
    ),
    groups.flatMap(numbers)
  ];
}
const compareNumberLists = (a, b) => {
  for (let k = 0; k < Math.min(a.length, b.length); k++) if (a[k] !== b[k]) return a[k] - b[k];
  return a.length - b.length;
};
/* P-24.5.1, P-24.5.3: the alphanumerical order of two component names: by their letters (with
   fusion letters), then by their numbers (nameNumbers), then by the whole name. */
const compareNames = (a, b) => {
  const [setA, citedA] = nameNumbers(a),
    [setB, citedB] = nameNumbers(b);
  return (
    compareText(letters(a), letters(b)) ||
    compareNumberLists(setA, setB) ||
    compareNumberLists(citedA, citedB) ||
    compareText(a, b)
  );
};

/* -------------------------------------------------------------------------------- layouts */

/* The locant of a component's position in the system, with the primes of the component (P-24.4.1, P-24.6). */
const primedBy = (locant, primes) => locant + primes * PRIMED_LOCANT_OFFSET;
// The largest number of components: the primes a locant can bear, plus the unprimed one.
const MAX_COMPONENTS = MAX_PRIMES + 1;
const range = count => Array.from({ length: count }, (_, k) => k);
/* A layout is how a name cites its components: {counts (of the components in each group, those of a group named
   once, with "bis", "tris"…), hub (the component all the others are joined to, by its place in the citation;
   null when each is joined to the one before), primes (of each component), pairs (the components joined,
   [lower primes, higher primes], whose locants stand before each group after the first)}. */
function layoutOf(counts, hub, primes = range(counts.reduce((sum, count) => sum + count, 0))) {
  let next = 0;
  const groups = counts.map(count => range(count).map(() => next++)),
    joined = (a, b) => (primes[a] < primes[b] ? [a, b] : [b, a]),
    pairs = groups.slice(1).map((group, g) => {
      if (hub === null) return [joined(group[0] - 1, group[0])];
      return (group.includes(hub) ? groups[g] : group).map(member => joined(hub, member));
    });
  return { counts, hub, primes, pairs };
}
const chainLayout = length => layoutOf(Array(length).fill(1), null);
/* P-24.7.2: the first of the components cited first is unprimed, the central one primed, and the others follow in the
   order of their locants there; with an atom common to three components, the primes follow the citation
   (P-24.8.4.3, P-24.8.6). */
function centralLayout(counts, inCitationOrder) {
  const [first] = counts,
    members = counts.reduce((sum, count) => sum + count, 0);
  return layoutOf(
    counts,
    first,
    inCitationOrder
      ? undefined
      : range(members).map(k => (k === 0 || k > first ? k : k === first ? 1 : k + 1))
  );
}
/* The layouts a name with these groups may have. */
function layoutsWith(counts) {
  const [first, second] = counts,
    layouts = [];
  if (counts.every(count => count === 1)) layouts.push(chainLayout(counts.length));
  if (first === 1) layouts.push(layoutOf(counts, 0));
  if (second === 1 && counts.length + first > 3)
    layouts.push(centralLayout(counts, true), centralLayout(counts, false));
  return layouts;
}

/* ------------------------------------------------------------------------- name and skeleton */

/* The components `members`, in order of citation, joined at `junctions` ([position, position], in the order
   of layout.pairs): {locants (that of a spiro atom is the lowest of its own, P-24.8.5), positionsOf (the system positions
   of each component), spiro (the positions of the spiro atoms), otherLocants (Map: each other locant of a spiro atom →
   its position)}. */
function joinMembers(members, { primes, pairs }, junctions) {
  const links = pairs.flat().map(([a, b], i) => [
      [a, junctions[i][0]],
      [b, junctions[i][1]]
    ]),
    positionsOf = members.map(() => []),
    locants = [],
    spiro = new Set(),
    otherLocants = new Map();
  // The places (component, position) that are the same atom as this one.
  const sameAtom = (member, position) => {
    const places = [[member, position]];
    for (const [a, b] of places)
      for (const link of links) {
        const at = link.findIndex(([c, d]) => c === a && d === b),
          other = at < 0 ? null : link[1 - at];
        if (other && !places.some(([c, d]) => c === other[0] && d === other[1])) places.push(other);
      }
    return places;
  };
  for (const member of range(members.length).sort((a, b) => primes[a] - primes[b]))
    members[member].locants.forEach((locant, k) => {
      const own = primedBy(locant, primes[member]),
        places = sameAtom(member, k),
        known = places.map(([a, b]) => positionsOf[a][b]).find(position => position !== undefined);
      if (places.length > 1 && known !== undefined) {
        otherLocants.set(Math.max(locants[known], own), known);
        locants[known] = Math.min(locants[known], own);
      }
      positionsOf[member][k] = known ?? locants.push(own) - 1;
      if (places.length > 1) spiro.add(positionsOf[member][k]);
    });
  return { locants, positionsOf, spiro, otherLocants };
}
/* The locants of the spiro atoms, in order of citation, two by two. */
const junctionLocants = (members, { primes, pairs }, junctions) =>
  pairs
    .flat()
    .flatMap(([a, b], i) => [
      primedBy(members[a].locants[junctions[i][0]], primes[a]),
      primedBy(members[b].locants[junctions[i][1]], primes[b])
    ]);
/* Text put together by pieces that know their places: add(text) gives [start, end]. */
function textBuilder() {
  let text = '';
  return {
    add(piece) {
      text += piece;
      return [text.length - piece.length, text.length];
    },
    text: () => text
  };
}
/* The prefix of a spiro name: "espiro" for one spiro atom, "dispiro", "trispiro"… for more (P-24.6). */
const spiroWord = count => (count === 1 ? 'espiro' : IUPAC_MULTIPLIERS[count] + 'spiro');
/* The skeleton of a spiro system of the components `members`, in order of citation, with this layout and these
   junctions (see joinMembers): {name, base, vowel, closing, locants, otherLocants, elements, bonds, peripheralCount,
   fixedPositions, endingBonds (those of the components named as saturated), components (see fused-rings.js),
   replaceablePositions}, or null. `identical` gives the names of identical components,
   "espirobi" for two (P-24.3.1), "dispiroter" for three (P-24.4.1), "espiroter" around one atom (P-24.8.3).
   `replaced` gives, for each position of the system, the element of the structure on a replaceable
   component (null elsewhere): those not carbon are cited as "a" prefixes before the name. */
function spiroSkeleton(members, layout, junctions, identical, replaced = []) {
  const { locants, positionsOf, spiro, otherLocants } = joinMembers(members, layout, junctions),
    elements = [],
    bonds = [],
    fixedPositions = new Set(),
    endingBonds = [];
  members.forEach((component, m) => {
    const positions = positionsOf[m];
    component.elements.forEach((element, k) => (elements[positions[k]] ??= element));
    for (const [a, b] of component.bonds) bonds.push([positions[a], positions[b]]);
    if (!component.fixed) return;
    for (const [a, b] of component.bonds) endingBonds.push([positions[a], positions[b]]);
    for (const position of positions) if (!spiro.has(position)) fixedPositions.add(position);
  });
  const prefix = replacementPrefix(
    elements.map((_, k) => replaced[k] ?? 'C'),
    locants
  );
  if (prefix === null) return null;
  replaced.forEach((element, k) => {
    if (element) elements[k] = element;
  });
  const cited = junctionLocants(members, layout, junctions).map(citeLocant),
    spelled = identical ? citeIdentical() : citeInTurn(),
    last = members[members.length - 1],
    // What follows the final vowel of the last component, elided before an ending.
    closing = spelled.name.slice(spelled.last);
  return {
    name: spelled.name,
    base: spelled.name.slice(0, spelled.last - last.vowel.length),
    vowel: last.vowel,
    closing,
    locants,
    otherLocants,
    elements,
    bonds,
    peripheralCount: locants.length,
    fixedPositions: [...fixedPositions],
    endingBonds,
    replaceablePositions: new Set(
      members.flatMap((component, m) => (component.replaceable ? positionsOf[m] : []))
    ),
    components: () => [
      ...replacementTerms(prefix).map(({ start, end, locants: own }) => ({
        spans: [[start, end]],
        positions: own.map(locant => locants.indexOf(locant))
      })),
      ...spelled.parts,
      { spans: spelled.spiroSpans, positions: [...spiro] }
    ]
  };
  /* The name of identical components: {name, last (where the last component ends), parts, spiroSpans (the
     text of the spiro atoms)}. */
  function citeIdentical() {
    const text = textBuilder(),
      // P-24.8.3: around one atom its locants are cited once, 2,2′,2′′.
      around = layout.hub !== null;
    text.add(prefix && prefix + '-');
    const start = text.add(
        around
          ? [cited[0], ...cited.filter((_, k) => k % 2)].join(',')
          : layout.pairs.map((_, i) => cited[2 * i] + ',' + cited[2 * i + 1]).join(':')
      )[0],
      head = text.add('-' + spiroWord(spiro.size) + (members.length === 2 ? 'bi' : 'ter') + '['),
      name = text.add(members[0].name),
      close = text.add(']');
    return {
      name: text.text(),
      last: name[1],
      parts: [{ spans: [name], positions: locants.map((_, k) => k) }],
      spiroSpans: [[start, head[1]], close]
    };
  }
  /* The name of components cited in turn, as citeIdentical gives it. */
  function citeInTurn() {
    const text = textBuilder(),
      parts = [],
      spiroSpans = [],
      // P-24.7.4: braces enclose a component that is itself spirofused.
      [open, close] = members.some(component => component.unit) ? '{}' : '[]',
      spiroText = piece => {
        if (piece) spiroSpans.push(text.add(piece));
      };
    let member = 0,
      pair = 0,
      last = 0;
    text.add(prefix);
    spiroText(spiroWord(spiro.size) + open);
    layout.counts.forEach((count, g) => {
      if (g) {
        text.add('-');
        const own = layout.pairs[g - 1].map(() => cited[2 * pair] + ',' + cited[2 * pair++ + 1]);
        spiroText(own.join(':'));
        text.add('-');
      }
      const group = range(count).map(() => member++),
        component = members[group[0]],
        // P-24.8.4.2: the second of three different components around one atom is in parentheses.
        enclosed = count > 1 || (layout.hub === 0 && layout.counts.length === 3 && g === 1);
      const marks = enclosed ? [text.add((count > 1 ? IUPAC_COMPLEX_MULTIPLIERS[count] : '') + '(')] : [];
      const name = text.add(g ? component.name : (component.leading ?? component.name));
      last = name[1];
      if (enclosed)
        parts.push({ spans: [...marks, text.add(')')], positions: group.flatMap(m => positionsOf[m]) });
      const inside = component.components?.() ?? [
        { spans: [[0, name[1] - name[0]]], positions: component.locants.map((_, k) => k) }
      ];
      for (const { spans, positions } of inside)
        parts.push({
          spans: spans.map(([from, to]) => [name[0] + from, name[0] + to]),
          positions: group.flatMap(m => positions.map(k => positionsOf[m][k]))
        });
    });
    spiroText(close);
    return { name: text.text(), last, parts, spiroSpans };
  }
}

/* ---------------------------------------------------------------------- structure → skeleton */

/* The components of the ring system and how they are joined: {parts ({atoms, component, numberings}),
   spiroAtoms (a Map, atom → the parts it joins)}; `parts` may have several of the blocks of the system as a unit. */
const joinedParts = parts => {
  const all = new Map();
  parts.forEach(({ atoms }, k) => atoms.forEach(atom => all.set(atom, [...(all.get(atom) ?? []), k])));
  return { parts, spiroAtoms: new Map([...all].filter(([, joined]) => joined.length > 1)) };
};
/* P-24.7.4 (a): the parts with those made of spirofused monocycles as units, or null when there is none. */
function withUnits({ parts, spiroAtoms }, neighbors, elementOf) {
  const monocycle = k => isMonocycle(parts[k].component),
    left = new Set(parts.keys()),
    units = [];
  for (const start of parts.keys()) {
    if (!left.has(start)) continue;
    const group = new Set([start]);
    if (monocycle(start))
      for (const k of group)
        for (const joined of spiroAtoms.values())
          if (joined.includes(k)) for (const other of joined) if (monocycle(other)) group.add(other);
    for (const k of group) left.delete(k);
    if (group.size === 1) {
      units.push(parts[start]);
      continue;
    }
    const atoms = [...new Set([...group].flatMap(k => parts[k].atoms))],
      unit = unitOf(atoms, neighbors, elementOf);
    if (!unit) return null;
    units.push({ atoms, ...unit });
  }
  return units.length < parts.length ? joinedParts(units) : null;
}
const isMonocycle = component => !component.unit && component.locants.length === component.bonds.length;
/* Items in groups of equal names, in alphanumerical order. */
function groupedByName(items, nameOf) {
  const groups = new Map();
  for (const item of items) groups.set(nameOf(item), [...(groups.get(nameOf(item)) ?? []), item]);
  return [...groups].sort(([a], [b]) => compareNames(a, b)).map(([, group]) => group);
}
/* The orders of citation of the parts with a layout: {layout, identical, orders, byCitation (P-24.7.2: the
   locants of the central component are compared in order of citation first)}, or null for a system that
   is neither a chain nor has a central component all the others are joined to. */
function arrangementOf({ parts, spiroAtoms }, elementOf) {
  const nameOf = k => parts[k].component.name,
    joinedSets = [...spiroAtoms.values()],
    atomsAt = parts.map((_, k) => joinedSets.filter(joined => joined.includes(k)).length),
    // Around a spiro atom at most three components (P-24.8.3, P-24.8.4).
    shared = joinedSets.some(joined => joined.length > 2);
  if (joinedSets.some(joined => joined.length > 3)) return null;
  const inGroups = groups =>
    groups.reduce(
      (orders, group) => orders.flatMap(order => permutations(group).map(own => [...order, ...own])),
      [[]]
    );
  if (!shared && atomsAt.every(count => count <= 2)) {
    // P-24.6: from the terminal component earlier in alphanumerical order; both ways on a tie.
    const order = [atomsAt.indexOf(1)];
    while (order.length < parts.length)
      order.push(
        joinedSets
          .filter(joined => joined.includes(order.at(-1)))
          .flat()
          .find(k => !order.includes(k))
      );
    const ends = compareNames(nameOf(order[0]), nameOf(order.at(-1))),
      reversed = [...order].reverse();
    return {
      layout: chainLayout(parts.length),
      // P-24.3.1, P-24.4.1
      identical: parts.length <= 3 && parts.every((_, k) => nameOf(k) === nameOf(0)),
      orders: ends < 0 ? [order] : ends > 0 ? [reversed] : [order, reversed]
    };
  }
  if (joinedSets.length === 1) {
    const groups = groupedByName([...parts.keys()], nameOf),
      counts = groups.map(group => group.length);
    if (groups.length === 1)
      return { layout: layoutOf([1, 1, 1], 0), identical: true, orders: inGroups(groups) };
    return {
      layout: counts[0] === 1 ? layoutOf(counts, 0) : centralLayout(counts, true),
      identical: false,
      orders: inGroups(groups)
    };
  }
  const center = atomsAt.indexOf(joinedSets.length);
  if (center < 0) return null;
  const groups = groupedByName(
    [...parts.keys()].filter(k => k !== center),
    nameOf
  );
  // P-24.7.1: the central component first, the others identical.
  if (groups.length === 1)
    return {
      layout: layoutOf([1, groups[0].length], 0),
      identical: false,
      orders: inGroups([[center], ...groups])
    };
  const [first, ...others] = groups;
  return {
    layout: centralLayout([first.length, 1, ...others.map(group => group.length)], shared),
    identical: false,
    orders: inGroups([first, [center], ...others]),
    byCitation: ![...spiroAtoms.keys()].some(atom => bondingNumberOf(elementOf(atom)) < 4)
  };
}
/* The spiro locants of a choice, as a key: the lowest as a set, then in order of citation
   (P-24.3.3, P-24.4.2, P-24.5.1, P-24.6.1, P-24.7.3); in a branched system without nonstandard bonding
   numbers, the first component is joined to the lowest of the spiro atoms of the central one, then the others take low
   locants there in order of citation (P-24.7.2). */
function spiroKey(cited, { hub, pairs }, byCitation) {
  const key = [[...cited].sort((a, b) => a - b), cited];
  if (!byCitation) return key;
  const central = pairs.flat().map((pair, i) => cited[2 * i + pair.indexOf(hub)]);
  return [[central[0] === Math.min(...central) ? 0 : 1], central, ...key];
}
// The most numberings examined for one system (the product of its components' numberings).
const MAX_CHOICES = 50000;
/* P-24.3 – P-24.8: a ring system of two or more components joined by single atoms, at least one of
   them polycyclic, named as a spiro system of its components: {skeleton (as spiroSkeleton gives it),
   numberings (the system's atoms in the order of its positions, every numbering that gives the spiro
   atoms, then the heteroatoms of "a" prefixes, their lowest locants)}, or null. `neighbors(atom)`
   gives the ring bonds of the system, orderOf their orders, elementOf the elements. */
export function chooseSpiroSystem(systemAtoms, neighbors, orderOf, elementOf, context) {
  const atoms = [...systemAtoms],
    parts = blocks(atoms, new Map(atoms.map(atom => [atom, neighbors(atom)]))).map(block => ({
      atoms: [...new Set(block.flat())]
    }));
  if (parts.length < 2) return null;
  for (const part of parts) {
    const named = componentOf(part.atoms, neighbors, orderOf, elementOf, context);
    if (!named) return null;
    Object.assign(part, named);
  }
  // Monocycles only are named by P-24.2 (spiro.js).
  if (parts.every(({ component }) => isMonocycle(component))) return null;
  let system = joinedParts(parts),
    arrangement = parts.length <= MAX_COMPONENTS ? arrangementOf(system, elementOf) : null;
  if (!arrangement) {
    system = withUnits(system, neighbors, elementOf);
    if (!system || system.parts.length > MAX_COMPONENTS) return null;
    arrangement = arrangementOf(system, elementOf);
    if (!arrangement) return null;
  }
  return lowestNumbering(system, arrangement, elementOf);
}
function lowestNumbering({ parts, spiroAtoms }, { layout, identical, orders, byCitation }, elementOf) {
  const joining = (a, b) => [...spiroAtoms].find(([, joined]) => joined.includes(a) && joined.includes(b))[0],
    // A component with one spiro atom has the lowest locant there whatever the others are.
    numberingsOf = parts.map(({ component, numberings }, k) => {
      const own = [...spiroAtoms].filter(([, joined]) => joined.includes(k)).map(([atom]) => atom);
      if (own.length > 1) return numberings;
      const locantIn = order => component.locants[order.indexOf(own[0])],
        lowest = Math.min(...numberings.map(locantIn));
      return numberings.filter(order => locantIn(order) === lowest);
    });
  if (numberingsOf.reduce((product, list) => product * list.length, orders.length) > MAX_CHOICES) return null;
  let best = null,
    choices = [];
  for (const order of orders) {
    const members = order.map(k => parts[k].component),
      atomsJoined = layout.pairs.flat().map(([a, b]) => joining(order[a], order[b]));
    // Every combination of the components' numberings.
    const visit = (m, paths) => {
      if (m < members.length) {
        for (const path of numberingsOf[order[m]]) visit(m + 1, [...paths, path]);
        return;
      }
      const junctions = layout.pairs
          .flat()
          .map(([a, b], i) => [paths[a].indexOf(atomsJoined[i]), paths[b].indexOf(atomsJoined[i])]),
        spiro = spiroKey(junctionLocants(members, layout, junctions), layout, byCitation);
      if (best && compareNumberingKeys(spiro, best.slice(0, spiro.length)) > 0) return;
      const { locants, positionsOf } = joinMembers(members, layout, junctions),
        system = [],
        replaced = locants.map(() => null);
      paths.forEach((path, j) =>
        path.forEach((atom, k) => {
          system[positionsOf[j][k]] = atom;
          if (members[j].replaceable) replaced[positionsOf[j][k]] = elementOf(atom);
        })
      );
      const key = [
          ...spiro,
          ...replacementKey(
            replaced.map(element => element ?? 'C'),
            locants
          )
        ],
        d = best ? compareNumberingKeys(key, best) : -1;
      if (d < 0) {
        best = key;
        choices = [];
      }
      if (d <= 0) choices.push({ members, junctions, replaced, system });
    };
    visit(0, []);
  }
  const [{ members, junctions, replaced }] = choices,
    skeleton = spiroSkeleton(members, layout, junctions, identical, replaced),
    distinct = new Map(choices.map(({ system }) => [system.join(','), system]));
  return skeleton && { skeleton, numberings: [...distinct.values()] };
}

/* --------------------------------------------------------------------------- name → skeleton */

const LOCANT = '\\d+′*[a-n]?′*',
  LOCANT_PAIR = `${LOCANT},${LOCANT}`,
  // The junction locants between two groups of components.
  JUNCTION = new RegExp(`-(${LOCANT_PAIR}(?::${LOCANT_PAIR})*)-`, 'g'),
  SPIRO_COUNTS = new Map(range(MAX_COMPONENTS - 1).map(k => [spiroWord(k + 1), k + 1])),
  IN_TURN = new RegExp(`(${[...SPIRO_COUNTS.keys()].join('|')})\\(`, 'g'),
  IDENTICAL = new RegExp(
    `(?:^|[-(])((${LOCANT_PAIR}(?::${LOCANT_PAIR}|,${LOCANT})?)-(espirobi|dispiroter|espiroter)\\()`,
    'g'
  ),
  GROUP_COUNTS = new Map(range(MAX_COMPONENTS - 2).map(k => [IUPAC_COMPLEX_MULTIPLIERS[k + 2], k + 2])),
  GROUP = new RegExp(`^(${[...GROUP_COUNTS.keys()].join('|')})?\\((.*)\\)$`);
/* Text with what is within parentheses blanked, for the patterns of its own level. */
function outerText(text) {
  let depth = 0;
  return [...text]
    .map(char => {
      if (char === ')') depth--;
      const shown = depth ? ' ' : char;
      if (char === '(') depth++;
      return shown;
    })
    .join('');
}
/* The groups of components of a name cited in turn and the locants between them: {groups ([{count, name}]),
   written ([[locant, locant]…])}. */
function readGroups(inner) {
  const groups = [],
    written = [];
  let from = 0;
  const addGroup = text => {
    const [, multiplier, enclosed] = GROUP.exec(text) ?? [];
    groups.push({
      count: GROUP_COUNTS.get(multiplier) ?? 1,
      name: enclosed ?? text
    });
  };
  for (const junction of outerText(inner).matchAll(JUNCTION)) {
    addGroup(inner.slice(from, junction.index));
    written.push(...junction[1].split(':').map(pair => pair.split(',')));
    from = junction.index + junction[0].length;
  }
  addGroup(inner.slice(from));
  return { groups, written };
}
/* The spiro systems named in `text` (internal spelling, brackets read as parentheses):
   [{at, end (after the closing parenthesis), skeleton}], `at` where the name begins (its "a"
   prefixes, or its spiro locants for an "espirobi" or "dispiroter" name). The skeleton is the one
   its spelling gives (the generator's spelling, normalizeEnclosing turning its brackets into
   parentheses, is checked here). */
export function readSpiroSystems(text, context, normalizeEnclosing) {
  const found = [],
    closingAfter = open => {
      let depth = 0;
      for (let k = open; k < text.length; k++)
        if (text[k] === '(') depth++;
        else if (text[k] === ')' && --depth === 0) return k + 1;
      return -1;
    },
    // The last name may have lost its final vowel before a suffix (espiro(…-inden)-4-ol).
    lastNamed = name => ['', 'o', 'a'].map(vowel => componentNamed(name + vowel, context)).find(Boolean),
    // The position of a written locant in a component with these primes.
    positionOf = (component, written, primes) => {
      const value = readLocant(written);
      return component.locants.findIndex(locant => Math.abs(primedBy(locant, primes) - value) < 1e-6);
    },
    add = (at, end, members, layout, written, identical) => {
      const pairs = layout.pairs.flat();
      if (pairs.length !== written.length) return;
      const junctions = pairs.map(([a, b], i) => [
        positionOf(members[a], written[i][0], layout.primes[a]),
        positionOf(members[b], written[i][1], layout.primes[b])
      ]);
      if (junctions.flat().some(position => position < 0)) return;
      const plain = spiroSkeleton(members, layout, junctions, identical);
      if (!plain) return;
      for (const reading of replacementReadings(text.slice(0, at))) {
        // The positions on a replaceable component may bear an "a" prefix.
        const replaced = plain.locants.map((_, k) => (plain.replaceablePositions.has(k) ? 'C' : null));
        let valid = true;
        for (const [locant, element] of reading.atoms) {
          const k = plain.locants.findIndex(value => Math.abs(value - locant) < 1e-6);
          if (k < 0 || replaced[k] !== 'C') valid = false;
          else replaced[k] = element;
        }
        const skeleton = valid && spiroSkeleton(members, layout, junctions, identical, replaced);
        if (!skeleton) continue;
        const start = at - reading.text.length - (reading.text && identical ? 1 : 0),
          spelled = text.slice(start, end);
        if (
          normalizeEnclosing(skeleton.name) === spelled ||
          normalizeEnclosing(skeleton.base + skeleton.closing) === spelled
        )
          found.push({ at: start, end, skeleton });
      }
    };
  // Different components cited in turn: espiro(A-1,1′-B), trispiro(A-1,1′-B-3′,1′′:5′,1′′′-bis(C))…
  for (const match of text.matchAll(IN_TURN)) {
    const open = match.index + match[0].length - 1,
      end = closingAfter(open);
    if (end < 0) continue;
    const { groups, written } = readGroups(text.slice(open + 1, end - 1)),
      counts = groups.map(group => group.count);
    if (groups.length < 2 || counts.reduce((sum, count) => sum + count) > MAX_COMPONENTS) continue;
    const named = groups.map(({ name }, g) =>
      g === groups.length - 1 ? lastNamed(name) : componentNamed(name, context)
    );
    if (!named.every(Boolean)) continue;
    const members = named.flatMap((component, g) => Array(counts[g]).fill(component));
    for (const layout of layoutsWith(counts)) add(match.index, end, members, layout, written, false);
  }
  // Identical components: 1,1′-espirobi(A), 3,3′:6′,6′′-dispiroter(A), 2,2′,2′′-espiroter(A).
  for (const match of text.matchAll(IDENTICAL)) {
    const at = match.index + match[0].length - match[1].length,
      open = match.index + match[0].length - 1,
      end = closingAfter(open),
      component = end < 0 ? null : lastNamed(text.slice(open + 1, end - 1));
    if (!component) continue;
    const around = match[3] === 'espiroter',
      [first, ...others] = match[2].split(','),
      written = around
        ? others.map(locant => [first, locant])
        : match[2].split(':').map(pair => pair.split(',')),
      count = match[3] === 'espirobi' ? 2 : 3;
    add(
      at,
      end,
      Array(count).fill(component),
      around ? layoutOf([1, 1, 1], 0) : chainLayout(count),
      written,
      true
    );
  }
  return found;
}
