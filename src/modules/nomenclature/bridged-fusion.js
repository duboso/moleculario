import {
  citeLocant,
  FUSION_LOCANT_STEP,
  fusionLocant,
  IUPAC_COMPLEX_MULTIPLIERS,
  IUPAC_MULTIPLIERS,
  IUPAC_ROOTS,
  IUPAC_STEMS,
  LOCANT_PATTERN,
  readLocant
} from './lexicon.js';
import { beginsWithLocant, compareNumberingKeys } from './locants.js';
import { LAMBDA_ELEMENTS } from './bonding-numbers.js';
import { kekuleOrders, maximumMatchingSize, perfectMatching, takesRingDoubleBond } from './ring-matching.js';
import { fusedSystemRings, MAX_DRAWN_RING, numberFusedSystem } from './fusion-numbering.js';
import {
  bracket,
  carbocyclePrefix,
  carbocyclePrefixSize,
  inBicyclicFusionScope,
  LETTERS,
  prefixStem
} from './fusion-names.js';
import { inPolycyclicFusionScope } from './polycyclic-fusion.js';
import {
  HANTZSCH_ELEMENTS,
  componentNumberings,
  heteromonocycleComponentName,
  readHeteromonocycleComponent
} from './heteromonocycles.js';
/* Bridged fused ring systems (P-25.4): a fused ring system (P-25.1–P-25.3) with bridges, atoms or
   groups of atoms that join two or more of its atoms. A divalent bridge (P-25.4.1.6) is joined by
   single bonds to two atoms and made of units joined by single bonds:
     chains   acyclic, named as simple bridges (metano, etano, prop[1]eno, epoxi, azano,
              P-25.4.2.1.1, P-25.4.2.1.4);
     rings    a monocycle or a fused system with a name of its own, named from the hydrocarbon or
              heterocycle ([1,2]benzeno, [1,3]epiciclopropa, [2,3]furano, [1,8]naftaleno,
              [1,3]epindeno, P-25.4.2.1.2, P-25.4.2.1.3, P-25.4.2.1.5).
   A bridge of two or more simple bridges is composite ((epoximetano), (metano[1,2]benzenometano),
   P-25.4.2.3). A polyvalent bridge (P-25.4.1.7, P-25.4.2.2) is an unbranched chain of one element
   joined by three or more single bonds or their double-bond equivalent ((meteno), (epinitrilo),
   (epietano[1,1,2]triil)). An independent bridge (P-25.4.1.8) joins atoms of the fused system
   only; a dependent one (P-25.4.1.9) joins atoms of an independent bridge too, and is cited
   before the independent ones and numbered after them.

   This module chooses the fused system and the bridges of a ring system (P-25.4.3.4), spells the
   name (P-25.4.3.1–3), numbers the bridge atoms after the fused system (P-25.4.4, P-25.4.5) and
   reads such names. It depends on no naming operation: fused-rings.js gives it the fused systems
   (a context: fusedMatches, shape, prefixOf, templateNamed) and makes templates of the skeletons
   it returns. */

/* P-25.4.2.3.1 (a): heteroatoms in the order that decides which simple bridge of a composite one is
   cited first, also used for the locants of heteroatoms by seniority (P-44.2.2.2.4 (g)). */
const BRIDGE_HETEROATOM_ORDER = [
  'O',
  'S',
  'Se',
  'Te',
  'N',
  'P',
  'As',
  'Sb',
  'Bi',
  'Si',
  'Ge',
  'Sn',
  'Pb',
  'B'
];
/* P-44.2.1 (c), (g): heteroatoms in the order of seniority of ring systems. */
const RING_HETEROATOMS_C = HANTZSCH_ELEMENTS.filter(element => element !== 'N');
const RING_HETEROATOMS_G = HANTZSCH_ELEMENTS;

/* P-25.4.2.1.4: divalent bridges of one heteroatom or a chain of the same heteroatom, with the
   names they take alone and as a component of a composite bridge after the first one, where
   "epi" is dropped (P-25.4.2.3.1). `doubles` are the double bonds of the chain, numbered from the
   end the name starts at. The names from substitutive prefixes take "epi" (epoxi, epidioxi), those
   from parent hydrides do not (sulfano, azano, diazeno). */
const HETEROATOM_BRIDGES = Object.freeze(
  [
    ['O', 1, [], 'epoxi', 'oxi'],
    ['O', 2, [], 'epidioxi', 'dioxi'],
    ['O', 3, [], 'epitrioxi', 'trioxi'],
    ['S', 1, [], 'sulfano'],
    ['S', 2, [], 'disulfano'],
    ['Se', 1, [], 'selano'],
    ['N', 1, [], 'azano'],
    ['N', 2, [], 'diazano'],
    ['N', 2, [1], 'diazeno'],
    ['N', 3, [], 'epitriazano', 'triazano'],
    ['N', 3, [1], 'epitriaz[1]eno', 'triaz[1]eno'],
    ['P', 1, [], 'fosfano'],
    ['Si', 1, [], 'silano'],
    ['B', 1, [], 'borano']
  ].map(([element, size, doubles, name, inComposite = name]) =>
    Object.freeze({ element, size, doubles, name, inComposite })
  )
);
const sameList = (a, b) => a.length === b.length && a.every((x, k) => x === b[k]);
const compareText = (a, b) => (a < b ? -1 : a > b ? 1 : 0);

/* ---------------------------------------------------------------- chain bridges */

/* The simple bridges of a chain (P-25.4.2.1): runs of atoms of one element, [{element, size,
   doubles}], or null when the chain cannot be named (a triple bond, a double bond between two
   runs). */
function bridgeComponents(atoms, orders) {
  const components = [];
  for (let k = 0; k < atoms.length; k++) {
    const last = components[components.length - 1];
    if (k && atoms[k] === last.element) {
      if (orders[k - 1] === 2) last.doubles.push(last.size);
      else if (orders[k - 1] !== 1) return null;
      last.size++;
    } else {
      if (k && orders[k - 1] !== 1) return null;
      components.push({ element: atoms[k], size: 1, doubles: [] });
    }
  }
  return components;
}
/* The name of a simple bridge (P-25.4.2.1.1, P-25.4.2.1.4), `first` when it begins its bridge (a
   later component of a composite bridge drops "epi"), or null. A hydrocarbon chain is named from
   the alkane with "o" for "e" (metano, etano), its double bonds by locants in brackets before
   "eno" (prop[1]eno, buta[1,3]dieno); the chain of two atoms with a double bond is "eteno". */
function componentName({ element, size, doubles }, first) {
  if (element === 'C') {
    const stem = IUPAC_STEMS[size];
    if (!stem) return null;
    if (!doubles.length) return stem + 'ano';
    if (size === 2) return 'eteno';
    const multiplier = doubles.length > 1 ? IUPAC_MULTIPLIERS[doubles.length] : '';
    return multiplier === undefined
      ? null
      : stem + (multiplier ? 'a' : '') + '[' + doubles.join(',') + ']' + multiplier + 'eno';
  }
  const entry = HETEROATOM_BRIDGES.find(
    item => item.element === element && item.size === size && sameList(item.doubles, doubles)
  );
  return entry ? (first ? entry.name : entry.inComposite) : null;
}

/* ---------------------------------------------------------------- ring bridges */

/* The name of a monocycle as a bridge, its elements in locant order, without the attachment
   locants: a hydrocarbon other than benzene takes the fusion prefix (ciclopropa, ciclopenta,
   P-25.4.2.1.2), benzene "benzeno" (P-25.4.2.1.3), a heterocycle its name with "o" for a final
   "a" or after a consonant (furano, pirano, pirrolo, piridino, [1,2,4]triazolo, P-25.4.2.1.5).
   "epi" when the name is that of a fusion prefix (epiciclopenta, epipirano, epipirrolo, epoxireno;
   not furano, which is furo as a prefix). Null when the ring has no name here. */
function monocycleBridgeName(elements) {
  let name, prefix;
  if (elements.every(element => element === 'C')) {
    prefix = carbocyclePrefix(elements.length);
    name = elements.length === 6 ? 'benzeno' : prefix;
  } else {
    const named = heteromonocycleComponentName(elements);
    if (!named) return null;
    const { stem, locants } = named;
    name =
      bracket(locants) +
      (stem.endsWith('a') ? stem.slice(0, -1) + 'o' : stem.endsWith('o') ? stem : stem + 'o');
    prefix = bracket(locants) + prefixStem(stem);
  }
  return epiWhenPrefix(name, prefix);
}
/* P-25.4.2.1.3, P-25.4.2.1.5: the name of a fused system as a bridge, from the name of its hydride
   with "o" for a final "a" (naftaleno, quinolino, [1]benzofurano); "epi" when it is that of the
   fusion prefix (epindeno, epiquinolino). `prefix` is the fusion prefix (nafto, indeno). */
function fusedBridgeName(name, prefix) {
  const base = name.replace(/^(\d+(?:,\d+)*)-/, '[$1]');
  return epiWhenPrefix(base.endsWith('a') ? base.slice(0, -1) + 'o' : base, prefix);
}
// "epi" ("ep" before i or o) before a bridge name that is also a fusion prefix.
const epiWhenPrefix = (name, prefix) => (name === prefix ? (/^[io]/.test(name) ? 'ep' : 'epi') + name : name);
/* The ring of a bridge, a monocycle or a fused system, given as a local graph: `elements` and
   `bonds` (pairs of indices). Returns {name (the bridge name without its locants), numberings
   (each listing the local atoms in the order of the ring's positions), locants (per position),
   bonds, periphery (the local atoms round the periphery, in ring order), degree (per local atom, its
   ring bonds), elements, ringCount, size, earliest (the rank of its earliest heteroatom in
   BRIDGE_HETEROATOM_ORDER)}, or null when it has no bridge name here. A monocycle is numbered as
   its ring (the lowest locants for its heteroatoms); a fused system takes the numberings of its
   template, which must have a name of its own (context.prefixOf gives its fusion prefix) and no
   interior atoms (its bridge atoms are numbered round its periphery, P-25.4.4). */
function ringComponent(elements, bonds, context) {
  const size = elements.length,
    neighbors = elements.map(() => []);
  for (const [a, b] of bonds) {
    neighbors[a].push(b);
    neighbors[b].push(a);
  }
  const degree = neighbors.map(list => list.length),
    ringCount = bonds.length - size + 1,
    present = BRIDGE_HETEROATOM_ORDER.findIndex(element => elements.includes(element)),
    earliest = present < 0 ? BRIDGE_HETEROATOM_ORDER.length : present,
    common = { degree, elements, bonds, ringCount, size, earliest };
  if (ringCount === 1) {
    const cycle = [0];
    while (cycle.length < size)
      cycle.push(neighbors[cycle[cycle.length - 1]].find(other => !cycle.includes(other)));
    const numberings = componentNumberings(cycle.map(index => elements[index])).map(order =>
        order.map(k => cycle[k])
      ),
      name = monocycleBridgeName(numberings[0].map(index => elements[index]));
    return (
      name && {
        ...common,
        name,
        numberings,
        locants: cycle.map((_, k) => k + 1),
        periphery: cycle
      }
    );
  }
  const positions = elements.map((_, k) => k),
    matches = context.fusedMatches(
      positions,
      index => neighbors[index],
      index => elements[index]
    );
  if (matches.length !== 1) return null;
  const [{ template, numberings }] = matches,
    prefix = context.prefixOf(template);
  if (!prefix || template.peripheralCount !== size) return null;
  return {
    ...common,
    name: fusedBridgeName(template.name, prefix),
    numberings,
    locants: template.locants,
    periphery: numberings[0].slice(0, template.peripheralCount)
  };
}
/* A ring unit as cited (P-25.4.2.1.2–5): numbered as its ring, with the lowest locants for the
   two atoms bonded to the rest of the bridged system ([2,3]furano, [1,8]naftaleno), cited in the
   order of the bridge, the one bonded to what comes before first; ascending when both orders are
   possible ([1,2]benzeno). Returns {at (the two locants), name} or null when the atoms that join
   the ring are fusion atoms of its system. */
function citedRingUnit({ ring, ends }) {
  if (ends.some(end => ring.degree[end] !== 2)) return null;
  let best = null;
  for (const numbering of ring.numberings) {
    const at = ends.map(end => ring.locants[numbering.indexOf(end)]),
      key = [[...at].sort((a, b) => a - b), at],
      d = best ? compareNumberingKeys(key, best.key) : -1;
    if (d < 0) best = { key, at };
  }
  return { at: best.at, name: '[' + best.at.map(citeLocant).join(',') + ']' + ring.name };
}

/* ---------------------------------------------------------------- bridges as cited */

/* A bridge is a sequence of units from the end bonded to its first attachment atom: chains
   {atoms (elements), orders (the bonds between consecutive atoms)} and rings {ring (as
   ringComponent gives it), ends (the local atoms bonded to what comes before and after)}, joined
   to one another and to the fused system by single bonds. */
const reverseUnit = unit =>
  unit.ring
    ? { ring: unit.ring, ends: [unit.ends[1], unit.ends[0]], ids: unit.ids }
    : {
        atoms: [...unit.atoms].reverse(),
        orders: [...unit.orders].reverse(),
        ids: unit.ids && [...unit.ids].reverse()
      };
const reverseUnits = units => [...units].reverse().map(reverseUnit);
/* P-44.2.1, between two rings whose earliest heteroatom is of the same element: (b) the one with
   nitrogen, (d) more rings, (e) more atoms, (f) more heteroatoms, (g) more of them earlier in the order. */
function compareRingSeniority(left, right) {
  const count = (ring, test) => ring.elements.filter(test).length,
    more = test => count(right, test) - count(left, test),
    has = ring => (ring.elements.includes('N') ? 1 : 0);
  return (
    has(right) - has(left) ||
    right.ringCount - left.ringCount ||
    right.size - left.size ||
    more(element => element !== 'C') ||
    RING_HETEROATOMS_G.reduce((found, element) => found || more(item => item === element), 0)
  );
}
/* P-25.4.2.3.1: the order of two simple bridges, the one cited first being (a) the one with the
   heteroatom earliest in O > S > Se > Te > N > P…, (b) the one with the senior ring system (a ring
   before a chain; between rings, compareRingSeniority),
   (c) the longer chain, (d) the name first in alphanumerical order. */
function compareComponents(left, right) {
  const rank = component =>
    component.ring
      ? component.ring.earliest
      : component.element === 'C'
        ? BRIDGE_HETEROATOM_ORDER.length
        : BRIDGE_HETEROATOM_ORDER.indexOf(component.element);
  const ringOrder =
    left.ring && right.ring
      ? compareRingSeniority(left.ring, right.ring)
      : (right.ring ? 1 : 0) - (left.ring ? 1 : 0);
  return (
    rank(left) - rank(right) ||
    ringOrder ||
    (left.ring || right.ring ? 0 : right.size - left.size) ||
    compareText(left.name, right.name)
  );
}
/* The simple bridges of a bridge read in one direction (P-25.4.2.3): [{name, …}] or null. A chain
   gives one per run of atoms of one element (the first simple bridge of the whole keeps "epi"),
   a ring one with its locants in the order of the bridge. */
function spellUnits(units) {
  const components = [];
  for (const unit of units) {
    if (unit.ring) {
      const cited = citedRingUnit(unit);
      if (!cited) return null;
      components.push({ ring: unit.ring, name: cited.name, at: cited.at });
      continue;
    }
    const runs = bridgeComponents(unit.atoms, unit.orders);
    if (!runs) return null;
    for (const run of runs) {
      const name = componentName(run, !components.length);
      if (!name) return null;
      components.push({ ...run, name });
    }
  }
  return components;
}
/* The name of a bridge from its simple bridges: a composite one is enclosed in parentheses
   (P-25.4.2.3.2), and a ring with "epi" inside it in parentheses of its own, the whole then in
   brackets ([etano([2,5]epipirrolo)metano]). */
function bridgeText(components) {
  if (components.length === 1) return components[0].name;
  const inner = components.map(component =>
    component.ring && component.ring.name.startsWith('ep') ? '(' + component.name + ')' : component.name
  );
  const nested = inner.some((text, k) => text !== components[k].name);
  return (nested ? '[' : '(') + inner.join('') + (nested ? ']' : ')');
}
/* A bridge as it is cited: {name, composite, units, attached}, read from the end the name starts
   at, its first unit bonded to the first attachment locant (P-25.4.3.2.2): the senior simple
   bridge first, compared from both ends (P-25.4.2.3.1; the lowest locants for the double bonds of
   a simple chain, prop[1]eno), then the ring locants in ascending order ([2,3]furano with
   10,5-), then the attachment locants in numerical order (P-25.4.3.2.1). Null when it cannot be
   named. */
function citedBridge({ units, attached }) {
  const backwardUnits = reverseUnits(units),
    forward = spellUnits(units),
    backward = spellUnits(backwardUnits);
  if (!forward || !backward) return null;
  let order = 0;
  for (let k = 0; k < forward.length && !order; k++) order = compareComponents(forward[k], backward[k]);
  if (!order) {
    const ringLocants = components => components.flatMap(component => component.at ?? []);
    order = compareNumberingKeys([ringLocants(forward)], [ringLocants(backward)]);
  }
  const reversed = order > 0 || (!order && attached[0] > attached[1]),
    components = reversed ? backward : forward;
  return {
    name: bridgeText(components),
    composite: components.length > 1,
    units: reversed ? backwardUnits : units,
    attached: reversed ? [attached[1], attached[0]] : [...attached]
  };
}

/* ---------------------------------------------------------------- polyvalent bridges */

/* A polyvalent bridge (P-25.4.1.7, P-25.4.2.2): an unbranched chain of atoms of one element
   joined to the fused system by three or more single bonds or their double-bond equivalent,
   {chain: {atoms (elements), orders (the bonds between consecutive atoms)}, links (per attachment,
   the index of the chain atom), ylidene (the chain atoms joined by a double bond to one of their
   links: the bond is one of the ring system, its place decided with the double bonds of the whole,
   P-25.4.3.4.1), attached (per link, the locant of the fused system)}. */

/* P-25.4.2.2.1: one-atom bridges with a name of their own: –CH= metheno, –N= azeno, –P= phospheno
   (an "eno" for the "ano" of the divalent bridge), >N– epinitrilo. Keyed by element, single
   bonds, double bonds. */
const MONOATOMIC_POLYVALENT = Object.freeze({
  'C,1,1': 'meteno',
  'N,1,1': 'azeno',
  'P,1,1': 'fosfeno',
  'N,3,0': 'epinitrilo'
});
// The parent hydrides of homogeneous heteroatom chains, as they are named before a suffix.
const HYDRIDE_CHAINS = Object.freeze(
  [
    ['N', 1, [], 'azano'],
    ['N', 2, [], 'diazano'],
    ['N', 2, [1], 'diazeno'],
    ['N', 3, [], 'triazano'],
    ['P', 1, [], 'fosfano'],
    ['Si', 1, [], 'silano'],
    ['B', 1, [], 'borano']
  ].map(([element, size, doubles, name]) => Object.freeze({ element, size, doubles, name }))
);
const VALENCE_MULTIPLIERS = { 1: '', 2: 'di', 3: 'tri', 4: 'tetra', 5: 'penta', 6: 'hexa' };
/* The name of the hydride of a homogeneous chain, its double bonds numbered from its first atom
   (metano, etano, eteno, prop[2]eno, buta[1,3]dieno, diazano), or null. */
function chainHydrideName(element, size, doubles) {
  if (element === 'C') return componentName({ element, size, doubles }, true);
  return (
    HYDRIDE_CHAINS.find(
      item => item.element === element && item.size === size && sameList(item.doubles, doubles)
    )?.name ?? null
  );
}
/* P-25.4.2.2: the name of a polyvalent chain bridge with its free valences, yl (single bonds) and
   ylidene (double bonds) at the chain locants `yl` and `ylidene` (ascending), without the
   parentheses, or null. It is that of the polyvalent substituent group with "epi"
   (epimetanotriil, epietanililideno, epietano[1,1,2]triil, epibuta[1,3]dieno[1,1,4]triil,
   epiprop[2]eno[1,3]diil[1]ilideno), the locants of the free valences in brackets before their
   ending; a one-atom bridge with a name of its own takes it (meteno, azeno, epinitrilo). The
   locants are left out when no other arrangement is possible: one atom, or two atoms with one free
   valence each (epietanililideno). */
function polyvalentName(element, size, doubles, yl, ylidene) {
  if (size === 1) {
    const own = MONOATOMIC_POLYVALENT[[element, yl.length, ylidene.length].join()];
    if (own) return own;
  }
  const hydride = chainHydrideName(element, size, doubles);
  if (!hydride) return null;
  const perAtom = Array(size).fill(0);
  for (const loc of [...yl, ...ylidene]) perAtom[loc - 1]++;
  const located = size > 1 && !(size === 2 && perAtom.every(count => count === 1)),
    part = (locants, ending) =>
      locants.length
        ? (located ? '[' + locants.join(',') + ']' : '') + VALENCE_MULTIPLIERS[locants.length] + ending
        : '',
    suffix = part(yl, 'il') + part(ylidene, 'ilideno');
  if ([yl, ylidene].some(list => list.length && VALENCE_MULTIPLIERS[list.length] === undefined)) return null;
  // The final "o" of the hydride is elided before a vowel (etanililideno, not etanoililideno).
  return 'epi' + (/^[aeiou]/.test(suffix) ? hydride.slice(0, -1) : hydride) + suffix;
}
/* The runs of a chain of atoms: the simple bridges of one element it is made of (P-25.4.2.3.1),
   {runs: [{element, start (its first atom in the chain), size, doubles (its double bonds, numbered
   from its first atom)}], joins (the order of the bond between run k and run k + 1)}, or null
   when a bond is neither single nor double. */
function chainRuns(atoms, orders) {
  const runs = [],
    joins = [];
  for (let k = 0; k < atoms.length; k++) {
    if (k && orders[k - 1] !== 1 && orders[k - 1] !== 2) return null;
    const last = runs[runs.length - 1];
    if (k && atoms[k] === last.element) {
      if (orders[k - 1] === 2) last.doubles.push(last.size);
      last.size++;
    } else {
      if (k) joins.push(orders[k - 1]);
      runs.push({ element: atoms[k], start: k, size: 1, doubles: [] });
    }
  }
  return { runs, joins };
}
/* A simple bridge of a polyvalent bridge, a run of one element with its free valences `entries`
   ({at (the atom of the run, from its first one), double, item (the link to the fused system, or
   none for the bond to the simple bridge before or after it)}), named (P-25.4.2.2, P-25.4.2.3.1):
   {element, size, name, cited (its links in the order of citation), valence (yl 1, ylidene 2),
   bonds (its free valences)}, or null. One with two single free valences at its ends is a
   divalent bridge (metano, oxi, etano); any other a polyvalent one (meteno, etano[1,1,2]triil),
   with "epi" only when cited first (P-25.4.2.3.1). The first simple bridge is numbered with the
   lowest locants for its free valences, then for yl, ylidene and double bonds (P-25.4.2.2.2), the
   others from the end joined to the one before them ("in the direction implied by the bridge
   name", P-25.4.2.3.2); its links are cited yl first, then ylidene, each by its locant, in
   numerical order where there is a choice (P-25.4.3.2.2). */
function namedRun(run, entries, first) {
  const { element, size } = run;
  let best = null;
  for (const backward of first && size > 1 ? [false, true] : [false]) {
    const locantOf = at => (backward ? size - at : at + 1),
      doubles = backward ? run.doubles.map(d => size - d).sort((a, b) => a - b) : run.doubles,
      located = entries.map(entry => ({ ...entry, locant: locantOf(entry.at) })),
      sorted = list => list.map(entry => entry.locant).sort((a, b) => a - b),
      yl = located.filter(entry => !entry.double),
      ylidene = located.filter(entry => entry.double),
      order = (a, b) => a.locant - b.locant || a.item.attached - b.item.attached,
      linked = list => list.filter(entry => entry.item).sort(order),
      cited = [...linked(yl), ...linked(ylidene)].map(entry => entry.item),
      key = [sorted(located), sorted(yl), sorted(ylidene), [...doubles], cited.map(item => item.attached)];
    if (!best || compareNumberingKeys(key, best.key) < 0)
      best = { key, doubles, yl: sorted(yl), ylidene: sorted(ylidene), cited };
  }
  const divalent =
    entries.length === 2 && !best.ylidene.length && (size === 1 || (best.yl[0] === 1 && best.yl[1] === size));
  let name = divalent
    ? componentName({ element, size, doubles: best.doubles }, first)
    : polyvalentName(element, size, best.doubles, best.yl, best.ylidene);
  if (!name) return null;
  if (!first && !divalent && name.startsWith('epi')) name = name.slice(3);
  return {
    element,
    size,
    name,
    cited: best.cited,
    valence: best.yl.length + 2 * best.ylidene.length,
    bonds: entries.length
  };
}
/* A polyvalent bridge as cited, with `doubleLinks` (the links that are double bonds): {name,
   polyvalent: true, composite, chain (in the order of citation), links (chain indices in the order
   of citation), double (per cited link), attached (in the order of citation), valences ([valence,
   free valences] per simple bridge)}, or null. A chain of one element is a simple bridge
   ((epietano[1,1,2]triil), P-25.4.2.2); a chain of several, a composite one of its runs, each
   with the free valences by which it is joined to the next ((epoxietano[1,1,2]triil),
   (metanooximeteno), P-25.4.2.3), cited from the end that puts the senior simple bridge first
   (P-25.4.2.3.1). The fused locants are cited in the order the name implies (P-25.4.3.2.2): simple
   bridge after simple bridge, as namedRun gives them; then in numerical order where there is a
   choice. */
function citedPolyvalent({ chain, links, attached }, doubleLinks) {
  const n = chain.atoms.length;
  let best = null;
  for (const reversed of [false, true]) {
    const directed = list => (reversed ? [...list].reverse() : list),
      split = chainRuns(directed(chain.atoms), directed(chain.orders));
    if (!split) return null;
    const items = links.map((atom, k) => ({
        at: reversed ? n - 1 - atom : atom,
        double: doubleLinks.includes(k),
        attached: attached[k]
      })),
      components = [];
    for (const [r, run] of split.runs.entries()) {
      const entries = items
        .filter(item => item.at >= run.start && item.at < run.start + run.size)
        .map(item => ({ at: item.at - run.start, double: item.double, item }));
      if (r) entries.push({ at: 0, double: split.joins[r - 1] === 2 });
      if (r + 1 < split.runs.length) entries.push({ at: run.size - 1, double: split.joins[r] === 2 });
      const named = namedRun(run, entries, !r);
      if (!named) return null;
      components.push(named);
    }
    const cited = components.flatMap(component => component.cited);
    let order = 0;
    if (best)
      for (let k = 0; k < components.length && !order; k++)
        order = compareComponents(components[k], best.components[k]);
    if (
      !best ||
      order < 0 ||
      (!order &&
        compareNumberingKeys([cited.map(item => item.attached)], [best.cited.map(item => item.attached)]) < 0)
    )
      best = { reversed, components, cited };
  }
  const { reversed, components, cited } = best;
  return {
    name: '(' + components.map(component => component.name).join('') + ')',
    polyvalent: true,
    composite: components.length > 1,
    chain: reversed
      ? {
          atoms: [...chain.atoms].reverse(),
          orders: [...chain.orders].reverse(),
          ids: chain.ids && [...chain.ids].reverse()
        }
      : chain,
    links: cited.map(item => item.at),
    double: cited.map(item => item.double),
    attached: cited.map(item => item.attached),
    valences: components.map(component => [component.valence, component.bonds])
  };
}

/* P-25.4.2.2.2: the rings a polyvalent bridge may be, by the name of their hydride as it is
   written in the name of the polyvalent substituent group: only benzene, the one ring the Blue
   Book shows ((epibenzeno[1,2,3,4]tetrail)); the names of the others as such bridges are not
   given. */
const POLYVALENT_RING_HYDRIDES = Object.freeze([
  Object.freeze({ name: 'benzeno', elements: Object.freeze(Array(6).fill('C')) })
]);
const polyvalentRingHydride = ring =>
  ring.ringCount === 1
    ? POLYVALENT_RING_HYDRIDES.find(item =>
        sameList(
          item.elements,
          ring.numberings[0].map(k => ring.elements[k])
        )
      )
    : undefined;
/* A polyvalent ring bridge as cited (P-25.4.2.2.2), {ringLinks: {ring, links (the local atom of
   each link)}, attached}: {name, polyvalent: true, composite: false, ringLinks (its links in the
   order of citation), attached (in that order), valences}, or null. The ring is numbered with the
   lowest locants for its free valences, cited in that order (numerical order of the fused locants
   where there is a choice, P-25.4.3.2.2): (epibenzeno[1,2,3,4]tetrail). */
function citedPolyvalentRing({ ringLinks, attached }) {
  const { ring, links } = ringLinks,
    hydride = polyvalentRingHydride(ring),
    multiplier = VALENCE_MULTIPLIERS[links.length];
  if (!hydride || !multiplier) return null;
  let best = null;
  for (const numbering of ring.numberings) {
    const items = links
        .map((atom, k) => ({ atom, locant: ring.locants[numbering.indexOf(atom)], attached: attached[k] }))
        .sort((a, b) => a.locant - b.locant || a.attached - b.attached),
      key = [items.map(item => item.locant), items.map(item => item.attached)];
    if (!best || compareNumberingKeys(key, best.key) < 0) best = { key, items };
  }
  const { items } = best;
  return {
    name: '(epi' + hydride.name + '[' + items.map(item => item.locant).join(',') + ']' + multiplier + 'il)',
    polyvalent: true,
    composite: false,
    ringLinks: { ...ringLinks, links: items.map(item => item.atom) },
    attached: items.map(item => item.attached),
    valences: [[links.length, links.length]]
  };
}

/* ---------------------------------------------------------------- names and numbering */

const letters = name => name.replace(/[^a-z]/g, '');
/* P-25.4.3.1: the bridges as cited, [{name, composite, bridges}]: in alphanumerical order of their
   names, identical bridges together, their pairs of locants in ascending order. */
function citationGroups(bridges) {
  const groups = new Map();
  for (const bridge of bridges) {
    if (!groups.has(bridge.name))
      groups.set(bridge.name, { name: bridge.name, composite: bridge.composite, bridges: [] });
    groups.get(bridge.name).bridges.push(bridge);
  }
  return [...groups.values()]
    .sort((a, b) => compareText(letters(a.name), letters(b.name)) || compareText(a.name, b.name))
    .map(group => ({
      ...group,
      bridges: group.bridges.sort((a, b) => compareNumberingKeys([a.attached], [b.attached]))
    }));
}
/* P-25.4.3.1, P-25.4.3.2: the bridge prefixes, each with its attachment locants (1,4-epoxi,
   1,4:5,8-dimetano, 1,4:8,5-bis(epoximetano), 9,10-[1,2]benzeno), joined by hyphens. */
const bridgePrefixes = groups => groups.map(bridgePrefix).join('-');
function bridgePrefix(group) {
  const count = group.bridges.length,
    // "bis" before a composite bridge; "di" before a simple one, polyvalent too: di(meteno) (P-25.4.3.1).
    multiplier = count > 1 ? (group.composite ? IUPAC_COMPLEX_MULTIPLIERS : IUPAC_MULTIPLIERS)[count] : '';
  return (
    group.bridges.map(bridge => bridge.attached.map(citeLocant).join(',')).join(':') +
    '-' +
    multiplier +
    group.name
  );
}
/* The components of a bridged system in its name (see fused-rings.js): the bridges of each prefix, then
   those of the fused system. */
function bridgedComponents(groups, atomsOfBridge, fused, name) {
  const components = [];
  let at = 0;
  for (const group of groups) {
    const end = at + bridgePrefix(group).length;
    components.push({
      spans: [[at, end]],
      positions: group.bridges.flatMap(bridge => atomsOfBridge.get(bridge))
    });
    at = end + 1;
  }
  const from = name.length - fused.name.length,
    inside = fused.components?.() ?? [
      { spans: [[0, fused.name.length]], positions: fused.locants.map((_, k) => k) }
    ];
  return [
    ...components,
    ...inside.map(({ spans, positions }) => ({
      spans: spans.map(([start, end]) => [start + from, end + from]),
      positions
    }))
  ];
}
/* P-25.4.4.1: the atoms of a ring bridge in numbering order, as indices of its elements: from the
   atom bonded to the higher-numbered bridgehead, round the ring in the direction that gives the
   lowest locants to (a) the heteroatoms, then (b) the other atom bonded to the fused system. */
/* P-25.4.4, P-25.4.4.1: the atoms of a ring unit in numbering order, with their locants relative
   to the last one before them ({walk, steps}: steps[k] = [integer step, letter]): from `entry`,
   the atom bonded to what was numbered before, round the periphery in the direction that gives
   the lowest locants to (a) the heteroatoms, then (b) `exits`, the other atoms bonded to the rest
   of the system. A fusion atom takes the locant of the atom before it with a letter, as in a fused
   system (P-25.3.3.1.1: 13a). */
function ringWalk(ring, entry, exits) {
  const n = ring.periphery.length,
    start = ring.periphery.indexOf(entry);
  let best = null;
  for (const step of [1, n - 1]) {
    const walk = Array.from({ length: n }, (_, k) => ring.periphery[(start + k * step) % n]),
      steps = [];
    let position = 0,
      letter = 0;
    const values = walk.map(atom => {
      if (ring.degree[atom] > 2) letter++;
      else {
        position++;
        letter = 0;
      }
      steps.push([position, letter]);
      return position + letter * FUSION_LOCANT_STEP;
    });
    const key = [
      walk.flatMap((atom, k) => (ring.elements[atom] === 'C' ? [] : [values[k]])),
      exits.map(exit => values[walk.indexOf(exit)]).sort((a, b) => a - b)
    ];
    if (!best || compareNumberingKeys(key, best.key) < 0) best = { key, walk, steps };
  }
  return best;
}
/* The skeleton of a bridged fused system: the fused system `fused` (a template of fused-rings.js:
   name, vowel, locants, elements, bonds) and its bridges ({units, attached}, as above), as {name,
   base, vowel, locants, elements, bonds, fixedBonds ([a, b, order]: the bonds of chain units and
   those that join units to one another and to the fused system, which keep their order and are
   left out of the hydrogenation), fixedPositions (the atoms of chain units), bridgePositions (all
   bridge atoms), peripheralCount, cited (the bridges in citation order)}, or null when a bridge
   cannot be named or is not attached to two different atoms of the fused system. The atoms of a
   ring unit take part in the hydrogenation, apart from the fused system (P-25.7.1.1). Bridge
   atoms are numbered after the highest locant of the fused system (P-25.4.4): the bridges
   attached to the higher-numbered bridgehead first, at the first difference (P-25.4.5.2), those
   with the same bridgeheads in citation order (P-25.4.5.3); each from the end bonded to its
   higher-numbered bridgehead, unit after unit, a ring as ringWalk gives it. */
export function bridgedSkeleton(fused, bridges) {
  for (const bridge of bridges) {
    const atoms = bridge.chain
      ? [bridge.chain]
      : bridge.ringLinks
        ? []
        : bridge.units.filter(unit => !unit.ring);
    if (
      new Set(bridge.attached.map(loc => (typeof loc === 'number' ? loc : 'id:' + loc.id))).size !==
        bridge.attached.length ||
      atoms.some(unit => unit.orders.length !== unit.atoms.length - 1) ||
      (bridge.chain && bridge.links.length !== bridge.attached.length) ||
      (bridge.ringLinks && bridge.ringLinks.links.length !== bridge.attached.length)
    )
      return null;
  }
  // P-25.4.2.2.1, P-25.4.2.2.2: the link by which an ylidene atom of a polyvalent bridge is
  // double-bonded is that of a form with the most double bonds; where there is a choice, the
  // single bonds (yl) go to the lower locants of the fused system.
  const choices = [[]];
  bridges.forEach((bridge, index) => {
    for (const atom of bridge.chain ? bridge.ylidene : []) {
      const options = bridge.links.flatMap((linked, k) => (linked === atom ? [[index, k]] : []));
      choices.splice(
        0,
        choices.length,
        ...choices.flatMap(choice => options.map(option => [...choice, option]))
      );
    }
  });
  let best = null;
  for (const choice of choices) {
    const skeleton = skeletonWith(fused, bridges, choice);
    if (!skeleton || skeleton.doubleBondCount < 0) continue;
    const key = [
      [skeleton.overbonded],
      [-skeleton.doubleBondCount],
      skeleton.cited.filter(bridge => bridge.polyvalent).flatMap(bridge => bridge.attached)
    ];
    if (!best || compareNumberingKeys(key, best.key) < 0) best = { key, skeleton };
  }
  return best?.skeleton ?? null;
}
/* The most double bonds the skeleton can have (the bonds and positions in `fixed` keep theirs),
   with the pairs `forced` double-bonded: {doubleBondCount (−1 when it cannot have those), overbonded (how many atoms
   have one of those only with a higher bonding number, which their marks tell: 2λ⁵δ²-6,2-(epietanililideno)…)}. */
function mostDoubleBonds(elements, bonds, fixedBonds, fixedPositions, forced) {
  const neighbors = elements.map(() => []),
    matchable = elements.map(() => []),
    fixed = new Set(fixedBonds.map(([a, b]) => Math.min(a, b) + ',' + Math.max(a, b)));
  for (const [a, b] of bonds) {
    neighbors[a].push(b);
    neighbors[b].push(a);
    if (!fixed.has(Math.min(a, b) + ',' + Math.max(a, b))) {
      matchable[a].push(b);
      matchable[b].push(a);
    }
  }
  const able = new Set(
      elements.flatMap((element, k) =>
        !fixedPositions.includes(k) && takesRingDoubleBond(element, neighbors[k].length) ? [k] : []
      )
    ),
    taken = new Set();
  let overbonded = 0;
  for (const k of forced.flat()) {
    if (taken.has(k) || (!able.has(k) && !LAMBDA_ELEMENTS.includes(elements[k])))
      return { doubleBondCount: -1, overbonded };
    if (!able.has(k)) overbonded++;
    taken.add(k);
  }
  const rest = [...able].filter(k => !taken.has(k));
  return {
    doubleBondCount:
      forced.length + maximumMatchingSize(rest, k => matchable[k].filter(other => !taken.has(other))),
    overbonded
  };
}
/* The skeleton with the double links of the ylidene atoms `choice` ([bridge index, link index]),
   or null. The independent bridges (P-25.4.1.8), attached to the fused system only, are numbered
   first; the dependent ones (P-25.4.1.9), attached to atoms of independent bridges too (given as
   locants, or as {id} when the atom is known by its id), then (P-25.4.5.1), and cited before all
   independent ones (P-25.4.3.1). */
function skeletonWith(fused, bridges, choice) {
  const independent = bridges.map(bridge =>
      bridge.attached.every(loc => typeof loc === 'number' && fused.locants.includes(loc))
    ),
    cite = (bridge, index) =>
      bridge.chain
        ? citedPolyvalent(
            bridge,
            choice.filter(([other]) => other === index).map(([, link]) => link)
          )
        : bridge.ringLinks
          ? citedPolyvalentRing(bridge)
          : citedBridge(bridge);
  const state = {
    locants: [...fused.locants],
    elements: [...fused.elements],
    bonds: fused.bonds.map(([a, b]) => [a, b]),
    fixedBonds: [],
    fixedPositions: [],
    bridgePositions: [],
    unsaturated: [],
    forced: [],
    positionOfId: new Map(),
    atomsOfBridge: new Map(),
    next: Math.max(...fused.locants.map(Math.floor))
  };
  const citeAll = indices => {
    const cited = [];
    for (const index of indices) {
      const named = cite(bridges[index], index);
      if (!named) return null;
      cited.push(named);
    }
    return citationGroups(cited);
  };
  const independentGroups = citeAll(bridges.flatMap((_, k) => (independent[k] ? [k] : [])));
  if (!independentGroups) return null;
  const independentOrder = independentGroups.flatMap(group => group.bridges);
  numberBridges(independentOrder, state);
  // The atoms of independent bridges a dependent one is attached to.
  const resolved = bridges.map((bridge, k) => {
    if (independent[k]) return bridge;
    const attached = bridge.attached.map(loc =>
      typeof loc === 'number' ? loc : state.locants[state.positionOfId.get(loc.id)]
    );
    return attached.every(loc => loc !== undefined && state.locants.includes(loc)) &&
      attached.some(loc => !fused.locants.includes(loc))
      ? { ...bridge, attached }
      : null;
  });
  if (resolved.includes(null)) return null;
  const dependentIndices = bridges.flatMap((_, k) => (independent[k] ? [] : [k])),
    dependentCited = [];
  for (const index of dependentIndices) {
    const named = cite(resolved[index], index);
    if (!named) return null;
    dependentCited.push({ ...named, dependent: true });
  }
  const dependentGroups = citationGroups(dependentCited),
    dependentOrder = dependentGroups.flatMap(group => group.bridges);
  numberBridges(dependentOrder, state);
  const prefixes = [dependentGroups, independentGroups]
      .filter(groups => groups.length)
      .map(bridgePrefixes)
      .join('-'),
    name = prefixes + (beginsWithLocant(fused.name) ? '-' : '') + fused.name,
    { locants, elements, bonds, fixedBonds, fixedPositions, bridgePositions, unsaturated, forced } = state;
  return {
    name,
    base: name.slice(0, name.length - fused.vowel.length),
    vowel: fused.vowel,
    locants,
    elements,
    bonds,
    fixedBonds,
    fixedPositions,
    bridgePositions,
    unsaturated,
    peripheralCount: fused.peripheralCount,
    components: () =>
      bridgedComponents([...dependentGroups, ...independentGroups], state.atomsOfBridge, fused, name),
    cited: [...independentOrder, ...dependentOrder],
    ...mostDoubleBonds(elements, bonds, fixedBonds, fixedPositions, forced)
  };
}
/* Adds the atoms of the bridges `ordered` (in citation order) to the skeleton `state`, numbered
   after its highest locant (P-25.4.4): the bridges attached to the higher-numbered bridgehead
   first, at the first difference (P-25.4.5.2), those with the same bridgeheads in citation order
   (P-25.4.5.3); each from the end bonded to its higher-numbered bridgehead, unit after unit, a
   ring as ringWalk gives it, a polyvalent chain from the end bonded to the bridgehead of highest
   locant. */
function numberBridges(ordered, state) {
  const descending = bridge => [...bridge.attached].sort((a, b) => b - a),
    numberingOrder = ordered
      .map((bridge, citation) => ({ bridge, citation }))
      .sort((x, y) => {
        const a = descending(x.bridge),
          b = descending(y.bridge);
        for (let k = 0; k < Math.min(a.length, b.length); k++) if (a[k] !== b[k]) return b[k] - a[k];
        return x.citation - y.citation;
      });
  const { locants, elements, bonds, fixedBonds, fixedPositions, bridgePositions, unsaturated, forced } =
    state;
  let own;
  const addAtom = (element, locant, id) => {
      locants.push(locant);
      elements.push(element);
      bridgePositions.push(locants.length - 1);
      own.push(locants.length - 1);
      if (id !== undefined) state.positionOfId.set(id, locants.length - 1);
      return locants.length - 1;
    },
    bond = (a, b, order = null) => {
      bonds.push([a, b]);
      if (order) fixedBonds.push([a, b, order]);
    },
    head = loc => locants.indexOf(loc);
  for (const { bridge } of numberingOrder) {
    state.atomsOfBridge.set(bridge, (own = []));
    if (bridge.ringLinks) {
      // P-25.4.4: from the ring atom bonded to the bridgehead of highest locant, (b) the other
      // atoms bonded to the fused system with the lowest locants.
      const { ring, links, ids } = bridge.ringLinks,
        top = bridge.attached.indexOf(Math.max(...bridge.attached)),
        { walk, steps } = ringWalk(
          ring,
          links[top],
          links.filter((_, k) => k !== top)
        ),
        base = state.next,
        positions = new Map();
      walk.forEach((atom, k) => {
        const [step, letter] = steps[k];
        positions.set(
          atom,
          addAtom(ring.elements[atom], fusionLocant(base + step, LETTERS[letter - 1] ?? ''), ids?.[atom])
        );
        state.next = Math.max(state.next, base + step);
      });
      for (const [a, b] of ring.bonds) bond(positions.get(a), positions.get(b));
      links.forEach((atom, k) => bond(positions.get(atom), head(bridge.attached[k]), 1));
      continue;
    }
    if (bridge.polyvalent) {
      const n = bridge.chain.atoms.length,
        highest = atom =>
          Math.max(...bridge.links.flatMap((linked, k) => (linked === atom ? [bridge.attached[k]] : []))),
        fromEnd = n > 1 && highest(n - 1) > highest(0),
        indices = Array.from({ length: n }, (_, k) => (fromEnd ? n - 1 - k : k)),
        positions = [];
      for (const index of indices)
        positions[index] = addAtom(bridge.chain.atoms[index], ++state.next, bridge.chain.ids?.[index]);
      const ylidene = new Set(bridge.links.filter((_, k) => bridge.double[k]));
      positions.forEach((position, index) =>
        (ylidene.has(index) ? unsaturated : fixedPositions).push(position)
      );
      for (let k = 0; k + 1 < n; k++) bond(positions[k], positions[k + 1], bridge.chain.orders[k]);
      bridge.links.forEach((index, k) => {
        const pair = [positions[index], head(bridge.attached[k])];
        if (ylidene.has(index)) {
          bond(...pair);
          if (bridge.double[k]) forced.push(pair);
        } else bond(...pair, 1);
      });
      continue;
    }
    const fromHigher = bridge.attached[1] > bridge.attached[0],
      units = fromHigher ? reverseUnits(bridge.units) : bridge.units,
      [start, end] = fromHigher ? [bridge.attached[1], bridge.attached[0]] : bridge.attached;
    let previous = head(start);
    for (const unit of units) {
      if (unit.ring) {
        const { walk, steps } = ringWalk(unit.ring, unit.ends[0], [unit.ends[1]]),
          base = state.next,
          positions = new Map();
        walk.forEach((atom, k) => {
          const [step, letter] = steps[k];
          positions.set(
            atom,
            addAtom(
              unit.ring.elements[atom],
              fusionLocant(base + step, LETTERS[letter - 1] ?? ''),
              unit.ids?.[atom]
            )
          );
          state.next = Math.max(state.next, base + step);
        });
        for (const [a, b] of unit.ring.bonds) bond(positions.get(a), positions.get(b));
        bond(previous, positions.get(unit.ends[0]), 1);
        previous = positions.get(unit.ends[1]);
        continue;
      }
      const positions = unit.atoms.map((element, k) => addAtom(element, ++state.next, unit.ids?.[k]));
      fixedPositions.push(...positions);
      bond(previous, positions[0], 1);
      for (let k = 0; k + 1 < positions.length; k++) bond(positions[k], positions[k + 1], unit.orders[k]);
      previous = positions[positions.length - 1];
    }
    bond(previous, head(end), 1);
  }
}

/* ---------------------------------------------------------------- structure → name */

/* The pieces a set of bridge atoms is made of: the atoms of a chain through atoms with two ring
   bonds go together (all of them belong to the fused system or none does, as a fused atom has two
   ring bonds in it), and each atom with three or more ring bonds is a piece of its own. */
function piecesOf(atoms, neighbors) {
  const pieces = atoms.filter(atom => neighbors(atom).length > 2).map(atom => [atom]),
    seen = new Set();
  for (const atom of atoms) {
    if (neighbors(atom).length !== 2 || seen.has(atom)) continue;
    const piece = [atom];
    seen.add(atom);
    for (const first of neighbors(atom)) {
      let previous = atom,
        current = first;
      while (neighbors(current).length === 2 && !seen.has(current)) {
        piece.push(current);
        seen.add(current);
        const next = neighbors(current).find(other => other !== previous);
        previous = current;
        current = next;
      }
    }
    pieces.push(piece);
  }
  return pieces;
}
/* A function giving the cycle rank (bonds − atoms + connected parts) of a subset of `atoms`, or −1
   when two of its parts have an atom that `stays(atom)`: no smaller subset with them is connected. The
   search of chooseBridgedFusion asks for it at every step, so the bonds are listed once. */
function cycleRankOf(atoms, neighbors) {
  const index = new Map(atoms.map((atom, k) => [atom, k])),
    adjacent = atoms.map(atom =>
      neighbors(atom).flatMap(other => (index.has(other) ? [index.get(other)] : []))
    ),
    // The search in which each atom was last seen in the subset, and last reached.
    present = new Uint32Array(atoms.length),
    reached = new Uint32Array(atoms.length),
    todo = [];
  let search = 0;
  return (kept, stays) => {
    search++;
    for (const atom of kept) present[index.get(atom)] = search;
    let ends = 0,
      parts = 0,
      staying = 0;
    for (let start = 0; start < atoms.length; start++) {
      if (present[start] !== search || reached[start] === search) continue;
      parts++;
      let partStays = false;
      reached[start] = search;
      todo.push(start);
      while (todo.length) {
        const current = todo.pop();
        partStays ||= stays(atoms[current]);
        for (const other of adjacent[current]) {
          if (present[other] !== search) continue;
          ends++;
          if (reached[other] === search) continue;
          reached[other] = search;
          todo.push(other);
        }
      }
      if (partStays && ++staying > 1) return -1;
    }
    return ends / 2 - kept.size + parts;
  };
}
/* The units of a bridge (a connected set of atoms `part` outside the fused system), from `first`,
   the atom bonded to the bridgehead `from`, or null when it is not a sequence of units each
   joined by single bonds to the next by two different atoms (a ring) or one (a chain atom).
   Rings are the sets of atoms joined by ring bonds of the part (bonds on a cycle within it); a
   ring with no bridge name here makes the bridge one not named here. Returns {units, last (the
   atom bonded to the other bridgehead), to (that bridgehead)}. */
function bridgeUnits(part, first, from, neighbors, inFused, orderOf, elementOf, context) {
  const inside = new Set(part),
    own = atom => neighbors(atom).filter(other => inside.has(other)),
    // A bond of the part on a cycle within it: its atoms stay joined without it.
    onCycle = (a, b) => {
      const seen = new Set([a]),
        todo = [a];
      while (todo.length) {
        const atom = todo.pop();
        for (const other of own(atom)) {
          if ((atom === a && other === b) || seen.has(other)) continue;
          if (other === b) return true;
          seen.add(other);
          todo.push(other);
        }
      }
      return false;
    };
  // The ring (or the single atom) each atom of the part belongs to.
  const groupOf = new Map();
  for (const atom of part) {
    if (groupOf.has(atom)) continue;
    const group = [atom];
    groupOf.set(atom, group);
    for (let k = 0; k < group.length; k++)
      for (const other of own(group[k]))
        if (!groupOf.has(other) && onCycle(group[k], other)) {
          groupOf.set(other, group);
          group.push(other);
        }
  }
  const units = [],
    visited = new Set();
  let entry = first,
    before = from;
  for (;;) {
    const group = groupOf.get(entry),
      exits = group.flatMap(atom =>
        neighbors(atom)
          .filter(other => (inside.has(other) ? groupOf.get(other) !== group : inFused(other)))
          .map(other => [atom, other])
      ),
      onward = exits.filter(([atom, other]) => !(atom === entry && other === before));
    if (exits.length !== 2 || onward.length !== 1 || group.some(atom => visited.has(atom))) return null;
    group.forEach(atom => visited.add(atom));
    const [[exit, after]] = onward;
    if (group.length === 1) {
      const last = units[units.length - 1];
      if (last && !last.ring) {
        last.orders.push(orderOf(before, entry));
        last.atoms.push(elementOf(entry));
        last.ids.push(entry);
      } else {
        if (units.length && orderOf(before, entry) !== 1) return null;
        units.push({ atoms: [elementOf(entry)], orders: [], ids: [entry] });
      }
    } else {
      if (entry === exit || (units.length && orderOf(before, entry) !== 1)) return null;
      const index = new Map(group.map((atom, k) => [atom, k])),
        bonds = group.flatMap(atom =>
          own(atom)
            .filter(other => groupOf.get(other) === group && atom < other)
            .map(other => [index.get(atom), index.get(other)])
        ),
        ring = ringComponent(group.map(elementOf), bonds, context);
      if (!ring) return null;
      units.push({ ring, ends: [index.get(entry), index.get(exit)], ids: group });
    }
    if (!inside.has(after)) return visited.size === part.length ? { units, last: exit, to: after } : null;
    before = exit;
    entry = after;
  }
}
/* A polyvalent bridge (P-25.4.1.7) in a part: an unbranched chain of atoms, of one element (a
   simple bridge) or of several (a composite one, P-25.4.2.3), each atom with its links to the
   fused system, an atom double-bonded to one of them being an ylidene one; {chain, links (chain
   indices), ylidene, heads (per link, the atom of the fused system)} or null. */
function polyvalentPart(part, anchor, neighbors, orderOf, elementOf) {
  const inside = new Set(part),
    own = atom => neighbors(atom).filter(other => inside.has(other)),
    ends = part.filter(atom => own(atom).length < 2);
  if (part.some(atom => own(atom).length > 2) || (part.length > 1 && ends.length !== 2)) return null;
  const chain = [ends[0] ?? part[0]];
  while (chain.length < part.length) {
    const next = own(chain[chain.length - 1]).find(other => !chain.includes(other));
    if (next === undefined) return null;
    chain.push(next);
  }
  const orders = chain.slice(1).map((atom, k) => orderOf(chain[k], atom)),
    links = [],
    heads = [],
    ylidene = [];
  for (const [index, atom] of chain.entries()) {
    const outside = neighbors(atom).filter(anchor),
      doubleCount = outside.filter(other => orderOf(atom, other) === 2).length,
      chainDouble = [orders[index - 1], orders[index]].includes(2);
    if (outside.some(other => ![1, 2].includes(orderOf(atom, other))) || doubleCount > 1) return null;
    if (doubleCount && chainDouble) return null;
    if (doubleCount) ylidene.push(index);
    for (const other of outside) {
      links.push(index);
      heads.push(other);
    }
  }
  return { chain: { atoms: chain.map(elementOf), orders, ids: chain }, links, ylidene, heads };
}
/* A polyvalent ring bridge (P-25.4.2.2.2) in a part: one ring (not a fused system) joined to the
   fused system by three or more single bonds, {ringLinks: {ring, links (the local atom of each
   link), ids}, heads (per link, the atom of the fused system)}, or null. */
function polyvalentRing(piece, anchor, neighbors, orderOf, elementOf, context) {
  const inside = new Set(piece),
    own = atom => neighbors(atom).filter(other => inside.has(other));
  if (piece.length < 3 || piece.some(atom => own(atom).length !== 2)) return null;
  const index = new Map(piece.map((atom, k) => [atom, k])),
    bonds = piece.flatMap(atom =>
      own(atom)
        .filter(other => atom < other)
        .map(other => [index.get(atom), index.get(other)])
    ),
    links = [],
    heads = [];
  for (const atom of piece)
    for (const other of neighbors(atom).filter(anchor)) {
      if (orderOf(atom, other) !== 1) return null;
      links.push(index.get(atom));
      heads.push(other);
    }
  if (links.length < 3) return null;
  const ring = ringComponent(piece.map(elementOf), bonds, context);
  return ring && polyvalentRingHydride(ring) ? { ringLinks: { ring, links, ids: piece }, heads } : null;
}
/* The valence of a bridge as polyvalentPart gives it: its single bonds to the fused system, and
   two for each double one; three or more make it polyvalent (P-25.4.1.7). */
const valenceOf = bridge =>
  bridge.chain
    ? bridge.links.length + bridge.ylidene.length
    : bridge.ringLinks
      ? bridge.ringLinks.links.length
      : 2;
/* A connected set of bridge atoms `piece` as one bridge attached to the atoms `anchor` admits
   (bonds to other atoms are left out): divalent, {units, ends: [a, b] (the anchors it is bonded
   to)}, or polyvalent, as polyvalentPart gives it; or null. */
function pieceBridge(piece, anchor, neighbors, orderOf, elementOf, context) {
  const outside = item => neighbors(item).filter(anchor),
    linked = piece.filter(item => outside(item).length),
    heads = linked.flatMap(outside),
    divalent =
      heads.length === 2 &&
      heads[0] !== heads[1] &&
      (piece.length === 1 || linked.length === 2) &&
      bridgeUnits(piece, linked[0], heads[0], neighbors, anchor, orderOf, elementOf, context);
  if (
    divalent &&
    divalent.to === heads[1] &&
    orderOf(linked[0], heads[0]) === 1 &&
    orderOf(divalent.last, heads[1]) === 1 &&
    divalent.units.every(unit => unit.ring || bridgeComponents(unit.atoms, unit.orders))
  )
    return { units: divalent.units, ends: heads };
  // A chain joined by two single bonds whose simple bridges are joined by a double bond is named
  // from them as polyvalent ones ((azenometeno), P-25.4.2.3.1), though it is not a polyvalent
  // bridge itself.
  const polyvalent = polyvalentPart(piece, anchor, neighbors, orderOf, elementOf);
  if (polyvalent) return valenceOf(polyvalent) >= 3 || polyvalent.links.length === 2 ? polyvalent : null;
  return polyvalentRing(piece, anchor, neighbors, orderOf, elementOf, context);
}
// Bounds on the dependent bridges looked for in one part: its atoms, the sets examined.
const MAX_DEPENDENT_PART = 14,
  MAX_DEPENDENT_SETS = 2000;
/* P-25.4.1.9: the ways a part that is not one bridge is an independent bridge, attached to the
   fused system (`kept`) only, with dependent bridges, each attached to atoms of the independent
   one and maybe of the fused system: [[independent, ...dependents]], the dependent ones with
   `dependent: true`. A dependent bridge cannot be part of a larger bridge, which the part as a
   whole would be. */
function dependentSplits(part, kept, neighbors, orderOf, elementOf, context) {
  if (part.length > MAX_DEPENDENT_PART) return [];
  const inside = new Set(part),
    own = atom => neighbors(atom).filter(other => inside.has(other)),
    splits = [],
    seen = new Set();
  let examined = 0;
  // Connected sets of the part's atoms, grown one neighbour at a time from each atom.
  function grow(set) {
    const key = [...set].sort((a, b) => a - b).join();
    if (seen.has(key) || ++examined > MAX_DEPENDENT_SETS) return;
    seen.add(key);
    if (set.size < part.length) {
      const independent = pieceBridge(
        [...set],
        atom => kept.has(atom),
        neighbors,
        orderOf,
        elementOf,
        context
      );
      if (independent) {
        const rest = part.filter(atom => !set.has(atom)),
          anchor = atom => kept.has(atom) || set.has(atom),
          dependents = [],
          done = new Set();
        let valid = true;
        for (const atom of rest) {
          if (done.has(atom)) continue;
          const piece = [atom];
          done.add(atom);
          for (let p = 0; p < piece.length; p++)
            for (const other of own(piece[p]))
              if (!set.has(other) && !done.has(other)) {
                done.add(other);
                piece.push(other);
              }
          const bridge = pieceBridge(piece, anchor, neighbors, orderOf, elementOf, context);
          if (!bridge) {
            valid = false;
            break;
          }
          dependents.push({ ...bridge, dependent: true, size: piece.length });
        }
        if (valid) splits.push([independent, ...dependents]);
      }
    }
    for (const atom of set)
      for (const other of own(atom)) if (!set.has(other)) grow(new Set([...set, other]));
  }
  for (const atom of part) grow(new Set([atom]));
  return splits;
}
/* The Kekulé structures of a ring system (its atoms `atoms`, as orderOf gives one) that differ
   in the double bonds of the bridge part `part` (outside the fused system `kept`): one structure
   of the whole (as an orderOf) per way of pairing the part's atoms that have a double bond, with
   one another or with an atom of the fused system, among those with the fewest double bonds to
   the fused system. The bridges are named from each, as the choice between them is one of the
   criteria of P-25.4.3.4.2 ((h): 8,7-(azenoeteno), not (azenoetanodi-ilideno)). Just orderOf when
   the part has no double bond. */
function bridgeKekuleForms(part, atoms, kept, neighbors, orderOf) {
  const doublesAt = new Map(
      atoms.map(atom => [atom, neighbors(atom).filter(other => orderOf(atom, other) === 2).length])
    ),
    unsaturated = atoms.filter(atom => doublesAt.get(atom)),
    able = new Set(unsaturated),
    inPart = new Set(part),
    own = part.filter(atom => able.has(atom));
  if (!own.length || own.some(atom => doublesAt.get(atom) > 1)) return [orderOf];
  // Per atom of the part, its partner in the part or 'out' (an atom of the fused system).
  const partner = new Map(),
    allowed = (a, b) =>
      [
        [a, b],
        [b, a]
      ].every(([x, y]) => !inPart.has(x) || (partner.get(x) === 'out' ? kept.has(y) : partner.get(x) === y));
  let forms = [],
    fewest = Infinity;
  (function assign(k) {
    while (k < own.length && partner.has(own[k])) k++;
    if (k === own.length) {
      const outside = own.filter(atom => partner.get(atom) === 'out').length;
      if (outside > fewest) return;
      const matching = perfectMatching(
        unsaturated,
        atom => neighbors(atom).filter(other => able.has(other) && allowed(atom, other)),
        atom => doublesAt.get(atom)
      );
      if (!matching) return;
      if (outside < fewest) [fewest, forms] = [outside, []];
      const doubles = new Set(matching.flatMap(([a, b]) => [a + ',' + b, b + ',' + a]));
      forms.push((a, b) => (doubles.has(a + ',' + b) ? 2 : 1));
      return;
    }
    const atom = own[k];
    for (const other of neighbors(atom))
      if (inPart.has(other) && able.has(other) && !partner.has(other)) {
        partner.set(atom, other).set(other, atom);
        assign(k + 1);
        partner.delete(atom);
        partner.delete(other);
      }
    if (neighbors(atom).some(other => kept.has(other) && able.has(other))) {
      partner.set(atom, 'out');
      assign(k + 1);
      partner.delete(atom);
    }
  })(0);
  return forms.length ? forms : [orderOf];
}
/* The bridges the atoms outside `kept` form: {options, unknown, unknownPolyvalent}. options lists,
   per part, the ways it is named here, each a list of bridges: divalent, {units, ends: [a, b] (the
   atoms they are bonded to)}, or polyvalent, as polyvalentPart gives them, the dependent ones
   (dependentSplits) with `dependent: true`; unknown counts the parts named in no way here,
   unknownPolyvalent those of them bonded to the fused system by three or more bonds. A part is
   read in each of its Kekulé structures (bridgeKekuleForms); one that is a polyvalent bridge as a
   whole may also be an independent bridge with dependent ones, which has fewer polyvalent bridges
   (P-25.4.3.4.2 (e)). */
function bridgeParts(atoms, kept, neighbors, orderOf, elementOf, context) {
  const options = [],
    seen = new Set();
  let unknown = 0,
    unknownPolyvalent = 0;
  for (const atom of atoms) {
    if (kept.has(atom) || seen.has(atom)) continue;
    const part = [atom];
    seen.add(atom);
    for (let p = 0; p < part.length; p++)
      for (const other of neighbors(part[p]))
        if (!kept.has(other) && !seen.has(other)) {
          seen.add(other);
          part.push(other);
        }
    const ways = [];
    for (const orders of bridgeKekuleForms(part, atoms, kept, neighbors, orderOf)) {
      const whole = pieceBridge(part, other => kept.has(other), neighbors, orders, elementOf, context);
      if (whole) ways.push([whole]);
      if (!whole || valenceOf(whole) >= 3)
        ways.push(...dependentSplits(part, kept, neighbors, orders, elementOf, context));
    }
    if (ways.length) {
      options.push(ways);
      continue;
    }
    unknown++;
    if (part.flatMap(item => neighbors(item).filter(other => kept.has(other))).length > 2)
      unknownPolyvalent++;
  }
  return { options, unknown, unknownPolyvalent };
}
/* P-44.2.2.2.3 (c), (d): the fusion descriptors of a fused name (furo[3,4-b]pirano,
   pirido[1′,2′:1,2]imidazo[4,5-b]quinoxalina), as [letters, numbers] in the order written; the
   brackets of heteroatom locants ([1,3]dioxolo) and of an annulene ([8]anuleno) are not
   descriptors. A retained name has none. */
function fusionDescriptorKey(name) {
  const letterCodes = [],
    numbers = [];
  for (const [, inside] of name.matchAll(/\[([^[\]]*)\]/g)) {
    if (!/[a-z:]/.test(inside)) continue;
    for (const letter of inside.match(/[a-z]/g) ?? []) letterCodes.push(letter.charCodeAt(0));
    for (const number of inside.match(/\d+/g) ?? []) numbers.push(Number(number));
  }
  return [letterCodes, numbers];
}
/* P-25.4.3.4.2 (d), P-44.2.1, P-44.2.2.2.3: the seniority of a fused system as a key to minimize:
   nitrogen, the earliest heteroatom, more heteroatoms of each kind in order, larger rings at the
   first difference, more rings in a horizontal row, lower locants for the heteroatoms (the reason
   P-25.4.3.4.2 (d) gives for [4,1,2]benzoxadiazina), lower letters, then lower numbers in the
   fusion descriptors. The seniority of the components (P-44.2.2.2.3 (e)) is not applied: a tie
   left between different names is refused. */
function seniorityKey(template, { ringSizes, rowLength }) {
  const elements = template.elements.filter(element => element !== 'C'),
    earliest = RING_HETEROATOMS_C.findIndex(element => elements.includes(element));
  return [
    [elements.includes('N') ? 0 : 1, earliest < 0 ? RING_HETEROATOMS_C.length : earliest],
    RING_HETEROATOMS_G.map(element => -elements.filter(item => item === element).length),
    ringSizes.map(size => -size),
    [-rowLength],
    template.locants.filter((_, k) => template.elements[k] !== 'C').sort((a, b) => a - b),
    ...fusionDescriptorKey(template.name)
  ];
}
/* Whether a ring system without a fusion name here may have one: it has the shape of a fused
   system that fusion nomenclature can orient on its lattice (P-25.3.2.3), and its elements or ring
   sizes are beyond those the fusion names here provide, or it has a large ring they do not orient. Within them, a system named by no fusion
   name is one fusion nomenclature does not name, which bridges describe (P-25.4.1.2 (e),
   1,12-etenobenzo[4,5]ciclo-hepta[1,2,3-de]naftaleno). */
function mayHaveFusionName(atoms, neighbors, elementOf) {
  const numbered = numberFusedSystem(atoms, neighbors, elementOf, { peri: true });
  if (!numbered)
    return Boolean(fusedSystemRings(atoms, neighbors, true)?.some(ring => ring.length > MAX_DRAWN_RING));
  const sizes = numbered.rings.map(ring => ring.length),
    elements = atoms.map(elementOf);
  return !(sizes.length === 2 ? inBicyclicFusionScope : inPolycyclicFusionScope)(sizes, elements);
}
/* P-25.4.3.4.2 (h): after the most divalent bridges, the lowest valences of the simple bridges:
   "diyl" before "ylylidene", "triyl", "diylidene", "diylylidene", "tetrayl" (the valence, then the
   free valences), the highest first, as a key (lower is preferred). */
const simpleBridgeValences = cited =>
  cited
    .flatMap(bridge => bridge.valences ?? [[2, 2]])
    .map(([valence, bonds]) => valence * 100 + bonds)
    .sort((a, b) => b - a);
/* P-27.1.1: whether a ring system has the closed cage of a fullerene, atoms bonded to three or more others of it, of
   twenty at least; such cages have names of their own, not provided. In a fused system the atoms at the edge have two
   ring bonds, and taking them off one after the other leaves nothing. */
function isFullereneCage(atoms, neighbors) {
  const cage = new Set(atoms),
    within = atom => neighbors(atom).filter(other => cage.has(other)),
    loose = atoms.filter(atom => within(atom).length < 3);
  for (const atom of loose) {
    if (!cage.delete(atom)) continue;
    loose.push(...within(atom).filter(other => within(other).length < 3));
  }
  return cage.size >= MIN_FULLERENE;
}
const MIN_FULLERENE = 20;
// Bound on the sets of bridge atoms examined for one ring system.
const MAX_BRIDGE_SETS = 50000;
/* P-25.4.3.4: the bridged fused system a ring system is named as, as bridgedSkeleton gives it, or
   null. `neighbors(atom)` gives the ring bonds of the system, `orderOf(a, b)` the order
   of a bond, `elementOf(atom)` the element. `context` gives the fused systems: fusedMatches(atoms,
   neighbors, elementOf) → [{template, numberings}] (the templates a ring system matches, each
   numbering listing the atoms in the order of the template's positions), shape(template) →
   {ringSizes (descending), rowLength} and prefixOf(template) → the fusion prefix of a fused system
   with a name of its own, which may be a bridge, or null.

   The fused system is what is left when bridge atoms are removed (sets of pieces, piecesOf), with
   the shape of a fused system and two rings of five or more members (P-52.2.4.1). A system or a
   part that may have a fusion name not provided here (mayHaveFusionName) is refused. The bridges
   are read in the Kekulé structures with the fewest double bonds between a bridge and the fused
   system (kekuleOrders, bridgeKekuleForms), so that a drawing does not make a divalent bridge
   polyvalent. A part of the bridge atoms may also be an independent bridge with dependent ones
   (dependentSplits). It is chosen by the criteria of P-25.4.3.4.2 (a) most rings, (b) most atoms,
   (c) fewest heteroatoms, (d) the senior system, (e) fewest polyvalent bridges, (f) fewest
   dependent bridges, (g) fewest atoms in them, (h) most divalent bridges, then the lowest valences of the simple bridges, (i) the lowest
   attachment locants, of the independent bridges, then of the dependent ones (P-25.4.3.3: all
   together, then in order of citation; P-25.4.3.2.2: numerical order when there is a choice,
   1,4-(epoximetano), not 4,1-), (j) the most double bonds in the fused system; then
   P-44.2.2.2.4 (f), (g) the lowest locants for the heteroatoms of the bridges, all together, then
   by seniority, and (h) the fewest composite bridges. A candidate that cannot be named here (a
   fused part without a name here, a bridge of another kind or without a name) and is not behind
   the chosen one in (a)–(e) makes the whole refused, as the name might be its. The skeleton is `replaced` when it is
   that of the hydrocarbon, whose name takes "a" prefixes (P-25.5.1.2).
 */
export function chooseBridgedFusion(systemAtoms, neighbors, orderOf, elementOf, context) {
  const atoms = [...systemAtoms];
  if (isFullereneCage(atoms, neighbors) || mayHaveFusionName(atoms, neighbors, elementOf)) return null;
  const pieces = piecesOf(atoms, neighbors),
    named = [],
    unnamed = [];
  // The most rings of a fused system found so far, and its most atoms with as many rings.
  let bestRank = 2,
    bestAtoms = 0,
    examined = 0;
  const evaluate = kept => {
    const list = atoms.filter(atom => kept.has(atom));
    if (list.some(atom => degree.get(atom) < 2)) return;
    const neighborsIn = new Map(list.map(atom => [atom, neighbors(atom).filter(other => kept.has(other))])),
      keptNeighbors = atom => neighborsIn.get(atom);
    const rings = fusedSystemRings(list, keptNeighbors, true);
    // P-52.2.4.1: a fused system has a fusion name only with two rings of five or more members.
    if (!rings || rings.filter(ring => ring.length >= 5).length < 2) return;
    const heteroatoms = list.filter(atom => elementOf(atom) !== 'C').length,
      shapeKey = [[-rings.length], [-list.length], [heteroatoms]],
      own = context.fusedMatches(list, keptNeighbors, elementOf),
      mayBeNamed = own.length !== 1 && mayHaveFusionName(list, keptNeighbors, elementOf),
      // P-25.5.1.2: a fused system that only skeletal replacement names is bridged as its hydrocarbon, the
      // heteroatoms of the bridges replacements too.
      replaced = !own.length && !mayBeNamed && heteroatoms > 0,
      symbolOf = replaced ? () => 'C' : elementOf,
      matches = replaced ? context.fusedMatches(list, keptNeighbors, symbolOf) : own;
    // One that has no fusion name does not keep those of fewer rings out.
    if (matches.length !== 1 && !mayBeNamed) return;
    if (rings.length > bestRank) {
      bestRank = rings.length;
      bestAtoms = 0;
      named.length = 0;
      unnamed.length = 0;
    }
    if (rings.length === bestRank) bestAtoms = Math.max(bestAtoms, list.length);
    if (mayBeNamed) {
      unnamed.push(shapeKey);
      return;
    }
    const { template, numberings } = matches[0],
      fusedKey = [...shapeKey, [replaced ? 1 : 0], ...seniorityKey(template, context.shape(template))],
      // The double bonds of a Kekulé structure with none between a bridge and the fused system,
      // when there is one: the bridges are then divalent whatever form the structure is drawn in.
      orderIn = kekuleOrders(atoms, neighbors, orderOf, (a, b) => kept.has(a) === kept.has(b)) ?? orderOf,
      { options, unknown, unknownPolyvalent } = bridgeParts(
        atoms,
        kept,
        neighbors,
        orderIn,
        symbolOf,
        context
      );
    if (unknown) {
      // A part bonded by three or more bonds is counted as one polyvalent bridge at least
      // (P-25.4.3.4.2 (e)).
      const known = options.map(ways =>
        Math.min(...ways.map(bridges => bridges.filter(b => valenceOf(b) >= 3).length))
      );
      unnamed.push([...fusedKey, [known.reduce((sum, n) => sum + n, 0) + unknownPolyvalent]]);
      return;
    }
    const doubles = list.reduce(
      (sum, atom) =>
        sum + keptNeighbors(atom).filter(other => atom < other && orderIn(atom, other) === 2).length,
      0
    );
    // Every way of naming the parts together (one way per part).
    let combinations = [[]];
    for (const ways of options) {
      combinations = combinations.flatMap(chosen => ways.map(bridges => [...chosen, ...bridges]));
      if (combinations.length > MAX_DEPENDENT_SETS) {
        unnamed.push(fusedKey);
        return;
      }
    }
    for (const parts of combinations) {
      // P-25.4.3.4.2 (e) the fewest polyvalent bridges, (f) the fewest dependent ones, (g) the
      // fewest atoms in them, (h) the most divalent bridges.
      const polyvalent = parts.filter(part => valenceOf(part) >= 3).length,
        dependents = parts.filter(part => part.dependent),
        bridgeCounts = [
          [polyvalent],
          [dependents.length],
          [dependents.reduce((sum, part) => sum + part.size, 0)],
          [-(parts.length - polyvalent)]
        ];
      for (const numbering of numberings) {
        const locantOf = atom => (kept.has(atom) ? template.locants[numbering.indexOf(atom)] : { id: atom }),
          bridges = parts.map(part =>
            part.ringLinks
              ? { ringLinks: part.ringLinks, attached: part.heads.map(locantOf) }
              : part.chain
                ? {
                    chain: part.chain,
                    links: part.links,
                    ylidene: part.ylidene,
                    attached: part.heads.map(locantOf)
                  }
                : { units: part.units, attached: part.ends.map(locantOf) }
          ),
          skeleton = bridgedSkeleton(template, bridges);
        if (!skeleton) {
          unnamed.push([...fusedKey, ...bridgeCounts]);
          continue;
        }
        // (i) the lowest locants for the attachments, of the independent bridges first, then of
        // the dependent ones (P-25.4.3.3: as a set, then in order of citation).
        const attachmentsOf = list => list.flatMap(bridge => bridge.attached),
          independentAt = attachmentsOf(skeleton.cited.filter(bridge => !bridge.dependent)),
          dependentAt = attachmentsOf(skeleton.cited.filter(bridge => bridge.dependent)),
          sorted = list => [...list].sort((a, b) => a - b),
          bridgeHeteroatoms = skeleton.bridgePositions.filter(k => skeleton.elements[k] !== 'C');
        named.push({
          skeleton: { ...skeleton, replaced },
          key: [
            ...fusedKey,
            ...bridgeCounts,
            simpleBridgeValences(skeleton.cited),
            sorted(independentAt),
            sorted(dependentAt),
            independentAt,
            dependentAt,
            [-doubles],
            bridgeHeteroatoms.map(k => skeleton.locants[k]).sort((a, b) => a - b),
            BRIDGE_HETEROATOM_ORDER.flatMap(element =>
              bridgeHeteroatoms
                .filter(k => skeleton.elements[k] === element)
                .map(k => skeleton.locants[k])
                .sort((a, b) => a - b)
            ),
            [skeleton.cited.filter(bridge => bridge.composite).length]
          ]
        });
      }
    }
  };
  // Every set of pieces whose removal can leave as many rings as the best found so far, and as
  // many atoms when no more rings (P-25.4.3.4.2 (a), (b): removing more pieces leaves no more of
  // either). An atom of a piece passed over stays: once it has fewer than two bonds left, no set
  // that includes the pieces removed so far leaves a ring system.
  const kept = new Set(atoms),
    rankOf = cycleRankOf(atoms, neighbors),
    // The bonds of each atom to those kept.
    degree = new Map(atoms.map(atom => [atom, neighbors(atom).length])),
    pieceOf = new Map(pieces.flatMap((piece, k) => piece.map(atom => [atom, k]))),
    remove = piece => {
      for (const atom of piece) {
        kept.delete(atom);
        for (const other of neighbors(atom)) degree.set(other, degree.get(other) - 1);
      }
    },
    restore = piece => {
      for (const atom of piece) {
        kept.add(atom);
        for (const other of neighbors(atom)) degree.set(other, degree.get(other) + 1);
      }
    },
    // Whether an atom that stays, next to piece k just removed, was left without a ring.
    leavesLooseEnd = k =>
      pieces[k].some(atom =>
        neighbors(atom).some(other => kept.has(other) && degree.get(other) < 2 && !(pieceOf.get(other) > k))
      );
  let exhausted = false;
  (function visit(from) {
    for (let k = from; k < pieces.length && !exhausted; k++) {
      remove(pieces[k]);
      const rank = leavesLooseEnd(k) ? -1 : rankOf(kept, atom => !(pieceOf.get(atom) > k));
      if (rank > bestRank || (rank === bestRank && kept.size >= bestAtoms)) {
        if (++examined > MAX_BRIDGE_SETS) exhausted = true;
        else {
          evaluate(kept);
          visit(k + 1);
        }
      }
      restore(pieces[k]);
      if (pieces[k].some(atom => degree.get(atom) < 2)) return;
    }
  })(0);
  if (exhausted || !named.length) return null;
  named.sort((x, y) => compareNumberingKeys(x.key, y.key));
  const [best] = named,
    behind = key => compareNumberingKeys(key, best.key.slice(0, key.length)) > 0;
  if (!unnamed.every(behind)) return null;
  // Candidates still tied with different names would need the seniority of the components of
  // their fused systems (P-44.2.2.2.3 (e)), not applied.
  const tied = named.filter(item => !compareNumberingKeys(item.key, best.key));
  return new Set(tied.map(item => item.skeleton.name)).size > 1 ? null : best.skeleton;
}

/* ---------------------------------------------------------------- name → bridges */

// Groups of attachment locants, two for a divalent bridge, more for a polyvalent one, separated
// by colons for identical bridges (1,4:5,8-, 4,5,12-).
const LOCANT_GROUPS = new RegExp(
    `^(${LOCANT_PATTERN}(?:,${LOCANT_PATTERN})+(?::${LOCANT_PATTERN}(?:,${LOCANT_PATTERN})+)*)-`
  ),
  HYDROCARBON_ROOTS = IUPAC_ROOTS.map(([stem]) => stem).join('|'),
  SATURATED_HYDROCARBON = new RegExp(`^(${HYDROCARBON_ROOTS})ano`),
  UNSATURATED_HYDROCARBON = new RegExp(`^(${HYDROCARBON_ROOTS})(a?)\\[(\\d+(?:,\\d+)*)\\]([a-z]*?)eno`),
  RING_LOCANTS = /^\[(\d+),(\d+)\]/,
  RING_STEM = /^(\[\d+(?:,\d+)*\])?([a-z]+)/;
const ROOT_LENGTHS = new Map(IUPAC_ROOTS);
// The longest name of a ring bridge read, without its locants (tiopirano, benzofurano…).
const MAX_RING_BRIDGE_STEM = 24;
/* The simple chain bridges that may be spelled at `at`: [{end, component: {element, size,
   doubles}}]. */
function componentsAt(text, at, first) {
  const rest = text.slice(at),
    found = [];
  for (const entry of HETEROATOM_BRIDGES) {
    const name = first ? entry.name : entry.inComposite;
    if (rest.startsWith(name))
      found.push({
        end: at + name.length,
        component: { element: entry.element, size: entry.size, doubles: entry.doubles }
      });
  }
  if (rest.startsWith('eteno'))
    found.push({ end: at + 5, component: { element: 'C', size: 2, doubles: [1] } });
  const saturated = SATURATED_HYDROCARBON.exec(rest);
  if (saturated)
    found.push({
      end: at + saturated[0].length,
      component: { element: 'C', size: ROOT_LENGTHS.get(saturated[1]), doubles: [] }
    });
  const unsaturated = UNSATURATED_HYDROCARBON.exec(rest);
  if (unsaturated) {
    const size = ROOT_LENGTHS.get(unsaturated[1]),
      doubles = unsaturated[3].split(',').map(Number),
      multiplier = doubles.length > 1 ? IUPAC_MULTIPLIERS[doubles.length] : '';
    if (
      unsaturated[4] === multiplier &&
      Boolean(unsaturated[2]) === doubles.length > 1 &&
      doubles.every(loc => loc >= 1 && loc < size)
    )
      found.push({ end: at + unsaturated[0].length, component: { element: 'C', size, doubles } });
  }
  return found;
}
/* The rings a stem may name as a bridge (without "epi" and its locants): [{elements, bonds}], a
   monocycle in locant order, a fused system as its template. */
function ringsNamed(stem, heteroLocants, context) {
  const rings = [],
    monocycle = elements => ({
      elements,
      bonds: elements.map((_, k) => [k, (k + 1) % elements.length])
    });
  if (!heteroLocants && stem === 'benzeno') rings.push(monocycle(Array(6).fill('C')));
  const size = !heteroLocants && carbocyclePrefixSize(stem);
  if (size) rings.push(monocycle(Array(size).fill('C')));
  if (!stem.endsWith('o')) return rings;
  const locants = heteroLocants ? heteroLocants.slice(1, -1).split(',').map(Number) : null;
  for (const name of new Set([stem, stem.slice(0, -1) + 'a', stem.slice(0, -1)])) {
    const elements = readHeteromonocycleComponent(name, locants);
    if (elements) rings.push(monocycle(elements));
    const template = context.templateNamed((locants ? locants.join(',') + '-' : '') + name);
    if (template && template.bonds.length > template.size)
      rings.push({ elements: template.elements, bonds: template.bonds });
  }
  return rings;
}
/* The ring bridges that may be spelled at `at` ([1,2]benzeno, [2,3]epipirano,
   [3,4]epi[1,2,4]triazolo, [1,8]naftaleno, [1,3]epindeno): [{end, ring, ends}], the ends being
   the atoms with the two locants as cited. Only the spelling ringComponent gives is read. */
function ringBridgesAt(text, at, context) {
  const pair = RING_LOCANTS.exec(text.slice(at));
  if (!pair) return [];
  const after = at + pair[0].length,
    found = [];
  for (const epi of ['', 'ep', 'epi']) {
    if (!text.startsWith(epi, after)) continue;
    const match = RING_STEM.exec(text.slice(after + epi.length));
    if (!match) continue;
    const [, heteroLocants = ''] = match,
      start = after + epi.length + heteroLocants.length;
    for (let length = 3; length <= Math.min(match[2].length, MAX_RING_BRIDGE_STEM); length++) {
      const stem = text.slice(start, start + length);
      for (const { elements, bonds } of ringsNamed(stem, heteroLocants, context)) {
        const ring = ringComponent(elements, bonds, context);
        if (!ring || ring.name !== epi + heteroLocants + stem) continue;
        // Its local atoms are in locant order (a monocycle) or in the order of its template's
        // positions (a fused system), the numbering its locants are cited in.
        const ends = [+pair[1], +pair[2]].map(loc => ring.locants.indexOf(loc));
        if (ends.some(end => end < 0) || ends[0] === ends[1]) continue;
        found.push({ end: start + length, ring, ends });
      }
    }
  }
  return found;
}
const VALENCE_COUNTS = Object.fromEntries(
    Object.entries(VALENCE_MULTIPLIERS).map(([count, multiplier]) => [multiplier, +count])
  ),
  VALENCE_SUFFIX =
    /^(?:(\[\d+(?:,\d+)*\])?(di|tri|tetra|penta|hexa)?il(?!ideno))?(?:(\[\d+(?:,\d+)*\])?(di|tri|tetra|penta|hexa)?ilideno)?/;
/* The polyvalent simple bridges that may be spelled at `at` ((meteno), (epimetanotriil),
   (epietano[1,1,2]triil), (epietanililideno); without "epi" when not `first` in a composite
   bridge, P-25.4.2.3.1): [{end, element, size, doubles, yl, ylidene}], the chain locants of the
   free valences. Only the spelling namedRun gives is read. */
function polyvalentComponentsAt(text, at, first) {
  const rest = text.slice(at),
    readings = [];
  for (const [key, name] of Object.entries(MONOATOMIC_POLYVALENT)) {
    const [element, yl, ylidene] = key.split(','),
      spelled = first || !name.startsWith('epi') ? name : name.slice(3);
    if (rest.startsWith(spelled))
      readings.push({
        end: at + spelled.length,
        element,
        size: 1,
        doubles: [],
        yl: Array(+yl).fill(1),
        ylidene: Array(+ylidene).fill(1)
      });
  }
  const epi = first ? 'epi' : '';
  if (rest.startsWith(epi)) {
    const from = at + epi.length,
      // The hydride, whole or without its final "o" before a vowel (etanililideno): {end, elided}.
      hydrides = [],
      hydridesIn = (source, elided) => {
        for (const { end, component } of componentsAt(source, from, false))
          if (component.element === 'C') hydrides.push({ ...component, end: end - elided });
        for (const item of HYDRIDE_CHAINS)
          if (source.startsWith(item.name, from))
            hydrides.push({ ...item, end: from + item.name.length - elided });
      };
    hydridesIn(text, 0);
    for (let p = from + 1; p < Math.min(text.length, from + MAX_RING_BRIDGE_STEM); p++)
      if (text.startsWith('il', p)) {
        const before = hydrides.length;
        hydridesIn(text.slice(0, p) + 'o' + text.slice(p), 1);
        hydrides.splice(
          before,
          hydrides.length - before,
          ...hydrides.slice(before).filter(item => item.end === p)
        );
      }
    for (const hydride of hydrides) {
      const { end } = hydride,
        suffix = VALENCE_SUFFIX.exec(text.slice(end));
      if (!suffix[0]) continue;
      const [whole, ylLocants, ylMultiplier = '', ylideneLocants, ylideneMultiplier = ''] = suffix,
        hasYl = /^(?:\[[^\]]*\])?(?:di|tri|tetra|penta|hexa)?il(?!ideno)/.test(whole),
        hasYlidene = whole.includes('ilideno'),
        ylCount = hasYl ? VALENCE_COUNTS[ylMultiplier] : 0,
        ylideneCount = hasYlidene ? VALENCE_COUNTS[ylideneMultiplier] : 0,
        located = list => list.slice(1, -1).split(',').map(Number);
      let yl, ylidene;
      if (ylLocants || ylideneLocants) {
        yl = ylLocants ? located(ylLocants) : [];
        ylidene = ylideneLocants ? located(ylideneLocants) : [];
      } else if (hydride.size === 1) {
        yl = Array(ylCount).fill(1);
        ylidene = Array(ylideneCount).fill(1);
      } else if (hydride.size === 2 && ylCount + ylideneCount === 2) {
        yl = [1, 2].slice(0, ylCount);
        ylidene = [1, 2].slice(ylCount);
      } else continue;
      if (yl.length !== ylCount || ylidene.length !== ylideneCount) continue;
      readings.push({ ...hydride, end: end + whole.length, yl, ylidene });
    }
  }
  return readings.filter(({ end, element, size, doubles, yl, ylidene }) => {
    if ([...yl, ...ylidene].some(loc => !Number.isInteger(loc) || loc < 1 || loc > size)) return false;
    const name = polyvalentName(element, size, doubles, yl, ylidene);
    return name !== null && (first || !name.startsWith('epi') ? name : name.slice(3)) === text.slice(at, end);
  });
}
/* A polyvalent bridge read from its simple bridges `items` (polyvalent ones as
   polyvalentComponentsAt gives them, divalent chain ones as {component}), in the order cited:
   every structure they may describe, [{chain, links, ylidene}], the links in the order of
   citation (P-25.4.3.2.2: simple bridge after simple bridge, yl before ylidene, each by its
   locant). Each simple bridge after the first is numbered from the end joined to the one before
   it (namedRun), by a bond of the kind of a free valence at its locant 1 that the one before has at
   the end it is joined by; a divalent one has its two free valences, single, at its ends. */
function polyvalentChains(items) {
  const simple = items.map(item => {
    if (!item.component) return item;
    const { element, size, doubles } = item.component;
    return { element, size, doubles, yl: size === 1 ? [1, 1] : [1, size], ylidene: [] };
  });
  const results = [];
  // Per simple bridge: its atoms reversed or not (only the first), and the free valences used to
  // join it to the one before and after: {reversed, joins: [[kind, locant] before, after]}.
  (function place(k, choices) {
    if (k === simple.length) {
      // Each join uses a free valence of its kind at its locant.
      const overused = simple.some((bridge, r) => {
        const used = [choices[r].before, choices[r].after].filter(Boolean);
        return used.some(
          join =>
            used.filter(other => other.kind === join.kind && other.locant === join.locant).length >
            (join.kind === 1 ? bridge.yl : bridge.ylidene).filter(loc => loc === join.locant).length
        );
      });
      if (overused) return;
      const atoms = [],
        orders = [],
        links = [],
        ylidene = new Set();
      simple.forEach((bridge, r) => {
        const { reversed, before, after } = choices[r],
          offset = atoms.length,
          index = loc => offset + (reversed ? bridge.size - loc : loc - 1);
        for (let i = 0; i < bridge.size; i++) {
          if (atoms.length) {
            const local = reversed ? bridge.size - i : i + 1;
            // The bond before this atom: a join to the bridge before, or a bond of the run.
            orders.push(
              i
                ? (reversed ? bridge.doubles.includes(local) : bridge.doubles.includes(local - 1))
                  ? 2
                  : 1
                : before.kind
            );
          }
          atoms.push(bridge.element);
        }
        const used = [before, after].filter(Boolean),
          remaining = kind =>
            (kind === 1 ? bridge.yl : bridge.ylidene).filter(
              (loc, i, list) =>
                list.slice(0, i + 1).filter(other => other === loc).length >
                used.filter(join => join.kind === kind && join.locant === loc).length
            );
        for (const loc of remaining(1)) links.push(index(loc));
        for (const loc of remaining(2)) {
          links.push(index(loc));
          ylidene.add(index(loc));
        }
      });
      results.push({ chain: { atoms, orders }, links, ylidene: [...ylidene] });
      return;
    }
    const bridge = simple[k],
      previous = choices[k - 1],
      hasValence = (kind, loc) => (kind === 1 ? bridge.yl : bridge.ylidene).includes(loc);
    for (const reversed of k || bridge.size === 1 ? [false] : [false, true]) {
      const start = reversed ? bridge.size : 1,
        end = reversed ? 1 : bridge.size;
      let before = null;
      if (k) {
        if (!hasValence(previous.after.kind, start)) continue;
        before = { kind: previous.after.kind, locant: start };
      }
      const afterOptions =
        k + 1 < simple.length
          ? [1, 2].filter(kind => hasValence(kind, end)).map(kind => ({ kind, locant: end }))
          : [null];
      for (const after of afterOptions) place(k + 1, [...choices, { reversed, before, after }]);
    }
  })(0, []);
  return results;
}
/* The polyvalent bridges that may be spelled at `at`, inside their parentheses, simple
   ((meteno), (epietano[1,1,2]triil)) or composite ((epoxietano[1,1,2]triil), (metanooximeteno),
   P-25.4.2.3): [{end (after the closing parenthesis), bridge: {chain, links, ylidene},
   composite: null for a simple one, multiplied by "di" or "bis"}]. */
function polyvalentAt(text, at, context) {
  const found = [];
  // A polyvalent ring bridge ((epibenzeno[1,2,3,4]tetrail)).
  for (const hydride of POLYVALENT_RING_HYDRIDES) {
    const match = new RegExp(`^epi${hydride.name}\\[(\\d+(?:,\\d+)*)\\]([a-z]+)il\\)`).exec(text.slice(at));
    if (!match) continue;
    const size = hydride.elements.length,
      ring = ringComponent(
        hydride.elements,
        hydride.elements.map((_, k) => [k, (k + 1) % size]),
        context
      ),
      links = match[1].split(',').map(loc => ring.locants.indexOf(+loc));
    if (links.some(link => link < 0) || VALENCE_COUNTS[match[2]] !== links.length) continue;
    found.push({ end: at + match[0].length, bridge: { ringLinks: { ring, links } }, composite: null });
  }
  (function extend(from, items) {
    if (items.length && text[from] === ')' && items.some(item => !item.component))
      for (const bridge of polyvalentChains(items))
        found.push({ end: from + 1, bridge, composite: items.length > 1 || null });
    for (const reading of polyvalentComponentsAt(text, from, !items.length))
      extend(reading.end, [...items, reading]);
    for (const { end, component } of componentsAt(text, from, !items.length))
      extend(end, [...items, { component }]);
  })(at, []);
  return found;
}
/* The bridges a bridge name may spell at `at`: a simple chain bridge, a ring bridge or a
   composite one in parentheses (in brackets when a ring with "epi" inside it is in parentheses of
   its own; the reading of names turns those brackets into parentheses), [{end, bridge: {units},
   composite}]. */
function bridgesAt(text, at, context) {
  const chainOf = components => {
    const atoms = [],
      orders = [];
    for (const { element, size, doubles } of components)
      for (let k = 0; k < size; k++) {
        if (atoms.length) orders.push(k > 0 && doubles.includes(k) ? 2 : 1);
        atoms.push(element);
      }
    return { atoms, orders };
  };
  // Units from simple bridges: runs of a chain together, each ring alone.
  const unitsOf = items => {
    const units = [];
    let run = [];
    for (const item of items) {
      if (item.component) {
        run.push(item.component);
        continue;
      }
      if (run.length) units.push(chainOf(run));
      run = [];
      units.push({ ring: item.ring, ends: item.ends });
    }
    if (run.length) units.push(chainOf(run));
    return units;
  };
  const found = [
    ...componentsAt(text, at, true).map(({ end, component }) => ({
      end,
      bridge: { units: [chainOf([component])] },
      composite: false
    })),
    ...ringBridgesAt(text, at, context).map(({ end, ring, ends }) => ({
      end,
      bridge: { units: [{ ring, ends }] },
      composite: false
    }))
  ];
  if (text[at] === '(') found.push(...polyvalentAt(text, at + 1, context));
  const close = { '(': ')', '[': ']' }[text[at]];
  if (close) {
    (function extend(from, items) {
      if (items.length > 1 && text[from] === close)
        found.push({ end: from + 1, bridge: { units: unitsOf(items) }, composite: true });
      for (const { end, component } of componentsAt(text, from, !items.length))
        extend(end, [...items, { component }]);
      for (const ring of ringBridgesAt(text, from, context))
        if (!ring.ring.name.startsWith('ep')) extend(ring.end, [...items, ring]);
      if (text[from] === '(')
        for (const ring of ringBridgesAt(text, from + 1, context))
          if (ring.ring.name.startsWith('ep') && text[ring.end] === ')')
            extend(ring.end + 1, [...items, ring]);
    })(at + 1, []);
  }
  return found;
}
/* The bridge prefixes at the start of `text` (internal spelling): every way to read them,
   [{end, bridges}], `end` where the fused name begins (after a hyphen when it begins with a
   locant). A multiplied bridge (1,4:5,8-dimetano, bis(epoximetano), di[1,2]benzeno) gives one
   bridge per pair. `context.templateNamed(name)` gives the template of a fused system named as a
   bridge, context.prefixOf and context.fusedMatches what ringComponent needs. */
export function readBridgePrefixes(text, context) {
  const readings = [];
  (function item(at, bridges) {
    const pairs = LOCANT_GROUPS.exec(text.slice(at));
    if (!pairs) return;
    const attached = pairs[1].split(':').map(pair => pair.split(',').map(readLocant)),
      count = attached.length;
    let from = at + pairs[0].length,
      composite = null;
    if (count > 1) {
      const simple = IUPAC_MULTIPLIERS[count],
        complex = IUPAC_COMPLEX_MULTIPLIERS[count];
      if (text.startsWith(complex, from) && /[([]/.test(text[from + complex.length] ?? ''))
        [from, composite] = [from + complex.length, true];
      else if (text.startsWith(simple, from)) [from, composite] = [from + simple.length, false];
      else return;
    }
    for (const read of bridgesAt(text, from, context)) {
      if (composite !== null && read.composite !== null && composite !== read.composite) continue;
      const links = read.bridge.chain
        ? read.bridge.links.length
        : read.bridge.ringLinks
          ? read.bridge.ringLinks.links.length
          : 2;
      if (attached.some(locants => locants.length !== links)) continue;
      const all = [...bridges, ...attached.map(locants => ({ ...read.bridge, attached: locants }))];
      if (text[read.end] === '-') {
        if (beginsWithLocant(text.slice(read.end + 1))) readings.push({ end: read.end + 1, bridges: all });
        item(read.end + 1, all);
      } else if (/^[a-z[]/.test(text.slice(read.end))) readings.push({ end: read.end, bridges: all });
    }
  })(0, []);
  return readings;
}
