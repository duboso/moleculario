/* Phane nomenclature (P-26, P-52.2.5): a skeleton whose rings and ring systems are single nodes
   (superatoms), joined directly or by chains. The simplified skeleton is linear ("heptafano"), one ring
   ("ciclo-hexafano") or a von Baeyer or spiro system ("biciclo[6.6.0]tetradecafano"); the rings are cited
   before it as amplificants, each with its nodes and the locants of its attachments:
   1,7(1),3,5(1,4)-tetrabenzena-heptafano.

   Locants (P-26.4.3): a node of the chain has its number; an atom of an amplificant, the number of the
   node with its own locant as a superscript (3⁴). Both are kept as node × COMPOSITE_LOCANT_BASE + own
   locant, 0 for a node of the chain, so that locant sets compare as numbers (P-26.4.3.3). A name read
   gives them as plain numbers and interior locants (phaneReadLocant).

   Preferred names (P-52.2.5.1): a linear phane has seven nodes or more, four of them rings, two of these
   terminal; a cyclophane, six nodes or more with two rings not fused to it, one of them mancude. */
import {
  COMPOSITE_LOCANT_BASE,
  IUPAC_MULTIPLIERS,
  IUPAC_STEMS,
  citeLocant,
  readLocant,
  parentBase,
  unsaturatedHydrideBase
} from './lexicon.js';
import { compareNumberingKeys } from './locants.js';
import { heteromonocycleHydrideName, hydroPrefix } from './heteromonocycles.js';
import { fusedHydrideName, fusedTemplateNamed } from './fused-rings.js';
import { compositeFromRead } from './ring-assemblies.js';
import { replacementKey, replacementPrefix, ringSystemNamed } from './ring-system-hydrides.js';

export const LINEAR_PHANE_NODES = 7;
export const LINEAR_PHANE_RINGS = 4;
export const CYCLOPHANE_NODES = 6;
// A numbering search larger than this is refused.
const MAX_NUMBERINGS = 4096;
const ascending = (a, b) => a - b;

/* ------------------------------------------------------------------ locants */

const phaneLocant = (node, own = 0) => node * COMPOSITE_LOCANT_BASE + own;
/* The value of a locant of a phane as read: 3 → node 3, 3⁴ (an interior locant) → position 4 of the
   amplificant at node 3; a value already composite is kept. */
export function phaneReadLocant(loc) {
  if (loc >= COMPOSITE_LOCANT_BASE) return loc;
  return Number.isInteger(loc) ? phaneLocant(loc) : compositeFromRead(loc);
}

/* ------------------------------------------------------------------ numbering (P-26.4) */

/* The numberings of a phane. `nodes`: [{atom}] for the atoms of the chain, [{unit, inert}] for the
   amplificants, `unit` as in parent-hydride.js with `seniority` (greater first) and `inert` when its
   positions are all alike to the rest of the name; `links`: the bonds between nodes, [{a, b, from, to}]
   (nodes and their atoms); `orders`: the orders of the nodes the skeleton admits; `elementOf(atom)`;
   `indicated(atom)`: whether the atom carries indicated hydrogen the amplificant must cite.
   Returns {numberings (atoms in order), locants, bonds (pairs of positions), places (the nodes in order:
   {start, size, unit}), key} or null. */
export function phaneNumberings({ nodes, links, orders, elementOf }) {
  let best = [];
  for (const order of orders) {
    const numbered = numberNodes(order, nodes, links);
    if (!numbered) continue;
    const comparison = best.length ? compareNumberingKeys(numbered.key, best[0].key) : -1;
    if (comparison < 0) best = [numbered];
    else if (!comparison) best.push(numbered);
  }
  const results = [];
  for (const { order, choices, key } of best) {
    if (choices.reduce((size, list) => size * list.length, results.length + 1) > MAX_NUMBERINGS) return null;
    let combos = [[]];
    for (const list of choices) combos = combos.flatMap(prefix => list.map(path => [...prefix, path]));
    for (const combo of combos) {
      const replaced = replacedAtoms(order, combo, nodes, elementOf);
      results.push({
        order,
        path: combo.flat(),
        // P-26.5.4: the heteroatoms cited by "a" prefixes: first the nodes, then the whole locants, then
        // element by element.
        key: [
          ...key,
          replaced.map(({ locant }) => Math.floor(locant / COMPOSITE_LOCANT_BASE)).sort(ascending),
          ...replacementNodesKey(replaced),
          ...replacementKey(
            replaced.map(({ element }) => element),
            replaced.map(({ locant }) => locant)
          )
        ]
      });
    }
  }
  if (!results.length) return null;
  const low = results.reduce((one, item) => (compareNumberingKeys(item.key, one.key) < 0 ? item : one)),
    chosen = results.filter(item => !compareNumberingKeys(item.key, low.key)),
    places = [],
    locants = [];
  for (const [k, n] of low.order.entries()) {
    const { unit } = nodes[n];
    places.push({ start: locants.length, size: unit?.size ?? 1, unit: unit ?? null });
    for (let at = 0; at < (unit?.size ?? 1); at++)
      locants.push(phaneLocant(k + 1, unit ? unit.locantOf(at) : 0));
  }
  const at = new Map(low.path.map((atom, k) => [atom, k]));
  return {
    numberings: chosen.map(item => item.path),
    locants,
    places,
    bonds: [
      ...places.flatMap(({ start, unit }) =>
        unit ? unit.bonds.map(([a, b]) => [start + a, start + b]) : []
      ),
      ...links
        .map(({ from, to }) => [at.get(from), at.get(to)].sort(ascending))
        .sort((a, b) => a[0] - b[0] || a[1] - b[1])
    ],
    key: low.key
  };
}
/* P-26.5.4.2: the nodes of each element in the order of seniority, before the superscripts. */
function replacementNodesKey(replaced) {
  return replacementKey(
    replaced.map(({ element }) => element),
    replaced.map(({ locant }) => Math.floor(locant / COMPOSITE_LOCANT_BASE))
  ).slice(1, 2);
}
/* The atoms named by "a" prefixes in one numbering: [{locant, element}]. */
function replacedAtoms(order, combo, nodes, elementOf) {
  return order.flatMap((n, k) => {
    const { unit } = nodes[n];
    if (unit && !unit.replacement) return [];
    return combo[k].flatMap((atom, at) => {
      const element = elementOf(atom);
      return element === 'C' ? [] : [{ locant: phaneLocant(k + 1, unit ? unit.locantOf(at) : 0), element }];
    });
  });
}
/* One order of the nodes: the numberings of each amplificant with the lowest attachment locants, and the
   key of P-26.4: the superatom locants (P-26.4.1.1), those of the senior amplificants (P-26.4.1.3), the
   attachment locants of equal amplificants (P-26.4.2.2), those of single ones (P-26.4.2.1, P-26.4.2.3),
   then all in the order of the nodes (P-26.4.2.4). */
function numberNodes(order, nodes, links) {
  const place = new Map(order.map((n, k) => [n, k + 1])),
    choices = [],
    groups = new Map(),
    cited = [];
  for (const [k, n] of order.entries()) {
    const { atom, unit, inert } = nodes[n];
    if (!unit) {
      choices.push([[atom]]);
      continue;
    }
    // P-26.3.2.2: the attachments in the order of the nodes they lead to.
    const ends = links
        .flatMap(({ a, b, from, to }) =>
          a === n ? [[place.get(b), from]] : b === n ? [[place.get(a), to]] : []
        )
        .sort((a, b) => a[0] - b[0])
        .map(([, own]) => own),
      keyed = unit.numberings.map(path => {
        const own = ends.map(end => unit.locantOf(path.indexOf(end))),
          // P-31.1.4.2.4: indicated hydrogen has the lowest locants, 1²H-1(6)-pirana.
          hydrogen = (unit.saturated ?? [])
            .map(atom => unit.locantOf(path.indexOf(atom)))
            .sort(ascending)
            .slice(0, unit.indicated);
        return { path, own, key: [hydrogen, [...own].sort(ascending), own] };
      }),
      low = keyed.reduce((one, item) => (compareNumberingKeys(item.key, one.key) < 0 ? item : one)),
      tied = keyed.filter(item => !compareNumberingKeys(item.key, low.key)).map(item => item.path);
    choices.push(inert ? tied.slice(0, 1) : tied);
    if (!groups.has(unit.name)) groups.set(unit.name, { unit, nodes: [], attachments: [] });
    const group = groups.get(unit.name);
    group.nodes.push(k + 1);
    group.attachments.push(low.own);
    cited.push(low.own);
  }
  const byRank = [...groups.values()].sort((a, b) => compareSeniority(b.unit.seniority, a.unit.seniority));
  return {
    order,
    choices,
    key: [
      byRank.flatMap(group => group.nodes).sort(ascending),
      ...byRank.map(group => group.nodes),
      ...byRank.flatMap(group => group.attachments.map(own => [...own].sort(ascending))),
      ...byRank.filter(group => group.nodes.length === 1).map(group => group.attachments[0]),
      ...cited
    ]
  };
}
/* Lists of numbers, the greater being senior. */
export function compareSeniority(left, right) {
  for (let k = 0; k < Math.max(left.length, right.length); k++) {
    const difference = (left[k] ?? -Infinity) - (right[k] ?? -Infinity);
    if (difference) return difference;
  }
  return 0;
}

/* ------------------------------------------------------------------ names */

/* The name of an amplificant (P-26.2.2.1): that of its parent hydride with a final "a" ("benzena",
   "piridina", "furana"), its locants in brackets (P-26.4.2.2: "[1,2]oxazola"); or null. */
export function amplificantName(unit) {
  const named = amplificantHydride(unit);
  if (!named || named.closing) return null;
  const located = /^(\d[^-[]*)-(.+)$/.exec(named.base);
  return (located ? `[${located[1]}]${located[2]}` : named.base) + 'a';
}
function amplificantHydride(unit) {
  switch (unit.type) {
    case 'benzene':
      return { base: 'benzen' };
    case 'monocycle':
      return { base: parentBase(unit.size, true, false, [], []) };
    case 'heteromonocycle':
      return heteromonocycleHydrideName(
        unit.elements,
        unit.elements.map(() => false),
        unit.mancude
      );
    case 'fused': {
      const template = fusedTemplateNamed(unit.name);
      return template && fusedHydrideName(template, []);
    }
    case 'system': {
      const base = unsaturatedHydrideBase(unit.stem, [], [], {});
      return base && { base };
    }
    default:
      return null;
  }
}
/* P-26.2.3.2: "bis" before a name that begins with a locant, a numerical term or a component one could
   multiply (dioxepina, dibenzofurano are rings of their own). */
const MULTIPLIED_WITH_BIS =
  /^(?:[\d[]|(?:bi|tri|tetra|penta|hexa|di)ciclo|espiro|benzo|oxa|oxe|oxi|oxo|aza|aze|azi|azo|tia|tie|tii|tio(?!f)|sil|selen(?!of)|telur(?!of)|fosf|ars)/;
const COMPLEX = Object.freeze({ 2: 'bis', 3: 'tris' });
/* An amplificant as it is cited, with the locants of its nodes and attachments: "1,4(1,3)-dibenzena". */
export function amplificantTerm({ unit, nodes, attachments }) {
  const name = amplificantName(unit);
  if (!name) return null;
  // P-26.3.2.1: equal sets of attachment locants are cited once.
  const sets = new Map();
  nodes.forEach((node, k) => {
    const own = attachments[k].map(citeLocant).join(',');
    sets.set(own, [...(sets.get(own) ?? []), node]);
  });
  const located = [...sets].map(([own, at]) => at.join(',') + '(' + own + ')').join(','),
    count = nodes.length;
  if (count === 1) return located + '-' + name;
  const multiplier = IUPAC_MULTIPLIERS[count];
  if (!multiplier) return null;
  return (
    located +
    '-' +
    (MULTIPLIED_WITH_BIS.test(name)
      ? (COMPLEX[count] ?? multiplier + 'quis') + '(' + name + ')'
      : multiplier + name)
  );
}
/* The stem of the simplified skeleton, before "fano": "hepta", "ciclohexa", "biciclo[6.6.0]tetradeca". */
export function phaneStem({ type, size, stem }) {
  if (type === 'system') return stem + 'a';
  const root = IUPAC_STEMS[size];
  return root ? (type === 'cyclic' ? 'ciclo' : '') + root + 'a' : null;
}
/* The name of a phane parent hydride, {skeleton, amplificants ([{unit, nodes, attachments}], senior
   first), indicated, hydro, replaced}, with its multiple bonds (P-31.1.6: "…decafano-2,8-dieno"), as
   {base, vowel, closing}, or null. In front: hydro prefixes, indicated hydrogen (P-26.4.3.4), "a"
   prefixes (P-26.5.1), amplificants. */
export function phaneName(
  { skeleton, amplificants, indicated, hydro = [], replaced = [] },
  doubles,
  triples
) {
  const stem = phaneStem(skeleton),
    terms = amplificants.map(amplificantTerm),
    hydroText = hydroPrefix(hydro),
    replacement = replacementPrefix(
      replaced.map(([, element]) => element),
      replaced.map(([loc]) => loc)
    );
  if (!stem || terms.includes(null) || hydroText === null || replacement === null) return null;
  const unsaturation = phaneUnsaturation(doubles, triples);
  if (unsaturation === null) return null;
  return {
    base: [
      hydroText,
      indicated.map(loc => citeLocant(loc) + 'H').join(','),
      replacement,
      terms.join('-') + stem + 'fan' + unsaturation
    ]
      .filter(Boolean)
      .join('-'),
    vowel: 'o',
    closing: ''
  };
}
/* P-31.1.6.1: the locant of the bond between positions k and j (k < j) of a phane: that of the first, or a
   compound locant, 9¹(9⁶), when the second does not follow it. As a number it is kept right after the
   locant of the first position: its second locant is the pair [node, own] in the decimals. */
const COMPOUND_NODE = 1e-5,
  COMPOUND_OWN = 1e-8;
export function phaneBondLocant({ locants, places }, k, j) {
  const placeAt = at => places.findIndex(({ start, size }) => at >= start && at < start + size),
    [one, other] = [placeAt(k), placeAt(j)];
  const [low, high] = [locants[k], locants[j]].sort(ascending);
  if (one === other ? high === low + 1 : other === one + 1) return low;
  const own = Math.round(high % COMPOSITE_LOCANT_BASE);
  return low + (other + 1) * COMPOUND_NODE + own * COMPOUND_OWN;
}
/* The locants of the two positions of a bond, the second null when it is the one that follows. */
export function phaneBondPositions(locant) {
  const first = Math.floor(locant + 1e-10),
    rest = Math.round((locant - first) / COMPOUND_OWN),
    scale = Math.round(COMPOUND_NODE / COMPOUND_OWN);
  return [first, rest ? phaneLocant(Math.floor(rest / scale), rest % scale) : null];
}
export function phaneReadBondLocant(text) {
  const [, one, other] = /^([^()]+)(?:\(([^()]+)\))?$/.exec(text) ?? [],
    first = one ? phaneReadLocant(readLocant(one)) : NaN,
    second = other ? phaneReadLocant(readLocant(other)) : null;
  if (second === null) return first;
  return (
    first +
    Math.floor(second / COMPOSITE_LOCANT_BASE) * COMPOUND_NODE +
    (second % COMPOSITE_LOCANT_BASE) * COMPOUND_OWN
  );
}
export function citePhaneBond(locant) {
  const [first, second] = phaneBondPositions(locant);
  return citeLocant(first) + (second === null ? '' : `(${citeLocant(second)})`);
}
/* The endings of the multiple bonds after "fan": "-2-en", "o-2,8-dien", "-4-en-8-in". */
function phaneUnsaturation(doubles, triples) {
  const ending = (locants, word) => {
      const multiplier = locants.length > 1 ? IUPAC_MULTIPLIERS[locants.length] : '';
      return multiplier === undefined || multiplier === null
        ? null
        : '-' + locants.map(citePhaneBond).join(',') + '-' + multiplier + word;
    },
    parts = [
      ...(doubles.length ? [ending(doubles, 'en')] : []),
      ...(triples.length ? [ending(triples, 'in')] : [])
    ];
  if (parts.includes(null)) return null;
  // The final "o" is elided before a vowel only (P-31.1.1.2).
  return ((doubles.length || triples.length) > 1 ? 'o' : '') + parts.join('');
}

/* ------------------------------------------------------------------ the simplified skeleton read */

/* The bonds of a simplified skeleton between its nodes (1-based), or null. */
export function phaneSkeletonBonds({ type, size, stem }) {
  if (type === 'system') {
    const system = ringSystemNamed('', stem);
    return system && system.size === size ? system.bonds.map(([a, b]) => [a + 1, b + 1]) : null;
  }
  const bonds = Array.from({ length: size - 1 }, (_, k) => [k + 1, k + 2]);
  return type === 'cyclic' ? [...bonds, [1, size]] : bonds;
}
