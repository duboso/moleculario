/* Ring assemblies (P-28): two to six identical cyclic systems, each joined to the next by a single
   bond, in an unbranched sequence (a branched assembly is the longest unbranched one, substituted,
   P-28.6). A component (`unit`) is a ring or ring system named here as a parent hydride: benzene,
   a saturated monocycle, a heteromonocycle, a fused system or a von Baeyer or spiro system.

   Locants (P-28.2.1, P-28.3.1): each component keeps its own numbering. With two components the
   second has primed locants (1,2′-binaftaleno); with three or more, a locant is composite: the
   number of the component in the sequence with the locant inside it as a superscript
   (1¹,2¹:2⁴,3¹-terfenila, 2⁵-fenil). A composite locant is kept as the number
   component × COMPOSITE_LOCANT_BASE + locant, so that locant sets compare as numbers, component by
   component. It is written as the number of the component and the superscript locant; read from a
   name, it first comes as an interior locant (8¹, lexicon.js) and is converted here.

   Numbering (P-28.3.1): the components numbered consecutively from one end, each in one of the
   numberings its own rules admit, so that the junction locants are lowest as a set, then in their
   order of citation; then indicated hydrogen gets the lowest locants (P-31.1.4.2.4).

   Indicated hydrogen (P-28.2.3): the maximum number of noncumulative double bonds is placed in each
   component, a junction atom that cannot take one (the N of pyrrol-1-yl, the fusion atom 3a of
   inden-3a-yl) left out; the saturated positions left are indicated hydrogen, cited at the front
   of the assembly name (6H,6′H-2,2′-bipirano, 2′H-1,2′-biindol). */
import {
  COMPOSITE_LOCANT_BASE,
  FUSION_LOCANT_STEP,
  INTERIOR_LOCANT_STEP,
  IUPAC_MULTIPLIERS,
  PRIMED_LOCANT_OFFSET,
  citeLocant,
  parentBase,
  unsaturatedHydrideBase
} from './lexicon.js';
import { maximumMatchingSize, perfectMatching, takesRingDoubleBond } from './ring-matching.js';
import { compareLocantLists } from './locants.js';
import { heteromonocycleHydrideName, hydroPrefix } from './heteromonocycles.js';
import { fusedHydrideName, fusedTemplateNamed } from './fused-rings.js';
import { replacementKey, replacementPrefix } from './ring-system-hydrides.js';

export const ASSEMBLY_MAX_UNITS = 6;
/* P-14.2.3: the numerical terms of ring assemblies. */
const ASSEMBLY_MULTIPLIERS = Object.freeze({
  2: 'bi',
  3: 'ter',
  4: 'quater',
  5: 'quinque',
  6: 'sexi'
});
// A numbering search larger than this is refused (six components of high symmetry).
const MAX_NUMBERINGS = 4096;

/* ------------------------------------------------------------------ locants */

/* The locant of position `locant` (in the component's own numbering) of component `unit`
   (0-based) of an assembly of `count` components. */
export function assemblyLocant(count, unit, locant) {
  if (count === 2) return locant + (unit === 1 ? PRIMED_LOCANT_OFFSET : 0);
  return (unit + 1) * COMPOSITE_LOCANT_BASE + locant;
}
/* {unit, locant} of an assembly locant, or null. */
export function assemblyUnitLocant(count, loc) {
  if (count === 2) {
    // The primes of a locant come after its letter steps (lexicon.js: 4′a = 4.06).
    const rest = loc - Math.floor(loc + 1e-9),
      afterLetter = rest - Math.floor((rest + 1e-9) / FUSION_LOCANT_STEP) * FUSION_LOCANT_STEP,
      primes = Math.floor((afterLetter + 1e-9) / PRIMED_LOCANT_OFFSET);
    if (primes > 1) return null;
    return { unit: primes, locant: loc - primes * PRIMED_LOCANT_OFFSET };
  }
  const unit = Math.floor(loc / COMPOSITE_LOCANT_BASE) - 1;
  return unit >= 0 && unit < count ? { unit, locant: loc - (unit + 1) * COMPOSITE_LOCANT_BASE } : null;
}
/* A composite locant written as number + superscript is read as an interior locant (2⁵ → 2.0005,
   lexicon.js); its value as an assembly locant, or NaN. */
export function compositeFromRead(loc) {
  const unit = Math.floor(loc + 1e-9),
    superscript = Math.round((loc - unit) / INTERIOR_LOCANT_STEP);
  return superscript >= 1 && Math.abs(loc - unit - superscript * INTERIOR_LOCANT_STEP) < 1e-9
    ? unit * COMPOSITE_LOCANT_BASE + superscript
    : NaN;
}
/* ------------------------------------------------------------------ perception */

/* The unbranched sequences of two to six identical components joined by single bonds: units are
   [{atoms: Set, key}], `junctionBonds` the single bonds between atoms of different units, as
   [a, b] pairs. Returns [{units: [unit indices in order], junctions: [[a, b] in order, a in the
   earlier unit], longest: the units of the longest sequence joined to them}], each sequence
   once (the junctions between ring systems form a forest). */
export function assemblySequences(units, junctionBonds) {
  const unitOf = new Map();
  units.forEach((unit, u) => unit.atoms.forEach(atom => unitOf.set(atom, u)));
  const links = units.map(() => []);
  for (const [a, b] of junctionBonds) {
    const [u, v] = [unitOf.get(a), unitOf.get(b)];
    if (u === undefined || v === undefined || u === v || units[u].key !== units[v].key) continue;
    links[u].push({ to: v, from: a, at: b });
    links[v].push({ to: u, from: b, at: a });
  }
  // The components of the longest unbranched sequence through identical components (P-28.5: more than six
  // are named by phane nomenclature; a branched assembly is that sequence, substituted, P-28.6).
  const farthest = start => {
      const steps = new Map([[start, 1]]),
        todo = [start];
      for (const u of todo)
        for (const link of links[u])
          if (!steps.has(link.to)) {
            steps.set(link.to, steps.get(u) + 1);
            todo.push(link.to);
          }
      return { last: todo.at(-1), length: steps.get(todo.at(-1)) };
    },
    longest = units.map((_, u) => farthest(farthest(u).last).length);
  const sequences = [];
  const extend = (path, junctions) => {
    if (path.length >= 2 && path[0] < path[path.length - 1])
      sequences.push({ units: path, junctions, longest: longest[path[0]] });
    if (path.length === ASSEMBLY_MAX_UNITS) return;
    for (const link of links[path[path.length - 1]])
      if (!path.includes(link.to)) extend([...path, link.to], [...junctions, [link.from, link.at]]);
  };
  units.forEach((_, u) => extend([u], []));
  return sequences;
}

/* ------------------------------------------------------------------ indicated hydrogen */

/* A component of a ring assembly by its positions, from its elements and ring bonds (pairs of
   positions): {able, neighbors(k), element(k), ringBonds(k)}, `able` the positions able to take a
   ring double bond in its mancude form. */
export function assemblyComponent(elements, bonds) {
  const neighbors = elements.map(() => []);
  for (const [a, b] of bonds) {
    neighbors[a].push(b);
    neighbors[b].push(a);
  }
  return {
    able: elements.flatMap((el, k) => (takesRingDoubleBond(el, neighbors[k].length) ? [k] : [])),
    neighbors: k => neighbors[k],
    element: k => elements[k],
    ringBonds: k => neighbors[k].length
  };
}
/* The positions of a mancude component that cannot take a ring double bond once joined
   (`junctionCounts`: position → number of junctions there): the N of pyrrol-1-yl, the fusion atom
   3a of inden-3a-yl (P-28.2.3). */
export function blockedPositions(component, junctionCounts) {
  return new Set(
    component.able.filter(
      k => !takesRingDoubleBond(component.element(k), component.ringBonds(k) + (junctionCounts.get(k) ?? 0))
    )
  );
}
/* The fewest saturated positions a mancude component joined at `junctionCounts` can have, its
   blocked positions left out: the number of its indicated hydrogen atoms (P-28.2.3). */
export function fewestIndicated(component, junctionCounts) {
  const blocked = blockedPositions(component, junctionCounts),
    open = component.able.filter(k => !blocked.has(k));
  return open.length - 2 * maximumMatchingSize(open, component.neighbors);
}
/* The positions of a mancude component that carry indicated hydrogen, given those without a ring
   double bond (`saturated`) and its junction positions: a junction atom that cannot take a ring
   double bond is left out (P-28.2.3). Returns the positions, or null when the saturated positions
   are not the fewest the component admits (the assembly is then hydrogenated, P-31.2.3.3.5).
   `component`: as assemblyComponent gives it. */
export function componentIndicatedPositions(component, saturated, junctionCounts) {
  const blocked = blockedPositions(component, junctionCounts),
    indicated = saturated.filter(k => !blocked.has(k));
  if (indicated.some(k => !component.able.includes(k))) return null;
  return indicated.length === fewestIndicated(component, junctionCounts) ? indicated : null;
}
/* The double bonds of a mancude component (pairs of positions) with its positions `saturated`
   (indicated hydrogen, hydro prefixes, added hydrogen) left without one and junctions at
   `junctionCounts`, or null when there is no such Kekulé form or a saturated position cannot
   take a ring double bond anyway. */
export function componentDoubleBonds(component, saturated, junctionCounts) {
  const blocked = blockedPositions(component, junctionCounts);
  if (saturated.some(k => blocked.has(k) || !component.able.includes(k))) return null;
  const open = component.able.filter(k => !blocked.has(k) && !saturated.includes(k));
  return perfectMatching(open, component.neighbors);
}

/* P-28.2.1: whether the bond between positions k and j is the double bond of an assembly "-ilideno". */
export const assemblyNamesBond = (assembly, k, j) =>
  Boolean(assembly?.ylidene) &&
  Math.floor(k / assembly.units[0].size) !== Math.floor(j / assembly.units[0].size);

/* ------------------------------------------------------------------ numbering */

/* The numberings an assembly admits (P-28.3.1): `units` in sequence order, each
   {numberings: [[atoms by position]]}; `junctions` [[a, b]] between consecutive units;
   `locantOf(position)` the own locant of a position; `indicatedAtoms` the atoms with indicated
   hydrogen; `replacedAtoms` the heteroatoms named by "a" prefixes (atom → element). Each numbering is the list of atoms, component after component. Returns null when the
   search is too large. */
export function assemblyNumberings({
  units,
  junctions,
  locantOf,
  indicatedAtoms,
  replacedAtoms = new Map()
}) {
  const count = units.length;
  const results = [];
  for (const order of [units.map((_, u) => u), units.map((_, u) => count - 1 - u)]) {
    // The junction atoms of each component in its place: the one towards the previous component
    // first (order of citation).
    const junctionAtoms = order.map((u, place) => {
      const before = place > 0 ? junctionBetween(junctions, u, order[place - 1]) : null,
        after = place < count - 1 ? junctionBetween(junctions, u, order[place + 1]) : null;
      return [before, after].filter(atom => atom !== null);
    });
    const choices = order.map((u, place) => {
      const keyed = units[u].numberings.map(path => {
        const own = junctionAtoms[place].map(atom => locantOf(path.indexOf(atom)));
        return { path, key: [[...own].sort((a, b) => a - b), own] };
      });
      const best = keyed.reduce((low, item) => (compareKeyLists(item.key, low.key) < 0 ? item : low)).key;
      return keyed.filter(item => !compareKeyLists(item.key, best)).map(item => item.path);
    });
    if (choices.reduce((size, list) => size * list.length, 1) > MAX_NUMBERINGS) return null;
    let combos = [[]];
    for (const list of choices) combos = combos.flatMap(prefix => list.map(path => [...prefix, path]));
    for (const combo of combos) {
      const locant = (place, atom) => assemblyLocant(count, place, locantOf(combo[place].indexOf(atom)));
      const junctionKey = junctionAtoms.flatMap((atoms, place) => atoms.map(atom => locant(place, atom)));
      results.push({
        path: combo.flat(),
        key: [
          [...junctionKey].sort((a, b) => a - b),
          junctionKey,
          // P-28.4, P-31.1.4.2.4: the heteroatoms named by "a" prefixes, together, then in the
          // order O > S > N.
          ...replacementKey(
            [...replacedAtoms.values()],
            [...replacedAtoms.keys()].map(atom => {
              const place = combo.findIndex(path => path.includes(atom));
              return locant(place, atom);
            })
          ),
          combo
            .flatMap((path, place) =>
              path.filter(atom => indicatedAtoms.has(atom)).map(atom => locant(place, atom))
            )
            .sort((a, b) => a - b)
        ]
      });
    }
  }
  const best = results.reduce((low, item) => (compareKeyLists(item.key, low.key) < 0 ? item : low)).key;
  return results.filter(item => !compareKeyLists(item.key, best)).map(item => item.path);
}
/* The atom of component u in the junction between components u and v, or null. */
function junctionBetween(junctions, u, v) {
  const pair = junctions.find(([a, b]) => (a.unit === u && b.unit === v) || (a.unit === v && b.unit === u));
  if (!pair) return null;
  return pair[0].unit === u ? pair[0].atom : pair[1].atom;
}
function compareKeyLists(left, right) {
  for (let k = 0; k < left.length; k++) {
    const difference = compareLocantLists(left[k], right[k]);
    if (difference) return difference;
  }
  return 0;
}

/* ------------------------------------------------------------------ names */

/* P-28.2.1, P-28.3: the name of a ring assembly as {base, vowel, closing}: its indicated hydrogen
   (P-28.2.3), the junction locants, the numerical term and the name of the component without
   indicated hydrogen; three or more benzene rings and two (1,1′-bifenila) are named from
   "fenila" (P-28.3.2). The component name is enclosed in parentheses when it begins with a
   locant (2,2′-bi(1,3-tiazol)), is a von Baeyer or spiro name, or is a cycloalkane after "bi" (to
   avoid confusion with von Baeyer names: 1,1′-bi(ciclopropano), but terciclopropano). Before a
   suffix the assembly name is enclosed in brackets, the indicated hydrogen outside them
   ([1,1′-bifenil]-4-ol, [1,1′-bi(ciclo-hexan)]-4-ol, 2′H,4′H-[2,3′-bipiran]-…). Hydro prefixes
   come first, before the indicated hydrogen (P-31.2.3.3.5: 1,2′,3′,4-tetra-hidro-2,2′-binaftaleno,
   3a,3′a,…-dodeca-hidro-1H,1′H-2,2′-bi-indol, 2,3-di-hidro[1,1′-bifenil]-4-ol). */
export function ringAssemblyName(
  {
    count,
    unit,
    junctions,
    indicated,
    hydro = [],
    replaced = [],
    doubles = [],
    triples = [],
    ylidene = false
  },
  withSuffix
) {
  if (doubles.length || triples.length) {
    // [1,1′-bi(ciclo-hexan)]-1-eno, [1,1′-bi(ciclo-hexano)]-1,2′-dieno.
    const whole = ringAssemblyName({ count, unit, junctions, indicated, hydro, replaced }, true),
      endings = [doubles, 'en', triples, 'in'].flatMap((list, k, all) =>
        k % 2 || !list.length ? [] : [[list, all[k + 1]]]
      );
    if (!whole || endings.some(([list]) => list.length > 1 && !IUPAC_MULTIPLIERS[list.length])) return null;
    const text = endings
      .map(
        ([list, ending]) =>
          `-${list.map(citeLocant).join(',')}-${list.length > 1 ? IUPAC_MULTIPLIERS[list.length] : ''}${ending}`
      )
      .join('');
    const [list] = endings[0];
    return {
      base: whole.base + (list.length > 1 ? whole.vowel : '') + whole.closing + text,
      vowel: 'o',
      closing: ''
    };
  }
  const component = ylidene ? ylideneComponentName(unit) : assemblyComponentName(unit),
    hydroText = hydroPrefix(hydro);
  if (!component || !ASSEMBLY_MULTIPLIERS[count] || hydroText === null) return null;
  // P-28.4: "a" prefixes in front of the name of the hydrocarbon assembly.
  const replacement = replaced.length
    ? replacementPrefix(
        replaced.map(([, element]) => element),
        replaced.map(([loc]) => loc)
      )
    : '';
  if (replacement === null) return null;
  const enclose =
    /^\d/.test(component.base) || unit.type === 'system' || (unit.type === 'monocycle' && count === 2);
  const indicatedText = indicated.length ? indicated.map(loc => citeLocant(loc) + 'H').join(',') + '-' : '',
    hydrogen =
      hydroText +
      // A hyphen before a locant, none before the bracket (2,3-di-hidro[1,1′-bifenil]-4-ol).
      (hydroText && (indicatedText || !withSuffix) ? '-' : '') +
      indicatedText,
    head =
      (replacement ? replacement + '-' : '') +
      junctions.map(pair => pair.map(citeLocant).join(',')).join(':') +
      '-' +
      ASSEMBLY_MULTIPLIERS[count] +
      (enclose ? '(' : ''),
    tail = (component.closing ?? '') + (enclose ? ')' : '');
  return withSuffix
    ? {
        base: hydrogen + '[' + head + component.base,
        vowel: unit.type === 'benzene' ? '' : component.vowel,
        closing: tail + ']'
      }
    : { base: hydrogen + head + component.base, vowel: component.vowel, closing: tail };
}
/* 1,1′-bi(ciclopentilideno), 2′H,3H-2,3′-bifuranilideno. */
function ylideneComponentName(unit) {
  const component = ['monocycle', 'heteromonocycle', 'fused'].includes(unit.type)
    ? assemblyComponentName(unit)
    : null;
  if (!component || component.closing) return null;
  return unit.type === 'monocycle'
    ? { ...component, base: component.base.replace(/an$/, 'iliden') }
    : { base: component.base + 'iliden', vowel: 'o' };
}
/* The name of the component of a ring assembly, without indicated hydrogen: {base, vowel,
   closing}, or null. */
function assemblyComponentName(unit) {
  switch (unit.type) {
    case 'benzene':
      return { base: 'fenil', vowel: 'a' };
    case 'monocycle': {
      const base = parentBase(unit.size, true, false, [], []);
      return base && { base, vowel: 'o' };
    }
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
      return base && { base: unit.replacement + base, vowel: 'o' };
    }
    default:
      return null;
  }
}
