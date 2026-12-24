import {
  IUPAC_MULTIPLIERS,
  IUPAC_STEMS,
  RETAINED_VON_BAEYER_STEMS,
  MAX_PRIMES,
  PRIMED_LOCANT_OFFSET,
  citeLocant,
  readLocant
} from './lexicon.js';
import { compareNumberingKeys } from './locants.js';
import {
  componentNumberings,
  heteromonocycleHydrideName,
  readHeteromonocycleHydrides
} from './heteromonocycles.js';
import { readVonBaeyerSkeletons, vonBaeyerNumberings } from './von-baeyer.js';
import { blocks } from './spiro.js';
import { HANTZSCH_ELEMENTS } from './heteromonocycles.js';
import {
  replacementKey,
  replacementPrefix,
  replacementReadings,
  replacementTerms
} from './ring-system-hydrides.js';
/* Monospiro ring systems with a polycyclic component (P-24.3, P-24.5): two ring components, a
   monocycle, a fused system or a von Baeyer system, with one atom in common, named from their
   own names: "espiro[ciclo-hexano-1,1′-indeno]" (different components, in alphanumerical order,
   the locants of the second primed, P-24.5.1), "1,1′-espirobi[indeno]" (identical ones, P-24.3.1).
   Each component keeps its own numbering; of the numberings, the spiro atom takes the lowest
   locants as a set, then in order of citation (P-24.3.3, P-24.5.1). The whole is a skeleton like
   that of a fused system (fused-rings.js): its positions are those of the first component, then
   those of the second without the spiro atom, and the system is made mancude after the skeleton
   is built (P-24.3.2): a mancude component (a fused system, a mancude heteromonocycle) takes part
   in the hydrogenation, its indicated hydrogen and hydro prefixes cited before the whole name;
   a component named as saturated (a cycloalkane, a saturated heteromonocycle such as
   piperidina, a von Baeyer system) keeps its single bonds (P-31.2.3.3.3). A component whose
   heteroatoms take skeletal replacement ("a") prefixes, a von Baeyer system or a monocycle of more
   than ten members (P-22.2.4), is cited by the name of its hydrocarbon, the prefixes before the
   whole name with the locants of the system; the numbering gives low locants to the spiro atom,
   then to those heteroatoms (P-24.3.4, P-24.5.2, P-24.5.4:
   "3-tiaespiro[biciclo[2.2.2]octano-2,9′-fluoreno]", "6,6′-dioxa-3,3′-espirobi[biciclo[3.2.1]octano]").
   Not provided here: double bonds in a component named as saturated
   (spiro[[1]benzofuran-2,1′-cyclohexan]-2′-ene), bridged fused components, three or more components (P-24.4, P-24.6, P-24.7), an atom common to more
   than two components (P-24.8). Depends on no naming operation: fused-rings.js gives the fused
   systems through `context`: fusedMatches(atoms, neighbors, elementOf) → [{template, numberings}]
   and templateNamed(name) → template or null. */

/* Atoms of a component. A larger one is refused: a ladder of 16 rings takes one second and a half, and one of 20,
   eighteen (the limit is not what makes it slow). */
const MAX_COMPONENT_SIZE = 100;

/* ---------------------------------------------------------------- components */

/* A ring component: {name (cited: a locant prefix in brackets, [1]benzofurano, [1,3]dioxolano),
   vowel (the final vowel of the name), elements, bonds (pairs of positions), locants (per
   position), fixed (named as saturated: its bonds stay single), replaceable (a hydrocarbon whose
   heteroatoms take "a" prefixes: its elements are carbon, those of the structure come with the
   numbering)}. A fused name with locants before
   it (1-benzofurano) cites them in brackets (P-24.5.3). */
const bracketLocants = name => name.replace(/^(\d+(?:,\d+)*)-/, '[$1]');
const unbracketLocants = name => name.replace(/^[[(](\d+(?:,\d+)*)[\])]/, '$1-');
const ringBonds = size => Array.from({ length: size }, (_, k) => [k, (k + 1) % size]);
function carbocycleComponent(size) {
  const stem = IUPAC_STEMS[size];
  if (!stem || size < 3) return null;
  return {
    name: 'ciclo' + stem + 'ano',
    vowel: 'o',
    elements: Array(size).fill('C'),
    bonds: ringBonds(size),
    locants: Array.from({ length: size }, (_, k) => k + 1),
    fixed: true,
    // P-22.2.4: a monocycle of more than ten members takes "a" prefixes.
    replaceable: size > 10
  };
}
/* A heteromonocycle, its elements in locant order: the saturated name (piperidina, oxolano,
   [1,3]dioxolano) when `saturated`, the mancude one without indicated hydrogen otherwise
   (pirano, tiofeno), or null. */
function heteromonocycleComponent(elements, saturated) {
  const named = heteromonocycleHydrideName(
    elements,
    elements.map(() => false),
    !saturated
  );
  if (!named) return null;
  return {
    name: bracketLocants(named.base + named.vowel),
    vowel: named.vowel,
    elements: [...elements],
    bonds: ringBonds(elements.length),
    locants: elements.map((_, k) => k + 1),
    fixed: saturated
  };
}
function fusedComponent(template) {
  if (template.fixedBonds.length || template.fixedPositions.length) return null;
  const name = bracketLocants(template.name);
  return {
    name,
    // Its own components, where their places in the name are the same.
    components: name === template.name ? template.components : null,
    vowel: template.vowel,
    elements: [...template.elements],
    bonds: template.bonds.map(([a, b]) => [a, b]),
    locants: [...template.locants],
    fixed: false
  };
}
function vonBaeyerComponent(stem, size, bonds) {
  return {
    // P-23.7: adamantano, cubano.
    name: (RETAINED_VON_BAEYER_STEMS[stem] ?? stem) + 'ano',
    vowel: 'o',
    elements: Array(size).fill('C'),
    bonds,
    locants: Array.from({ length: size }, (_, k) => k + 1),
    fixed: true,
    replaceable: true
  };
}
/* The component a block of the ring system is: {component, numberings (each the block's atoms in
   the order of the component's positions)}, or null when it has no name here. */
function componentOf(atoms, neighbors, orderOf, elementOf, context) {
  const inside = new Set(atoms),
    adj = new Map(atoms.map(atom => [atom, neighbors(atom).filter(other => inside.has(other))])),
    bondCount = atoms.reduce((sum, atom) => sum + adj.get(atom).length, 0) / 2,
    saturated = atoms.every(atom => adj.get(atom).every(other => orderOf(atom, other) === 1)),
    elements = atoms.map(elementOf);
  if (atoms.length > MAX_COMPONENT_SIZE) return null;
  if (bondCount === atoms.length) {
    // A monocycle, its atoms in ring order.
    const cycle = [atoms[0]];
    while (cycle.length < atoms.length)
      cycle.push(adj.get(cycle[cycle.length - 1]).find(other => !cycle.includes(other)));
    const replaced = elements.some(element => element !== 'C') && atoms.length > 10;
    if (replaced && elements.some(element => element !== 'C' && !HANTZSCH_ELEMENTS.includes(element)))
      return null;
    if (replaced || elements.every(element => element === 'C')) {
      const component = saturated && carbocycleComponent(atoms.length);
      if (!component) return null;
      const numberings = [];
      for (let start = 0; start < cycle.length; start++)
        for (const step of [1, cycle.length - 1])
          numberings.push(cycle.map((_, k) => cycle[(start + k * step) % cycle.length]));
      return { component, numberings };
    }
    const numberings = componentNumberings(cycle.map(elementOf)).map(order => order.map(k => cycle[k])),
      component = heteromonocycleComponent(numberings[0].map(elementOf), saturated);
    return component && { component, numberings };
  }
  const matches = context.fusedMatches(atoms, atom => adj.get(atom), elementOf);
  if (matches.length === 1) {
    const component = fusedComponent(matches[0].template);
    return component && { component, numberings: matches[0].numberings };
  }
  if (
    matches.length ||
    !saturated ||
    elements.some(element => element !== 'C' && !HANTZSCH_ELEMENTS.includes(element))
  )
    return null;
  const numbered = vonBaeyerNumberings(atoms, adj);
  if (!numbered) return null;
  const position = new Map(numbered.orders[0].map((atom, k) => [atom, k])),
    bonds = atoms.flatMap(atom =>
      adj
        .get(atom)
        .filter(other => atom < other)
        .map(other => [position.get(atom), position.get(other)])
    );
  return {
    component: vonBaeyerComponent(numbered.stem, atoms.length, bonds),
    numberings: numbered.orders
  };
}

/* ---------------------------------------------------------------- the spiro system */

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
/* The locant of a component's position in the system: primed once for the second component,
   twice for the third… (P-24.4.1, P-24.6). */
const primedBy = (locant, primes) => locant + primes * PRIMED_LOCANT_OFFSET;
// The largest number of components: the primes a locant can bear, plus the unprimed one.
const MAX_COMPONENTS = MAX_PRIMES + 1;
// The most numberings examined for one system (the product of its components' numberings).
const MAX_CHOICES = 50000;
/* The skeleton of an unbranched spiro system of the components `chain`, in order of citation,
   joined by `junctions` ([position in the component before, position in the component after], one
   per spiro atom): {name, base, vowel, closing, locants, elements, bonds, peripheralCount,
   fixedPositions, fixedBonds, componentPositions (the system positions of each component)}, or
   null. The positions are those of the first component, then
   those of each next one without its spiro atom with the one before (which keeps the locant of
   that one). `identical` gives the names of identical components, "espirobi" for two (P-24.3.1),
   "dispiroter" for three (P-24.4.1); otherwise the components are cited in turn (P-24.5.1, P-24.6).
   `replaced` gives, for each position of the system, the element of the structure on a
   replaceable component (null elsewhere): those not carbon are cited as "a" prefixes before the
   name. */
function spiroSkeleton(chain, junctions, identical, replaced = []) {
  const locants = [],
    elements = [],
    bonds = [],
    fixedPositions = [],
    fixedBonds = [],
    positionsOf = [];
  chain.forEach((component, i) => {
    const positions = component.locants.map((locant, k) => {
      if (i && k === junctions[i - 1][1]) return positionsOf[i - 1][junctions[i - 1][0]];
      locants.push(primedBy(locant, i));
      elements.push(component.elements[k]);
      return locants.length - 1;
    });
    positionsOf.push(positions);
    for (const [a, b] of component.bonds) {
      bonds.push([positions[a], positions[b]]);
      if (component.fixed) fixedBonds.push([positions[a], positions[b], 1]);
    }
    if (component.fixed)
      positions.forEach((position, k) => {
        if (!(i && k === junctions[i - 1][1]) && !(i + 1 < chain.length && k === junctions[i][0]))
          fixedPositions.push(position);
      });
  });
  const junctionText = junctions.map(
      ([p, q], i) =>
        citeLocant(primedBy(chain[i].locants[p], i)) +
        ',' +
        citeLocant(primedBy(chain[i + 1].locants[q], i + 1))
    ),
    last = chain[chain.length - 1],
    prefix = replacementPrefix(
      elements.map((_, k) => replaced[k] ?? 'C'),
      locants
    );
  if (prefix === null || (identical && chain.length > 3)) return null;
  replaced.forEach((element, k) => {
    if (element) elements[k] = element;
  });
  const multiplier = chain.length === 2 ? 'e' : IUPAC_MULTIPLIERS[chain.length - 1],
    head =
      (prefix && prefix + (identical ? '-' : '')) +
      (identical
        ? junctionText.join(':') +
          '-' +
          (chain.length === 2 ? 'espirobi[' : multiplier + 'spiroter[') +
          last.name
        : multiplier +
          'spiro[' +
          chain.map((component, i) => (i ? junctionText[i - 1] + '-' : '') + component.name).join('-'));
  return {
    name: head + ']',
    base: head.slice(0, head.length - last.vowel.length),
    vowel: last.vowel,
    closing: ']',
    locants,
    elements,
    bonds,
    peripheralCount: locants.length,
    fixedPositions: [...new Set(fixedPositions)],
    fixedBonds,
    componentPositions: positionsOf,
    components: () => spiroComponents(head + ']')
  };
  /* The components in the name (see fused-rings.js): the heteroatoms of the "a" prefixes, each ring
     component (identical ones, named once, together), and the spiro atoms, to which "espiro[…]" and the
     junction locants belong. */
  function spiroComponents(name) {
    const parts = [],
      spiroSpans = [];
    for (const { start, end, locants: cited } of replacementTerms(prefix))
      parts.push({ spans: [[start, end]], positions: cited.map(loc => locants.indexOf(loc)) });
    let at = prefix.length + (prefix && identical ? 1 : 0);
    if (identical) {
      const from = name.length - 1 - last.name.length;
      spiroSpans.push([at, from]);
      parts.push({ spans: [[from, name.length - 1]], positions: locants.map((_, k) => k) });
    } else {
      chain.forEach((component, i) => {
        const from = i ? at + 1 + junctionText[i - 1].length + 1 : at + multiplier.length + 'spiro['.length,
          end = from + component.name.length;
        spiroSpans.push(i ? [at + 1, from - 1] : [at, from]);
        const inside = component.components?.() ?? [
          { spans: [[0, component.name.length]], positions: component.locants.map((_, k) => k) }
        ];
        for (const { spans, positions } of inside)
          parts.push({
            spans: spans.map(([start, stop]) => [from + start, from + stop]),
            positions: positions.map(k => positionsOf[i][k])
          });
        at = end;
      });
    }
    spiroSpans.push([name.length - 1, name.length]);
    parts.push({ spans: spiroSpans, positions: junctions.map(([p], i) => positionsOf[i][p]) });
    return parts;
  }
}
/* The components of the ring system in a chain, each sharing one atom with the next:
   {parts (each the atoms of a component), spiroAtoms (between each part and the next)}, or null
   when the system is not an unbranched spiro system. */
function spiroChain(atoms, adj) {
  const parts = blocks(atoms, adj).map(block => [...new Set(block.flat())]);
  if (parts.length < 2 || parts.length > MAX_COMPONENTS) return null;
  const shared = (a, b) => parts[a].filter(atom => parts[b].includes(atom)),
    links = parts.map((_, a) => parts.map((__, b) => b).filter(b => b !== a && shared(a, b).length));
  if (links.some(list => list.length > 2 || !list.length)) return null;
  // P-24.8: an atom common to more than two components is not provided.
  for (let a = 0; a < parts.length; a++) for (const b of links[a]) if (shared(a, b).length !== 1) return null;
  const counts = new Map();
  for (const part of parts) for (const atom of part) counts.set(atom, (counts.get(atom) ?? 0) + 1);
  if ([...counts.values()].some(count => count > 2)) return null;
  const order = [links.findIndex(list => list.length === 1)];
  if (order[0] < 0) return null;
  while (order.length < parts.length) {
    const next = links[order[order.length - 1]].find(b => !order.includes(b));
    if (next === undefined) return null;
    order.push(next);
  }
  return {
    parts: order.map(k => parts[k]),
    spiroAtoms: order.slice(1).map((k, i) => shared(order[i], k)[0])
  };
}
/* The spiro locants of a choice, as a key: the lowest as a set, then in order of citation
   (P-24.3.3, P-24.4.2, P-24.5.1, P-24.6.1). */
function spiroKey(cited) {
  return [[...cited].sort((a, b) => a - b), cited];
}
/* P-24.3 – P-24.6: a ring system of two or more components joined in a chain, each pair by one
   atom, at least one of them polycyclic, named as a spiro system of its components: {skeleton (as
   spiroSkeleton gives it), numberings (the system's atoms in the order of its positions, every
   numbering that gives the spiro atoms, then the heteroatoms of "a" prefixes, their lowest
   locants)}, or null. `neighbors(atom)` gives the ring bonds of the system, orderOf their orders,
   elementOf the elements. */
export function chooseSpiroSystem(systemAtoms, neighbors, orderOf, elementOf, context) {
  const atoms = [...systemAtoms],
    adj = new Map(atoms.map(atom => [atom, neighbors(atom)])),
    chain = spiroChain(atoms, adj);
  if (!chain) return null;
  const components = chain.parts.map(part => componentOf(part, neighbors, orderOf, elementOf, context));
  if (components.includes(null)) return null;
  // Monocycles only are named by P-24.2 (spiro.js).
  if (components.every(({ component }) => component.locants.length === component.bonds.length)) return null;
  const names = components.map(({ component }) => component.name),
    identical = names.every(name => name === names[0]) && names.length <= 3,
    // P-24.6: from the terminal component earlier in alphanumerical order; both ways on a tie.
    ends = compareNames(names[0], names[names.length - 1]),
    forward = components.map((_, k) => k),
    directions =
      ends < 0 ? [forward] : ends > 0 ? [[...forward].reverse()] : [forward, [...forward].reverse()];
  if (
    components.reduce((product, { numberings }) => product * numberings.length, directions.length) >
    MAX_CHOICES
  )
    return null;
  let best = null;
  const choices = [];
  for (const direction of directions) {
    const chosen = direction.map(k => components[k]),
      spiroAtoms = direction.slice(1).map((k, i) => chain.spiroAtoms[Math.min(k, direction[i])]);
    // Every combination of the components' numberings.
    const visit = (i, orders) => {
      if (i < chosen.length) {
        for (const order of chosen[i].numberings) visit(i + 1, [...orders, order]);
        return;
      }
      const junctions = spiroAtoms.map((atom, j) => [orders[j].indexOf(atom), orders[j + 1].indexOf(atom)]),
        system = [],
        replaced = [],
        locants = [];
      orders.forEach((order, j) =>
        order.forEach((atom, k) => {
          const component = chosen[j].component;
          if (j && k === junctions[j - 1][1]) {
            if (component.replaceable) replaced[system.indexOf(atom)] = elementOf(atom);
            return;
          }
          system.push(atom);
          replaced.push(component.replaceable ? elementOf(atom) : null);
          locants.push(primedBy(component.locants[k], j));
        })
      );
      const cited = junctions.flatMap(([p, q], j) => [
          primedBy(chosen[j].component.locants[p], j),
          primedBy(chosen[j + 1].component.locants[q], j + 1)
        ]),
        key = [
          ...spiroKey(cited),
          ...replacementKey(
            replaced.map(element => element ?? 'C'),
            locants
          )
        ],
        d = best ? compareNumberingKeys(key, best) : -1;
      if (d < 0) {
        best = key;
        choices.length = 0;
      }
      if (d <= 0) choices.push({ chosen, junctions, replaced, system });
    };
    visit(0, []);
  }
  if (!choices.length) return null;
  const [{ chosen, junctions, replaced }] = choices,
    skeleton = spiroSkeleton(
      chosen.map(({ component }) => component),
      junctions,
      identical,
      replaced
    ),
    distinct = new Map(choices.map(({ system }) => [system.join(','), system]));
  return skeleton && { skeleton, numberings: [...distinct.values()] };
}

/* ---------------------------------------------------------------- name → skeleton */

/* The component a name gives, numbered as its name implies, or null: a cycloalkane, a
   heteromonocycle, a fused system with a name of its own or a systematic one, a von Baeyer
   hydrocarbon. `name` is in the internal spelling, its brackets read as parentheses. */
function componentNamed(name, context) {
  const cyclo = /^ciclo([a-z]+)ano$/.exec(name);
  if (cyclo) {
    const size = Object.keys(IUPAC_STEMS).find(n => IUPAC_STEMS[n] === cyclo[1]);
    if (size) return carbocycleComponent(+size);
  }
  // A fused name with its locants before it in brackets ([1]benzofurano) or of its own
  // ([1,3]dioxolo[4,5-c]pirano).
  const plain = unbracketLocants(name),
    template = context.templateNamed(plain) ?? context.templateNamed(name.replace(/^\(([\d,]+)\)/, '[$1]'));
  if (template) return fusedComponent(template);
  for (const { at, end, hydride } of readHeteromonocycleHydrides(plain))
    if (at === 0 && end + hydride.finalVowel.length === plain.length && !/\dH/.test(plain)) {
      const component = heteromonocycleComponent(hydride.hetero.elements, !hydride.hetero.mancude);
      if (component && component.name.replace(/[[\]]/g, '') === name.replace(/[()[\]]/g, ''))
        return component;
    }
  const vonBaeyer = readVonBaeyerSkeletons(name.replace(/\(([\d.,^]+)\)/, '[$1]')).find(
    skeleton => skeleton.at === 0 && skeleton.end + 3 === name.length && name.endsWith('ano')
  );
  if (vonBaeyer) return vonBaeyerComponent(vonBaeyer.stem, vonBaeyer.size, vonBaeyer.bonds);
  return null;
}
const LOCANT = '\\d+′*[a-i]?′*';
/* The spiro systems named in `text` (internal spelling, brackets read as parentheses):
   [{at, end (after the closing parenthesis), skeleton}], `at` where the name begins (its "a"
   prefixes, or its spiro locants for an "espirobi" or "dispiroter" name). The skeleton is the one
   its spelling gives (the generator's spelling, normalizeEnclosing turning its brackets into
   parentheses, is checked here). */
export function readSpiroSystems(text, context, normalizeEnclosing) {
  const found = [],
    closing = open => {
      let depth = 0;
      for (let k = open; k < text.length; k++)
        if (text[k] === '(') depth++;
        else if (text[k] === ')' && --depth === 0) return k + 1;
      return -1;
    },
    // The last name may have lost its final vowel before a suffix (espiro(…-inden)-4-ol).
    lastNamed = name => ['', 'o', 'a'].map(vowel => componentNamed(name + vowel, context)).find(Boolean),
    // The position of a written locant, primed `primes` times, in a component.
    positionOf = (component, written, primes) => {
      const value = readLocant(written);
      return component.locants.findIndex(locant => Math.abs(primedBy(locant, primes) - value) < 1e-6);
    },
    add = (at, end, chain, written, identical) => {
      if (chain.includes(undefined) || chain.includes(null)) return;
      const junctions = written.map(([first, second], i) => [
        positionOf(chain[i], first, i),
        positionOf(chain[i + 1], second, i + 1)
      ]);
      if (junctions.flat().some(position => position < 0)) return;
      const plain = spiroSkeleton(chain, junctions, identical);
      if (!plain) return;
      // The positions on a replaceable component, which may bear an "a" prefix.
      const replaceable = new Set(
        chain.flatMap((component, i) => (component.replaceable ? plain.componentPositions[i] : []))
      );
      for (const reading of replacementReadings(text.slice(0, at))) {
        const replaced = plain.locants.map((_, k) => (replaceable.has(k) ? 'C' : null));
        let valid = true;
        for (const [locant, element] of reading.atoms) {
          const k = plain.locants.findIndex(value => Math.abs(value - locant) < 1e-6);
          if (k < 0 || replaced[k] !== 'C') valid = false;
          else replaced[k] = element;
        }
        const skeleton = valid && spiroSkeleton(chain, junctions, identical, replaced);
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
  // Different components cited in turn: espiro(A-1,1′-B), dispiro(A-1,1′-B-4′,1′′-C)…
  const junction = new RegExp(`-(${LOCANT}),(${LOCANT})-`, 'g');
  for (const match of text.matchAll(/(espiro|dispiro|trispiro|tetraspiro)\(/g)) {
    const word = match[1],
      count = word === 'espiro' ? 1 : [2, 3, 4].find(n => IUPAC_MULTIPLIERS[n] + 'spiro' === word);
    if (!count) continue;
    const open = match.index + match[0].length - 1,
      at = open - word.length,
      end = closing(open);
    if (end < 0) continue;
    const inner = text.slice(open + 1, end - 1),
      cuts = [...inner.matchAll(junction)];
    // The junctions in turn, the k-th with k−1 primes before the comma and k after.
    const primesOf = written => (written.match(/′/g) ?? []).length,
      picked = [];
    let from = 0;
    for (const cut of cuts)
      if (
        cut.index > from &&
        picked.length < count &&
        primesOf(cut[1]) === picked.length &&
        primesOf(cut[2]) === picked.length + 1
      ) {
        picked.push(cut);
        from = cut.index + cut[0].length;
      }
    if (picked.length !== count) continue;
    const pieces = [];
    let start = 0;
    for (const cut of picked) {
      pieces.push(inner.slice(start, cut.index));
      start = cut.index + cut[0].length;
    }
    pieces.push(inner.slice(start));
    add(
      at,
      end,
      pieces.map((piece, i) => (i === pieces.length - 1 ? lastNamed(piece) : componentNamed(piece, context))),
      picked.map(cut => [cut[1], cut[2]]),
      false
    );
  }
  // Identical components: 1,1′-espirobi(A), 3,3′:6′,6′′-dispiroter(A).
  const identicalName = new RegExp(
    `(?:^|[-(])((${LOCANT},${LOCANT}(?::${LOCANT},${LOCANT})?)-(espirobi|dispiroter)\\()`,
    'g'
  );
  for (const match of text.matchAll(identicalName)) {
    const at = match.index + match[0].length - match[1].length,
      written = match[2].split(':').map(pair => pair.split(',')),
      count = match[3] === 'espirobi' ? 2 : 3;
    if (written.length !== count - 1) continue;
    const open = match.index + match[0].length - 1,
      end = closing(open);
    if (end < 0) continue;
    const component = lastNamed(text.slice(open + 1, end - 1));
    add(at, end, Array(count).fill(component), written, true);
  }
  return found;
}
