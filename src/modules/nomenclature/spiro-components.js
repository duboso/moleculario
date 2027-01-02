import { IUPAC_STEMS, RETAINED_VON_BAEYER_STEMS } from './lexicon.js';
import {
  HANTZSCH_ELEMENTS,
  componentNumberings,
  heteromonocycleHydrideName,
  readHeteromonocycleHydrides
} from './heteromonocycles.js';
import { readVonBaeyerSkeletons, vonBaeyerNumberings } from './von-baeyer.js';
import { perceiveNamedRingSystem, readNamedRingSystems } from './ring-system-hydrides.js';
/* The ring components of a spiro system with a polycyclic component (P-24.3 – P-24.8, spiro-systems.js): a
   monocycle, a fused system, a von Baeyer system, or spirofused monocycles named as a unit (P-24.7.4), each with
   the numbering of its own name. From the structure (componentOf, unitOf) and from a name (componentNamed).
   Depends on no naming operation: fused-rings.js gives the fused systems through `context`:
   fusedMatches(atoms, neighbors, elementOf) → [{template, numberings}] and templateNamed(name) → template or null. */

/* Atoms of a component. A larger one is refused: a ladder of 16 rings takes one second and a half, and one of 20,
   eighteen (the limit is not what makes it slow). */
const MAX_COMPONENT_SIZE = 100;

/* ---------------------------------------------------------------- components */

/* A ring component: {name (cited: a locant prefix in brackets, [1]benzofurano, [1,3]dioxolano),
   vowel (the final vowel of the name), elements, bonds (pairs of positions), locants (per
   position), fixed (named as saturated: its multiple bonds are cited by endings), replaceable (a hydrocarbon whose
   heteroatoms take "a" prefixes: its elements are carbon, those of the structure come with the
   numbering), unit (several rings already spirofused), leading (the spelling of the name where it comes first,
   when it is another one)}. A fused name with locants before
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
  if (template.fixedBonds.length || template.endingBonds.length || template.fixedPositions.length)
    return null;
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
/* P-24.7.4: spirofused monocycles named as a unit, "a" prefixes included (1-oxaespiro[2.3]hexano); cited after another
   component, its heteroatom locants are in brackets ([7]oxadispiro[5.1.5^8.2^6]pentadecano). */
function unitComponent({ size, stem, replacement, elements, bonds }) {
  const name = replacement + stem + 'ano';
  return {
    name: replacement.replace(/(\d+(?:,\d+)*)-/g, '[$1]').replace(/-(?=\[)/g, '') + stem + 'ano',
    leading: name,
    vowel: 'o',
    elements: [...elements],
    bonds,
    locants: Array.from({ length: size }, (_, k) => k + 1),
    fixed: true,
    unit: true
  };
}
/* The spirofused monocycles `atoms` as a component, as componentOf gives it. */
export function unitOf(atoms, neighbors, elementOf) {
  const system = perceiveNamedRingSystem(atoms, neighbors, elementOf);
  return system && { component: unitComponent(system), numberings: system.numberings };
}
/* The component a block of the ring system is: {component, numberings (each the block's atoms in
   the order of the component's positions)}, or null when it has no name here. */
export function componentOf(atoms, neighbors, orderOf, elementOf, context) {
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
      const component = carbocycleComponent(atoms.length);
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
  if (matches.length || elements.some(element => element !== 'C' && !HANTZSCH_ELEMENTS.includes(element)))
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

/* ---------------------------------------------------------------- name → component */

/* The component a name gives, numbered as its name implies, or null: a cycloalkane, a
   heteromonocycle, a fused system with a name of its own or a systematic one, a von Baeyer
   hydrocarbon. `name` is in the internal spelling, its brackets read as parentheses. */
export function componentNamed(name, context) {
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
  const unitName = name.replace(
      /[([](\d+(?:,\d+)*)[\])](?=[a-z])/g,
      (_, locants, at) => (at ? '-' : '') + locants + '-'
    ),
    unit = readNamedRingSystems(unitName).find(
      ({ at, end, system }) => at === 0 && end + 3 === unitName.length && /spiro/.test(system.stem)
    );
  return unit && unitName.endsWith('ano') ? unitComponent(unit.system) : null;
}
