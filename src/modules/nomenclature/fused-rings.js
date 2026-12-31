import { rememberByText } from './remember.js';
import {
  citeLocant,
  IUPAC_MULTIPLIERS,
  LOCANT_PATTERN,
  normalizeEnclosingMarks,
  readLocant
} from './lexicon.js';
import {
  LAMBDA_PATTERN,
  baseElement,
  bondingNumberOf,
  hasLambda,
  lambdaLocants,
  lambdaMark,
  markedElement
} from './bonding-numbers.js';
import { compareNumberingKeys, beginsWithLocant } from './locants.js';
import {
  HANTZSCH_PREFIXES,
  heteromonocycleComponentName,
  hydroPrefix,
  readHydroLocants
} from './heteromonocycles.js';
import { bicyclicFusionName, readBicyclicFusionName } from './fusion-names.js';
import {
  inPolycyclicFusionScope,
  polycyclicFusionName,
  readPolycyclicFusionName,
  retainedPrefix
} from './polycyclic-fusion.js';
import { fusedSystemRings, numberFusedSystem } from './fusion-numbering.js';
import {
  fromRings,
  HYDROCARBON_SERIES,
  hydrocarbonSeriesMember,
  hydrocarbonSeriesMembers
} from './hydrocarbon-series.js';
import { kekuleOrders, maximumMatchingSize, perfectMatching, takesRingDoubleBond } from './ring-matching.js';
import { bridgedSkeleton, chooseBridgedFusion, readBridgePrefixes } from './bridged-fusion.js';
import { replacementKey, replacementPrefix, replacementReadings } from './ring-system-hydrides.js';
import { chooseSpiroSystem, readSpiroSystems } from './spiro-components.js';
/* Fused ring systems as parent hydrides (P-25): each is a template with a fixed numbering
   (P-25.3.3), its atoms in locant order, its bonds, and the elements of its positions. The
   numberings a structure admits are the isomorphisms between the ring system and the template,
   so the symmetry of the system follows from the template alone. Its hydrogenation state is
   expressed like that of a heteromonocycle: indicated hydrogen, added hydrogen and hydro
   prefixes (P-31.2, P-14.7), from the maximum matching of the atoms able to take a double bond
   (ring-matching.js). A bridged fused system (P-25.4, bridged-fusion.js) is a template too: the
   fused system's positions, then those of the bridge atoms, whose bonds are fixed by the bridge
   names and take no part in the hydrogenation. A monospiro system with a polycyclic component
   (P-24.3, P-24.5, spiro-components.js) is one as well: its components' positions, those of a
   component named as saturated fixed, the name ending in a bracket after the final vowel
   (espiro[ciclo-hexano-1,1′-inden]-3′-ol). Depends on no naming operation: the parent
   hydride, the generator and the reader all use it. */

/* P-25.1.1 (Table 2.7), P-25.2.1 (Table 2.8): fused parent hydrides named by retained names, with
   their numbering (the hydrocarbons with systematic names of P-25.1.2 are built by
   hydrocarbon-series.js). Each is [name, periphery, fusion bonds]: the peripheral atoms in
   ring order, each written as its locant (an element symbol before it for a heteroatom), and the
   bonds across the system between fusion atoms. Anthracene, phenanthrene, carbazole, acridine,
   xanthene and purine keep their traditional numbering (P-25.3.3). The peri-fused benzenoids
   (pyrene, phenalene; interior atoms with superscript locants, P-25.3.3.3.1) come from
   hydrocarbon-series.js; perimidine and the other peri-fused heterocycles are not provided. */
const FUSED_PARENTS = [
  ['indeno', '1 2 3 3a 4 5 6 7 7a', '3a-7a'],
  ['naftaleno', '1 2 3 4 4a 5 6 7 8 8a', '4a-8a'],
  ['azuleno', '1 2 3 3a 4 5 6 7 8 8a', '3a-8a'],
  ['fluoreno', '1 2 3 4 4a 4b 5 6 7 8 8a 9 9a', '4a-9a 4b-8a'],
  ['antraceno', '1 2 3 4 4a 10 10a 5 6 7 8 8a 9 9a', '4a-9a 10a-8a'],
  ['fenantreno', '1 2 3 4 4a 4b 5 6 7 8 8a 9 10 10a', '4a-10a 4b-8a'],
  ['criseno', '1 2 3 4 4a 4b 5 6 6a 7 8 9 10 10a 10b 11 12 12a', '4a-12a 4b-10b 6a-10a'],
  ['indol', 'N1 2 3 3a 4 5 6 7 7a', '3a-7a'],
  ['isoindol', '1 N2 3 3a 4 5 6 7 7a', '3a-7a'],
  ['indazol', 'N1 N2 3 3a 4 5 6 7 7a', '3a-7a'],
  ['indolizina', '1 2 3 N4 5 6 7 8 8a', '4-8a'],
  ['pirrolizina', '1 2 3 N4 5 6 7 7a', '4-7a'],
  ['purina', 'N1 2 N3 4 N9 8 N7 5 6', '4-5'],
  ['quinolina', 'N1 2 3 4 4a 5 6 7 8 8a', '4a-8a'],
  ['isoquinolina', '1 N2 3 4 4a 5 6 7 8 8a', '4a-8a'],
  ['quinolizina', '1 2 3 4 N5 6 7 8 9 9a', '5-9a'],
  ['cinolina', 'N1 N2 3 4 4a 5 6 7 8 8a', '4a-8a'],
  ['quinazolina', 'N1 2 N3 4 4a 5 6 7 8 8a', '4a-8a'],
  ['quinoxalina', 'N1 2 3 N4 4a 5 6 7 8 8a', '4a-8a'],
  ['ftalazina', '1 N2 N3 4 4a 5 6 7 8 8a', '4a-8a'],
  // Naphthyridines: retained, with the locants of the nitrogen atoms (Table 2.8).
  ['1,5-naftiridina', 'N1 2 3 4 4a N5 6 7 8 8a', '4a-8a'],
  ['1,6-naftiridina', 'N1 2 3 4 4a 5 N6 7 8 8a', '4a-8a'],
  ['1,7-naftiridina', 'N1 2 3 4 4a 5 6 N7 8 8a', '4a-8a'],
  ['1,8-naftiridina', 'N1 2 3 4 4a 5 6 7 N8 8a', '4a-8a'],
  ['2,6-naftiridina', '1 N2 3 4 4a 5 N6 7 8 8a', '4a-8a'],
  ['2,7-naftiridina', '1 N2 3 4 4a 5 6 N7 8 8a', '4a-8a'],
  ['pteridina', 'N1 2 N3 4 4a N5 6 7 N8 8a', '4a-8a'],
  ['carbazol', '1 2 3 4 4a 4b 5 6 7 8 8a N9 9a', '4a-9a 4b-8a'],
  ['acridina', '1 2 3 4 4a N10 10a 5 6 7 8 8a 9 9a', '4a-9a 10a-8a'],
  ['fenazina', '1 2 3 4 4a N5 5a 6 7 8 9 9a N10 10a', '4a-10a 5a-9a'],
  ['fenantridina', '1 2 3 4 4a N5 6 6a 7 8 9 10 10a 10b', '4a-10b 6a-10a'],
  ['xanteno', '1 2 3 4 4a O10 10a 5 6 7 8 8a 9 9a', '4a-9a 10a-8a'],
  ['tioxanteno', '1 2 3 4 4a S10 10a 5 6 7 8 8a 9 9a', '4a-9a 10a-8a'],
  ['selenoxanteno', '1 2 3 4 4a Se10 10a 5 6 7 8 8a 9 9a', '4a-9a 10a-8a'],
  ['teluroxanteno', '1 2 3 4 4a Te10 10a 5 6 7 8 8a 9 9a', '4a-9a 10a-8a'],
  ['fenotiazina', '1 2 3 4 4a S5 5a 6 7 8 9 9a N10 10a', '4a-10a 5a-9a'],
  ['fenoselenazina', '1 2 3 4 4a Se5 5a 6 7 8 9 9a N10 10a', '4a-10a 5a-9a'],
  ['fenotelurazina', '1 2 3 4 4a Te5 5a 6 7 8 9 9a N10 10a', '4a-10a 5a-9a'],
  ['fenoxazina', '1 2 3 4 4a O5 5a 6 7 8 9 9a N10 10a', '4a-10a 5a-9a'],
  ...phenanthrolines(),
  // Table 2.8, numbered as any fused system: perimidine (peri-fused, an interior carbon atom),
  // thianthrene and phenoxathiine.
  generallyNumbered('perimidina', ['1 2 3 3a 9b 9a', '3a 4 5 6 6a 9b', '6a 7 8 9 9a 9b'], { 1: 'N', 3: 'N' }),
  generallyNumbered('tiantreno', ['1 2 3 4 4a 10a', '4a 5 5a 9a 10 10a', '5a 6 7 8 9 9a'], {
    5: 'S',
    10: 'S'
  }),
  generallyNumbered('fenoxatiina', ['1 2 3 4 4a 10a', '4a 5 5a 9a 10 10a', '5a 6 7 8 9 9a'], {
    5: 'O',
    10: 'S'
  }),
  // P-25.2.2.2: oxantreno; and the selenium and tellurium analogues (selenantreno, fenoxasselenina).
  ...[
    ['oxantreno', 'O', 'O'],
    ['selenantreno', 'Se', 'Se'],
    ['telurantreno', 'Te', 'Te'],
    ['fenoxaselenina', 'O', 'Se'],
    ['fenoxatelurina', 'O', 'Te']
  ].map(([name, first, second]) =>
    generallyNumbered(name, ['1 2 3 4 4a 10a', '4a 5 5a 9a 10 10a', '5a 6 7 8 9 9a'], {
      5: first,
      10: second
    })
  ),
  ...systematicTricyclesAndAnalogues()
].map(([name, periphery, fusion, interior]) => fusedTemplate(name, periphery, fusion, interior));

/* A retained name whose numbering is that of any fused system (P-25.3.3): [name, periphery,
   fusion, interior], the skeleton given as in fromRings. */
function generallyNumbered(name, rings, heteroatoms) {
  const graph = fromRings(name, rings, heteroatoms),
    described = describeNumbering(graph.atoms, graph.neighbors, graph.elementOf);
  if (!described) throw new Error('fused-rings: ' + name + ' cannot be numbered');
  return [name, described.periphery, described.fusion, described.interior];
}

/* Retained and semisystematic parents with other heteroatoms, numbered as any fused system: the
   phosphorus and arsenic analogues of nitrogen systems (Table 2.9: fosfindol, arsinolina), the
   heteranthrenes, with two equal heteroatoms (P-25.2.2.2: silantreno), and "feno" before the
   Hantzsch–Widman name of the central ring, with two different ones (P-25.2.2.3: fenoxassilina,
   fenazafosfinina, fenotiarsinina). */
function systematicTricyclesAndAnalogues() {
  const six = ['1 2 3 4 4a 8a', '4a 5 6 7 8 8a'],
    five = ['1 2 3 3a 7a', '3a 4 5 6 7 7a'],
    linear = ['1 2 3 4 4a 10a', '4a 5 5a 9a 10 10a', '5a 6 7 8 9 9a'],
    elements = ['O', 'S', 'Se', 'Te', 'N', 'P', 'As', 'Sb', 'Si', 'B'],
    pairs = elements.flatMap((first, k) => elements.slice(k + 1).map(second => [first, second]));
  return [
    ...[
      ['P', 'fosf', 'acridofosfina'],
      ['As', 'ars', 'acridarsina']
    ].flatMap(([element, stem, acridine]) => [
      generallyNumbered(stem + 'indol', five, { 1: element }),
      generallyNumbered('iso' + stem + 'indol', five, { 2: element }),
      generallyNumbered(stem + 'indolizina', ['1 2 3 4 8a', '4 5 6 7 8 8a'], { 4: element }),
      generallyNumbered(stem + 'inolina', six, { 1: element }),
      generallyNumbered('iso' + stem + 'inolina', six, { 2: element }),
      generallyNumbered(stem + 'inolizina', ['1 2 3 4 5 9a', '5 6 7 8 9 9a'], { 5: element }),
      generallyNumbered(stem + 'antridina', ['1 2 3 4 4a 10b', '4a 5 6 6a 10a 10b', '6a 7 8 9 10 10a'], {
        5: element
      }),
      // Table 2.9: numbered systematically, not as acridine.
      generallyNumbered(acridine, linear, { 5: element })
    ]),
    ...['P', 'As', 'Si', 'B'].map(element =>
      generallyNumbered(HANTZSCH_PREFIXES[element].slice(0, -1) + 'antreno', linear, {
        5: element,
        10: element
      })
    ),
    // Those with nitrogen and a chalcogen, or two chalcogens, are in the table above.
    ...pairs
      .filter(pair => pair.some(element => ['P', 'As', 'Sb', 'Si', 'B'].includes(element)))
      .map(([first, second]) => {
        const { stem } = heteromonocycleComponentName([first, 'C', 'C', second, 'C', 'C']);
        return generallyNumbered((/^[aeo]/.test(stem) ? 'fen' : 'feno') + stem, linear, {
          5: first,
          10: second
        });
      })
  ];
}

/* Table 2.8: phenanthrolines, the phenanthrene skeleton with one nitrogen atom in each terminal
   ring, named by the locants of the nitrogen atoms in the numbering of the fused system
   (1,10-fenantrolina, 4,7-fenantrolina). */
function phenanthrolines() {
  // Systematic phenanthrene: rings 1 2 3 4 4a 10b, 4a 5 6 6a 10a 10b, 6a 7 8 9 10 10a.
  const ring = (...atoms) => atoms,
    peripheral = Array.from({ length: 14 }, (_, k) => k),
    bonds = [...peripheral.map(k => [k, (k + 1) % 14]), [4, 13], [7, 12]],
    neighbors = peripheral.map(k =>
      bonds.filter(bond => bond.includes(k)).map(([a, b]) => (a === k ? b : a))
    ),
    terminal = [ring(0, 1, 2, 3), ring(8, 9, 10, 11)],
    found = new Map();
  for (const first of terminal[0])
    for (const second of terminal[1]) {
      const elementOf = atom => (atom === first || atom === second ? 'N' : 'C'),
        described = describeNumbering(peripheral, atom => neighbors[atom], elementOf);
      if (!described) continue;
      const name =
        [first, second]
          .map(described.locantOf)
          .sort((a, b) => a - b)
          .join(',') + '-fenantrolina';
      found.set(name, [name, described.periphery, described.fusion]);
    }
  return [...found.values()];
}
/* The numbering of a fused system (fusion-numbering.js) written as a template is: {periphery,
   fusion, interior, locantOf(atom)}, or null. */
function describeNumbering(atoms, neighbors, elementOf) {
  const numbered = numberFusedSystem(atoms, neighbors, elementOf, { peri: true });
  if (!numbered) return null;
  const locantOf = atom => numbered.positions.find(item => item.atom === atom).locant,
    written = list =>
      list
        .map(({ atom, locant }) => (elementOf(atom) === 'C' ? '' : elementOf(atom)) + citeLocant(locant))
        .join(' ');
  return {
    locantOf,
    periphery: written(numbered.positions.slice(0, numbered.peripheralCount)),
    interior: written(numbered.positions.slice(numbered.peripheralCount)),
    fusion: numbered.fusionBonds.map(pair => pair.map(atom => citeLocant(locantOf(atom))).join('-')).join(' ')
  };
}

/* P-25.1.2: the templates of the hydrocarbons with systematic names, made when first needed (null
   for one that cannot be numbered). */
const SERIES_TEMPLATES = new Map();
function seriesTemplate(member) {
  if (!SERIES_TEMPLATES.has(member.name)) {
    const graph = member.build?.(),
      described = graph ? describeNumbering(graph.atoms, graph.neighbors, graph.elementOf) : member.number();
    SERIES_TEMPLATES.set(
      member.name,
      described && fusedTemplate(member.name, described.periphery, described.fusion, described.interior)
    );
  }
  return SERIES_TEMPLATES.get(member.name);
}
/* The parents with a name of their own (retained or P-25.1.2) of `size` atoms and `bondCount`
   bonds. */
function namedParents(size, bondCount) {
  return [
    ...FUSED_PARENTS.filter(template => template.size === size && template.bonds.length === bondCount),
    ...hydrocarbonSeriesMembers(size, bondCount - size + 1)
      .map(seriesTemplate)
      .filter(Boolean)
  ];
}
const isNamedParent = template =>
  FUSED_PARENTS.includes(template) || SERIES_TEMPLATES.get(template.name) === template;
/* The shape of a template drawn as a fused system: {rowLength (the rings in its horizontal row,
   P-25.3.2.4 (g)), ringSizes (descending)}. */
const SHAPES = new WeakMap();
function templateShape(template) {
  if (!SHAPES.has(template)) {
    const positions = template.locants.map((_, k) => k),
      neighbors = k => template.neighbors[k],
      numbered = numberFusedSystem(positions, neighbors, k => template.elements[k], { peri: true });
    SHAPES.set(template, {
      rowLength: numbered?.rowLength ?? 0,
      ringSizes: (fusedSystemRings(positions, neighbors, true) ?? [])
        .map(ring => ring.length)
        .sort((a, b) => b - a)
    });
  }
  return SHAPES.get(template);
}

/* A template: {name, base, vowel, size, locants (numeric: the peripheral positions in ring order,
   peripheralCount of them, then the interior ones, then the bridge atoms), elements, bonds (pairs
   of positions), neighbors, matchable (per position, the bonds a ring double bond may be on), able
   (positions able to take a double bond), indicatedCount, fixedPositions (the atoms of chain
   bridges) and fixedBonds ([a, b, order]: the bonds of chain bridges and those that join a bridge
   to the fused system, P-25.4), unsaturated (the atoms of polyvalent bridges joined by a double
   bond to the fused system, metheno: always with a ring double bond, never with hydrogen added
   by name, P-25.4.2.2), components (null for a name that is not made of others, or a function that gives
   what each part of the name names: [{spans: [[start, end]…] in `name`, positions}]; two components
   fused to one another both have the atoms they share)}. */
function fusedTemplate(name, periphery, fusion, interior = '', components = null) {
  const position = text => {
      const [, element = 'C', locant] = /^([A-Z][a-z]?)?(.+)$/.exec(text);
      return { element, locant: readLocant(locant) };
    },
    peripheral = periphery.split(' ').map(position),
    positions = [...peripheral, ...(interior ? interior.split(' ').map(position) : [])],
    indexOf = text => positions.findIndex(item => item.locant === readLocant(text)),
    vowel = /[ao]$/.test(name) ? name.slice(-1) : '';
  return templateOf({
    name,
    base: name.slice(0, name.length - vowel.length),
    vowel,
    locants: positions.map(item => item.locant),
    elements: positions.map(item => item.element),
    bonds: [
      ...peripheral.map((_, k) => [k, (k + 1) % peripheral.length]),
      ...fusion.split(' ').map(pair => pair.split('-').map(indexOf))
    ],
    peripheralCount: peripheral.length,
    components
  });
}
/* The template of a skeleton {name, base, vowel, locants, elements, bonds, peripheralCount,
   fixedPositions, fixedBonds}: the atoms able to take a double bond are those of the fused system
   that can with all their ring bonds, bridges included (P-25.4.3.4.1: the double bonds are
   assigned after the bridges). */
function templateOf({
  name,
  base,
  vowel,
  locants,
  elements,
  bonds,
  peripheralCount,
  fixedPositions = [],
  fixedBonds = [],
  unsaturated = [],
  closing = '',
  components = null
}) {
  const neighbors = locants.map(() => []),
    // The bonds a ring double bond may be on: those of the fused system and of ring bridges, each
    // hydrogenated apart (P-25.7.1.1); the bonds of chain bridges and those that join a bridge to
    // the fused system keep their order.
    matchable = locants.map(() => []),
    fixed = new Set(fixedBonds.map(([a, b]) => Math.min(a, b) + ',' + Math.max(a, b)));
  for (const [a, b] of bonds) {
    neighbors[a].push(b);
    neighbors[b].push(a);
    if (!fixed.has(Math.min(a, b) + ',' + Math.max(a, b))) {
      matchable[a].push(b);
      matchable[b].push(a);
    }
  }
  const able = locants.flatMap((_, k) =>
    !fixedPositions.includes(k) && takesRingDoubleBond(elements[k], neighbors[k].length) ? [k] : []
  );
  return Object.freeze({
    name,
    base,
    vowel,
    size: locants.length,
    peripheralCount,
    locants,
    elements,
    bonds,
    neighbors,
    matchable,
    able,
    indicatedCount: able.length - 2 * maximumMatchingSize(able, k => matchable[k]),
    fixedPositions,
    fixedBonds,
    unsaturated,
    closing,
    components
  });
}
/* Templates of bridged fused systems (P-25.4), by name. */
const BRIDGED_TEMPLATES = new Map();
function bridgedTemplate(skeleton) {
  if (!BRIDGED_TEMPLATES.has(skeleton.name)) BRIDGED_TEMPLATES.set(skeleton.name, templateOf(skeleton));
  return BRIDGED_TEMPLATES.get(skeleton.name);
}

/* Templates of monospiro systems with a polycyclic component (P-24.3, P-24.5), by name. */
const SPIRO_TEMPLATES = new Map();
function spiroTemplate(skeleton) {
  if (!SPIRO_TEMPLATES.has(skeleton.name)) SPIRO_TEMPLATES.set(skeleton.name, templateOf(skeleton));
  return SPIRO_TEMPLATES.get(skeleton.name);
}
/* P-14.1.3, P-25.6: the template of a fused parent hydride with nonstandard bonding numbers: `elements` are
   the symbols of its positions. The marks follow the heteroatom locants that begin the name
   (1λ⁴,5-benzoditiepina), or stand before it with their own (5λ⁵-quinolizina). */
const LAMBDA_TEMPLATES = new Map();
function lambdaTemplate(template, elements) {
  const heteroatoms = elements.flatMap((symbol, k) => (symbol === 'C' ? [] : [k])),
    lead = /^(\d+(?:,\d+)*)-(?!\()/.exec(template.base),
    led = lead?.[1].split(',').map(item => template.locants.indexOf(readLocant(item))),
    own =
      led &&
      !template.fixedBonds.length &&
      led.length === heteroatoms.length &&
      led.every(k => heteroatoms.includes(k)),
    cite = k => citeLocant(template.locants[k]) + lambdaMark(elements[k]),
    marked = heteroatoms
      .filter(k => lambdaMark(elements[k]))
      .sort((a, b) => template.locants[a] - template.locants[b]),
    // P-24.8.2: with two identical components the mark follows the locant of the spiro atom
    // (2λ⁴,2′-espirobi[[1,3,2]benzodioxatiol]).
    spiro = marked.length === 1 && /^(\d+)(?=,\d+′-espirobi)/.exec(template.base),
    onSpiro = spiro && +spiro[1] === template.locants[marked[0]],
    base = onSpiro
      ? cite(marked[0]) + template.base.slice(spiro[1].length)
      : own
        ? led.map(cite).join(',') + template.base.slice(lead[1].length)
        : marked.map(cite).join(',') + '-' + template.base,
    name = base + template.vowel;
  if (!LAMBDA_TEMPLATES.has(name))
    LAMBDA_TEMPLATES.set(
      name,
      templateOf({
        ...template,
        name,
        base,
        elements: [...elements],
        components: template.components && (() => lambdaComponents(template, base, own || onSpiro, marked))
      })
    );
  return LAMBDA_TEMPLATES.get(name);
}
/* The components of a name with the marks of the λ-convention, from those of `template`, without them: the
   marks are on the locants that begin the name (`within`), or before it, a part of their own. */
function lambdaComponents(template, base, within, marked) {
  const added = base.length - template.base.length,
    components = template.components().map(({ spans, positions }) => ({
      spans: spans.map(([start, end]) => [within && !start ? 0 : start + added, end + added]),
      positions
    }));
  return within ? components : [{ spans: [[0, added - 1]], positions: marked }, ...components];
}
/* A match of a ring system by its elements alone with the bonding numbers of its atoms: of its
   numberings, those that give the lowest locants to the highest ones (P-22.2.7.2). */
function withBondingNumbers(match, elementOf) {
  const { template, numberings } = match,
    keyed = numberings.map(path => ({
      path,
      key: lambdaLocants(path.map(elementOf), k => template.locants[k])
    })),
    best = keyed.reduce((low, item) => (compareNumberingKeys(item.key, low.key) < 0 ? item : low)).key,
    chosen = keyed.filter(({ key }) => !compareNumberingKeys(key, best)).map(({ path }) => path);
  return { ...match, template: lambdaTemplate(template, chosen[0].map(elementOf)), numberings: chosen };
}
/* P-24.3, P-24.5: a ring system named as a monospiro system with a polycyclic component:
   {template, numberings}, or null. */
function matchSpiroTemplate(systemAtoms, ringEdges, elementOf) {
  const chosen = chooseSpiroSystem(
    systemAtoms,
    atom => ringEdges(atom).map(edge => edge.i),
    (a, b) => ringEdges(a).find(edge => edge.i === b)?.o,
    elementOf,
    BRIDGE_CONTEXT
  );
  return chosen && { template: spiroTemplate(chosen.skeleton), numberings: chosen.numberings };
}

/* ---------------------------------------------------------------- structure → template */

/* The fused templates a ring system matches: [{template, numberings}], each numbering the atoms
   of the system in the order of the template's positions. `ringNeighbors(atom)` gives the ring
   bonds of the system; `elementOf(atom)` its element. */
function matchFusedTemplates(systemAtoms, ringNeighbors, elementOf) {
  const atoms = [...systemAtoms],
    bondCount = atoms.reduce((sum, atom) => sum + ringNeighbors(atom).length, 0) / 2,
    found = [];
  for (const template of namedParents(atoms.length, bondCount)) {
    const numberings = templateIsomorphisms(template, atoms, ringNeighbors, elementOf);
    if (numberings.length) found.push({ template, numberings });
  }
  // P-25.3: a system without a retained name takes a systematic fusion name.
  if (!found.length) {
    const named =
        bicyclicFusionName(atoms, ringNeighbors, elementOf) ??
        polycyclicFusionName(atoms, ringNeighbors, elementOf, RETAINED_CONTEXT),
      template = named && systematicTemplate(named);
    if (template)
      found.push({ template, numberings: templateIsomorphisms(template, atoms, ringNeighbors, elementOf) });
  }
  return found;
}
/* P-25.5.1: a system no fusion name describes, as its components are fused three together, named from the
   hydrocarbon with its rings by skeletal replacement, the numbering of the hydrocarbon kept and the
   lowest locants for the heteroatoms (1,3a¹,4,9-tetra-azafenaleno): {template, numberings}, or null. */
function matchReplacedTemplate(systemAtoms, ringNeighbors, elementOf) {
  const atoms = [...systemAtoms],
    bondCount = atoms.reduce((sum, atom) => sum + ringNeighbors(atom).length, 0) / 2,
    elements = atoms.map(elementOf);
  if (bondCount - atoms.length + 1 < 3 || elements.every(element => element === 'C')) return null;
  const rings = fusedSystemRings(atoms, ringNeighbors, true);
  if (
    !rings ||
    !inPolycyclicFusionScope(
      rings.map(ring => ring.length),
      elements
    )
  )
    return null;
  const [hydrocarbon] = matchFusedTemplates(atoms, ringNeighbors, () => 'C');
  if (!hydrocarbon) return null;
  const { template, numberings } = hydrocarbon,
    keyed = numberings.map(path => ({ path, key: replacementKey(path.map(elementOf), template.locants) })),
    best = keyed.reduce((low, item) => (compareNumberingKeys(item.key, low.key) < 0 ? item : low)).key,
    chosen = keyed.filter(({ key }) => !compareNumberingKeys(key, best)).map(({ path }) => path),
    replaced = replacedTemplate(template, chosen[0].map(elementOf));
  return replaced && { template: replaced, numberings: chosen };
}
const REPLACED_TEMPLATES = new Map();
function replacedTemplate(template, elements) {
  const prefix = replacementPrefix(elements, template.locants);
  if (!prefix) return null;
  const name = prefix + template.name;
  if (!REPLACED_TEMPLATES.has(name))
    REPLACED_TEMPLATES.set(
      name,
      templateOf({
        ...template,
        name,
        base: prefix + template.base,
        elements: [...elements],
        components: null
      })
    );
  return REPLACED_TEMPLATES.get(name);
}
/* The template of the "a" prefixes `reading` (replacementReadings) before the name of the hydrocarbon
   `template`: only as that ring system is named, or null. */
function readReplaced(template, reading) {
  const elements = [...template.elements];
  if (!reading.atoms.length || elements.some(element => element !== 'C')) return null;
  for (const [locant, element] of reading.atoms) {
    const k = template.locants.indexOf(locant);
    if (k < 0 || elements[k] !== 'C' || hasLambda([element])) return null;
    elements[k] = element;
  }
  const positions = template.locants.map((_, k) => k),
    neighbors = k => template.neighbors[k],
    elementOf = k => elements[k];
  if (matchFusedTemplates(positions, neighbors, elementOf).length) return null;
  const named = matchReplacedTemplate(positions, neighbors, elementOf)?.template;
  return named?.name === reading.text + template.name ? named : null;
}
/* Every bijection of the template positions onto `atoms` that keeps elements and bonds. */
function templateIsomorphisms(template, atoms, ringNeighbors, elementOf) {
  // Positions in breadth-first order, so that each one after the first has a mapped neighbor.
  const order = [0];
  for (let p = 0; p < order.length; p++)
    for (const next of template.neighbors[order[p]]) if (!order.includes(next)) order.push(next);
  const neighborsOf = new Map(atoms.map(atom => [atom, ringNeighbors(atom)]));
  const image = new Array(template.size).fill(-1),
    used = new Set(),
    results = [];
  (function extend(depth) {
    if (depth === order.length) {
      results.push(image.slice());
      return;
    }
    const position = order[depth],
      mappedNeighbor = template.neighbors[position].find(other => image[other] >= 0),
      options = mappedNeighbor === undefined ? atoms : neighborsOf.get(image[mappedNeighbor]);
    for (const atom of options) {
      if (used.has(atom) || elementOf(atom) !== template.elements[position]) continue;
      const neighbors = neighborsOf.get(atom);
      if (neighbors.length !== template.neighbors[position].length) continue;
      if (template.neighbors[position].some(other => image[other] >= 0 && !neighbors.includes(image[other])))
        continue;
      image[position] = atom;
      used.add(atom);
      extend(depth + 1);
      used.delete(atom);
      image[position] = -1;
    }
  })(0);
  return results;
}

/* P-25.4: a ring system without a fusion name named as a bridged fused system (bridged-fusion.js):
   {template, numberings}, the numberings being those that put the bridges on bonds of their order,
   or null. */
function matchBridgedTemplate(systemAtoms, ringEdges, elementOf) {
  const neighborsOf = new Map([...systemAtoms].map(atom => [atom, ringEdges(atom).map(edge => edge.i)])),
    ringNeighbors = atom => neighborsOf.get(atom),
    orderOf = (a, b) => ringEdges(a).find(edge => edge.i === b)?.o,
    skeleton = chooseBridgedFusion(systemAtoms, ringNeighbors, orderOf, elementOf, BRIDGE_CONTEXT);
  if (!skeleton) return null;
  const template = bridgedTemplate(skeleton),
    // The numberings that put the bridges on bonds of their order in a Kekulé structure of the
    // system with its double bonds where the template admits them (P-25.4: the bonds of chain
    // bridges and those that join a bridge to the fused system keep theirs), with that structure.
    fixedOrder = new Map(
      template.fixedBonds.map(([a, b, order]) => [Math.min(a, b) + ',' + Math.max(a, b), order])
    ),
    numberings = [];
  let edges = null;
  for (const image of templateIsomorphisms(template, [...systemAtoms], ringNeighbors, elementOf)) {
    const position = new Map(image.map((atom, k) => [atom, k])),
      orderAt = (a, b) => {
        const [p, q] = [position.get(a), position.get(b)];
        return fixedOrder.get(Math.min(p, q) + ',' + Math.max(p, q));
      },
      orders = kekuleOrders(systemAtoms, ringNeighbors, orderOf, (a, b) => orderAt(a, b) !== 1);
    if (!orders || !template.fixedBonds.every(([a, b, order]) => orders(image[a], image[b]) === order))
      continue;
    numberings.push(image);
    edges ??= atom => ringEdges(atom).map(edge => ({ ...edge, o: orders(atom, edge.i) }));
  }
  return numberings.length ? { template, numberings, edges } : null;
}
/* What bridged-fusion.js needs of the fused systems. */
const BRIDGE_CONTEXT = Object.freeze({
  fusedMatches: (atoms, neighbors, elementOf) => matchFusedTemplates(atoms, neighbors, elementOf),
  shape: template => templateShape(template),
  // A bridge of a fused system has the name of its hydride (P-25.4.2.1.3): one of its own.
  prefixOf: template => (isNamedParent(template) ? retainedPrefix(template.name) : null),
  templateNamed: name => fusedTemplateNamed(name)
});

/* A ring system named as a fused parent hydride: {template, numberings, saturated (its atoms able
   to take a ring double bond that have none: indicated hydrogen, hydro prefixes or added
   hydrogen, P-31.2), doubles (the number of ring double bonds)}, or null when no fused name is
   provided for it or its ring bonds are not those of a mancude or hydrogenated system. The atoms
   of bridges keep the bonds their names give (P-25.4.2). `ringEdges(atom)` gives its ring bonds as
   {i, o}. */
export function perceiveFusedSystem(systemAtoms, ringEdges, elementOf) {
  // The same system is asked for by each way of naming the structure and each numbering of its parent.
  const edgesOf = new Map([...systemAtoms].map(atom => [atom, ringEdges(atom)])),
    key = [...edgesOf]
      .map(([atom, edges]) => atom + elementOf(atom) + edges.map(edge => edge.i + ':' + edge.o).join(','))
      .join(';');
  let perceived = PERCEIVED.get(key);
  if (perceived === undefined) {
    perceived = perceiveSystem(systemAtoms, atom => edgesOf.get(atom), elementOf);
    if (PERCEIVED.size >= MAX_PERCEIVED) PERCEIVED.clear();
    PERCEIVED.set(key, perceived);
  }
  return (
    perceived && {
      ...perceived,
      numberings: perceived.numberings.map(path => path.slice()),
      saturated: new Set(perceived.saturated)
    }
  );
}
// The systems perceived last, by their atoms, elements and bonds.
const PERCEIVED = new Map(),
  MAX_PERCEIVED = 200;
function perceiveSystem(systemAtoms, ringEdges, symbolOf) {
  const marked = hasLambda([...systemAtoms].map(symbolOf)),
    elementOf = marked ? atom => baseElement(symbolOf(atom)) : symbolOf;
  const matches = matchFusedTemplates(systemAtoms, atom => ringEdges(atom).map(edge => edge.i), elementOf),
    [match, ...others] = matches.length
      ? matches
      : [
          matchReplacedTemplate(systemAtoms, atom => ringEdges(atom).map(edge => edge.i), elementOf) ??
            matchBridgedTemplate(systemAtoms, ringEdges, elementOf) ??
            matchSpiroTemplate(systemAtoms, ringEdges, elementOf)
        ];
  if (!match || others.length) return null;
  const numbered = marked ? withBondingNumbers(match, symbolOf) : match;
  return fusedSaturation(systemAtoms, match.edges ?? ringEdges, numbered);
}
/* The saturation of a ring system matched to a template: {template, numberings, saturated,
   doubles}, or null when its ring bonds are not those of the template's mancude or hydrogenated
   forms. */
function fusedSaturation(systemAtoms, ringEdges, { template, numberings }) {
  const positionOf = new Map(numberings[0].map((atom, k) => [atom, k])),
    saturated = new Set();
  let doubles = 0;
  for (const atom of systemAtoms) {
    const edges = ringEdges(atom),
      ringDoubles = edges.filter(edge => edge.o === 2).length,
      position = positionOf.get(atom);
    if (edges.some(edge => edge.o !== 1 && edge.o !== 2) || ringDoubles > 1) return null;
    doubles += ringDoubles;
    if (template.fixedPositions.includes(position)) continue;
    const able = template.able.includes(position),
      // A double bond to a chain bridge is not one of the ring system.
      fusedDoubles = edges.filter(
        edge => edge.o === 2 && !template.fixedPositions.includes(positionOf.get(edge.i))
      );
    if (fusedDoubles.length !== ringDoubles || (ringDoubles && !able)) return null;
    if (!ringDoubles && template.unsaturated.includes(position)) return null;
    if (able && !ringDoubles) saturated.add(atom);
  }
  return { template, numberings, saturated, doubles: doubles / 2 };
}

/* ---------------------------------------------------------------- hydrogenation */

/* Whether the template, with indicated hydrogen at `indicated` (locants), has a mancude form. */
function fusedAdmitsIndicated(template, indicated) {
  if (
    indicated.length !== template.indicatedCount ||
    indicated.some(loc => !template.able.includes(template.locants.indexOf(loc))) ||
    indicated.some(loc => template.unsaturated.includes(template.locants.indexOf(loc)))
  )
    return false;
  return Boolean(fusedDoubleBonds(template, indicated));
}
/* The double bonds (pairs of positions) of one Kekulé form of the template with the atoms at
   `saturatedLocants` left without a ring double bond, or null when there is none. The bonds of
   bridges are fixed: their double bonds are always there, and a bridge atom (with a double-bonded
   suffix, 11-ona) changes nothing. */
export function fusedDoubleBonds(template, saturatedLocants) {
  const saturated = new Set(
    saturatedLocants
      .map(loc => template.locants.indexOf(loc))
      .filter(k => !template.fixedPositions.includes(k))
  );
  if (
    saturated.has(-1) ||
    [...saturated].some(k => !template.able.includes(k) || template.unsaturated.includes(k))
  )
    return null;
  const matching = perfectMatching(
    template.able.filter(k => !saturated.has(k)),
    k => template.matchable[k]
  );
  return (
    matching && [
      ...matching,
      ...template.fixedBonds.filter(([, , order]) => order === 2).map(([a, b]) => [a, b])
    ]
  );
}

/* ---------------------------------------------------------------- names */

/* The name of a fused parent hydride with its indicated hydrogen, split as {base, vowel} like a
   heteromonocycle name (the final vowel elided before a vowel: naftalen-2-ol, quinolin-8-ol). */
export function fusedHydrideName(template, indicated) {
  const hydrogen = indicated.length ? indicated.map(loc => citeLocant(loc) + 'H').join(',') + '-' : '';
  return { base: hydrogen + template.base, vowel: template.vowel, closing: template.closing };
}
/* The name of a fused parent hydride with its hydrogenation, {name, indicated, hydro, saturated}
   (see describeSubstitutiveName), as {base, vowel}: hydro prefixes, cited just before it (P-31.2.1),
   without locants when no ring double bond is left (P-31.1.4.2.4: decahydronaphthalene,
   hexahydro-1H-isoindole-1,3(2H)-dione), then indicated hydrogen and the name; or null. */
export function fusedHydrideSpelling({ name, indicated, hydro, saturated }) {
  const template = fusedTemplateNamed(name);
  if (!template) return null;
  const named = fusedHydrideName(template, indicated),
    hydroText = saturated && hydro.length ? IUPAC_MULTIPLIERS[hydro.length] + 'hidro' : hydroPrefix(hydro);
  if (typeof hydroText !== 'string') return null;
  return {
    base: hydroText + (hydroText && beginsWithLocant(named.base) ? '-' : '') + named.base,
    vowel: named.vowel,
    closing: named.closing
  };
}
/* Templates of systematic fusion names (fusion-names.js), by name. */
const SYSTEMATIC_TEMPLATES = new Map();
function systematicTemplate({ name, periphery, fusion, interior, components }) {
  if (!SYSTEMATIC_TEMPLATES.has(name))
    SYSTEMATIC_TEMPLATES.set(name, fusedTemplate(name, periphery, fusion, interior, components));
  return SYSTEMATIC_TEMPLATES.get(name);
}
const FUSED_PARENTS_BY_NAME = new Map(FUSED_PARENTS.map(template => [template.name, template]));
/* The template of a description (by name): a retained name or a systematic fusion name. */
export function fusedTemplateNamed(name) {
  const retained = FUSED_PARENTS_BY_NAME.get(name),
    member = hydrocarbonSeriesMember(name);
  if (retained) return retained;
  if (member) return seriesTemplate(member);
  if (SYSTEMATIC_TEMPLATES.has(name)) return SYSTEMATIC_TEMPLATES.get(name);
  if (BRIDGED_TEMPLATES.has(name)) return BRIDGED_TEMPLATES.get(name);
  if (SPIRO_TEMPLATES.has(name)) return SPIRO_TEMPLATES.get(name);
  if (name.includes('λ')) return LAMBDA_TEMPLATES.get(name) ?? null;
  if (REPLACED_TEMPLATES.has(name)) return REPLACED_TEMPLATES.get(name);
  const named = readBicyclicFusionName(name) ?? readPolycyclicFusionName(name, RETAINED_CONTEXT);
  return named ? systematicTemplate(named) : readBridgedTemplate(name);
}
/* P-25.4: the template of a bridged fused name in the spelling the generator gives it (each
   template has one name), or null. Of the readings with that name, the one with the fewest double
   bonds from the bridges to the fused system, as the generator chooses (bridgeKekuleForms):
   (azenometeno) with its double bond inside, which admits 9,10-di-hidro. Templates are kept by
   name, so both have to give the same one. */
function readBridgedTemplate(name) {
  if (!/^\d/.test(name)) return null;
  let best = null;
  for (const { end, bridges } of readBridgePrefixes(name, BRIDGE_CONTEXT)) {
    const skeleton = bridgeFused(fusedTemplateNamed(name.slice(end)), bridges);
    if (skeleton?.name === name) best = preferredReading(best, skeleton);
  }
  return best && bridgedTemplate(best);
}
const preferredReading = (best, other) =>
  best && best.unsaturated.length <= other.unsaturated.length ? best : other;
/* The skeleton of a fused system (not itself bridged) with bridges, or null when it is not one. */
function bridgeFused(fused, bridges) {
  if (!fused || fused.fixedBonds.length) return null;
  return bridgedSkeleton(fused, bridges);
}
/* Whether an atom has more ring bonds than its bonding number (P-14.1): only a name with its λ may
   say so. */
const isOverbonded = template =>
  template.elements.some((symbol, k) => template.neighbors[k].length > bondingNumberOf(symbol));
/* What the names of polycyclic systems need of the retained ones (polycyclic-fusion.js). */
const RETAINED_CONTEXT = Object.freeze({
  templatesOf: (size, bondCount) => namedParents(size, bondCount),
  rowLength: template => templateShape(template).rowLength,
  isomorphisms: (template, atoms, neighbors, elementOf) =>
    templateIsomorphisms(template, atoms, neighbors, elementOf),
  templateNamed: name => fusedTemplateNamed(name),
  templateOf: named => systematicTemplate(named)
});
/* The prefixes of a fusion name, each [locants]stem[descriptor] (P-25.3.1.3), one after another. */
const FUSION_PREFIX_CHAIN =
    /(?:(?:\[\d+(?:,\d+)*\])?[a-z]+\[[^[\]]+\]|(?:bis|tris|tetrakis)\([^()]+\)\[[^[\]]+\])+/g,
  // The longest base component, with its heteroatom locants ([1,2,4]triazino, [12]anuleno), unless it is
  // a ring of more than ten members ([1,4,7,10,13,16]hexaoxaciclooctadecina).
  MAX_BASE_LENGTH = 30,
  MACROCYCLE_BASE = /(?:\[\d+(?:,\d+)*\])?[a-z]+ciclo[a-z]+?in(?=[ao]|$|[^a-z])/y;
function lastBaseEnd(text, from) {
  MACROCYCLE_BASE.lastIndex = from;
  const large = MACROCYCLE_BASE.exec(text);
  return Math.min(text.length, large ? MACROCYCLE_BASE.lastIndex : from + MAX_BASE_LENGTH);
}
/* Where a systematic fusion name may be in `text`: [{at, template}], `at` where the name begins.
   A benzo name begins with its heteroatom locants (1-benzofurano); a name of two or more
   components is a chain of prefixes, each with its fusion descriptor, then its base component. */
function systematicNamesIn(text) {
  const found = [],
    tryName = (start, end) => {
      const base = text.slice(start, end);
      // A name ends in a letter, or in the parenthesis of a multiplied base (P-25.3.7.1:
      // benzo[1,2-c:3,4-c′]bis([1,2,5]oxadiazol)), which has no final vowel to elide.
      for (const vowel of base.endsWith(')') ? [''] : ['', 'a', 'o']) {
        const template = /[a-z)]$/.test(base) && fusedTemplateNamed(base + vowel);
        if (template && template.base === base && !isNamedParent(template))
          found.push({ at: start, template });
      }
    };
  for (const match of text.matchAll(/(?<![\d,])\d+(?:,\d+)*-benz/g))
    for (
      let after = match.index + match[0].length, end = after + 3, last = lastBaseEnd(text, after);
      end <= last;
      end++
    )
      tryName(match.index, end);
  // A name of two or more components: prefixes, each with its fusion descriptor ([2,3-b], [b],
  // [4′,5′:5,6], [7]) or a multiplied composite one (bis(…)[…], P-25.3.6.3), then the base. It
  // begins at a bracket ([1,2,4]triazolo), at a prefix right after a descriptor, or within the
  // letters before the first bracket, right after a substituent prefix (3-metilimidazo…,
  // 2,3-di-hidrotieno…); never inside the parentheses of bis(…).
  for (const chain of text.matchAll(FUSION_PREFIX_CHAIN)) {
    const after = chain.index + chain[0].length,
      starts = [];
    let depth = 0,
      bracketSeen = false;
    for (let at = chain.index; at < after; at++) {
      const char = text[at];
      if (char === '[' && !depth) starts.push(at);
      else if (/[a-z]/.test(char) && !depth && (!bracketSeen || text[at - 1] === ']')) starts.push(at);
      if (char === '[' || char === '(') {
        depth++;
        bracketSeen = true;
      } else if (char === ']' || char === ')') depth--;
    }
    for (const start of starts)
      for (let end = after + 3; end <= lastBaseEnd(text, after); end++) tryName(start, end);
  }
  return found;
}
/* The stems of the parents with a name of their own, each with its template. */
const NAMED_STEMS = [
  ...FUSED_PARENTS.map(template => ({ base: template.base, template: () => template })),
  ...HYDROCARBON_SERIES.map(member => ({
    base: member.name.replace(/o$/, ''),
    template: () => seriesTemplate(member)
  }))
];
/* By stem, the longer stems that end in it (isoindol, of indol). */
const LONGER_STEMS = new Map(
  NAMED_STEMS.map(({ base }) => [
    base,
    NAMED_STEMS.filter(other => other.base !== base && other.base.endsWith(base)).map(other => other.base)
  ])
);
// Indicated hydrogen before a name: 1h-, 2h,6h-, 3a²h- (internal spelling).
const INDICATED_BEFORE = new RegExp(`(?:((?:${LOCANT_PATTERN}h,)*${LOCANT_PATTERN}h)-)?$`);
const MARKS = new RegExp(LAMBDA_PATTERN, 'g');
/* A text without the marks of the λ-convention: {text, marks (Map index, in the text left, of the
   place each mark followed → mark), sourceIndex(index in the text left)}. */
function withoutMarks(source) {
  const marks = new Map();
  let text = '',
    last = 0;
  for (const match of source.matchAll(MARKS)) {
    text += source.slice(last, match.index);
    marks.set(text.length, match[0]);
    last = match.index + match[0].length;
  }
  text += source.slice(last);
  const sourceIndex = index =>
    index + [...marks].reduce((sum, [at, mark]) => sum + (at < index ? mark.length : 0), 0);
  return { text, marks, sourceIndex };
}
// The locants just before a name: 5- in 5λ⁵-quinolizina, whose mark is taken out.
const LOCANTS_BEFORE = new RegExp(`(?:^|[^\\d′])((?:(?:${LOCANT_PATTERN}),)*(?:${LOCANT_PATTERN}))-$`);
/* The template of a name that begins at `from` with the marks on its own leading locants, or on
   those before it (5λ⁵-quinolizina): {start, template}, or null when they do not fit it. */
function readMarks(text, marks, from, template) {
  const own = /^(\d+′*(?:,\d+′*)*)-/.exec(text.slice(from)),
    lead = LOCANTS_BEFORE.exec(text.slice(0, from)),
    locantsFrom = (list, start) => {
      let at = start;
      return list.split(',').map(item => {
        at += item.length + 1;
        return { locant: readLocant(item), mark: marks.get(at - 1) };
      });
    },
    inName = own ? locantsFrom(own[1], from).filter(item => item.mark) : [],
    ahead = lead ? locantsFrom(lead[1], from - 1 - lead[1].length) : [],
    items = inName.length ? inName : ahead;
  if (!items.length || items.some(item => !item.mark)) return { start: from, template };
  const elements = template.elements.slice();
  for (const { locant, mark } of items) {
    const k = template.locants.indexOf(locant);
    if (k < 0 || elements[k] === 'C') return null;
    elements[k] = markedElement(elements[k], mark);
  }
  return {
    start: inName.length ? from : from - 1 - lead[1].length,
    template: hasLambda(elements) ? lambdaTemplate(template, elements) : template
  };
}
/* Every way to read a fused parent hydride in `text` (internal spelling): [{at, end, hydride}] as
   readHeteromonocycleHydrides gives them, `at` where its name begins (indicated hydrogen
   included), `end` where its stem ends; hydride.fused = {name, indicated}. Without indicated
   hydrogen, a system that needs it takes the lowest locants possible (indeno is read as
   1H-indeno). */
export const readFusedHydrides = rememberByText(source => {
  const { text, marks, sourceIndex } = withoutMarks(source),
    readings = [],
    places = [];
  for (const { base, template } of NAMED_STEMS)
    for (let at = text.indexOf(base); at >= 0; at = text.indexOf(base, at + 1)) {
      // A longer stem that contains this one (isoindol, isoquinolina, tioxanteno) is its own.
      const end = at + base.length;
      if (LONGER_STEMS.get(base).some(longer => text.endsWith(longer, end))) continue;
      const found = template();
      if (found) places.push({ at, template: found });
    }
  const read = (from, end, unmarked) => {
    const marked = marks.size ? readMarks(text, marks, from, unmarked) : { start: from, template: unmarked };
    if (!marked || isOverbonded(marked.template)) return;
    const { start, template } = marked,
      before = INDICATED_BEFORE.exec(text.slice(0, start)),
      given = before[1] ? before[1].split(',').map(item => readLocant(item.slice(0, -1))) : null;
    let indicated = null;
    if (given) indicated = fusedAdmitsIndicated(template, given) ? given : null;
    else indicated = lowestIndicated(template);
    if (!indicated) return;
    readings.push({
      at: sourceIndex(start - before[0].length),
      end: sourceIndex(end),
      hydride: {
        length: template.size,
        cyclic: true,
        aromatic: false,
        namedSaturation: true,
        finalVowel: template.vowel,
        closing: normalizeEnclosingMarks(template.closing),
        positionsEquivalent: false,
        fused: { name: template.name, indicated }
      }
    });
  };
  const found = [...places, ...systematicNamesIn(text)];
  // P-25.5.1: "a" prefixes before the name of a hydrocarbon.
  for (const { at, template } of found.slice())
    for (const reading of replacementReadings(text.slice(0, at))) {
      const replaced = readReplaced(template, reading);
      if (replaced) found.push({ at: at - reading.text.length, template: replaced });
    }
  // P-24.3, P-24.5: monospiro systems with a polycyclic component; the stem ends before the final
  // vowel of the last component, the closing bracket after it.
  for (const { at, skeleton } of readSpiroSystems(text, BRIDGE_CONTEXT, normalizeEnclosingMarks)) {
    const template = spiroTemplate(skeleton);
    read(at, at + normalizeEnclosingMarks(template.base).length, template);
  }
  for (const { at, template } of found) read(at, at + template.base.length, template);
  // P-25.4: bridge prefixes before the name of a fused system (9,10-etanoantraceno,
  // 10,5-[2,3]furanobenzo[g]quinolina), the indicated hydrogen before them all
  // (9H-9,10-etanoacridina, P-25.7.1.3.3). They begin with a locant, at the start or after a hyphen
  // or a parenthesis; the fused name begins where they end.
  for (let start = 0; start < text.length; start++) {
    if (!/\d/.test(text[start]) || (start && !/[-(]/.test(text[start - 1]))) continue;
    // Per name and end, the reading its template is made from (readBridgedTemplate).
    const skeletons = new Map();
    for (const { end, bridges } of readBridgePrefixes(text.slice(start), BRIDGE_CONTEXT)) {
      const at = start + end,
        named = [
          ...found.filter(place => place.at === at && isNamedParent(place.template)),
          ...systematicNamesIn(text.slice(at))
            .filter(place => place.at === 0)
            .map(place => ({ at, template: place.template }))
        ];
      for (const { template } of named) {
        const skeleton = bridgeFused(template, bridges);
        if (!skeleton) continue;
        const last = at + template.base.length,
          key = skeleton.name + ' ' + last;
        skeletons.set(key, { last, skeleton: preferredReading(skeletons.get(key)?.skeleton, skeleton) });
      }
    }
    for (const { last, skeleton } of skeletons.values()) read(start, last, bridgedTemplate(skeleton));
  }
  return readings;
});
/* P-58.2.2: whether position `k` of a mancude parent cannot bear a suffix without added hydrogen: a fusion
   atom, unless its bonding number leaves room for it (5λ⁵-quinolizin-5-ílio). */
export function lacksSuffixRoom({ neighbors, elements, able }, k) {
  const count = neighbors[k]?.length ?? 0;
  return able.includes(k) && count > 2 && count + 2 > (bondingNumberOf(elements[k]) ?? 0);
}
/* P-25, P-31.2: the double bonds of a fused parent read with its hydro prefixes (`hydro`, a match
   of HYDRO_PREFIXES), added hydrogen and suffix or free valence (`suffixLocants`, double-bonded
   or not): one Kekulé form with every other atom able to take a double bond saturated. Returns
   the hydride with fused.doubles, or null. */
export function readFusedHydrogenation(hydride, suffixLocants, doubleBonded, hydro, added) {
  const template = fusedTemplateNamed(hydride.fused.name),
    { indicated } = hydride.fused,
    // Suffix atoms without a ring double bond: a double-bonded suffix (-one), and any suffix on a
    // fusion atom (naphthalene-4a(2H)-carboxylic acid, P-58.2.2).
    suffixed = suffixLocants.filter(
      loc =>
        doubleBonded ||
        lacksSuffixRoom(template, template.locants.indexOf(loc)) ||
        // quinoline-1(2H)-carboxylic acid: the nitrogen atom has no hydrogen of its own.
        (added.length > 0 &&
          template.elements[template.locants.indexOf(loc)] === 'N' &&
          !indicated.includes(loc) &&
          !hydro?.[1]?.split(',').some(item => readLocant(item) === loc))
    ),
    unlocated = hydro && !hydro[1],
    // Hydro prefixes without locants saturate every position left (decahydronaphthalene,
    // hexahydro-1H-isoindole-1,3(2H)-dione).
    hydroLocants = hydro
      ? readHydroLocants(
          hydro,
          unlocated
            ? template.able
                .filter(k => !template.unsaturated.includes(k))
                .map(k => template.locants[k])
                .filter(loc => !indicated.includes(loc) && !added.includes(loc) && !suffixed.includes(loc))
            : null
        )
      : [];
  if (!hydroLocants) return null;
  const doubles = fusedDoubleBonds(template, [...indicated, ...hydroLocants, ...added, ...suffixed]);
  return (
    doubles && {
      ...hydride,
      fused: { ...hydride.fused, doubles, hydro: hydroLocants, added, saturated: Boolean(unlocated) }
    }
  );
}
/* The indicated hydrogen of lowest locants a template admits ([] when it needs none). */
function lowestIndicated(template) {
  const ableLocants = template.able
    .filter(k => !template.unsaturated.includes(k))
    .map(k => template.locants[k])
    .sort((a, b) => a - b);
  function choose(from, chosen) {
    if (chosen.length === template.indicatedCount)
      return fusedAdmitsIndicated(template, chosen) ? chosen : null;
    for (let k = from; k < ableLocants.length; k++) {
      const found = choose(k + 1, [...chosen, ableLocants[k]]);
      if (found) return found;
    }
    return null;
  }
  return choose(0, []);
}
