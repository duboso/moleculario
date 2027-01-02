import { rememberByText } from './remember.js';
import {
  LAMBDA_PATTERN,
  baseElement,
  bondingNumberOf,
  hasLambda,
  lambdaLocants,
  lambdaMark,
  markedElement
} from './bonding-numbers.js';
import { groupBy } from '../constants.js';
import {
  citeLocant,
  IUPAC_MULTIPLIERS,
  IUPAC_ROOTS,
  IUPAC_STEMS,
  LOCANT_PATTERN,
  readLocant
} from './lexicon.js';
import { beginsWithLocant, compareNumberingKeys } from './locants.js';
import { perfectMatching } from './ring-matching.js';
/* Names of heteromonocyclic parent hydrides (P-22.2): retained names and Hantzsch–Widman names,
   saturated and mancude, with their numbering (P-22.2.2.1.3, P-14.4) and indicated hydrogen
   (P-14.7); the rings as parents of substitutive names and as fusion components. Depends on no
   naming operation, so the parser, the grammar and the generator all use it. */
/* P-22.2.2.1.6: the six-membered rings whose stems are those of group 6A (tiano, selenina). */
const GROUP_6A = Object.freeze(['O', 'S', 'Se', 'Te', 'Bi']);
/* Retained parent hydrides for common small saturated heterocycles. Larger
   rings use the systematic Hantzsch-Widman size stem and heteroatom prefix. */
const HETEROCYCLE_PARENTS = Object.freeze({
  'O:3': { name: 'oxiran', hydride: 'oxirano', size: 3, hetero: 'O' },
  'O:4': { name: 'oxetan', hydride: 'oxetano', size: 4, hetero: 'O' },
  'O:5': { name: 'oxolan', hydride: 'oxolano', size: 5, hetero: 'O' },
  'O:6': { name: 'oxan', hydride: 'oxano', size: 6, hetero: 'O' },
  'N:3': { name: 'aziridin', hydride: 'aziridina', size: 3, hetero: 'N' },
  'N:4': { name: 'azetidin', hydride: 'azetidina', size: 4, hetero: 'N' },
  'N:5': { name: 'pirrolidin', hydride: 'pirrolidina', size: 5, hetero: 'N' },
  'N:6': { name: 'piperidin', hydride: 'piperidina', size: 6, hetero: 'N' },
  'S:3': { name: 'tiiran', hydride: 'tiirano', size: 3, hetero: 'S' },
  'S:4': { name: 'tietan', hydride: 'tietano', size: 4, hetero: 'S' },
  'S:5': { name: 'tiolan', hydride: 'tiolano', size: 5, hetero: 'S' },
  'S:6': { name: 'tian', hydride: 'tiano', size: 6, hetero: 'S' },
  // Hantzsch–Widman names of the other rings of one heteroatom (selenolano, silinano, fosfolano).
  ...Object.fromEntries(
    [
      ['Se', 'selen'],
      ['Te', 'telur'],
      ['P', 'fosf'],
      ['As', 'ars'],
      ['Sb', 'estib'],
      ['Bi', 'bism'],
      ['Si', 'sil'],
      ['Ge', 'germ'],
      ['Sn', 'estan'],
      ['Pb', 'plumb'],
      ['B', 'bor'],
      // P-68.5.1: a halogen atom is a ring atom with the bonding numbers 3 and 5 only (1λ³-iodinano).
      ['F', 'fluor'],
      ['Cl', 'clor'],
      ['Br', 'brom'],
      ['I', 'iod']
    ].flatMap(([hetero, stem]) =>
      [
        [3, 'iran'],
        [4, 'etan'],
        [5, 'olan'],
        [6, GROUP_6A.includes(hetero) ? 'an' : 'inan']
      ].map(([size, ending]) => [
        hetero + ':' + size,
        { name: stem + ending, hydride: stem + ending + 'o', size, hetero }
      ])
    )
  )
});
const HETEROCYCLE_SIZE_STEMS = Object.freeze({ 7: 'ep', 8: 'oc', 9: 'on', 10: 'ec' });
function heterocycleParent(element, size) {
  const retained = HETEROCYCLE_PARENTS[element + ':' + size];
  if (retained) return retained;
  const stem = HETEROCYCLE_SIZE_STEMS[size],
    prefix = HANTZSCH_PREFIXES[element]?.slice(0, -1);
  if (!stem || !prefix) return null;
  const name = prefix + stem + 'an';
  return { name, hydride: name + 'o', size, hetero: element };
}
function allHeterocycleParents() {
  const parents = Object.values(HETEROCYCLE_PARENTS);
  for (const element of HANTZSCH_ELEMENTS)
    for (const size of Object.keys(HETEROCYCLE_SIZE_STEMS)) parents.push(heterocycleParent(element, +size));
  return parents;
}
/* Hantzsch–Widman names of saturated monocycles (P-22.2.2): prefixes in the order
   F > Cl > Br > I > O > S > Se > Te > N > P > As > Sb > Bi > Si > Ge > Sn > Pb > B (P-22.2.2.1.3, Table
   2.4) and the saturated stem ending by ring size and presence of nitrogen. */
export const HANTZSCH_ELEMENTS = Object.freeze([
  ...['F', 'Cl', 'Br', 'I', 'O', 'S', 'Se', 'Te', 'N'],
  ...['P', 'As', 'Sb', 'Bi', 'Si', 'Ge', 'Sn', 'Pb', 'B']
]);
export const HANTZSCH_PREFIXES = Object.freeze({
  F: 'fluora',
  Cl: 'clora',
  Br: 'broma',
  I: 'ioda',
  O: 'oxa',
  S: 'tia',
  Se: 'selena',
  Te: 'telura',
  N: 'aza',
  P: 'fosfa',
  As: 'arsa',
  Sb: 'estiba',
  Bi: 'bisma',
  Si: 'sila',
  Ge: 'germa',
  Sn: 'estana',
  Pb: 'plumba',
  B: 'bora'
});
/* The place of the element of a symbol, with or without λ, in that order; −1 for carbon. */
export const hantzschRank = symbol => HANTZSCH_ELEMENTS.indexOf(baseElement(symbol));
/* The locants of the heteroatoms of a name as they are cited: element by element, each with the
   mark of its nonstandard bonding number (P-14.1.3: 1λ⁴,3-tiazina). `heteroAt` maps locants to
   symbols; `cite` spells a locant. */
function citedHeteroLocants(heteroAt, cite = String) {
  return [...heteroAt]
    .sort((a, b) => hantzschRank(a[1]) - hantzschRank(b[1]) || a[0] - b[0])
    .map(([loc, symbol]) => cite(loc) + lambdaMark(symbol));
}
/* The atoms of a ring that can take a ring double bond with their bonding number: all but the
   chalcogens, and those with λ⁴ or more (P-22.2.7.1: 1λ⁴,3-tiazina). */
const canDouble = symbol => bondingNumberOf(symbol) > 2;
function hantzschSaturatedEnding(size, heteroElements) {
  const hasNitrogen = heteroElements.includes('N');
  if (size === 3) return hasNitrogen ? 'iridina' : 'irano';
  if (size === 4) return hasNitrogen ? 'etidina' : 'etano';
  if (size === 5) return hasNitrogen ? 'olidina' : 'olano';
  // P-22.2.2.1.6: the stem follows the least senior heteroatom, the one cited last.
  if (size === 6) return GROUP_6A.includes(heteroElements.at(-1)) ? 'ano' : 'inano';
  return { 7: 'epano', 8: 'ocano', 9: 'onano', 10: 'ecano' }[size] || null;
}
/* The name of a saturated ring of `size` atoms with the heteroatoms `heteroAt` (Map locant → symbol). */
function saturatedHeteromonocycleName(size, heteroAt) {
  const retained = SATURATED_RETAINED[heteroKey(size, heteroAt)];
  if (retained) return located(citedArrangement(heteroAt, 'retained'), retained);
  const counts = heteroCounts(heteroAt);
  if (heteroAt.size === 1) {
    const parent = heteroAt.has(1) && heterocycleParent(counts[0][0], size);
    return parent ? located(citedArrangement(heteroAt, true), parent.hydride) : null;
  }
  const ending =
      size <= 10 &&
      hantzschSaturatedEnding(
        size,
        counts.map(([el]) => el)
      ),
    body = ending && hantzschBody(counts, ending);
  // P-22.2.2.1.4: no locants when only one arrangement of the heteroatoms is possible (pentazolidina).
  return body ? located(citedArrangement(heteroAt, impliedHeteroArrangement(size, counts)), body) : null;
}
/* The Hantzsch–Widman name without locants: the heteroatom prefixes in citation order, each
   with its multiplier, then the stem. The final "a" of a prefix, and of a multiplying prefix, is
   elided before a vowel (P-22.2.2.1.2: oxazol, tetrazol, 1,2,4,5-tetroxano). `counts` lists
   [element, count] in citation order. */
function hantzschBody(counts, ending) {
  const terms = counts.map(([element, count]) => {
    const multiplier = count === 1 ? '' : IUPAC_MULTIPLIERS[count],
      prefix = HANTZSCH_PREFIXES[element];
    if (multiplier === undefined) return null;
    return (/^[aeiou]/.test(prefix) ? multiplier.replace(/a$/, '') : multiplier) + prefix;
  });
  if (terms.some(term => !term)) return null;
  let prefix = '';
  for (let i = 0; i < terms.length; i++) {
    let term = terms[i];
    if (term.endsWith('a') && ((terms[i + 1] || ending)[0] || '').match(/[aeiou]/)) term = term.slice(0, -1);
    prefix += term;
  }
  return prefix + ending;
}
/* ================= Mancude heteromonocycles (P-22.2.1, P-22.2.2, P-31.1.4.2.4) =================
   A monocycle of C, O, S and N with the maximum number of noncumulative double bonds ("mancude").
   A ring atom able to carry a double bond (C, N) that has none carries indicated hydrogen, cited
   before the name (1H-pirrol, 2H-pirano, 2H-1,3-dioxol). Rings that cannot carry any double bond
   (1,3,5-trioxano) keep their saturated name. Only unsubstituted rings are named here. */

// P-22.2.1, Table 2.2: retained names that are PINs, for rings of C, N, O and S, keyed by the
// size and the heteroatoms with their locants. Oxazole, thiazole and their iso- isomers are not
// PINs (1,3-oxazol, 1,2-oxazol…: Hantzsch–Widman names). Azine and oxine are never used
// (P-22.2.2): pyridine and pyran are.
const MANCUDE_RETAINED = Object.freeze({
  '5:1O': 'furano',
  '5:1S': 'tiofeno',
  '5:1N': 'pirrol',
  '5:1N,2N': 'pirazol',
  '5:1N,3N': 'imidazol',
  '6:1N': 'piridina',
  '6:1N,2N': 'piridazina',
  '6:1N,3N': 'pirimidina',
  '6:1N,4N': 'pirazina',
  '6:1O': 'pirano',
  '6:1S': 'tiopirano',
  '5:1Se': 'selenofeno',
  '5:1Te': 'telurofeno',
  '6:1Se': 'selenopirano',
  '6:1Te': 'teluropirano'
});
// P-22.2.1, Table 2.3: retained names of saturated heteromonocycles with more than one
// heteroatom, all PINs, keyed like MANCUDE_RETAINED by the Hantzsch–Widman numbering (morpholine:
// O1, N4). Pyrrolidine and piperidine are in HETEROCYCLE_PARENTS; 1,3-oxazolidine and
// 1,3-thiazolidine keep their Hantzsch–Widman names.
const SATURATED_RETAINED = Object.freeze({
  '5:1N,2N': 'pirazolidina',
  '5:1N,3N': 'imidazolidina',
  '6:1N,4N': 'piperazina',
  '6:1O,4N': 'morfolina',
  '6:1S,4N': 'tiomorfolina',
  '6:1Se,4N': 'selenomorfolina',
  '6:1Te,4N': 'teluromorfolina'
});
const heteroKey = (size, heteroAt) =>
  size +
  ':' +
  [...heteroAt]
    .sort((a, b) => a[0] - b[0])
    .map(([loc, symbol]) => loc + baseElement(symbol))
    .join(',');
/* P-22.2.2.1.5, Table 2.5: unsaturated stems. Three-membered rings take "irine" when all
   heteroatoms are nitrogen, otherwise "irene"; six-membered rings take "inine" when the heteroatom
   cited last is of group 6C (P-22.2.2.1.6), otherwise "ine" (groups 6A and 6B). */
const GROUP_6C = Object.freeze(['B', 'F', 'Cl', 'Br', 'I', 'P', 'As', 'Sb']);
function hantzschMancudeEnding(size, elements) {
  if (size === 3) return elements.every(el => el === 'N') ? 'irina' : 'ireno';
  if (size === 6) return GROUP_6C.includes(elements.at(-1)) ? 'inina' : 'ina';
  return { 4: 'eto', 5: 'ol', 7: 'epina', 8: 'ocina', 9: 'onina', 10: 'ecina' }[size] || null;
}
/* Numbering of a heteromonocycle (P-22.2.2.1.4, P-31.1.4.2.4): locant 1 to an atom of the senior
   heteroatom (O > S > N), then lowest locants to all heteroatoms together, to the heteroatoms in
   citation order, and to indicated hydrogen. `elements` and `indicated` follow the ring order;
   the result lists ring positions in locant order. */
function numberHeteromonocycle(elements, indicated) {
  const n = elements.length,
    senior = HANTZSCH_ELEMENTS.find(el => elements.includes(el));
  let best = null,
    bestKey = null;
  for (let start = 0; start < n; start++) {
    if (elements[start] !== senior) continue;
    for (const step of [1, n - 1]) {
      const order = Array.from({ length: n }, (_, k) => (start + k * step) % n),
        key = heteromonocycleNumberingKey(
          order.map(p => elements[p]),
          order.map(p => indicated[p])
        );
      if (!best || compareNumberingKeys(key, bestKey) < 0) {
        best = order;
        bestKey = key;
      }
    }
  }
  return best;
}
/* P-14.4 (a, b) for a heteromonocycle, as a numbering key (lower is preferred): its fixed
   Hantzsch–Widman numbering (P-22.2.2.1.3: locant 1 to the senior heteroatom, then lowest locants
   to the heteroatoms together and in citation order), then to those of the highest bonding number
   (P-22.2.7.2), then lowest locants to indicated hydrogen.
   `elements` and `indicated` are given in the order of the numbering. */
export function heteromonocycleNumberingKey(elements, indicated) {
  const bases = elements.map(baseElement),
    senior = HANTZSCH_ELEMENTS.find(el => bases.includes(el)),
    locantsOf = test => bases.map((el, k) => (test(el, k) ? k + 1 : null)).filter(Number.isInteger);
  return [
    // P-22.2.4: a ring of more than ten members is numbered as in skeletal replacement.
    [bases[0] === senior || elements.length > MAX_HANTZSCH_SIZE ? 1 : 2],
    locantsOf(el => el !== 'C'),
    HANTZSCH_ELEMENTS.flatMap(element => locantsOf(el => el === element)),
    ...lambdaLocants(elements),
    locantsOf((_, k) => indicated[k])
  ];
}
/* P-22.2.2.1.4: heteroatom locants are omitted when only one arrangement of the heteroatoms is
   possible (thiepina, 1H-tetrazol, oxazireno). Returns that arrangement, the elements in locant
   order, or null when there are several. `counts` lists [element, count] in citation order. */
const IMPLIED_ARRANGEMENTS = new Map();
function impliedHeteroArrangement(size, counts) {
  const cacheKey = size + ':' + counts.join(';');
  if (IMPLIED_ARRANGEMENTS.has(cacheKey)) return IMPLIED_ARRANGEMENTS.get(cacheKey);
  const total = counts.reduce((sum, [, count]) => sum + count, 0),
    remaining = new Map([['C', size - total], ...counts]),
    elements = [],
    arrangements = new Set();
  (function place() {
    if (arrangements.size > 1) return;
    if (elements.length === size) {
      const order = numberHeteromonocycle(
        elements,
        elements.map(() => false)
      );
      arrangements.add(order.map(p => elements[p]).join(','));
      return;
    }
    for (const [el, count] of remaining)
      if (count) {
        remaining.set(el, count - 1);
        elements.push(el);
        place();
        elements.pop();
        remaining.set(el, count);
      }
  })();
  const arrangement = arrangements.size === 1 ? [...arrangements][0].split(',') : null;
  IMPLIED_ARRANGEMENTS.set(cacheKey, arrangement);
  return arrangement;
}
const heteroCounts = heteroAt => {
  const bases = [...heteroAt.values()].map(baseElement);
  return HANTZSCH_ELEMENTS.map(el => [el, bases.filter(e => e === el).length]).filter(([, count]) => count);
};
/* The heteroatom locants a name cites before its stem, "1λ⁴,3" of 1λ⁴,3-tiazina: all of them, unless
   the only arrangement is implied (P-22.2.2.1.4) or the name is a retained one; an atom with a nonstandard
   bonding number is always located (1λ³-iodinano, 1H-1λ⁴-tiofeno). '' when none is. */
function citedArrangement(heteroAt, implied) {
  const marked = hasLambda([...heteroAt.values()]);
  if (!implied || (marked && implied !== 'retained')) return citedHeteroLocants(heteroAt).join(',');
  return citedHeteroLocants(new Map([...heteroAt].filter(([, symbol]) => lambdaMark(symbol)))).join(',');
}
/* Most double bonds a ring can carry: each run of consecutive atoms that can take one
   (between chalcogen atoms) holds half its length; a ring without chalcogens, half its size. */
function maxRingDoubleBonds(elements) {
  const n = elements.length,
    able = elements.map(canDouble),
    breakAt = able.indexOf(false);
  if (breakAt < 0) return Math.floor(n / 2);
  let total = 0,
    run = 0;
  for (let k = 1; k <= n; k++) {
    if (able[(breakAt + k) % n]) run++;
    else {
      total += Math.floor(run / 2);
      run = 0;
    }
  }
  return total;
}
function mancudeHeteromonocycleName(size, heteroAt, indicatedLocants) {
  const hydrogen = indicatedLocants.length ? indicatedLocants.map(loc => loc + 'H').join(',') + '-' : '';
  const retained = MANCUDE_RETAINED[heteroKey(size, heteroAt)];
  if (retained) return hydrogen + located(citedArrangement(heteroAt, 'retained'), retained);
  const counts = heteroCounts(heteroAt),
    ending = hantzschMancudeEnding(
      size,
      counts.map(([el]) => el)
    ),
    body = ending && hantzschBody(counts, ending);
  if (!body) return null;
  const implied = heteroAt.size === 1 || impliedHeteroArrangement(size, counts);
  return hydrogen + located(citedArrangement(heteroAt, implied), body);
}
const located = (locants, body) => (locants && locants + '-') + body;

export function mancudeDoubleLocants(elements, indicatedLocants) {
  const doubles = ringDoubleLocants(elements, indicatedLocants);
  return doubles && doubles.length === maxRingDoubleBonds(elements) && doubles.length ? doubles : null;
}
/* The double bonds (locants) of a heteromonocycle whose C and N atoms are all double-bonded in
   the ring except those at `saturatedLocants`: the one way to pair the others along the ring,
   or null. A ring with no saturated atom is paired from locant 1. */
export function ringDoubleLocants(elements, saturatedLocants) {
  const size = elements.length,
    indicated = new Set(saturatedLocants);
  if (
    saturatedLocants.some(
      loc => !Number.isInteger(loc) || loc < 1 || loc > size || !canDouble(elements[loc - 1])
    )
  )
    return null;
  const takes = elements.map((el, k) => canDouble(el) && !indicated.has(k + 1)),
    pairs = [],
    breakAt = takes.indexOf(false);
  if (breakAt < 0) {
    if (size % 2) return null;
    for (let k = 0; k < size; k += 2) pairs.push([k, k + 1]);
  } else {
    let run = [];
    for (let k = 1; k <= size; k++) {
      const p = (breakAt + k) % size;
      if (takes[p]) run.push(p);
      else {
        if (run.length % 2) return null;
        for (let r = 0; r < run.length; r += 2) pairs.push([run[r], run[r + 1]]);
        run = [];
      }
    }
  }
  // A pair (k, k+1) is the bond of locant k+1; the closing pair (n-1, 0) has locant n.
  return pairs.map(([a, b]) => ((a + 1) % size === b ? a + 1 : b + 1)).sort((x, y) => x - y);
}
/* P-31.1.4.2.4, P-31.1.4.3.4: the hydrogenation cited in the name of a ring group, of its `splits`
   (hydrogenationSplits), the free valence at `attachment`. A nitrogen atom with the free valence, or
   any atom with a double one, holds the indicated hydrogen when it can (1,3-di-hidro-2H-isoindol-2-il);
   otherwise the lowest locants (2,3-di-hidro-1H-inden-2-il). */
export function freeValenceHydrogenation(splits, attachment, element, bond) {
  const drawn = element === 'N' || bond === 2;
  return (drawn && splits.find(split => split.indicated.includes(attachment))) || splits[0];
}
/* P-31.2, P-14.7, P-58.2: a partially hydrogenated heteromonocycle in one numbering, as its
   mancude parent: `saturated` are the locants of the C and N atoms with no ring double bond, of
   which `exo` carry a suffix that the parent cannot hold without added hydrogen (an exocyclic
   double bond, -one, -imine). See hydrogenationSplits. */
export function hydroDescriptions(elements, saturated, exo) {
  const able = elements.filter(canDouble).length;
  return hydrogenationSplits(saturated, exo, able - 2 * maxRingDoubleBonds(elements), locants =>
    Boolean(ringDoubleLocants(elements, locants))
  );
}
/* The ways to name a ring system whose atoms at `saturated` (locants) have no ring double bond,
   from its mancude parent (P-31.2, P-14.7, P-58.2): {indicated, added, hydro}, where
     indicated  the indicated hydrogen of the parent (`indicatedCount` atoms, P-14.7.1); a suffix
                atom may hold it (2H-pyran-2-one, 2,3-dihydro-1H-inden-1-one);
     added      added hydrogen (P-58.2.2): the parent with its suffixes (`exo`) and added hydrogen
                must exist, so a suffix atom takes added hydrogen unless the parent holds it or a
                pair of suffixes simply removes a double bond (naphthalene-1,4-dione,
                pyrimidine-4,6(1H,5H)-dione);
     hydro      hydro prefixes, in pairs, on the other atoms (P-31.2.2).
   `kekule(locants)` tells whether the system has a Kekulé form with those atoms saturated. The
   preferred split first: lowest locants for indicated hydrogen
   (1H-cyclopenta[a]naphthalene-1,2(3H)-dione), then fewest added hydrogen
   (2,3-dihydronaphthalene-1,4-dione), fewest hydro prefixes, and lowest locants for added
   hydrogen, then hydro prefixes (5,6,7,8-tetrahydronaphthalen-2(4aH)-one). */
export function hydrogenationSplits(saturatedLocants, exo, indicatedCount, kekule) {
  const found = [],
    // In ascending order, so that every list made from them is (an interior locant, 3a¹, comes
    // after the peripheral ones in a template).
    saturated = [...saturatedLocants].sort((a, b) => a - b);
  if (indicatedCount < 0) return found;
  for (const indicated of subsetsOf(saturated, indicatedCount)) {
    if (!kekule(indicated)) continue;
    const rest = saturated.filter(loc => !indicated.includes(loc)),
      suffixed = rest.filter(loc => exo.includes(loc)),
      free = rest.filter(loc => !exo.includes(loc));
    // The fewest added hydrogen atoms for this indicated hydrogen: larger sets are never preferred.
    for (let count = 0; count <= free.length; count++) {
      const before = found.length;
      for (const added of subsetsOf(free, count)) {
        const hydro = free.filter(loc => !added.includes(loc));
        if (hydro.length % 2 === 0 && kekule([...indicated, ...suffixed, ...added]))
          found.push({ indicated, added, hydro });
      }
      if (found.length > before) break;
    }
  }
  // P-58.2.3.1.1, P-58.2.3.1.2: enough indicated hydrogen for every group goes to them, before the lowest
  // locants (1,2-di-hidro-3H-indol-3-ona).
  const held = item => (exo.length && exo.every(loc => item.indicated.includes(loc)) ? 0 : 1);
  const key = item => [
    [held(item)],
    item.indicated,
    [item.added.length],
    [item.hydro.length],
    item.added,
    item.hydro
  ];
  return found.sort((a, b) => compareNumberingKeys(key(a), key(b)));
}
/* The sets of `count` of the items, in their order. */
export function subsetsOf(items, count) {
  const sets = [],
    chosen = [];
  (function choose(from) {
    const missing = count - chosen.length;
    if (!missing) {
      sets.push(chosen.slice());
      return;
    }
    for (let k = from; k <= items.length - missing; k++) {
      chosen.push(items[k]);
      choose(k + 1);
      chosen.pop();
    }
  })(0);
  return sets;
}
/* P-31.2.1: hydro prefixes, cited just before the parent name: 3,4-di-hidro, 1,2,3,4-tetra-hidro. */
export const hydroPrefix = hydro => hydrogenationPrefix(hydro, 'hidro');
function hydrogenationPrefix(locants, term) {
  if (!locants.length) return '';
  const multiplier = IUPAC_MULTIPLIERS[locants.length];
  return multiplier ? locants.map(citeLocant).join(',') + '-' + multiplier + term : null;
}
/* P-31.2.1, P-31.2.4: the name of a parent hydride, hydro prefixes included, with the prefixes "desidro" cited in
   front of them: 1,2-didesidrobenzeno, 3,4-didesidro-1,2,5,6-tetra-hidro-…; or null. */
export function withDehydroPrefixes(dehydro, name) {
  const prefix = hydrogenationPrefix(dehydro, 'desidro');
  return prefix === null ? null : prefix + (prefix && beginsWithLocant(name) ? '-' : '') + name;
}
/* The prefixes "desidro" that end the text in front of a parent hydride, hydro prefixes left out: {rest, dehydro
   (locants)}; null when their number is not that of their locants. */
const DEHYDRO_PREFIXES = new RegExp(`(?:^|-)(${LOCANT_PATTERN}(?:,${LOCANT_PATTERN})*)-([a-z]+)desidro-?$`);
export function takeDehydroPrefixes(text) {
  const match = DEHYDRO_PREFIXES.exec(text);
  if (!match) return { rest: text, dehydro: [] };
  const dehydro = readHydroLocants(match);
  return dehydro && { rest: text.slice(0, match.index), dehydro };
}
/* The hydro prefixes that end the text in front of a parent hydride, with the prefixes "desidro" before them:
   {prefixText (what is left), hydro (the match of HYDRO_PREFIXES, or null), dehydro (locants)}, or null. */
export function takeHydrogenationPrefixes(text) {
  const hydro = HYDRO_PREFIXES.exec(text),
    taken = takeDehydroPrefixes(hydro ? text.slice(0, hydro.index) : text);
  return taken && { prefixText: taken.rest.replace(/-$/, ''), hydro, dehydro: taken.dehydro };
}
/* The bonds of a monocycle named by "desidro" at these locants, by bond locant; null when they do not join them two
   by two. */
export function dehydroBondLocants(dehydro, size) {
  const follows = (a, b) => b === (a % size) + 1,
    pairs = perfectMatching(dehydro, a => dehydro.filter(b => follows(a, b) || follows(b, a)));
  return pairs && pairs.map(([a, b]) => (follows(a, b) ? a : b));
}
/* P-31.2.1: hydro prefixes at the end of the prefixes, just before the parent name:
   "3,4-di-hidro-", "1,2-dihidro", "4a,8a-di-hidro"; without locants when they saturate a fused
   system completely ("deca-hidro", P-14.3.4.5). */
const HYDRO_COUNTS = Object.freeze(
  Object.fromEntries(
    Object.entries(IUPAC_MULTIPLIERS)
      .filter(([count]) => count % 2 === 0)
      .map(([count, multiplier]) => [multiplier, +count])
  )
);
/* Hydro prefixes before the parent's name (P-31.1.4.2.4): with locants after a hyphen, or without
   them (every position saturated) also right after another prefix (4a-metildeca-hidronaftaleno). */
export const HYDRO_PREFIXES = new RegExp(
  `(?:(?:^|-)(${LOCANT_PATTERN}(?:,${LOCANT_PATTERN})*)-|^|-|(?<=[a-z′)\\]}]))(${Object.keys(HYDRO_COUNTS)
    .sort((a, b) => b.length - a.length)
    .join('|')})-?hidro-?$`
);
/* The locants of hydro prefixes; `all` gives them when they are not cited (every position left
   saturated), or null where that is not allowed. */
export function readHydroLocants(match, all = null) {
  const count = HYDRO_COUNTS[match[2]],
    locants = match[1] ? match[1].split(',').map(readLocant) : all;
  return locants && locants.length === count && new Set(locants).size === count && !locants.some(Number.isNaN)
    ? locants
    : null;
}
/* The elements whose Hantzsch–Widman stems are listed; the stems with any other element are too
   many to list and are read from the text (hantzschStemsIn). */
const COMMON_ELEMENTS = Object.freeze(['O', 'S', 'N']);
const SIZE_ENDINGS = Array.from({ length: 8 }, (_, k) => k + 3);
/* The Hantzsch–Widman stems in `text` with an element that is not a common one, saturated and
   mancude: [{body, entry}], the entries as in heteromonocycleStems. Each is found by reading the
   heteroatom prefixes, and accepted when it is the very name of the ring it describes. */
const RARE_PREFIX = /selen|telur|fosf|ars|estib|bism|sil|germ|estan|plumb|bor|fluor|clor|brom|iod/;
const HANTZSCH_TERM = new RegExp(
  `(${Object.values(IUPAC_MULTIPLIERS)
    .slice()
    .sort((a, b) => b.length - a.length)
    .map(text => (text.endsWith('a') ? text + '?' : text))
    .join('|')})?(${HANTZSCH_ELEMENTS.map(el => HANTZSCH_PREFIXES[el].slice(0, -1)).join('|')})`,
  'y'
);
const PREFIX_ELEMENTS = new Map(HANTZSCH_ELEMENTS.map(el => [HANTZSCH_PREFIXES[el].slice(0, -1), el]));
const STEMS_IN = new Map();
function hantzschStemsIn(text) {
  if (!RARE_PREFIX.test(text)) return [];
  if (STEMS_IN.has(text)) return STEMS_IN.get(text);
  const found = new Map();
  // The final "a" of a prefix is elided before a vowel, which may itself be an "a" (selen-azol).
  const extend = (at, end, counts) => {
    HANTZSCH_TERM.lastIndex = end;
    const term = HANTZSCH_TERM.exec(text);
    if (!term || counts.length === HANTZSCH_ELEMENTS.length) return;
    const multiplier = term[1]
      ? Object.entries(IUPAC_MULTIPLIERS).find(([, word]) => word === term[1] || word === term[1] + 'a')?.[0]
      : 1;
    const next = [...counts, [PREFIX_ELEMENTS.get(term[2]), +multiplier]],
      after = end + term[0].length;
    if (next.some(([el]) => !COMMON_ELEMENTS.includes(el))) add(at, next);
    extend(at, after, next);
    if (text[after] === 'a') extend(at, after + 1, next);
  };
  const add = (at, counts) => {
    const total = counts.reduce((sum, [, count]) => sum + count, 0),
      elements = counts.map(([el]) => el);
    for (const size of SIZE_ENDINGS.filter(n => n >= total))
      for (const mancude of [true, false]) {
        const body = hantzschBody(
          counts,
          (mancude ? hantzschMancudeEnding : hantzschSaturatedEnding)(size, elements)
        );
        if (body && text.startsWith(body.replace(/[ao]$/, ''), at))
          found.set(body + size + mancude, { body, entry: { size, counts, mancude } });
      }
  };
  for (let at = 0; at < text.length; at++) extend(at, at, []);
  if (STEMS_IN.size > 500) STEMS_IN.clear();
  STEMS_IN.set(text, [...found.values()]);
  return STEMS_IN.get(text);
}
/* P-25.2.2.1.2: a mancude ring of more than ten members as a component of a fusion name, named from the
   saturated ring with the ending "ina": 1,4,8,11-oxatriazaciclotetradecina, 1,8-dioxaciclooctadecina.
   No vowel is elided and the locants are always cited. */
export const MAX_HANTZSCH_SIZE = 10;
function macrocycleStem(size, counts) {
  if (!IUPAC_STEMS[size] || !counts.length) return null;
  const terms = counts.map(([element, count]) =>
    count > 1 && !IUPAC_MULTIPLIERS[count]
      ? null
      : (count > 1 ? IUPAC_MULTIPLIERS[count] : '') + HANTZSCH_PREFIXES[element]
  );
  return terms.includes(null) ? null : terms.join('') + 'ciclo' + IUPAC_STEMS[size] + 'ina';
}
const MACROCYCLE_TERM = new RegExp(
  `(${Object.values(IUPAC_MULTIPLIERS)
    .slice()
    .sort((a, b) => b.length - a.length)
    .join('|')})?(${HANTZSCH_ELEMENTS.map(el => HANTZSCH_PREFIXES[el]).join('|')})`,
  'y'
);
/* The ring such a stem names, as an entry of mancudeStems, or null. */
function macrocycleEntry(stem) {
  const [, prefixes, root] = /^([a-z]+)ciclo([a-z]+)ina$/.exec(stem) ?? [],
    size = root && IUPAC_ROOTS.find(([text]) => text === root)?.[1];
  if (!size || size <= MAX_HANTZSCH_SIZE) return null;
  const counts = [];
  for (let at = 0; at < prefixes.length;) {
    MACROCYCLE_TERM.lastIndex = at;
    const term = MACROCYCLE_TERM.exec(prefixes);
    if (!term) return null;
    counts.push([
      HANTZSCH_ELEMENTS.find(el => HANTZSCH_PREFIXES[el] === term[2]),
      term[1] ? +Object.keys(IUPAC_MULTIPLIERS).find(count => IUPAC_MULTIPLIERS[count] === term[1]) : 1
    ]);
    at = MACROCYCLE_TERM.lastIndex;
  }
  return macrocycleStem(size, counts) === stem ? { size, counts, mancude: true } : null;
}
/* The mancude rings a stem may name, common or not. */
const mancudeEntries = stem => [
  ...[macrocycleEntry(stem)].filter(Boolean),
  ...(mancudeStems().get(stem) || []),
  ...hantzschStemsIn(stem)
    .filter(({ body, entry }) => body === stem && entry.mancude)
    .map(({ entry }) => entry)
];
/* Every unsaturated stem a name may end in: the retained names, and the Hantzsch–Widman names of
   3- to 10-membered rings of O, S and N. */
let MANCUDE_STEMS = null;
function mancudeStems() {
  if (MANCUDE_STEMS) return MANCUDE_STEMS;
  MANCUDE_STEMS = new Map();
  const add = (body, entry) => MANCUDE_STEMS.set(body, [...(MANCUDE_STEMS.get(body) || []), entry]);
  for (const [key, name] of Object.entries(MANCUDE_RETAINED)) add(name, retainedKeyEntry(key));
  for (let size = 3; size <= 10; size++)
    for (const counts of heteroatomCounts(size, 1)) {
      const ending = hantzschMancudeEnding(
          size,
          counts.map(([el]) => el)
        ),
        body = ending && hantzschBody(counts, ending);
      if (body) add(body, { size, counts });
    }
  return MANCUDE_STEMS;
}
/* Every list of [element, count] in citation order (COMMON_ELEMENTS) with `least` to `size`
   heteroatoms in all. */
function heteroatomCounts(size, least) {
  const lists = [];
  (function extend(k, list, total) {
    if (k === COMMON_ELEMENTS.length) {
      if (total >= least) lists.push(list);
      return;
    }
    for (let count = 0; total + count <= size; count++)
      extend(k + 1, count ? [...list, [COMMON_ELEMENTS[k], count]] : list, total + count);
  })(0, [], 0);
  return lists;
}
/* The ring a retained-name key describes: {size, retained (Map locant → element)}. */
function retainedKeyEntry(key) {
  const [size, hetero] = key.split(':');
  return {
    size: +size,
    retained: new Map(hetero.split(',').map(item => [parseInt(item, 10), item.replace(/^\d+/, '')]))
  };
}
/* ================= Heteromonocycles as parent hydrides (P-22.2, P-14.4) =================
   A ring of C, O, S and N of 3 to 10 atoms is a parent hydride when it is saturated or mancude.
   Partially hydrogenated rings need hydro prefixes (P-31.1.4.2.4), not provided here. */
/* `elements` and `ringOrders` follow the ring order (`ringOrders[k]` is the order of the bond
   k–(k+1)). Returns {mancude, indicated} (indicated: per atom, a C or N of a mancude ring without
   a ring double bond, which carries indicated hydrogen), or null. */
/* A ring of C, O, S and N atoms with its ring bond orders: saturated ({mancude: false}), mancude
   ({mancude: true, indicated}), partially hydrogenated ({mancude: true, partial: saturated C and N
   flags}, named from its mancude parent with hydro prefixes, P-31.2), or null. */
export function classifyHeteromonocycle(elements, ringOrders) {
  const n = elements.length;
  if (
    n < 3 ||
    n > 10 ||
    elements.some(el => el !== 'C' && hantzschRank(el) < 0) ||
    elements.every(el => el === 'C') ||
    ringOrders.some(o => o !== 1 && o !== 2)
  )
    return null;
  if (ringOrders.every(o => o === 1)) return { mancude: false, indicated: elements.map(() => false) };
  const before = k => ringOrders[(k + n - 1) % n],
    hasDouble = elements.map((_, k) => ringOrders[k] === 2 || before(k) === 2);
  if (elements.some((el, k) => (ringOrders[k] === 2 && before(k) === 2) || (hasDouble[k] && !canDouble(el))))
    return null;
  const bare = elements.map((el, k) => canDouble(el) && !hasDouble[k]);
  if (ringOrders.filter(o => o === 2).length !== maxRingDoubleBonds(elements))
    return { mancude: true, indicated: elements.map(() => false), partial: bare };
  return { mancude: true, indicated: bare };
}
/* The name of a heteromonocycle parent in one numbering (`elements`, `indicated` in locant
   order), split as {base, vowel}: the final vowel ("o" in furano, "a" in piridina, none in
   1H-pirrol) is kept at the end of the name and before a suffix beginning with a consonant, and
   elided before a vowel (piridin-2-amina, furano-2-carbaldeído; P-31.1.4.2.4). */
export function heteromonocycleHydrideName(elements, indicated, mancude) {
  const size = elements.length,
    heteroAt = new Map();
  elements.forEach((el, k) => el !== 'C' && heteroAt.set(k + 1, el));
  let name;
  if (mancude)
    name = mancudeHeteromonocycleName(
      size,
      heteroAt,
      indicated.map((flag, k) => (flag ? k + 1 : null)).filter(Number.isInteger)
    );
  else name = saturatedHeteromonocycleName(size, heteroAt);
  if (!name) return null;
  const vowel = /[ao]$/.test(name) ? name.slice(-1) : '';
  return { base: name.slice(0, name.length - vowel.length), vowel };
}
/* Every stem of a heteromonocycle name, without its final vowel: [stem, {size, vowel, mancude,
   retained (Map locant → element) | counts ([element, count] in citation order)}]. */
let HETEROMONOCYCLE_STEMS = null;
function heteromonocycleStems() {
  if (HETEROMONOCYCLE_STEMS) return HETEROMONOCYCLE_STEMS;
  const stems = [];
  const add = (name, entry) => {
    const vowel = /[ao]$/.test(name) ? name.slice(-1) : '';
    stems.push([name.slice(0, name.length - vowel.length), { ...entry, vowel }]);
  };
  for (const [body, entries] of mancudeStems())
    for (const entry of entries) add(body, { ...entry, mancude: true });
  for (const parent of allHeterocycleParents())
    add(parent.hydride, { size: parent.size, retained: new Map([[1, parent.hetero]]), mancude: false });
  for (const [key, name] of Object.entries(SATURATED_RETAINED))
    add(name, { ...retainedKeyEntry(key), mancude: false });
  for (let size = 3; size <= 10; size++)
    for (const counts of heteroatomCounts(size, 2)) {
      const ending = hantzschSaturatedEnding(
          size,
          counts.map(([el]) => el)
        ),
        body = ending && hantzschBody(counts, ending);
      if (body) add(body, { size, counts, mancude: false });
    }
  HETEROMONOCYCLE_STEMS = stems.sort((a, b) => b[0].length - a[0].length);
  return HETEROMONOCYCLE_STEMS;
}
/* The stems that may occur in `text`, longest first: those whose first letters occur in it. */
const STEM_KEY_LENGTH = 3;
let stemsByBeginning = null;
function heteromonocycleStemsFor(text) {
  stemsByBeginning ??= groupBy(
    heteromonocycleStems().map((item, order) => ({ item, order })),
    ({ item }) => item[0].slice(0, STEM_KEY_LENGTH)
  );
  const beginnings = new Set(
    Array.from(text).flatMap((_, k) => [
      text.slice(k, k + STEM_KEY_LENGTH),
      text.slice(k, k + STEM_KEY_LENGTH - 1)
    ])
  );
  const common = [...beginnings]
    .flatMap(beginning => stemsByBeginning.get(beginning) ?? [])
    .sort((a, b) => a.order - b.order)
    .map(({ item }) => item);
  const rare = hantzschStemsIn(text).map(({ body, entry }) => {
    const vowel = /[ao]$/.test(body) ? body.slice(-1) : '';
    return [body.slice(0, body.length - vowel.length), { ...entry, vowel }];
  });
  return rare.length ? [...common, ...rare].sort((a, b) => b[0].length - a[0].length) : common;
}
const MARKED_LOCANT = `\\d+${LAMBDA_PATTERN}?`;
const BEFORE_STEM = new RegExp(
  `(?:(\\d+h(?:,\\d+h)*)-)?(?:(${MARKED_LOCANT}(?:,${MARKED_LOCANT})*|${LAMBDA_PATTERN})-)?$`
);
/* The heteroatom locants before a stem, "1λ⁴,3": {locants, marks}; a mark alone (λ⁴-tiano, P-68.4.3.1)
   has the locant null, that of the only heteroatom. */
function readHeteroLocants(text) {
  const items = text ? text.split(',').map(item => /^(\d*)(.*)$/.exec(item)) : [];
  return {
    locants: items.map(([, loc]) => (loc ? Number(loc) : null)),
    marks: items.map(([, , mark]) => mark)
  };
}
/* The rings that the heteromonocycle stems in `text` name with the heteroatom locants before them: [{at (where those
   begin), end (where the stem ends), entry, elements, hydrogenText (the indicated hydrogen just before, or undefined)}]. */
export const readHeteromonocycles = rememberByText(text => {
  const readings = [];
  for (const [stem, entry] of heteromonocycleStemsFor(text)) {
    for (let at = text.indexOf(stem); at >= 0; at = text.indexOf(stem, at + 1)) {
      const before = BEFORE_STEM.exec(text.slice(0, at)),
        cited = readHeteroLocants(before[2]),
        locantText = cited.locants.some(loc => loc !== null);
      let heteroAt = entry.retained;
      if (heteroAt) {
        // Only the atoms with a nonstandard bonding number are located in a retained name (1H-1λ⁴-tiofeno).
        if (cited.locants.some((loc, k) => !cited.marks[k] || (loc !== null && !heteroAt.has(loc)))) continue;
      } else {
        const total = entry.counts.reduce((sum, [, count]) => sum + count, 0),
          elements = entry.counts.flatMap(([el, count]) => Array(count).fill(el));
        if (locantText) {
          const { locants } = cited;
          if (
            locants.length !== total ||
            new Set(locants).size !== total ||
            locants.some(loc => loc < 1 || loc > entry.size) ||
            (total === 1 && locants[0] !== 1)
          )
            continue;
          heteroAt = new Map(locants.map((loc, k) => [loc, elements[k]]));
        } else {
          const arrangement =
            total === 1 ? [elements[0]] : impliedHeteroArrangement(entry.size, entry.counts);
          if (!arrangement) continue;
          heteroAt = new Map(arrangement.map((el, k) => [k + 1, el]).filter(([, el]) => el !== 'C'));
        }
        // A Hantzsch–Widman name of a ring that has a retained name is not read (P-22.2.1).
        if ((entry.mancude ? MANCUDE_RETAINED : SATURATED_RETAINED)[heteroKey(entry.size, heteroAt)])
          continue;
      }
      if (cited.marks.some(Boolean)) {
        heteroAt = new Map(heteroAt);
        const only = heteroAt.size === 1 ? [...heteroAt.keys()][0] : null;
        if (cited.locants.some(loc => loc === null) && only === null) continue;
        cited.marks.forEach((mark, k) => {
          const loc = cited.locants[k] ?? only;
          heteroAt.set(loc, markedElement(heteroAt.get(loc), mark));
        });
      }
      const elements = Array.from({ length: entry.size }, (_, k) => heteroAt.get(k + 1) || 'C');
      if (elements.some(symbol => bondingNumberOf(symbol) < 2)) continue;
      readings.push({
        at: at - (before[2] ? before[2].length + 1 : 0),
        end: at + stem.length,
        entry,
        elements,
        hydrogenText: before[1]
      });
    }
  }
  return readings;
});
/* Every way to read a heteromonocycle parent hydride in `text`: [{at, end, hydride}], where `at`
   is where its name begins (indicated hydrogen and heteroatom locants included), `end` where its
   stem ends, and `hydride` the hydride of the substitutive grammar with its `hetero` description
   {elements, indicated (locants), mancude}. Without indicated hydrogen, a mancude ring that needs
   it takes the lowest locant possible. */
export const readHeteromonocycleHydrides = rememberByText(text =>
  readHeteromonocycles(text).flatMap(({ at, end, entry, elements, hydrogenText }) => {
    if (hydrogenText && !entry.mancude) return [];
    let indicated = [];
    if (entry.mancude) {
      const given = hydrogenText ? hydrogenText.split(',').map(item => parseInt(item, 10)) : null,
        tries = given ? [given] : [[], ...Array.from({ length: entry.size }, (_, k) => [k + 1])];
      indicated = tries.find(candidate => mancudeDoubleLocants(elements, candidate));
      if (!indicated) return [];
    }
    return [
      {
        at: at - (hydrogenText ? hydrogenText.length + 1 : 0),
        end,
        hydride: {
          length: entry.size,
          cyclic: true,
          aromatic: false,
          namedSaturation: true,
          finalVowel: entry.vowel,
          positionsEquivalent: false,
          hetero: {
            elements,
            indicated,
            mancude: entry.mancude,
            doubles: entry.mancude ? mancudeDoubleLocants(elements, indicated) : []
          }
        }
      }
    ];
  })
);

/* ================= Heteromonocycles as fusion components (P-25.3.2.1) =================
   A mancude heteromonocycle named as a component of a fused system: its name without indicated
   hydrogen, and its heteroatom locants when the name needs them (P-25.3.1.3: [1,3]oxazolo,
   [1,2]oxazina). Pyridine, furan, imidazole… keep their retained names (Table 2.2). */

/* The numberings of a ring as a component: every ring order (positions) with the lowest locants
   for its heteroatoms (P-22.2.2.1.3), indicated hydrogen left aside. `elements` follow the ring. */
export function componentNumberings(elements) {
  const n = elements.length,
    found = [];
  let bestKey = null;
  for (let start = 0; start < n; start++)
    for (const step of [1, n - 1]) {
      const order = Array.from({ length: n }, (_, k) => (start + k * step) % n),
        key = heteromonocycleNumberingKey(
          order.map(p => elements[p]),
          order.map(() => false)
        ),
        d = bestKey ? compareNumberingKeys(key, bestKey) : -1;
      if (d < 0) {
        found.length = 0;
        bestKey = key;
      }
      if (d <= 0) found.push(order);
    }
  return found;
}
/* The component name of a heteromonocycle, its elements given in locant order: {stem, locants}
   (locants null when the name does not cite them), or null. */
export function heteromonocycleComponentName(elements) {
  const size = elements.length,
    heteroAt = new Map(elements.map((el, k) => [k + 1, el]).filter(([, el]) => el !== 'C')),
    retained = MANCUDE_RETAINED[heteroKey(size, heteroAt)];
  if (retained) return { stem: retained, locants: null };
  const counts = heteroCounts(heteroAt),
    large = size > MAX_HANTZSCH_SIZE,
    ending = hantzschMancudeEnding(
      size,
      counts.map(([el]) => el)
    ),
    stem = large ? macrocycleStem(size, counts) : ending && hantzschBody(counts, ending);
  if (!stem) return null;
  const implied = !large && (heteroAt.size === 1 || impliedHeteroArrangement(size, counts)),
    rank = loc => hantzschRank(heteroAt.get(loc)),
    locants = [...heteroAt.keys()].sort((a, b) => rank(a) - rank(b) || a - b);
  return { stem, locants: implied ? null : locants };
}
/* Whether `stem` names a mancude ring, with some heteroatom locants or none. */
export const isHeteromonocycleStem = stem => mancudeEntries(stem).length > 0;
/* The rings `stem` names, wherever their heteroatoms are: [{size, heteroElements}], the heteroatoms in the
   order their locants are cited. */
export const heteromonocycleStemRings = stem =>
  mancudeEntries(stem).map(({ size, counts, retained }) => ({
    size,
    heteroElements: counts
      ? counts.flatMap(([el, count]) => Array(count).fill(el))
      : HANTZSCH_ELEMENTS.flatMap(el => [...retained.values()].filter(other => other === el))
  }));
/* The elements, in locant order, of the component named by `stem` with heteroatom locants
   `locants` (null when not cited), or null. The inverse of heteromonocycleComponentName. */
export function readHeteromonocycleComponent(stem, locants) {
  for (const entry of mancudeEntries(stem)) {
    let elements;
    if (entry.retained) {
      if (locants) continue;
      elements = Array.from({ length: entry.size }, (_, k) => entry.retained.get(k + 1) || 'C');
    } else {
      const heteroElements = entry.counts.flatMap(([el, count]) => Array(count).fill(el));
      if (locants) {
        if (
          locants.length !== heteroElements.length ||
          new Set(locants).size !== locants.length ||
          locants.some(loc => !Number.isInteger(loc) || loc < 1 || loc > entry.size)
        )
          continue;
        elements = Array(entry.size).fill('C');
        locants.forEach((loc, k) => (elements[loc - 1] = heteroElements[k]));
      } else {
        elements =
          heteroElements.length === 1
            ? [heteroElements[0], ...Array(entry.size - 1).fill('C')]
            : impliedHeteroArrangement(entry.size, entry.counts);
        if (!elements) continue;
      }
    }
    const named = heteromonocycleComponentName(elements);
    if (named && named.stem === stem && String(named.locants) === String(locants)) return elements;
  }
  return null;
}
