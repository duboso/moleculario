/* Ring systems named by their own numerical descriptors: von Baeyer systems (P-23, von-baeyer.js)
   and spiro systems of monocycles (P-24.2, spiro.js), as parent hydrides and substituents. Each
   is a saturated skeleton whose numbering its descriptor fixes; heteroatoms are named by skeletal
   replacement ("a") prefixes (P-23.3, P-24.2.4), multiple bonds by endings (P-31.1.4.2.4,
   P-31.1.5.1), and the general rules choose among the numberings left (numbering.js).

   A system is {size, stem, replacement, elements, bonds, numberings}: `stem` is the name before
   the unsaturation ending ("biciclo[2.2.1]hept", "espiro[4.5]dec"), `replacement` its "a"
   prefixes ("7-oxa", or ''), `elements` the element of each position, `bonds` the skeletal bonds
   as pairs of positions (0-based, lower first), `numberings` the atom orders admitted, which all
   give the same descriptor and heteroatom locants. An acyclic chain named by skeletal replacement
   (P-51.4.1, replacement-chains.js) is one too, with `acyclic` set. Depends on no naming operation. */
import { rememberByText } from './remember.js';
import { IUPAC_MULTIPLIERS, IUPAC_ROOTS, IUPAC_STEMS, citeLocant, readLocant } from './lexicon.js';
import { compareNumberingKeys } from './locants.js';
import { LAMBDA_PATTERN, baseElement, lambdaLocants, lambdaMark, markedElement } from './bonding-numbers.js';
import { HANTZSCH_ELEMENTS, HANTZSCH_PREFIXES, hantzschRank } from './heteromonocycles.js';
import { readVonBaeyerSkeletons, vonBaeyerNumberings } from './von-baeyer.js';
import { readSpiroSkeletons, spiroNumberings } from './spiro.js';
import { chainSkeleton, isReplacementChain, readChainSkeletons } from './replacement-chains.js';

/* ------------------------------------------------------- skeletal replacement ("a") prefixes */

/* The locant of each position: 1, 2, 3… unless given (the primed locants of a spiro system of
   components, spiro-components.js). */
const locantsOf = (elements, locants) => locants ?? elements.map((_, k) => k + 1);
const ascending = (a, b) => a - b;
/* P-23.3.2, P-24.2.4.1.2: the heteroatom locants, all together, then element by element in the
   order O > S > Se > Te > N > P > Si > B, then those of the highest bonding number (P-22.2.7.2). `elements` gives the element of each position (carbon where no prefix
   applies). */
export function replacementKey(elements, locants) {
  const at = locantsOf(elements, locants),
    byElement = HANTZSCH_ELEMENTS.map(element =>
      elements.flatMap((el, k) => (baseElement(el) === element ? [at[k]] : [])).sort(ascending)
    );
  return [byElement.flat().sort(ascending), byElement.flat(), ...lambdaLocants(elements, k => at[k])];
}
/* P-23.3.1, P-24.2.4.1.1: "7-oxa", "3,6,8-trioxa", "2-oxa-4-tia", in that order, each locant with the mark
   of a nonstandard bonding number (P-23.6.1: 3λ⁴-tia); null when a count has no multiplying prefix. */
export function replacementPrefix(elements, locants) {
  const at = locantsOf(elements, locants),
    parts = [];
  for (const element of HANTZSCH_ELEMENTS) {
    const cited = elements
      .flatMap((el, k) => (baseElement(el) === element ? [k] : []))
      .sort((a, b) => at[a] - at[b]);
    if (!cited.length) continue;
    const multiplier = cited.length > 1 ? IUPAC_MULTIPLIERS[cited.length] : '';
    if (cited.length > 1 && !multiplier) return null;
    parts.push(
      cited.map(k => citeLocant(at[k]) + lambdaMark(elements[k])).join(',') +
        '-' +
        multiplier +
        HANTZSCH_PREFIXES[element]
    );
  }
  return parts.join('-');
}
/* The terms of such a text, one per element: [{start, end, locants}] ("3,6,8-trioxa", "11-tia"). */
export function replacementTerms(text) {
  return [...text.matchAll(/([^-]+)-[a-z]+/g)].map(({ 0: term, 1: locants, index }) => ({
    start: index,
    end: index + term.length,
    locants: locants.split(',').map(item => readLocant(item.replace(MARK_AT_END, '')))
  }));
}
/* The readings of the "a" prefixes that end `before` (the text before a descriptor), longest
   first down to none: [{text, atoms: [[locant, element]]}]. A locant may be primed (that of a
   spiro component, P-24.5.2), composite (that of a ring assembly, 2⁵, P-28.4), or that of a fusion or
   interior atom (3a¹, P-25.5.1). */
const REPLACEMENT_LOCANT = `\\d+[a-z]?(?:′*|[⁰¹²³⁴⁵⁶⁷⁸⁹]+)${LAMBDA_PATTERN}?`;
const REPLACEMENT_RUN = new RegExp(
  `((?:${REPLACEMENT_LOCANT}(?:,${REPLACEMENT_LOCANT})*-[a-z]*?(?:${HANTZSCH_ELEMENTS.map(
    el => HANTZSCH_PREFIXES[el]
  ).join('|')})-?)*)$`
);
const MARK_AT_END = new RegExp(`${LAMBDA_PATTERN}$`);
export function replacementReadings(before) {
  const run = REPLACEMENT_RUN.exec(before)[1].replace(/-$/, ''),
    parts = run ? run.split('-') : [],
    readings = [{ text: '', atoms: [] }];
  for (let start = parts.length - 2; start >= 0; start -= 2) {
    const atoms = [];
    let valid = true;
    for (let k = start; k < parts.length; k += 2) {
      const items = parts[k].split(','),
        locants = items.map(item => readLocant(item.replace(MARK_AT_END, ''))),
        word = parts[k + 1],
        element = HANTZSCH_ELEMENTS.find(el => word.endsWith(HANTZSCH_PREFIXES[el])),
        multiplier = element ? word.slice(0, -HANTZSCH_PREFIXES[element].length) : null;
      if (!element || multiplier !== (locants.length > 1 ? IUPAC_MULTIPLIERS[locants.length] : ''))
        valid = false;
      else
        locants.forEach((loc, n) =>
          atoms.push([loc, markedElement(element, MARK_AT_END.exec(items[n])?.[0])])
        );
    }
    if (valid) readings.unshift({ text: parts.slice(start).join('-'), atoms });
  }
  return readings;
}

/* ------------------------------------------------------------------------------ the system */

/* P-22.2.4: a monocycle of more than ten members with heteroatoms (1-oxaciclododecan-2-ona) is
   such a system too, its stem "ciclododec" and its numberings those around the ring. */
export const isMacrocycle = elements => elements.length > 10 && elements.some(element => element !== 'C');
function macrocycleNumberings(atoms, adj, elementOf) {
  const stem = IUPAC_STEMS[atoms.length];
  if (!stem || !isMacrocycle(atoms.map(elementOf))) return null;
  if (atoms.some(atom => adj.get(atom).length !== 2)) return null;
  const around = (start, next) => {
    const path = [start, next];
    while (path.length < atoms.length) {
      const [previous, current] = path.slice(-2);
      path.push(adj.get(current).find(other => other !== previous));
    }
    return path;
  };
  return {
    stem: 'ciclo' + stem,
    orders: atoms.flatMap(atom => adj.get(atom).map(next => around(atom, next)))
  };
}
const STEM_SIZES = new Map(IUPAC_ROOTS),
  MACROCYCLE = new RegExp(`ciclo(${[...STEM_SIZES.keys()].join('|')})`, 'g');
/* The monocycle stems in `text`, as readVonBaeyerSkeletons gives its own. */
const readMacrocycleSkeletons = text =>
  [...text.matchAll(MACROCYCLE)]
    .map(match => ({ match, size: STEM_SIZES.get(match[1]) }))
    .filter(({ size }) => size > 10)
    .map(({ match, size }) => ({
      ...{ at: match.index, end: match.index + match[0].length, size, stem: match[0], macrocycle: true },
      bonds: Array.from({ length: size }, (_, k) => [k, (k + 1) % size].sort((a, b) => a - b))
    }));
/* The ring system made of `members` (with `neighbors` and `elementOf` of the structure), named
   by von Baeyer or spiro nomenclature, or null. Of the numberings its descriptor admits, the
   heteroatoms take the lowest locants (P-23.3.2, P-24.2.4.1.2). */
export function perceiveNamedRingSystem(members, neighbors, elementOf) {
  const atoms = [...members].sort((a, b) => a - b),
    inside = new Set(atoms),
    adj = new Map(atoms.map(atom => [atom, neighbors(atom).filter(other => inside.has(other))]));
  if (atoms.some(atom => elementOf(atom) !== 'C' && hantzschRank(elementOf(atom)) < 0)) return null;
  const numbered =
    vonBaeyerNumberings(atoms, adj) ??
    spiroNumberings(atoms, adj) ??
    macrocycleNumberings(atoms, adj, elementOf);
  if (!numbered) return null;
  const keyed = numbered.orders.map(order => ({ order, key: replacementKey(order.map(elementOf)) })),
    best = keyed.reduce((low, item) => (compareNumberingKeys(item.key, low.key) < 0 ? item : low)).key,
    numberings = [],
    distinct = new Set();
  for (const { order, key } of keyed)
    if (!compareNumberingKeys(key, best) && !distinct.has(order.join(','))) {
      distinct.add(order.join(','));
      numberings.push(order);
    }
  const elements = numberings[0].map(elementOf),
    replacement = replacementPrefix(elements);
  if (replacement === null) return null;
  const position = new Map(numberings[0].map((atom, k) => [atom, k])),
    bonds = [];
  for (const atom of atoms)
    for (const other of adj.get(atom))
      if (atom < other) bonds.push([position.get(atom), position.get(other)].sort((a, b) => a - b));
  bonds.sort((a, b) => a[0] - b[0] || a[1] - b[1]);
  return { size: atoms.length, stem: numbered.stem, replacement, elements, bonds, numberings };
}
/* P-51.4.1.2: an acyclic chain (its atoms `path`) as such a system, numbered by its heteroatoms; null
   when a count has no multiplying prefix. */
export function replacementChainSystem(path, elementOf) {
  const [forward, backward] = [path, path.slice().reverse()],
    difference = compareNumberingKeys(
      replacementKey(forward.map(elementOf)),
      replacementKey(backward.map(elementOf))
    ),
    numberings = difference < 0 ? [forward] : difference > 0 ? [backward] : [forward, backward],
    elements = numberings[0].map(elementOf),
    replacement = replacementPrefix(elements);
  return replacement === null ? null : { ...chainSkeleton(path.length), replacement, elements, numberings };
}
/* The ring systems named in `text`: [{at, end, system}] where text.slice(at, end) is the hydride
   name with its "a" prefixes, before its unsaturation ending ("7-oxabiciclo[2.2.1]hept"); the
   system has the one numbering of the name. */
export const readNamedRingSystems = rememberByText(text => {
  const found = [];
  for (const skeleton of [
    ...readVonBaeyerSkeletons(text),
    ...readSpiroSkeletons(text),
    ...readChainSkeletons(text),
    ...readMacrocycleSkeletons(text)
  ])
    for (const prefix of replacementReadings(text.slice(0, skeleton.at))) {
      const elements = Array(skeleton.size).fill('C');
      let valid = true;
      for (const [loc, element] of prefix.atoms) {
        if (loc > skeleton.size || elements[loc - 1] !== 'C') valid = false;
        else elements[loc - 1] = element;
      }
      if (!valid || replacementPrefix(elements) !== prefix.text) continue;
      if (skeleton.acyclic && !isReplacementChain(elements)) continue;
      if (skeleton.macrocycle && !isMacrocycle(elements)) continue;
      found.push({
        at: skeleton.at - prefix.text.length,
        end: skeleton.end,
        system: {
          size: skeleton.size,
          stem: skeleton.stem,
          replacement: prefix.text,
          elements,
          bonds: skeleton.bonds,
          acyclic: Boolean(skeleton.acyclic),
          numberings: [Array.from({ length: skeleton.size }, (_, k) => k)]
        }
      });
    }
  return found;
});
/* The ring system named by its "a" prefixes and stem ("7-oxa", "biciclo[2.2.1]hept"), or null. */
const SYSTEMS_NAMED = new Map();
export function ringSystemNamed(replacement, stem) {
  const name = replacement + stem;
  if (!SYSTEMS_NAMED.has(name))
    SYSTEMS_NAMED.set(
      name,
      readNamedRingSystems(name).find(read => read.at === 0 && read.end === name.length)?.system ?? null
    );
  return SYSTEMS_NAMED.get(name);
}
