/* Ring systems named by their own numerical descriptors: von Baeyer systems (P-23, von-baeyer.js)
   and spiro systems of monocycles (P-24.2, spiro.js), as parent hydrides and substituents. Each
   is a saturated skeleton whose numbering its descriptor fixes; heteroatoms are named by skeletal
   replacement ("a") prefixes (P-23.3, P-24.2.4), multiple bonds by endings (P-31.1.4.2.4,
   P-31.1.5.1), and the general rules choose among the numberings left (numbering.js).

   A system is {size, stem, replacement, elements, bonds, numberings}: `stem` is the name before
   the unsaturation ending ("biciclo[2.2.1]hept", "espiro[4.5]dec"), `replacement` its "a"
   prefixes ("7-oxa", or ''), `elements` the element of each position, `bonds` the skeletal bonds
   as pairs of positions (0-based, lower first), `numberings` the atom orders admitted, which all
   give the same descriptor and heteroatom locants. Depends on no naming operation. */
import { IUPAC_MULTIPLIERS } from './lexicon.js';
import { compareNumberingKeys } from './locants.js';
import { HANTZSCH_ELEMENTS, HANTZSCH_PREFIXES } from './heteromonocycles.js';
import { readVonBaeyerSkeletons, vonBaeyerNumberings } from './von-baeyer.js';
import { readSpiroSkeletons, spiroNumberings } from './spiro.js';

/* ------------------------------------------------------- skeletal replacement ("a") prefixes */

/* P-23.3.2, P-24.2.4.1.2: the heteroatom locants, all together, then element by element in the
   order O > S > N. `elements` gives the element of each position. */
function replacementKey(elements) {
  const byElement = HANTZSCH_ELEMENTS.map(element =>
    elements.flatMap((el, k) => (el === element ? [k + 1] : []))
  );
  return [byElement.flat().sort((a, b) => a - b), byElement.flat()];
}
/* P-23.3.1, P-24.2.4.1.1: "7-oxa", "3,6,8-trioxa", "2-oxa-4-tia", in the order O, S, N; null
   when a count has no multiplying prefix. */
function replacementPrefix(elements) {
  const parts = [];
  for (const element of HANTZSCH_ELEMENTS) {
    const locants = elements.flatMap((el, k) => (el === element ? [k + 1] : []));
    if (!locants.length) continue;
    const multiplier = locants.length > 1 ? IUPAC_MULTIPLIERS[locants.length] : '';
    if (locants.length > 1 && !multiplier) return null;
    parts.push(locants.join(',') + '-' + multiplier + HANTZSCH_PREFIXES[element]);
  }
  return parts.join('-');
}
/* The readings of the "a" prefixes that end `before` (the text before a descriptor), longest
   first down to none: [{text, atoms: [[locant, element]]}]. */
function replacementReadings(before) {
  const run = /((?:\d+(?:,\d+)*-[a-z]*?(?:oxa|tia|aza)-?)*)$/.exec(before)[1].replace(/-$/, ''),
    parts = run ? run.split('-') : [],
    readings = [{ text: '', atoms: [] }];
  for (let start = parts.length - 2; start >= 0; start -= 2) {
    const atoms = [];
    let valid = true;
    for (let k = start; k < parts.length; k += 2) {
      const locants = parts[k].split(',').map(Number),
        word = parts[k + 1],
        element = HANTZSCH_ELEMENTS.find(el => word.endsWith(HANTZSCH_PREFIXES[el])),
        multiplier = element ? word.slice(0, -HANTZSCH_PREFIXES[element].length) : null;
      if (!element || multiplier !== (locants.length > 1 ? IUPAC_MULTIPLIERS[locants.length] : ''))
        valid = false;
      else for (const loc of locants) atoms.push([loc, element]);
    }
    if (valid) readings.unshift({ text: parts.slice(start).join('-'), atoms });
  }
  return readings;
}

/* ------------------------------------------------------------------------------ the system */

/* The ring system made of `members` (with `neighbors` and `elementOf` of the structure), named
   by von Baeyer or spiro nomenclature, or null. Of the numberings its descriptor admits, the
   heteroatoms take the lowest locants (P-23.3.2, P-24.2.4.1.2). */
export function perceiveNamedRingSystem(members, neighbors, elementOf) {
  const atoms = [...members].sort((a, b) => a - b),
    inside = new Set(atoms),
    adj = new Map(atoms.map(atom => [atom, neighbors(atom).filter(other => inside.has(other))]));
  if (atoms.some(atom => elementOf(atom) !== 'C' && !HANTZSCH_ELEMENTS.includes(elementOf(atom))))
    return null;
  const numbered = vonBaeyerNumberings(atoms, adj) ?? spiroNumberings(atoms, adj);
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
/* The ring systems named in `text`: [{at, end, system}] where text.slice(at, end) is the hydride
   name with its "a" prefixes, before its unsaturation ending ("7-oxabiciclo[2.2.1]hept"); the
   system has the one numbering of the name. */
export function readNamedRingSystems(text) {
  const found = [];
  for (const skeleton of [...readVonBaeyerSkeletons(text), ...readSpiroSkeletons(text)])
    for (const prefix of replacementReadings(text.slice(0, skeleton.at))) {
      const elements = Array(skeleton.size).fill('C');
      let valid = true;
      for (const [loc, element] of prefix.atoms) {
        if (loc > skeleton.size || elements[loc - 1] !== 'C') valid = false;
        else elements[loc - 1] = element;
      }
      if (!valid || replacementPrefix(elements) !== prefix.text) continue;
      found.push({
        at: skeleton.at - prefix.text.length,
        end: skeleton.end,
        system: {
          size: skeleton.size,
          stem: skeleton.stem,
          replacement: prefix.text,
          elements,
          bonds: skeleton.bonds,
          numberings: [Array.from({ length: skeleton.size }, (_, k) => k)]
        }
      });
    }
  return found;
}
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
