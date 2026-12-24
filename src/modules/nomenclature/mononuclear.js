import { norm } from '../constants.js';
import { STANDARD_BONDING_NUMBERS } from './bonding-numbers.js';
import { addNameAtom } from './graph-builder.js';
import { MONONUCLEAR_CATION_STEMS } from './lexicon.js';
/* Mononuclear parent hydrides (P-21.1, Table 2.1): one atom of an element of groups 13 to 16 with
   its standard bonding number, completed by hydrogen. Methane (P-21.1, the PIN for CH4) is a
   chain parent and is named substitutively.

   P-21.1.1.2: water, ammonia and the binary names of the hydrides of group 16 (hydrogen sulfide)
   are the names used for the compounds themselves (their status as preferred names waits for the
   inorganic recommendations), and are the names given here; the systematic oxidane, azane and
   sulfane are needed only for derivatives, and are read. The hydrogen halides are left to the
   library, with their binary names. */
const MONONUCLEAR_HYDRIDES = Object.freeze({
  B: 'borano',
  Si: 'silano',
  N: 'azano',
  P: 'fosfano',
  O: 'oxidano',
  S: 'sulfano',
  Se: 'selano',
  Te: 'telano',
  As: 'arsano',
  Sb: 'estibano',
  Bi: 'bismutano',
  Ge: 'germano',
  Sn: 'estanano',
  Pb: 'plumbano'
});
const COMMON_NAMES = Object.freeze({
  N: 'amonia',
  O: 'agua',
  S: 'sulfeto de hidrogenio',
  Se: 'seleneto de hidrogenio',
  Te: 'telureto de hidrogenio'
});
const MONONUCLEAR_ELEMENTS = new Map(Object.entries(MONONUCLEAR_HYDRIDES).map(([el, name]) => [name, el]));

/* The name of a structure that is one of these hydrides, unsubstituted and uncharged, or null. */
export function nameMononuclearHydride(view) {
  const { atoms, heavy, hydrogenCount } = view;
  if (heavy.length !== 1) return null;
  const atom = atoms[heavy[0]],
    name = MONONUCLEAR_HYDRIDES[atom.el];
  // P-73.1.1.1: the hydride with one hydron more: oxidânio, sulfânio, clorânio.
  const stem = atom.q === 1 && atom.el !== 'N' && MONONUCLEAR_CATION_STEMS[atom.el];
  if (stem && !atoms.some(({ el, q }) => el === 'H' && q))
    return hydrogenCount(heavy[0]) === STANDARD_BONDING_NUMBERS[atom.el] + 1 ? stem + 'io' : null;
  if (!name || atoms.some(a => (a.q || 0) !== 0)) return null;
  // Standard bonding number (P-14.1): of the element in its hydride.
  if (Number.isInteger(atom.hx) && atom.hx !== hydrogenCount(heavy[0])) return null;
  return hydrogenCount(heavy[0]) === STANDARD_BONDING_NUMBERS[atom.el]
    ? (COMMON_NAMES[atom.el] ?? name)
    : null;
}

/* Name reader: the hydride written alone. */
export function readMononuclearHydrideName({ s, finish }) {
  const el = MONONUCLEAR_ELEMENTS.get(s);
  if (!el) return undefined;
  const graph = { atoms: [], bonds: [] };
  addNameAtom(graph, el);
  return finish(graph, 1, false, null);
}
/* Name reader: the common name of one of them, the whole name; undefined when it is another. */
export function readCommonHydrideName(name) {
  const text = norm(name),
    found = Object.entries(COMMON_NAMES).find(([, common]) => common === text);
  if (!found) return undefined;
  const graph = { atoms: [], bonds: [] };
  addNameAtom(graph, found[0]);
  return graph;
}
