import { EL } from '../constants.js';
import { addNameAtom } from './graph-builder.js';
/* Mononuclear parent hydrides (P-21.1, Table 2.1): one atom of an element of groups 13 to 16 with
   its standard bonding number, completed by hydrogen. Methane (P-21.1, the PIN for CH4) is a
   chain parent and is named substitutively.

   P-21.1.1.2: the common names water and ammonia are used in general nomenclature, but their use
   as preferred IUPAC names is deferred; the systematic names oxidane and azane are the ones the
   substitutive system needs, and are the names given here. The hydrogen halides are left out:
   their binary names (hydrogen chloride…) are also deferred, and the app uses those. */
export const MONONUCLEAR_HYDRIDES = Object.freeze({
  B: 'borano',
  Si: 'silano',
  N: 'azano',
  P: 'fosfano',
  O: 'oxidano',
  S: 'sulfano',
  Se: 'selano'
});
const MONONUCLEAR_ELEMENTS = new Map(Object.entries(MONONUCLEAR_HYDRIDES).map(([el, name]) => [name, el]));

/* The name of a structure that is one of these hydrides, unsubstituted and uncharged, or null. */
export function nameMononuclearHydride(view) {
  const { atoms, heavy, hydrogenCount } = view;
  if (heavy.length !== 1) return null;
  const atom = atoms[heavy[0]],
    name = MONONUCLEAR_HYDRIDES[atom.el];
  if (!name || atoms.some(a => (a.q || 0) !== 0)) return null;
  // Standard bonding number (P-14.1): the first usual valence of the element.
  if (Number.isInteger(atom.hx) && atom.hx !== hydrogenCount(heavy[0])) return null;
  return hydrogenCount(heavy[0]) === EL[atom.el].val[0] ? name : null;
}

/* Name reader: the hydride written alone. */
export function readMononuclearHydrideName({ s, finish }) {
  const el = MONONUCLEAR_ELEMENTS.get(s);
  if (!el) return undefined;
  const graph = { atoms: [], bonds: [] };
  addNameAtom(graph, el);
  return finish(graph, 1, false, null);
}
