import { baseElement } from './bonding-numbers.js';
/* The copy of an atom that a working view of a structure has, with every field nomenclature reads, and only
   those, always in this order. Structures come from the editor, from SMILES and from the name reader with
   different fields; atoms of a single form keep the engine from compiling again, for each of the forms, the
   functions that go over them. */
export const workingAtom = (atom, id = atom.id) => ({
  id,
  el: baseElement(atom.el),
  q: atom.q,
  hx: atom.hx,
  isotope: atom.isotope,
  stereo: atom.stereo ? { parity: atom.stereo.parity, refs: atom.stereo.refs.slice() } : null,
  rankedAs: atom.rankedAs,
  // On a ring triple bond named by "desidro", which the view has as a double one (dehydrogenation.js).
  dehydro: atom.dehydro,
  _valenceWarning: atom._valenceWarning
});
