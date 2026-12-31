import { hydrogensOf } from '../chemistry.js';
import { composedOf } from './name-composition.js';
import { validateNamedGraph } from './graph-builder.js';
import { bondsAround, delocalizedIon, resonanceForms } from './resonance-forms.js';
/* P-73.1.2.1: the cations of amidines and guanidines, named from the neutral compound with "-ium"
   (internal spelling "-io"): guanidínio, N,N-dimetilguanidínio, etanimidamídio,
   benzenocarboximidamídio. The hydron may be on any nitrogen atom of the group and the double bond at
   any of them: the forms drawn are of one cation, and its groups take the lowest locants, N before N′.
   Provided for one group outside rings, in a structure without other charges, that has a hydrogen
   atom to lose; the uronium ions (P-73.1.2.2) are not. */
const ENDINGS = Object.freeze({
  guanidina: 'guanidinio',
  carboximidamida: 'carboximidamidio',
  imidamida: 'imidamidio'
});
/* The nitrogen atom that bears the charge of a structure that is one of these ions, or null. */
function amidiniumNitrogen(structure) {
  const charged = structure.atoms.flatMap((atom, i) => (atom.q ? [i] : [])),
    [nitrogen] = charged;
  return charged.length === 1 &&
    structure.atoms[nitrogen].el === 'N' &&
    structure.atoms[nitrogen].q === 1 &&
    delocalizedIon(structure, nitrogen, bondsAround(structure))
    ? nitrogen
    : null;
}
const primesOf = name =>
  [...name.matchAll(/(?<![A-Za-z])N(′*)(?=[,-])/g)].map(([, primes]) => primes.length).sort((a, b) => a - b);
function compareLocants(a, b) {
  const [first, second] = [primesOf(a), primesOf(b)];
  for (let k = 0; k < first.length && k < second.length; k++)
    if (first[k] !== second[k]) return first[k] - second[k];
  return first.length - second.length || (a < b ? -1 : a > b ? 1 : 0);
}
/* The name of an amidinium ion; undefined when the structure is not one, null when it has no name here.
   `nameNeutral` names the compound without the hydron, and `nameNeutralAt` names it by the suffix of the
   group at a carbon atom, whatever senior groups it has: beside the cation they are prefixes (P-73.7). */
export function nameAmidinium(structure, nameNeutral, nameNeutralAt) {
  if (amidiniumNitrogen(structure) === null) return undefined;
  const names = resonanceForms(structure).flatMap(form => {
    const cation = amidiniumNitrogen(form),
      hydrogens = hydronsOf(form, cation);
    if (!hydrogens) return [];
    const neutral = withoutHydron(form, cation),
      endingOf = name => name && Object.keys(ENDINGS).find(end => name.endsWith(end)),
      own = nameNeutral(neutral),
      center = idOf(form, bondsAround(form)[cation].find(edge => edge.o === 2).i),
      name = endingOf(own)
        ? own
        : nameNeutralAt(
            neutral,
            neutral.atoms.findIndex((atom, i) => idOf(neutral, i) === center)
          ),
      ending = endingOf(name);
    return ending ? [name.slice(0, -ending.length) + ENDINGS[ending]] : [];
  });
  // The double bond is delocalized: a form that needs no descriptor for it comes first.
  const isMarked = name => Number(/^\([EZ]\)-/.test(name));
  return names.sort((a, b) => isMarked(a) - isMarked(b) || compareLocants(a, b))[0] ?? null;
}
const idOf = ({ atoms }, i) => atoms[i].id ?? i;
/* The hydrogen atoms of an atom, drawn or not. */
function hydronsOf(structure, i) {
  const own = structure.bonds.filter(bond => bond.a === idOf(structure, i) || bond.b === idOf(structure, i));
  return (
    hydrogensOf(
      structure.atoms[i],
      own.reduce((sum, bond) => sum + bond.o, 0)
    ) + drawnHydrogens(structure, i).length
  );
}
function drawnHydrogens({ atoms, bonds }, i) {
  const id = atoms[i].id ?? i;
  return bonds.flatMap(bond => {
    const other = bond.a === id ? bond.b : bond.b === id ? bond.a : null,
      at = other === null ? -1 : atoms.findIndex((atom, k) => (atom.id ?? k) === other);
    return at >= 0 && atoms[at].el === 'H' ? [at] : [];
  });
}
function withoutHydron(structure, cation) {
  const neutral = { ...structure.atoms[cation], q: 0 };
  if (Number.isInteger(neutral.hx) && neutral.hx > 0) neutral.hx--;
  const [drawn] = drawnHydrogens(structure, cation),
    ids = structure.atoms.map((atom, i) => ({ ...(i === cation ? neutral : atom), id: atom.id ?? i }));
  if (drawn === undefined) return { atoms: ids, bonds: structure.bonds };
  const gone = ids[drawn].id;
  return {
    atoms: ids.filter(atom => atom.id !== gone),
    bonds: structure.bonds.filter(bond => bond.a !== gone && bond.b !== gone)
  };
}
/* Name reader: the neutral compound, with a hydron on the imino nitrogen atom of its only group of
   this kind. Undefined when the name does not have this form, null when it cannot be read. */
export function readAmidiniumName(source, parseName) {
  const [, stem, ending] = /^(.*)(guanid[ií]ni|imidam[ií]di)(?:o|um)$/i.exec(source) ?? [];
  if (!ending) return undefined;
  const neutral = parseName(stem + (/^g/i.test(ending) ? 'guanidina' : 'imidamida'));
  if (!neutral) return null;
  const order = (a, b) =>
      neutral.bonds.find(bond => (bond.a === a && bond.b === b) || (bond.a === b && bond.b === a))?.o,
    nitrogens = neutral.atoms.flatMap((atom, i) => (atom.el === 'N' ? [i] : [])),
    imino = nitrogens.filter(nitrogen =>
      neutral.atoms.some(
        (atom, carbon) =>
          atom.el === 'C' &&
          order(nitrogen, carbon) === 2 &&
          nitrogens.some(other => order(other, carbon) === 1)
      )
    );
  if (imino.length !== 1 || neutral.atoms.some(atom => atom.q)) return null;
  const graph = {
    ...neutral,
    atoms: neutral.atoms.map((atom, i) => (i === imino[0] ? { ...atom, q: 1 } : atom))
  };
  return composedOf(validateNamedGraph(graph), [
    { text: source, copies: [{ graph: neutral, atomOf: i => i }] }
  ]);
}
