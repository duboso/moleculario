import { HALIDE_WORDS, halideGroup } from './acyl-halide-groups.js';
import { isNitroOrNitroso, heavyEdges } from './perception.js';
import { REPLACEMENT_CHALCOGENS } from './suffixes.js';
/* P-65.2.1: the carbon atoms of carbonic acid, carbamic acid and their analogues and esters
   (carbonic-acids.js gives their names). Depends on no naming operation. */
export const HALIDE_KEYS = Object.freeze(Object.keys(HALIDE_WORDS));
/* Their classes (P-41, P-42.2): the acids, and the compounds with every group esterified or partly so. */
export const CARBONIC_CLASSES = Object.freeze(['carbonicAcid', 'carbonicEster']);
/* The centers of a structure that have a hydroxy group or its ester. */
export const perceiveCarbonicAcids = ({ atoms, adj, heavy }, cyclicAtoms) =>
  heavy.flatMap(atom => {
    const center = cyclicAtoms.has(atom) ? null : carbonicCenter(atom, adj, atoms, i => cyclicAtoms.has(i));
    return center?.hydroxyls.length ? [center] : [];
  });
/* A carbon atom with three heteroatoms and no carbon group, as an acid of this family:
   {center, double {atom, element, imino, roots}, hydroxyls [{atoms, element, peroxy, root}] (the root is
   the carbon atom of an organyl group, null for hydrogen), amino {atom, roots} or null, halogen {el (the
   halogen or pseudohalogen group), atoms} or null}; null for any other atom. */
function carbonicCenter(center, adj, atoms, isCyclic = () => false) {
  const around = heavyEdges(center, adj, atoms),
    double = around.filter(edge => edge.o === 2),
    single = around.filter(edge => edge.o === 1);
  if (atoms[center].el !== 'C' || atoms[center].q || double.length !== 1 || single.length !== 2) return null;
  // P-65.2.1.4: halogens and pseudohalogens (azido, ciano, isocianato).
  const halides = new Map(
    single.map(edge => [edge.i, isCyclic(edge.i) ? null : halideGroup(edge.i, center, adj, atoms)])
  );
  if (
    around.some(
      edge => !halides.get(edge.i) && (atoms[edge.i].q || atoms[edge.i].el === 'C' || isCyclic(edge.i))
    )
  )
    return null;
  const isHydrazono = (edge, from) =>
    edge.o === 1 &&
    atoms[edge.i].el === 'N' &&
    !atoms[edge.i].q &&
    heavyEdges(edge.i, adj, atoms).every(
      other => other.i === from || (atoms[other.i].el === 'C' && other.o < 3)
    );
  const described = { center, double: null, hydroxyls: [], amino: null, halogen: null },
    beyondDouble = heavyEdges(double[0].i, adj, atoms).filter(edge => edge.i !== center),
    element = atoms[double[0].i].el;
  if (element === 'N' && beyondDouble.length === 1 && isHydrazono(beyondDouble[0], double[0].i))
    // P-65.2.1.3: carbonohydrazonic acid; its organyl groups are on the second nitrogen atom.
    described.double = {
      ...{ atom: double[0].i, element, imino: true, hydrazono: beyondDouble[0].i },
      roots: heavyEdges(beyondDouble[0].i, adj, atoms).flatMap(({ i }) => (i === double[0].i ? [] : [i]))
    };
  else if (element === 'N') {
    if (
      beyondDouble.length > 1 ||
      beyondDouble.some(edge => edge.o !== 1 || !['C', 'O'].includes(atoms[edge.i].el))
    )
      return null;
    described.double = { atom: double[0].i, element, imino: true, roots: beyondDouble.map(edge => edge.i) };
  } else if ((element === 'O' || REPLACEMENT_CHALCOGENS[element]) && !beyondDouble.length)
    described.double = { atom: double[0].i, element, imino: false, roots: [] };
  else return null;
  for (const { i } of single) {
    const beyond = heavyEdges(i, adj, atoms).filter(edge => edge.i !== center),
      { el } = atoms[i];
    const halide = halides.get(i);
    if (halide) {
      if (described.halogen) return null;
      described.halogen = { el: halide.group, atoms: halide.atoms };
    } else if (el === 'N') {
      if (
        described.amino ||
        beyond.some(edge => atoms[edge.i].el === 'N' && !isNitroOrNitroso(edge.i, i, adj, atoms))
      )
        return null;
      described.amino = { atom: i, roots: beyond.map(edge => edge.i) };
    } else if (el === 'O' || REPLACEMENT_CHALCOGENS[el]) {
      if (beyond.length > 1 || beyond.some(edge => edge.o !== 1)) return null;
      const [next] = beyond;
      if (el === 'O' && next && atoms[next.i].el === 'O' && !atoms[next.i].q) {
        const last = heavyEdges(next.i, adj, atoms).filter(edge => edge.i !== i);
        if (last.length > 1 || last.some(edge => edge.o !== 1)) return null;
        described.hydroxyls.push({ atoms: [i, next.i], element: el, peroxy: true, root: last[0]?.i ?? null });
      } else described.hydroxyls.push({ atoms: [i], element: el, peroxy: false, root: next?.i ?? null });
    } else return null;
  }
  return described;
}
