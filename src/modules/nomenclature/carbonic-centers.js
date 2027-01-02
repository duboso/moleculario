import { HALIDE_WORDS, halideGroup } from './acyl-halide-groups.js';
import { isDoubleChalcogen, isNitroOrNitroso, heavyEdges, TETRAVALENT } from './perception.js';
import { CHALCOGENS } from '../elements.js';
import { REPLACEMENT_CHALCOGENS } from './replacement-chalcogens.js';
/* P-65.2.1: the carbon atoms of carbonic acid, carbamic acid and their analogues and esters
   (carbonic-acids.js gives their names). Depends on no naming operation. */
export const HALIDE_KEYS = Object.freeze(Object.keys(HALIDE_WORDS));
/* Their classes (P-41, P-42.2): the acids, and the compounds with every group esterified or partly so. */
export const CARBONIC_CLASSES = Object.freeze(['carbonicAcid', 'carbonicEster']);
/* The centers of a structure that have a hydroxy group or its ester: {acids, acyloxy, links}. P-65.1.8.2, P-67.3.1: with an -OH
   or ester group at an end of a chain of them and the acyl group of another acid at the other, each is a formic acid or
   its acyl group (ácido {[(acetiloxi)carbonil]oxi}fórmico); `acyloxy` has the atom on such a carbon atom, by it, that
   leads to the acyl group, and `links` these atoms, which are of no ester of the acyl group. */
export function perceiveCarbonicAcids({ atoms, adj, heavy }, cyclicAtoms) {
  const centers = heavy.flatMap(atom => {
      const center = cyclicAtoms.has(atom) ? null : carbonicCenter(atom, adj, atoms, i => cyclicAtoms.has(i));
      return center?.hydroxyls.length ? [center] : [];
    }),
    centerAt = new Map(centers.map(center => [center.center, center])),
    acyloxy = new Map();
  for (const center of centers) {
    const ends = center.hydroxyls.map(hydroxyl => endBeyond(hydroxyl, center));
    if (ends.includes('free') && ends.includes('acyl'))
      acyloxy.set(center.center, center.hydroxyls[ends.indexOf('acyl')].atoms[0]);
  }
  return {
    acids: centers.filter(({ center }) => !acyloxy.has(center)),
    acyloxy,
    links: new Set(acyloxy.values())
  };
  /* What is at the end of a chain of these centers from one of the groups of `center`: 'free', 'acyl' or null. */
  function endBeyond({ root, atoms: [, second] }, center) {
    if (second !== undefined) return null;
    if (root === null) return 'free';
    const next = centerAt.get(root);
    if (next) {
      const onward = next.hydroxyls.find(hydroxyl => hydroxyl.root !== center.center);
      return onward ? endBeyond(onward, next) : null;
    }
    // Silicon, bismuth and the like make esters.
    if ([...TETRAVALENT, 'Bi'].includes(atoms[root].el)) return 'free';
    if (
      heavyEdges(root, adj, atoms).some(edge => isDoubleChalcogen(edge, adj, atoms)) ||
      isNitroOrNitroso(root, null, adj, atoms)
    )
      return 'acyl';
    return atoms[root].el === 'C' ? 'free' : null;
  }
}
/* A carbon atom with three heteroatoms and no carbon group, as an acid of this family:
   {center, double {atom, element, imino, roots}, hydroxyls [{atoms, key, root}] (the key is the
   element or the pair of peroxy-groups.js, the root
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
      // P-65.1.8.2: a nitro or nitroso group is a prefix of formic acid.
      if (isNitroOrNitroso(i, center, adj, atoms)) return null;
      if (
        described.amino ||
        beyond.some(edge => atoms[edge.i].el === 'N' && !isNitroOrNitroso(edge.i, i, adj, atoms))
      )
        return null;
      described.amino = { atom: i, roots: beyond.map(edge => edge.i) };
    } else if (el === 'O' || REPLACEMENT_CHALCOGENS[el]) {
      if (beyond.length > 1 || beyond.some(edge => edge.o !== 1)) return null;
      const [next] = beyond;
      // The central atom of a sulfur acid is beyond an anhydride link: ácido [(metanossulfonil)oxi]fórmico.
      const isAcyl = next && adj[next.i].some(edge => isDoubleChalcogen(edge, adj, atoms));
      if (next && CHALCOGENS.includes(atoms[next.i].el) && !atoms[next.i].q && !isAcyl) {
        const last = heavyEdges(next.i, adj, atoms).filter(edge => edge.i !== i);
        if (last.length > 1 || last.some(edge => edge.o !== 1)) return null;
        described.hydroxyls.push({
          atoms: [i, next.i],
          key: el + '-' + atoms[next.i].el,
          root: last[0]?.i ?? null
        });
      } else described.hydroxyls.push({ atoms: [i], key: el, root: next?.i ?? null });
    } else return null;
  }
  return described;
}
