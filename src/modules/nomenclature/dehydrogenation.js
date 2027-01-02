import { perceiveFusedSystem, isEndingBond } from './fused-rings.js';
import { HANTZSCH_ELEMENTS, MAX_HANTZSCH_SIZE } from './heteromonocycles.js';
import { baseElement } from './bonding-numbers.js';
import { cyclophaneDivision } from './phane-parents.js';
import { isBenzeneRing, perceiveRings } from './ring-perception.js';
/* P-31.2.4, P-54.4.4: the ring triple bonds of a mancude parent hydride, or of one with hydro prefixes, which its name
   cites by the prefix "desidro": 1,2-didesidrobenzeno, 3,4-didesidro-1,2,5,6-tetra-hidro-1,2,5,6-tetrassilocina. The
   parent is the ring with a double bond in place of each one. Those of cycloalkanes and von Baeyer systems are named
   by the ending "-ino" (ciclo-octino), as are those of larger carbocycles (P-31.2.4.1) and of the chains of a
   cyclophane (P-31.1.6.1). */

/* The bonds of the view {atoms, adj, heavy} named in this way: [[atom, atom]]. */
export function dehydrogenatedBonds({ atoms, adj, heavy }) {
  const isTriple = edge => edge.o === 3 && atoms[edge.i].el === 'C';
  if (!heavy.some(i => atoms[i].el === 'C' && adj[i].length === 2 && adj[i].some(isTriple))) return [];
  return perceiveRings(new Set(heavy), adj).systems.flatMap(system => {
    const inside = atom => adj[atom].filter(edge => system.atoms.has(edge.i)),
      bonds = [...system.atoms].flatMap(atom =>
        inside(atom)
          .filter(edge => atom < edge.i && isTriple(edge) && atoms[atom].el === 'C')
          .map(edge => [atom, edge.i])
      );
    if (!bonds.length) return [];
    const lowered = atom => inside(atom).map(edge => (edge.o === 3 ? { ...edge, o: 2 } : edge));
    return system.rank === 1
      ? takesHydroPrefixes(system.cycle, lowered, atoms)
        ? bonds
        : []
      : bondsOfFusedSystem(system, outsidePhaneChains(system, bonds, inside, atoms), lowered, atoms);
  });
}
/* Those of `bonds` that are not of a chain between the amplificants of a cyclophane. */
function outsidePhaneChains(system, bonds, edgesOf, atoms) {
  const division = cyclophaneDivision(system.atoms, edgesOf, atoms);
  return division ? bonds.filter(([a, b]) => division.nodeOf.get(a) === division.nodeOf.get(b)) : bonds;
}
/* Whether the degree of hydrogenation of a monocycle is named by prefixes: benzene and the Hantzsch–Widman rings. */
function takesHydroPrefixes(cycle, edgesOf, atoms) {
  const elements = cycle.map(atom => baseElement(atoms[atom].el));
  if (elements.every(element => element === 'C')) {
    const own = Object.fromEntries(cycle.map(atom => [atom, edgesOf(atom)]));
    return isBenzeneRing(cycle, own, atoms);
  }
  return (
    cycle.length <= MAX_HANTZSCH_SIZE &&
    elements.every(element => element === 'C' || HANTZSCH_ELEMENTS.includes(element))
  );
}
/* Those of a fused system, except the ones in a saturated component, cited by endings (P-31.1.5.2.1). */
function bondsOfFusedSystem(system, bonds, edgesOf, atoms) {
  if (!bonds.length) return [];
  const fused = perceiveFusedSystem(system.atoms, edgesOf, atom => atoms[atom].el);
  if (!fused) return [];
  const [path] = fused.numberings;
  return bonds.filter(pair => !isEndingBond(fused.template, ...pair.map(atom => path.indexOf(atom))));
}
