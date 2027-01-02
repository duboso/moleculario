import { CHALCOGENS, HALOGENS } from '../elements.js';
import {
  hasHeteroMultipleBond,
  isDoubleChalcogen,
  isNitroOrNitroso,
  isNitrogenChalcogenGroup,
  isSulfamoylGroup,
  isSulfurAcyl,
  isAmideSulfur,
  heavyEdges
} from './perception.js';
import { analogueKindOfPattern } from './suffix-analogues.js';
/* The characteristic groups on the structure whose suffix is formed by functional replacement
   (suffix-analogues.js): what is in place of the =O and -OH of an acid group. */

/* P-66.3.1, P-66.4.1.1, P-66.4.2.1: a nitrogen atom on the center of a group, =NH or -NH2 (N) or, with a
   second nitrogen atom, =N-NH2 or -NH-NH2 (NN): {item, atoms, located: [[nitrogen, roots]…] in the
   order of their locants}. Null when it is another group. */
export function nitrogenUnit(edge, center, view, inRing) {
  const { atoms, adj } = view,
    first = edge.i,
    allowed = (root, nitrogen) =>
      root.o === 2
        ? // P-68.4.3: also λ⁴-sulfanilideno, λ⁵-fosfanilideno.
          ['C', 'S', 'Se', 'Te', 'P', 'As', 'Sb'].includes(atoms[root.i].el)
        : root.o === 1 &&
          (atoms[root.i].el === 'C' ||
            isNitrogenChalcogenGroup(root.i, nitrogen, adj, atoms) ||
            isNitroOrNitroso(root.i, nitrogen, adj, atoms) ||
            // P-66.1.1.3.2: N-cloroacetamida.
            HALOGENS.includes(atoms[root.i].el) ||
            isAmideSulfur(root.i, nitrogen, adj, atoms) ||
            isSulfamoylGroup(root.i, nitrogen, adj, atoms) ||
            isRingNitrogen(root.i)),
    // The nitrogen atom of a ring is a group on the amide, not the end of a hydrazide
    // (N-(morfolin-4-il)acetamida).
    isRingNitrogen = atom => atoms[atom].el === 'N' && !atoms[atom].q && inRing(atom),
    neutral = nitrogen => atoms[nitrogen].el === 'N' && !atoms[nitrogen].q && !inRing(nitrogen);
  if (!neutral(first) || (edge.o !== 1 && edge.o !== 2)) return null;
  const others = heavyEdges(first, adj, atoms).filter(x => x.i !== center),
    nitrogens = others.filter(
      x => atoms[x.i].el === 'N' && !isRingNitrogen(x.i) && !isNitroOrNitroso(x.i, first, adj, atoms)
    ),
    roots = others.filter(x => !nitrogens.includes(x));
  if (!roots.every(root => allowed(root, first))) return null;
  if (!nitrogens.length) return { item: 'N', atoms: [first], located: [[first, roots]] };
  const [{ i: second, o: order }] = nitrogens;
  if (nitrogens.length > 1 || order !== 1 || !neutral(second)) return null;
  const beyond = heavyEdges(second, adj, atoms).filter(x => x.i !== first);
  if (
    !beyond.every(
      root => (atoms[root.i].el === 'C' || isSulfurAcyl(root.i, second, adj, atoms)) && allowed(root, second)
    )
  )
    return null;
  // P-66.3.3.3: an acyl group on the first nitrogen makes another hydrazide.
  if (roots.some(root => atoms[root.i].el !== 'C' || hasHeteroMultipleBond(root.i, adj, atoms))) return null;
  return {
    item: 'NN',
    atoms: [first, second],
    located:
      edge.o === 1
        ? [
            [first, roots],
            [second, beyond]
          ]
        : [[second, beyond]]
  };
}

/* P-65.3, P-66.1.1.2, P-66.3.1, P-66.4: the acids of sulfur, selenium and tellurium on an atom of a parent
   hydride, their esters, amides and hydrazides, with their analogues: [{element, sulfur (the central
   atom), center (the atom that bears it), kind, role, atoms (with the central one), oxygens (the
   chalcogen atoms), nitrogens and nSubRoots (in the order of N, N′…), ester, charge}]. */
export function perceiveOxoacidGroups(view, { isBearer, inRing, organylBeyond }) {
  const { atoms, adj, heavy } = view,
    groups = [];
  for (const central of heavy) {
    const { el, q } = atoms[central];
    if (!['S', 'Se', 'Te'].includes(el) || q || inRing(central)) continue;
    const edges = heavyEdges(central, adj, atoms),
      doubles = edges.filter(edge => edge.o === 2),
      singles = edges.filter(edge => edge.o === 1);
    if (
      doubles.length < 1 ||
      doubles.length > 2 ||
      singles.length !== 2 ||
      edges.length !== doubles.length + 2
    )
      continue;
    const units = doubles.map(edge =>
      isDoubleChalcogen(edge, view.adj, atoms)
        ? { item: atoms[edge.i].el, atoms: [edge.i], located: [] }
        : nitrogenUnit(edge, central, view, inRing)
    );
    if (units.some(unit => !unit)) continue;
    const readings = singles.flatMap(edge => {
      const [bearer] = singles.filter(other => other !== edge);
      if (!isBearer(bearer.i)) return [];
      const end = acidEnd(edge, central, view, { inRing, organylBeyond });
      return end ? [{ bearer: bearer.i, end }] : [];
    });
    // A sulfur atom between two such groups (R-S-SO2-R) has one reading for each: the carbon atom bears it.
    if (readings.length !== 1) continue;
    const [{ bearer, end }] = readings,
      kind = analogueKindOfPattern(
        el,
        units.map(unit => unit.item),
        end.item
      );
    if (!kind) continue;
    const imino = units.filter(unit => unit.located.length).sort((a, b) => rootCount(b) - rootCount(a)),
      located = [...end.located, ...imino.flatMap(unit => unit.located)],
      members = [...units.flatMap(unit => unit.atoms), ...end.atoms];
    groups.push({
      element: el,
      sulfur: central,
      center: bearer,
      kind,
      role: end.item === 'N' ? 'amide' : end.item === 'NN' ? 'hydrazide' : 'acid',
      atoms: [central, ...members],
      oxygens: members.filter(atom => atoms[atom].el !== 'N'),
      nitrogens: located.map(([nitrogen]) => nitrogen),
      nSubRoots: located.map(([, roots]) => roots.map(root => root.i)),
      ester: end.ester ?? null,
      charge: end.charge ?? 0
    });
  }
  return groups;
}
const rootCount = unit => unit.located.reduce((sum, [, roots]) => sum + roots.length, 0);
/* What is in place of the -OH of an acid group: {item (as the end of a pattern of suffix-analogues.js), atoms,
   located, ester: {oxygen (the atom that bears the organyl group), root}, charge}, or null. */
export function acidEnd(edge, center, view, { inRing, organylBeyond }) {
  const { atoms, adj } = view,
    { el, q } = atoms[edge.i];
  if (edge.o !== 1) return null;
  if (el === 'N') return nitrogenUnit(edge, center, view, inRing);
  if (!CHALCOGENS.includes(el)) return null;
  const beyondOf = (atom, from) => heavyEdges(atom, adj, atoms).filter(other => other.i !== from),
    [beyond, ...others] = beyondOf(edge.i, center);
  // The sulfur atom of a sulfinyl or sulfonyl group: ácido 1-iminoetano-1-sulfônico.
  if (others.length) return null;
  if (!beyond)
    // P-72.2.2.2.1: the anion of an acid (charge −1).
    return !q || (q === -1 && el === 'O') ? { item: el, atoms: [edge.i], located: [], charge: q || 0 } : null;
  // P-65.1.5.3, P-65.3.1.2: a peroxy acid, or its ester.
  const isPeroxy =
      CHALCOGENS.includes(atoms[beyond.i].el) &&
      beyond.o === 1 &&
      !atoms[beyond.i].q &&
      !q &&
      !inRing(edge.i),
    group = isPeroxy
      ? { item: el + '-' + atoms[beyond.i].el, atoms: [edge.i, beyond.i], located: [] }
      : { item: el, atoms: [edge.i], located: [] };
  if (isPeroxy && !beyondOf(beyond.i, edge.i).length) return { ...group, charge: 0 };
  const root = isPeroxy ? organylBeyond(beyond, edge.i) : organylBeyond(edge, center);
  return root === null ? null : { ...group, ester: { oxygen: group.atoms.at(-1), root } };
}
