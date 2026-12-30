import { IUPAC_MAX_STEM_LENGTH, IUPAC_MULTIPLIERS, IUPAC_STEMS, parentBase } from './lexicon.js';
import { compareLocantLists, compareNumberingKeys } from './locants.js';
import { baseElement, lambdaLocants, lambdaMark } from './bonding-numbers.js';
import { HANTZSCH_ELEMENTS, HANTZSCH_PREFIXES, hantzschRank } from './heteromonocycles.js';
import { createIUPACCoverageLedger, iupacCoverageEdgesFromAdj } from './verification.js';
const replaceable = atom => (atom.el === 'C' || hantzschRank(atom.el) >= 0) && !atom.q && !atom.stereo;
/* `doubleKind(a, b)`: the E/Z descriptor of a double bond, or null. */
export function nameSimpleCyclicReplacement(input, atoms, adj, heavy, doubleKind = () => null) {
  if (heavy.length < 3 || heavy.length > IUPAC_MAX_STEM_LENGTH || heavy.some(i => !replaceable(atoms[i])))
    return null;
  const heavySet = new Set(heavy),
    degree = new Map(heavy.map(i => [i, adj[i].filter(edge => heavySet.has(edge.i)).length]));
  if (heavy.some(i => degree.get(i) !== 2)) return null;
  const bonds = iupacCoverageEdgesFromAdj(adj).filter(edge => heavySet.has(edge.a) && heavySet.has(edge.c));
  if (bonds.length !== heavy.length || bonds.some(edge => ![1, 2, 3].includes(edge.o))) return null;
  const hetero = heavy.filter(i => atoms[i].el !== 'C');
  if (!hetero.length) return null;
  // P-22.2.2/P-22.2.4: rings of 3–10 members take retained or Hantzsch–Widman names; skeletal
  // replacement ("a") names apply to larger monocycles only.
  if (heavy.length <= 10) return null;
  const element = i => baseElement(atoms[i].el),
    bestElement = HANTZSCH_ELEMENTS.find(el => hetero.some(i => element(i) === el));
  const starts = hetero.filter(i => element(i) === bestElement),
    candidates = [];
  for (const start of starts)
    for (const first of adj[start].filter(edge => heavySet.has(edge.i))) {
      const path = [start];
      let previous = start,
        current = first.i;
      while (current !== start && path.length < heavy.length) {
        path.push(current);
        const next = adj[current].find(edge => heavySet.has(edge.i) && edge.i !== previous);
        if (!next) break;
        previous = current;
        current = next.i;
      }
      if (path.length === heavy.length && current === start) candidates.push(path);
    }
  if (!candidates.length) return null;
  const ringBond = (a, b) => adj[a].find(edge => edge.i === b);
  function descriptor(path) {
    const byElement = new Map(
      HANTZSCH_ELEMENTS.map(element => [
        element,
        path
          .map((atom, loc) => (baseElement(atoms[atom].el) === element ? loc + 1 : null))
          .filter(Number.isInteger)
      ])
    );
    const heteroLocants = HANTZSCH_ELEMENTS.flatMap(element => byElement.get(element)).sort((a, b) => a - b),
      doubles = [],
      triples = [];
    for (let loc = 0; loc < path.length; loc++) {
      const edge = ringBond(path[loc], path[(loc + 1) % path.length]);
      if (edge?.o === 2) doubles.push(loc + 1);
      else if (edge?.o === 3) triples.push(loc + 1);
    }
    return { byElement, heteroLocants, bonding: lambdaLocants(path.map(i => atoms[i].el)), doubles, triples };
  }
  function compareDescriptors(left, right) {
    let difference = compareLocantLists(left.heteroLocants, right.heteroLocants);
    if (difference) return difference;
    for (const element of HANTZSCH_ELEMENTS) {
      difference = compareLocantLists(left.byElement.get(element), right.byElement.get(element));
      if (difference) return difference;
    }
    // P-22.2.7.2: then the atoms of the highest bonding number.
    difference = compareNumberingKeys(left.bonding, right.bonding);
    if (difference) return difference;
    difference = compareLocantLists(
      [...left.doubles, ...left.triples].sort((a, b) => a - b),
      [...right.doubles, ...right.triples].sort((a, b) => a - b)
    );
    return (
      difference ||
      compareLocantLists(left.doubles, right.doubles) ||
      compareLocantLists(left.triples, right.triples)
    );
  }
  // P-93.5.1.4.1: E/Z of the double bonds in a ring of eight members or more; Z takes the lowest
  // locants (P-31.1.4.3.4).
  const stereoOf = path =>
      descriptor(path).doubles.flatMap(loc => {
        const kind = doubleKind(path[loc - 1], path[loc % path.length]);
        return kind ? [{ loc, kind }] : [];
      }),
    zLocants = path =>
      stereoOf(path)
        .filter(({ kind }) => kind === 'Z')
        .map(({ loc }) => loc);
  candidates.sort(
    (a, b) => compareDescriptors(descriptor(a), descriptor(b)) || compareLocantLists(zLocants(a), zLocants(b))
  );
  const order = candidates[0],
    chosen = descriptor(order),
    stem = IUPAC_STEMS[heavy.length];
  if (
    !stem ||
    HANTZSCH_ELEMENTS.some(
      element =>
        chosen.byElement.get(element).length > 1 && !IUPAC_MULTIPLIERS[chosen.byElement.get(element).length]
    )
  )
    return null;
  const base = parentBase(order.length, true, false, chosen.doubles, chosen.triples);
  if (!base) return null;
  // P-22.2.3.2.1: a single heteroatom has locant 1, omitted when the name cites no other locant
  // (tiaciclododecano, but 1-oxacicloundeca-2,4,6,8,10-pentaeno); so are those of a ring of one
  // element (P-52.1.5.1: dodecassilaciclododecano).
  const mark = loc => lambdaMark(atoms[order[loc - 1]].el),
    citeSingleLocant = /\d/.test(base) || order.some((_, k) => mark(k + 1));
  const parts = HANTZSCH_ELEMENTS.filter(element => chosen.byElement.get(element).length).map(element => {
    const locants = chosen.byElement.get(element),
      multiplier = locants.length > 1 ? IUPAC_MULTIPLIERS[locants.length] : '';
    return (
      ((hetero.length === 1 || locants.length === order.length) && !citeSingleLocant
        ? ''
        : locants.map(loc => loc + mark(loc)).join(',') + '-') +
      multiplier +
      HANTZSCH_PREFIXES[element]
    );
  });
  const allEdges = iupacCoverageEdgesFromAdj(adj),
    coverage = createIUPACCoverageLedger(atoms, allEdges, adj);
  for (const atomIndex of order) if (!coverage.markAtom(atomIndex)) return null;
  for (let k = 0; k < order.length; k++)
    if (!coverage.markBond(order[k], order[(k + 1) % order.length])) return null;
  if (!coverage.complete()) return null;
  const stereo = stereoOf(order);
  return (
    (stereo.length ? '(' + stereo.map(({ loc, kind }) => loc + kind).join(',') + ')-' : '') +
    parts.join('-') +
    base +
    'o'
  );
}
