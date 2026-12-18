import { implicitH } from '../chemistry.js';
import { IUPAC_MAX_STEM_LENGTH, IUPAC_MULTIPLIERS, IUPAC_STEMS, parentBase } from './lexicon.js';
import { citePrefixGroups } from './name-tree.js';
import { compareLocantLists, compareNumberingKeys } from './locants.js';
import { collectConnectedAtoms } from './perception.js';
import { HANTZSCH_ELEMENTS, HANTZSCH_PREFIXES } from './heteromonocycles.js';
import { describeAlkyl } from './substituents.js';
import { createIUPACCoverageLedger, iupacCoverageEdgesFromAdj } from './verification.js';
export function nameSimpleCyclicReplacement(input, atoms, adj, heavy) {
  if (
    heavy.length < 3 ||
    heavy.length > IUPAC_MAX_STEM_LENGTH ||
    heavy.some(i => !['C', 'N', 'O', 'S'].includes(atoms[i].el) || (atoms[i].q || 0) !== 0 || atoms[i].stereo)
  )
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
  const seniority = { O: 0, S: 1, N: 2 },
    bestElement = hetero.map(i => atoms[i].el).sort((a, b) => seniority[a] - seniority[b])[0];
  const starts = hetero.filter(i => atoms[i].el === bestElement),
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
        path.map((atom, loc) => (atoms[atom].el === element ? loc + 1 : null)).filter(Number.isInteger)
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
    return { byElement, heteroLocants, doubles, triples };
  }
  function compareDescriptors(left, right) {
    let difference = compareLocantLists(left.heteroLocants, right.heteroLocants);
    if (difference) return difference;
    for (const element of HANTZSCH_ELEMENTS) {
      difference = compareLocantLists(left.byElement.get(element), right.byElement.get(element));
      if (difference) return difference;
    }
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
  candidates.sort((a, b) => compareDescriptors(descriptor(a), descriptor(b)));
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
  const base = parentBase(order.length, true, false, chosen.doubles, chosen.triples, true);
  if (!base) return null;
  // P-22.2.3.2.1: a single heteroatom has locant 1, omitted when the name cites no other locant
  // (tiaciclododecano, but 1-oxacicloundeca-2,4,6,8,10-pentaeno).
  const citeSingleLocant = /\d/.test(base);
  const parts = HANTZSCH_ELEMENTS.filter(element => chosen.byElement.get(element).length).map(element => {
    const locants = chosen.byElement.get(element),
      multiplier = locants.length > 1 ? IUPAC_MULTIPLIERS[locants.length] : '';
    return (
      (hetero.length === 1 && !citeSingleLocant ? '' : locants.join(',') + '-') +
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
  return parts.join('-') + base + 'o';
}
/* P-44.3: acyclic parent paths rank by heteroatom count, skeletal length, then O > S > N. */
export function nameSimpleAcyclicReplacement(input, atoms, adj, heavy) {
  if (
    heavy.length > IUPAC_MAX_STEM_LENGTH ||
    heavy.some(i => !['C', 'N', 'O', 'S'].includes(atoms[i].el) || (atoms[i].q || 0) !== 0 || atoms[i].stereo)
  )
    return null;
  const heavySet = new Set(heavy),
    heavyEdges = iupacCoverageEdgesFromAdj(adj).filter(edge => heavySet.has(edge.a) && heavySet.has(edge.c));
  // Blue Book P-51.4.1.1: acyclic skeletal replacement is reserved for chains
  // with at least four heterounits, and none may belong to a characteristic group.
  // This implementation counts isolated skeletal heteroatoms as units and
  // declines adjacent or functionalized heteroatoms it cannot classify safely.
  const heteroAtoms = heavy.filter(atom => atoms[atom].el !== 'C'),
    heteroSet = new Set(heteroAtoms);
  if (
    heteroAtoms.length < 4 ||
    heteroAtoms.some(
      atom =>
        adj[atom].some(
          edge => atoms[edge.i].el === 'H' || !heavySet.has(edge.i) || edge.o !== 1 || heteroSet.has(edge.i)
        ) ||
        implicitH(
          atoms[atom].el,
          atoms[atom].q || 0,
          adj[atom].reduce((sum, edge) => sum + edge.o, 0)
        ) > 0
    )
  )
    return null;
  if (heavyEdges.length !== heavy.length - 1 || heavyEdges.some(edge => ![1, 2, 3].includes(edge.o)))
    return null;
  const degree = new Map(heavy.map(atom => [atom, adj[atom].filter(edge => heavySet.has(edge.i)).length]));
  if (heavy.some(atom => degree.get(atom) > 3)) return null;
  const leaves = heavy.filter(atom => degree.get(atom) === 1);
  if (leaves.length < 2) return null;
  const treePath = (start, end) => {
    const previous = new Map([[start, -1]]),
      todo = [start];
    for (let p = 0; p < todo.length; p++) {
      const atom = todo[p];
      if (atom === end) break;
      for (const edge of adj[atom])
        if (heavySet.has(edge.i) && !previous.has(edge.i)) {
          previous.set(edge.i, atom);
          todo.push(edge.i);
        }
    }
    if (!previous.has(end)) return null;
    const path = [];
    for (let atom = end; atom !== -1; atom = previous.get(atom)) path.push(atom);
    return path.reverse();
  };
  const structuralScore = path => {
    const counts = { O: 0, S: 0, N: 0 };
    for (const atom of path) if (atoms[atom].el !== 'C') counts[atoms[atom].el]++;
    const multiple = [],
      doubles = [];
    for (let p = 0; p < path.length - 1; p++) {
      const edge = adj[path[p]].find(item => item.i === path[p + 1]);
      if (edge?.o > 1) {
        multiple.push(edge.o);
        if (edge.o < 2.75) doubles.push(edge.o);
      }
    }
    return [
      -counts.O - counts.S - counts.N,
      -path.length,
      -counts.O,
      -counts.S,
      -counts.N,
      -multiple.length,
      -doubles.length
    ];
  };
  const candidates = [];
  for (let i = 0; i < leaves.length; i++)
    for (let j = i + 1; j < leaves.length; j++) {
      if (atoms[leaves[i]].el !== 'C' || atoms[leaves[j]].el !== 'C') continue;
      const path = treePath(leaves[i], leaves[j]);
      if (!path || !path.some(atom => atoms[atom].el !== 'C')) continue;
      const parentSet = new Set(path),
        doubles = [],
        triples = [],
        groups = new Map(),
        coverage = createIUPACCoverageLedger(atoms, iupacCoverageEdgesFromAdj(adj), adj),
        accounted = new Set(path);
      let valid = true;
      for (const atom of path) if (!coverage.markAtom(atom)) valid = false;
      for (let p = 0; p < path.length - 1; p++) {
        const edge = adj[path[p]].find(item => item.i === path[p + 1]);
        if (!edge || !coverage.markBond(path[p], path[p + 1])) valid = false;
        if (edge?.o === 2) doubles.push(p + 1);
        else if (edge?.o === 3) triples.push(p + 1);
      }
      for (let loc = 0; loc < path.length && valid; loc++)
        for (const edge of adj[path[loc]])
          if (!parentSet.has(edge.i) && atoms[edge.i].el !== 'H') {
            if (atoms[path[loc]].el !== 'C' || atoms[edge.i].el !== 'C' || edge.o !== 1) {
              valid = false;
              break;
            }
            const label = describeAlkyl(edge.i, parentSet, adj, atoms);
            if (!label) {
              valid = false;
              break;
            }
            if (!groups.has(label)) groups.set(label, []);
            groups.get(label).push(loc + 1);
            const fragment = new Set(collectConnectedAtoms(edge.i, parentSet, adj, atoms));
            if (!coverage.markAttachedFragment(fragment, parentSet, path[loc], edge.i)) {
              valid = false;
              break;
            }
            for (const atom of fragment) accounted.add(atom);
          }
      if (!valid || heavy.some(atom => !accounted.has(atom)) || !coverage.complete()) continue;
      const reverse = path.slice().reverse();
      const numbering = order => {
        const byElement = new Map(
          HANTZSCH_ELEMENTS.map(element => [
            element,
            order.map((atom, loc) => (atoms[atom].el === element ? loc + 1 : null)).filter(Number.isInteger)
          ])
        );
        const heteroLocants = HANTZSCH_ELEMENTS.flatMap(element => byElement.get(element)).sort(
            (a, b) => a - b
          ),
          perElement = HANTZSCH_ELEMENTS.flatMap(element => byElement.get(element));
        const unsaturation = [],
          doubleLocants = [];
        for (let loc = 0; loc < order.length - 1; loc++) {
          const edge = adj[order[loc]].find(item => item.i === order[loc + 1]);
          if (edge?.o > 1) {
            unsaturation.push(loc + 1);
            if (edge.o < 2.75) doubleLocants.push(loc + 1);
          }
        }
        const orientedGroups = new Map(
          [...groups].map(([name, locants]) => [
            name,
            locants.map(loc => (order === path ? loc : path.length + 1 - loc))
          ])
        );
        const substituents = [...orientedGroups.values()].flat().sort((a, b) => a - b);
        return {
          order,
          byElement,
          groups: orientedGroups,
          score: [heteroLocants, perElement, unsaturation, doubleLocants, substituents]
        };
      };
      const forward = numbering(path),
        backward = numbering(reverse),
        chosen = compareNumberingKeys(forward.score, backward.score) <= 0 ? forward : backward;
      candidates.push({
        order: chosen.order,
        byElement: chosen.byElement,
        score: chosen.score,
        structural: structuralScore(path),
        groups: chosen.groups,
        doubles:
          chosen.order === path ? doubles : doubles.map(loc => path.length - 1 - loc).sort((a, b) => a - b),
        triples:
          chosen.order === path ? triples : triples.map(loc => path.length - 1 - loc).sort((a, b) => a - b)
      });
    }
  if (!candidates.length) return null;
  candidates.sort(
    (left, right) =>
      compareLocantLists(left.structural, right.structural) || compareNumberingKeys(left.score, right.score)
  );
  const chosen = candidates[0],
    stem = IUPAC_STEMS[chosen.order.length];
  if (!stem) return null;
  const replacement = HANTZSCH_ELEMENTS.filter(element => chosen.byElement.get(element).length).map(
    element => {
      const locants = chosen.byElement.get(element),
        multiplier = locants.length > 1 ? IUPAC_MULTIPLIERS[locants.length] : '';
      if (locants.length > 1 && !multiplier) return null;
      return locants.join(',') + '-' + (multiplier || '') + HANTZSCH_PREFIXES[element];
    }
  );
  if (replacement.some(part => !part)) return null;
  const cited = citePrefixGroups(chosen.groups);
  if (cited === null) return null;
  const substituents = cited ? [cited] : [];
  const base = parentBase(chosen.order.length, false, false, chosen.doubles, chosen.triples);
  if (!base) return null;
  const prefix = [...substituents, ...replacement].join('-');
  return (prefix ? prefix : '') + base + 'o';
}
