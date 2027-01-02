import { HALIDE_WORDS, halideGroup } from './acyl-halide-groups.js';
import { hasHeteroMultipleBond, heavyEdges } from './perception.js';
import { PEROXY_PAIRS, isLetteredPair, peroxyInfix } from './peroxy-groups.js';
import { REPLACEMENT_CHALCOGENS } from './replacement-chalcogens.js';
/* The replacement prefix of a pair of chalcogen atoms: peroxi, ditioperoxi, tioperoxi. */
const pairPrefix = pair => peroxyInfix(pair).replace(/o$/, 'i');
/* P-65.2.3: the skeletons of the polycarbonic acids and their derivatives (polycarbonic-acids.js gives
   their names), and the groups that may take the place of each oxygen atom. The links between two carbon
   atoms, with the functional replacement prefix of each: */
export const LINKS = Object.freeze({
  O: { atoms: ['O'], prefix: null },
  S: { atoms: ['S'], prefix: 'tio' },
  Se: { atoms: ['Se'], prefix: 'seleno' },
  Te: { atoms: ['Te'], prefix: 'teluro' },
  N: { atoms: ['N'], prefix: 'imido' },
  // No name here tells in which order two unlike atoms are.
  ...Object.fromEntries(
    PEROXY_PAIRS.filter(pair => !isLetteredPair(pair)).map(pair => [
      pair,
      { atoms: pair.split('-'), prefix: pairPrefix(pair) }
    ])
  )
});
/* The prefix of what bears the hydrogen atom of an acid group: -SH, -O-OH; null for -OH. */
export const HYDROXYL_PREFIXES = Object.freeze({
  O: null,
  ...Object.fromEntries(
    Object.entries(REPLACEMENT_CHALCOGENS).map(([element, { infix }]) => [element, infix])
  ),
  ...Object.fromEntries(PEROXY_PAIRS.map(pair => [pair, pairPrefix(pair)]))
});
export const DOUBLES = Object.freeze({
  O: null,
  S: 'tio',
  Se: 'seleno',
  Te: 'teluro',
  N: 'imido',
  NN: 'hidrazono'
});
/* The end groups: their prefix on an acid, and the word of the class that has two of them. */
export const CLASS_WORDS = Object.freeze({ amide: 'amida', hydrazide: 'hidrazida', ...HALIDE_WORDS });
export const END_PREFIXES = Object.freeze({
  amide: 'amido',
  hydrazide: 'hidrazido',
  F: 'fluoro',
  Cl: 'cloro',
  Br: 'bromo',
  I: 'iodo',
  azide: 'azido',
  isocyanate: 'isocianato'
});
/* P-66.1.6.1.1.4, P-66.4.1.2.1.3: two carbon atoms with a nitrogen atom between them that are named from
   carbamic acid or urea: ácido carbamoilcarbâmico, N-carbamimidoilureia. */
function isUreaDerivative({ carbons, links, ends }) {
  if (carbons.length !== 2 || links[0].kind !== 'N') return false;
  const kinds = ends.map(end => end?.kind),
    doubles = carbons.map(({ double }) => double.kind);
  if (!kinds.includes('amide')) return false;
  return kinds.every(kind => kind === 'amide')
    ? doubles.includes('O') && doubles.includes('N')
    : kinds.includes('hydroxy') && doubles.every(kind => kind === 'O');
}
/* The chains of carbonic carbon atoms of a structure, each {carbons: [{atom, double}], links: [{kind,
   atoms}], ends: [group, group]}: every one with at least two carbon atoms. An end is {kind: 'hydroxy',
   'amide', 'hydrazide' or a halide, atoms, key (an element or a pair, as in peroxy-groups.js), root}. */
export function perceivePolycarbonicChains(view, cyclicAtoms) {
  const { atoms, adj, heavy } = view,
    around = atom => heavyEdges(atom, adj, atoms),
    sides = new Map();
  for (const atom of heavy) {
    if (atoms[atom].el !== 'C' || atoms[atom].q || cyclicAtoms.has(atom)) continue;
    const edges = around(atom),
      double = edges.filter(edge => edge.o === 2),
      single = edges.filter(edge => edge.o === 1);
    if (double.length !== 1 || single.length !== 2 || !doubleOf(double[0].i, atom)) continue;
    if (single.some(edge => atoms[edge.i].el === 'C' && !halideGroup(edge.i, atom, adj, atoms))) continue;
    if (edges.some(edge => cyclicAtoms.has(edge.i))) continue;
    sides.set(atom, { double: doubleOf(double[0].i, atom), single: single.map(edge => edge.i) });
  }
  function doubleOf(i, from) {
    const { el, q } = atoms[i],
      beyond = around(i).filter(edge => edge.i !== from);
    if (q || beyond.some(edge => edge.o !== 1)) return null;
    if (el === 'N' && beyond.length === 1 && atoms[beyond[0].i].el === 'N') {
      const last = around(beyond[0].i);
      return last.length === 1 && !atoms[beyond[0].i].q
        ? { kind: 'NN', atoms: [i, beyond[0].i], roots: [] }
        : null;
    }
    if (el === 'N' && beyond.every(edge => atoms[edge.i].el === 'C'))
      return { kind: 'N', atoms: [i], roots: beyond.map(edge => edge.i) };
    return el in DOUBLES && el !== 'N' && !beyond.length ? { kind: el, atoms: [i], roots: [] } : null;
  }
  // The link from a carbon atom through `start`: {kind, atoms, roots, to}, or null.
  function linkFrom(from, start) {
    for (const [kind, { atoms: elements }] of Object.entries(LINKS)) {
      const path = [];
      let previous = from,
        current = start;
      for (const element of elements) {
        if (
          current === undefined ||
          atoms[current].el !== element ||
          atoms[current].q ||
          cyclicAtoms.has(current)
        )
          break;
        const next = around(current).filter(edge => edge.i !== previous);
        if (next.some(edge => edge.o !== 1)) break;
        path.push(current);
        const onward = next.filter(edge => sides.has(edge.i) || elements.length > path.length);
        if (kind !== 'N' && next.length !== 1) break;
        [previous, current] = [current, (onward[0] ?? {}).i];
      }
      if (path.length !== elements.length || !sides.has(current) || current === from) continue;
      const roots = around(path[0])
        .map(edge => edge.i)
        .filter(i => i !== from && i !== current && !path.includes(i));
      if (kind === 'N' && roots.some(root => sides.has(root) || atoms[root].el !== 'C')) continue;
      return { kind, atoms: path, roots, to: current };
    }
    return null;
  }
  const linksOf = atom =>
      sides
        .get(atom)
        .single.map(start => linkFrom(atom, start))
        .filter(Boolean),
    chains = [],
    used = new Set();
  for (const start of sides.keys()) {
    if (used.has(start) || linksOf(start).length !== 1) continue;
    const carbons = [start],
      links = [];
    for (;;) {
      const next = linksOf(carbons.at(-1)).find(link => !carbons.includes(link.to));
      if (!next) break;
      links.push(next);
      carbons.push(next.to);
    }
    for (const atom of carbons) used.add(atom);
    const inLinks = new Set(links.flatMap(link => link.atoms)),
      ends = [carbons[0], carbons.at(-1)].map(atom => {
        const own = sides.get(atom).single.filter(i => !inLinks.has(i));
        return own.length === 1 ? endOf(own[0], atom) : null;
      });
    const chain = { carbons: carbons.map(atom => ({ atom, double: sides.get(atom).double })), links, ends };
    if (!isUreaDerivative(chain)) chains.push(chain);
  }
  return chains;
  function endOf(start, from) {
    const halide = halideGroup(start, from, adj, atoms);
    if (halide) return { kind: halide.group, atoms: halide.atoms, roots: [] };
    const { el, q } = atoms[start],
      beyond = around(start).filter(edge => edge.i !== from);
    if (q || beyond.some(edge => edge.o !== 1)) return null;
    if (el === 'N') {
      const nitrogen = beyond.filter(edge => atoms[edge.i].el === 'N');
      if (
        nitrogen.length === 1 &&
        beyond.length === 1 &&
        around(nitrogen[0].i).length === 1 &&
        !atoms[nitrogen[0].i].q
      )
        return { kind: 'hydrazide', atoms: [start, nitrogen[0].i], roots: [] };
      return nitrogen.length ? null : { kind: 'amide', atoms: [start], roots: beyond.map(edge => edge.i) };
    }
    if (el !== 'O' && !REPLACEMENT_CHALCOGENS[el]) return null;
    if (beyond.length > 1 || cyclicAtoms.has(start)) return null;
    const second = beyond[0]?.i,
      isPair =
        second !== undefined &&
        (atoms[second].el === 'O' || Boolean(REPLACEMENT_CHALCOGENS[atoms[second].el])) &&
        !atoms[second].q &&
        !cyclicAtoms.has(second),
      [link, ...others] = isPair ? around(second).filter(edge => edge.i !== start) : beyond,
      root = link?.i ?? null;
    if (
      others.length ||
      (root !== null && (link.o !== 1 || atoms[root].el !== 'C' || hasHeteroMultipleBond(root, adj, atoms)))
    )
      return null;
    return {
      kind: 'hydroxy',
      atoms: isPair ? [start, second] : [start],
      key: isPair ? el + '-' + atoms[second].el : el,
      root,
      roots: []
    };
  }
}
/* The class of a chain, by its end groups: 'acid', 'ester', or that of two like groups ('amide',
   'hydrazide', 'halide'); null when it has none of these names. */
export function polycarbonicClass({ ends }) {
  if (ends.some(end => !end)) return null;
  const hydroxy = ends.filter(end => end.kind === 'hydroxy');
  if (hydroxy.length) {
    if (ends.some(end => end.kind !== 'hydroxy' && !END_PREFIXES[end.kind])) return null;
    return hydroxy.some(end => end.root === null) ? 'acid' : 'ester';
  }
  if (ends.every(end => HALIDE_WORDS[end.kind])) return 'halide';
  return ends[0].kind === ends[1].kind ? ends[0].kind : null;
}
