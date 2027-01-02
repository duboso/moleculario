import { bondingNumberOf } from './bonding-numbers.js';
/* Double bonds of ring systems as matchings of their atoms (P-31.1.4.2.4, P-14.7). A mancude ring
   system has the maximum number of noncumulative double bonds: a maximum matching of its atoms
   able to take a double bond. Every such atom left unmatched carries indicated hydrogen. A leaf
   module: the graphs are given as `neighbors(node)` over a set of nodes (atoms or locants). */

/* Whether a ring atom can take a ring double bond in a neutral mancude system: a carbon atom with
   at most three ring bonds (one with four, as 8a in nafto[1,8a-b]azirina, has none to spare), or a
   nitrogen atom with at most two (a nitrogen atom common to two rings, as in indolizine): one bond
   less than its bonding number, standard or not (P-22.2.7.1: 1λ⁴,3-tiazina). */
export function takesRingDoubleBond(symbol, ringBondCount) {
  return ringBondCount < bondingNumberOf(symbol);
}
/* The size of a maximum matching of `nodes` (exhaustive search with a bound; ring systems are
   small and a perfect or near-perfect matching is found at once). */
export function maximumMatchingSize(nodes, neighbors) {
  const list = [...nodes],
    inside = new Set(list),
    matched = new Set();
  let best = 0;
  (function search(from, size) {
    if (size > best) best = size;
    let k = from;
    while (k < list.length && matched.has(list[k])) k++;
    const free = list.slice(k).filter(node => !matched.has(node)).length;
    if (k >= list.length || size + Math.floor(free / 2) <= best) return;
    const node = list[k];
    matched.add(node);
    for (const other of neighbors(node))
      if (inside.has(other) && !matched.has(other)) {
        matched.add(other);
        search(k + 1, size + 1);
        matched.delete(other);
      }
    // The node left unmatched.
    search(k + 1, size);
    matched.delete(node);
  })(0, 0);
  return best;
}
const ONE_DOUBLE_BOND = () => 1;
/* One perfect matching of `nodes`, as pairs, or null when there is none. A node with contiguous double bonds
   (P-25.7.2) has as many partners as `countOf` gives, all different. */
export function perfectMatching(nodes, neighbors, countOf = ONE_DOUBLE_BOND) {
  let found = null;
  visitPerfectMatchings(nodes, neighbors, countOf, pairs => (found = pairs.slice()));
  return found;
}
/* Every perfect matching of `nodes` (the Kekulé structures of a ring system), or null when they are more than
   `limit`. */
export function kekuleForms(nodes, neighbors, countOf, limit) {
  const forms = [];
  visitPerfectMatchings(nodes, neighbors, countOf, pairs => forms.push(pairs.slice()) > limit);
  return forms.length > limit ? null : forms;
}
/* Calls `visit(pairs)` with each perfect matching of `nodes` until it returns something true. */
function visitPerfectMatchings(nodes, neighbors, countOf, visit) {
  const list = [...nodes],
    left = list.map(node => countOf(node)),
    index = new Map(),
    pairs = [];
  // Each pair takes one from two nodes.
  if (left.reduce((sum, count) => sum + count, 0) % 2) return;
  for (const [k, node] of list.entries()) index.set(node, k);
  // The partners of each node after the first are sought beyond the one before, as their order is of no account.
  (function search(k, from) {
    while (k < list.length && !left[k]) {
      k++;
      from = 0;
    }
    if (k >= list.length) return visit(pairs);
    const others = neighbors(list[k]);
    for (let n = from; n < others.length; n++) {
      const other = index.get(others[n]);
      if (!(other > k) || !left[other]) continue;
      left[k]--;
      left[other]--;
      pairs.push([list[k], list[other]]);
      if (search(k, n + 1)) return true;
      pairs.pop();
      left[k]++;
      left[other]++;
    }
    return false;
  })(0, 0);
}
/* Whether some perfect matching of `nodes` contains the pair (a, b), and whether some does not:
   {with, without}. A ring bond in some Kekulé structures but not in all is alternating. */
export function pairInPerfectMatchings(nodes, neighbors, a, b, countOf = ONE_DOUBLE_BOND) {
  const others = node =>
    neighbors(node).filter(other => !((node === a && other === b) || (node === b && other === a)));
  return {
    with: Boolean(perfectMatching(nodes, others, node => countOf(node) - (node === a || node === b ? 1 : 0))),
    without: Boolean(perfectMatching(nodes, others, countOf))
  };
}
/* Another Kekulé structure of a ring system: the bond orders (as orderOf(a, b)) of a perfect
   matching of its atoms with a ring double bond that uses only the bonds `allowed(a, b)` admits,
   or null when there is none or a ring bond is neither single nor double. Each atom has as many
   double bonds as in the structure, so the result is the same molecule. */
export function kekuleOrders(atoms, neighbors, orderOf, allowed) {
  const doublesAt = new Map();
  for (const atom of atoms) {
    const orders = neighbors(atom).map(other => orderOf(atom, other));
    if (orders.some(order => order !== 1 && order !== 2)) return null;
    if (orders.includes(2)) doublesAt.set(atom, orders.filter(order => order === 2).length);
  }
  const matching = perfectMatching(
    doublesAt.keys(),
    atom => neighbors(atom).filter(other => allowed(atom, other)),
    atom => doublesAt.get(atom)
  );
  if (!matching) return null;
  const doubles = new Set(matching.flatMap(([a, b]) => [a + ',' + b, b + ',' + a]));
  return (a, b) => (doubles.has(a + ',' + b) ? 2 : 1);
}
