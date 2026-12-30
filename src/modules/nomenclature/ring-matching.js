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
/* One perfect matching of `nodes`, as pairs, or null when there is none. */
export function perfectMatching(nodes, neighbors) {
  const list = [...nodes],
    inside = new Set(list),
    partner = new Map();
  function search(k) {
    while (k < list.length && partner.has(list[k])) k++;
    if (k >= list.length) return true;
    const node = list[k];
    for (const other of neighbors(node))
      if (inside.has(other) && other !== node && !partner.has(other)) {
        partner.set(node, other);
        partner.set(other, node);
        if (search(k + 1)) return true;
        partner.delete(node);
        partner.delete(other);
      }
    return false;
  }
  if (!search(0)) return null;
  return list
    .filter(node => list.indexOf(partner.get(node)) > list.indexOf(node))
    .map(node => [node, partner.get(node)]);
}
/* Whether some perfect matching of `nodes` contains the pair (a, b), and whether some does not:
   {with, without}. A ring bond in some Kekulé structures but not in all is alternating. */
export function pairInPerfectMatchings(nodes, neighbors, a, b) {
  const rest = new Set(nodes);
  rest.delete(a);
  rest.delete(b);
  const withPair = Boolean(perfectMatching(rest, neighbors)),
    withoutPair = Boolean(
      perfectMatching(nodes, node =>
        neighbors(node).filter(other => !((node === a && other === b) || (node === b && other === a)))
      )
    );
  return { with: withPair, without: withoutPair };
}
/* Another Kekulé structure of a ring system: the bond orders (as orderOf(a, b)) of a perfect
   matching of its atoms with a ring double bond that uses only the bonds `allowed(a, b)` admits,
   or null when there is none or a ring bond is neither single nor double. The atoms with and
   without a double bond are those of the structure, so the result is the same molecule. */
export function kekuleOrders(atoms, neighbors, orderOf, allowed) {
  const unsaturated = [];
  for (const atom of atoms) {
    const orders = neighbors(atom).map(other => orderOf(atom, other));
    if (orders.some(order => order !== 1 && order !== 2)) return null;
    if (orders.includes(2)) unsaturated.push(atom);
  }
  const matching = perfectMatching(unsaturated, atom =>
    neighbors(atom).filter(other => allowed(atom, other))
  );
  if (!matching) return null;
  const doubles = new Set(matching.flatMap(([a, b]) => [a + ',' + b, b + ',' + a]));
  return (a, b) => (doubles.has(a + ',' + b) ? 2 : 1);
}
