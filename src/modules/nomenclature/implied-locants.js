/* The locants that the substitution itself implies (P-14.3.4.5, P-14.3.4.6), found from the hydrogen atoms at
   each position, [{loc, count}], and the prefixes there, [{loc, prefix}]. A leaf module: the positions of a chain
   or carbocyclic group are found here, those of a parent compound in locant-omission.js, from its structure. */
/* P-14.3.4.5 for the own prefixes of an alkyl group (pentafluoroethyl, but 2,2,2-trifluoroethyl), its chain of
   `length` carbons with the free valence at `attachment`, or of a phenyl or cycloalkyl group of `size` atoms
   (pentafluorofenil). P-14.3.4.6 is stated for
   parent compounds only (3-chloroprop-1-yn-1-yl). */
export function groupPrefixLocantsImplied(group, sameGroup) {
  return locatedAsImplied(groupHydrogens(group), group.prefixes, sameGroup, false);
}
export function impliedGroupPrefixLocants(group, sameGroup) {
  const positions = groupHydrogens(group),
    locants = impliedLocants(positions, group.prefixes, sameGroup, false);
  if (!locants) return null;
  const located = group.prefixes.map((entry, k) => ({ ...entry, loc: locants[k] }));
  return groupPrefixLocantsImplied({ ...group, prefixes: located }, sameGroup) ? locants : null;
}
const groupHydrogens = group => (group.size ? ringGroupHydrogens(group) : chainGroupHydrogens(group));
/* The same of a carbocyclic group, with its free valence at locant 1. */
function ringGroupHydrogens({ size, aromatic, doubles = [], triples = [], dehydro = [], bond = 1 }) {
  const order = loc => (doubles.includes(loc) ? 2 : triples.includes(loc) ? 3 : 1);
  return Array.from({ length: size }, (_, k) => k + 1)
    .map(loc => ({
      loc,
      count:
        4 -
        (aromatic ? 3 : order(loc) + order(loc === 1 ? size : loc - 1)) -
        (dehydro.includes(loc) ? 1 : 0) -
        (loc === 1 ? bond : 0)
    }))
    .filter(({ count }) => count > 0);
}
/* The hydrogens of a carbon chain group with one free valence, a single bond or a double one
   (`bond`), [{loc, count}]. */
function chainGroupHydrogens({ length, attachment, doubles = [], triples = [], bond = 1 }) {
  const order = loc => (doubles.includes(loc) ? 2 : triples.includes(loc) ? 3 : 1),
    positions = [];
  for (let loc = 1; loc <= length; loc++) {
    const bonded =
      (loc > 1 ? order(loc - 1) : 0) + (loc < length ? order(loc) : 0) + (loc === attachment ? bond : 0);
    if (bonded < 4) positions.push({ loc, count: 4 - bonded });
  }
  return positions;
}
/* P-14.3.4.6 (with `onePosition`): every prefix at the one position with hydrogen; P-14.3.4.5:
   one prefix, as many at each position as it has hydrogens. */
export function locatedAsImplied(positions, prefixes, sameGroup, onePosition = true) {
  if (!positions?.length || !prefixes.length) return false;
  if (onePosition && positions.length === 1) return prefixes.every(({ loc }) => loc === positions[0].loc);
  if (!prefixes.every(({ prefix }) => sameGroup(prefix, prefixes[0].prefix))) return false;
  return (
    positions.every(({ loc, count }) => prefixes.filter(entry => entry.loc === loc).length === count) &&
    prefixes.every(({ loc }) => positions.some(position => position.loc === loc))
  );
}
export function impliedLocants(positions, prefixes, sameGroup, onePosition = true) {
  if (!positions?.length || !prefixes.length) return null;
  if (onePosition && positions.length === 1) return prefixes.map(() => positions[0].loc);
  if (!prefixes.every(({ prefix }) => sameGroup(prefix, prefixes[0].prefix))) return null;
  const locants = positions.flatMap(({ loc, count }) => Array(count).fill(loc));
  return locants.length === prefixes.length ? locants : null;
}
/* Whether two prefix trees are cited as the same prefix. */
export function samePrefix(a, b) {
  return a === b || a.text === b.text;
}
