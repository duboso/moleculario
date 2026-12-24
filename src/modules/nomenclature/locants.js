/* Comparison of locant sets (P-14.3.5, P-14.4): the rule of first point of difference. A leaf
   module: every stage of nomenclature compares locants. */
/* P-14.3.5: two sets of locants are compared term by term in increasing order of numerical value;
   the first point of difference decides. A missing term ranks after any present one. */
export function compareLocantLists(a, b) {
  for (let i = 0; i < Math.max(a.length, b.length); i++) {
    const d = (a[i] ?? Infinity) - (b[i] ?? Infinity);
    if (d) return d;
  }
  return 0;
}
/* A numbering key is the list of the criteria of a rule, in order of precedence, each a locant list
   (or a list of descriptor ranks); the first criterion that differs decides (P-31.1.4). */
/* A numbering key without its last two members, those of the stereodescriptors (numbering.js); a key
   of one member marks a numbering that is not possible. */
export const constitutionKey = key => (key.length > 2 ? key.slice(0, -2) : key);
export function compareNumberingKeys(a, b) {
  for (let i = 0; i < Math.max(a.length, b.length); i++) {
    const d = compareLocantLists(a[i] ?? [], b[i] ?? []);
    if (d) return d;
  }
  return 0;
}
/* The ways to place groups of `counts` items on the positions 0 to size − 1, each as the positions
   of every group, the lowest positions of the first groups first. */
export function placesOf(counts, size) {
  const choose = (free, count) =>
    count === 0
      ? [[]]
      : free.flatMap((at, k) => choose(free.slice(k + 1), count - 1).map(rest => [at, ...rest]));
  const place = (free, [count, ...others]) =>
    count === undefined
      ? [[]]
      : choose(free, count).flatMap(own =>
          place(
            free.filter(at => !own.includes(at)),
            others
          ).map(rest => [own, ...rest])
        );
  return place(
    Array.from({ length: size }, (_, k) => k),
    counts
  );
}
