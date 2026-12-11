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
export function compareNumberingKeys(a, b) {
  for (let i = 0; i < Math.max(a.length, b.length); i++) {
    const d = compareLocantLists(a[i] ?? [], b[i] ?? []);
    if (d) return d;
  }
  return 0;
}
