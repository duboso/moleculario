/* Every order of some items, the one given first. */
export const permutations = items =>
  items.length < 2
    ? [items]
    : items.flatMap((item, k) =>
        permutations([...items.slice(0, k), ...items.slice(k + 1)]).map(rest => [item, ...rest])
      );
