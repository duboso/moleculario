/* Functions of a text that are asked for the same texts again and again: the readers try each piece of a
   name in many ways. A leaf module. */

const MOST_TEXTS = 20_000;
/* `read` with its results kept by text, all let go together when they are too many. Only for a function
   whose result depends on nothing but the text, and on the functions `tools` it reads with, and is never changed
   by who receives it; what it throws is not kept. The results are those of the last tools given. */
export function rememberByText(read) {
  const known = new Map();
  let knownWith = [];
  return (text, ...tools) => {
    if (tools.some((tool, k) => tool !== knownWith[k])) {
      known.clear();
      knownWith = tools;
    }
    const found = known.get(text);
    if (found !== undefined || known.has(text)) return found;
    const result = read(text, ...tools);
    if (known.size >= MOST_TEXTS) known.clear();
    known.set(text, result);
    return result;
  };
}
