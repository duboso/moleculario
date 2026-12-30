// Descrição dos átomos por extenso, para leitores de tela.
import { EL, elementPlural } from '../modules/elements.js';

/* Uma lista por extenso: "a, b e c". */
export const listed = items => [items.slice(0, -1).join(', '), items.at(-1)].filter(Boolean).join(' e ');

/* Os átomos de uma lista de símbolos por extenso, o carbono primeiro e os outros em ordem alfabética do símbolo, como
   na fórmula: "7 carbonos e 2 oxigênios". */
export function describeAtoms(symbols) {
  const counts = new Map();
  for (const symbol of symbols) counts.set(symbol, (counts.get(symbol) ?? 0) + 1);
  const items = [...counts]
    .sort(([a], [b]) => (b === 'C') - (a === 'C') || (a < b ? -1 : 1))
    .map(([symbol, count]) => `${count} ${count === 1 ? EL[symbol].name : elementPlural(symbol)}`);
  return listed(items);
}
