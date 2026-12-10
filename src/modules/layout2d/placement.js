// Escolha entre posições alternativas de um ou mais átomos: vence a que menos
// aumenta a energia do desenho (energy.js), somada à penalidade da opção.
import { evaluateEnergy } from './energy.js';

// options: [{ entries: [[átomo, ponto], …], penalty }]. Fixa a opção vencedora.
export function commitCheapest(drawing, options) {
  const { p } = drawing;
  let winner = null,
    minimum = Infinity;
  for (const { entries, penalty = 0 } of options) {
    for (const [i, q] of entries) p[i] = q;
    const score = evaluateEnergy(drawing.energy, p, new Set(entries.map(([i]) => i))) + penalty;
    for (const [i] of entries) p[i] = null;
    if (score < minimum - 1e-9) {
      minimum = score;
      winner = entries;
    }
  }
  for (const [i, q] of winner) p[i] = q;
}
