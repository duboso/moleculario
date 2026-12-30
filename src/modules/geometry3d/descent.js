// Descida até o mínimo de uma função de muitas variáveis, pelo método L-BFGS (Liu e Nocedal, Math. Program. 45, 503,
// 1989): a direção de cada passo vem do gradiente e do que os últimos passos mostraram da curvatura. Todas as
// variáveis andam juntas.
import { DESCENT } from './parameters.js';

function dot(a, b) {
  let sum = 0;
  for (let i = 0; i < a.length; i++) sum += a[i] * b[i];
  return sum;
}
const largest = v => v.reduce((max, value) => Math.max(max, Math.abs(value)), 0);

// A direção de descida a partir do gradiente G e dos passos lembrados.
function direction(G, steps) {
  const D = Float64Array.from(G),
    shares = [];
  for (let k = steps.length - 1; k >= 0; k--) {
    const { move, change, product } = steps[k];
    shares[k] = dot(move, D) / product;
    for (let i = 0; i < D.length; i++) D[i] -= shares[k] * change[i];
  }
  const last = steps.at(-1),
    scale = last ? last.product / dot(last.change, last.change) : DESCENT.firstStep;
  for (let i = 0; i < D.length; i++) D[i] *= -scale;
  steps.forEach(({ move, change, product }, k) => {
    const share = shares[k] + dot(change, D) / product;
    for (let i = 0; i < D.length; i++) D[i] -= share * move[i];
  });
  return D;
}

// Leva P, no lugar, ao mínimo de `evaluate(P, G)`, que devolve o valor e escreve o gradiente em G. `pause()` é chamada a cada
// passo; se ela devolver false, a descida para onde está. Devolve o valor alcançado.
export async function descend(P, evaluate, pause) {
  const steps = [],
    trial = new Float64Array(P.length);
  let G = new Float64Array(P.length),
    trialG = new Float64Array(P.length),
    value = evaluate(P, G);
  for (let count = 0; count < DESCENT.maxSteps && largest(G) > DESCENT.tolerance; count++) {
    if (!(await pause())) break;
    let D = direction(G, steps),
      slope = dot(D, G);
    if (slope >= 0) {
      steps.length = 0;
      D = direction(G, steps);
      slope = dot(D, G);
    }
    // O passo inteiro, limitado a `maxMove`, ou o primeiro dos seus encurtamentos que faz o valor cair o bastante.
    let length = Math.min(1, DESCENT.maxMove / largest(D)),
      next = Infinity;
    for (let tries = 0; tries < DESCENT.maxShortenings; tries++, length /= 2) {
      for (let i = 0; i < P.length; i++) trial[i] = P[i] + length * D[i];
      next = evaluate(trial, trialG);
      if (next <= value + DESCENT.sufficient * length * slope) break;
      next = Infinity;
    }
    if (next === Infinity) {
      // Nem um passo mínimo serve: a memória dos passos não vale mais aqui, ou P já está no mínimo.
      if (!steps.length) break;
      steps.length = 0;
      continue;
    }
    const move = trial.map((v, i) => v - P[i]),
      change = trialG.map((v, i) => v - G[i]),
      product = dot(move, change);
    if (product > 1e-12) {
      steps.push({ move, change, product });
      if (steps.length > DESCENT.memory) steps.shift();
    }
    P.set(trial);
    [G, trialG] = [trialG, G];
    value = next;
  }
  return value;
}
