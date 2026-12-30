// Os dois modos do otimizador da geometria 3D.
//
// Modo rápido: número fixo de iterações, com ruído decrescente no início para sair de arranjos ruins do desenho. A cada uma,
// cada vínculo de distância e cada par em repulsão corrige as duas posições (método de Gauss-Seidel), seguido das projeções
// (coplanaridade, quiralidade, eixos lineares, anéis planos) e, de tempos em tempos, da reorientação dos rotores. Chega perto do
// arranjo final, mas onde os vínculos brigam entre si o resultado depende da ordem em que são corrigidos.
//
// Relaxação: a partir de uma geometria pronta, desce até o mínimo de uma energia em que todos os vínculos contam ao mesmo tempo
// (energy.js, descent.js). O resultado não depende da ordem dos átomos, e uma molécula simétrica fica simétrica.
import { packPairs } from './constraints.js';
import { descend } from './descent.js';
import { createEnergy } from './energy.js';
import {
  FAST,
  LOCAL_PLANARITY,
  PROJECTION,
  RELAX,
  REPULSION,
  ROTORS,
  STEREO,
  YIELD_INTERVAL
} from './parameters.js';
import { localPlanarityPush, projectLinearAxes, projectPlanarRings, stereoPush } from './projections.js';
import { orientRotor, torsionsOf } from './rotors.js';

// Corrige a distância do par `c` em direção à do vínculo: cada lado anda a fração `share` do erro, vezes a rigidez. Um par
// coincidente ganha uma direção aleatória. Com `onlyIfCloser`, só se o par estiver mais perto que ela. Devolve quanto cada
// lado andou.
function correctDistance(P, { first, second, target, stiffness }, c, share, random, onlyIfCloser) {
  const i3 = first[c],
    j3 = second[c];
  let dx = P[j3] - P[i3],
    dy = P[j3 + 1] - P[i3 + 1],
    dz = P[j3 + 2] - P[i3 + 2],
    d = Math.sqrt(dx * dx + dy * dy + dz * dz);
  if (onlyIfCloser && d >= target[c]) return 0;
  if (d < 1e-6) {
    dx = random() - 0.5;
    dy = random() - 0.5;
    dz = random() - 0.5;
    d = Math.sqrt(dx * dx + dy * dy + dz * dz) || 1;
  }
  const f = ((d - target[c]) / d) * share * stiffness[c];
  P[i3] += dx * f;
  P[i3 + 1] += dy * f;
  P[i3 + 2] += dz * f;
  P[j3] -= dx * f;
  P[j3 + 1] -= dy * f;
  P[j3 + 2] -= dz * f;
  return Math.abs(d * f);
}
function correctDistances(P, pairs, share, random, onlyIfCloser) {
  for (let c = 0; c < pairs.count; c++) correctDistance(P, pairs, c, share, random, onlyIfCloser);
}

// Repulsão: quase todos os pares estão longe demais para se tocar. A lista `near` guarda os que estão a menos da distância
// mínima mais NEIGHBOR_SKIN, e vale enquanto nenhum átomo tiver andado mais que metade dessa margem desde que foi feita;
// se um passar disso no meio da passada, o resto dela confere todos os pares. O resultado é o mesmo de conferir todos.
const NEIGHBOR_SKIN = 0.8;
export function createRepulsion(list, N) {
  const pairs = packPairs(list.map(({ i, j, d }) => ({ i, j, d }))),
    near = new Int32Array(pairs.count),
    reference = new Float64Array(3 * N),
    // Quanto cada átomo ainda pode andar.
    slack = new Float64Array(N);
  let nearCount = -1;
  function listNear(P) {
    const { count, first, second, target } = pairs;
    reference.set(P);
    slack.fill(NEIGHBOR_SKIN / 2);
    nearCount = 0;
    for (let c = 0; c < count; c++) {
      const i3 = first[c],
        j3 = second[c],
        dx = P[j3] - P[i3],
        dy = P[j3 + 1] - P[i3 + 1],
        dz = P[j3 + 2] - P[i3 + 2],
        reach = target[c] + NEIGHBOR_SKIN;
      if (dx * dx + dy * dy + dz * dz < reach * reach) near[nearCount++] = c;
    }
  }
  /* A folga que resta a cada átomo; false se algum já gastou mais da metade dela. */
  function measureSlack(P) {
    let enough = true;
    for (let i = 0; i < N; i++) {
      const dx = P[3 * i] - reference[3 * i],
        dy = P[3 * i + 1] - reference[3 * i + 1],
        dz = P[3 * i + 2] - reference[3 * i + 2];
      slack[i] = NEIGHBOR_SKIN / 2 - Math.sqrt(dx * dx + dy * dy + dz * dz);
      if (slack[i] < NEIGHBOR_SKIN / 4) enough = false;
    }
    return enough;
  }
  return (P, random) => {
    if (nearCount < 0 || !measureSlack(P)) listNear(P);
    for (let k = 0; k < nearCount; k++) {
      const c = near[k],
        moved = correctDistance(P, pairs, c, REPULSION.strength, random, true);
      if (!moved) continue;
      const i = pairs.first[c] / 3,
        j = pairs.second[c] / 3;
      slack[i] -= moved;
      slack[j] -= moved;
      if (slack[i] > 1e-9 && slack[j] > 1e-9) continue;
      for (let rest = c + 1; rest < pairs.count; rest++)
        correctDistance(P, pairs, rest, REPULSION.strength, random, true);
      nearCount = -1;
      return;
    }
  };
}

// Uma iteração completa do otimizador. `distances`, `lowerBounds` e `repel`: os vínculos de distância, compactados.
function iterate(P, problem, { distances, lowerBounds, repel }, random) {
  const { localPlanarity, stereo, linearAxes, planarRings } = problem;
  correctDistances(P, distances, 0.5, random, false);
  correctDistances(P, lowerBounds, 0.5, random, true);
  repel(P, random);
  for (const constraint of localPlanarity) localPlanarityPush(P, constraint);
  for (const s of stereo) stereoPush(P, s);
  projectLinearAxes(P, linearAxes, PROJECTION.linear);
  projectPlanarRings(P, planarRings, PROJECTION.planarRing);
}

// Põe cada rotor no seu melhor ângulo; devolve a maior rotação feita.
const orientRotors = (P, rotors) => rotors.reduce((turn, rotor) => Math.max(turn, orientRotor(P, rotor)), 0);

// Centros quirais em anéis fundidos podem competir com os vínculos de distância: os
// comprimentos e os volumes assinados são assentados juntos até estabilizar.
function settleStereo(P, problem) {
  const { distances, localPlanarity, stereo, linearAxes, planarRings } = problem;
  if (!stereo.length) return;
  for (let pass = 0; pass < STEREO.settle.passes; pass++) {
    for (const c of distances) {
      const i3 = 3 * c.i,
        j3 = 3 * c.j;
      const dx = P[j3] - P[i3],
        dy = P[j3 + 1] - P[i3 + 1],
        dz = P[j3 + 2] - P[i3 + 2],
        d = Math.sqrt(dx * dx + dy * dy + dz * dz) || 1;
      const f = ((d - c.d) / d) * 0.5 * c.k;
      P[i3] += dx * f;
      P[i3 + 1] += dy * f;
      P[i3 + 2] += dz * f;
      P[j3] -= dx * f;
      P[j3 + 1] -= dy * f;
      P[j3 + 2] -= dz * f;
    }
    for (const constraint of localPlanarity)
      localPlanarityPush(P, constraint, LOCAL_PLANARITY.rate, LOCAL_PLANARITY.maxStep);
    projectLinearAxes(P, linearAxes, PROJECTION.linear);
    projectPlanarRings(P, planarRings, PROJECTION.planarRing);
    let settled = true;
    for (const s of stereo) if (!stereoPush(P, s, STEREO.settle.rate, STEREO.settle.maxStep)) settled = false;
    if (settled) break;
  }
}

// Deixa o laço de eventos atender o que chegou. Uma mensagem para si mesmo volta logo; um setTimeout repetido espera pelo
// menos 4 ms no navegador.
const yieldToEvents = () =>
  new Promise(resolve => {
    const { port1, port2 } = new MessageChannel();
    port1.onmessage = () => {
      port1.close();
      resolve();
    };
    port2.postMessage(null);
  });
// Devolve o controle ao laço de eventos quando passa de YIELD_INTERVAL sem fazer isso.
function createBreather() {
  let last = performance.now();
  return async () => {
    if (performance.now() - last < YIELD_INTERVAL) return;
    await yieldToEvents();
    last = performance.now();
  };
}

// Modo rápido, em P no lugar. Devolve false se a tarefa foi cancelada.
export async function arrange(P, problem, random, isCancelled) {
  const { N, rotors } = problem,
    pairs = {
      distances: packPairs(problem.distances),
      lowerBounds: packPairs(problem.lowerBounds),
      repel: createRepulsion(problem.repulsion, N)
    },
    iterations = Math.round(Math.max(FAST.minIterations, Math.min(FAST.maxIterations, FAST.workPerAtom / N))),
    noisyIterations = iterations * FAST.noiseFraction,
    breathe = createBreather();
  for (let it = 0; it < iterations; it++) {
    if (isCancelled()) return false;
    const noise = it < noisyIterations ? FAST.noise * (1 - it / noisyIterations) : 0;
    if (noise) for (let k = 0; k < P.length; k++) P[k] += (random() - 0.5) * noise;
    iterate(P, problem, pairs, random);
    if (it % ROTORS.interval === ROTORS.interval - 1) orientRotors(P, rotors);
    await breathe();
  }
  if (isCancelled()) return false;
  settleStereo(P, problem);
  projectLinearAxes(P, problem.linearAxes, 1);
  projectPlanarRings(P, problem.planarRings, 1);
  orientRotors(P, rotors);
  return true;
}

// Relaxação, em P no lugar, até o instante `deadline`. `onPreview(P)` recebe geometrias intermediárias. Devolve a energia do
// mínimo, ou null se a tarefa foi cancelada.
export async function relaxFrom(P, problem, { deadline, isCancelled, onPreview }) {
  const { rotors } = problem,
    withRotors = createEnergy(problem),
    breathe = createBreather(),
    isLate = () => performance.now() > deadline;
  let lastPreview = performance.now(),
    best = Infinity,
    bestP = P;
  const pause = async () => {
    await breathe();
    if (isCancelled() || isLate()) return false;
    if (onPreview && performance.now() - lastPreview >= RELAX.previewInterval) {
      onPreview(P);
      lastPreview = performance.now();
    }
    return true;
  };
  orientRotors(P, rotors);
  for (let round = 0; round < RELAX.maxRounds; round++) {
    const energy = await descend(P, withRotors(torsionsOf(P, rotors)), pause);
    if (isCancelled()) return null;
    if (energy < best) {
      best = energy;
      bestP = P.slice();
    }
    // Outra volta só se algum rotor preferir agora um ângulo diferente do que tinha na descida.
    if (isLate() || !(orientRotors(P, rotors) > RELAX.settledTurn)) break;
  }
  P.set(bestP);
  return best;
}
