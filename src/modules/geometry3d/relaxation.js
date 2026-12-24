// Otimizador por restrições: a cada iteração, cada vínculo de distância e cada par em
// repulsão corrige as duas posições (método de Gauss-Seidel), seguido das projeções
// (coplanaridade, quiralidade, eixos lineares, anéis planos) e, de tempos em tempos,
// da reorientação dos rotores.
//
// Modo rápido: número fixo de iterações, com ruído decrescente no início para sair de
// arranjos ruins do desenho. Relaxação: até convergir (critério em iterações, que não
// depende da velocidade da máquina), com um teto de tempo que só impede o app de
// ficar ocupado por muito tempo; fica a melhor geometria encontrada.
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
import {
  localPlanarityPush,
  localPlanarityVolume,
  projectLinearAxes,
  projectPlanarRings,
  stereoPush,
  stereoVolume
} from './projections.js';
import { orientRotor } from './rotors.js';

// Uma lista de vínculos em vetores compactos: as posições dos dois átomos em P, a distância e a rigidez.
const packPairs = list => ({
  count: list.length,
  first: Int32Array.from(list, c => 3 * c.i),
  second: Int32Array.from(list, c => 3 * c.j),
  target: Float64Array.from(list, c => c.d),
  stiffness: Float64Array.from(list, c => c.k ?? 1)
});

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

// Energia de convergência: resíduos geométricos ponderados (não é energia molecular
// física), normalizados pelo número de termos.
function convergenceEnergy(P, { distances, repulsion, lowerBounds, localPlanarity, stereo }) {
  let energy = 0;
  for (const c of distances) {
    const i3 = 3 * c.i,
      j3 = 3 * c.j,
      dx = P[j3] - P[i3],
      dy = P[j3 + 1] - P[i3 + 1],
      dz = P[j3 + 2] - P[i3 + 2],
      error = Math.hypot(dx, dy, dz) - c.d;
    energy += c.k * error * error;
  }
  for (const r of repulsion) {
    const i3 = 3 * r.i,
      j3 = 3 * r.j,
      dx = P[j3] - P[i3],
      dy = P[j3 + 1] - P[i3 + 1],
      dz = P[j3 + 2] - P[i3 + 2],
      overlap = Math.max(0, r.d - Math.hypot(dx, dy, dz));
    energy += RELAX.energy.overlap * overlap * overlap;
  }
  for (const b of lowerBounds) {
    const i3 = 3 * b.i,
      j3 = 3 * b.j,
      deficit = Math.max(0, b.d - Math.hypot(P[j3] - P[i3], P[j3 + 1] - P[i3 + 1], P[j3 + 2] - P[i3 + 2]));
    energy += b.k * deficit * deficit;
  }
  for (const constraint of localPlanarity) {
    const normalized =
      localPlanarityVolume(P, constraint) / (constraint.scale * constraint.scale * constraint.scale);
    energy += RELAX.energy.planarity * normalized * normalized;
  }
  for (const s of stereo) {
    const deficit = Math.max(0, s.target - stereoVolume(P, s)) / s.target;
    energy += RELAX.energy.stereo * deficit * deficit;
  }
  return (
    energy /
    Math.max(
      1,
      distances.length +
        lowerBounds.reduce((sum, b) => sum + b.k, 0) +
        repulsion.length * RELAX.energy.overlap +
        stereo.length * RELAX.energy.stereo +
        localPlanarity.length * RELAX.energy.planarity
    )
  );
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

const orientRotors = (P, rotors) => {
  for (const rotor of rotors) orientRotor(P, rotor);
};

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

// Otimiza P no lugar. `onPreview(P, progresso)` recebe geometrias intermediárias da
// relaxação; devolve false se a tarefa foi cancelada.
export async function optimize(P, problem, { relax, random, isCancelled, onPreview }) {
  const { N, rotors } = problem,
    pairs = {
      distances: packPairs(problem.distances),
      lowerBounds: packPairs(problem.lowerBounds),
      repel: createRepulsion(problem.repulsion, N)
    };
  const fastIterations = Math.round(
    Math.max(FAST.minIterations, Math.min(FAST.maxIterations, FAST.workPerAtom / N))
  );
  const noisyIterations = fastIterations * FAST.noiseFraction;
  const start = performance.now();
  let it = 0,
    lastYield = start,
    lastPreview = start,
    lastImprovement = 0,
    converged = false;
  let bestEnergy = relax ? convergenceEnergy(P, problem) : Infinity,
    bestP = relax ? new Float64Array(P) : null;
  while (
    !isCancelled() &&
    (relax ? performance.now() - start < RELAX.maxDuration && !converged : it < fastIterations)
  ) {
    const noise = !relax && it < noisyIterations ? FAST.noise * (1 - it / noisyIterations) : 0;
    if (noise)
      for (let i = 0; i < N; i++) {
        const k = 3 * i;
        P[k] += (random() - 0.5) * noise;
        P[k + 1] += (random() - 0.5) * noise;
        P[k + 2] += (random() - 0.5) * noise;
      }
    iterate(P, problem, pairs, random);
    if (it % ROTORS.interval === ROTORS.interval - 1) orientRotors(P, rotors);
    it++;
    if (relax && it % RELAX.checkInterval === 0) {
      orientRotors(P, rotors);
      const energy = convergenceEnergy(P, problem),
        meaningfulDrop = Math.max(1e-9, bestEnergy * RELAX.meaningfulDrop);
      if (energy < bestEnergy - meaningfulDrop) {
        bestEnergy = energy;
        bestP = new Float64Array(P);
        lastImprovement = it;
      }
      if (it - lastImprovement >= RELAX.patience) converged = true;
    }
    const now = performance.now();
    if (relax && onPreview && now - lastPreview >= RELAX.previewInterval && !isCancelled()) {
      const Q = new Float64Array(P);
      orientRotors(Q, rotors);
      onPreview(Q, Math.min(100, Math.round(((now - start) / RELAX.maxDuration) * 100)));
      lastPreview = now;
    }
    if (performance.now() - lastYield >= YIELD_INTERVAL) {
      await new Promise(resolve => setTimeout(resolve, 0));
      lastYield = performance.now();
    }
  }
  if (isCancelled()) return false;
  if (relax && bestP) P.set(bestP);
  settleStereo(P, problem);
  projectLinearAxes(P, problem.linearAxes, 1);
  projectPlanarRings(P, problem.planarRings, 1);
  orientRotors(P, rotors);
  return true;
}
