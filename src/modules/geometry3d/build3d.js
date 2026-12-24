// Geometria 3D de uma molécula a partir do desenho 2D (otimizador por restrições).
//
// Etapas: estrutura de partida, com hidrogênios explícitos e profundidade aleatória
// (structure.js); topologia (topology.js); vínculos de distância (constraints.js) e
// rotores (rotors.js); otimização (relaxation.js), com as projeções de projections.js;
// alinhamento ao desenho (frame.js). A ordem em que os vínculos são definidos importa:
// quando dois valem para o mesmo par, fica o último, e alguns só são definidos se o par
// ainda estiver livre.
import {
  addAngleConstraints,
  addConjugationConstraints,
  addCumulenes,
  addPlanarRingConstraints,
  addStereoDoubleConstraints,
  createConstraints,
  hypervalentSpacing,
  repulsionPairs,
  ringStaggering
} from './constraints.js';
import { createAlignment } from './frame.js';
import { idealAngles, idealLengths } from './ideal-geometry.js';
import { CONFIGURATION_ATTEMPTS, DISTORTED_BOND, STIFFNESS } from './parameters.js';
import { configurationErrors, localPlanarityConstraints, stereoConstraints } from './projections.js';
import { optimize } from './relaxation.js';
import { addFlexibleBonds, addRotorContacts, createRotors } from './rotors.js';
import { prepareStructure } from './structure.js';
import {
  findBridges,
  linearChains,
  oppositeAxes,
  pairKey,
  planarRings,
  topologicalDistances
} from './topology.js';

// Comprimento ideal de cada ligação do modelo, com as dos hidrogênios implícitos, na ordem das ligações do resultado.
export function idealBondLengths(model) {
  const structure = prepareStructure(model, null, () => 0.5),
    key = pairKey(structure.N),
    { rings, planar, planarBonds } = planarRings(structure, key);
  return structure.bonds.map(idealLengths(structure, key, rings, planar, planarBonds));
}

// Modelo pronto para a otimização: vínculos, projeções e rotores.
function buildProblem(structure) {
  const { N, bonds } = structure;
  const key = pairKey(N);
  const { rings, planar, planarBonds } = planarRings(structure, key);
  const constraints = createConstraints(key);
  const lengthOf = idealLengths(structure, key, rings, planar, planarBonds);
  for (const b of bonds) constraints.set(b.a, b.b, lengthOf(b), STIFFNESS.bond);
  const angles = idealAngles(structure, rings, planar, constraints.length);
  const bridges = findBridges(structure, key);
  const { linear, axes: linearAxes } = linearChains(structure, key, bridges, constraints.length);
  linearAxes.push(...oppositeAxes(structure, key, bridges, constraints.length));
  const { rotors, addRotor } = createRotors(structure, key, bridges);
  const flexiblePiBonds = addFlexibleBonds(structure, key, bridges, planarBonds, addRotor);
  const localPlanarity = localPlanarityConstraints(structure, constraints.length);
  addAngleConstraints(structure, constraints, angles, linear);
  addPlanarRingConstraints(constraints, angles.polygons);
  addStereoDoubleConstraints(structure, constraints, rings, angles);
  addCumulenes(structure, constraints, angles, addRotor);
  addConjugationConstraints(structure, constraints, angles, key, planarBonds, flexiblePiBonds);
  const lowerBounds = [
    ...hypervalentSpacing(structure, constraints),
    ...ringStaggering(structure, constraints, angles)
  ];
  const distances = topologicalDistances(structure);
  const repulsion = repulsionPairs(structure, constraints, distances);
  addRotorContacts(structure, rotors, distances);
  return {
    N,
    distances: constraints.list(),
    repulsion,
    lowerBounds,
    localPlanarity,
    stereo: stereoConstraints(structure),
    linearAxes,
    planarRings: planar,
    rotors,
    lengthOf
  };
}

// Átomos e ligações do resultado, centrados na origem.
function result({ el, isotopes, formalQ, bonds, N }, Q) {
  let mx = 0,
    my = 0,
    mz = 0;
  for (let i = 0; i < N; i++) {
    mx += Q[3 * i];
    my += Q[3 * i + 1];
    mz += Q[3 * i + 2];
  }
  mx /= N;
  my /= N;
  mz /= N;
  return {
    atoms: el.map((e, i) => ({
      el: e,
      q: formalQ[i] || 0,
      x: Q[3 * i] - mx,
      y: Q[3 * i + 1] - my,
      z: Q[3 * i + 2] - mz,
      ...(isotopes[i] && { isotope: isotopes[i] })
    })),
    bonds: bonds.map(b => ({ a: b.a, b: b.b, o: b.o }))
  };
}

// Maior desvio relativo de uma ligação em relação ao comprimento ideal.
function worstBondDeviation(P, { bonds }, lengthOf) {
  let worst = 0;
  for (const bond of bonds) {
    const [i, j] = [3 * bond.a, 3 * bond.b],
      d = Math.hypot(P[i] - P[j], P[i + 1] - P[j + 1], P[i + 2] - P[j + 2]);
    worst = Math.max(worst, Math.abs(d / lengthOf(bond) - 1));
  }
  return worst;
}

// Uma otimização completa a partir de `seed` ou do desenho com profundidade aleatória.
// Devolve { result, errors, distortion }, com o número de centros quirais e de ligações duplas E/Z do
// lado errado, ou null se foi cancelada.
async function attempt(model, relax, seed, random, isCancelled, onPreview) {
  const structure = prepareStructure(model, seed, random);
  const problem = buildProblem(structure);
  const P = new Float64Array(structure.N * 3);
  structure.X.forEach((p, i) => {
    P[3 * i] = p[0];
    P[3 * i + 1] = p[1];
    P[3 * i + 2] = p[2];
  });
  // O referencial vem do desenho de partida, antes da otimização.
  const align = createAlignment(P, structure.n0, structure.N);
  const finished = await optimize(P, problem, {
    relax,
    random,
    isCancelled,
    onPreview: onPreview && ((Q, progress) => onPreview(result(structure, align(Q)), progress))
  });
  if (!finished) return null;
  return {
    result: result(structure, align(P)),
    errors: configurationErrors(P, structure, problem.stereo),
    distortion: worstBondDeviation(P, structure, problem.lengthOf)
  };
}

// `relax`: relaxação até convergir, em vez do modo rápido. `seed`: geometria 3D
// anterior das mesmas ligações, usada como ponto de partida. `onPreview(modelo,
// progresso)` recebe geometrias intermediárias da relaxação.
//
// Em sistemas de anéis fundidos, a otimização pode parar com um centro quiral invertido,
// e relaxar não o corrige. O resultado é então refeito no modo rápido a partir de outra
// profundidade aleatória, até o limite de CONFIGURATION_ATTEMPTS. O mesmo vale,
// em poucas tentativas, para uma ligação muito deformada. Se nenhuma partida servir para a configuração, o
// resultado traz `wrongConfiguration: true`, e quem chamou não deve mostrá-lo.
export async function build3D(
  model,
  relax = false,
  seed = null,
  random = Math.random,
  isCancelled = () => false,
  onPreview = null
) {
  if (!model.atoms.length) return null;
  let best = await attempt(model, relax, seed, random, isCancelled, onPreview);
  const { min, max, workPerAtom } = CONFIGURATION_ATTEMPTS;
  const limit = best && Math.max(min, Math.min(max, Math.round(workPerAtom / best.result.atoms.length)));
  const isDistorted = attempted => attempted.distortion > DISTORTED_BOND.deviation,
    needsRetry = count =>
      best.errors ? count < limit : isDistorted(best) && count <= DISTORTED_BOND.attempts;
  for (let count = 1; best && needsRetry(count); count++) {
    let next = await attempt(model, false, null, random, isCancelled, null);
    if (next && !next.errors && relax && (best.errors || next.distortion < best.distortion))
      next = await attempt(model, true, next.result, random, isCancelled, onPreview);
    if (!next) return null;
    // Trocar um arranjo só deformado exige ganho claro, para não mudar a conformação à toa.
    if (next.errors < best.errors || (next.errors === best.errors && next.distortion < 0.7 * best.distortion))
      best = next;
  }
  if (!best) return null;
  return best.errors ? { ...best.result, wrongConfiguration: true } : best.result;
}
