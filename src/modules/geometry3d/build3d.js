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
  bondLength,
  createConstraints,
  hypervalentSpacing,
  repulsionPairs,
  ringStaggering
} from './constraints.js';
import { createAlignment } from './frame.js';
import { STIFFNESS } from './parameters.js';
import { localPlanarityConstraints, stereoConstraints } from './projections.js';
import { optimize } from './relaxation.js';
import { addFlexibleBonds, addRotorContacts, createRotors } from './rotors.js';
import { prepareStructure } from './structure.js';
import { findBridges, linearChains, pairKey, planarRings, topologicalDistances } from './topology.js';

// Modelo pronto para a otimização: vínculos, projeções e rotores.
function buildProblem(structure) {
  const { N, bonds } = structure;
  const key = pairKey(N);
  const { rings, planar, planarBonds } = planarRings(structure, key);
  const constraints = createConstraints(key);
  for (const b of bonds)
    constraints.set(b.a, b.b, bondLength(structure, key, planarBonds, b), STIFFNESS.bond);
  const bridges = findBridges(structure, key);
  const { linear, axes: linearAxes } = linearChains(structure, key, bridges, constraints.length);
  const { rotors, addRotor } = createRotors(structure, key, bridges);
  const flexiblePiBonds = addFlexibleBonds(structure, key, bridges, planarBonds, addRotor);
  const localPlanarity = localPlanarityConstraints(structure, constraints.length);
  addAngleConstraints(structure, constraints, rings, linear);
  addPlanarRingConstraints(constraints, planar);
  addStereoDoubleConstraints(structure, constraints);
  addCumulenes(structure, constraints, rings, addRotor);
  addConjugationConstraints(structure, constraints, key, planarBonds, flexiblePiBonds);
  const lowerBounds = [
    ...hypervalentSpacing(structure, constraints),
    ...ringStaggering(structure, constraints, rings)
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
    rotors
  };
}

// Átomos e ligações do resultado, centrados na origem.
function result({ el, formalQ, bonds, N }, Q) {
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
      z: Q[3 * i + 2] - mz
    })),
    bonds: bonds.map(b => ({ a: b.a, b: b.b, o: b.o }))
  };
}

// `relax`: relaxação até convergir, em vez do modo rápido. `seed`: geometria 3D
// anterior das mesmas ligações, usada como ponto de partida. `onPreview(modelo,
// progresso)` recebe geometrias intermediárias da relaxação.
export async function build3D(
  model,
  relax = false,
  seed = null,
  random = Math.random,
  isCancelled = () => false,
  onPreview = null
) {
  if (!model.atoms.length) return null;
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
  return finished ? result(structure, align(P)) : null;
}
