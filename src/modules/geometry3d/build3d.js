// Geometria 3D de uma molécula a partir do desenho 2D (otimizador por restrições).
//
// Etapas: estrutura de partida, com hidrogênios explícitos e profundidade aleatória
// (structure.js); topologia (topology.js); lado dos grupos planos (turned-groups.js) e H de OH sem lado no desenho (hydrogen-bonds.js); vínculos de distância (constraints.js) e
// rotores (rotors.js); otimização (relaxation.js), com as projeções de projections.js;
// alinhamento ao desenho (frame.js); posição relativa das partes separadas
// (assembly.js). A ordem em que os vínculos são definidos importa: quando dois valem
// para o mesmo par, fica o último, e alguns só são definidos se o par
// ainda estiver livre.
import {
  addAngleConstraints,
  addConjugationConstraints,
  addCumulenes,
  addPlanarRingConstraints,
  addStereoDoubleConstraints,
  createConstraints,
  hypervalentSpacing,
  planarTorsions,
  repulsionPairs,
  ringStaggering
} from './constraints.js';
import { createSeededRandom } from '../graph.js';
import { alignParts, assembleParts, partsOf } from './assembly.js';
import { createAlignment } from './frame.js';
import { pointUndrawnHydrogens } from './hydrogen-bonds.js';
import { idealAngles, idealLengths } from './ideal-geometry.js';
import { DISTORTED_BOND, RELAX, STIFFNESS } from './parameters.js';
import { configurationErrors, localPlanarityConstraints, stereoConstraints } from './projections.js';
import { arrange, relaxFrom } from './relaxation.js';
import { addFlexibleBonds, addRotorContacts, createRotors } from './rotors.js';
import { chosenModel, createChoice } from './starts.js';
import { prepareStructure } from './structure.js';
import { turnPlanarGroups } from './turned-groups.js';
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
    found = planarRings(structure, key);
  return structure.bonds.map(idealLengths(structure, key, found));
}

// Modelo pronto para a otimização: vínculos, projeções e rotores.
function buildProblem(structure) {
  const { N, bonds } = structure;
  const key = pairKey(N);
  const found = planarRings(structure, key),
    { rings, planar, planarBonds } = found;
  const constraints = createConstraints(key);
  const lengthOf = idealLengths(structure, key, found);
  for (const b of bonds) constraints.set(b.a, b.b, lengthOf(b), STIFFNESS.bond);
  const angles = idealAngles(structure, found, constraints.length);
  const bridges = findBridges(structure, key);
  const { linear, axes: linearAxes } = linearChains(structure, key, bridges, constraints.length);
  linearAxes.push(...oppositeAxes(structure, key, bridges, constraints.length));
  const { rotors, addRotor } = createRotors(structure, key, bridges);
  const flexiblePiBonds = addFlexibleBonds(structure, key, bridges, planarBonds, addRotor);
  // Uma geometria anterior já tem os grupos do lado certo.
  const distances = topologicalDistances(structure);
  if (!structure.seedOK) {
    turnPlanarGroups(structure, { key, bridges, planarBonds, skipped: flexiblePiBonds, lengthOf, angles });
    pointUndrawnHydrogens(structure, distances);
  }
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
  const repulsion = repulsionPairs(structure, constraints, distances);
  addRotorContacts(structure, rotors, distances);
  return {
    N,
    distances: constraints.list(),
    repulsion,
    lowerBounds,
    localPlanarity,
    curved: angles.curved,
    stereo: stereoConstraints(structure),
    linearAxes,
    planarRings: planar,
    rotors,
    torsions: planarTorsions(structure, key, planarBonds, flexiblePiBonds),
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

// Uma otimização completa a partir de `seed` ou do desenho com profundidade aleatória. `deadline`: quando a relaxação tem de
// parar. Devolve { result, errors, distortion, strain }, com o número de centros quirais e de ligações duplas E/Z do lado
// errado, o maior desvio de uma ligação e, na relaxação, a energia que sobrou; ou null se foi cancelada.
async function attempt(
  model,
  { relax = false, seed = null, random, deadline, isCancelled, onPreview = null }
) {
  const structure = prepareStructure(model, seed, random);
  const problem = buildProblem(structure);
  const P = new Float64Array(structure.N * 3);
  structure.X.forEach((p, i) => {
    P[3 * i] = p[0];
    P[3 * i + 1] = p[1];
    P[3 * i + 2] = p[2];
  });
  // O referencial vem do desenho de partida, antes da otimização; com partes separadas, cada uma tem o seu, e as de uma
  // geometria anterior ficam onde estão.
  const parts = partsOf(structure.N, structure.bonds),
    hasDepth = model.atoms.map(({ z }) => z !== undefined);
  const align =
    parts.count < 2
      ? createAlignment(P, structure.n0, structure.N, hasDepth)
      : structure.seedOK
        ? Q => Q
        : alignParts(P, structure.n0, parts, hasDepth);
  // Uma geometria pronta já passou pelo modo rápido.
  if (!(relax && structure.seedOK) && !(await arrange(P, problem, random, isCancelled))) return null;
  let strain = null;
  if (relax) {
    strain = await relaxFrom(P, problem, {
      deadline,
      isCancelled,
      onPreview: onPreview && (Q => onPreview(result(structure, align(Q))))
    });
    if (strain === null) return null;
  }
  return {
    result: result(structure, align(P)),
    seeded: structure.seedOK,
    errors: configurationErrors(P, structure, problem.stereo),
    distortion: worstBondDeviation(P, structure, problem.lengthOf),
    strain
  };
}

// O modo rápido; null se foi cancelado ou se não há átomos.
export async function build3D(model, random = Math.random, isCancelled = () => false) {
  if (!model.atoms.length) return null;
  const choice = createChoice(DISTORTED_BOND);
  let count = 0;
  do {
    const start = await attempt(model, { random, isCancelled });
    if (!start) return null;
    choice.add(start);
  } while (choice.needs(++count));
  const { result, errors } = choice.best;
  return chosenModel({ result: assembleParts(result, model.atoms.length, random), errors });
}

// A partida `index` da relaxação, para `relaxedModel` (starts.js). A 0 desce de `seed`, a geometria do modo rápido, e as
// outras, do desenho com outra profundidade. O sorteio depende só de `randomSeed` e do número: a partida é a mesma, seja
// qual for a ordem ou o worker em que é calculada. `duration`: o tempo que ela tem, em milissegundos. `onPreview(modelo)`
// recebe geometrias intermediárias da partida 0. Devolve { result, errors, strain }, ou null se foi cancelada.
export async function relaxationStart(
  model,
  { seed, randomSeed, index, duration = RELAX.maxDuration },
  isCancelled = () => false,
  onPreview = null
) {
  const random = createSeededRandom(randomSeed + index),
    start = await attempt(model, {
      relax: true,
      seed: index ? null : seed,
      random,
      deadline: performance.now() + duration,
      isCancelled,
      onPreview: index ? null : onPreview
    });
  if (!start) return null;
  const { result, seeded, errors, strain } = start;
  return {
    result: assembleParts(result, model.atoms.length, random, { settle: seeded }),
    errors,
    strain
  };
}
