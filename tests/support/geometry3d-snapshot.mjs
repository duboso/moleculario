// Retrato da geometria 3D: para cada molécula do corpus do layout, o desenho 2D de
// entrada (gravado, para que mudanças no layout 2D não alterem este retrato), as
// coordenadas 3D geradas e métricas de qualidade. Usa o modo rápido (sem
// relaxação) para todo o corpus e a relaxação para uma amostra.
import { implicitH } from '../../src/modules/chemistry.js';
import { EL } from '../../src/modules/constants.js';
import { build3D } from '../../src/modules/geometry.js';
import { createSeededRandom, findRings, moleculeSeed } from '../../src/modules/graph.js';
import { geometryCorpus, layoutMolecule } from './geometry-snapshot.mjs';

// Moléculas também geradas com relaxação (mais lenta).
export const RELAXED_SAMPLE = [
  'butano',
  'ciclo-hexano',
  'benzeno',
  'ácido acético',
  'ibuprofeno',
  'testosterona',
  'morfina',
  'cubano'
];

// Tolerância, em Å, na comparação de coordenadas: absorve só o arredondamento.
export const COORDINATE_TOLERANCE = 2e-3;

export const METRICS = {
  stereoViolations: { better: 'lower', step: 1, label: 'centros quirais invertidos' },
  bondLengthError: { better: 'lower', step: 0.02, label: 'maior erro relativo de comprimento de ligação' },
  minContact: { better: 'higher', step: 0.05, label: 'menor distância entre átomos a 3+ ligações (Å)' },
  ringPlanarity: { better: 'lower', step: 0.02, label: 'maior desvio do plano em anel aromático (Å)' }
};

const round = (value, digits) => Math.round(value * 10 ** digits) / 10 ** digits;

// Modelo de entrada do construtor 3D, como o app o monta: átomos com o desenho 2D,
// hidrogênios implícitos e estereoquímica.
function inputModel(graph, flat) {
  const sums = graph.atoms.map(() => 0);
  for (const { a, b, o } of graph.bonds) {
    sums[a] += o;
    sums[b] += o;
  }
  const atoms = graph.atoms.map((atom, i) => ({
    id: i,
    el: atom.el,
    q: atom.q,
    x: flat[2 * i],
    y: flat[2 * i + 1],
    _h: Number.isInteger(atom.hx) ? atom.hx : implicitH(atom.el, atom.q, sums[i]),
    stereo: atom.stereo ? { ...atom.stereo } : null
  }));
  return { atoms, bonds: graph.bonds.map(bond => ({ ...bond })) };
}

export async function build3DFor(graph, flat, relax) {
  const model = inputModel(graph, flat);
  return build3D(model, relax, null, createSeededRandom(moleculeSeed(model.atoms, model.bonds, true)));
}

export function measure3D(graph, result) {
  const p = result.atoms;
  const n = p.length,
    n0 = graph.atoms.length;
  const distance = (i, j) => Math.hypot(p[i].x - p[j].x, p[i].y - p[j].y, p[i].z - p[j].z);
  const neighbors = Array.from({ length: n }, () => []);
  for (const { a, b } of result.bonds) {
    neighbors[a].push(b);
    neighbors[b].push(a);
  }
  // Hidrogênios implícitos entram depois dos átomos do grafo, na ordem dos átomos.
  const firstHydrogen = new Map();
  for (let i = n0; i < n; i++) {
    const owner = neighbors[i][0];
    if (!firstHydrogen.has(owner)) firstHydrogen.set(owner, i);
  }
  let stereoViolations = 0;
  graph.atoms.forEach((atom, i) => {
    if (!atom.stereo) return;
    const refs = atom.stereo.refs.map(r => (r === null ? firstHydrogen.get(i) : r));
    if (refs.length !== 4 || refs.some(r => r === undefined)) return;
    const [a, b, c, d] = refs.map(r => [p[r].x, p[r].y, p[r].z]);
    const u = a.map((v, k) => v - d[k]),
      v = b.map((x, k) => x - d[k]),
      w = c.map((x, k) => x - d[k]);
    const volume =
      u[0] * (v[1] * w[2] - v[2] * w[1]) -
      u[1] * (v[0] * w[2] - v[2] * w[0]) +
      u[2] * (v[0] * w[1] - v[1] * w[0]);
    if (volume * atom.stereo.parity <= 0) stereoViolations++;
  });
  let bondLengthError = 0;
  for (const { a, b } of result.bonds) {
    const reference = (EL[p[a].el]?.rc ?? 1) + (EL[p[b].el]?.rc ?? 1);
    bondLengthError = Math.max(bondLengthError, Math.abs(distance(a, b) / reference - 1));
  }
  // Distâncias topológicas, para os contatos entre átomos a 3 ou mais ligações.
  let minContact = Infinity;
  for (let s = 0; s < n; s++) {
    const depth = new Int16Array(n).fill(-1),
      queue = [s];
    depth[s] = 0;
    for (let h = 0; h < queue.length; h++)
      for (const t of neighbors[queue[h]])
        if (depth[t] < 0) {
          depth[t] = depth[queue[h]] + 1;
          queue.push(t);
        }
    for (let t = s + 1; t < n; t++)
      if (depth[t] < 0 || depth[t] >= 3) minContact = Math.min(minContact, distance(s, t));
  }
  let ringPlanarity = 0;
  const rings = findRings(
    n0,
    graph.bonds.map(({ a, b }) => [a, b])
  );
  for (const ring of rings) {
    if (!ring.every(i => graph.atoms[i].arom)) continue;
    // Plano pelo centro e pela normal da área orientada do polígono.
    const center = [0, 0, 0],
      normal = [0, 0, 0];
    for (const i of ring) [p[i].x, p[i].y, p[i].z].forEach((v, k) => (center[k] += v / ring.length));
    const rays = ring.map(i => [p[i].x - center[0], p[i].y - center[1], p[i].z - center[2]]);
    rays.forEach((u, k) => {
      const v = rays[(k + 1) % rays.length];
      normal[0] += u[1] * v[2] - u[2] * v[1];
      normal[1] += u[2] * v[0] - u[0] * v[2];
      normal[2] += u[0] * v[1] - u[1] * v[0];
    });
    const length = Math.hypot(...normal) || 1;
    for (const u of rays)
      ringPlanarity = Math.max(
        ringPlanarity,
        Math.abs((u[0] * normal[0] + u[1] * normal[1] + u[2] * normal[2]) / length)
      );
  }
  return {
    stereoViolations,
    bondLengthError: round(bondLengthError, 3),
    minContact: Number.isFinite(minContact) ? round(minContact, 3) : null,
    ringPlanarity: round(ringPlanarity, 3)
  };
}

const coordinatesOf = result => result.atoms.flatMap(({ x, y, z }) => [x, y, z].map(v => round(v, 4)));

// Retrato atual. Com `previous`, reaproveita o desenho 2D de entrada gravado nele.
export async function takeSnapshot3D(
  previous = null,
  { corpus = geometryCorpus(), relaxedSample = RELAXED_SAMPLE } = {}
) {
  const molecules = {};
  for (const { name, smiles } of corpus) {
    const { graph, points } = layoutMolecule(smiles);
    const input =
      previous?.molecules[name]?.input ?? points.flatMap(({ x, y }) => [round(x, 3), round(y, 3)]);
    const entry = { input };
    for (const [mode, relax] of [
      ['fast', false],
      ['relaxed', true]
    ]) {
      if (relax && !relaxedSample.includes(name)) continue;
      const result = await build3DFor(graph, input, relax);
      entry[mode] = { coordinates: coordinatesOf(result), metrics: measure3D(graph, result) };
    }
    molecules[name] = entry;
  }
  return { molecules };
}

// Moléculas cujo resultado mudou, com as métricas que mudaram.
export function compareSnapshots3D(expected, actual) {
  const differences = [];
  for (const [name, now] of Object.entries(actual.molecules)) {
    const before = expected.molecules[name];
    for (const mode of ['fast', 'relaxed']) {
      if (!now[mode]) continue;
      const old = before?.[mode];
      if (!old) {
        differences.push({ name, mode, kind: 'nova', metrics: [] });
        continue;
      }
      const moved =
        old.coordinates.length !== now[mode].coordinates.length ||
        old.coordinates.some((v, k) => Math.abs(v - now[mode].coordinates[k]) > COORDINATE_TOLERANCE);
      if (!moved) continue;
      const metrics = [];
      for (const [metric, { better, step }] of Object.entries(METRICS)) {
        const a = old.metrics[metric],
          b = now[mode].metrics[metric];
        if (a === null || b === null || Math.abs(b - a) < step) continue;
        metrics.push({ metric, before: a, after: b, improved: better === 'lower' ? b < a : b > a });
      }
      differences.push({ name, mode, kind: 'alterada', metrics });
    }
  }
  return differences;
}

export function summarize3D(snapshot) {
  const summary = {};
  for (const mode of ['fast', 'relaxed']) {
    const entries = Object.values(snapshot.molecules)
      .map(entry => entry[mode]?.metrics)
      .filter(Boolean);
    summary[mode] = {
      moléculas: entries.length,
      'com centro quiral invertido': entries.filter(m => m.stereoViolations).length,
      'com ligação 15% fora do raio covalente': entries.filter(m => m.bondLengthError > 0.15).length,
      'com contato abaixo de 1,5 Å': entries.filter(m => m.minContact !== null && m.minContact < 1.5).length,
      'com anel aromático não plano (0,1 Å)': entries.filter(m => m.ringPlanarity > 0.1).length
    };
  }
  return summary;
}
