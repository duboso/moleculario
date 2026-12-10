// Retrato do layout 2D: para cada molécula do corpus, as coordenadas geradas e
// métricas de qualidade do desenho. As coordenadas acusam qualquer mudança de
// comportamento (uma reorganização do código não deve mudar nenhuma); as métricas
// dizem se uma mudança intencional melhorou ou piorou cada desenho.
import { readFileSync } from 'node:fs';
import { BL } from '../../src/modules/constants.js';
import { findRings } from '../../src/modules/graph.js';
import { layout2D } from '../../src/modules/geometry.js';
import { createNomenclature } from '../../src/modules/nomenclature.js';
import { parseSMILES } from '../../src/modules/smiles.js';

const CORPUS_FILE = new URL('../fixtures/geometry-corpus.txt', import.meta.url);

// Tolerância, em pixels, na comparação de coordenadas: absorve só o
// arredondamento com que elas são gravadas.
export const COORDINATE_TOLERANCE = 0.06;

// Métricas, com o sentido em que melhoram e a menor diferença que conta como
// mudança. Comprimentos em unidades de ligação; ângulos em graus.
export const METRICS = {
  crossings: { better: 'lower', step: 1, label: 'cruzamentos de ligações' },
  insideRing: { better: 'lower', step: 1, label: 'substituintes dentro de anel' },
  ringAngleMax: { better: 'lower', step: 1, label: 'maior desvio de ângulo de anel (°)' },
  ringAngleMean: { better: 'lower', step: 0.5, label: 'desvio médio de ângulo de anel (°)' },
  chainAngleMax: { better: 'lower', step: 1, label: 'maior desvio de ângulo fora de anel (°)' },
  bondLengthError: { better: 'lower', step: 0.02, label: 'maior erro de comprimento de ligação' },
  minContact: { better: 'higher', step: 0.03, label: 'menor distância entre átomos não ligados' },
  latticeDeviation: { better: 'lower', step: 1, label: 'desvio médio da rede hexagonal (°)' }
};

export function geometryCorpus() {
  return readFileSync(CORPUS_FILE, 'utf8')
    .split('\n')
    .map(line => line.trim())
    .filter(line => line && !line.startsWith('#'))
    .map(line => {
      const [name, smiles] = line.split('\t');
      if (!name || !smiles) throw new Error(`Linha inválida no corpus do layout: ${line}`);
      return { name, smiles };
    });
}

let nomenclature = null;
function parse(smiles) {
  nomenclature ??= createNomenclature();
  return parseSMILES(smiles, nomenclature.normalizeNonStereogenicTetrahedralMarks);
}

export function layoutMolecule(smiles) {
  const graph = parse(smiles);
  const points = layout2D(graph.atoms, graph.bonds);
  return { graph, points };
}

const degrees = radians => (radians * 180) / Math.PI;
function angleAt(points, center, a, b) {
  const u = [points[a].x - points[center].x, points[a].y - points[center].y];
  const v = [points[b].x - points[center].x, points[b].y - points[center].y];
  const cosine = (u[0] * v[0] + u[1] * v[1]) / (Math.hypot(...u) * Math.hypot(...v));
  return degrees(Math.acos(Math.max(-1, Math.min(1, cosine))));
}
function segmentsCross(a, b, c, d) {
  const side = (p, q, r) => (q.x - p.x) * (r.y - p.y) - (q.y - p.y) * (r.x - p.x);
  return side(a, b, c) * side(a, b, d) < -1e-6 && side(c, d, a) * side(c, d, b) < -1e-6;
}
function insidePolygon(point, polygon) {
  let inside = false;
  for (let i = 0, j = polygon.length - 1; i < polygon.length; j = i++) {
    const a = polygon[i],
      b = polygon[j];
    if (a.y > point.y !== b.y > point.y && point.x < ((b.x - a.x) * (point.y - a.y)) / (b.y - a.y) + a.x)
      inside = !inside;
  }
  return inside;
}
const round = (value, digits) => Number(value.toFixed(digits));

// Métricas que um desenho químico legível deve satisfazer, independentemente
// do algoritmo que o produziu.
export function measureLayout(graph, points) {
  const { atoms, bonds } = graph;
  const n = atoms.length;
  const neighbors = atoms.map(() => []);
  for (const { a, b, o } of bonds) {
    neighbors[a].push({ to: b, order: o });
    neighbors[b].push({ to: a, order: o });
  }
  const bonded = new Set(bonds.map(({ a, b }) => Math.min(a, b) * n + Math.max(a, b)));
  const rings = findRings(
    n,
    bonds.map(({ a, b }) => [a, b])
  );
  const ringAtoms = new Set(rings.flat());
  const scaled = points.map(({ x, y }) => ({ x: x / BL, y: y / BL }));

  let crossings = 0;
  for (let i = 0; i < bonds.length; i++)
    for (let j = i + 1; j < bonds.length; j++) {
      const ends = [bonds[i].a, bonds[i].b, bonds[j].a, bonds[j].b];
      if (new Set(ends).size === 4 && segmentsCross(...ends.map(atom => scaled[atom]))) crossings++;
    }

  let insideRing = 0;
  for (let atom = 0; atom < n; atom++) {
    if (ringAtoms.has(atom)) continue;
    if (
      rings.some(ring =>
        insidePolygon(
          scaled[atom],
          ring.map(i => scaled[i])
        )
      )
    )
      insideRing++;
  }

  const ringDeviations = [];
  for (const ring of rings) {
    const ideal = 180 - 360 / ring.length;
    for (const [k, atom] of ring.entries()) {
      const previous = ring[(k + ring.length - 1) % ring.length],
        next = ring[(k + 1) % ring.length];
      ringDeviations.push(Math.abs(angleAt(scaled, atom, previous, next) - ideal));
    }
  }

  // Átomos fora de anel com dois vizinhos: 180° se linear, 120° nos demais.
  let chainAngleMax = 0;
  for (let atom = 0; atom < n; atom++) {
    if (ringAtoms.has(atom) || neighbors[atom].length !== 2) continue;
    const [first, second] = neighbors[atom];
    const linear = neighbors[atom].some(e => e.order === 3) || neighbors[atom].every(e => e.order === 2);
    const deviation = Math.abs(angleAt(scaled, atom, first.to, second.to) - (linear ? 180 : 120));
    chainAngleMax = Math.max(chainAngleMax, deviation);
  }

  const bondLengthError = bonds.reduce(
    (worst, { a, b }) =>
      Math.max(worst, Math.abs(Math.hypot(scaled[a].x - scaled[b].x, scaled[a].y - scaled[b].y) - 1)),
    0
  );

  let minContact = Infinity;
  for (let i = 0; i < n; i++)
    for (let j = i + 1; j < n; j++)
      if (!bonded.has(i * n + j))
        minContact = Math.min(minContact, Math.hypot(scaled[i].x - scaled[j].x, scaled[i].y - scaled[j].y));

  let latticeSum = 0;
  for (const { a, b } of bonds) {
    const direction = degrees(Math.atan2(scaled[b].y - scaled[a].y, scaled[b].x - scaled[a].x));
    const offset = (((direction - 30) % 60) + 60) % 60;
    latticeSum += Math.min(offset, 60 - offset);
  }

  return {
    crossings,
    insideRing,
    ringAngleMax: round(ringDeviations.length ? Math.max(...ringDeviations) : 0, 1),
    ringAngleMean: round(
      ringDeviations.length
        ? ringDeviations.reduce((sum, value) => sum + value, 0) / ringDeviations.length
        : 0,
      1
    ),
    chainAngleMax: round(chainAngleMax, 1),
    bondLengthError: round(bondLengthError, 3),
    // Sem pares de átomos não ligados (etano, ciclopropano), não há o que medir.
    minContact: Number.isFinite(minContact) ? round(minContact, 3) : null,
    latticeDeviation: round(bonds.length ? latticeSum / bonds.length : 0, 1)
  };
}

export function takeSnapshot(corpus = geometryCorpus()) {
  const molecules = {};
  for (const { name, smiles } of corpus) {
    const { graph, points } = layoutMolecule(smiles);
    molecules[name] = {
      smiles,
      metrics: measureLayout(graph, points),
      coordinates: points.flatMap(({ x, y }) => [round(x, 1), round(y, 1)])
    };
  }
  return { molecules };
}

// Diferenças entre dois retratos: coordenadas que mudaram e, para cada métrica,
// se a mudança foi uma melhora ou uma piora.
export function compareSnapshots(expected, actual) {
  const differences = [];
  const names = new Set([...Object.keys(expected.molecules), ...Object.keys(actual.molecules)]);
  for (const name of names) {
    const before = expected.molecules[name],
      after = actual.molecules[name];
    if (!before || !after) {
      differences.push({ name, kind: before ? 'removida' : 'nova', metrics: [] });
      continue;
    }
    const moved =
      before.smiles !== after.smiles ||
      before.coordinates.length !== after.coordinates.length ||
      before.coordinates.some((value, k) => Math.abs(value - after.coordinates[k]) > COORDINATE_TOLERANCE);
    if (!moved) continue;
    const metrics = [];
    for (const [metric, { better, step }] of Object.entries(METRICS)) {
      if (before.metrics[metric] === null || after.metrics[metric] === null) continue;
      const delta = after.metrics[metric] - before.metrics[metric];
      if (Math.abs(delta) < step - 1e-9) continue;
      const improved = better === 'lower' ? delta < 0 : delta > 0;
      metrics.push({ metric, before: before.metrics[metric], after: after.metrics[metric], improved });
    }
    differences.push({ name, kind: 'alterada', metrics });
  }
  return differences;
}

// Totais do corpus, para acompanhar a qualidade geral entre uma etapa e outra.
export function summarize(snapshot) {
  const values = Object.values(snapshot.molecules).map(molecule => molecule.metrics);
  const count = predicate => values.filter(predicate).length;
  const mean = metric => round(values.reduce((sum, m) => sum + m[metric], 0) / values.length, 2);
  return {
    moléculas: values.length,
    'com cruzamento': count(m => m.crossings > 0),
    'com substituinte dentro de anel': count(m => m.insideRing > 0),
    'com ângulo de anel desviado mais de 15°': count(m => m.ringAngleMax > 15),
    'com ligação 10% fora do comprimento': count(m => m.bondLengthError > 0.1),
    'com átomos a menos de 0,5 ligação': count(m => m.minContact !== null && m.minContact < 0.5),
    'desvio médio da rede hexagonal (°)': mean('latticeDeviation')
  };
}
