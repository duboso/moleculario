// Geometria plana usada pelo layout 2D. Pontos são objetos {x, y}; ângulos em radianos.
import { hypot2 } from '../math3d.js';

export const TAU = 2 * Math.PI;

export const point = (origin, direction, radius = 1) => ({
  x: origin.x + radius * Math.cos(direction),
  y: origin.y + radius * Math.sin(direction)
});
// Direção do segmento que vai de `from` a `to`.
export const bearing = (from, to) => Math.atan2(to.y - from.y, to.x - from.x);
export const distance = (a, b) => hypot2(a.x - b.x, a.y - b.y);
// Produto vetorial (b - a) × (c - a): positivo quando c fica à esquerda de a→b.
export const cross = (a, b, c) => (b.x - a.x) * (c.y - a.y) - (b.y - a.y) * (c.x - a.x);
const wrapAngle = angle => ((angle % TAU) + TAU) % TAU;

// Direções, ordenadas em [0, 2π), de `origin` até cada ponto.
export const sortedBearings = (origin, targets) =>
  targets.map(target => wrapAngle(bearing(origin, target))).sort((a, b) => a - b);
// Abertura do setor entre a direção k e a seguinte, numa lista ordenada.
export const gapAfter = (bearings, k) => (bearings[k + 1] ?? bearings[0] + TAU) - bearings[k];

// O ponto q do outro lado da reta a–b.
export function reflected(q, a, b) {
  const dx = b.x - a.x,
    dy = b.y - a.y,
    length2 = dx * dx + dy * dy;
  if (length2 < 1e-12) return q;
  const offset = (2 * cross(a, b, q)) / length2;
  return { ...q, x: q.x + dy * offset, y: q.y - dx * offset };
}

// Cruzamento próprio de dois segmentos (extremos em comum não contam).
export const segmentsCross = (a, b, c, d) =>
  cross(a, b, c) * cross(a, b, d) < -1e-8 && cross(c, d, a) * cross(c, d, b) < -1e-8;

// Teste do ponto no polígono (regra par-ímpar).
export function insidePolygon(q, polygon) {
  let inside = false;
  for (let i = 0, j = polygon.length - 1; i < polygon.length; j = i++) {
    const a = polygon[i],
      b = polygon[j];
    if (a.y > q.y !== b.y > q.y && q.x < ((b.x - a.x) * (q.y - a.y)) / (b.y - a.y) + a.x) inside = !inside;
  }
  return inside;
}
