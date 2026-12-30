// Refinamento contínuo de um desenho: descida pelo gradiente dos termos contínuos
// do modelo de energia (energy.js). O resultado só é aceito se a qualidade melhorar:
// nenhum erro de leitura a mais (cruzamento, substituinte dentro de anel) e, com o
// mesmo número, energia total menor.
import {
  continuousEnergy,
  betterQuality,
  continuousTerms,
  coordinates,
  evaluateQuality,
  neighborListsExpired,
  updateNeighborLists
} from './energy.js';
import { hypot2 } from '../math3d.js';
import { REFINE } from './parameters.js';
import { TAU, gapAfter, point } from './plane.js';

// Move os átomos de `movable` (os demais posicionados e os das gaiolas ficam fixos) até a força
// residual ficar abaixo da tolerância. Cada passo divide a força pela rigidez dos
// termos ativos sobre o átomo (precondicionamento diagonal) e tem inércia; quando
// a velocidade passa a contrariar a força, ela é zerada (reinício adaptativo).
// `provisional` são os átomos em posição provisória (evaluateEnergy). Devolve a qualidade do
// desenho que fica.
export function refine(drawing, movable, provisional = null) {
  const { cagesOf, component, n, p } = drawing;
  const present = new Set(component.filter(i => p[i]));
  const moving = movable.filter(i => present.has(i) && !cagesOf.has(i));
  if (!moving.length) return evaluateQuality(drawing.energy, p, provisional);
  const at = coordinates(p),
    { x, y } = at,
    terms = continuousTerms(drawing.energy, present, at);
  const initial = [...present].map(i => p[i]);
  const before = evaluateQuality(drawing.energy, p, provisional);
  const forces = { fx: new Float64Array(n), fy: new Float64Array(n), k: new Float64Array(n) };
  const vx = new Float64Array(n),
    vy = new Float64Array(n);
  for (let iteration = 0; iteration < REFINE.iterations; iteration++) {
    forces.fx.fill(0);
    forces.fy.fill(0);
    forces.k.fill(0);
    if (neighborListsExpired(terms, at)) updateNeighborLists(terms, at);
    continuousEnergy(terms, at, forces);
    let power = 0,
      residual = 0;
    for (const i of moving) {
      power += vx[i] * forces.fx[i] + vy[i] * forces.fy[i];
      residual = Math.max(residual, hypot2(forces.fx[i], forces.fy[i]));
    }
    if (residual < REFINE.forceTolerance) break;
    if (power < 0) {
      vx.fill(0);
      vy.fill(0);
    }
    for (const i of moving) {
      const stiffness = forces.k[i] || 1;
      vx[i] = REFINE.momentum * vx[i] + (REFINE.step * forces.fx[i]) / stiffness;
      vy[i] = REFINE.momentum * vy[i] + (REFINE.step * forces.fy[i]) / stiffness;
      x[i] += vx[i];
      y[i] += vy[i];
    }
  }
  for (const i of moving) p[i] = { ...p[i], x: x[i], y: y[i] };
  const after = evaluateQuality(drawing.energy, p, provisional);
  if (betterQuality(after, before)) return after;
  [...present].forEach((i, k) => (p[i] = initial[k]));
  return before;
}

// Os substituintes ainda não desenhados de um grupo de átomos também ocupam lugar:
// cada um entra provisoriamente no maior setor livre do seu átomo, para que o
// refinamento deixe espaço para ele. Devolve os átomos posicionados, que quem
// chamou deve retirar depois.
export function placeProvisionalSubstituents(drawing, atoms) {
  const { neighbors, rings, p } = drawing;
  const member = new Set(atoms);
  const provisional = [];
  for (const center of atoms) {
    const missing = neighbors[center].map(({ to }) => to).filter(to => !member.has(to) && !p[to]);
    if (!missing.length) continue;
    // Pares de vizinhos que delimitam o interior de um anel em torno do centro.
    const ringPairs = new Set();
    for (const ring of rings) {
      const k = ring.indexOf(center);
      if (k < 0) continue;
      const a = ring[(k + ring.length - 1) % ring.length],
        b = ring[(k + 1) % ring.length];
      ringPairs.add(Math.min(a, b) + ':' + Math.max(a, b));
    }
    const placedNeighbors = neighbors[center].filter(({ to }) => p[to]).map(({ to }) => to);
    const bearings = placedNeighbors
      .map(i => ({ i, angle: Math.atan2(p[i].y - p[center].y, p[i].x - p[center].x) }))
      .sort((u, v) => u.angle - v.angle);
    const rays = bearings.map(({ angle }) => angle);
    // O maior setor livre; o interior de um anel (setor convexo entre dois vizinhos
    // do anel) só se não houver outro.
    let start = 0,
      width = TAU,
      interior = true;
    for (let k = 0; k < rays.length; k++) {
      const gap = gapAfter(rays, k),
        a = bearings[k].i,
        b = bearings[(k + 1) % bearings.length].i;
      const isInterior =
        rays.length > 2 && gap < Math.PI && ringPairs.has(Math.min(a, b) + ':' + Math.max(a, b));
      if (k === 0 || (interior && !isInterior) || (interior === isInterior && gap > width)) {
        start = rays[k];
        width = gap;
        interior = isInterior;
      }
    }
    missing.forEach((to, k) => {
      p[to] = point(p[center], start + ((k + 1) * width) / (missing.length + 1));
      provisional.push(to);
    });
  }
  return provisional;
}
