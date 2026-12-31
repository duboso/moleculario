// Energia de uma geometria 3D e o seu gradiente: a soma do que falta para cumprir cada vínculo (não é uma energia molecular
// física, e vale zero se todos forem cumpridos). Todos os átomos entram nela ao mesmo tempo, então uma molécula simétrica tem
// uma energia simétrica, em qualquer ordem dos átomos.
import { packPairs } from './constraints.js';
import { ENERGY } from './parameters.js';

// Molas entre os pares; com `onlyIfCloser`, só nos que estão mais perto que a distância.
function pairEnergy(P, G, { count, first, second, target, stiffness }, onlyIfCloser) {
  let energy = 0;
  for (let c = 0; c < count; c++) {
    const i = first[c],
      j = second[c],
      dx = P[i] - P[j],
      dy = P[i + 1] - P[j + 1],
      dz = P[i + 2] - P[j + 2],
      squared = dx * dx + dy * dy + dz * dz;
    if (onlyIfCloser && squared >= target[c] * target[c]) continue;
    const d = Math.sqrt(squared) || 1e-9,
      error = d - target[c],
      f = (2 * stiffness[c] * error) / d;
    energy += stiffness[c] * error * error;
    G[i] += f * dx;
    G[i + 1] += f * dy;
    G[i + 2] += f * dz;
    G[j] -= f * dx;
    G[j + 1] -= f * dy;
    G[j + 2] -= f * dz;
  }
  return energy;
}

// Tetraedros, cada um com { atoms, volume, stiffness, isMinimum }: os quatro átomos, o volume com sinal que eles devem ter
// (nulo: ficam no mesmo plano) e se ele é só o mínimo. `size` é o comprimento típico das arestas: com ele, a rigidez vale por
// Å de deslocamento, como a das distâncias.
const tetrahedron = (atoms, size, stiffness, volume = 0, isMinimum = false) => ({
  atoms: atoms.map(i => 3 * i),
  volume,
  isMinimum,
  stiffness: stiffness / size ** 4
});
function volumeEnergy(P, G, tetrahedra) {
  let energy = 0;
  for (const { atoms, volume, stiffness, isMinimum } of tetrahedra) {
    const [o, a, b, c] = atoms,
      ux = P[a] - P[o],
      uy = P[a + 1] - P[o + 1],
      uz = P[a + 2] - P[o + 2],
      vx = P[b] - P[o],
      vy = P[b + 1] - P[o + 1],
      vz = P[b + 2] - P[o + 2],
      wx = P[c] - P[o],
      wy = P[c + 1] - P[o + 1],
      wz = P[c + 2] - P[o + 2],
      // Gradiente do volume em a, b e c: v×w, w×u e u×v; em o, o oposto da soma.
      ax = vy * wz - vz * wy,
      ay = vz * wx - vx * wz,
      az = vx * wy - vy * wx,
      bx = wy * uz - wz * uy,
      by = wz * ux - wx * uz,
      bz = wx * uy - wy * ux,
      cx = uy * vz - uz * vy,
      cy = uz * vx - ux * vz,
      cz = ux * vy - uy * vx,
      error = ux * ax + uy * ay + uz * az - volume;
    if (isMinimum && error * Math.sign(volume) >= 0) continue;
    const f = 2 * stiffness * error;
    energy += stiffness * error * error;
    G[a] += f * ax;
    G[a + 1] += f * ay;
    G[a + 2] += f * az;
    G[b] += f * bx;
    G[b + 1] += f * by;
    G[b + 2] += f * bz;
    G[c] += f * cx;
    G[c + 1] += f * cy;
    G[c + 2] += f * cz;
    G[o] -= f * (ax + bx + cx);
    G[o + 1] -= f * (ay + by + cy);
    G[o + 2] -= f * (az + bz + cz);
  }
  return energy;
}

// Trios retos: quanto o átomo do meio (`middle`) se afasta do ponto da reta entre os vizinhos em que deve ficar.
function lineEnergy(P, G, lines) {
  let energy = 0;
  for (const { before, middle, after, share } of lines)
    for (let k = 0; k < 3; k++) {
      const error = P[middle + k] - (1 - share) * P[before + k] - share * P[after + k],
        f = 2 * ENERGY.linear * error;
      energy += ENERGY.linear * error * error;
      G[middle + k] += f;
      G[before + k] -= f * (1 - share);
      G[after + k] -= f * share;
    }
  return energy;
}

// Diedros, cada um com { atoms: [a, l, r, b], fold, phase, weight }: a–l–r–b prefere os ângulos em que fold·φ = phase. O
// gradiente do ângulo é o de Blondel e Karplus (J. Comput. Chem. 17, 1132, 1996).
function torsionEnergy(P, G, torsions) {
  let energy = 0;
  for (const { atoms, fold, phase, weight } of torsions) {
    const [a, l, r, b] = atoms,
      fx = P[3 * a] - P[3 * l],
      fy = P[3 * a + 1] - P[3 * l + 1],
      fz = P[3 * a + 2] - P[3 * l + 2],
      gx = P[3 * l] - P[3 * r],
      gy = P[3 * l + 1] - P[3 * r + 1],
      gz = P[3 * l + 2] - P[3 * r + 2],
      hx = P[3 * b] - P[3 * r],
      hy = P[3 * b + 1] - P[3 * r + 1],
      hz = P[3 * b + 2] - P[3 * r + 2],
      // Normais dos dois planos.
      mx = fy * gz - fz * gy,
      my = fz * gx - fx * gz,
      mz = fx * gy - fy * gx,
      nx = hy * gz - hz * gy,
      ny = hz * gx - hx * gz,
      nz = hx * gy - hy * gx,
      m2 = mx * mx + my * my + mz * mz,
      n2 = nx * nx + ny * ny + nz * nz,
      g = Math.sqrt(gx * gx + gy * gy + gz * gz);
    // Três átomos em linha reta não definem o ângulo.
    if (m2 < 1e-6 || n2 < 1e-6) continue;
    const sin = ((ny * mz - nz * my) * gx + (nz * mx - nx * mz) * gy + (nx * my - ny * mx) * gz) / g,
      angle = fold * Math.atan2(sin, mx * nx + my * ny + mz * nz) - phase,
      f = weight * fold * Math.sin(angle),
      fromM = (f * g) / m2,
      fromN = (f * g) / n2,
      alongM = (f * (fx * gx + fy * gy + fz * gz)) / (m2 * g),
      alongN = (f * (hx * gx + hy * gy + hz * gz)) / (n2 * g);
    energy += weight * (1 - Math.cos(angle));
    [mx, my, mz].forEach((m, k) => {
      const n = [nx, ny, nz][k];
      G[3 * a + k] -= fromM * m;
      G[3 * l + k] += (fromM + alongM) * m - alongN * n;
      G[3 * r + k] += (alongN - fromN) * n - alongM * m;
      G[3 * b + k] += fromN * n;
    });
  }
  return energy;
}

// Os vínculos de `problem` como energia. Devolve `withRotors(preferences)`, com os termos dos rotores (`torsionsOf`), que dá a
// função `evaluate(P, G)`: a energia das posições P, com o gradiente escrito em G.
export function createEnergy({
  distances,
  repulsion,
  lowerBounds,
  localPlanarity,
  curved,
  planarRings,
  linearAxes,
  stereo,
  torsions
}) {
  const planarity = atoms => (atoms.some(i => curved.has(i)) ? ENERGY.curvedPlanarity : ENERGY.planarity),
    springs = packPairs(distances),
    spacing = packPairs(lowerBounds),
    contacts = packPairs(repulsion, () => ENERGY.overlap),
    tetrahedra = [
      ...localPlanarity.map(({ center, refs, scale }) =>
        tetrahedron([center, ...refs], scale, planarity([center]))
      ),
      // Num anel plano, cada quatro átomos seguidos estão no mesmo plano.
      ...planarRings
        .filter(ring => ring.length > 3)
        .flatMap(ring =>
          ring.map((_, i) =>
            tetrahedron(
              [0, 1, 2, 3].map(k => ring[(i + k) % ring.length]),
              ENERGY.ringBond,
              planarity(ring)
            )
          )
        ),
      ...stereo.map(({ refs: [i, j, k, l], parity, target }) =>
        tetrahedron([l, i, j, k], Math.cbrt(target), ENERGY.stereo, parity * target, true)
      )
    ],
    lines = linearAxes.flatMap(({ path, offsets }) =>
      path.slice(1, -1).map((middle, k) => ({
        before: 3 * path[k],
        middle: 3 * middle,
        after: 3 * path[k + 2],
        share: (offsets[k + 1] - offsets[k]) / (offsets[k + 2] - offsets[k])
      }))
    );
  return preferences => (P, G) => {
    G.fill(0);
    return (
      pairEnergy(P, G, springs, false) +
      pairEnergy(P, G, spacing, true) +
      pairEnergy(P, G, contacts, true) +
      volumeEnergy(P, G, tetrahedra) +
      lineEnergy(P, G, lines) +
      torsionEnergy(P, G, torsions) +
      torsionEnergy(P, G, preferences)
    );
  };
}
