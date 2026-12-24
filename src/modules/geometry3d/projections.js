// Projeções aplicadas a cada iteração, além dos vínculos de distância: cadeias de
// átomos lineares sobre uma reta, anéis planos sobre o seu plano, ligantes de centros
// sp² no plano do centro e o volume assinado dos centros quirais.
import { doubleBondMarkAt } from '../bond-stereo.js';
import { cross3, dot3, sub3 } from '../math3d.js';
import { LOCAL_PLANARITY, STEREO } from './parameters.js';

const position = (P, i) => [P[3 * i], P[3 * i + 1], P[3 * i + 2]];

// Leva cada cadeia linear em direção à reta de melhor ajuste.
export function projectLinearAxes(P, axes, rate) {
  for (const { path, offsets } of axes) {
    const center = [0, 0, 0],
      direction = [0, 0, 0];
    for (const [k, i] of path.entries())
      for (let dim = 0; dim < 3; dim++) {
        const v = P[3 * i + dim];
        center[dim] += v / path.length;
        direction[dim] += offsets[k] * v;
      }
    const length = Math.hypot(...direction);
    if (length < 1e-10) continue;
    for (const [k, i] of path.entries())
      for (let dim = 0; dim < 3; dim++) {
        const j = 3 * i + dim,
          goal = center[dim] + (offsets[k] * direction[dim]) / length;
        P[j] += (goal - P[j]) * rate;
      }
  }
}

// Leva cada anel plano em direção ao seu plano. A normal vem da área orientada do
// polígono; cada anel tem seu próprio plano, que pode girar em relação ao de outro.
export function projectPlanarRings(P, rings, rate) {
  for (const ring of rings) {
    const center = [0, 0, 0],
      normal = [0, 0, 0];
    for (const i of ring) for (let k = 0; k < 3; k++) center[k] += P[3 * i + k] / ring.length;
    const rays = ring.map(i => sub3(position(P, i), center));
    for (let i = 0; i < ring.length; i++) {
      const area = cross3(rays[i], rays[(i + 1) % ring.length]);
      for (let k = 0; k < 3; k++) normal[k] += area[k];
    }
    const norm2 = dot3(normal, normal);
    if (norm2 < 1e-10) continue;
    for (const [j, i] of ring.entries()) {
      const amount = (rate * dot3(rays[j], normal)) / norm2;
      for (let k = 0; k < 3; k++) P[3 * i + k] -= amount * normal[k];
    }
  }
}

// Vínculos de coplanaridade de cada centro sp²: todo trio de ligantes no plano do
// centro (volume nulo). Não prendem planos distintos à mesma coordenada z.
export function localPlanarityConstraints({ N, nb, hyb }, bondLength) {
  const constraints = [];
  for (let c = 0; c < N; c++)
    if (hyb[c] === 2) {
      const ligands = nb[c].map(e => e.n);
      for (let a = 0; a < ligands.length; a++)
        for (let b = a + 1; b < ligands.length; b++)
          for (let d = b + 1; d < ligands.length; d++) {
            const refs = [ligands[a], ligands[b], ligands[d]],
              scale = refs.reduce((sum, i) => sum + bondLength(c, i), 0) / 3;
            constraints.push({ center: c, refs, scale: Math.max(LOCAL_PLANARITY.minimumScale, scale) });
          }
    }
  return constraints;
}

// Volume assinado do tetraedro formado pelo centro e os três ligantes.
export function localPlanarityVolume(P, { center, refs: [a, b, d] }) {
  const origin = position(P, center),
    from = i => sub3(position(P, i), origin);
  return dot3(from(a), cross3(from(b), from(d)));
}

// Empurra o centro e os três ligantes para o mesmo plano, pelo gradiente do volume do tetraedro que formam. Roda para cada
// centro em cada iteração, e por isso as contas são feitas em variáveis soltas, sem criar vetores.
export function localPlanarityPush(
  P,
  { center, refs },
  rate = LOCAL_PLANARITY.rate,
  maxStep = LOCAL_PLANARITY.maxStep
) {
  const c = 3 * center,
    a = 3 * refs[0],
    b = 3 * refs[1],
    d = 3 * refs[2];
  const ux = P[a] - P[c],
    uy = P[a + 1] - P[c + 1],
    uz = P[a + 2] - P[c + 2],
    vx = P[b] - P[c],
    vy = P[b + 1] - P[c + 1],
    vz = P[b + 2] - P[c + 2],
    wx = P[d] - P[c],
    wy = P[d + 1] - P[c + 1],
    wz = P[d + 2] - P[c + 2];
  // Gradiente do volume em cada ligante, v×w, w×u e u×v, e no centro, o oposto da soma.
  const ax = vy * wz - vz * wy,
    ay = vz * wx - vx * wz,
    az = vx * wy - vy * wx,
    bx = wy * uz - wz * uy,
    by = wz * ux - wx * uz,
    bz = wx * uy - wy * ux,
    dx = uy * vz - uz * vy,
    dy = uz * vx - ux * vz,
    dz = ux * vy - uy * vx,
    cx = -ax - bx - dx,
    cy = -ay - by - dy,
    cz = -az - bz - dz;
  const volume = ux * ax + uy * ay + uz * az,
    norm2 =
      ax * ax +
      ay * ay +
      az * az +
      (bx * bx + by * by + bz * bz) +
      (dx * dx + dy * dy + dz * dz) +
      (cx * cx + cy * cy + cz * cz);
  if (norm2 < 1e-10) return;
  const f = Math.max(-maxStep, Math.min(maxStep, (-rate * volume) / norm2));
  P[c] += cx * f;
  P[c + 1] += cy * f;
  P[c + 2] += cz * f;
  P[a] += ax * f;
  P[a + 1] += ay * f;
  P[a + 2] += az * f;
  P[b] += bx * f;
  P[b + 1] += by * f;
  P[b + 2] += bz * f;
  P[d] += dx * f;
  P[d + 1] += dy * f;
  P[d + 2] += dz * f;
}

// Centros quirais: os quatro ligantes (no lugar de null, o hidrogênio implícito ou, num centro
// piramidal, o próprio centro, que fica do lado do par livre) e o
// volume assinado mínimo, proporcional ao cubo da distância média aos ligantes.
export function stereoConstraints({ A, n0, idx, hIds, X }) {
  const constraints = [];
  for (let i = 0; i < n0; i++)
    if (A[i].stereo) {
      const refs = A[i].stereo.refs.map(r => (r === null ? (hIds[i][0] ?? i) : idx.get(r)));
      if (refs.length === 4 && refs.every(Number.isInteger)) {
        const pyramidal = refs.includes(i),
          radii = refs
            .filter(r => r !== i)
            .map(r => Math.hypot(X[r][0] - X[i][0], X[r][1] - X[i][1], X[r][2] - X[i][2])),
          mean = radii.reduce((s, r) => s + r, 0) / radii.length,
          factor = pyramidal ? STEREO.pyramidalFactor : 1;
        constraints.push({
          refs,
          parity: A[i].stereo.parity,
          target: factor * Math.max(STEREO.minimumVolume, STEREO.volumeFactor * mean * mean * mean)
        });
      }
    }
  return constraints;
}

// Volume assinado (pela paridade) do tetraedro dos ligantes de um centro quiral.
export function stereoVolume(P, { refs: [i, j, k, l], parity }) {
  const p3 = position(P, l),
    u = sub3(position(P, i), p3),
    v = sub3(position(P, j), p3),
    w = sub3(position(P, k), p3);
  return dot3(u, cross3(v, w)) * parity;
}

// Centros quirais e ligações duplas E/Z que a geometria mostra com a configuração errada.
export function configurationErrors(P, { bonds }, stereo) {
  let errors = stereo.filter(center => stereoVolume(P, center) <= 0).length;
  for (const { a, b, o } of bonds) {
    if (o !== 2) continue;
    const left = Math.min(a, b),
      right = Math.max(a, b),
      l = doubleBondMarkAt(bonds, left, right, left),
      r = doubleBondMarkAt(bonds, right, left, left);
    if (!l || !r || l.sub === r.sub) continue;
    const from = position(P, left),
      axis = sub3(position(P, right), from),
      side = sub => cross3(axis, sub3(position(P, sub), from));
    if (dot3(side(l.sub), side(r.sub)) * (l.sign === r.sign ? -1 : 1) <= 0) errors++;
  }
  return errors;
}

// Empurra os ligantes até o volume assinado alcançar o mínimo; devolve se o centro já
// está assentado.
export function stereoPush(P, stereo, rate = STEREO.rate, maxStep = STEREO.maxStep) {
  const [i, j, k, l] = stereo.refs;
  const addScaled = (r, g, f) => {
    P[3 * r] += g[0] * f;
    P[3 * r + 1] += g[1] * f;
    P[3 * r + 2] += g[2] * f;
  };
  const p3 = position(P, l),
    u = sub3(position(P, i), p3),
    v = sub3(position(P, j), p3),
    w = sub3(position(P, k), p3),
    g0 = cross3(v, w),
    g1 = cross3(w, u),
    g2 = cross3(u, v),
    g3 = [-g0[0] - g1[0] - g2[0], -g0[1] - g1[1] - g2[1], -g0[2] - g1[2] - g2[2]],
    volume = dot3(u, g0),
    signed = volume * stereo.parity,
    norm2 = [g0, g1, g2, g3].reduce((sum, g) => sum + dot3(g, g), 0);
  if (signed >= stereo.target || norm2 < 1e-10) return signed >= stereo.target - STEREO.settle.tolerance;
  const f = Math.min(maxStep, ((stereo.target - signed) * rate) / norm2) * stereo.parity;
  addScaled(i, g0, f);
  addScaled(j, g1, f);
  addScaled(k, g2, f);
  addScaled(l, g3, f);
  return false;
}
