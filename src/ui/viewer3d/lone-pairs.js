// Pares livres no 3D: um lóbulo translúcido por par, com os seus dois elétrons, na direção que a VSEPR dá.
import { cross3, dot3 } from '../../modules/math3d.js';
import { carryLonePairs, lonePairDirections } from '../../modules/vsepr.js';
import { atomRadius } from './molecule-surface.js';

export const LOBE = { half: 0.44, width: 0.29, gap: 0.3, color: [178, 148, 255], opacity: 0.34, rim: 0.5 };
const ELECTRON = { radius: 0.075, spread: 0.12, color: [255, 250, 225] };
/* Quanto os lóbulos passam da superfície dos átomos. */
export const LONE_PAIR_REACH = LOBE.gap + LOBE.half;

/* As direções na geometria em repouso, calculadas uma vez; numa vibração, elas acompanham as ligações. */
function currentPairs(V) {
  const { atoms, bonds, restAtoms } = V;
  if (V.lonePairs?.atoms !== restAtoms)
    V.lonePairs = { atoms: restAtoms, pairs: lonePairDirections(restAtoms, bonds) };
  const { pairs } = V.lonePairs;
  return atoms === restAtoms ? pairs : carryLonePairs(pairs, restAtoms, atoms, bonds);
}

/* Os pares livres na vista: os lóbulos { x, y, z, axis } e os elétrons, como esferas { p, r, color, specular }. */
export function lonePairShapes(V, { P, R }) {
  const electrons = [],
    lobes = currentPairs(V).map(({ atom, direction }) => {
      const axis = R.map(row => dot3(row, direction)),
        p = P[atom],
        distance = atomRadius(p.a, V.style) + LOBE.gap;
      return { axis, x: p.x + axis[0] * distance, y: p.y + axis[1] * distance, z: p.z + axis[2] * distance };
    });
  for (const lobe of lobes) {
    // Os dois elétrons ficam lado a lado, de frente para quem olha.
    let side = cross3(lobe.axis, [0, 0, 1]);
    const length = Math.hypot(...side);
    side = length > 1e-3 ? side.map(x => x / length) : [1, 0, 0];
    for (const s of [-1, 1]) {
      const [x, y, z] = [lobe.x, lobe.y, lobe.z].map((v, k) => v + s * ELECTRON.spread * side[k]);
      electrons.push({ p: { x, y, z }, r: ELECTRON.radius, color: ELECTRON.color, specular: 0.3 });
    }
  }
  // Do lóbulo mais distante para o mais próximo: os translúcidos se somam na ordem certa.
  return { lobes: lobes.sort((a, b) => a.z - b.z), electrons };
}

/* Um elipsoide translúcido, mais opaco no contorno, misturado por cima do que está atrás dele no quadro já colorido. */
export function blendLobe(frame, lobe) {
  const { project, bounds, surface, rw, sc, eyeX, Dc } = frame,
    { depth, rayX, rayY, data } = surface,
    { axis } = lobe,
    pad = (sc * LOBE.half * Dc) / Math.max(0.08, Dc - lobe.z - LOBE.half) + 2,
    at = project(lobe),
    box = bounds(at.x, at.y, at.x, at.y, pad),
    short = 1 / (LOBE.width * LOBE.width),
    stretch = 1 / (LOBE.half * LOBE.half) - short,
    o = [eyeX - lobe.x, -lobe.y, Dc - lobe.z],
    oAxis = dot3(o, axis),
    c = dot3(o, o) * short + oAxis * oAxis * stretch - 1;
  for (let py = box.y0; py <= box.y1; py++)
    for (let px = box.x0; px <= box.x1; px++) {
      const rx = rayX[px],
        ry = rayY[py],
        dAxis = rx * axis[0] + ry * axis[1] - Dc * axis[2],
        dd = rx * rx + ry * ry + Dc * Dc,
        a = dd * short + dAxis * dAxis * stretch,
        b = (o[0] * rx + o[1] * ry - o[2] * Dc) * short + oAxis * dAxis * stretch,
        h = b * b - a * c;
      if (h < 0) continue;
      const t = (-b - Math.sqrt(h)) / a,
        idx = py * rw + px;
      if (t <= 1e-7 || t >= depth[idx]) continue;
      const hit = [o[0] + t * rx, o[1] + t * ry, o[2] - t * Dc],
        along = dot3(hit, axis),
        n = hit.map((v, k) => v * short + along * stretch * axis[k]),
        facing = Math.abs(n[0] * rx + n[1] * ry - n[2] * Dc) / (Math.hypot(...n) * Math.sqrt(dd)),
        alpha = LOBE.opacity + LOBE.rim * (1 - facing) ** 2,
        j = idx * 4;
      for (let k = 0; k < 3; k++) data[j + k] += (LOBE.color[k] - data[j + k]) * alpha;
    }
}
