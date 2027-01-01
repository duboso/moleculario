// Pares livres no 3D: uma gota translúcida por par, com os seus dois elétrons, na direção que a VSEPR dá.
// Um elétron sozinho tem a sua gota, ou uma de cada lado do plano se está num orbital p, e aparece sempre, como no 2D.
import { cross3, dot3 } from '../../modules/math3d.js';
import { carryLonePairs, cloudWidths, lonePairDirections, unpairedElectrons } from '../../modules/vsepr.js';
import { ELECTRON_CLOUD, LIGHT } from './light.js';
import { atomRadius } from './molecule-surface.js';
import {
  hasPairsInCloud,
  isInCloud,
  shownResonance,
  withSharedPairs,
  withoutSpreadElectrons
} from './resonance.js';

/* O lóbulo é uma gota: a superfície r = length · cos²θ, em que r é a distância à ponta e θ, o ângulo com o eixo. A ponta fica
   `sink` para dentro do átomo.
   `steps` e `halvings`: em quantas partes se divide o raio para achar a superfície e quantas vezes a parte achada é dividida
   ao meio. */
export const LOBE = {
  length: 1.15,
  sink: 0.18,
  steps: 20,
  halvings: 8
};
const ELECTRON = { radius: 0.075, spread: 0.13, distance: 0.52, color: [255, 250, 225] },
  // Sozinho, o elétron precisa ser maior para não se perder.
  SINGLE_RADIUS = 0.11;
/* Quantas vezes maiores a gota e os elétrons ficam nas esferas, que têm o tamanho inteiro dos átomos. */
const SPHERES_SCALE = 2;
const scaleOf = V => (V.style === 'sf' ? SPHERES_SCALE : 1);
/* Os pares e os elétrons sozinhos à mostra. As direções são as da geometria em repouso, calculadas uma vez; numa vibração, elas acompanham as ligações, e a
   nuvem muda de largura (`width`, 1 em repouso). */
function currentPairs(V) {
  const { atoms, bonds, restAtoms } = V;
  const mode = `${V.showResonance} ${V.style === 'waves'} ${Boolean(shownResonance(V))}`;
  if (V.lonePairs?.atoms !== restAtoms || V.lonePairs.mode !== mode) {
    const own = withSharedPairs(V, restAtoms, bonds);
    V.lonePairs = {
      atoms: restAtoms,
      mode,
      pairs: lonePairDirections(
        own.atoms,
        own.bonds,
        withoutSpreadElectrons(V, unpairedElectrons(restAtoms, bonds))
      )
    };
  }
  const { pairs } = V.lonePairs,
    shown = pair => V.showLonePairs || pair.isSingle;
  if (!pairs.some(shown)) return [];
  if (atoms === restAtoms) return pairs.filter(shown);
  const carried = carryLonePairs(pairs, restAtoms, atoms, bonds),
    widths = cloudWidths(pairs, carried, restAtoms, atoms, bonds);
  return carried.map((pair, k) => ({ ...pair, width: widths[k] })).filter(shown);
}

/* Quanto os lóbulos à mostra passam da superfície dos átomos. */
export const lonePairReach = V => (currentPairs(V).length ? scaleOf(V) * (LOBE.length - LOBE.sink) : 0);

/* Os pares livres e os elétrons sozinhos na vista: os lóbulos { x, y, z, axis, width, scale }, com o lugar da ponta, e os elétrons,
   como esferas { p, r, color, specular }. Um lóbulo `width` vezes mais largo é `width` vezes mais curto. */
export function lonePairShapes(V, { P, R }) {
  const electrons = [],
    lobes = [],
    scale = scaleOf(V);
  for (const { atom, direction, isSingle, isP, width = 1 } of currentPairs(V)) {
    let axis = R.map(row => dot3(row, direction));
    // Num orbital p, o elétron fica do lado de quem olha.
    if (isP && axis[2] < 0) axis = axis.map(x => -x);
    const p = P[atom],
      surface = atomRadius(p.a, V.style),
      along = distance => [p.x, p.y, p.z].map((v, k) => v + axis[k] * distance),
      start = Math.max(0, surface - scale * LOBE.sink),
      middle = along(surface + (scale * ELECTRON.distance) / width);
    const sides = isP ? [1, -1] : [1];
    for (const side of (isP || hasPairsInCloud(V)) && isInCloud(V, atom) ? [] : sides) {
      const [x, y, z] = along(side * start);
      lobes.push({ x, y, z, axis: axis.map(v => side * v), width, scale });
    }
    if (isSingle) {
      const [x, y, z] = middle;
      electrons.push({ p: { x, y, z }, r: scale * SINGLE_RADIUS, color: ELECTRON.color, specular: 0.3 });
      continue;
    }
    // Os dois elétrons ficam lado a lado, de frente para quem olha.
    let side = cross3(axis, [0, 0, 1]);
    const length = Math.hypot(...side);
    side = length > 1e-3 ? side.map(v => v / length) : [1, 0, 0];
    for (const s of [-1, 1]) {
      const [ex, ey, ez] = middle.map((v, k) => v + s * scale * ELECTRON.spread * side[k]);
      electrons.push({
        p: { x: ex, y: ey, z: ez },
        r: scale * ELECTRON.radius,
        color: ELECTRON.color,
        specular: 0.3
      });
    }
  }
  // Do lóbulo mais distante para o mais próximo: os translúcidos se somam na ordem certa.
  const middleZ = ({ z, axis, width }) => z + (scale * axis[2] * LOBE.length) / (2 * width);
  return { lobes: lobes.sort((a, b) => middleZ(a) - middleZ(b)), electrons };
}

/* Uma gota translúcida, mais opaca no contorno, misturada por cima do que está atrás dela no quadro já colorido. `front`: a
   profundidade da nuvem das ligações, se ela aparece; e `isInFront`, que parte da gota desenhar: a que está na frente dela ou a que
   está atrás. */
export function blendLobe(frame, lobe, front = null, isInFront = false) {
  const { project, bounds, surface, rw, sc, eyeX, Dc } = frame,
    { depth, rayX, rayY, data } = surface,
    { axis, width } = lobe,
    { steps, halvings } = LOBE,
    length = lobe.scale * LOBE.length,
    { color, opacity, rim, shade } = ELECTRON_CLOUD,
    // A esfera que tem a ponta e a outra extremidade nos polos contém a gota: r = length · cos θ. Com outra
    // largura, a esfera cresce até caber a maior das duas dimensões.
    center = length / (2 * width),
    radius = (length / 2) * Math.max(width, 1 / width),
    middle = {
      x: lobe.x + axis[0] * center,
      y: lobe.y + axis[1] * center,
      z: lobe.z + axis[2] * center
    },
    pad = (sc * radius * Dc) / Math.max(0.08, Dc - middle.z - radius) + 2,
    at = project(middle),
    box = bounds(at.x, at.y, at.x, at.y, pad),
    // O olho em relação ao meio da esfera e à ponta.
    m = [eyeX - middle.x, -middle.y, Dc - middle.z],
    o = [eyeX - lobe.x, -lobe.y, Dc - lobe.z],
    mm = dot3(m, m),
    oo = dot3(o, o),
    oAxis = dot3(o, axis);
  for (let py = box.y0; py <= box.y1; py++)
    for (let px = box.x0; px <= box.x1; px++) {
      const perUnit = 1 / Math.sqrt(rayX[px] * rayX[px] + rayY[py] * rayY[py] + Dc * Dc),
        dx = rayX[px] * perUnit,
        dy = rayY[py] * perUnit,
        dz = -Dc * perUnit,
        towards = -(m[0] * dx + m[1] * dy + m[2] * dz),
        chord = radius * radius - mm + towards * towards;
      if (chord < 0) continue;
      const half = Math.sqrt(chord),
        dAxis = dx * axis[0] + dy * axis[1] + dz * axis[2],
        od = o[0] * dx + o[1] * dy + o[2] * dz,
        isInside = t => {
          // As medidas de volta à gota em repouso.
          const raw = oAxis + t * dAxis,
            along = raw * width,
            rr = along * along + Math.max(0, oo + t * (2 * od + t) - raw * raw) / (width * width);
          return along > 0 && rr * Math.sqrt(rr) < length * along * along;
        },
        step = (2 * half) / steps;
      let k = 1;
      while (k < steps && !isInside(towards - half + k * step)) k++;
      if (k === steps) continue;
      let t = towards - half + k * step;
      for (let n = 1, part = step / 2; n <= halvings; n++, part /= 2) t += isInside(t - part) ? -part : 0;
      const idx = py * rw + px;
      if (t <= 1e-7 || t * perUnit >= depth[idx]) continue;
      if (front && t * perUnit < front[idx] !== isInFront) continue;
      // A normal é o gradiente de r³ − length · (x · eixo)².
      const hit = [o[0] + t * dx, o[1] + t * dy, o[2] + t * dz],
        raw = dot3(hit, axis),
        along = raw * width,
        across = hit.map((v, c) => (v - raw * axis[c]) / width),
        r = Math.hypot(along, ...across),
        n = across.map((v, c) => (3 * r * v) / width + (3 * r - 2 * length) * along * width * axis[c]),
        size = Math.hypot(...n) || 1,
        facing = Math.abs(n[0] * dx + n[1] * dy + n[2] * dz) / size,
        alpha = opacity + rim * (1 - facing) ** 2,
        lit = shade + (1 - shade) * Math.max(0, dot3(n, LIGHT) / size),
        j = idx * 4;
      for (let c = 0; c < 3; c++) data[j + c] += (color[c] * lit - data[j + c]) * alpha;
    }
}
