// A ressonância no 3D, quando ela está ligada: a nuvem dos elétrons que se espalham, os elétrons desemparelhados entre eles e o
// que muda nas ligações e nos pares livres. As cargas só aparecem no 2D. A regra vem de modules/resonance.js, e a forma da
// nuvem, de modules/delocalized-cloud.js.
import { delocalizedClouds, liftOf } from '../../modules/delocalized-cloud.js';
import { cross3, dot3 } from '../../modules/math3d.js';
import { resonanceHybrid } from '../../modules/resonance.js';
import { ELECTRON_CLOUD, LIGHT } from './light.js';
import { forEachMeshPixel } from './mesh-raster.js';

const ELECTRON = { radius: 0.11, color: [255, 250, 225] };
/* Numa vibração, cada ponto da nuvem acompanha os `CARRIERS` átomos mais próximos, com pesos que caem a cada `FADE` Å. */
const CARRIERS = 3,
  FADE = 0.35;

const pointOf = ({ x, y, z }) => [x, y, z];

/* O híbrido da geometria em repouso e as nuvens dele; `null` sem ressonância. */
function describe(atoms, bonds) {
  const hybrid = resonanceHybrid({
    // No 3D, todos os hidrogênios são átomos.
    atoms: atoms.map(({ el, q }, id) => ({ id, el, q, hx: 0 })),
    bonds: bonds.map(({ a, b, o }, id) => ({ id, a, b, o }))
  });
  return hybrid.bonds.size ? { hybrid, ...delocalizedClouds(atoms, bonds, hybrid) } : null;
}

/* O que mostrar da ressonância na molécula atual, ou null: desligada, sem ressonância, ou num modo sem ligações à mostra. */
export function shownResonance(V) {
  if (!V.showResonance || V.style === 'sf' || (V.potentialMode && V.potentialData)) return null;
  return hybridOf(V);
}
function hybridOf(V) {
  if (V.resonance?.atoms !== V.restAtoms)
    V.resonance = { atoms: V.restAtoms, shown: describe(V.restAtoms, V.bonds) };
  return V.resonance.shown;
}
/* Os átomos e as ligações como os pares livres os veem: o par que participa da ressonância está na ligação. */
export function withSharedPairs(V, atoms, bonds) {
  const shown = V.showResonance ? hybridOf(V) : null;
  if (!shown) return { atoms, bonds };
  const orders = bonds.map(({ o }) => o);
  for (const [id, pairs] of shown.hybrid.lonePairs)
    orders[bonds.findIndex(({ a, b }, k) => (a === id || b === id) && shown.hybrid.bonds.has(k))] += pairs;
  return {
    atoms: atoms.map((atom, id) => ({
      ...atom,
      q: (atom.q || 0) + (shown.hybrid.lonePairs.get(id) ?? 0)
    })),
    bonds: bonds.map((bond, k) => ({ ...bond, o: orders[k] }))
  };
}

/* Os elétrons sozinhos (unpairedElectrons) que ficam num átomo: os que se espalham são de delocalizedElectrons. */
export function withoutSpreadElectrons(V, unpaired) {
  const charges = shownResonance(V)?.hybrid.charges ?? [],
    spread = new Set(charges.filter(({ kind }) => kind === 'radical').flatMap(({ carriers }) => carriers));
  return new Map([...unpaired].filter(([atom]) => !spread.has(atom)));
}

/* Se o orbital p do átomo já está numa nuvem à mostra. */
export const isInCloud = (V, atom) => shownResonance(V)?.hybrid.electrons.has(atom) ?? false;

/* De onde vem a forma das nuvens: a densidade calculada ('density'), um esquema em volta das ligações ('scheme') ou os dois
   ('mixed'). */
export function cloudKind({ clouds }) {
  const hasDensity = clouds.some(({ orbitals }) => orbitals.length),
    hasScheme = clouds.some(({ tubes }) => tubes.length);
  if (hasDensity && hasScheme) return 'mixed';
  return hasDensity ? 'density' : 'scheme';
}

/* Quantas linhas inteiras tem cada ligação do híbrido. */
export const wholeLines = (shown, bond, k) => shown?.hybrid.bonds.get(k) ?? bond.o;

/* A malha da nuvem, em coordenadas da molécula; a mesma enquanto os átomos não mudam. É null numa geometria provisória, que não
   tem nuvem, e enquanto a malha é calculada (cloud.js). */
export function cloudOf(V, shown) {
  if (V.isProvisional || !shown.mesh) return null;
  if (V.atoms === V.restAtoms) return shown.mesh;
  if (shown.moved?.atoms !== V.atoms)
    shown.moved = {
      atoms: V.atoms,
      mesh: { ...shown.mesh, positions: carried(V, shown) }
    };
  return shown.moved.mesh;
}
/* Os pontos da malha levados pelos átomos que saíram do repouso. */
function carried({ atoms, restAtoms }, shown) {
  const { positions } = shown.mesh,
    count = positions.length / 3,
    moved = Float32Array.from(positions);
  shown.carriers ??= carriersOf(positions, shown.clouds, restAtoms);
  const { ids, weights } = shown.carriers,
    shifts = atoms.map(({ x, y, z }, id) => [x - restAtoms[id].x, y - restAtoms[id].y, z - restAtoms[id].z]);
  for (let i = 0; i < count; i++)
    for (let k = 0; k < CARRIERS; k++) {
      const weight = weights[CARRIERS * i + k];
      if (!weight) continue;
      const shift = shifts[ids[CARRIERS * i + k]];
      for (let axis = 0; axis < 3; axis++) moved[3 * i + axis] += weight * shift[axis];
    }
  return moved;
}
function carriersOf(positions, clouds, atoms) {
  const members = [...new Set(clouds.flatMap(cloud => cloud.atoms))],
    count = positions.length / 3,
    ids = new Uint32Array(CARRIERS * count),
    weights = new Float32Array(CARRIERS * count);
  for (let i = 0; i < count; i++) {
    const nearest = [];
    for (const id of members) {
      const { x, y, z } = atoms[id],
        distance = Math.hypot(positions[3 * i] - x, positions[3 * i + 1] - y, positions[3 * i + 2] - z);
      if (nearest.length === CARRIERS && distance >= nearest[CARRIERS - 1].distance) continue;
      nearest.push({ id, distance });
      nearest.sort((a, b) => a.distance - b.distance);
      nearest.length = Math.min(nearest.length, CARRIERS);
    }
    const shares = nearest.map(({ distance }) => Math.exp((nearest[0].distance - distance) / FADE)),
      total = shares.reduce((sum, share) => sum + share, 0);
    nearest.forEach(({ id }, k) => {
      ids[CARRIERS * i + k] = id;
      weights[CARRIERS * i + k] = shares[k] / total;
    });
  }
  return { ids, weights };
}

/* Os elétrons desemparelhados que se espalham, como esferas { p, r, color, specular }, na vista: no meio de um anel ou dentro
   da nuvem, junto do átomo no meio dos que os dividem. */
export function delocalizedElectrons(V, { P, R }, { hybrid, normals }) {
  return hybrid.charges
    .filter(({ kind }) => kind === 'radical')
    .map(({ ring, center }) => {
      let p = { x: 0, y: 0, z: 0 };
      if (ring)
        for (const id of ring) for (const axis of ['x', 'y', 'z']) p[axis] += P[id][axis] / ring.length;
      else {
        const normal = normals.get(center),
          lift = liftOf(V.atoms[center].el),
          axis = normal ? R.map(row => dot3(row, normal)) : unit(cross3(pointOf(P[center]), [0.3, 0.5, 0.8]));
        // Do lado de quem olha.
        const sign = axis[2] < 0 ? -lift : lift;
        p = {
          x: P[center].x + sign * axis[0],
          y: P[center].y + sign * axis[1],
          z: P[center].z + sign * axis[2]
        };
      }
      return { p, r: ELECTRON.radius, color: ELECTRON.color, specular: 0.3 };
    });
}
const unit = v => {
  const length = Math.hypot(...v);
  return length > 1e-6 ? v.map(x => x / length) : [0, 0, 1];
};

/* A nuvem, pelo processador, com a aparência dos pares livres, misturada por cima do que está atrás dela no quadro já
   colorido. As camadas entram na ordem da malha: todas têm a mesma cor. */
export function blendCloud(frame, mesh) {
  const { data, rayX, rayY } = frame.surface,
    { rw, Dc } = frame,
    { color, opacity, rim, shade } = ELECTRON_CLOUD;
  forEachMeshPixel(frame, mesh, (idx, _depth, nx, ny, nz) => {
    const dx = rayX[idx % rw],
      dy = rayY[(idx / rw) | 0],
      facing = Math.abs(nx * dx + ny * dy - nz * Dc) / Math.sqrt(dx * dx + dy * dy + Dc * Dc),
      alpha = opacity + rim * (1 - facing) ** 2,
      lit = shade + (1 - shade) * Math.max(0, nx * LIGHT[0] + ny * LIGHT[1] + nz * LIGHT[2]),
      j = 4 * idx;
    for (let c = 0; c < 3; c++) data[j + c] += (color[c] * lit - data[j + c]) * alpha;
  });
}
