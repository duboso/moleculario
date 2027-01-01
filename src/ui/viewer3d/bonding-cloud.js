// A nuvem dos elétrons, no estilo "Elétrons como ondas": o que calcular, as malhas à mostra e o desenho delas pelo
// processador. A forma vem de modules/bonding-cloud/, num worker (cloud.js).
import { CARRIERS, cloudParts } from '../../modules/bonding-cloud/index.js';
import { BONDING_CLOUD, ELECTRON_CLOUD, LIGHT } from './light.js';
import { forEachMeshPixel } from './mesh-raster.js';
import { hasPairsInCloud, resonanceOf } from './resonance.js';

/* As partes da molécula e as malhas já calculadas, por tipo (`meshKind`); `null` quando o estilo é outro ou o
   mapa de potencial está no lugar. */
export function shownCloud(V) {
  if (V.style !== 'waves' || (V.potentialMode && V.potentialData)) return null;
  if (V.bondingCloud?.atoms !== V.restAtoms)
    V.bondingCloud = {
      atoms: V.restAtoms,
      parts: cloudParts(V.restAtoms, V.bonds, resonanceOf(V).hybrid),
      meshes: {}
    };
  return V.bondingCloud;
}
/* O tipo de malha que as opções pedem: uma só ou uma para cada tipo de orbital, com os pares livres ou sem eles. */
export const meshKind = V =>
  (V.cloudColors === 'split' ? 'split' : 'whole') + (hasPairsInCloud(V) ? ' with pairs' : '');
/* Se a nuvem que o estilo pede ainda não tem as malhas. */
export function isCloudPending(V) {
  const shown = shownCloud(V);
  return Boolean(shown) && !shown.hasFailed && !cloudOf(V);
}

/* As malhas à mostra, { meshes, tint, piTint, opacity }, em coordenadas da molécula; as mesmas enquanto os átomos não mudam. É null
   numa geometria provisória, que não tem nuvem, e enquanto elas são calculadas. */
export function cloudOf(V) {
  const shown = V.isProvisional ? null : shownCloud(V),
    still = shown?.meshes[meshKind(V)];
  if (!still) return null;
  if (V.atoms !== V.restAtoms && (shown.moved?.atoms !== V.atoms || shown.moved.still !== still))
    shown.moved = {
      atoms: V.atoms,
      still,
      meshes: still.map(mesh => ({ ...mesh, positions: carried(V, mesh) }))
    };
  const isPlain = V.cloudColors === 'one';
  return {
    meshes: V.atoms === V.restAtoms ? still : shown.moved.meshes,
    tint: isPlain ? ELECTRON_CLOUD.color : BONDING_CLOUD.sigma,
    piTint: isPlain ? ELECTRON_CLOUD.color : BONDING_CLOUD.pi,
    opacity: V.cloudOpacity[V.bg]
  };
}
/* Os pontos da malha levados pelos átomos que saíram do repouso. */
function carried({ atoms, restAtoms }, { positions, carriers: { ids, weights } }) {
  const moved = Float32Array.from(positions),
    shifts = atoms.map(({ x, y, z }, id) => [x - restAtoms[id].x, y - restAtoms[id].y, z - restAtoms[id].z]);
  for (let i = 0; i < ids.length; i++) {
    const shift = shifts[ids[i]],
      at = 3 * Math.floor(i / CARRIERS);
    for (let axis = 0; axis < 3; axis++) moved[at + axis] += weights[i] * shift[axis];
  }
  return moved;
}

/* As camadas da nuvem no quadro, pelo processador: de cada malha, só a que está na frente em cada pixel. Uma malha não aparece
   através da anterior. Devolve { layers, front }: as camadas { depth, look } e a profundidade da mais próxima. Em `look`, cinco
   números por pixel: a normal, a parte π e a dos pares livres. */
const LOOK = 5;
export function cloudLayers(frame, { meshes }) {
  let front = frame.surface.depth;
  const layers = meshes.map(mesh => {
    const depth = Float32Array.from(front),
      look = new Float32Array(LOOK * depth.length),
      behind = front;
    forEachMeshPixel(
      frame,
      { ...mesh, values: mesh.shares, others: mesh.free },
      (idx, distance, nx, ny, nz, share, free) => {
        depth[idx] = distance;
        look.set([nx, ny, nz, share, free], LOOK * idx);
      },
      depth
    );
    front = depth;
    return { depth, look, behind };
  });
  return { layers, front };
}
/* Mistura as camadas por cima do que está atrás delas no quadro já colorido. */
export function blendCloud(frame, { layers }, { tint, piTint, opacity }) {
  const { data, rayX, rayY } = frame.surface,
    { rw, Dc } = frame,
    { rim, shade, piFrom, piTo, loneFrom, loneTo } = BONDING_CLOUD,
    between = (x, from, to) => {
      const t = Math.min(1, Math.max(0, (x - from) / (to - from)));
      return t * t * (3 - 2 * t);
    };
  for (const { depth, look, behind } of layers)
    for (let idx = 0; idx < depth.length; idx++) {
      if (depth[idx] === behind[idx]) continue;
      const [nx, ny, nz, share, free] = look.subarray(LOOK * idx, LOOK * (idx + 1)),
        dx = rayX[idx % rw],
        dy = rayY[(idx / rw) | 0],
        facing = Math.abs(nx * dx + ny * dy - nz * Dc) / Math.sqrt(dx * dx + dy * dy + Dc * Dc),
        alpha = opacity + (Math.min(1, opacity + rim) - opacity) * (1 - facing) ** 2,
        lit = shade + (1 - shade) * Math.max(0, nx * LIGHT[0] + ny * LIGHT[1] + nz * LIGHT[2]),
        part = between(share, piFrom, piTo),
        lone = between(free, loneFrom, loneTo),
        j = 4 * idx;
      for (let c = 0; c < 3; c++) {
        const bonding = tint[c] + (piTint[c] - tint[c]) * part,
          color = bonding + (ELECTRON_CLOUD.color[c] - bonding) * lone;
        data[j + c] += (color * lit - data[j + c]) * alpha;
      }
    }
}
