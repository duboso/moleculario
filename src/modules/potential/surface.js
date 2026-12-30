// A superfície do mapa: a de densidade eletrônica 0,001 e/bohr³, aproximada por uma soma de densidades atômicas esféricas.
import { EL } from '../elements.js';
import { isosurfaceMesh } from '../isosurface.js';
import { SURFACE } from './parameters.js';

// O raio do átomo sozinho e o decaimento da sua densidade, em Å. Sem ajuste para o elemento, a superfície passa um pouco
// além do raio de van der Waals.
const shapeOf = el => SURFACE[el] ?? { radius: (EL[el]?.rv ?? 1.7) + 0.3, decay: 0.3 };

// Uma grade de pontos com o logaritmo da soma das densidades, que é zero na superfície e varia quase em linha reta perto dela.
function densityGrid({ atoms }, onProgress) {
  const shapes = atoms.map(({ el }) => shapeOf(el)),
    n = atoms.length;
  let minX = Infinity,
    minY = Infinity,
    minZ = Infinity,
    maxX = -Infinity,
    maxY = -Infinity,
    maxZ = -Infinity;
  for (let i = 0; i < n; i++) {
    const { x, y, z } = atoms[i],
      pad = shapes[i].radius + 1.1;
    minX = Math.min(minX, x - pad);
    minY = Math.min(minY, y - pad);
    minZ = Math.min(minZ, z - pad);
    maxX = Math.max(maxX, x + pad);
    maxY = Math.max(maxY, y + pad);
    maxZ = Math.max(maxZ, z + pad);
  }
  const spans = [maxX - minX, maxY - minY, maxZ - minZ],
    sizeAt = step => spans.map(span => Math.ceil(span / step) + 1);
  let step = Math.max(0.19, Math.cbrt((spans[0] * spans[1] * spans[2]) / 140000));
  while (sizeAt(step).reduce((product, size) => product * size) > 180000) step *= 1.03;
  const [nx, ny, nz] = sizeAt(step),
    values = new Float32Array(nx * ny * nz),
    stride = Math.max(1, Math.floor(nz / 20));
  for (let iz = 0; iz < nz; iz++) {
    const z = minZ + iz * step;
    for (let iy = 0; iy < ny; iy++) {
      const y = minY + iy * step,
        row = (iz * ny + iy) * nx;
      for (let ix = 0; ix < nx; ix++) {
        const x = minX + ix * step;
        let density = Number.MIN_VALUE;
        for (let j = 0; j < n; j++) {
          const a = atoms[j],
            { radius, decay } = shapes[j],
            dx = x - a.x,
            dy = y - a.y,
            dz = z - a.z;
          density += Math.exp((radius - Math.sqrt(dx * dx + dy * dy + dz * dz)) / decay);
        }
        values[row + ix] = Math.log(density);
      }
    }
    if (iz % stride === 0) onProgress(Math.round(((iz + 1) / nz) * 100));
  }
  return { minX, minY, minZ, step, nx, ny, nz, values };
}
/* A malha da superfície e o raio da esfera, em torno da origem, que a contém: { mesh, radius }. */
export function molecularSurface(model, onProgress) {
  const grid = densityGrid(model, value => onProgress(Math.round(value * 0.7))),
    mesh = isosurfaceMesh(grid, value => onProgress(70 + Math.round(value * 0.3))),
    radius = Math.max(
      ...model.atoms.map(({ el, x, y, z }) => Math.hypot(x, y, z) + shapeOf(el).radius + 0.8)
    );
  return { mesh, radius };
}
