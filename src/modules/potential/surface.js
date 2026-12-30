// A superfície do mapa: a de densidade eletrônica 0,001 e/bohr³, aproximada por uma soma de densidades atômicas esféricas.
import { EL } from '../elements.js';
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
/* A superfície em que `values` passa por zero, em triângulos: { positions, normals, indices }. */
function isosurfaceMesh(cloud, onProgress) {
  const { nx, ny, nz, step, minX, minY, minZ } = cloud,
    values = cloud.values,
    plane = nx * ny,
    pointCount = values.length;
  const positions = [],
    normals = [],
    indices = [],
    edgeCache = new Map(),
    gradientCache = new Map();
  const tetrahedra = [
    [0, 5, 1, 6],
    [0, 1, 2, 6],
    [0, 2, 3, 6],
    [0, 3, 7, 6],
    [0, 7, 4, 6],
    [0, 4, 5, 6]
  ];
  const gridCoords = index => {
    const z = Math.floor(index / plane),
      rem = index - z * plane,
      y = Math.floor(rem / nx),
      x = rem - y * nx;
    return [minX + x * step, minY + y * step, minZ + z * step];
  };
  const gradientAt = index => {
    if (gradientCache.has(index)) return gradientCache.get(index);
    const z = Math.floor(index / plane),
      rem = index - z * plane,
      y = Math.floor(rem / nx),
      x = rem - y * nx;
    const xm = x > 0 ? index - 1 : index,
      xp = x + 1 < nx ? index + 1 : index;
    const ym = y > 0 ? index - nx : index,
      yp = y + 1 < ny ? index + nx : index;
    const zm = z > 0 ? index - plane : index,
      zp = z + 1 < nz ? index + plane : index;
    const gx = xp === xm ? 0 : (values[xp] - values[xm]) / ((xp === index || xm === index ? 1 : 2) * step);
    const gy = yp === ym ? 0 : (values[yp] - values[ym]) / ((yp === index || ym === index ? 1 : 2) * step);
    const gz = zp === zm ? 0 : (values[zp] - values[zm]) / ((zp === index || zm === index ? 1 : 2) * step);
    const gradient = [gx, gy, gz];
    gradientCache.set(index, gradient);
    return gradient;
  };
  const vertexFor = (a, b) => {
    const lo = Math.min(a, b),
      hi = Math.max(a, b),
      key = lo * pointCount + hi,
      cached = edgeCache.get(key);
    if (cached !== undefined) return cached;
    const va = values[a],
      vb = values[b],
      t = Math.max(0, Math.min(1, va / (va - vb))),
      ca = gridCoords(a),
      cb = gridCoords(b),
      ga = gradientAt(a),
      gb = gradientAt(b);
    const index = positions.length / 3;
    positions.push(ca[0] + (cb[0] - ca[0]) * t, ca[1] + (cb[1] - ca[1]) * t, ca[2] + (cb[2] - ca[2]) * t);
    const gx = -(ga[0] + (gb[0] - ga[0]) * t),
      gy = -(ga[1] + (gb[1] - ga[1]) * t),
      gz = -(ga[2] + (gb[2] - ga[2]) * t),
      length = Math.hypot(gx, gy, gz) || 1;
    normals.push(gx / length, gy / length, gz / length);
    edgeCache.set(key, index);
    return index;
  };
  const polygonize = (corners, tetra) => {
    const inside = [],
      outside = [];
    for (const corner of tetra) {
      const index = corners[corner];
      if (values[index] >= 0) inside.push(index);
      else outside.push(index);
    }
    if (!inside.length || !outside.length) return;
    if (inside.length === 1) {
      indices.push(
        vertexFor(inside[0], outside[0]),
        vertexFor(inside[0], outside[1]),
        vertexFor(inside[0], outside[2])
      );
    } else if (inside.length === 3) {
      indices.push(
        vertexFor(outside[0], inside[0]),
        vertexFor(outside[0], inside[2]),
        vertexFor(outside[0], inside[1])
      );
    } else {
      const ac = vertexFor(inside[0], outside[0]),
        ad = vertexFor(inside[0], outside[1]);
      const bc = vertexFor(inside[1], outside[0]),
        bd = vertexFor(inside[1], outside[1]);
      indices.push(ac, ad, bc, ad, bd, bc);
    }
  };
  const stride = Math.max(1, Math.floor((nz - 1) / 20));
  for (let z = 0; z < nz - 1; z++) {
    const zOffset = z * plane,
      nextZ = zOffset + plane;
    for (let y = 0; y < ny - 1; y++) {
      const row = zOffset + y * nx,
        nextRow = nextZ + y * nx;
      for (let x = 0; x < nx - 1; x++) {
        const base = row + x,
          corners = [
            base,
            base + 1,
            base + nx + 1,
            base + nx,
            nextRow + x,
            nextRow + x + 1,
            nextRow + x + nx + 1,
            nextRow + x + nx
          ];
        let low = Infinity,
          high = -Infinity;
        for (const index of corners) {
          const value = values[index];
          low = Math.min(low, value);
          high = Math.max(high, value);
        }
        if (low >= 0 || high < 0) continue;
        for (const tet of tetrahedra) polygonize(corners, tet);
      }
    }
    if (z % stride === 0) onProgress(Math.round(((z + 1) / (nz - 1)) * 100));
  }
  return {
    positions: Float32Array.from(positions),
    normals: Float32Array.from(normals),
    indices: Uint32Array.from(indices)
  };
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
