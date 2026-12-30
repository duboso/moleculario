// A superfície de uma grade de pontos, pela divisão de cada cubo dela em seis tetraedros.

/* A superfície em que `values` passa por zero, em triângulos: { positions, normals, indices }. A grade é { minX, minY, minZ,
   step, nx, ny, nz, values }, com valores positivos dentro da superfície. As normais apontam para fora, e os vértices de cada
   triângulo, vistos de fora, giram no sentido anti-horário. */
export function isosurfaceMesh(cloud, onProgress = () => {}) {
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
  // Um triângulo, com os vértices na ordem que o deixa voltado para `outward`.
  const addTriangle = (a, b, c, outward) => {
    const [i, j, k] = [3 * a, 3 * b, 3 * c],
      ux = positions[j] - positions[i],
      uy = positions[j + 1] - positions[i + 1],
      uz = positions[j + 2] - positions[i + 2],
      vx = positions[k] - positions[i],
      vy = positions[k + 1] - positions[i + 1],
      vz = positions[k + 2] - positions[i + 2],
      facing =
        (uy * vz - uz * vy) * outward[0] +
        (uz * vx - ux * vz) * outward[1] +
        (ux * vy - uy * vx) * outward[2];
    if (facing < 0) indices.push(a, c, b);
    else indices.push(a, b, c);
  };
  // Do meio dos cantos de dentro ao meio dos de fora.
  const outwardOf = (inside, outside) => {
    const middle = corners =>
        corners
          .map(gridCoords)
          .reduce((sum, point) => sum.map((x, axis) => x + point[axis] / corners.length), [0, 0, 0]),
      from = middle(inside);
    return middle(outside).map((x, axis) => x - from[axis]);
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
    const outward = outwardOf(inside, outside);
    if (inside.length === 2) {
      const [ac, ad, bc, bd] = inside.flatMap(from => outside.map(to => vertexFor(from, to)));
      addTriangle(ac, ad, bc, outward);
      addTriangle(ad, bd, bc, outward);
      return;
    }
    const [alone, others] = inside.length === 1 ? [inside[0], outside] : [outside[0], inside];
    addTriangle(...others.map(other => vertexFor(alone, other)), outward);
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
