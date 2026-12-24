import { EL } from './elements.js';

/* ================= Mapa de potencial eletrostático =================
   Cargas parciais PEOE–Gasteiger aproximadas. A superfície é uma nuvem
   molecular suavizada, extraída de uma distribuição gaussiana aproximada
   dos átomos; cada ponto recebe a cor do potencial de Coulomb naquele local.
*/
/* Constante de Coulomb, em kcal·Å·mol⁻¹·e⁻²: N_A·e²/(4πε₀), com os valores do CODATA 2018 (referência completa nos
   créditos). */
const COULOMB = 332.06371;
const GAST = {
  H: [7.17, 6.24, -0.56],
  C3: [7.98, 9.18, 1.88],
  C2: [8.79, 9.32, 1.51],
  C1: [10.39, 9.45, 0.73],
  N3: [11.54, 10.82, 1.36],
  N2: [12.87, 11.15, 0.85],
  N1: [15.68, 11.7, -0.27],
  O3: [14.18, 12.92, 1.39],
  O2: [17.07, 13.79, 0.47],
  F: [14.66, 13.85, 2.31],
  P3: [8.9, 8.24, 0.96],
  Cl: [11, 9.69, 1.35],
  Br: [10.08, 8.47, 1.16],
  I: [9.9, 7.96, 0.96],
  S: [10.14, 9.13, 1.38],
  S2: [10.88, 9.49, 1.33],
  Si: [7.3, 6.567, 0.657]
};
/* Os grupos de oxigênios equivalentes por ressonância: os terminais de um mesmo centro, com pelo menos um O⁻ e um =O
   (carboxilato, nitro, sulfonato, sulfato, fosfato, nitrato). A carga deles é dividida igualmente. */
function resonanceOxygenGroups(model, neighbors) {
  return neighbors
    .map(edges => {
      const negative = edges.filter(
          edge => edge.terminalOxygen && model.atoms[edge.n].q === -1 && edge.o === 1
        ),
        double = edges.filter(edge => edge.terminalOxygen && !model.atoms[edge.n].q && edge.o >= 1.75);
      return negative.length && double.length ? [...negative, ...double].map(edge => edge.n) : [];
    })
    .filter(group => group.length);
}
function gasteigerType(atom, neighbors) {
  const e = atom.el,
    degree = neighbors.length,
    hasTriple = neighbors.some(x => x.o >= 2.8),
    hasDouble = neighbors.some(x => x.o >= 1.7);
  if (e === 'H') return GAST.H;
  if (e === 'C')
    return hasTriple
      ? GAST.C1
      : hasDouble
        ? GAST.C2
        : degree >= 4
          ? GAST.C3
          : degree === 3
            ? GAST.C2
            : degree === 2
              ? GAST.C1
              : null;
  if (e === 'N')
    return hasTriple
      ? GAST.N1
      : hasDouble
        ? GAST.N2
        : degree >= 3
          ? GAST.N3
          : degree === 2
            ? GAST.N2
            : degree === 1
              ? GAST.N1
              : null;
  if (e === 'O') return hasDouble ? GAST.O2 : GAST.O3;
  if (e === 'P') return GAST.P3;
  // S sp², com três direções entre ligantes e pares isolados: tiocetonas, SO₂, SO₃. O de sulfóxidos, sulfonas, ácidos
  // sulfônicos e sulfatos tem quatro e é sp³, como no RDKit.
  if (e === 'S' && hasDouble) {
    const bonding = neighbors.reduce((sum, { o }) => sum + o, 0),
      lonePairs = Math.max(0, Math.floor((6 - (atom.q || 0) - bonding) / 2));
    return degree + lonePairs === 3 ? GAST.S2 : GAST.S;
  }
  return GAST[e] || null;
}
export function calculateGasteiger(model) {
  const n = model.atoms.length,
    nb = Array.from({ length: n }, () => []);
  for (const b of model.bonds) {
    nb[b.a].push({ n: b.b, o: b.o, el: model.atoms[b.b].el });
    nb[b.b].push({ n: b.a, o: b.o, el: model.atoms[b.a].el });
  }
  // Oxigênio terminal: ligado a um só átomo além dos hidrogênios.
  const isTerminal = nb.map(edges => edges.filter(edge => edge.el !== 'H').length === 1);
  for (const edge of nb.flat()) edge.terminalOxygen = edge.el === 'O' && isTerminal[edge.n];
  const q = Float64Array.from(model.atoms, a => Number(a.q) || 0),
    chi = new Float64Array(n),
    delta = new Float64Array(n);
  const resonanceGroups = resonanceOxygenGroups(model, nb),
    resonanceOxygens = new Set();
  for (const group of resonanceGroups) {
    const total = group.reduce((sum, index) => sum + q[index], 0),
      shared = total / group.length;
    for (const index of group) {
      q[index] = shared;
      resonanceOxygens.add(index);
    }
  }
  const params = model.atoms.map((a, i) => (resonanceOxygens.has(i) ? GAST.O2 : gasteigerType(a, nb[i])));
  const unsupported = [...new Set(model.atoms.filter((a, i) => !params[i]).map(a => a.el))];
  for (let i = 0; i < n; i++)
    if (params[i]) chi[i] = params[i][0] + params[i][1] * q[i] + params[i][2] * q[i] * q[i];
  for (let iter = 1; iter <= 16; iter++) {
    delta.fill(0);
    for (const bond of model.bonds) {
      const i = bond.a,
        j = bond.b,
        pi = params[i],
        pj = params[j];
      if (!pi || !pj) continue;
      const d = chi[i] - chi[j];
      if (Math.abs(d) < 1e-12) continue;
      // A carga é transferida para o átomo mais eletronegativo; a transferência é amortecida por 2^-iter.
      const donor = d > 0 ? j : i,
        receiver = d > 0 ? i : j,
        par = params[donor];
      const denom = model.atoms[donor].el === 'H' ? 20.02 : Math.max(1, par[0] + par[1] + par[2]);
      const transfer = Math.abs(d) / denom;
      delta[donor] += transfer;
      delta[receiver] -= transfer;
    }
    const damping = Math.pow(0.5, iter);
    let maxChange = 0;
    for (let i = 0; i < n; i++)
      if (params[i]) {
        const dq = delta[i] * damping;
        q[i] += dq;
        maxChange = Math.max(maxChange, Math.abs(dq));
        const p = params[i];
        chi[i] = p[0] + p[1] * q[i] + p[2] * q[i] * q[i];
      }
    if (maxChange < 1e-5) break;
  }
  return { charges: q, unsupported };
}
function buildGaussianCloud(model, charges, onProgress = null) {
  const atoms = model.atoms,
    n = atoms.length,
    iso = 0.16;
  const sigma = atoms.map(a => Math.max(0.58, ((EL[a.el] || { rv: 1.7 }).rv + 0.45) / 1.95));
  const reach = sigma.map(s => s * Math.sqrt(-2 * Math.log(iso)));
  let minX = Infinity,
    minY = Infinity,
    minZ = Infinity,
    maxX = -Infinity,
    maxY = -Infinity,
    maxZ = -Infinity;
  for (let i = 0; i < n; i++) {
    const a = atoms[i],
      pad = reach[i] + 1.1;
    minX = Math.min(minX, a.x - pad);
    minY = Math.min(minY, a.y - pad);
    minZ = Math.min(minZ, a.z - pad);
    maxX = Math.max(maxX, a.x + pad);
    maxY = Math.max(maxY, a.y + pad);
    maxZ = Math.max(maxZ, a.z + pad);
  }
  const spanX = maxX - minX,
    spanY = maxY - minY,
    spanZ = maxZ - minZ,
    volume = spanX * spanY * spanZ;
  let step = Math.max(0.19, Math.cbrt(volume / 140000));
  let nx, ny, nz, count;
  for (let tries = 0; tries < 8; tries++) {
    nx = Math.ceil(spanX / step) + 1;
    ny = Math.ceil(spanY / step) + 1;
    nz = Math.ceil(spanZ / step) + 1;
    count = nx * ny * nz;
    if (count <= 180000) break;
    step *= Math.cbrt(count / 180000) * 1.01;
  }
  nx = Math.ceil(spanX / step) + 1;
  ny = Math.ceil(spanY / step) + 1;
  nz = Math.ceil(spanZ / step) + 1;
  const values = new Float32Array(nx * ny * nz),
    potentials = new Float32Array(nx * ny * nz),
    denom = sigma.map(s => 2 * s * s);
  for (let iz = 0; iz < nz; iz++) {
    const z = minZ + iz * step;
    for (let iy = 0; iy < ny; iy++) {
      const y = minY + iy * step,
        row = (iz * ny + iy) * nx;
      for (let ix = 0; ix < nx; ix++) {
        const x = minX + ix * step;
        let density = 0,
          potential = 0;
        for (let j = 0; j < n; j++) {
          const a = atoms[j],
            dx = x - a.x,
            dy = y - a.y,
            dz = z - a.z,
            d2 = dx * dx + dy * dy + dz * dz;
          density += Math.exp(-d2 / denom[j]);
          const q = charges[j];
          if (Math.abs(q) > 1e-8) potential += q / Math.max(0.35, Math.sqrt(d2));
        }
        const k = row + ix;
        values[k] = density - iso;
        potentials[k] = COULOMB * potential;
      }
    }
    const stride = Math.max(1, Math.floor(nz / 20));
    if (onProgress && iz % stride === 0) onProgress(Math.round(((iz + 1) / nz) * 100));
  }
  let radius = 0;
  for (let i = 0; i < n; i++)
    radius = Math.max(radius, Math.hypot(atoms[i].x, atoms[i].y, atoms[i].z) + reach[i] + 0.8);
  return { minX, minY, minZ, step, nx, ny, nz, values, potentials, radius, iso };
}
function buildIsosurfaceMesh(cloud, onProgress = null) {
  const { nx, ny, nz, step, minX, minY, minZ } = cloud,
    values = cloud.values,
    potential = cloud.potentials,
    plane = nx * ny,
    pointCount = values.length;
  const positions = [],
    normals = [],
    potentials = [],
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
    potentials.push(potential[a] + (potential[b] - potential[a]) * t);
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
    if (onProgress && z % stride === 0) onProgress(Math.round(((z + 1) / (nz - 1)) * 100));
  }
  return {
    positions: Float32Array.from(positions),
    normals: Float32Array.from(normals),
    potentials: Float32Array.from(potentials),
    indices: Uint32Array.from(indices)
  };
}
export function buildPotentialData(model, onProgress = null) {
  const { charges, unsupported } = calculateGasteiger(model);
  const cloud = buildGaussianCloud(model, charges, value => {
    if (onProgress) onProgress(Math.round(value * 0.7));
  });
  const mesh = buildIsosurfaceMesh(cloud, value => {
    if (onProgress) onProgress(70 + Math.round(value * 0.3));
  });
  return { charges, cloud: { radius: cloud.radius }, mesh, unsupported, method: 'PEOE–Gasteiger' };
}
