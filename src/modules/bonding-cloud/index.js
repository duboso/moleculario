// A nuvem dos elétrons das ligações ou de todos os de valência, com os pares livres: a superfície em que a densidade deles,
// calculada com os orbitais de orbitals.js, tem um certo valor. Os íons e as moléculas separadas são calculados um a um: entre eles
// não há ligação.
import { nonbondingElectrons } from '../chemistry.js';
import { EL } from '../elements.js';
import { isosurfaceMesh } from '../isosurface.js';
import { BOHR, ELEMENTS } from './parameters.js';

/* A densidade na superfície, em elétrons por bohr³. */
const DENSITY = 0.03;
/* Separada da σ, a nuvem π tem uma densidade menor, nesta proporção: ela é mais rala entre os átomos e, com a da σ, sairia em
   pedaços. */
const PI_PART = 0.31;
/* A grade: a distância entre os pontos, em Å, e quantos eles podem ser; e, em bohr, quanto ela passa dos átomos. */
const GRID = { step: 0.12, points: 12e6, margin: 3.4 };
/* Até onde se soma um orbital, em bohr: pelo menos `least` e, nos mais espalhados, até a gaussiana mais larga cair a
   exp(−`fall`²). */
const REACH = { least: 4.4, fall: 1.43 };
/* Numa vibração, cada ponto da nuvem acompanha os `CARRIERS` átomos mais próximos, com pesos que caem a cada `FADE` Å. */
export const CARRIERS = 3;
const FADE = 0.35;

const ROOT3 = Math.sqrt(3);

/* Os elementos ligados da molécula sem parâmetros, com que a nuvem não pode ser calculada. */
export const elementsWithoutCloud = (atoms, bonds) => [
  ...new Set(
    bonds.flatMap(({ a, b }) => [atoms[a].el, atoms[b].el]).filter(el => !Object.hasOwn(ELEMENTS, el))
  )
];

/* As partes separadas da molécula, como as recebe `valenceOrbitals`, com os índices dos átomos em `ids`. Um átomo sozinho sem
   parâmetros fica de fora. `hybrid`: o híbrido de ressonância (resonance.js), que diz que pares livres se espalham pelas ligações. */
export function cloudParts(atoms, bonds, { lonePairs, charges }) {
  const neighbors = atoms.map(() => []),
    orders = atoms.map(() => 0);
  for (const { a, b, o } of bonds) {
    neighbors[a].push(b);
    neighbors[b].push(a);
    orders[a] += o;
    orders[b] += o;
  }
  const kept = atoms.map(({ el, q }, id) =>
      EL[el]?.metal
        ? null
        : Math.floor(nonbondingElectrons(el, q || 0, orders[id]) / 2) - (lonePairs.get(id) ?? 0)
    ),
    spread = new Set(charges.filter(({ kind }) => kind === 'radical').flatMap(({ carriers }) => carriers));
  shareAmongEqualEnds(atoms, neighbors, kept);
  return connected(neighbors)
    .filter(ids => ids.length > 1 || Object.hasOwn(ELEMENTS, atoms[ids[0]].el))
    .map(ids => {
      const place = new Map(ids.map((id, k) => [id, k]));
      return {
        ids,
        atoms: ids.map(id => ({
          el: atoms[id].el,
          at: [atoms[id].x, atoms[id].y, atoms[id].z],
          q: atoms[id].q || 0
        })),
        neighbors: ids.map(id => neighbors[id].map(other => place.get(other))),
        kept: ids.map(id => kept[id]),
        isSpread: ids.some(id => spread.has(id))
      };
    });
}
/* Os átomos iguais nas pontas de um mesmo centro, como os quatro O do sulfato, ficam com a mesma parte dos pares livres, seja qual
   for a estrutura desenhada. */
function shareAmongEqualEnds(atoms, neighbors, kept) {
  const groups = new Map();
  atoms.forEach(({ el }, id) => {
    if (neighbors[id].length !== 1 || kept[id] === null) return;
    const key = `${el} ${neighbors[id][0]}`;
    groups.set(key, [...(groups.get(key) ?? []), id]);
  });
  for (const group of groups.values()) {
    const mean = group.reduce((sum, id) => sum + kept[id], 0) / group.length;
    for (const id of group) kept[id] = mean;
  }
}
function connected(neighbors) {
  const seen = new Set(),
    parts = [];
  neighbors.forEach((_, start) => {
    if (seen.has(start)) return;
    const part = [start];
    seen.add(start);
    for (const id of part)
      for (const next of neighbors[id])
        if (!seen.has(next)) {
          seen.add(next);
          part.push(next);
        }
    parts.push(part.sort((a, b) => a - b));
  });
  return parts;
}

/* A densidade em elétrons por bohr³: { nx, ny, nz, step, minX, minY, minZ, sigma, pi, lone }, em Å, com a dos orbitais σ das
   ligações, a dos π e, com `hasLonePairs`, a dos elétrons que não são delas em cada ponto. `orbitals`: o que `valenceOrbitals` dá
   para cada parte. É null se não há elétrons para mostrar. */
export function electronDensity(orbitals, hasLonePairs) {
  const shownOf = ({ electrons, free }) => electrons + (hasLonePairs ? free : 0) > 1e-6,
    solved = orbitals.filter(part => part.orbitals.some(shownOf));
  if (!solved.length) return null;
  const points = solved.flatMap(part => part.points),
    low = [0, 1, 2].map(k => Math.min(...points.map(p => p[k])) - GRID.margin),
    size = [0, 1, 2].map(k => Math.max(...points.map(p => p[k])) + GRID.margin - low[k]),
    step = Math.max(GRID.step / BOHR, Math.cbrt((size[0] * size[1] * size[2]) / GRID.points)),
    counts = size.map(length => Math.ceil(length / step) + 1),
    total = counts[0] * counts[1] * counts[2],
    grid = { low, step, counts },
    sigma = new Float32Array(total),
    pi = new Float32Array(total),
    lone = hasLonePairs ? new Float32Array(total) : null,
    amplitude = new Float32Array(total);
  for (const { points: centers, functions, of, orbitals: all } of solved) {
    const near = centers.map((center, atom) =>
      valuesAround(
        center,
        of[atom].map(k => functions[k]),
        grid
      )
    );
    for (const { coefficients, atoms, electrons, free, isPi } of all.filter(shownOf)) {
      for (const atom of atoms) {
        const { at, values, width } = near[atom],
          own = of[atom].map(k => coefficients[k]);
        for (let i = 0, v = 0; i < at.length; i++) {
          let sum = 0;
          for (let k = 0; k < width; k++) sum += own[k] * values[v++];
          amplitude[at[i]] += sum;
        }
      }
      const density = isPi ? pi : sigma;
      for (const atom of atoms)
        for (const i of near[atom].at) {
          if (!amplitude[i]) continue;
          const square = amplitude[i] * amplitude[i];
          density[i] += electrons * square;
          if (lone) lone[i] += free * square;
          amplitude[i] = 0;
        }
    }
  }
  const [nx, ny, nz] = counts,
    [minX, minY, minZ] = low.map(x => x * BOHR);
  return { nx, ny, nz, step: step * BOHR, minX, minY, minZ, sigma, pi, lone };
}
/* Os orbitais da base de um átomo nos pontos da grade em volta dele: { at, values, width }, com os índices dos pontos e, em
   seguida, os `width` valores de cada um. */
function valuesAround(center, functions, { low, step, counts }) {
  const widest = Math.min(...functions.flatMap(({ gaussians }) => gaussians.map(([exponent]) => exponent))),
    reach = Math.max(REACH.least, REACH.fall / Math.sqrt(widest)),
    first = center.map((x, k) => Math.max(0, Math.ceil((x - reach - low[k]) / step))),
    last = center.map((x, k) => Math.min(counts[k] - 1, Math.floor((x + reach - low[k]) / step))),
    shells = functions.filter(({ m }) => m === 0),
    at = [],
    values = [];
  for (let iz = first[2]; iz <= last[2]; iz++)
    for (let iy = first[1]; iy <= last[1]; iy++)
      for (let ix = first[0]; ix <= last[0]; ix++) {
        const x = low[0] + ix * step - center[0],
          y = low[1] + iy * step - center[1],
          z = low[2] + iz * step - center[2],
          r2 = x * x + y * y + z * z;
        if (r2 > reach * reach) continue;
        at.push((iz * counts[1] + iy) * counts[0] + ix);
        for (const { l, gaussians } of shells) {
          let radial = 0;
          for (const [exponent, weight] of gaussians) radial += weight * Math.exp(-exponent * r2);
          // Na ordem das funções de ANGULAR (orbitals.js).
          if (l === 0) values.push(radial);
          else if (l === 1) values.push(radial * x, radial * y, radial * z);
          else
            values.push(
              radial * x * y,
              radial * x * z,
              radial * y * z,
              (radial * (x * x - y * y)) / 2,
              (radial * (2 * z * z - x * x - y * y)) / (2 * ROOT3)
            );
        }
      }
  return { at: Uint32Array.from(at), values: Float32Array.from(values), width: functions.length };
}

/* As malhas da nuvem, { positions, normals, indices, shares, free, carriers }, com a parte π da densidade em cada vértice
   (`shares`), a dos pares livres (`free`) e os átomos que ele acompanha numa vibração (`carriers`): uma só ou, com `isSplit`, a da
   densidade σ, a da π e a dos pares livres, se estão em `density`. */
export function cloudMeshes(parts, density, isSplit) {
  if (!density) return [];
  const { sigma, pi, lone } = density,
    members = parts
      .filter(({ ids }) => lone || ids.length > 1)
      .flatMap(({ ids, atoms }) => ids.map((id, k) => ({ id, at: atoms[k].at }))),
    meshOf = (values, level, sharesOf) => {
      const mesh = isosurfaceMesh({ ...density, values: values.map(x => x - level) });
      return { ...mesh, ...sharesOf(mesh), carriers: carriersOf(mesh.positions, members) };
    },
    filled = ({ positions }, value) => new Float32Array(positions.length / 3).fill(value),
    only = (share, free) => mesh => ({ shares: filled(mesh, share), free: filled(mesh, free) });
  if (isSplit)
    return [
      meshOf(sigma, DENSITY, only(0, 0)),
      meshOf(pi, DENSITY * PI_PART, only(1, 0)),
      ...(lone ? [meshOf(lone, DENSITY, only(0, 1))] : [])
    ].filter(({ indices }) => indices.length);
  const all = sigma.map((x, i) => x + pi[i] + (lone?.[i] ?? 0));
  return [
    meshOf(all, DENSITY, mesh => ({
      shares: sharesAt(mesh.positions, pi, all, density),
      free: lone ? sharesAt(mesh.positions, lone, all, density) : filled(mesh, 0)
    }))
  ];
}
/* Quanto da densidade `all` é de `own` em cada vértice, interpolado entre os oito pontos da grade em volta. */
function sharesAt(positions, own, all, { nx, ny, step, minX, minY, minZ }) {
  const shares = new Float32Array(positions.length / 3),
    low = [minX, minY, minZ];
  for (let vertex = 0; vertex < shares.length; vertex++) {
    const place = low.map((x, axis) => (positions[3 * vertex + axis] - x) / step),
      corner = place.map(Math.floor);
    let part = 0,
      whole = 0;
    for (let k = 0; k < 8; k++) {
      const shift = [k & 1, (k >> 1) & 1, k >> 2],
        weight = shift.reduce((product, isNext, axis) => {
          const along = place[axis] - corner[axis];
          return product * (isNext ? along : 1 - along);
        }, 1),
        at = ((corner[2] + shift[2]) * ny + corner[1] + shift[1]) * nx + corner[0] + shift[0];
      if (!weight) continue;
      part += weight * own[at];
      whole += weight * all[at];
    }
    shares[vertex] = whole ? part / whole : 0;
  }
  return shares;
}
/* Os átomos que cada ponto acompanha: { ids, weights }, com `CARRIERS` de cada por ponto. */
function carriersOf(positions, members) {
  const count = positions.length / 3,
    ids = new Uint32Array(CARRIERS * count),
    weights = new Float32Array(CARRIERS * count),
    nearest = new Int32Array(CARRIERS),
    distances = new Float64Array(CARRIERS);
  for (let i = 0; i < count; i++) {
    nearest.fill(-1);
    distances.fill(Infinity);
    members.forEach(({ at }, k) => {
      const distance = Math.hypot(
        positions[3 * i] - at[0],
        positions[3 * i + 1] - at[1],
        positions[3 * i + 2] - at[2]
      );
      let place = CARRIERS;
      while (place > 0 && distance < distances[place - 1]) place--;
      if (place === CARRIERS) return;
      for (let n = CARRIERS - 1; n > place; n--) {
        distances[n] = distances[n - 1];
        nearest[n] = nearest[n - 1];
      }
      distances[place] = distance;
      nearest[place] = k;
    });
    const shares = Array.from(distances, distance => Math.exp((distances[0] - distance) / FADE)),
      total = shares.reduce((sum, share) => sum + share, 0);
    nearest.forEach((k, n) => {
      if (k < 0) return;
      ids[CARRIERS * i + n] = members[k].id;
      weights[CARRIERS * i + n] = shares[n] / total;
    });
  }
  return { ids, weights };
}
