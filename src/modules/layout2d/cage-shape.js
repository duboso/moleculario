// Forma 3D de uma gaiola (sistema de anéis com pontes e os seus substituintes diretos), em comprimentos de ligação, para o
// desenho em perspectiva. É uma forma de desenho, com todas as ligações iguais, e não a geometria calculada para o
// visualizador 3D: distâncias entre vizinhos e entre vizinhos do mesmo átomo, átomos trigonais e ligações duplas planos,
// configurações dadas e afastamento dos demais. Cada restrição é corrigida por vez, a partir de várias posições
// pseudoaleatórias, e ficam as formas diferentes de menor resíduo: as que as restrições não distinguem, como duas pontes do
// mesmo lado ou de lados opostos.
import { createSeededRandom } from '../graph.js';
import { cross3, dot3, hypot3, sub3 } from '../math3d.js';
import { CAGE_SHAPE } from './parameters.js';

const { PI } = Math;

// Ângulo ideal entre dois vizinhos de um átomo: o do menor anel que contém os três, até o ideal da hibridização.
function idealAngle(rings, trigonal, linear, a, c, b) {
  if (linear) return PI;
  const free = trigonal ? (2 * PI) / 3 : Math.acos(-1 / 3);
  const sizes = rings
    .filter(ring => {
      const k = ring.indexOf(c);
      if (k < 0) return false;
      const around = [ring[(k + 1) % ring.length], ring[(k + ring.length - 1) % ring.length]];
      return around.includes(a) && around.includes(b);
    })
    .map(ring => PI - (2 * PI) / ring.length);
  return Math.min(free, ...sizes);
}

/* `atoms`: { linear, stereo }, com `stereo` = { parity, refs } nos índices locais; `bonds`: { a, b, o }; `rings`: listas de
   índices; `starts`: o número de posições de partida. Devolve as formas, da de menor resíduo à de maior: listas de posições
   [x, y, z], com y para cima. */
export function cageShapes(atoms, bonds, rings, starts = CAGE_SHAPE.starts) {
  const n = atoms.length,
    neighbors = atoms.map(() => []);
  for (const { a, b, o } of bonds) {
    neighbors[a].push({ to: b, o });
    neighbors[b].push({ to: a, o });
  }
  const trigonal = neighbors.map(list => list.some(({ o }) => o === 2 || o === 1.5) && list.length <= 3);
  const distances = [],
    known = new Set(),
    fix = (a, b, length, weight) => {
      const key = Math.min(a, b) * n + Math.max(a, b);
      if (known.has(key)) return;
      known.add(key);
      distances.push({ a, b, length, weight });
    };
  for (const { a, b } of bonds) fix(a, b, 1, 1);
  const angles = [];
  neighbors.forEach((list, c) =>
    list.forEach(({ to: a }, k) =>
      list.slice(k + 1).forEach(({ to: b }) => {
        angles.push([a, b, 2 * Math.sin(idealAngle(rings, trigonal[c], atoms[c].linear, a, c, b) / 2)]);
      })
    )
  );
  // Dois átomos com dois vizinhos em comum (anel de quatro) ficam à menor das distâncias.
  for (const [a, b, length] of angles.sort((p, q) => p[2] - q[2])) fix(a, b, length, CAGE_SHAPE.angleWeight);
  const apart = [];
  for (let a = 0; a < n; a++) for (let b = a + 1; b < n; b++) if (!known.has(a * n + b)) apart.push([a, b]);

  // Quatro átomos no mesmo plano: um centro trigonal com os vizinhos e as duas pontas de uma ligação dupla.
  const planar = [];
  neighbors.forEach((list, c) => {
    if (trigonal[c] && list.length === 3) planar.push([c, ...list.map(({ to }) => to)]);
  });
  for (const { a, b, o } of bonds)
    if ((o === 2 || o === 1.5) && trigonal[a] && trigonal[b])
      for (const { to: x } of neighbors[a])
        for (const { to: y } of neighbors[b]) if (x !== b && y !== a && x !== y) planar.push([x, a, b, y]);
  // Configurações: o volume orientado dos vizinhos (com o centro no lugar do hidrogênio) tem o sinal da paridade.
  const chiral = atoms.flatMap(({ stereo }, c) =>
    stereo ? [{ members: stereo.refs.map(ref => ref ?? c), parity: stereo.parity }] : []
  );

  const found = [];
  const random = createSeededRandom(CAGE_SHAPE.seed);
  for (let start = 0; start < starts; start++) {
    const side = Math.cbrt(n) * CAGE_SHAPE.startSize,
      x = Float64Array.from({ length: 3 * n }, () => random() * side);
    for (let step = 0; step < CAGE_SHAPE.steps; step++) {
      for (const { a, b, length, weight } of distances) moveToDistance(x, a, b, length, weight / 2);
      for (const [a, b] of apart)
        if (isWithin(x, a, b, CAGE_SHAPE.apart))
          moveToDistance(x, a, b, CAGE_SHAPE.apart, CAGE_SHAPE.apartWeight);
      for (const members of planar) volumeOf(x, members, 0);
      for (const { members, parity } of chiral)
        if (volumeOf(x, members) * parity < CAGE_SHAPE.chiralVolume)
          volumeOf(x, members, parity * CAGE_SHAPE.chiralVolume);
    }
    let residue = 0;
    for (const { a, b, length } of distances) residue += (separation(x, a, b) - length) ** 2;
    for (const [a, b] of apart)
      residue += CAGE_SHAPE.apartWeight * Math.max(0, CAGE_SHAPE.apart - separation(x, a, b)) ** 2;
    for (const members of planar) residue += volumeOf(x, members) ** 2;
    for (const { members, parity } of chiral) if (volumeOf(x, members) * parity <= 0) residue += 1;
    found.push({ residue, x });
  }
  // Entre resíduos iguais, a menos do erro numérico, vale a ordem em que as formas foram achadas.
  const byResidue = ({ residue }) => Math.round(residue / CAGE_SHAPE.residueError);
  found.sort((a, b) => byResidue(a) - byResidue(b));
  const shapes = [];
  for (const { residue, x } of found) {
    if (residue > found[0].residue + CAGE_SHAPE.sameResidue || shapes.length === CAGE_SHAPE.most) break;
    const lengths = apart.map(([a, b]) => separation(x, a, b)),
      isKnown = shapes.some(
        shape =>
          lengths.reduce((sum, length, k) => sum + (length - shape.lengths[k]) ** 2, 0) <
          CAGE_SHAPE.sameShape ** 2 * lengths.length
      );
    if (!isKnown) shapes.push({ x, lengths });
  }
  return shapes.map(({ x }) => atoms.map((_, i) => [x[3 * i], x[3 * i + 1], x[3 * i + 2]]));
}

/* Volume orientado (seis vezes o do tetraedro) de quatro pontos [x, y, z]. */
export const orientedVolume = (x, [a, b, c, d]) =>
  dot3(sub3(x[a], x[d]), cross3(sub3(x[b], x[d]), sub3(x[c], x[d])));

// Durante o cálculo, `x` é uma lista só, com as três coordenadas de cada ponto em seguida, e as contas são feitas com
// números soltos: elas se repetem milhões de vezes.
const separation = (x, a, b) =>
  hypot3(x[3 * a] - x[3 * b], x[3 * a + 1] - x[3 * b + 1], x[3 * a + 2] - x[3 * b + 2]);
// Se dois pontos estão a menos de `reach`. A maioria dos pares está longe, o que uma só coordenada costuma mostrar.
function isWithin(x, a, b, reach) {
  const dx = x[3 * a] - x[3 * b],
    dy = x[3 * a + 1] - x[3 * b + 1],
    dz = x[3 * a + 2] - x[3 * b + 2];
  if (Math.abs(dx) >= reach || Math.abs(dy) >= reach || Math.abs(dz) >= reach) return false;
  return hypot3(dx, dy, dz) < reach;
}
function moveToDistance(x, a, b, length, weight) {
  const i = 3 * a,
    j = 3 * b,
    dx = x[j] - x[i],
    dy = x[j + 1] - x[i + 1],
    dz = x[j + 2] - x[i + 2],
    current = hypot3(dx, dy, dz) || 1e-6,
    k = (weight * (current - length)) / current;
  x[i] += k * dx;
  x[i + 1] += k * dy;
  x[i + 2] += k * dz;
  x[j] -= k * dx;
  x[j + 1] -= k * dy;
  x[j + 2] -= k * dz;
}
// O volume orientado dos quatro átomos e, com `target`, o menor deslocamento que o aproxima desse valor.
function volumeOf(x, members, target = null) {
  const a = 3 * members[0],
    b = 3 * members[1],
    c = 3 * members[2],
    d = 3 * members[3],
    ux = x[a] - x[d],
    uy = x[a + 1] - x[d + 1],
    uz = x[a + 2] - x[d + 2],
    vx = x[b] - x[d],
    vy = x[b + 1] - x[d + 1],
    vz = x[b + 2] - x[d + 2],
    wx = x[c] - x[d],
    wy = x[c + 1] - x[d + 1],
    wz = x[c + 2] - x[d + 2],
    // O gradiente em relação a cada ponto.
    ax = vy * wz - vz * wy,
    ay = vz * wx - vx * wz,
    az = vx * wy - vy * wx,
    volume = ux * ax + uy * ay + uz * az;
  if (target === null) return volume;
  const bx = wy * uz - wz * uy,
    by = wz * ux - wx * uz,
    bz = wx * uy - wy * ux,
    cx = uy * vz - uz * vy,
    cy = uz * vx - ux * vz,
    cz = ux * vy - uy * vx,
    dx = -(ax + bx + cx),
    dy = -(ay + by + cy),
    dz = -(az + bz + cz),
    size =
      ax * ax +
      ay * ay +
      az * az +
      (bx * bx + by * by + bz * bz) +
      (cx * cx + cy * cy + cz * cz) +
      (dx * dx + dy * dy + dz * dz);
  if (size < 1e-9) return volume;
  const k = (CAGE_SHAPE.volumeStep * (target - volume)) / size;
  x[a] += k * ax;
  x[a + 1] += k * ay;
  x[a + 2] += k * az;
  x[b] += k * bx;
  x[b + 1] += k * by;
  x[b + 2] += k * bz;
  x[c] += k * cx;
  x[c + 1] += k * cy;
  x[c + 2] += k * cz;
  x[d] += k * dx;
  x[d + 1] += k * dy;
  x[d + 2] += k * dz;
  return volume;
}
