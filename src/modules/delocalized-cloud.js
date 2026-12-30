// A nuvem dos elétrons deslocalizados: a superfície em que a densidade aproximada deles tem um certo valor.
//
// Um átomo com as ligações num plano tem o orbital p perpendicular a ele. Os orbitais p vizinhos formam duas nuvens, uma de
// cada lado do plano, e a densidade delas vem do método de Hückel (pi-electrons.js). Numa parte linear com dois sistemas
// perpendiculares, como a do íon azida e a de um di-ino, cada átomo tem dois orbitais p, e os dois sistemas juntos formam
// um cilindro.
//
// Um centro tetraédrico ou piramidal, como o S de um sulfato, não tem esse plano: ali a nuvem é um esquema, da mesma
// espessura em volta das ligações.
import { nonbondingElectrons } from './chemistry.js';
import { EL } from './elements.js';
import { isosurfaceMesh } from './isosurface.js';
import { cross3, dot3, sub3 } from './math3d.js';
import { addPiDensity, piDensityMatrix } from './pi-electrons.js';

/* A densidade na superfície, em elétrons por bohr³: a que deixa a do benzeno a 1,08 Å do plano, acima de cada C. */
const DENSITY = 0.0213;
/* Em Å: o raio da nuvem em volta das ligações de um centro sem plano e quanto ela se arredonda onde se junta a outra. */
const TUBE = { radius: 0.6, blend: 0.16 };
// Do átomo ao meio da nuvem de um lado, em Å: `base` mais `perRadius` vezes o raio de van der Waals.
const LIFT = { base: 0.41, perRadius: 0.22 };
// Abaixo disto, o seno do ângulo entre duas ligações não dá um plano.
const STRAIGHT = 0.15;
// O quanto as ligações de um átomo saem do plano (o cosseno delas com a normal; 1/3 no tetraedro) para ele não ter um.
const PYRAMIDAL = 0.25;
// Abaixo deste cosseno entre as normais, os dois lados de uma parte linear usam sistemas diferentes dela.
const SAME_PLANE = 0.75;
/* A grade: a distância entre os pontos, em Å, quantos eles podem ser e quanto ela passa dos átomos. */
const GRID = { step: 0.12, points: 260000, margin: 2 };

const pointOf = ({ x, y, z }) => [x, y, z],
  scaled = (v, k) => v.map(x => x * k),
  unit = v => scaled(v, 1 / (Math.hypot(...v) || 1)),
  isMetal = el => Boolean(EL[el]?.metal);
export const liftOf = el => LIFT.base + LIFT.perRadius * (EL[el]?.rv ?? 1.7);

/* O que as ligações de um átomo dizem do orbital p dele: { normal } ou { isSolid: true }, sem plano; vazio se não bastam. */
function orbitalAt(arms) {
  if (arms.length > 3) return { isSolid: true };
  if (arms.length < 2) return {};
  const [a, b, c] = arms,
    normal = c ? cross3(sub3(b, a), sub3(c, a)) : cross3(a, b);
  if (Math.hypot(...normal) < STRAIGHT) return {};
  const axis = unit(normal);
  return c && Math.abs(dot3(a, axis)) > PYRAMIDAL ? { isSolid: true } : { normal: axis };
}

/* A nuvem de um sistema conjugado:
     orbitals  os orbitais p, como os recebe pi-electrons.js;
     links     os pares de átomos vizinhos entre eles;
     tubes     as ligações em volta das quais a nuvem é um esquema, { from, to };
     atoms     os átomos do sistema;
     normals   Map átomo → a normal do plano dele. */
function cloudOfSystem(system, atoms, bonds, electrons, armsOf) {
  const links = new Map(),
    normals = new Map(),
    // O plano de um O ou de um S na ponta de um sistema, com o seu H ou outro grupo.
    tips = new Map(),
    solid = new Set();
  for (const k of system)
    for (const [id, to] of [
      [bonds[k].a, bonds[k].b],
      [bonds[k].b, bonds[k].a]
    ]) {
      if (!links.has(id)) links.set(id, []);
      links.get(id).push({ to, order: bonds[k].o });
    }
  for (const [id, around] of links) {
    const arms = armsOf(id),
      { normal, isSolid } = orbitalAt(arms);
    if (isSolid) solid.add(id);
    // Um O ou um S na ponta tem dois pares: participa o que estiver alinhado com o vizinho.
    else if (normal && around.length === 1 && arms.length === 2 && around[0].order === 1)
      tips.set(id, normal);
    else if (normal) normals.set(id, normal);
  }
  const linear = linearParts();
  for (const part of linear) {
    let source = [...part].flatMap(id =>
      links.get(id).flatMap(({ to }) => (normals.has(to) ? [{ id, normal: normals.get(to) }] : []))
    );
    if (!source.length)
      source = [...part].flatMap(id => (tips.has(id) ? [{ id, normal: tips.get(id) }] : []));
    const triples = [...part].flatMap(id =>
      links.get(id).filter(({ to, order }) => order === 3 && to > id && part.has(to))
    ).length;
    part.isRound =
      !source.length ||
      triples > 1 ||
      source.some(({ normal }) => Math.abs(dot3(normal, source[0].normal)) < SAME_PLANE);
    if (!source.length) {
      const [id] = part,
        [axis] = armsOf(id);
      source = [
        {
          id,
          normal: unit(cross3(axis, Math.abs(axis[0]) < 0.8 ? [1, 0, 0] : [0, 1, 0]))
        }
      ];
    }
    // As partes sem um plano próprio seguem o do vizinho mais próximo.
    for (const { id, normal } of source) {
      if (part.normals.has(id)) continue;
      part.normals.set(id, normal);
      for (const { to } of links.get(id)) if (part.has(to)) source.push({ id: to, normal });
    }
    if (!part.isRound) for (const [id, normal] of part.normals) normals.set(id, normal);
  }
  const roundOf = id => linear.find(part => part.isRound && part.has(id)),
    orbitals = [],
    flat = system.filter(k => !solid.has(bonds[k].a) && !solid.has(bonds[k].b));
  for (const id of new Set(flat.flatMap(k => [bonds[k].a, bonds[k].b]))) {
    const { el, q } = atoms[id],
      arms = armsOf(id),
      orbital = { el, arms: arms.length, at: pointOf(atoms[id]), atom: id },
      round = roundOf(id);
    // Um átomo com dois outros vizinhos fora da linha só tem um orbital p.
    if (!round || tips.has(id)) {
      const normal = round?.normals.get(id) ?? normals.get(id);
      orbitals.push({ ...orbital, normal, electrons: electrons.get(id) });
      continue;
    }
    const first = round.normals.get(id),
      second = unit(cross3(arms[0], first)),
      // Os elétrons fora das ligações σ, menos o par que um átomo na ponta tem na linha delas.
      shared = nonbondingElectrons(el, q || 0, arms.length) - (arms.length === 1 ? 2 : 0);
    for (const normal of [first, second]) orbitals.push({ ...orbital, normal, electrons: shared / 2 });
  }
  return {
    orbitals,
    links: flat.map(k => [bonds[k].a, bonds[k].b]),
    tubes: system
      .filter(k => !flat.includes(k))
      .map(k => ({
        from: pointOf(atoms[bonds[k].a]),
        to: pointOf(atoms[bonds[k].b])
      })),
    atoms: [...links.keys()],
    normals
  };

  /* Os átomos vizinhos entre si que não têm um plano próprio: os de uma parte linear e os das pontas. */
  function linearParts() {
    const seen = new Set(),
      parts = [];
    for (const start of links.keys()) {
      if (seen.has(start) || normals.has(start) || solid.has(start)) continue;
      const part = new Set([start]);
      part.normals = new Map();
      for (const id of part)
        for (const { to } of links.get(id)) if (!normals.has(to) && !solid.has(to)) part.add(to);
      for (const id of part) seen.add(id);
      parts.push(part);
    }
    return parts;
  }
}

/* As nuvens de uma estrutura, a partir do híbrido dela (resonanceHybrid), com as posições das ligações e dos átomos:
     clouds    a de cada sistema conjugado (cloudOfSystem);
     normals   Map posição do átomo → a normal do plano dele, onde há uma nuvem de cada lado. */
export function delocalizedClouds(atoms, bonds, { systems, electrons }) {
  const around = atoms.map(() => []);
  for (const { a, b } of bonds) {
    around[a].push(b);
    around[b].push(a);
  }
  // A ligação a um metal, como a do ferroceno, não conta para o plano.
  const armsOf = id =>
      around[id]
        .filter(to => !isMetal(atoms[to].el))
        .map(to => unit(sub3(pointOf(atoms[to]), pointOf(atoms[id])))),
    clouds = systems.map(system => cloudOfSystem(system, atoms, bonds, electrons, armsOf));
  return {
    clouds,
    normals: new Map(clouds.flatMap(({ normals }) => [...normals]))
  };
}

/* A superfície das nuvens, em triângulos (isosurface.js): cada sistema tem a sua grade, e as malhas são reunidas em uma. */
export function cloudMesh(clouds) {
  const meshes = clouds.map(cloud => systemMesh(cloud)),
    joined = (key, Type, shift = () => 0) => {
      const all = new Type(meshes.reduce((sum, mesh) => sum + mesh[key].length, 0));
      let at = 0;
      for (const mesh of meshes) {
        const by = shift(mesh);
        for (const value of mesh[key]) all[at++] = value + by;
      }
      return all;
    };
  let vertices = 0;
  return {
    positions: joined('positions', Float32Array),
    normals: joined('normals', Float32Array),
    indices: joined('indices', Uint32Array, ({ positions }) => {
      const before = vertices;
      vertices += positions.length / 3;
      return before;
    })
  };
}
/* A soma, em cada ponto da grade, da densidade sobre a da superfície com a dos tubos. Ela vale 1 na superfície, e o logaritmo
   a deixa quase reta de um ponto ao seguinte. */
function systemMesh(cloud) {
  const { orbitals, links, tubes } = cloud,
    points = [...orbitals.map(({ at }) => at), ...tubes.flatMap(({ from, to }) => [from, to])],
    low = [0, 1, 2].map(axis => Math.min(...points.map(p => p[axis])) - GRID.margin),
    high = [0, 1, 2].map(axis => Math.max(...points.map(p => p[axis])) + GRID.margin),
    volume = low.reduce((product, x, axis) => product * (high[axis] - x), 1),
    size = Math.max(GRID.step, Math.cbrt(volume / GRID.points)),
    counts = low.map((x, axis) => Math.ceil((high[axis] - x) / size) + 1),
    values = new Float32Array(counts[0] * counts[1] * counts[2]);
  if (orbitals.length) {
    cloud.matrix ??= piDensityMatrix(orbitals, links);
    addPiDensity(values, { low, size, counts }, orbitals, cloud.matrix, 1 / DENSITY);
  }
  for (const tube of tubes) addTube(values, { low, size, counts }, tube);
  // Longe de tudo, um valor qualquer fora da superfície.
  for (let i = 0; i < values.length; i++) values[i] = Math.log(Math.max(values[i], 1e-3));
  const [minX, minY, minZ] = low,
    [nx, ny, nz] = counts;
  return isosurfaceMesh({ minX, minY, minZ, step: size, nx, ny, nz, values });
}
/* Um tubo de pontas redondas em volta de uma ligação. */
function addTube(values, { low, size, counts }, { from, to }) {
  const along = sub3(to, from),
    squared = dot3(along, along) || 1,
    pad = TUBE.radius + 3 * TUBE.blend + size,
    first = low.map((x, axis) => Math.max(0, Math.floor((Math.min(from[axis], to[axis]) - pad - x) / size))),
    last = low.map((x, axis) =>
      Math.min(counts[axis] - 1, Math.ceil((Math.max(from[axis], to[axis]) + pad - x) / size))
    );
  for (let iz = first[2]; iz <= last[2]; iz++)
    for (let iy = first[1]; iy <= last[1]; iy++)
      for (let ix = first[0]; ix <= last[0]; ix++) {
        const x = low[0] + ix * size - from[0],
          y = low[1] + iy * size - from[1],
          z = low[2] + iz * size - from[2],
          t = Math.max(0, Math.min(1, (x * along[0] + y * along[1] + z * along[2]) / squared)),
          distance = Math.hypot(x - t * along[0], y - t * along[1], z - t * along[2]);
        values[(iz * counts[1] + iy) * counts[0] + ix] += Math.exp((TUBE.radius - distance) / TUBE.blend);
      }
}
