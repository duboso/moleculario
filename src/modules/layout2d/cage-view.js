// A vista de uma gaiola que fica mais legível no papel. Cada direção de observação recebe um custo, medido no desenho
// projetado: átomos que se confundem ou encostam numa ligação, ligações curtas demais, ângulos fechados e cruzamentos, que
// são permitidos (a ligação de trás aparece interrompida), mas de preferência perto do meio das ligações e em ângulo aberto.
import { cross3, dot3, hypot2 } from '../math3d.js';
import { CAGE_VIEW } from './parameters.js';
import { TAU, distance, insidePolygon } from './plane.js';

const unit = v => {
  const length = Math.hypot(...v) || 1;
  return v.map(x => x / length);
};
// Quadrado do que falta, em proporção, para `value` chegar a `enough`.
const shortfall = (value, enough) => (value < enough ? ((enough - value) / enough) ** 2 : 0);

function distanceToSegment(q, a, b) {
  const dx = b.x - a.x,
    dy = b.y - a.y,
    t = Math.max(0, Math.min(1, ((q.x - a.x) * dx + (q.y - a.y) * dy) / (dx * dx + dy * dy || 1e-9)));
  return hypot2(q.x - a.x - t * dx, q.y - a.y - t * dy);
}
/* O cruzamento de dois segmentos: { t, u, sine }, com as frações ao longo de cada um e o seno do ângulo; null se não se
   cruzam. */
export function crossingOf(a, b, c, d) {
  // Em caixas separadas: é o caso da maioria dos pares.
  if (
    Math.max(a.x, b.x) < Math.min(c.x, d.x) ||
    Math.max(c.x, d.x) < Math.min(a.x, b.x) ||
    Math.max(a.y, b.y) < Math.min(c.y, d.y) ||
    Math.max(c.y, d.y) < Math.min(a.y, b.y)
  )
    return null;
  const rx = b.x - a.x,
    ry = b.y - a.y,
    sx = d.x - c.x,
    sy = d.y - c.y,
    k = rx * sy - ry * sx;
  if (Math.abs(k) < 1e-9) return null;
  const t = ((c.x - a.x) * sy - (c.y - a.y) * sx) / k,
    u = ((c.x - a.x) * ry - (c.y - a.y) * rx) / k;
  return t > 1e-3 && t < 1 - 1e-3 && u > 1e-3 && u < 1 - 1e-3
    ? { t, u, sine: Math.abs(k) / hypot2(rx, ry) / hypot2(sx, sy) }
    : null;
}

const areaOf = (points, ring) =>
  Math.abs(
    ring.reduce((sum, i, k) => {
      const [p, q] = [points[i], points[ring[(k + 1) % ring.length]]];
      return sum + p.x * q.y - q.x * p.y;
    }, 0)
  ) / 2;

// Distâncias a partir das quais dois átomos, ou um átomo e uma ligação, não têm custo.
const ATOM_REACH = Math.max(CAGE_VIEW.atoms.enough, CAGE_VIEW.atoms.label),
  BOND_REACH = Math.max(CAGE_VIEW.bond.enough, CAGE_VIEW.bond.label);

/* Custo de leitura de um desenho: `points`, com as ligações de comprimento médio próximo de 1; `bonds`: pares de índices;
   `rings`: os anéis, onde um substituinte não deve cair; `openRings`: os que não devem ser vistos de lado; `labeled`: os
   átomos escritos com letra. */
export function readingCost(points, bonds, neighbors, { rings = [], openRings = [], labeled = [] } = {}) {
  const { atoms, bond, short, crossing, angle, inside, ringArea } = CAGE_VIEW;
  let cost = 0;
  for (const ring of rings) {
    const polygon = ring.map(i => points[i]);
    neighbors.forEach((list, i) => {
      if (list.length === 1 && insidePolygon(points[i], polygon)) cost += inside;
    });
  }
  for (const ring of openRings) {
    const whole = ring.length / 4 / Math.tan(Math.PI / ring.length);
    cost += ringArea.weight * shortfall(areaOf(points, ring) / whole, ringArea.enough);
  }
  for (let i = 0; i < points.length; i++)
    for (let j = i + 1; j < points.length; j++) {
      const p = points[i],
        q = points[j];
      // Longe um do outro: é o caso da maioria dos pares.
      if (Math.abs(p.x - q.x) >= ATOM_REACH || Math.abs(p.y - q.y) >= ATOM_REACH) continue;
      if (!neighbors[i].includes(j))
        cost +=
          atoms.weight * shortfall(distance(p, q), labeled[i] && labeled[j] ? atoms.label : atoms.enough);
    }
  bonds.forEach(([a, b], k) => {
    // Entre duas letras, uma ligação curta não tem espaço.
    const [weight, enough] =
      labeled[a] && labeled[b] ? [short.labelWeight, short.label] : [short.weight, short.enough];
    cost += weight * shortfall(distance(points[a], points[b]), enough);
    const left = Math.min(points[a].x, points[b].x) - BOND_REACH,
      right = Math.max(points[a].x, points[b].x) + BOND_REACH,
      bottom = Math.min(points[a].y, points[b].y) - BOND_REACH,
      top = Math.max(points[a].y, points[b].y) + BOND_REACH;
    for (let i = 0; i < points.length; i++) {
      const { x, y } = points[i];
      if (x < left || x > right || y < bottom || y > top || i === a || i === b) continue;
      cost +=
        bond.weight *
        shortfall(distanceToSegment(points[i], points[a], points[b]), labeled[i] ? bond.label : bond.enough);
    }
    for (let other = k + 1; other < bonds.length; other++) {
      const [c, d] = bonds[other];
      if (a === c || a === d || b === c || b === d) continue;
      const found = crossingOf(points[a], points[b], points[c], points[d]);
      if (!found) continue;
      const { t, u, sine } = found;
      cost += crossing.weight * (1 + 2 * shortfall(Math.min(t, 1 - t, u, 1 - u), crossing.fromEnd));
      cost += crossing.shallow * shortfall(sine, crossing.sine);
      // A ligação de trás interrompida ao lado de uma letra some, e o átomo parece ter uma ligação a menos.
      const depth = (i, j, at) => points[i].z + (points[j].z - points[i].z) * at,
        [i, j, at] = depth(a, b, t) < depth(c, d, u) ? [a, b, t] : [c, d, u],
        shown = distance(points[i], points[j]);
      if (labeled[i]) cost += crossing.hidden * shortfall(at * shown, crossing.label);
      if (labeled[j]) cost += crossing.hidden * shortfall((1 - at) * shown, crossing.label);
      // Uma ligação a um substituinte que passa por cima do anel parece fazer parte dele.
      if ([a, b, c, d].some(i => neighbors[i].length === 1)) cost += crossing.substituent;
    }
  });
  neighbors.forEach((list, c) => {
    const directions = list.map(i => Math.atan2(points[i].y - points[c].y, points[i].x - points[c].x));
    directions.forEach((first, k) => {
      for (const second of directions.slice(k + 1)) {
        const turn = Math.abs(first - second),
          between = Math.min(turn, TAU - turn);
        cost += angle.weight * shortfall(between, angle.enough);
      }
    });
  });
  return cost;
}

// A forma vista da direção `from`, com y para baixo, como no desenho, e z para o leitor.
function project(shape, from) {
  const z = unit(from),
    x = unit(cross3(Math.abs(z[1]) < 0.9 ? [0, 1, 0] : [1, 0, 0], z)),
    y = cross3(z, x);
  return shape.map(p => ({ x: dot3(p, x), y: -dot3(p, y), z: dot3(p, z) }));
}

// Gira o desenho no plano: o maior número de ligações perto da vertical ou da horizontal e, de preferência, mais largo que
// alto, com a maior parte dos átomos embaixo.
function upright(points, bonds) {
  let best = null;
  for (let k = 0; k < CAGE_VIEW.turns; k++) {
    const angle = (k * TAU) / CAGE_VIEW.turns / 4,
      c = Math.cos(angle),
      s = Math.sin(angle),
      turned = points.map(({ x, y, z }) => ({ x: x * c - y * s, y: x * s + y * c, z }));
    let aligned = 0;
    for (const [a, b] of bonds) {
      const dx = Math.abs(turned[a].x - turned[b].x),
        dy = Math.abs(turned[a].y - turned[b].y),
        off = Math.atan2(Math.min(dx, dy), Math.max(dx, dy)) / CAGE_VIEW.aligned;
      aligned += Math.hypot(dx, dy) * Math.max(0, 1 - off * off);
    }
    if (!best || aligned > best.aligned + 1e-6) best = { aligned, turned };
  }
  const size = axis => {
    const values = best.turned.map(q => q[axis]);
    return Math.max(...values) - Math.min(...values);
  };
  const wide =
      size('x') >= size('y') - 1e-6 ? best.turned : best.turned.map(({ x, y, z }) => ({ x: -y, y: x, z })),
    heights = wide.map(({ y }) => y),
    middle = (Math.max(...heights) + Math.min(...heights)) / 2,
    mean = heights.reduce((sum, y) => sum + y, 0) / heights.length;
  return mean > middle - 1e-6 ? wide : wide.map(({ x, y, z }) => ({ x: -x, y: -y, z }));
}

// Os cruzamentos do desenho, um a um.
function* crossingsOf(points, bonds) {
  for (let k = 0; k < bonds.length; k++) {
    const [a, b] = bonds[k];
    for (let other = k + 1; other < bonds.length; other++) {
      const [c, d] = bonds[other];
      if (a === c || a === d || b === c || b === d) continue;
      const found = crossingOf(points[a], points[b], points[c], points[d]);
      if (found) yield found;
    }
  }
}
/* Quantos pares de ligações se cruzam. */
export const countCrossings = (points, bonds) => [...crossingsOf(points, bonds)].length;

// `count` direções espalhadas por meia esfera, em rede de Fibonacci: as opostas dão o mesmo desenho, espelhado.
const hemisphere = count =>
  Array.from({ length: count }, (_, k) => {
    const z = 1 - (k + 0.5) / count,
      r = Math.sqrt(1 - z * z),
      turn = k * Math.PI * (3 - Math.sqrt(5));
    return [r * Math.cos(turn), r * Math.sin(turn), z];
  });

/* A forma 3D vista de `count` direções espalhadas. */
export const spreadViews = (shape, count) => hemisphere(count).map(direction => project(shape, direction));

// Custo do que tira o relevo de uma vista: um vértice quase reto, que some no meio de uma linha, e nenhum cruzamento, que a
// faz parecer um desenho plano. `linear`: os átomos que são retos na forma 3D.
function reliefCost(points, bonds, neighbors, linear) {
  const { straight, flatLook } = CAGE_VIEW;
  let cost = crossingsOf(points, bonds).next().done ? flatLook : 0;
  neighbors.forEach((list, c) => {
    if (linear[c] || list.length > 3) return;
    const directions = list.map(i => unit([points[i].x - points[c].x, points[i].y - points[c].y]));
    directions.forEach(([x, y], k) => {
      for (const [u, v] of directions.slice(k + 1)) {
        const bend = Math.PI - Math.acos(Math.max(-1, Math.min(1, x * u + y * v)));
        cost += straight.weight * shortfall(bend, straight.enough);
      }
    });
  });
  return cost;
}

// O custo de ver a forma de uma direção: uma função da direção.
function viewCost(shape, bonds, ringLists) {
  const neighbors = shape.map(() => []);
  for (const [a, b] of bonds) {
    neighbors[a].push(b);
    neighbors[b].push(a);
  }
  return direction => {
    const points = project(shape, direction);
    return (
      readingCost(points, bonds, neighbors, ringLists) +
      reliefCost(points, bonds, neighbors, ringLists.linear)
    );
  };
}

/* As `count` formas que uma busca grosseira diz terem as vistas mais legíveis. */
export function mostLegible(shapes, bonds, ringLists, count) {
  if (shapes.length <= count) return shapes;
  const directions = hemisphere(CAGE_VIEW.glances);
  return shapes
    .map(shape => ({ shape, cost: Math.min(...directions.map(viewCost(shape, bonds, ringLists))) }))
    .sort((a, b) => a.cost - b.cost)
    .slice(0, count)
    .map(({ shape }) => shape);
}

/* As melhores vistas da forma 3D, da mais legível à menos: [{ cost, points }]. `ringLists`: os anéis de `readingCost` e, em
   `linear`, os átomos retos. */
export function bestViews(shape, bonds, ringLists, count) {
  const costFrom = viewCost(shape, bonds, ringLists);
  const found = hemisphere(CAGE_VIEW.directions)
    .map(direction => ({ direction, cost: costFrom(direction) }))
    .sort((a, b) => a.cost - b.cost);
  const views = [];
  for (const start of found) {
    if (views.length >= count) break;
    // Vistas de direções próximas são o mesmo desenho.
    if (views.some(({ origin }) => Math.abs(dot3(origin, start.direction)) > CAGE_VIEW.sameDirection))
      continue;
    let { direction, cost } = start;
    for (let step = CAGE_VIEW.firstStep; step > CAGE_VIEW.lastStep;) {
      let moved = false;
      for (const axis of [0, 1, 2])
        for (const side of [1, -1]) {
          const next = unit(direction.map((v, k) => v + (k === axis ? side * step : 0))),
            nextCost = costFrom(next);
          if (nextCost < cost - 1e-9) {
            direction = next;
            cost = nextCost;
            moved = true;
          }
        }
      if (!moved) step /= 2;
    }
    views.push({ origin: start.direction, direction, cost });
  }
  return views
    .sort((a, b) => a.cost - b.cost)
    .map(({ direction, cost }) => ({ cost, points: upright(project(shape, direction), bonds) }));
}
