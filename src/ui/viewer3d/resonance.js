// A ressonância no 3D, quando ela está ligada no editor 2D: a linha tracejada, em pequenos bastões ao lado das ligações, e os
// elétrons desemparelhados que se espalham. As cargas só aparecem no 2D. A regra vem de resonance.js; os caminhos e as curvas,
// os mesmos do desenho 2D, de resonance-lines.js.
import { cross3, dot3, sub3 } from '../../modules/math3d.js';
import { resonanceHybrid } from '../../modules/resonance.js';
import { cornerCurve, curvePoints, dashes, delocalizationPaths } from '../resonance-lines.js';
import { CYLINDER, atomRadius } from './molecule-surface.js';

/* Em Å: raio da linha, tamanho dos traços e distância entre a linha e o eixo da ligação, em cada estilo. */
const LINES = {
  bs: { radius: 0.05, dash: 0.17, gap: 0.42 },
  sticks: { radius: 0.045, dash: 0.16, gap: 0.32 },
  wire: { radius: 0.022, dash: 0.13, gap: 0.17 }
};
const LINE_COLOR = [206, 212, 220];
const ELECTRON = { radius: 0.11, color: [255, 250, 225] };
// Quanto o elétron fica além da linha, em Å.
const ELECTRON_BEYOND_LINE = 0.36;
// Abaixo disto, o seno do ângulo entre duas ligações não dá um plano.
const STRAIGHT = 0.15;

const lengthOf = v => Math.hypot(...v),
  unit = v => v.map(x => x / (lengthOf(v) || 1)),
  scaled = (v, k) => v.map(x => x * k),
  plus = (a, b, k = 1) => a.map((x, axis) => x + b[axis] * k),
  pointOf = ({ x, y, z }) => [x, y, z];
/* Uma direção perpendicular a `v`. */
const perpendicularTo = v => unit(cross3(v, Math.abs(v[2]) < 0.9 * lengthOf(v) ? [0, 0, 1] : [1, 0, 0]));

/* O plano médio de um conjunto de átomos: { normal, triple }, com três átomos em ângulo que o reencontram numa vibração, ou
   null se todos estiverem em linha. */
function planeOf(ids, neighbors, points) {
  let widest = null;
  const crosses = [];
  for (const center of ids)
    neighbors[center].forEach((from, k) => {
      for (const to of neighbors[center].slice(k + 1)) {
        const normal = cross3(
            unit(sub3(points[from], points[center])),
            unit(sub3(points[to], points[center]))
          ),
          entry = { normal, triple: [from, center, to], size: lengthOf(normal) };
        crosses.push(entry);
        if (!widest || entry.size > widest.size + 1e-6) widest = entry;
      }
    });
  if (!widest || widest.size < STRAIGHT) return null;
  const sum = crosses.reduce(
    (total, { normal }) => plus(total, normal, dot3(normal, widest.normal) < 0 ? -1 : 1),
    [0, 0, 0]
  );
  return { normal: unit(sum), triple: widest.triple };
}

/* O híbrido da geometria em repouso e os caminhos das linhas; `null` sem ressonância. Cada caminho leva o plano dos seus
   átomos em `triple` e, em `turns`, o lado para que cada curva dobra em relação a ele (0 onde as ligações estão em linha). */
function describe(atoms, bonds) {
  const hybrid = resonanceHybrid({
    // No 3D, todos os hidrogênios são átomos.
    atoms: atoms.map(({ el, q }, id) => ({ id, el, q, hx: 0 })),
    bonds: bonds.map(({ a, b, o }, id) => ({ id, a, b, o }))
  });
  if (!hybrid.bonds.size) return null;
  const points = atoms.map(pointOf),
    neighbors = atoms.map(() => []),
    paths = [];
  for (const { a, b } of bonds) {
    neighbors[a].push(b);
    neighbors[b].push(a);
  }
  // Os lados são escolhidos como no papel, com os átomos projetados no plano deles.
  const addPaths = (ids, systems, rings, keep) => {
    const plane = planeOf(ids, neighbors, points),
      normal =
        plane?.normal ??
        perpendicularTo(sub3(points[ids[0]], points[neighbors[ids[0]].find(id => ids.includes(id))])),
      u = perpendicularTo(normal),
      v = cross3(normal, u),
      flat = delocalizationPaths({
        ...hybrid,
        systems,
        rings,
        element: id => atoms[id].el,
        position: id => [dot3(points[id], u), dot3(points[id], v)],
        neighbors: id => neighbors[id]
      });
    for (const path of flat.filter(keep)) {
      let last = normal;
      const count = path.atoms.length,
        turns = path.atoms.map((id, k) => {
          if (!path.closed && (k === 0 || k === count - 1)) return 0;
          const [from, to] = [path.atoms[(k + count - 1) % count], path.atoms[(k + 1) % count]],
            cross = cross3(unit(sub3(points[from], points[id])), unit(sub3(points[to], points[id])));
          if (lengthOf(cross) < STRAIGHT) return 0;
          // Entre dois braços iguais, sempre por dentro do ângulo.
          const turn = path.sector ? -path.side : dot3(cross, last) < 0 ? -1 : 1;
          last = scaled(unit(cross), turn);
          return turn;
        });
      paths.push({ ...path, turns, triple: plane?.triple ?? null });
    }
  };
  for (const ring of hybrid.rings) addPaths(ring, [], [ring], () => true);
  for (const system of hybrid.systems) {
    const ends = system.map(id => [bonds[id].a, bonds[id].b]);
    addPaths([...new Set(ends.flat())], [ends], hybrid.rings, path => !hybrid.rings.includes(path.atoms));
  }
  return { hybrid, paths, neighbors };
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
    atoms: atoms.map((atom, id) => ({ ...atom, q: (atom.q || 0) + (shown.hybrid.lonePairs.get(id) ?? 0) })),
    bonds: bonds.map((bond, k) => ({ ...bond, o: orders[k] }))
  };
}

/* A curva de um caminho em cada átomo, na vista, ou null numa ponta; e, em `sides`, para que lado de cada ponta a linha passa. */
function cornersOf({ atoms, side, closed, turns, triple }, points, gapOf, clearance) {
  const count = atoms.length;
  let normal = null;
  if (triple) {
    const [from, center, to] = triple.map(id => points[id]);
    normal = unit(cross3(sub3(from, center), sub3(to, center)));
  }
  const offset = (direction, about) => {
      const off = cross3(about, direction);
      return lengthOf(off) > 1e-3 ? scaled(unit(off), side) : perpendicularTo(direction);
    },
    corners = atoms.map((id, k) => {
      if (!closed && (k === 0 || k === count - 1)) return null;
      const [previous, next] = [atoms[(k + count - 1) % count], atoms[(k + 1) % count]],
        center = points[id],
        [toPrevious, toNext] = [sub3(points[previous], center), sub3(points[next], center)],
        [before, after] = [unit(toPrevious), unit(toNext)];
      if (turns[k]) normal = scaled(unit(cross3(before, after)), turns[k]);
      normal ??= perpendicularTo(after);
      return cornerCurve({
        center,
        before,
        after,
        offBefore: offset(scaled(before, -1), normal),
        offAfter: offset(after, normal),
        gaps: [gapOf(previous, id), gapOf(id, next)],
        needed: clearance(id),
        longest: 0.45 * Math.min(lengthOf(toPrevious), lengthOf(toNext))
      });
    });
  return { corners, offset, normal };
}
function linePoints(path, points, gapOf, clearance, neighbors) {
  const { atoms, closed } = path,
    { corners, offset, normal } = cornersOf(path, points, gapOf, clearance),
    line = atoms.flatMap((id, k) => {
      if (corners[k]) return curvePoints(corners[k]);
      const isFirst = k === 0,
        other = atoms[isFirst ? 1 : k - 1],
        gap = gapOf(id, other),
        along = unit(sub3(points[other], points[id])),
        travel = isFirst ? along : scaled(along, -1),
        corner = corners[isFirst ? 1 : k - 1],
        // A linha sai do lado em que a curva seguinte a espera.
        off = corner
          ? unit(offAxis(sub3(isFirst ? corner.start : corner.end, points[other]), along))
          : offset(travel, normal ?? perpendicularTo(along)),
        // Longe das outras ligações do átomo em que termina.
        inset = neighbors[id].length > 1 ? 0.7 * gap : 0;
      return [plus(plus(points[id], along, inset), off, gap)];
    });
  if (closed) line.push(line[0]);
  return { line, corners };
}
/* O que `v` tem de perpendicular à direção `axis`. */
const offAxis = (v, axis) => plus(v, axis, -dot3(v, axis));

/* Quantas linhas inteiras tem cada ligação do híbrido. */
export const wholeLines = (shown, bond, k) => shown?.hybrid.bonds.get(k) ?? bond.o;

/* A linha tracejada como sólidos, { cylinders, spheres }, com os elétrons desemparelhados, na vista. */
export function resonanceShapes(V, { P }, shown) {
  const { hybrid, paths, neighbors } = shown,
    { radius, dash, gap } = LINES[V.style],
    points = P.map(pointOf),
    bondAt = new Map(
      V.bonds.flatMap(({ a, b }, k) => [
        [`${a},${b}`, k],
        [`${b},${a}`, k]
      ])
    ),
    // As linhas inteiras de uma ligação tripla ocupam mais espaço.
    gapOf = (a, b) => gap * (hybrid.bonds.get(bondAt.get(`${a},${b}`)) === 2 ? 1.2 : 1),
    clearance = id => atomRadius(P[id].a, V.style) + 2 * radius,
    cylinders = [],
    spheres = [],
    cornersAt = new Map(),
    // As pontas dos cilindros são abertas: uma esfera fecha cada uma, com a cor deles.
    tone = LINE_COLOR.map(x => x * CYLINDER.tone),
    pointFrom = ([x, y, z]) => ({ x, y, z });
  for (const path of paths) {
    const { line, corners } = linePoints(path, points, gapOf, clearance, neighbors);
    for (const points of dashes(line, path.closed, dash)) {
      const [a, b] = [points[0], points.at(-1)].map(pointFrom);
      cylinders.push({ a, b, r: radius, ca: LINE_COLOR, cb: LINE_COLOR });
      for (const p of [a, b]) spheres.push({ p, r: radius, color: tone, specular: CYLINDER.specular });
    }
    corners.forEach((corner, k) => {
      const id = path.atoms[k];
      if (corner) cornersAt.set(id, [...(cornersAt.get(id) ?? []), corner]);
    });
  }
  for (const { kind, ring, center } of hybrid.charges) {
    if (kind !== 'radical') continue;
    const place = ring
      ? scaled(
          ring.reduce((sum, id) => plus(sum, points[id]), [0, 0, 0]),
          1 / ring.length
        )
      : besideLine(
          points[center],
          cornersAt.get(center) ?? [],
          neighbors[center].map(id => points[id])
        );
    spheres.push({ p: pointFrom(place), r: ELECTRON.radius, color: ELECTRON.color, specular: 0.3 });
  }
  return { cylinders, spheres };
}
/* Um lugar além da linha que passa por um átomo, na curva mais longe das ligações dele; sem curva, do lado oposto a elas. */
function besideLine(center, corners, around) {
  const directions = around.map(p => unit(sub3(p, center))),
    crowding = ({ direction }) => Math.max(...directions.map(d => dot3(d, direction)));
  if (!corners.length) {
    const away = scaled(directions.reduce(plus, [0, 0, 0]), -1);
    return plus(center, lengthOf(away) > 0.1 ? unit(away) : perpendicularTo(directions[0]), 0.9);
  }
  const { top, direction } = corners.reduce((best, corner) =>
    crowding(corner) < crowding(best) - 1e-3 ? corner : best
  );
  return plus(top, direction, ELECTRON_BEYOND_LINE);
}
