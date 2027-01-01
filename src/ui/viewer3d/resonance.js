// A ressonância no 3D: a linha tracejada, um segundo bastão em pedaços ao lado das ligações, os elétrons desemparelhados que se espalham e o
// que muda nas ligações e nos pares livres. As cargas só aparecem no 2D. A regra vem de modules/resonance.js; os caminhos e as
// curvas, os mesmos do desenho 2D, de ui/resonance-lines.js.
import { EL } from '../../modules/elements.js';
import { cross3, dot3, sub3 } from '../../modules/math3d.js';
import { resonanceHybrid } from '../../modules/resonance.js';
import { elRGB } from '../colors.js';
import { cornerCurve, curvePoints, dashes, delocalizationPaths } from '../resonance-lines.js';
import { CYLINDER, atomRadius } from './molecule-surface.js';

/* Em Å: raio da linha, tamanho dos traços e distância entre a linha e o eixo da ligação, em cada estilo. Com `space`, os átomos
   escondem as curvas: cada ligação tem os seus traços, de perto de `dash`, entre os dois átomos e com essa folga nas pontas. Os
   estilos que não estão aqui não mostram a linha. */
const LINES = {
  bs: { radius: 0.11, dash: 0.55, gap: 0.31, space: 0.07 },
  sticks: { radius: 0.085, dash: 0.25, gap: 0.25 },
  wire: { radius: 0.03, dash: 0.14, gap: 0.17 }
};
const ELECTRON = { radius: 0.11, color: [255, 250, 225], specular: 0.3 };
// Quanto o elétron fica além da linha, em Å.
const ELECTRON_BEYOND_LINE = 0.36;
// Do átomo ao meio da nuvem de um lado do plano, em Å: `base` mais `perRadius` vezes o raio de van der Waals.
const LIFT = { base: 0.41, perRadius: 0.22 };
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

/* O híbrido da geometria em repouso e os caminhos das linhas, nenhum sem ressonância. Cada caminho leva o plano dos seus
   átomos em `triple` e, em `turns`, o lado para que cada curva dobra em relação a ele (0 onde as ligações estão em linha). */
function describe(atoms, bonds) {
  const hybrid = resonanceHybrid({
    // No 3D, todos os hidrogênios são átomos.
    atoms: atoms.map(({ el, q }, id) => ({ id, el, q, hx: 0 })),
    bonds: bonds.map(({ a, b, o }, id) => ({ id, a, b, o }))
  });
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

/* O híbrido de ressonância da molécula, { hybrid, paths, neighbors }, calculado uma vez por geometria. */
export function resonanceOf(V) {
  if (V.resonance?.atoms !== V.restAtoms)
    V.resonance = { atoms: V.restAtoms, shown: describe(V.restAtoms, V.bonds) };
  return V.resonance.shown;
}
/* Se o estilo mostra a linha tracejada. */
export const styleShowsLines = style => Object.hasOwn(LINES, style);
/* O que mostrar da ressonância na molécula atual, ou null: desligada, sem ressonância, ou num modo sem ligações à mostra. */
export function shownResonance(V) {
  if (!V.showResonance || !styleShowsLines(V.style) || (V.potentialMode && V.potentialData)) return null;
  const shown = resonanceOf(V);
  return shown.hybrid.bonds.size ? shown : null;
}
/* Os átomos e as ligações como os pares livres os veem: o par que participa da ressonância está na ligação. */
export function withSharedPairs(V, atoms, bonds) {
  if (!V.showResonance && V.style !== 'waves') return { atoms, bonds };
  const { hybrid } = resonanceOf(V),
    orders = bonds.map(({ o }) => o);
  for (const [id, pairs] of hybrid.lonePairs)
    orders[bonds.findIndex(({ a, b }, k) => (a === id || b === id) && hybrid.bonds.has(k))] += pairs;
  return {
    atoms: atoms.map((atom, id) => ({ ...atom, q: (atom.q || 0) + (hybrid.lonePairs.get(id) ?? 0) })),
    bonds: bonds.map((bond, k) => ({ ...bond, o: orders[k] }))
  };
}
/* Os elétrons sozinhos (unpairedElectrons) que ficam num átomo: os que se espalham são desenhados com a linha ou com a nuvem das
   ligações. */
export function withoutSpreadElectrons(V, unpaired) {
  const shown = V.style === 'waves' ? resonanceOf(V) : shownResonance(V),
    charges = shown?.hybrid.charges ?? [],
    spread = new Set(charges.filter(({ kind }) => kind === 'radical').flatMap(({ carriers }) => carriers));
  return new Map([...unpaired].filter(([atom]) => !spread.has(atom)));
}
/* Se a nuvem inclui os pares livres e o elétron sozinho: quando as gotas estão desligadas. */
export const hasPairsInCloud = V => V.style === 'waves' && !V.showLonePairs && !V.potentialMode;
/* Se o orbital p do átomo já está na nuvem. */
export const isInCloud = (V, atom) =>
  V.style === 'waves' && (hasPairsInCloud(V) || resonanceOf(V).hybrid.electrons.has(atom));

/* A curva de um caminho em cada átomo, na vista, com o lado da linha antes e depois dele (`offBefore` e `offAfter`), ou null numa
   ponta. */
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
      const offBefore = offset(scaled(before, -1), normal),
        offAfter = offset(after, normal),
        curve = cornerCurve({
          center,
          before,
          after,
          offBefore,
          offAfter,
          gaps: [gapOf(previous, id), gapOf(id, next)],
          needed: clearance(id),
          longest: 0.45 * Math.min(lengthOf(toPrevious), lengthOf(toNext))
        });
      return { ...curve, offBefore, offAfter };
    });
  return { corners, offset, normal };
}
function linePoints({ atoms, closed }, { corners, offset, normal }, points, gapOf, neighbors) {
  const line = atoms.flatMap((id, k) => {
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
  return line;
}
/* Os traços de cada ligação de um caminho, retos e só no trecho entre os dois átomos, de raios `radiusOf`. Entre braços iguais
   (`sector`), cada braço está em dois caminhos: cada caminho desenha só o primeiro dos seus. */
function dashesByBond(
  { atoms, closed, sector },
  { corners, offset, normal },
  points,
  gapOf,
  radiusOf,
  { radius, dash, space }
) {
  const count = atoms.length;
  return atoms.slice(closed ? 0 : sector ? 2 : 1).flatMap((_, k) => {
    const after = (k + 1) % count,
      [from, to] = [atoms[k], atoms[after]],
      gap = gapOf(from, to),
      along = unit(sub3(points[to], points[from])),
      offFrom =
        corners[k]?.offAfter ?? corners[after]?.offBefore ?? offset(along, normal ?? perpendicularTo(along)),
      offTo = corners[after]?.offBefore ?? offFrom,
      [start, end] = [plus(points[from], offFrom, gap), plus(points[to], offTo, gap)],
      direction = unit(sub3(end, start)),
      hidden = id => Math.sqrt(Math.max(0, radiusOf(id) ** 2 - gap ** 2)),
      first = hidden(from) + space,
      free = lengthOf(sub3(end, start)) - first - hidden(to),
      pieces = Math.max(1, Math.round(free / (dash + space))),
      step = free / pieces;
    return Array.from({ length: pieces }, (_, i) => {
      const middle = first + i * step + (step - space) / 2,
        // As pontas arredondadas cabem no traço.
        half = Math.max(0.005, (step - space) / 2 - radius);
      return [plus(start, direction, middle - half), plus(start, direction, middle + half)];
    });
  });
}
/* A cor das ligações de um caminho no ponto mais perto de `place`: passa da cor de um átomo à do outro, como nos bastões. */
function bondColorAt({ atoms, closed }, points, colors, place) {
  let nearest = { distance: Infinity };
  atoms.slice(closed ? 0 : 1).forEach((_, k) => {
    const [from, to] = [atoms[k], atoms[(k + 1) % atoms.length]],
      bond = sub3(points[to], points[from]),
      t = Math.max(0, Math.min(1, dot3(sub3(place, points[from]), bond) / dot3(bond, bond))),
      distance = lengthOf(sub3(place, plus(points[from], bond, t)));
    if (distance < nearest.distance) nearest = { distance, t, from, to };
  });
  const { t, from, to } = nearest;
  return colors[from].map((x, i) => x + (colors[to][i] - x) * t);
}
/* O que `v` tem de perpendicular à direção `axis`. */
const offAxis = (v, axis) => plus(v, axis, -dot3(v, axis));

/* Quantas linhas inteiras tem cada ligação do híbrido. */
export const wholeLines = (shown, bond, k) => shown?.hybrid.bonds.get(k) ?? bond.o;

const pointFrom = ([x, y, z]) => ({ x, y, z }),
  electronAt = place => ({
    p: pointFrom(place),
    r: ELECTRON.radius,
    color: ELECTRON.color,
    specular: ELECTRON.specular
  }),
  middleOf = (ids, points) =>
    scaled(
      ids.reduce((sum, id) => plus(sum, points[id]), [0, 0, 0]),
      1 / ids.length
    );

/* A linha tracejada como sólidos, { cylinders, spheres }, com os elétrons desemparelhados, na vista. */
export function resonanceShapes(V, { P }, shown) {
  const { hybrid, paths, neighbors } = shown,
    { radius, dash, gap, space } = LINES[V.style],
    points = P.map(pointOf),
    colors = P.map(({ a }) => elRGB(a.el)),
    bondAt = new Map(
      V.bonds.flatMap(({ a, b }, k) => [
        [`${a},${b}`, k],
        [`${b},${a}`, k]
      ])
    ),
    // As linhas inteiras de uma ligação tripla ocupam mais espaço.
    gapOf = (a, b) => gap * (hybrid.bonds.get(bondAt.get(`${a},${b}`)) === 2 ? 1.2 : 1),
    radiusOf = id => atomRadius(P[id].a, V.style),
    clearance = id => radiusOf(id) + 2 * radius,
    cylinders = [],
    spheres = [],
    cornersAt = new Map();
  for (const path of paths) {
    const course = cornersOf(path, points, gapOf, clearance),
      { corners } = course,
      pieces = space
        ? dashesByBond(path, course, points, gapOf, radiusOf, LINES[V.style])
        : dashes(linePoints(path, course, points, gapOf, neighbors), path.closed, dash);
    for (const piece of pieces) {
      const shades = piece.map(place => bondColorAt(path, points, colors, place));
      piece.forEach((place, k) => {
        if (k)
          cylinders.push({
            a: pointFrom(piece[k - 1]),
            b: pointFrom(place),
            r: radius,
            ca: shades[k - 1],
            cb: shades[k]
          });
        // As pontas dos cilindros são abertas: uma esfera fecha cada uma e cobre as emendas, com a cor deles.
        spheres.push({
          p: pointFrom(place),
          r: radius,
          color: shades[k].map(x => x * CYLINDER.tone),
          specular: CYLINDER.specular
        });
      });
    }
    corners.forEach((corner, k) => {
      const id = path.atoms[k];
      if (corner) cornersAt.set(id, [...(cornersAt.get(id) ?? []), corner]);
    });
  }
  for (const { kind, ring, center } of hybrid.charges) {
    if (kind !== 'radical') continue;
    spheres.push(
      electronAt(
        ring
          ? middleOf(ring, points)
          : besideLine(
              points[center],
              cornersAt.get(center) ?? [],
              neighbors[center].map(id => points[id])
            )
      )
    );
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

/* Os elétrons desemparelhados que se espalham, na nuvem das ligações: no meio de um anel ou acima do plano do átomo no meio dos que
   os dividem, do lado de quem olha. */
export function electronsInCloud(V, { P }) {
  const { hybrid, neighbors } = resonanceOf(V),
    points = P.map(pointOf);
  return hybrid.charges
    .filter(({ kind }) => kind === 'radical')
    .map(({ ring, center }) => {
      if (ring) return electronAt(middleOf(ring, points));
      const arms = neighbors[center].map(id => unit(sub3(points[id], points[center]))),
        normal = arms.length > 1 ? cross3(arms[0], arms[1]) : [0, 0, 0],
        axis = lengthOf(normal) > STRAIGHT ? unit(normal) : perpendicularTo(arms[0]),
        lift = LIFT.base + LIFT.perRadius * (EL[V.atoms[center].el]?.rv ?? 1.7);
      return electronAt(plus(points[center], axis, axis[2] < 0 ? -lift : lift));
    });
}
