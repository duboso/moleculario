// Direções dos hidrogênios implícitos no desenho 2D, para mostrá-los como átomos ligados.
//
// Cada hidrogênio vai para o setor livre, entre duas ligações, que ainda dá o maior espaço, e os de um mesmo setor ficam
// igualmente espaçados. Quando há setores de tamanho parecido (o CH de um anel com um substituinte), vence o que deixa o
// hidrogênio mais longe dos outros átomos e dos hidrogênios já postos; esses átomos são resolvidos por último. Numa gaiola
// em perspectiva, cujos átomos têm profundidade, a direção é a do espaço, projetada no desenho.
import { cross3 } from './math3d.js';

const { PI } = Math;
// Comprimento da ligação até o hidrogênio, em relação ao das outras.
export const HYDROGEN_BOND_LENGTH = 0.75;
// Diferença de espaço, em radianos, até a qual dois setores são equivalentes.
const SIMILAR_SPACE = 0.2;
// Cosseno e seno de metade do ângulo entre os dois hidrogênios de um CH₂.
const CH2_OPEN = 0.58;
const CH2_SIDE = 0.81;
// Projeção mínima de um hidrogênio, em relação ao comprimento da ligação, para que a sua direção se veja.
const SHORTEST_PROJECTION = 0.35;

// Setores livres em volta de um átomo, dadas as direções das ligações.
function sectorsBetween(directions) {
  const sorted = directions.map(angle => (angle + 2 * PI) % (2 * PI)).sort((p, q) => p - q);
  return sorted.map((start, i) => ({
    start,
    size: (sorted[i + 1] ?? sorted[0] + 2 * PI) - start,
    count: 0
  }));
}

// Direções sem ligação nenhuma: a água dobrada, com os hidrogênios para baixo, e os outros em volta do átomo.
const isolatedDirections = count =>
  count === 2
    ? [PI / 6, (5 * PI) / 6]
    : Array.from({ length: count }, (_, i) => (count === 1 ? 0 : -PI / 2) + (i * 2 * PI) / count);

// Direções no espaço, projetadas, dos hidrogênios de um átomo tetraédrico com profundidade, em volta dos vizinhos
// `around`; null se faltam dados ou se um hidrogênio aponta quase para o leitor.
function projectedDirections(atom, around) {
  if (![atom, ...around].every(({ z }) => z !== undefined)) return null;
  if (around.length + atom._h !== 4 || atom._h > 2) return null;
  const units = around.map(other => {
      const v = [other.x - atom.x, other.y - atom.y, other.z - atom.z],
        length = Math.hypot(...v) || 1;
      return v.map(x => x / length);
    }),
    back = [0, 1, 2].map(axis => -units.reduce((sum, v) => sum + v[axis], 0)),
    size = Math.hypot(...back) || 1,
    open = back.map(x => x / size),
    side = atom._h === 2 ? cross3(units[0], units[1]) : [0, 0, 0],
    width = Math.hypot(...side) || 1,
    ends = (atom._h === 2 ? [1, -1] : [0]).map(sign =>
      open.map((x, axis) => x * (sign ? CH2_OPEN : 1) + (sign * CH2_SIDE * side[axis]) / width)
    );
  return ends.every(([x, y]) => Math.hypot(x, y) > SHORTEST_PROJECTION)
    ? ends.map(([x, y]) => Math.atan2(y, x))
    : null;
}

/* As direções, em radianos, dos hidrogênios de cada átomo, por id. `atoms`: { id, x, y, z, _h }; `neighborsOf(id)`: os ids
   dos vizinhos; `bondLength`: o comprimento usual de uma ligação no desenho. */
export function hydrogenDirections(atoms, neighborsOf, bondLength) {
  const byId = new Map(atoms.map(atom => [atom.id, atom])),
    reach = bondLength * HYDROGEN_BOND_LENGTH,
    directions = new Map(),
    points = atoms.map(({ id, x, y }) => ({ id, x, y }));
  const tip = (atom, angle) => ({
    id: atom.id,
    x: atom.x + reach * Math.cos(angle),
    y: atom.y + reach * Math.sin(angle)
  });
  const clearance = (atom, angle) => {
    const { x, y } = tip(atom, angle);
    let nearest = Infinity;
    for (const point of points)
      if (point.id !== atom.id) nearest = Math.min(nearest, Math.hypot(point.x - x, point.y - y));
    return nearest;
  };
  const settle = (atom, angles) => {
    directions.set(atom.id, angles);
    points.push(...angles.map(angle => tip(atom, angle)));
  };
  const undecided = [];
  for (const atom of atoms) {
    if (!(atom._h > 0)) continue;
    const bonds = neighborsOf(atom.id).map(id => {
      const other = byId.get(id);
      return Math.atan2(other.y - atom.y, other.x - atom.x);
    });
    if (!bonds.length) {
      settle(atom, isolatedDirections(atom._h));
      continue;
    }
    const projected = projectedDirections(
      atom,
      neighborsOf(atom.id).map(id => byId.get(id))
    );
    if (projected) {
      settle(atom, projected);
      continue;
    }
    const sectors = sectorsBetween(bonds),
      space = sector => sector.size / (sector.count + 1);
    if (atom._h === 1) {
      const widest = Math.max(...sectors.map(space)),
        similar = sectors.filter(sector => space(sector) > widest - SIMILAR_SPACE);
      if (similar.length > 1) {
        undecided.push({ atom, options: similar.map(({ start, size }) => start + size / 2) });
        continue;
      }
    }
    for (let i = 0; i < atom._h; i++)
      sectors.reduce((best, sector) => (space(sector) > space(best) + 1e-3 ? sector : best)).count++;
    settle(
      atom,
      sectors.flatMap(sector =>
        Array.from({ length: sector.count }, (_, i) => sector.start + (i + 1) * space(sector))
      )
    );
  }
  for (const { atom, options } of undecided) {
    const free = options.map(angle => clearance(atom, angle));
    settle(atom, [options[free.indexOf(Math.max(...free))]]);
  }
  return directions;
}
