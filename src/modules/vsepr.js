// VSEPR na geometria pronta: o nome da forma de uma molécula com um só átomo central e as direções dos pares livres.
import { isRadical, lonePairCount } from './chemistry.js';
import { EL } from './elements.js';
import { cross3, dot3 } from './math3d.js';

/* Nome da forma por número de ligantes e de pares livres do átomo central. */
const SHAPES = Object.freeze({
  '2,0': 'linear',
  '3,0': 'trigonal plana',
  '2,1': 'angular',
  '4,0': 'tetraédrica',
  '3,1': 'pirâmide trigonal',
  '2,2': 'angular',
  '5,0': 'bipirâmide trigonal',
  '4,1': 'gangorra',
  '3,2': 'em T',
  '2,3': 'linear',
  '6,0': 'octaédrica',
  '5,1': 'pirâmide quadrada',
  '4,2': 'quadrada plana',
  '7,0': 'bipirâmide pentagonal',
  '5,2': 'pentagonal plana'
});
const SUBSCRIPTS = '₀₁₂₃₄₅₆₇₈₉',
  counted = (letter, count) => (count ? letter + (count > 1 ? SUBSCRIPTS[count] : '') : '');

/* A forma de um centro com seis ligantes e um par livre: os flúores se afastam do par (octaedro distorcido, XeF₆);
   com um =O no eixo, os cinco ligantes restantes ficam no plano (pirâmide pentagonal, XeOF₅⁻); com ligantes maiores, o
   par não tem direção e o octaedro é regular (TeCl₆²⁻). */
export function sixLigandShape(ligands) {
  if (ligands.some(el => el === 'O')) return 'pirâmide pentagonal';
  return ligands.every(el => el === 'F') ? 'octaédrica distorcida' : 'octaédrica';
}

/* { name, notation, lonePairs } de uma molécula com um só átomo central, a que todos os outros se ligam; null nas demais, em que
   um nome só não diz a forma. Os átomos trazem todos os hidrogênios. */
export function molecularShape(atoms, bonds) {
  if (atoms.length < 3 || bonds.length !== atoms.length - 1) return null;
  const degrees = atoms.map(() => 0);
  for (const { a, b } of bonds) {
    degrees[a]++;
    degrees[b]++;
  }
  const center = degrees.indexOf(atoms.length - 1);
  if (center < 0) return null;
  const { el, q = 0 } = atoms[center],
    bondSum = bonds.reduce((sum, { o }) => sum + o, 0),
    ligands = atoms.length - 1;
  if (EL[el]?.ve === undefined || isRadical(el, q, bondSum)) return null;
  const lonePairs = lonePairCount(el, q, bondSum, 0),
    name =
      ligands === 6 && lonePairs === 1
        ? sixLigandShape(atoms.filter((_, i) => i !== center).map(atom => atom.el))
        : SHAPES[`${ligands},${lonePairs}`];
  return name ? { name, notation: 'A' + counted('X', ligands) + counted('E', lonePairs), lonePairs } : null;
}

const normalize = v => {
  const length = Math.hypot(...v) || 1;
  return v.map(x => x / length);
};
const perpendicular = v => normalize(cross3(v, Math.abs(v[0]) < 0.8 ? [1, 0, 0] : [0, 1, 0]));

// Direções de partida em volta de um átomo.
const SPHERE = Array.from({ length: 96 }, (_, k) => {
  const y = 1 - (2 * k + 1) / 96,
    r = Math.sqrt(1 - y * y),
    angle = k * Math.PI * (3 - Math.sqrt(5));
  return [r * Math.cos(angle), y, r * Math.sin(angle)];
});
const repulsion = (direction, others) =>
  others.reduce((sum, other) => sum + 1 / Math.max(1e-3, 1 - dot3(direction, other)), 0);

/* A repulsão cresce devagar com a proximidade: uma mais íngreme faria os pares saltarem de um lugar a outro na vibração
   (ClF₃). Afasta os pares dos ligantes e uns dos outros, a partir de `start` ou das direções mais livres. */
function spreadPairs(fixed, count, start = []) {
  const pairs = [...start];
  while (pairs.length < count) {
    const others = [...fixed, ...pairs];
    pairs.push([
      ...SPHERE.reduce((best, v) => (repulsion(v, others) < repulsion(best, others) - 1e-9 ? v : best))
    ]);
  }
  for (let step = 0; step < 800; step++) {
    let largest = 0;
    for (let k = 0; k < count; k++) {
      const pair = pairs[k],
        push = [0, 0, 0];
      for (const other of [...fixed, ...pairs.filter((_, j) => j !== k)]) {
        const closeness = 1 / Math.max(0.05, 1 - dot3(pair, other)) ** 2;
        for (let axis = 0; axis < 3; axis++) push[axis] -= closeness * other[axis];
      }
      const along = dot3(push, pair),
        slide = push.map((x, axis) => 0.12 * (x - along * pair[axis]));
      largest = Math.max(largest, Math.hypot(...slide));
      pairs[k] = normalize(pair.map((x, axis) => x + slide[axis]));
    }
    if (largest < 1e-5) break;
  }
  return pairs;
}

/* Pares de um átomo com um só ligante, na direção `bond`: opostos a ele, no plano da vizinhança (O de C=O) ou
   alternados com os outros ligantes do vizinho (halogênios). `reference`: a direção do vizinho a outro ligante dele. */
function terminalPairs(bond, count, reference) {
  if (count === 1) return [bond.map(x => -x)];
  const along = dot3(reference, bond),
    inPlane = reference.map((x, k) => x - along * bond[k]),
    u = Math.hypot(...inPlane) > 1e-3 ? normalize(inPlane) : perpendicular(bond),
    v = cross3(bond, u),
    polar = count === 2 ? (2 * Math.PI) / 3 : Math.acos(-1 / 3);
  return Array.from({ length: count }, (_, k) => {
    const turn = count === 2 ? k * Math.PI : Math.PI + (k * 2 * Math.PI) / 3;
    return bond.map(
      (x, axis) =>
        Math.cos(polar) * x + Math.sin(polar) * (Math.cos(turn) * u[axis] + Math.sin(turn) * v[axis])
    );
  });
}

function neighborsOf(atoms, bonds) {
  const neighbors = atoms.map(() => []);
  for (const { a, b, o } of bonds) {
    neighbors[a].push({ n: b, o });
    neighbors[b].push({ n: a, o });
  }
  return neighbors;
}
const towardIn = atoms => (from, to) => normalize(['x', 'y', 'z'].map(k => atoms[to][k] - atoms[from][k]));

/* Direções dos pares livres de cada átomo: [{ atom, direction }]. */
export function lonePairDirections(atoms, bonds) {
  const neighbors = neighborsOf(atoms, bonds),
    toward = towardIn(atoms);
  return atoms.flatMap(({ el, q = 0 }, i) => {
    if (el === 'H' || EL[el]?.metal) return [];
    const list = neighbors[i],
      count = lonePairCount(
        el,
        q,
        list.reduce((sum, { o }) => sum + o, 0),
        0
      );
    if (!count) return [];
    const ligands = list.map(({ n }) => toward(i, n));
    let directions;
    if (list.length === 1 && count <= 3) {
      // O ligante do vizinho mais perto da perpendicular: um oposto à ligação não daria direção.
      const [{ n }] = list,
        along = v => Math.abs(dot3(v, ligands[0])),
        [reference] = neighbors[n]
          .filter(e => e.n !== i)
          .map(e => toward(n, e.n))
          .sort((u, v) => (Math.abs(along(u) - along(v)) > 1e-3 ? along(u) - along(v) : 0));
      directions = terminalPairs(ligands[0], count, reference ?? perpendicular(ligands[0]));
    } else directions = spreadPairs(ligands, count);
    return directions.map(direction => ({ atom: i, direction }));
  });
}

/* Os pares `pairs` da geometria em repouso `rest`, levados pelas ligações para as posições `atoms` de uma vibração: em
   cada átomo, eles giram junto com os ligantes e depois se afastam deles e uns dos outros, como em repouso; partir
   sempre do repouso evita saltos entre os quadros. Com um só ligante, basta o giro. A rotação ω é a menor que leva as ligações às novas
   direções, por mínimos quadrados: Σ (I − r rᵀ) ω = Σ r × r′. */
export function carryLonePairs(pairs, rest, atoms, bonds) {
  const neighbors = neighborsOf(rest, bonds),
    before = towardIn(rest),
    after = towardIn(atoms),
    turns = new Map();
  const turnOf = i => {
    // O termo pequeno na diagonal deixa sem giro o eixo de que as ligações nada dizem.
    const m = [
        [1e-3, 0, 0],
        [0, 1e-3, 0],
        [0, 0, 1e-3]
      ],
      sum = [0, 0, 0];
    for (const { n } of neighbors[i]) {
      const r = before(i, n),
        moved = cross3(r, after(i, n));
      for (let j = 0; j < 3; j++) {
        sum[j] += moved[j];
        for (let k = 0; k < 3; k++) m[j][k] += (j === k ? 1 : 0) - r[j] * r[k];
      }
    }
    // Regra de Cramer.
    const determinant = dot3(m[0], cross3(m[1], m[2]));
    return [0, 1, 2].map(k => {
      const [a, b, c] = m.map((row, j) => row.map((x, column) => (column === k ? sum[j] : x)));
      return dot3(a, cross3(b, c)) / determinant;
    });
  };
  const carried = pairs.map(({ atom, direction }) => {
    if (!turns.has(atom)) turns.set(atom, turnOf(atom));
    const push = cross3(turns.get(atom), direction);
    return { atom, direction: normalize(direction.map((x, k) => x + push[k])) };
  });
  return [...turns.keys()].flatMap(atom => {
    const own = carried.filter(pair => pair.atom === atom);
    if (neighbors[atom].length < 2) return own;
    const ligands = neighbors[atom].map(({ n }) => after(atom, n)),
      start = own.map(({ direction }) => direction);
    return spreadPairs(ligands, own.length, start).map(direction => ({ atom, direction }));
  });
}

/* Quanto a nuvem de cada par se alarga (> 1) ou se estreita (< 1) numa vibração: a raiz do espaço que os vizinhos lhe deixam,
   em relação ao repouso. `pairs` e `rest`: os pares e os átomos em repouso; `carried` e `atoms`: os da vibração, na mesma ordem.
   Um ligante aperta mais quanto mais perto está do par e do átomo. É uma regra qualitativa, sem ajuste a cálculos. Nos
   ângulos, o sentido é o da hibridação: ligações mais abertas têm mais caráter s, e o par, com mais caráter p, fica mais
   estreito. */
export function cloudWidths(pairs, carried, rest, atoms, bonds) {
  const neighbors = neighborsOf(rest, bonds),
    lengthIn = (all, i, n) => Math.hypot(...['x', 'y', 'z'].map(k => all[n][k] - all[i][k])),
    crowding = (all, own, k) => {
      const { atom, direction } = own[k],
        toward = towardIn(all),
        closeness = other => 1 / Math.max(0.05, 1 - dot3(direction, other));
      let sum = 0;
      for (const { n } of neighbors[atom])
        sum += (closeness(toward(atom, n)) * lengthIn(rest, atom, n)) / lengthIn(all, atom, n);
      own.forEach((pair, j) => {
        if (j !== k && pair.atom === atom) sum += closeness(pair.direction);
      });
      return sum;
    };
  return carried.map((_, k) => Math.sqrt(crowding(rest, pairs, k) / crowding(atoms, carried, k)));
}
