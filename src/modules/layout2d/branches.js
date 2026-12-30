// Posição dos átomos fora dos moldes de anéis: ao expandir um átomo já posicionado,
// todos os seus vizinhos livres são colocados juntos. Cada opção distribui os
// vizinhos (e as posições vazias de um centro com menos de três ligações) pelos
// setores livres, igualmente espaçados dentro de cada setor; a energia escolhe.
import { neighborClass } from './backbone.js';
import { CARBONYL_BELOW_COST } from './parameters.js';
import { TAU, gapAfter, point, sortedBearings } from './plane.js';

// Composições de `total` itens em `parts` grupos (grupos vazios permitidos).
function* compositions(total, parts) {
  if (parts === 1) {
    yield [total];
    return;
  }
  for (let first = 0; first <= total; first++)
    for (const rest of compositions(total - first, parts - 1)) yield [first, ...rest];
}

// Subconjuntos de tamanho `size` dos índices 0..count−1.
function* subsets(count, size, start = 0) {
  if (!size) {
    yield [];
    return;
  }
  for (let i = start; i <= count - size; i++)
    for (const rest of subsets(count, size - 1, i + 1)) yield [i, ...rest];
}

// Permutações distintas de uma lista com repetições (por chave).
function* distinctPermutations(items, key) {
  if (!items.length) {
    yield [];
    return;
  }
  const seen = new Set();
  for (let k = 0; k < items.length; k++) {
    if (seen.has(key(items[k]))) continue;
    seen.add(key(items[k]));
    const rest = [...items.slice(0, k), ...items.slice(k + 1)];
    for (const tail of distinctPermutations(rest, key)) yield [items[k], ...tail];
  }
}

// Direções candidatas para `count` ligações novas, com `empty` posições vazias,
// dados os ângulos das ligações já desenhadas.
function directionSets(rays, count, empty, slots) {
  const items = count + empty;
  const sets = [];
  if (!rays.length) {
    // Nada posicionado em volta: as ligações nas posições regulares do centro.
    sets.push(Array.from({ length: count }, (_, k) => (k * TAU) / slots));
    return sets;
  }
  for (const split of compositions(items, rays.length)) {
    const positions = [];
    split.forEach((m, k) => {
      const gap = gapAfter(rays, k);
      for (let j = 1; j <= m; j++) positions.push(rays[k] + (j * gap) / (m + 1));
    });
    for (const vacant of subsets(items, empty)) sets.push(positions.filter((_, i) => !vacant.includes(i)));
  }
  // Uma só ligação nova num setor sem posições vazias: também deslocada dentro do
  // setor. Num recuo entre anéis, os substituintes de dois átomos vizinhos apontam
  // para o mesmo ponto quando seguem as bissetrizes; o deslocamento os separa.
  if (count === 1 && empty === 0)
    for (let k = 0; k < rays.length; k++) {
      const gap = gapAfter(rays, k),
        shift = gap / 6;
      sets.push([rays[k] + gap / 2 - shift], [rays[k] + gap / 2 + shift]);
    }
  return sets;
}

// Opções de posição de todos os vizinhos livres de `from`. `flip` inverte a ordem
// das opções, que só decide empates de energia.
export function expansionOptions(drawing, from, flip) {
  const { neighbors, linear, p } = drawing;
  const center = p[from];
  const free = neighbors[from].filter(({ to }) => !p[to]);
  const rays = sortedBearings(
    center,
    neighbors[from].filter(({ to }) => p[to]).map(({ to }) => p[to])
  );
  const degree = neighbors[from].length;
  // Posições de um centro: 2 se linear; senão ao menos 3 (cadeias em 120°).
  const slots = linear[from] ? 2 : Math.max(degree, 3);
  // Vizinhos terminais intercambiáveis: trocá-los não muda o desenho.
  const key = edge => neighborClass(drawing, edge);
  const options = [];
  for (const directions of directionSets(rays, free.length, slots - degree, slots))
    for (const order of distinctPermutations(free, key)) {
      const entries = order.map(({ to }, k) => [to, point(center, directions[k])]);
      options.push({ entries, penalty: carbonylBelowPenalty(drawing, from, order, entries) });
    }
  if (flip) options.reverse();
  return options;
}

// Convenção de cadeias abertas desenhadas a partir da cadeia principal horizontal:
// grupos carbonila ficam acima quando os dois lados custam o mesmo. Conta tanto o
// oxigênio carbonílico terminal colocado abaixo do seu carbono quanto um carbono
// carbonílico (de carboxila, éster, amida, cetona) colocado abaixo do átomo de onde
// sai.
function carbonylBelowPenalty(drawing, from, order, entries) {
  if (!drawing.backbone.length) return 0;
  const { p } = drawing;
  let penalty = 0;
  order.forEach(({ to, o }, k) => {
    const carbonyl =
      isCarbonylOxygen(drawing, to, o) ||
      drawing.neighbors[to].some(edge => edge.to !== from && isCarbonylOxygen(drawing, edge.to, edge.o));
    if (carbonyl && entries[k][1].y > p[from].y) penalty += CARBONYL_BELOW_COST;
  });
  return penalty;
}

const isCarbonylOxygen = ({ atoms, neighbors }, i, order) =>
  atoms[i].el === 'O' && order >= 1.75 && neighbors[i].length === 1;
