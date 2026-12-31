// Topologia da estrutura 3D: chave de pares, anéis planos, pontes (ligações cuja
// remoção separa a molécula), cadeias de átomos lineares e distâncias topológicas.
import { findRings } from '../graph.js';
import { aromaticMacrocycles } from './macrocycles.js';
import { geometryOf } from './structure.js';

// Chave única de um par de átomos (sem ordem).
export const pairKey = N => (i, j) => (i < j ? i * N + j : j * N + i);

// Anéis mantidos planos, e o conjunto das suas ligações: os de 5 a 7 átomos, todos sp² (aromáticos e conjugados), e os
// grandes aromáticos (`macrocycles`), que também entram em `rings` e em `planar`.
export function planarRings(structure, key) {
  const { n0, bonds, hyb } = structure;
  const rings = findRings(
    n0,
    bonds.filter(b => b.a < n0 && b.b < n0).map(b => [b.a, b.b])
  );
  const planar = rings.filter(
    r => r.length >= 5 && r.length <= 7 && r.every(i => geometryOf(hyb[i]).planar && hyb[i] === 2)
  );
  const planarBonds = new Set(),
    addBonds = r => r.forEach((atom, k) => planarBonds.add(key(atom, r[(k + 1) % r.length])));
  planar.forEach(addBonds);
  const macrocycles = aromaticMacrocycles(structure, key, planar, planarBonds),
    large = macrocycles.map(({ ring }) => ring);
  large.forEach(addBonds);
  return { rings: [...rings, ...large], planar: [...planar, ...large], planarBonds, macrocycles };
}

// Pontes do grafo (busca em profundidade com o menor tempo de visita alcançável). Uma
// ligação só pode ser eixo de rotação se a sua remoção separar o grafo; a busca não
// depende do tamanho dos ciclos.
export function findBridges({ N, nb }, key) {
  const bridges = new Set(),
    visitOrder = new Int16Array(N).fill(-1);
  let nextVisit = 0;
  function visit(atom, parent) {
    const start = nextVisit++;
    visitOrder[atom] = start;
    let lowest = start;
    for (const { n: neighbor } of nb[atom]) {
      if (neighbor === parent) continue;
      if (visitOrder[neighbor] >= 0) lowest = Math.min(lowest, visitOrder[neighbor]);
      else {
        const reached = visit(neighbor, atom);
        if (reached > start) bridges.add(key(atom, neighbor));
        lowest = Math.min(lowest, reached);
      }
    }
    return lowest;
  }
  for (let i = 0; i < N; i++) if (visitOrder[i] < 0) visit(i, -1);
  return bridges;
}

// Átomos lineares (sp com dois vizinhos por pontes) e as cadeias que eles formam, com
// os átomos das pontas: cada cadeia é mantida reta, com os deslocamentos de cada
// átomo ao longo do eixo a partir do centro.
export function linearChains({ N, nb, hyb }, key, bridges, bondLength) {
  const linear = nb.map(
    (list, i) => hyb[i] === 1 && list.length === 2 && list.every(e => bridges.has(key(i, e.n)))
  );
  const axes = [],
    visited = new Set();
  for (let i = 0; i < N; i++) {
    if (!linear[i] || visited.has(i)) continue;
    let previous = nb[i].find(e => !linear[e.n])?.n;
    if (previous === undefined) continue;
    const path = [previous],
      lengths = [0];
    let current = i;
    while (linear[current] && !visited.has(current)) {
      visited.add(current);
      path.push(current);
      lengths.push(lengths[lengths.length - 1] + bondLength(previous, current));
      const next = nb[current].find(e => e.n !== previous).n;
      previous = current;
      current = next;
    }
    if (linear[current]) continue;
    path.push(current);
    lengths.push(lengths[lengths.length - 1] + bondLength(previous, current));
    const mean = lengths.reduce((sum, d) => sum + d, 0) / lengths.length;
    axes.push({ path, offsets: lengths.map(d => d - mean) });
  }
  return { linear, axes };
}

// Eixos retos dos centros com cinco ou seis direções (XeF₂, XeF₄, PF₅): os dois ligantes opostos e o centro. As distâncias
// sozinhas quase não distinguem 175° de 180°.
export function oppositeAxes({ arranged }, key, bridges, bondLength) {
  return arranged.flatMap((arrangement, c) =>
    (arrangement?.straight ?? [])
      .filter(pair => pair.every(i => bridges.has(key(c, i))))
      .map(([a, b]) => {
        const lengths = [0, bondLength(a, c), bondLength(a, c) + bondLength(c, b)],
          mean = (lengths[1] + lengths[2]) / 3;
        return { path: [a, c, b], offsets: lengths.map(d => d - mean) };
      })
  );
}

// Distâncias topológicas entre todos os pares (busca em largura de cada átomo).
export function topologicalDistances({ N, nb }) {
  const distances = new Int16Array(N * N).fill(-1);
  for (let s = 0; s < N; s++) {
    const queue = [s];
    distances[s * N + s] = 0;
    for (let h = 0; h < queue.length; h++) {
      const u = queue[h];
      for (const e of nb[u])
        if (distances[s * N + e.n] < 0) {
          distances[s * N + e.n] = distances[s * N + u] + 1;
          queue.push(e.n);
        }
    }
  }
  return distances;
}

// Átomos do lado de `to` quando a ligação from–to é cortada (incluindo `to`).
export function branchBeyond({ nb }, from, to) {
  const visited = new Set([from, to]),
    queue = [to];
  for (let h = 0; h < queue.length; h++)
    for (const { n: next } of nb[queue[h]])
      if (!visited.has(next)) {
        visited.add(next);
        queue.push(next);
      }
  return queue;
}
