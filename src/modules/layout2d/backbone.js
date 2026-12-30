// Cadeias. A cadeia principal de uma molécula sem anéis (o caminho mais longo entre
// carbonos) é desenhada em zigue-zague horizontal antes dos ramos; chainPaths
// decompõe as partes acíclicas de qualquer molécula em cadeias, que o modelo de
// energia mantém em zigue-zague.
import { chainAxisAngle } from './orientation.js';
import { markedSide } from './molecule.js';
import { BACKBONE_BEAM, ENERGY, LABEL_GAP } from './parameters.js';
import { distance, point } from './plane.js';

// Caminho mais longo (em ligações) entre átomos pesados de uma árvore, com as pontas
// entre os átomos aceitos por `isEnd` (todos os pesados, se nenhum for aceito): duas
// buscas em largura, a segunda a partir do extremo encontrado pela primeira.
function longestPath(drawing, isEnd) {
  const { atoms, neighbors, n, component } = drawing;
  const heavy = component.filter(i => atoms[i].el !== 'H');
  if (!heavy.length) return [];
  const endpoints = heavy.filter(isEnd);
  const targets = new Set(endpoints.length ? endpoints : heavy);
  const farthest = start => {
    const previous = new Int16Array(n).fill(-1),
      depth = new Int16Array(n).fill(-1),
      queue = [start];
    previous[start] = start;
    depth[start] = 0;
    let end = start;
    for (let h = 0; h < queue.length; h++) {
      const current = queue[h];
      if (targets.has(current) && depth[current] > depth[end]) end = current;
      for (const { to } of neighbors[current])
        if (atoms[to].el !== 'H' && depth[to] < 0) {
          previous[to] = current;
          depth[to] = depth[current] + 1;
          queue.push(to);
        }
    }
    return { end, previous };
  };
  const first = farthest([...targets][0]).end,
    second = farthest(first),
    path = [];
  for (let current = second.end; current !== first; current = second.previous[current]) {
    if (current < 0) return [];
    path.push(current);
  }
  path.push(first);
  return path.reverse();
}

// Cadeia principal desenhada primeiro numa molécula sem anéis: o caminho mais longo
// com carbonos nas pontas (os heteroátomos terminais saem dela como ramos).
export const longestCarbonBackbone = drawing => longestPath(drawing, i => drawing.atoms[i].el === 'C');

// Decomposição das partes acíclicas em cadeias. Cada árvore de átomos pesados fora
// de anel (com os átomos de anel vizinhos como pontas) dá uma cadeia principal, o
// seu caminho mais longo (ou a cadeia principal já escolhida, numa molécula sem
// anéis); cada ramo que sai de uma cadeia dá outra, a partir do átomo de onde sai,
// e assim por diante. Cada cadeia é uma lista de átomos consecutivos.
export function chainPaths(drawing) {
  const { atoms, neighbors, component, ringAtoms, backbone } = drawing;
  const isChain = i => atoms[i].el !== 'H' && !ringAtoms.has(i);
  const used = new Set();
  const ringNeighbor = (i, except = -1) =>
    neighbors[i].find(({ to }) => ringAtoms.has(to) && to !== except)?.to ?? -1;
  // Átomo de cadeia livre mais distante de `start` (sem passar por `blocked`),
  // contando um passo a mais para quem termina num anel; devolve o caminho.
  const farthest = (start, blocked) => {
    const previous = new Map([[start, -1]]),
      depth = new Map([[start, 0]]),
      queue = [start];
    let end = start;
    const reach = i => depth.get(i) + (ringNeighbor(i) >= 0 ? 1 : 0);
    for (let h = 0; h < queue.length; h++) {
      const current = queue[h];
      if (reach(current) > reach(end)) end = current;
      for (const { to } of neighbors[current])
        if (isChain(to) && !used.has(to) && to !== blocked && !depth.has(to)) {
          previous.set(to, current);
          depth.set(to, depth.get(current) + 1);
          queue.push(to);
        }
    }
    const path = [];
    for (let current = end; current >= 0; current = previous.get(current)) path.push(current);
    return path.reverse();
  };
  const paths = [];
  const accept = path => {
    for (const i of path) if (isChain(i)) used.add(i);
    paths.push(path);
  };
  // A cadeia principal já escolhida (molécula sem anéis) vem primeiro.
  for (const seed of [...backbone, ...component]) {
    if (!isChain(seed) || used.has(seed)) continue;
    let main;
    if (backbone.includes(seed)) main = [...backbone];
    else {
      const first = farthest(seed, -1).at(-1);
      main = farthest(first, -1);
      const startRing = ringNeighbor(main[0]);
      if (startRing >= 0) main.unshift(startRing);
      const endRing = ringNeighbor(main.at(-1), main.length > 1 ? main[0] : startRing);
      if (endRing >= 0 && (main.length > 1 || endRing !== startRing)) main.push(endRing);
    }
    accept(main);
    // Ramos, em largura: cada um parte de um átomo de uma cadeia já aceita.
    for (let k = paths.length - 1; k < paths.length; k++)
      for (const q of paths[k])
        if (isChain(q))
          for (const { to } of neighbors[q])
            if (isChain(to) && !used.has(to)) {
              const branch = [q, ...farthest(to, q)];
              const endRing = ringNeighbor(branch.at(-1));
              if (endRing >= 0) branch.push(endRing);
              accept(branch);
            }
  }
  return paths;
}

// Classe de um vizinho para a simetria local: átomos terminais com o mesmo elemento,
// carga e ordem de ligação são intercambiáveis (as metilas de uma terc-butila, os
// flúores de um CF3, os oxigênios de um nitro); os demais são únicos.
export function neighborClass(drawing, { to, o }) {
  const { atoms, neighbors } = drawing;
  return neighbors[to].length === 1 ? `${atoms[to].el}|${atoms[to].q ?? 0}|${o}` : `#${to}`;
}

// Se o vizinho `x` de `center` define uma direção de cadeia: não, quando é um entre
// vários átomos terminais intercambiáveis, pois a escolha entre eles é arbitrária.
export function definesChainDirection(drawing, center, x) {
  const edges = drawing.neighbors[center];
  const own = neighborClass(
    drawing,
    edges.find(({ to }) => to === x)
  );
  return edges.filter(edge => neighborClass(drawing, edge) === own).length === 1;
}

// Vizinhos de cada átomo dentro da cadeia principal.
export function backboneNeighborMap(backbone) {
  const map = new Map();
  for (let k = 0; k < backbone.length; k++) {
    const adjacent = [];
    if (k > 0) adjacent.push(backbone[k - 1]);
    if (k + 1 < backbone.length) adjacent.push(backbone[k + 1]);
    map.set(backbone[k], adjacent);
  }
  return map;
}

// Sentido em que a cadeia vira em cada átomo (+1 ou −1; 0 nas pontas e nos átomos
// lineares). Em zigue-zague os sentidos se alternam; numa ligação dupla com os dois
// lados da cadeia do mesmo lado, repetem-se. Várias dessas duplas podem fechar a cadeia
// sobre si mesma: a busca, que guarda em cada átomo as BACKBONE_BEAM melhores
// sequências, admite então sair do zigue-zague numa ligação sem marca.
function backboneTurns(drawing) {
  const { backbone, linear, doubles } = drawing;
  const side = k => markedSide(doubles, ...backbone.slice(k - 2, k + 2));
  let sequences = [
    { turns: [0], points: [point({ x: 0, y: 0 }, 0, 0), point({ x: 0, y: 0 }, 0)], direction: 0, cost: 0 }
  ];
  for (let k = 1; k + 1 < backbone.length; k++) {
    const extended = [];
    for (const { turns, points, direction, cost } of sequences) {
      // Depois de um átomo linear, o zigue-zague continua a partir da última virada.
      const last = turns.findLast(Boolean) ?? -1,
        marked = k > 1 && !linear[backbone[k]] && !linear[backbone[k - 1]] ? side(k) : 0;
      const choices = linear[backbone[k]]
        ? [[0, 0]]
        : marked
          ? [[marked * last, 0]]
          : turns.some(Boolean)
            ? [
                [-last, 0],
                [last, ENERGY.zigzag]
              ]
            : [[1, 0]];
      for (const [turn, extra] of choices) {
        const next = direction + (turn * Math.PI) / 3,
          end = point(points.at(-1), next);
        const overlaps = points.slice(0, -1).filter(q => distance(q, end) < LABEL_GAP.labeled - 1e-6).length;
        extended.push({
          turns: [...turns, turn],
          points: [...points, end],
          direction: next,
          cost: cost + extra + overlaps * ENERGY.crossing
        });
      }
    }
    sequences = extended.sort((a, b) => a.cost - b.cost).slice(0, BACKBONE_BEAM);
  }
  return sequences[0].turns;
}

// Pontos da cadeia principal em zigue-zague (120°, ou 180° em átomos lineares), com o
// eixo da cadeia na horizontal.
export function zigzagPoints(drawing) {
  const { backbone, linear } = drawing;
  const points = [];
  if (!backbone.length) return points;
  points.push({ x: 0, y: 0 });
  if (backbone.length === 1) return points;
  const turns = backboneTurns(drawing);
  let direction = backbone.slice(1, -1).some(i => !linear[i]) ? Math.PI / 6 : 0;
  for (let k = 1; k < backbone.length; k++) {
    // A primeira virada desce: a cadeia começa subindo 30°.
    if (k > 1) direction -= (turns[k - 1] * Math.PI) / 3;
    points.push(point(points[k - 1], direction));
  }
  const start = points[0];
  const rotation = -chainAxisAngle(points),
    ct = Math.cos(rotation),
    st = Math.sin(rotation);
  for (const q of points) {
    const x = q.x - start.x,
      y = q.y - start.y;
    q.x = start.x + x * ct - y * st;
    q.y = start.y + x * st + y * ct;
  }
  return points;
}
