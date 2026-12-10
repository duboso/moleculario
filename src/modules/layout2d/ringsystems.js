// Sistemas de anéis: conjuntos de átomos ligados por ligações cíclicas (anéis
// fundidos, espiro e com pontes). Cada sistema é desenhado isoladamente, como um
// molde, e depois encaixado na molécula como peça rígida.
//
// Os candidatos a molde vêm de duas regras:
//   construção de fusões   a partir de um anel inicial, cada anel seguinte é o que
//                          tem mais átomos já desenhados (polígono regular ou arcos
//                          entre esses átomos); há um candidato por anel inicial;
//   face externa           um ciclo que deixa todo o resto do sistema do lado de
//                          dentro sem cruzamentos é desenhado como polígono regular, e
//                          os átomos internos vão para a média dos vizinhos
//                          (projeção baricêntrica). É a regra dos desenhos de pontes:
//                          no norbornano, o hexágono por fora e a ponte de um átomo
//                          dentro.
// Cada candidato é refinado com os substituintes em posições provisórias, e fica o
// de menor energia: a mesma energia do resto do layout decide entre as regras.
import { betterQuality, evaluateQuality } from './energy.js';
import { RING_ORDER_SIZE_WEIGHT, RING_SYSTEM } from './parameters.js';
import { TAU, bearing, gapAfter, point, sortedBearings } from './plane.js';
import { placeProvisionalSubstituents, refine } from './relaxation.js';
import { drawRing } from './rings.js';

export function findRingSystems(drawing) {
  const { bonds, component, neighbors, ringEdges, rings } = drawing;
  const systemOf = new Map(),
    systems = [];
  for (const start of component) {
    if (systemOf.has(start) || !neighbors[start].some(e => ringEdges.has(e.id))) continue;
    const index = systems.length,
      atoms = [start];
    systemOf.set(start, index);
    for (let h = 0; h < atoms.length; h++)
      for (const { to, id } of neighbors[atoms[h]])
        if (ringEdges.has(id) && !systemOf.has(to)) {
          systemOf.set(to, index);
          atoms.push(to);
        }
    const member = new Set(atoms);
    systems.push({
      index,
      atoms,
      member,
      rings: rings.filter(ring => member.has(ring[0])),
      edges: [...ringEdges].filter(id => member.has(bonds[id].a))
    });
  }
  return { systems, systemOf };
}

/* ---------- Construção de fusões ---------- */

function drawFusedFrom(drawing, system, first) {
  const { p } = drawing;
  drawRing(drawing, first);
  const pending = system.rings.filter(ring => ring !== first);
  while (pending.length) {
    let next = -1,
      score = -Infinity;
    for (const [k, ring] of pending.entries()) {
      const count = ring.reduce((sum, i) => sum + Number(Boolean(p[i])), 0);
      if (!count) continue;
      const candidate = count * 2 + count / ring.length - ring.length * RING_ORDER_SIZE_WEIGHT;
      if (candidate > score + 1e-9) {
        next = k;
        score = candidate;
      }
    }
    if (next < 0) break;
    drawRing(drawing, pending.splice(next, 1)[0]);
  }
}

// Anéis iniciais em ordem de preferência: o mais fundido (mais ligações em comum
// com outros anéis), depois o maior.
function startingRings(drawing, system) {
  const { n } = drawing;
  const edgeKey = (a, b) => Math.min(a, b) * n + Math.max(a, b);
  const uses = new Map();
  const ringEdgeKeys = system.rings.map(ring => ring.map((a, k) => edgeKey(a, ring[(k + 1) % ring.length])));
  for (const keys of ringEdgeKeys) for (const key of keys) uses.set(key, (uses.get(key) ?? 0) + 1);
  const fusion = ringEdgeKeys.map(keys => keys.filter(key => uses.get(key) > 1).length);
  return system.rings
    .map((ring, k) => ({ ring, fusion: fusion[k] }))
    .sort((a, b) => b.fusion - a.fusion || b.ring.length - a.ring.length)
    .slice(0, RING_SYSTEM.constructiveStarts)
    .map(({ ring }) => ring);
}

/* ---------- Face externa ---------- */

// Ordena as arestas (ids de ligação) de um ciclo simples; null se não forem um.
function orderCycle(drawing, edgeIds) {
  const { bonds } = drawing;
  const adjacent = new Map();
  for (const id of edgeIds)
    for (const [x, y] of [
      [bonds[id].a, bonds[id].b],
      [bonds[id].b, bonds[id].a]
    ]) {
      if (!adjacent.has(x)) adjacent.set(x, []);
      adjacent.get(x).push(y);
    }
  if ([...adjacent.values()].some(list => list.length !== 2)) return null;
  const start = adjacent.keys().next().value,
    cycle = [start];
  let previous = start,
    current = adjacent.get(start)[0];
  while (current !== start) {
    cycle.push(current);
    const [x, y] = adjacent.get(current);
    [previous, current] = [current, x === previous ? y : x];
  }
  return cycle.length === adjacent.size ? cycle : null;
}

// Partes do sistema fora do ciclo: cada uma com as posições, no ciclo, dos átomos
// a que se liga. Uma corda (ligação entre dois átomos do ciclo) é uma parte sem
// átomos próprios.
function cycleFragments(drawing, system, cycle) {
  const { bonds } = drawing;
  const position = new Map(cycle.map((a, k) => [a, k]));
  const cycleEdges = new Set(
    cycle.map(
      (a, k) => Math.min(a, cycle[(k + 1) % cycle.length]) + ':' + Math.max(a, cycle[(k + 1) % cycle.length])
    )
  );
  const fragments = [];
  const inner = new Map();
  for (const id of system.edges) {
    const { a, b } = bonds[id];
    if (position.has(a) && position.has(b)) {
      if (!cycleEdges.has(Math.min(a, b) + ':' + Math.max(a, b)))
        fragments.push([position.get(a), position.get(b)]);
      continue;
    }
    for (const [x, y] of [
      [a, b],
      [b, a]
    ])
      if (!position.has(x)) {
        if (!inner.has(x)) inner.set(x, []);
        inner.get(x).push(y);
      }
  }
  const seen = new Set();
  for (const start of inner.keys()) {
    if (seen.has(start)) continue;
    const queue = [start],
      attachments = new Set();
    seen.add(start);
    for (let h = 0; h < queue.length; h++)
      for (const y of inner.get(queue[h])) {
        if (position.has(y)) attachments.add(position.get(y));
        else if (!seen.has(y)) {
          seen.add(y);
          queue.push(y);
        }
      }
    fragments.push([...attachments]);
  }
  return fragments;
}

// Duas partes não cabem juntas dentro do ciclo se os seus pontos de ligação se
// alternam ao longo dele (ou se coincidem em três ou mais pontos).
function fragmentsConflict(first, second) {
  const a = [...new Set(first)].sort((x, y) => x - y),
    b = [...new Set(second)].sort((x, y) => x - y);
  if (a.length >= 3 && a.length === b.length && a.every((x, k) => x === b[k])) return true;
  for (let i = 0; i < a.length; i++)
    for (let j = i + 1; j < a.length; j++) {
      const inside = b.some(x => x > a[i] && x < a[j]),
        outside = b.some(x => x < a[i] || x > a[j]);
      if (inside && outside) return true;
    }
  return false;
}

// Sistema com pontes (no sentido da nomenclatura de von Baeyer): dois anéis
// compartilham três ou mais átomos, ou há mais anéis que o número ciclomático
// (ligações − átomos + 1), como nas gaiolas em que cada face divide só arestas.
// Em sistemas fundidos (orto, peri, espiro) os anéis já são as faces do desenho.
function isBridged(system) {
  if (system.rings.length > system.edges.length - system.atoms.length + 1) return true;
  const sets = system.rings.map(ring => new Set(ring));
  for (let i = 0; i < sets.length; i++)
    for (let j = i + 1; j < sets.length; j++) {
      let shared = 0;
      for (const atom of sets[i]) if (sets[j].has(atom) && ++shared >= 3) return true;
    }
  return false;
}

// Ciclos que podem ser a face externa: combinações (diferença simétrica) de até
// RING_SYSTEM.combinedRings anéis que formam um ciclo simples com todo o resto do
// sistema ligado a ele em dois ou mais pontos e sem partes que se cruzem. Os mais
// longos primeiro.
function outerFaceCandidates(drawing, system) {
  if (system.rings.length < 2 || system.rings.length > RING_SYSTEM.maxRingsForFaces) return [];
  const { neighbors } = drawing;
  const ringEdges = system.rings.map(
    ring => new Set(ring.map((a, k) => neighbors[a].find(e => e.to === ring[(k + 1) % ring.length]).id))
  );
  const xor = (x, y) => {
    const result = new Set(x);
    for (const id of y) result.has(id) ? result.delete(id) : result.add(id);
    return result;
  };
  const found = new Map();
  const consider = edges => {
    const key = [...edges].sort((x, y) => x - y).join(',');
    if (found.has(key)) return;
    found.set(key, null);
    const cycle = orderCycle(drawing, edges);
    if (!cycle) return;
    const fragments = cycleFragments(drawing, system, cycle);
    if (!fragments.length || fragments.some(f => new Set(f).size < 2)) return;
    for (let i = 0; i < fragments.length; i++)
      for (let j = i + 1; j < fragments.length; j++)
        if (fragmentsConflict(fragments[i], fragments[j])) return;
    found.set(key, cycle);
  };
  const combine = (edges, from, depth) => {
    for (let k = from; k < ringEdges.length; k++) {
      const next = edges ? xor(edges, ringEdges[k]) : ringEdges[k];
      if (!next.size) continue;
      consider(next);
      if (depth + 1 < RING_SYSTEM.combinedRings) combine(next, k + 1, depth + 1);
    }
  };
  combine(null, 0, 0);
  return [...found.values()]
    .filter(Boolean)
    .sort((a, b) => b.length - a.length || Math.min(...a) - Math.min(...b))
    .slice(0, RING_SYSTEM.outerFaces);
}

function drawAroundFace(drawing, system, cycle) {
  const { bonds, p } = drawing;
  const step = TAU / cycle.length,
    radius = 0.5 / Math.sin(step / 2);
  cycle.forEach((a, k) => (p[a] = point({ x: 0, y: 0 }, k * step, radius)));
  const onCycle = new Set(cycle),
    interior = system.atoms.filter(i => !onCycle.has(i));
  const linked = new Map(interior.map(i => [i, []]));
  for (const id of system.edges) {
    const { a, b } = bonds[id];
    if (linked.has(a)) linked.get(a).push(b);
    if (linked.has(b)) linked.get(b).push(a);
  }
  for (const i of interior) p[i] = { x: 0, y: 0 };
  for (let sweep = 0; sweep < RING_SYSTEM.barycentricSweeps; sweep++)
    for (const i of interior) {
      const list = linked.get(i);
      let x = 0,
        y = 0;
      for (const j of list) {
        x += p[j].x;
        y += p[j].y;
      }
      p[i] = { x: x / list.length, y: y / list.length };
    }
}

/* ---------- Escolha do molde ---------- */

// Refina o sistema desenhado em drawing.p (só ele posicionado) com os
// substituintes em posições provisórias e devolve a energia e as posições.
function settle(drawing, system) {
  const { p } = drawing;
  const provisional = placeProvisionalSubstituents(drawing, system.atoms);
  refine(drawing, [...system.atoms, ...provisional]);
  const quality = evaluateQuality(drawing.energy, p);
  const points = system.atoms.map(i => p[i]);
  for (const i of provisional) p[i] = null;
  return { quality, points };
}

// Molde do sistema: posições locais dos seus átomos (Map átomo → ponto).
export function ringSystemTemplate(drawing, system) {
  const { p } = drawing;
  const clear = () => system.atoms.forEach(i => (p[i] = null));
  let best = null;
  const keep = result => {
    if (!best || betterQuality(result.quality, best.quality)) best = result;
    clear();
  };
  for (const first of startingRings(drawing, system)) {
    drawFusedFrom(drawing, system, first);
    keep(settle(drawing, system));
  }
  // Faces externas: em sistemas com pontes e onde a construção de fusões não evitou
  // erros de leitura (gaiolas como o cubano e o prismano).
  const faces = isBridged(system) || best.quality.defects ? outerFaceCandidates(drawing, system) : [];
  for (const cycle of faces) {
    drawAroundFace(drawing, system, cycle);
    keep(settle(drawing, system));
  }
  return new Map(system.atoms.map((i, k) => [i, best.points[k]]));
}

// Opções de encaixe de um molde pelo átomo `anchor`, já posicionado e ligado ao
// átomo `parent`: o maior setor livre de anchor no molde aponta para parent, com e
// sem espelhamento.
export function templatePlacements(drawing, system, template, anchor, parent) {
  const { neighbors, p } = drawing;
  const origin = template.get(anchor);
  const inside = neighbors[anchor].filter(({ to }) => system.member.has(to)).map(({ to }) => to);
  const target = bearing(p[anchor], p[parent]);
  return [1, -1].map(mirror => {
    const local = i => {
      const q = template.get(i);
      return { x: q.x - origin.x, y: mirror * (q.y - origin.y) };
    };
    const rays = sortedBearings({ x: 0, y: 0 }, inside.map(local));
    let exit = 0,
      widest = -1;
    for (let k = 0; k < rays.length; k++) {
      const gap = gapAfter(rays, k);
      if (gap > widest) {
        widest = gap;
        exit = rays[k] + gap / 2;
      }
    }
    const turn = target - exit,
      c = Math.cos(turn),
      s = Math.sin(turn);
    const entries = system.atoms
      .filter(i => i !== anchor)
      .map(i => {
        const v = local(i);
        return [i, { x: p[anchor].x + v.x * c - v.y * s, y: p[anchor].y + v.x * s + v.y * c }];
      });
    return { entries };
  });
}
