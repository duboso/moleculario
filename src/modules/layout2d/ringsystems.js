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
//                          (projeção baricêntrica de Tutte, 1963; referência completa
//                          nos créditos). É a regra dos desenhos de pontes:
//                          no norbornano, o hexágono por fora e a ponte de um átomo
//                          dentro.
// Cada candidato é refinado com os substituintes em posições provisórias, e fica o
// de menor energia: a mesma energia do resto do layout decide entre as regras. Um sistema
// com pontes que fica muito deformado no plano é desenhado em perspectiva (cages.js), e o que tem anéis pequenos presos num
// anel grande, em colar (macrocycle.js).
import { bestViewedDrawing, cageTemplates, flattened, isPolyhedral, selfOverlap } from './cages.js';
import { betterQuality, createEnergyModel, evaluateQuality } from './energy.js';
import { bestNecklace, longBranchAtoms, necklaceOf, smallRingDistortion } from './macrocycle.js';
import { markedSide } from './molecule.js';
import { CAGE, MACROCYCLE, RIGID_RING_SIZE, RING_ORDER_SIZE_WEIGHT, RING_SYSTEM } from './parameters.js';
import { TAU, bearing, cross, gapAfter, point, reflected, sortedBearings } from './plane.js';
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
function isBridged(system, bonds) {
  if (isPolyhedral(system, bonds)) return true;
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

/* ---------- Ligações duplas E em anel ---------- */

// Num polígono convexo, os vizinhos de uma ligação do anel ficam do mesmo lado dela.
// Uma dupla cuja marca pede lados opostos precisa de um vértice voltado para dentro:
// uma das suas pontas, refletida na corda entre os dois vizinhos, o que preserva o
// comprimento das ligações. Devolve, por dupla do lado errado no desenho atual, as
// reflexões possíveis ({ atom, a, b }); só pontas com dois vizinhos no sistema.
function wrongSideReflections(drawing, system) {
  const { neighbors, doubles, p } = drawing;
  const inSystem = i => neighbors[i].filter(({ to }) => system.member.has(to)).map(({ to }) => to);
  const corrections = [];
  for (const { left, right } of doubles) {
    const ring = system.rings.find(cycle => cycle.includes(left) && cycle.includes(right));
    if (!ring) continue;
    const beside = (i, other) => {
      const k = ring.indexOf(i);
      return [ring.at(k - 1), ring[(k + 1) % ring.length]].find(j => j !== other);
    };
    const a = beside(left, right),
      d = beside(right, left);
    const area = cross(p[left], p[right], p[a]) * cross(p[left], p[right], p[d]);
    if (area * markedSide(doubles, a, left, right, d) > 0) continue;
    corrections.push(
      [
        { atom: left, a, b: right },
        { atom: right, a: d, b: left }
      ].filter(({ atom }) => inSystem(atom).length === 2)
    );
  }
  return corrections.filter(list => list.length);
}

function reflect(p, { atom, a, b }) {
  p[atom] = reflected(p[atom], p[a], p[b]);
}

/* ---------- Escolha do molde ---------- */

// Refina o sistema desenhado em drawing.p (só ele posicionado) com os
// substituintes em posições provisórias e devolve a energia e as posições.
function settle(drawing, system) {
  const { p } = drawing;
  const provisional = placeProvisionalSubstituents(drawing, system.atoms);
  const provisionalSet = new Set(provisional);
  const quality = refine(drawing, [...system.atoms, ...provisional], provisionalSet);
  const points = new Map([...system.atoms, ...provisional].map(i => [i, p[i]]));
  for (const i of provisional) p[i] = null;
  return { quality, points };
}

// Moldes do sistema, do melhor para o pior: { points, exits }, com `points` as posições
// locais dos seus átomos (Map átomo → ponto) e `exits` as dos substituintes, nas gaiolas em
// perspectiva, ou null; `crossings`, se existe, é o número de cruzamentos que a
// profundidade mostra e que não precisam ser desfeitos; `folded`, se o sistema passa sobre
// si mesmo e ficou plano; `roomy`, os anéis grandes que podem ter substituintes dentro (drawing.roomyRings). Os que têm a mesma energia são o mesmo desenho e entram uma vez.
export function ringSystemTemplates(drawing, system) {
  const { p } = drawing;
  const clear = () => system.atoms.forEach(i => (p[i] = null));
  const results = [];
  const keep = result => {
    results.push(result);
    clear();
  };
  // Um desenho inicial e, se alguma dupla de anel ficou do lado errado, as suas versões
  // corrigidas: cada dupla por uma das pontas, em até RING_SYSTEM.reflections combinações.
  const keepWithCorrections = () => {
    const corrections = wrongSideReflections(drawing, system),
      initial = system.atoms.map(i => p[i]);
    keep(settle(drawing, system));
    const combinations = corrections.length ? Math.min(RING_SYSTEM.reflections, 2 ** corrections.length) : 0;
    for (let choice = 0; choice < combinations; choice++) {
      system.atoms.forEach((i, k) => (p[i] = initial[k]));
      corrections.forEach((list, k) => reflect(p, list[(choice >> k) % list.length]));
      keep(settle(drawing, system));
    }
  };
  for (const first of startingRings(drawing, system)) {
    drawFusedFrom(drawing, system, first);
    keepWithCorrections();
  }
  // Faces externas: em sistemas com pontes e onde a construção de fusões não evitou
  // erros de leitura (gaiolas como o cubano e o prismano).
  const faces =
    isBridged(system, drawing.bonds) || results.every(({ quality }) => quality.defects)
      ? outerFaceCandidates(drawing, system)
      : [];
  for (const cycle of faces) {
    drawAroundFace(drawing, system, cycle);
    keepWithCorrections();
  }
  const ranked = [];
  while (results.length && ranked.length < RING_SYSTEM.alternatives) {
    const best = results.reduce((a, b) => (betterQuality(b.quality, a.quality) ? b : a));
    ranked.push(best);
    for (let k = results.length - 1; k >= 0; k--)
      if (!betterQuality(best.quality, results[k].quality)) results.splice(k, 1);
  }
  const [flat] = ranked,
    bridged = isBridged(system, drawing.bonds),
    { hidden, crossed } = bridged ? {} : selfOverlap(system, drawing, flat.points);
  const folded = drawing.perspective ? hidden || crossed : hidden;
  const necklace = bridged ? regularNecklace(drawing, system, flat) : null;
  if (necklace) return [necklace];
  if ((drawing.perspective && bridged) || (folded && drawing.isOrdered)) {
    const cages = cageTemplates(drawing, system, flat.points, hidden),
      viewed = bridged && !cages?.needed && flat.quality.defects ? bestViewed(drawing, system, flat) : null,
      templates = viewed ? [viewed] : cages?.templates;
    if (templates) return drawing.perspective ? templates : templates.map(flattened);
  }
  return ranked.map(({ points }) => ({
    points: new Map(system.atoms.map(i => [i, points.get(i)])),
    exits: null,
    folded
  }));
}

// O desenho em colar (macrocycle.js) de um sistema cujos anéis pequenos ficaram amassados em `flat`, o melhor desenho plano,
// ou null se o sistema não é um colar ou se o desenho não é melhor. Nele, os substituintes
// curtos podem ficar dentro do anel grande.
function regularNecklace(drawing, system, flat) {
  if (!flat.quality.defects && smallRingDistortion(system, flat.points) <= MACROCYCLE.distortion) return null;
  const beads = necklaceOf(drawing, system);
  if (!beads || beads.filter(({ group }) => group).length > MACROCYCLE.maxGroups) return null;
  const { p, energy } = drawing;
  const shapes = beads.map(({ group }) => {
    if (!group) return null;
    drawFusedFrom(drawing, group, startingRings(drawing, group)[0]);
    refine(drawing, group.atoms);
    const shape = new Map(group.atoms.map(i => [i, p[i]]));
    for (const i of group.atoms) p[i] = null;
    return shape;
  });
  const longBranches = longBranchAtoms(drawing, system),
    roomy = new Map(
      system.rings.filter(ring => ring.length > RIGID_RING_SIZE).map(ring => [ring, longBranches])
    );
  drawing.energy = createEnergyModel({ ...drawing, roomyRings: roomy });
  const best = bestNecklace(drawing, system, beads, shapes, () => settle(drawing, system), betterQuality);
  for (const [i, q] of flat.points) p[i] = q;
  const flatQuality = evaluateQuality(
    drawing.energy,
    p,
    new Set([...flat.points.keys()].filter(i => !system.member.has(i)))
  );
  for (const i of flat.points.keys()) p[i] = null;
  drawing.energy = energy;
  const { quality, points } = betterQuality(flatQuality, best.quality)
    ? { quality: flatQuality, points: flat.points }
    : best;
  if (quality.defects || smallRingDistortion(system, points) > MACROCYCLE.distortion) return null;
  return { points: new Map(system.atoms.map(i => [i, points.get(i)])), exits: null, roomy };
}

// O melhor desenho plano com profundidade (bestViewedDrawing), ou null se `flat`, o melhor sem
// ela, tem menos defeitos além dos cruzamentos ou custa menos.
function bestViewed(drawing, system, flat) {
  if (system.atoms.length > CAGE.maxAtoms) return null;
  const others = ({ quality, crossings, wrongCenters }) =>
      Math.max(0, quality.defects - crossings) + wrongCenters,
    total = ({ quality, crossings, cost }) =>
      quality.energy - CAGE.shownCrossing * crossings + CAGE.readingWeight * cost,
    better = (a, b) => others(a) < others(b) || (others(a) === others(b) && total(a) < total(b) - 1e-6);
  const best = bestViewedDrawing(drawing, system, () => settle(drawing, system), better);
  return total(best) < flat.quality.energy && best.quality.defects <= flat.quality.defects + best.crossings
    ? { points: best.points, exits: null, crossings: best.crossings }
    : null;
}

// Opções de encaixe de um molde pelo átomo `anchor`, já posicionado e ligado ao
// átomo `parent`: o maior setor livre de anchor no molde (numa gaiola em perspectiva, o
// lugar do substituinte) aponta para parent, com e sem espelhamento. Espelhado, o molde é
// visto do outro lado: a profundidade se inverte.
export function templatePlacements(drawing, system, template, anchor, parent) {
  const { neighbors, p } = drawing;
  const origin = template.points.get(anchor);
  const inside = neighbors[anchor].filter(({ to }) => system.member.has(to)).map(({ to }) => to);
  const target = bearing(p[anchor], p[parent]);
  return [1, -1].map(mirror => {
    const localPoint = q => ({ x: q.x - origin.x, y: mirror * (q.y - origin.y) });
    const local = i => localPoint(template.points.get(i));
    const rays = template.exits ? [] : sortedBearings({ x: 0, y: 0 }, inside.map(local));
    let exit = template.exits ? bearing({ x: 0, y: 0 }, localPoint(template.exits.get(parent))) : 0,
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
    const place = (q, v = localPoint(q)) => ({
      x: p[anchor].x + v.x * c - v.y * s,
      y: p[anchor].y + v.x * s + v.y * c,
      ...(q.z !== undefined && { z: mirror * q.z })
    });
    const entries = system.atoms.filter(i => i !== anchor).map(i => [i, place(template.points.get(i))]);
    const exits = template.exits && new Map([...template.exits].map(([i, q]) => [i, place(q)]));
    return { entries, exits, depth: origin.z === undefined ? undefined : mirror * origin.z };
  });
}
