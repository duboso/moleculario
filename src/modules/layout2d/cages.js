// Gaiolas em perspectiva: um sistema de anéis com pontes que não cabe no plano sem ligações muito desiguais ou átomos
// sobrepostos é desenhado como um modelo 3D (cage-shape.js) visto da direção mais legível (cage-view.js). O molde traz a
// profundidade z de cada átomo (positiva para o leitor), que interrompe a ligação de trás em cada cruzamento, e a posição
// dos substituintes diretos. No resto do layout, a gaiola é uma peça rígida. Um sistema com pontes que cabe no plano com
// algum cruzamento continua plano, mas recebe a profundidade (`bestViewedDrawing`). Um sistema sem pontes que passa sobre
// si mesmo no plano, como a espiral dos helicenos, segue o caminho das gaiolas.
import { cageShapes, orientedVolume } from './cage-shape.js';
import { bestViews, countCrossings, mostLegible, readingCost, spreadViews } from './cage-view.js';
import { CAGE, CAGE_SHAPE, RING_SYSTEM } from './parameters.js';
import { distance, insidePolygon, reflected } from './plane.js';

/* Átomos que formam a peça rígida: os do sistema e os ligados diretamente a eles. */
export const cageMembers = ({ neighbors }, system) => [
  ...new Set([...system.atoms, ...system.atoms.flatMap(i => neighbors[i].map(({ to }) => to))])
];

/* Se dois átomos pertencem à mesma gaiola, cujas distâncias internas são as da vista e não contam como defeito. */
export const inSameCage = (cagesOf, i, j) =>
  cagesOf.size > 0 && Boolean(cagesOf.get(i)?.some(cage => cagesOf.get(j)?.includes(cage)));

// O sistema e os seus substituintes diretos com índices locais, para cage-shape.js e cage-view.js. Os átomos do sistema vêm
// primeiro em `members`.
function describe(drawing, system) {
  const { atoms, bonds, linear } = drawing,
    members = cageMembers(drawing, system),
    index = new Map(members.map((i, k) => [i, k])),
    local = list => list.map(i => index.get(i)),
    own = bonds
      .filter(({ a, b }) => index.has(a) && index.has(b) && (system.member.has(a) || system.member.has(b)))
      .map(({ a, b, o }) => {
        const [first, second] = local([a, b]).sort((p, q) => p - q);
        return { a: first, b: second, o };
      })
      .sort((p, q) => p.a - q.a || p.b - q.b),
    pairs = own.map(({ a, b }) => [a, b]),
    linked = members.map(() => []);
  for (const [a, b] of pairs) {
    linked[a].push(b);
    linked[b].push(a);
  }
  const rings = system.rings.map(local),
    polyhedral = isPolyhedral(system, bonds),
    // Os que só estão fundidos à gaiola, sem fazer parte dela.
    openRings = system.rings
      .filter(ring => !polyhedral && !system.rings.some(other => other !== ring && sharesBridge(ring, other)))
      .map(local),
    labeled = members.map(i => atoms[i].el !== 'C' || Boolean(atoms[i].q)),
    centers = members.map(i => {
      const { stereo } = atoms[i],
        known = stereo && system.member.has(i) && stereo.refs.every(ref => ref === null || index.has(ref));
      return {
        linear: linear[i],
        stereo: known && {
          parity: stereo.parity,
          refs: stereo.refs.map(ref => (ref === null ? null : index.get(ref)))
        }
      };
    });
  return {
    members,
    pairs,
    linked,
    ringPairs: system.edges.map(id => local([bonds[id].a, bonds[id].b])),
    ringLists: { rings, openRings, linear: members.map(i => linear[i]), labeled },
    centers,
    shapes: starts => cageShapes(centers, own, rings, starts)
  };
}

/* Moldes de um sistema com pontes que cabe no plano, mas com cruzamentos, e não é uma gaiola (ciclodextrinas): o desenho
   parte de várias vistas da forma 3D, cujas ligações são depois regularizadas no plano por `settle`, e guarda a
   profundidade da vista, que mostra qual ligação passa na frente. Uma ponte pode passar sobre os anéis em que se apoia, com
   três ou mais átomos em comum, mas custa cair sobre um anel só fundido a ela. `settle` devolve { quality, points }, com os
   átomos em drawing.p. As melhores ainda têm cada vértice de anel rebatido para o outro lado dos seus dois vizinhos,
   enquanto isso as melhorar (`better`). Devolve a melhor: { points, quality, crossings, wrongCenters, cost }, com
   `wrongCenters` o número de centros cuja configuração a profundidade não mostra. */
export function bestViewedDrawing(drawing, system, settle, better) {
  const { members, pairs, linked, ringLists, centers, shapes } = describe(drawing, system),
    { rings } = ringLists,
    fused = rings.flatMap(ring =>
      rings
        .filter(other => other !== ring && other.filter(i => ring.includes(i)).length < 3)
        .map(other => ({ ring, others: other.filter(i => !ring.includes(i)) }))
    ),
    { p } = drawing,
    size = system.atoms.length;
  // O desenho regularizado a partir de `start`, com a profundidade de `view`.
  const settled = (start, view) => {
    system.atoms.forEach((i, k) => (p[i] = start[k]));
    const { quality, points } = settle(),
      middle = view.slice(0, size).reduce((sum, { z }) => sum + z, 0) / size,
      placed = members.map((i, k) => ({ ...points.get(i), z: view[k].z - middle }));
    for (const i of system.atoms) p[i] = null;
    const overlaps = fused.reduce((sum, { ring, others }) => {
      const polygon = ring.map(i => placed[i]);
      return sum + others.filter(i => insidePolygon(placed[i], polygon)).length;
    }, 0);
    return {
      view,
      quality,
      points: new Map(system.atoms.map((i, k) => [i, placed[k]])),
      crossings: countCrossings(placed, pairs),
      wrongCenters: centers.filter(({ stereo }, k) => {
        if (!stereo) return false;
        const members = stereo.refs.map(ref => ref ?? k);
        return (
          orientedVolume(
            placed.map(({ x, y, z }) => [x, -y, z]),
            members
          ) *
            stereo.parity <=
          0
        );
      }).length,
      cost: readingCost(placed, pairs, linked, ringLists) + CAGE.fusedOverlap * overlaps
    };
  };
  // O mesmo desenho, alcançado de outra vista, entra uma vez.
  const distinct = (drawn, k, list) =>
    list.findIndex(({ quality }) => Math.abs(quality.energy - drawn.quality.energy) < CAGE.sameEnergy) === k;
  const byQuality = (a, b) => (better(a, b) ? -1 : better(b, a) ? 1 : 0),
    // As ligações encurtadas pela vista crescem para as de comprimento 1.
    enlarged = ({ x, y }) => ({ x: x * CAGE.viewedScale, y: y * CAGE.viewedScale }),
    vertices = system.atoms
      .map((i, k) => ({ k, around: linked[k].filter(other => other < size) }))
      .filter(({ around }) => around.length === 2);
  return spreadViews(shapes()[0], CAGE.viewedDirections)
    .map(view => settled(view.slice(0, size).map(enlarged), view))
    .sort(byQuality)
    .filter(distinct)
    .slice(0, size > CAGE.largeSize ? 1 : CAGE.viewedRefined)
    .map(drawn => {
      for (let round = 0; round < CAGE.viewedRounds; round++) {
        const placed = [...drawn.points.values()],
          next = vertices
            .map(({ k, around: [a, b] }) => {
              const start = placed.slice();
              start[k] = reflected(placed[k], placed[a], placed[b]);
              return settled(start, drawn.view);
            })
            .sort(byQuality)[0];
        if (!next || !better(next, drawn)) break;
        drawn = next;
      }
      return drawn;
    })
    .sort(byQuality)[0];
}

/* Se todo átomo do sistema tem três ou mais ligações de anel, como nos poliedros (cubano, prismano). */
export function isPolyhedral({ atoms, edges }, bonds) {
  const degree = new Map(atoms.map(i => [i, 0]));
  for (const id of edges) for (const i of [bonds[id].a, bonds[id].b]) degree.set(i, degree.get(i) + 1);
  return [...degree.values()].every(count => count >= 3);
}
// Se dois anéis têm uma ponte em comum: três ou mais átomos.
const sharesBridge = (ring, other) => other.filter(i => ring.includes(i)).length >= 3;

/* Se o sistema é ou tem uma gaiola: dois anéis pequenos com três ou mais átomos em comum, fundidos ou não a outros. */
const hasCage = (system, bonds) =>
  isPolyhedral(system, bonds) ||
  system.rings.some((ring, k) =>
    system.rings
      .slice(k + 1)
      .some(other => Math.max(ring.length, other.length) <= CAGE.largestRing && sharesBridge(ring, other))
  );

/* Como o sistema passa sobre si mesmo em `points` (Map átomo → ponto): `hidden`, se dois átomos não ligados ficam quase no
   mesmo ponto; `crossed`, se duas ligações se cruzam. */
export function selfOverlap({ atoms, edges }, { bonds, neighbors }, points) {
  const pairs = edges.map(id => [bonds[id].a, bonds[id].b]),
    length = pairs.reduce((sum, [a, b]) => sum + distance(points.get(a), points.get(b)), 0) / pairs.length,
    isLinked = (i, j) => neighbors[i].some(({ to }) => to === j);
  return {
    hidden: atoms.some((i, k) =>
      atoms
        .slice(k + 1)
        .some(j => distance(points.get(i), points.get(j)) < CAGE.samePoint * length && !isLinked(i, j))
    ),
    crossed: countCrossings(Object.fromEntries(points), pairs) > 0
  };
}

/* O mesmo molde, sem a profundidade. */
export function flattened({ points, exits }) {
  const flat = map => new Map([...map].map(([i, { x, y }]) => [i, { x, y }]));
  return { points: flat(points), exits: flat(exits) };
}

/* Os moldes em perspectiva do sistema: { templates, needed }. `templates`, do mais legível ao menos: { points, exits }, com
   `points` um Map átomo → { x, y, z } e `exits` um Map substituinte → ponto. `needed`: se o sistema é ou tem uma gaiola ou só
   cabe no plano deformado; senão, um desenho regular com profundidade é preferível. `flat`: um Map com o melhor desenho
   plano dos átomos e dos substituintes, e `hidden`, se nele há átomos encobertos: qualquer vista mais legível serve. Null se o
   desenho plano serve. */
export function cageTemplates(drawing, system, flat, hidden) {
  if (system.atoms.length > CAGE.maxAtoms) return null;
  const { members, pairs, linked, ringPairs, ringLists, shapes } = describe(drawing, system);
  // Em ligações de anel de comprimento médio 1, com a profundidade a partir da média.
  const scaled = points => {
    const mean =
      ringPairs.reduce((sum, [a, b]) => sum + distance(points[a], points[b]), 0) / ringPairs.length || 1;
    const middle = points.reduce((sum, { z = 0 }) => sum + z, 0) / points.length;
    return points.map(({ x, y, z = 0 }) => ({ x: x / mean, y: y / mean, z: (z - middle) / mean }));
  };

  const plane = scaled(members.map(i => flat.get(i))),
    lengths = ringPairs.map(([a, b]) => distance(plane[a], plane[b])),
    distorted = Math.max(...lengths) > CAGE.distortion * Math.min(...lengths),
    cost = readingCost(plane, pairs, linked, ringLists);
  const size = system.atoms.length,
    ringCost = readingCost(
      plane.slice(0, size),
      ringPairs,
      linked.slice(0, size).map(list => list.filter(i => i < size))
    );
  const caged = hasCage(system, drawing.bonds);
  if (!caged && !distorted && ringCost < CAGE.unreadable) return null;
  const deformation = lengths.reduce((sum, length) => sum + Math.log(Math.max(length, 0.01)) ** 2, 0),
    better = distorted ? cost + CAGE.distortionWeight * deformation : hidden ? cost : CAGE.clearGain * cost;

  const [shape, ...alike] = shapes(hidden ? CAGE_SHAPE.foldedStarts : undefined),
    viewsOf = seen => bestViews(seen, pairs, ringLists, RING_SYSTEM.alternatives);
  let views = viewsOf(shape);
  // Outra forma igualmente boa só toma o lugar da primeira se for bem mais legível.
  if (caged || hidden)
    for (const other of mostLegible(alike, pairs, ringLists, CAGE_SHAPE.compared)) {
      const found = viewsOf(other);
      if (found[0].cost < CAGE_SHAPE.clearGain * views[0].cost) views = found;
    }
  if (!caged && views[0].cost > better) return null;
  const templates = views.map(view => {
    const points = scaled(view.points),
      template = { points: new Map(), exits: new Map() };
    members.forEach((i, k) => (system.member.has(i) ? template.points : template.exits).set(i, points[k]));
    return template;
  });
  return { templates, needed: caged || distorted };
}
