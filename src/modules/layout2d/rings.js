// Desenho de um anel: polígono regular quando tem no máximo um átomo já
// posicionado; senão, arcos que fecham entre os átomos já posicionados.
import { commitCheapest } from './placement.js';
import { TAU, bearing, distance, gapAfter, point, sortedBearings } from './plane.js';

function polygonOptions(drawing, ring, anchor) {
  const { neighbors, p } = drawing;
  const start = anchor < 0 ? 0 : ring.indexOf(anchor);
  const order = ring.slice(start).concat(ring.slice(0, start));
  const step = TAU / order.length,
    radius = 0.5 / Math.sin(step / 2);
  // O centro do polígono fica na bissetriz de um setor livre do átomo de fusão;
  // com um só vizinho, também nas direções a ±72° da oposta a ele.
  const directions = [];
  if (anchor < 0) directions.push(0);
  else {
    const rays = sortedBearings(
      p[anchor],
      neighbors[anchor].filter(e => p[e.to]).map(e => p[e.to])
    );
    if (!rays.length) directions.push(0);
    for (let i = 0; i < rays.length; i++) {
      const gap = gapAfter(rays, i);
      if (gap < 1e-8) continue;
      directions.push(rays[i] + gap / 2);
      if (rays.length === 1) directions.push(rays[i] + (2 * TAU) / 5, rays[i] + (3 * TAU) / 5);
    }
  }
  return directions.flatMap(direction =>
    [1, -1].map(sign => {
      const base = p[order[0]] || { x: 0, y: 0 },
        center = point(base, direction, radius);
      const entries = order
        .map((i, k) => [i, point(center, direction + Math.PI + sign * k * step, radius)])
        .filter(([i]) => !p[i]);
      return { entries };
    })
  );
}

function arcOptions(drawing, path) {
  const { p } = drawing;
  const start = p[path[0]],
    end = p[path[path.length - 1]],
    steps = path.length - 1;
  const chord = distance(start, end),
    axis = bearing(start, end);
  // Uma sequência de lados iguais fecha no comprimento de corda dado.
  // Se os extremos já estiverem afastados demais, a menor deformação é reta.
  let lo = 0,
    hi = TAU / steps,
    segment = 1;
  if (chord >= steps - 1e-9) {
    hi = 0;
    segment = chord / steps;
  }
  for (let it = 0; it < 30 && hi > 0; it++) {
    const turn = (lo + hi) / 2;
    const span = Math.sin((steps * turn) / 2) / Math.sin(turn / 2);
    if (span > chord) lo = turn;
    else hi = turn;
  }
  const turn = (lo + hi) / 2;
  const options = [turn, -turn].map(bend => {
    const entries = [];
    let current = start;
    for (let k = 0; k < steps - 1; k++) {
      current = point(current, axis + (k - (steps - 1) / 2) * bend, segment);
      entries.push([path[k + 1], current]);
    }
    return { entries };
  });
  // Numa ponte (biciclo[2.2.2], por exemplo) os dois arcos regulares coincidem
  // com pontes já desenhadas. A ponte pode então atravessar a face pela corda,
  // com ligações encurtadas que a relaxação do sistema de anéis depois curva.
  // Assim a última ponte desenhada fica dentro da face externa, e as ordens de
  // desenho testadas decidem qual ponte é essa.
  if (steps > 1 && chord < steps - 1e-9) {
    const entries = [];
    for (let k = 1; k < steps; k++) entries.push([path[k], point(start, axis, (k * chord) / steps)]);
    options.push({ entries });
  }
  return options;
}

export function drawRing(drawing, ring) {
  const { p } = drawing;
  const anchors = ring.filter(i => p[i]);
  if (anchors.length <= 1) {
    commitCheapest(drawing, polygonOptions(drawing, ring, anchors.length ? anchors[0] : -1));
  } else {
    // Cada arco entre vértices já posicionados fecha sem mover a fusão.
    const start = ring.indexOf(anchors[0]);
    let path = [ring[start]];
    for (let k = 1; k <= ring.length; k++) {
      const i = ring[(start + k) % ring.length];
      path.push(i);
      if (!p[i]) continue;
      if (path.length > 2) commitCheapest(drawing, arcOptions(drawing, path));
      path = [i];
    }
  }
}
