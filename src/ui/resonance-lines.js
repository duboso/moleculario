// A linha tracejada da ressonância: acompanha de um lado as ligações por onde os elétrons se espalham, sem parar nos átomos,
// onde faz uma curva. Só geometria: os caminhos e as curvas servem ao desenho 2D, em px da tela, e ao 3D, em Å.

const CURVE_POINTS = 10;
// Onde a curva começa, a partir do encontro das duas retas, em relação à distância entre a linha e a ligação.
const CURVE_REACH = 0.6;
// Até onde se compara o comprimento das cadeias de uma ramificação.
const LONGEST_CHAIN = 40;
// Vetores de duas ou três coordenadas.
const add = (p, d, k = 1) => p.map((x, axis) => x + d[axis] * k),
  dot = (p, q) => p.reduce((sum, x, axis) => sum + x * q[axis], 0),
  middle = (p, q) => p.map((x, axis) => (x + q[axis]) / 2),
  distance = (p, q) => Math.hypot(...p.map((x, axis) => q[axis] - x)),
  unitTo = (p, q) => {
    const length = distance(p, q) || 1;
    return p.map((x, axis) => (q[axis] - x) / length);
  },
  fullTurn = angle => ((angle % (2 * Math.PI)) + 2 * Math.PI) % (2 * Math.PI);

/* Os caminhos das linhas: [{ atoms, side, closed, sector }], com `side` 1 se a linha vai à direita de quem percorre os átomos
   (na tela, com y para baixo) e -1 à esquerda.
     systems    os sistemas conjugados, cada um com as suas ligações [a, b];
     rings      os anéis inteiros, cada um com uma volta por dentro;
     charges    as cargas espalhadas, { carriers, center };
     element    id → o elemento;
     position   id → [x, y];
     neighbors  id → ids de todos os vizinhos.
   Fora dos anéis, cada ligação tem uma linha. Numa ramificação, ela segue pelos dois braços que levam a mesma carga ou, sem
   eles, pela cadeia mais longa, e o outro braço tem a sua. Só quando todos os braços são iguais, como num sulfato ou num
   guanidínio, uma linha liga cada braço ao seguinte (`sector`), para ficarem iguais também no desenho. */
export function delocalizationPaths({ systems, rings, charges, element, position, neighbors }) {
  const keyOf = (a, b) => (a < b ? `${a},${b}` : `${b},${a}`),
    inRings = new Set(rings.flatMap(ring => ring.map((a, k) => keyOf(a, ring[(k + 1) % ring.length])))),
    centers = new Set(charges.map(({ center }) => center)),
    shareCharge = ids => charges.some(({ carriers }) => ids.every(id => carriers.includes(id))),
    // O lado de dentro de uma volta, pela área com sinal.
    inside = atoms =>
      atoms.reduce((sum, id, k) => {
        const [x, y] = position(id),
          [nx, ny] = position(atoms[(k + 1) % atoms.length]);
        return sum + x * ny - nx * y;
      }, 0) > 0
        ? 1
        : -1;
  return [
    ...rings.map(atoms => ({ atoms, side: inside(atoms), closed: true })),
    ...systems.flatMap(bonds => linesOf(bonds.filter(([a, b]) => !inRings.has(keyOf(a, b)))))
  ];

  function linesOf(bonds) {
    const around = new Map(),
      drawn = new Set(),
      lines = [];
    for (const [a, b] of bonds) {
      around.set(a, [...(around.get(a) ?? []), b]);
      around.set(b, [...(around.get(b) ?? []), a]);
    }
    for (const [center, arms] of around)
      if (arms.length > 2 && arms.every(id => around.get(id).length === 1) && areEqual(arms)) {
        lines.push(...sectors(center, arms));
        for (const arm of arms) drawn.add(keyOf(center, arm));
      }
    // Em cada átomo, por onde a linha que vem de um vizinho continua.
    const joined = new Map([...around].map(([id, arms]) => [id, joinedArms(id, arms, around)])),
      nextOf = (from, id) => {
        const pair = joined.get(id);
        return pair.includes(from) ? pair.find(other => other !== from) : undefined;
      },
      follow = (first, second) => {
        const atoms = [first];
        for (let from = first, id = second; id !== undefined && !drawn.has(keyOf(from, id));) {
          drawn.add(keyOf(from, id));
          atoms.push(id);
          [from, id] = [id, nextOf(from, id)];
        }
        const closed = atoms.length > 3 && atoms.at(-1) === first && nextOf(atoms.at(-2), first) === second;
        if (closed) atoms.pop();
        lines.push({ atoms, side: closed ? inside(atoms) : openSide(atoms), closed });
      };
    for (const isStart of [(id, arm) => nextOf(arm, id) === undefined, () => true])
      for (const [id, arms] of around)
        for (const arm of arms) if (!drawn.has(keyOf(id, arm)) && isStart(id, arm)) follow(id, arm);
    return lines;
  }
  function areEqual(arms) {
    if (shareCharge(arms)) return true;
    const isShared = charges.some(({ carriers }) => arms.some(id => carriers.includes(id)));
    return !isShared && arms.every(id => element(id) === element(arms[0]) && neighbors(id).length === 1);
  }
  function joinedArms(id, arms, around) {
    if (arms.length < 3) return arms.length === 2 ? arms : [];
    const depth = new Map(arms.map(arm => [arm, longestFrom(arm, new Set([id, arm]), around)]));
    let best = null;
    arms.forEach((a, k) => {
      for (const b of arms.slice(k + 1)) {
        const score = (shareCharge([a, b]) ? 1000 : 0) + depth.get(a) + depth.get(b);
        if (!best || score > best.score) best = { score, pair: [a, b] };
      }
    });
    return best.pair;
  }
  function longestFrom(id, visited, around) {
    let longest = 0;
    if (visited.size < LONGEST_CHAIN)
      for (const next of around.get(id))
        if (!visited.has(next))
          longest = Math.max(longest, 1 + longestFrom(next, new Set([...visited, next]), around));
    return longest;
  }
  // De uma cadeia aberta, o lado em que a linha cruza menos ligações; depois, o de dentro do átomo no meio de uma carga; e,
  // no empate, o de menor volta.
  function openSide(atoms) {
    const cost = side =>
      atoms.slice(1, -1).reduce((sum, id, k) => {
        const [from, to] = [atoms[k], atoms[k + 2]],
          angle = sectorAngle(position(from), position(id), position(to), side),
          crossed = neighbors(id).filter(
            other =>
              other !== from &&
              other !== to &&
              sectorAngle(position(from), position(id), position(other), side) < angle
          ).length;
        return sum + 10 * crossed + (centers.has(id) && angle > Math.PI + 1e-6 ? 5 : 0) + 0.01 * angle;
      }, 0);
    return cost(1) <= cost(-1) + 1e-9 ? 1 : -1;
  }
  // Uma linha em cada setor entre dois braços vizinhos.
  function sectors(center, arms) {
    return arms.map(arm => {
      const angle = other => sectorAngle(position(arm), position(center), position(other), 1),
        next = arms
          .filter(other => other !== arm)
          .reduce((best, id) => (angle(id) < angle(best) ? id : best));
      return { atoms: [arm, center, next], side: 1, closed: false, sector: true };
    });
  }
}
/* De que lado da ligação passa a linha dos caminhos, para quem vai de `a` até `b`: 1 à direita, na tela, e -1 à esquerda. */
export function sideOfLine(paths, a, b) {
  for (const { atoms, side, closed } of paths)
    for (let k = closed ? 0 : 1; k < atoms.length; k++) {
      const from = atoms.at(k - 1);
      if (from === a && atoms[k] === b) return side;
      if (from === b && atoms[k] === a) return -side;
    }
  return 1;
}
/* O ângulo em `center`, de `from` até `to`, do lado `side` de quem vem de `from`. */
function sectorAngle(from, center, to, side) {
  const angle = ([x, y]) => Math.atan2(y - center[1], x - center[0]);
  return fullTurn(side * (angle(from) - angle(to)));
}
/* A curva da linha em volta de um átomo: { start, control, end, top, direction }. `top` é o ponto do meio da curva e
   `direction`, a direção dele vista do átomo.
     center                a posição do átomo;
     before, after         direções das duas ligações, a partir dele;
     offBefore, offAfter   para que lado de cada ligação a linha passa;
     gaps                  distância entre a linha e cada ligação;
     needed                distância mínima entre a linha e o átomo, ou 0;
     longest               até onde a curva pode ir ao longo das ligações. */
export function cornerCurve({ center, before, after, offBefore, offAfter, gaps, needed, longest }) {
  const gap = (gaps[0] + gaps[1]) / 2,
    // As duas retas se encontram em center + toMeeting, a `meeting` do átomo ao longo das ligações.
    spread = Math.max(0.05, 1 + dot(offBefore, offAfter)),
    toMeeting = add(offBefore, offAfter).map(x => (x * gap) / spread),
    meeting = (gap * dot(offAfter, before)) / spread,
    // A curva começa perto desse encontro, para acompanhar o ângulo; em volta de um rótulo, mais longe.
    reach = Math.min(
      longest,
      needed ? Math.max(meeting, 0) + Math.max(1.4 * gap, needed) : meeting + CURVE_REACH * gap
    ),
    start = add(add(center, before, reach), offBefore, gaps[0]),
    end = add(add(center, after, reach), offAfter, gaps[1]),
    direction = unitTo(center, add(center, toMeeting));
  let control = add(center, toMeeting),
    top = middle(middle(start, end), control);
  if (distance(center, top) < needed) {
    // Contorna o rótulo.
    top = add(center, direction, needed);
    control = top.map((x, axis) => 2 * x - (start[axis] + end[axis]) / 2);
  }
  return { start, control, end, top, direction };
}
/* Os pontos da curva. */
export const curvePoints = ({ start, control, end }) =>
  Array.from({ length: CURVE_POINTS + 1 }, (_, i) => {
    const t = i / CURVE_POINTS;
    return start.map((x, axis) => x * (1 - t) ** 2 + 2 * control[axis] * t * (1 - t) + end[axis] * t ** 2);
  });
/* A curva de um caminho do desenho 2D em volta do átomo `k`, ou null numa ponta. */
function cornerOf({ atoms, side, closed }, k, { position, offset, clearance }) {
  const count = atoms.length;
  if (!closed && (k === 0 || k === count - 1)) return null;
  const ids = [atoms[(k + count - 1) % count], atoms[k], atoms[(k + 1) % count]],
    [from, center, to] = ids.map(position),
    before = unitTo(center, from),
    after = unitTo(center, to);
  return cornerCurve({
    center,
    before,
    after,
    offBefore: [side * before[1], -side * before[0]],
    offAfter: [-side * after[1], side * after[0]],
    gaps: [offset(ids[0], ids[1]), offset(ids[1], ids[2])],
    needed: clearance(ids[1]),
    longest: 0.45 * Math.min(distance(center, from), distance(center, to))
  });
}
/* Os pontos da linha de um caminho.
     offset     (a, b) → distância entre a linha e o eixo da ligação;
     clearance  id → distância mínima entre a linha e o átomo, para contornar o rótulo;
     trim       id → quanto a linha se afasta de um rótulo onde termina;
     margin     a distância mínima entre a ponta da linha e outra ligação. */
export function pathPoints(path, geometry) {
  const { atoms, side, closed } = path,
    { position, neighbors, offset, trim, margin } = geometry,
    points = [];
  atoms.forEach((id, k) => {
    const corner = cornerOf(path, k, geometry);
    if (corner) {
      points.push(...curvePoints(corner));
      return;
    }
    const other = atoms[k === 0 ? 1 : k - 1],
      [here, there] = [position(id), position(other)],
      along = unitTo(here, there),
      // O lado, para quem percorre o caminho.
      turn = k === 0 ? side : -side,
      // A outra ligação mais próxima desse lado, que a ponta não pode tocar.
      gap = offset(id, other),
      nearest = Math.min(
        Math.PI,
        ...neighbors(id)
          .filter(next => next !== other)
          .map(next => sectorAngle(position(next), here, there, turn))
      ),
      inset = nearest < Math.PI - 1e-6 ? gap / Math.tan(nearest / 2) + margin : 0;
    points.push(add(add(here, along, Math.max(trim(id), inset)), [-turn * along[1], turn * along[0]], gap));
  });
  if (closed) points.push(points[0]);
  return points;
}
/* As direções, vistas do átomo `id`, em que as linhas fazem a curva em volta dele. */
export const curveDirections = (paths, id, geometry) =>
  paths
    .map(path => (path.atoms.includes(id) ? cornerOf(path, path.atoms.indexOf(id), geometry) : null))
    .filter(Boolean)
    .map(({ direction }) => direction);
/* O lugar de uma carga no átomo `center`: { top, direction, angle }, da curva de uma linha que passa por ele, com `angle` a
   abertura do setor. Vence o setor sem outras ligações, depois o mais aberto até meia-volta e, no empate, o mais perto do canto
   superior direito. Sem curva no átomo, o maior setor livre. */
export function chargePlace(paths, center, geometry) {
  const { position, neighbors } = geometry,
    here = position(center);
  let best = null;
  for (const path of paths) {
    const k = path.atoms.indexOf(center),
      corner = k < 0 ? null : cornerOf(path, k, geometry);
    if (!corner) continue;
    const { atoms, side } = path,
      count = atoms.length,
      [before, after] = [atoms[(k + count - 1) % count], atoms[(k + 1) % count]],
      angle = sectorAngle(position(before), here, position(after), side),
      crossed = neighbors(center).filter(
        id => id !== before && id !== after && sectorAngle(position(before), here, position(id), side) < angle
      ).length,
      score = -10 * crossed + Math.min(angle, Math.PI) + 0.05 * (corner.direction[0] - corner.direction[1]);
    if (!best || score > best.score) best = { score, top: corner.top, direction: corner.direction, angle };
  }
  if (best) return best;
  const angles = neighbors(center)
      .map(id => Math.atan2(position(id)[1] - here[1], position(id)[0] - here[0]))
      .sort((a, b) => a - b),
    free = angles
      .map((start, k) => ({ start, angle: (angles[k + 1] ?? angles[0] + 2 * Math.PI) - start }))
      .reduce((widest, sector) => (sector.angle > widest.angle + 1e-6 ? sector : widest)),
    turn = free.start + free.angle / 2;
  return { top: here, direction: [Math.cos(turn), Math.sin(turn)], angle: free.angle };
}
/* A linha em traços, com espaços do mesmo tamanho, de cerca de `size`: cada traço é a lista dos seus pontos. Uma linha aberta
   começa e termina com um traço; uma fechada emenda no ponto de partida. */
export function dashes(points, closed, size) {
  const reached = [0];
  for (let k = 1; k < points.length; k++) reached.push(reached[k - 1] + distance(points[k - 1], points[k]));
  const total = reached.at(-1),
    count = Math.max(2, Math.round((total / size + (closed ? 0 : 1)) / 2)),
    step = total / (2 * count - (closed ? 0 : 1)),
    at = (length, k) => {
      const t = (length - reached[k]) / (reached[k + 1] - reached[k] || 1);
      return add(points[k], add(points[k + 1], points[k], -1), t);
    };
  let k = 0;
  return Array.from({ length: count }, (_, i) => {
    const [from, to] = [2 * i * step, (2 * i + 1) * step];
    while (k < points.length - 2 && reached[k + 1] <= from) k++;
    const dash = [at(from, k)];
    while (k < points.length - 2 && reached[k + 1] < to) dash.push(points[++k]);
    dash.push(at(to, k));
    return dash;
  });
}
