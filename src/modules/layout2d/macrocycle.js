// Anéis pequenos presos num anel grande (calixarenos, ciclodextrinas, ciclofanos): um só anel grande que passa por grupos
// de anéis pequenos, cada um ligado ao resto por dois átomos. O polígono regular do anel grande obrigaria os pequenos a se
// amassar; aqui eles são desenhados antes, regulares, e entram inteiros no contorno, como as contas de um colar. O contorno
// é um polígono inscrito num círculo: os lados são as ligações entre os grupos e, em cada grupo, a distância entre os dois
// átomos por onde o anel grande passa. Cada grupo pode ficar de um lado ou do outro do seu lado do polígono.
import { MACROCYCLE, RIGID_RING_SIZE } from './parameters.js';
import { TAU, bearing, cross, distance, reflected } from './plane.js';

const isSmall = ring => ring.length <= RIGID_RING_SIZE;

/* Maior desvio, em radianos, entre os ângulos dos anéis pequenos do sistema em `points` (Map átomo → ponto) e os do
   polígono regular. */
export function smallRingDistortion({ rings }, points) {
  let worst = 0;
  for (const ring of rings.filter(isSmall)) {
    const ideal = Math.PI - TAU / ring.length;
    ring.forEach((i, k) => {
      const center = points.get(i),
        turn = Math.abs(
          bearing(center, points.get(ring.at(k - 1))) -
            bearing(center, points.get(ring[(k + 1) % ring.length]))
        );
      worst = Math.max(worst, Math.abs(Math.min(turn, TAU - turn) - ideal));
    });
  }
  return worst;
}

// Grupos de anéis pequenos com átomos em comum: { atoms, member, rings }.
function smallRingGroups({ rings }) {
  const groups = [];
  for (const ring of rings.filter(isSmall)) {
    const touching = groups.filter(({ member }) => ring.some(i => member.has(i))),
      joined = [...touching.flatMap(group => group.rings), ring];
    for (const group of touching) groups.splice(groups.indexOf(group), 1);
    const member = new Set(joined.flat());
    groups.push({ atoms: [...member], member, rings: joined });
  }
  return groups;
}

/* Átomos dos substituintes do sistema com mais de MACROCYCLE.shortBranch átomos. */
export function longBranchAtoms({ atoms, neighbors }, system) {
  const long = new Set();
  for (const from of system.atoms)
    for (const { to } of neighbors[from]) {
      if (system.member.has(to)) continue;
      const branch = [to],
        seen = new Set([from, to]);
      for (let k = 0; k < branch.length; k++)
        for (const next of neighbors[branch[k]])
          if (!seen.has(next.to)) {
            seen.add(next.to);
            branch.push(next.to);
          }
      if (branch.filter(i => atoms[i].el !== 'H').length > MACROCYCLE.shortBranch)
        for (const i of branch) long.add(i);
    }
  return long;
}

/* O contorno do anel grande, em ordem: uma lista de { atom } e de { group, enter, leave }, com os átomos por onde ele entra
   no grupo e sai dele. Null se o sistema não é um colar: um só anel grande, com cada grupo preso por dois átomos. */
export function necklaceOf({ neighbors, ringEdges }, system) {
  if (!system.rings.some(ring => !isSmall(ring))) return null;
  const groups = smallRingGroups(system);
  if (!groups.length) return null;
  const groupOf = new Map(groups.flatMap(group => group.atoms.map(i => [i, group]))),
    // Ligações do sistema que saem do grupo, ou do átomo fora de grupo.
    exits = (atoms, group) =>
      atoms.flatMap(from =>
        neighbors[from]
          .filter(({ to, id }) => ringEdges.has(id) && !(group && groupOf.get(to) === group))
          .map(({ to }) => ({ from, to }))
      );
  const beads = [],
    seen = new Set(),
    start = system.atoms.find(i => !groupOf.has(i)) ?? groups[0].atoms[0];
  let atom = start,
    previous = null;
  for (;;) {
    const group = groupOf.get(atom),
      key = group ?? atom;
    if (seen.has(key)) break;
    seen.add(key);
    const ways = exits(group ? group.atoms : [atom], group);
    if (ways.length !== 2) return null;
    const back = previous === null ? 0 : ways.findIndex(({ from, to }) => from === atom && to === previous),
      enter = ways[back],
      leave = ways[1 - back];
    if (group && enter.from === leave.from) return null;
    beads.push(group ? { group, enter: enter.from, leave: leave.from } : { atom });
    previous = leave.from;
    atom = leave.to;
  }
  const count = beads.reduce((sum, { group }) => sum + (group ? group.atoms.length : 1), 0);
  return count === system.atoms.length ? beads : null;
}

// Raio do círculo em que cabe o polígono de lados `sides`, cada um a corda de um arco menor que meia-volta.
function inscribedRadius(sides) {
  const turn = radius =>
    sides.reduce((sum, side) => sum + 2 * Math.asin(Math.min(1, side / (2 * radius))), 0);
  let low = Math.max(...sides) / 2,
    high = sides.reduce((sum, side) => sum + side, 0);
  for (let step = 0; step < 50; step++) {
    const middle = (low + high) / 2;
    if (turn(middle) > TAU) low = middle;
    else high = middle;
  }
  return high;
}

/* Põe em drawing.p o desenho do colar. `shapes`: para cada conta que é um grupo, um Map átomo → ponto com o desenho dela;
   `inward`: para cada conta, se a maior parte do grupo fica do lado de dentro do contorno. */
export function drawNecklace({ p }, beads, shapes, inward) {
  const sides = beads.flatMap(({ group, enter, leave }, k) =>
      group ? [distance(shapes[k].get(enter), shapes[k].get(leave)), 1] : [1]
    ),
    radius = inscribedRadius(sides);
  let angle = 0,
    side = 0;
  const next = () => {
    const at = { x: radius * Math.cos(angle), y: radius * Math.sin(angle) };
    angle += 2 * Math.asin(Math.min(1, sides[side++] / (2 * radius)));
    return at;
  };
  beads.forEach(({ atom, group, enter, leave }, k) => {
    if (!group) {
      p[atom] = next();
      return;
    }
    const shape = shapes[k],
      from = next(),
      to = next(),
      origin = shape.get(enter),
      turn = bearing(from, to) - bearing(origin, shape.get(leave)),
      c = Math.cos(turn),
      s = Math.sin(turn),
      placed = group.atoms.map(i => {
        const { x, y } = shape.get(i),
          dx = x - origin.x,
          dy = y - origin.y;
        return { x: from.x + dx * c - dy * s, y: from.y + dx * s + dy * c };
      });
    // O centro do círculo fica à esquerda de cada lado.
    const isInward = placed.reduce((sum, q) => sum + cross(from, to, q), 0) > 0;
    group.atoms.forEach(
      (i, j) => (p[i] = isInward === inward[k] ? placed[j] : reflected(placed[j], from, to))
    );
  });
}

/* O melhor desenho do colar: todos os grupos para fora ou todos para dentro e, a partir do melhor dos dois, cada grupo
   trocado de lado enquanto isso compensar. `settle` refina o que está em drawing.p e devolve { quality, points }. */
export function bestNecklace(drawing, system, beads, shapes, settle, better) {
  const settled = inward => {
    drawNecklace(drawing, beads, shapes, inward);
    const drawn = { ...settle(), inward };
    for (const i of system.atoms) drawing.p[i] = null;
    return drawn;
  };
  let best = [false, true]
    .map(side => settled(beads.map(() => side)))
    .reduce((a, b) => (better(b.quality, a.quality) ? b : a));
  for (let round = 0; round < MACROCYCLE.rounds; round++) {
    const next = beads
      .flatMap(({ group }, k) =>
        group ? [settled(best.inward.map((side, j) => (j === k ? !side : side)))] : []
      )
      .reduce((a, b) => (better(b.quality, a.quality) ? b : a));
    if (!better({ ...next.quality, energy: next.quality.energy + MACROCYCLE.flipGain }, best.quality)) break;
    best = next;
  }
  return best;
}
