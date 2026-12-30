// Posição relativa das partes separadas de uma estrutura (íons de um sal, água de um hidrato, moléculas de uma mistura).
// Cada parte é um corpo rígido, com a geometria que já tem, e o conjunto procura o arranjo de menor energia: cargas
// parciais (as do mapa de potencial), que juntam cátions e ânions e viram as moléculas polares, repulsão entre átomos encostados e
// uma atração fraca entre todos, que segura as partes sem carga. É um arranjo provável de poucas partes isoladas, e não a
// estrutura do cristal.
//
// A distância entre um metal e um átomo com par isolado é a soma dos raios covalentes, que nos metais vêm das distâncias
// metal–ligante em cristais; nos outros contatos, uma fração da soma dos raios de van der Waals.
//
// Primeiro se arranjam os íons, depois as moléculas neutras em volta deles e, por fim, todos juntos. Num sal complexo, em
// que um íon é o único de maior carga entre outros do mesmo sinal, os de carga oposta o cercam antes dos outros. Cada etapa parte do
// desenho e também de lugares sorteados; fica o resultado de menor energia.
import { lonePairCount } from '../chemistry.js';
import { EL } from '../elements.js';
import { cross3, dot3, sub3 } from '../math3d.js';
import { partialCharges } from '../potential/charges.js';
import { sharedAnions } from '../resonance.js';
import { createAlignment } from './frame.js';
import { ASSEMBLY } from './parameters.js';

// O número da parte de cada um dos N átomos, na ordem em que aparecem.
export function partsOf(N, bonds) {
  const part = new Int32Array(N).fill(-1),
    neighbors = Array.from({ length: N }, () => []);
  for (const { a, b } of bonds) {
    neighbors[a].push(b);
    neighbors[b].push(a);
  }
  let count = 0;
  for (let start = 0; start < N; start++) {
    if (part[start] >= 0) continue;
    const queue = [start];
    part[start] = count;
    for (const i of queue)
      for (const j of neighbors[i])
        if (part[j] < 0) {
          part[j] = count;
          queue.push(j);
        }
    count++;
  }
  return { part, count };
}

const membersOf = ({ part, count }) => {
  const members = Array.from({ length: count }, () => []);
  part.forEach((k, i) => members[k].push(i));
  return members;
};

// Função que leva cada parte ao lugar e à orientação que tem no desenho de partida P0. Os `n0` primeiros átomos são os do
// desenho.
export function alignParts(P0, n0, parts, hasDepth) {
  const poses = membersOf(parts).map(atoms => {
    const drawn = atoms.filter(i => i < n0).length,
      take = P => Float64Array.from(atoms.flatMap(i => [P[3 * i], P[3 * i + 1], P[3 * i + 2]])),
      start = take(P0);
    if (drawn > 1)
      return {
        atoms,
        take,
        align: createAlignment(
          start,
          drawn,
          atoms.length,
          atoms.map(i => hasDepth[i])
        )
      };
    // Um só átomo desenhado: ele volta ao seu ponto.
    return {
      atoms,
      take,
      align: pos => pos.map((value, k) => value - pos[k % 3] + (k % 3 === 2 ? 0 : start[k % 3]))
    };
  });
  return P => {
    const out = new Float64Array(P);
    for (const { atoms, take, align } of poses) {
      const placed = align(take(P));
      atoms.forEach((i, k) => out.set(placed.subarray(3 * k, 3 * k + 3), 3 * i));
    }
    return out;
  };
}

// Distância de contato entre dois átomos de partes diferentes.
function contactDistance(a, b) {
  const { hydrogenBond, metal, contact } = ASSEMBLY.radiusFactor,
    [p, r] = [EL[a.el], EL[b.el]];
  if ((a.metal && b.besideCharge) || (b.metal && a.besideCharge)) return contact * (p.rv + r.rv);
  if ((a.metal && b.lonePairs) || (b.metal && a.lonePairs)) return p.rc + r.rc;
  if (a.metal || b.metal) return metal * (p.rv + r.rv);
  const bridging = (a.donated && b.lonePairs) || (b.donated && a.lonePairs);
  return (bridging ? hydrogenBond : contact) * (p.rv + r.rv);
}

// As cargas parciais de cada parte sozinha, que não dependem de onde estão as outras.
function chargesByPart(model, members) {
  const charges = new Float64Array(model.atoms.length),
    index = new Int32Array(model.atoms.length);
  for (const atoms of members) {
    atoms.forEach((i, k) => (index[i] = k));
    const own = new Set(atoms),
      bonds = model.bonds
        .filter(({ a }) => own.has(a))
        .map(bond => ({ ...bond, a: index[bond.a], b: index[bond.b] }));
    const part = partialCharges({ atoms: atoms.map(i => model.atoms[i]), bonds });
    atoms.forEach((i, k) => (charges[i] = part.charges[k]));
  }
  return charges;
}

// As partes como corpos rígidos: átomos em relação ao centro, com a carga e o tipo de contato de cada um.
function createBodies(model, members) {
  const charges = chargesByPart(model, members),
    equivalent = new Set(sharedAnions(model).flat()),
    neighbors = model.atoms.map(() => []),
    orders = model.atoms.map(() => 0);
  for (const { a, b, o } of model.bonds) {
    neighbors[a].push(b);
    neighbors[b].push(a);
    orders[a] += o;
    orders[b] += o;
  }
  return members.map(atoms => {
    const center = [0, 0, 0];
    for (const i of atoms) {
      const { x, y, z } = model.atoms[i];
      [x, y, z].forEach((value, k) => (center[k] += value / atoms.length));
    }
    return {
      atoms,
      net: Math.round(atoms.reduce((sum, i) => sum + (model.atoms[i].q || 0), 0)),
      center,
      sites: atoms.map(i => {
        const { el, q = 0, x, y, z } = model.atoms[i],
          lonePairs = equivalent.has(i) || (q <= 0 && lonePairCount(el, q, orders[i], 0) > 0);
        return {
          el,
          q: charges[i],
          metal: Boolean(EL[el].metal && !neighbors[i].length),
          // Hidrogênio que forma ligação de hidrogênio.
          donated: el === 'H' && neighbors[i].some(j => ['N', 'O', 'F'].includes(model.atoms[j].el)),
          lonePairs,
          // Vizinho do átomo com a carga (o N do cianeto): o metal se liga pelo outro.
          besideCharge: lonePairs && !q && !equivalent.has(i) && neighbors[i].some(j => model.atoms[j].q < 0),
          at: [x - center[0], y - center[1], z - center[2]]
        };
      })
    };
  });
}

// Pares de átomos de corpos diferentes em que algum dos dois corpos se move, por par de corpos: { i, j, terms }, com
// três números por par de átomos (o segundo átomo varia primeiro).
function createPairs(bodies, moves) {
  const { cohesion, wall, bareWall } = ASSEMBLY,
    // Um metal diante de um átomo que não se liga a ele.
    isBare = (p, s) => p.metal && !s.metal && !s.lonePairs,
    pairs = [];
  for (let i = 0; i < bodies.length; i++)
    for (let j = i + 1; j < bodies.length; j++) {
      if (!moves[i] && !moves[j]) continue;
      const terms = new Float64Array(3 * bodies[i].sites.length * bodies[j].sites.length);
      let k = 0;
      for (const p of bodies[i].sites)
        for (const s of bodies[j].sites) {
          const d = contactDistance(p, s),
            coulomb = p.q * s.q,
            repulsion = isBare(p, s) || isBare(s, p) ? bareWall : wall;
          terms[k++] = coulomb;
          // Com esta parcela, duas cargas opostas isoladas param perto da distância `d`.
          terms[k++] = (repulsion + Math.max(0, -coulomb) / (12 * d)) * d ** 12;
          terms[k++] = 2 * cohesion * d ** 6;
        }
      if (k) pairs.push({ i, j, terms });
    }
  return pairs;
}

// Energia de uma pose de cada corpo ({ center, at }, com `at` em sequência: x, y, z de cada átomo), com a força e o torque
// em cada um.
function evaluate(poses, pairs, confinement) {
  const forces = poses.map(() => new Float64Array(6)),
    closest = ASSEMBLY.minimumDistance ** 2;
  let energy = 0;
  for (const { i, j, terms } of pairs) {
    const a = poses[i].at,
      b = poses[j].at,
      f = forces[i],
      g = forces[j],
      ox = poses[i].center[0] - poses[j].center[0],
      oy = poses[i].center[1] - poses[j].center[1],
      oz = poses[i].center[2] - poses[j].center[2];
    let k = 0;
    for (let u = 0; u < a.length; u += 3)
      for (let v = 0; v < b.length; v += 3, k += 3) {
        const dx = ox + a[u] - b[v],
          dy = oy + a[u + 1] - b[v + 1],
          dz = oz + a[u + 2] - b[v + 2],
          r2 = Math.max(closest, dx * dx + dy * dy + dz * dz),
          r6 = r2 * r2 * r2,
          electric = terms[k] / Math.sqrt(r2),
          away = terms[k + 1] / (r6 * r6),
          near = terms[k + 2] / r6,
          push = (electric + 12 * away - 6 * near) / r2,
          fx = push * dx,
          fy = push * dy,
          fz = push * dz;
        energy += electric + away - near;
        f[0] += fx;
        f[1] += fy;
        f[2] += fz;
        f[3] += a[u + 1] * fz - a[u + 2] * fy;
        f[4] += a[u + 2] * fx - a[u] * fz;
        f[5] += a[u] * fy - a[u + 1] * fx;
        g[0] -= fx;
        g[1] -= fy;
        g[2] -= fz;
        g[3] -= b[v + 1] * fz - b[v + 2] * fy;
        g[4] -= b[v + 2] * fx - b[v] * fz;
        g[5] -= b[v] * fy - b[v + 1] * fx;
      }
  }
  if (confinement)
    poses.forEach(({ center }, i) =>
      center.forEach((value, k) => {
        energy += (confinement * value * value) / 2;
        forces[i][k] -= confinement * value;
      })
    );
  return { energy, forces };
}

// Gira os pontos (x, y, z em sequência) em torno do eixo `turn`, pelo ângulo que é o comprimento dele.
function rotated(points, turn) {
  const angle = Math.hypot(...turn);
  if (angle < 1e-12) return points;
  const [a, b, c] = turn.map(value => value / angle),
    cos = Math.cos(angle),
    sin = Math.sin(angle),
    out = new Float64Array(points.length);
  for (let k = 0; k < points.length; k += 3) {
    const x = points[k],
      y = points[k + 1],
      z = points[k + 2],
      along = (a * x + b * y + c * z) * (1 - cos);
    out[k] = x * cos + (b * z - c * y) * sin + a * along;
    out[k + 1] = y * cos + (c * x - a * z) * sin + b * along;
    out[k + 2] = z * cos + (a * y - b * x) * sin + c * along;
  }
  return out;
}

// Descida até a energia parar de cair. O passo cresce enquanto ela cai e encolhe quando sobe.
function minimize(poses, pairs, moves, confinement, { iterations, tolerance }) {
  const { firstStep, maxMove } = ASSEMBLY.descent,
    // Quanto um torque gira cada corpo, para que os átomos de fora andem como num deslocamento.
    inertia = poses.map(({ at }) =>
      Math.max(
        1,
        at.reduce((sum, value) => sum + value * value, 0)
      )
    );
  let current = poses,
    state = evaluate(current, pairs, confinement),
    step = firstStep,
    calm = 0;
  for (let iteration = 0; iteration < iterations && calm < 8 && step > 1e-6; iteration++) {
    const next = current.map((pose, i) => {
      if (!moves[i]) return pose;
      const f = state.forces[i],
        // O deslocamento (ou o giro) pedido pela força, limitado a `maxMove`.
        limited = (from, scale) => {
          const move = [f[from] * scale, f[from + 1] * scale, f[from + 2] * scale],
            length = Math.hypot(...move);
          return length > maxMove ? move.map(value => (value * maxMove) / length) : move;
        },
        shift = limited(0, step);
      return {
        center: pose.center.map((value, k) => value + shift[k]),
        at: pose.at.length > 3 ? rotated(pose.at, limited(3, step / inertia[i])) : pose.at
      };
    });
    const trial = evaluate(next, pairs, confinement);
    if (trial.energy <= state.energy) {
      calm = state.energy - trial.energy < tolerance ? calm + 1 : 0;
      current = next;
      state = trial;
      step *= 1.2;
    } else step *= 0.4;
  }
  return { poses: current, energy: state.energy };
}

const randomTurn = random => {
  const axis = [random() - 0.5, random() - 0.5, random() - 0.5],
    length = Math.hypot(...axis) || 1,
    angle = random() * Math.PI;
  return axis.map(value => (value / length) * angle);
};

// Um lugar sorteado para os corpos que se movem, em volta dos que já têm lugar.
function scattered(poses, moves, settled, random) {
  const extent = ({ at }) => {
      let far = 0;
      for (let k = 0; k < at.length; k += 3) far = Math.max(far, Math.hypot(at[k], at[k + 1], at[k + 2]));
      return far;
    },
    anchors = poses.filter((_, i) => settled[i]),
    reach = Math.max(0, ...anchors.map(pose => Math.hypot(...pose.center) + extent(pose)));
  return poses.map((pose, i) => {
    if (!moves[i]) return pose;
    const direction = rotated([0, 0, 1], randomTurn(random)),
      away = reach + extent(pose) + ASSEMBLY.scatter * (0.5 + random());
    return {
      center: Array.from(direction, value => value * away),
      at: rotated(pose.at, randomTurn(random))
    };
  });
}

// Etapas do arranjo: em cada uma, os corpos que entram e, na da camada de um sal complexo, o íon central (`holder`).
function entryStages(bodies) {
  const nets = bodies.map(({ net }) => net);
  if (!nets.some(net => net > 0) || !nets.some(net => net < 0)) return [{ entering: bodies.map(() => true) }];
  const largest = Math.max(...nets.map(Math.abs)),
    centers = nets.filter(net => Math.abs(net) === largest),
    [center] = centers,
    complex = centers.length === 1 && nets.filter(net => net * center > 0).length > 1,
    ions = nets.map(net => net !== 0),
    shell = nets.map(net => net === center || net * center < 0),
    stages = complex
      ? [
          { entering: shell, holder: nets.indexOf(center) },
          { entering: ions.map((ion, i) => ion && !shell[i]) }
        ]
      : [{ entering: ions }];
  return [...stages, { entering: ions.map(ion => !ion) }].filter(({ entering }) => entering.some(Boolean));
}

// Os corpos com a carga do íon `holder` igualada à da camada em volta dele, para que nenhum íon escape enquanto ela se forma.
function heldBy(bodies, holder) {
  if (holder === undefined) return bodies;
  const { net } = bodies[holder],
    shell = bodies.reduce((sum, body) => sum + (body.net * net < 0 ? Math.abs(body.net) : 0), 0),
    scale = Math.max(1, shell / Math.abs(net));
  return bodies.map((body, i) =>
    i === holder ? { ...body, sites: body.sites.map(site => ({ ...site, q: site.q * scale })) } : body
  );
}

// Arranja as partes de um modelo 3D ({ atoms, bonds }), cujos `n0` primeiros átomos são os do desenho. Com `settle`, só
// acomoda o arranjo que ele já tem. Devolve um modelo novo, centrado na origem, com a maior parte na mesma orientação.
export function assembleParts(model, n0, random, { settle = false } = {}) {
  const parts = partsOf(model.atoms.length, model.bonds);
  if (parts.count < 2) return model;
  const members = membersOf(parts),
    bodies = createBodies(model, members),
    total = bodies.reduce((sum, { net }) => sum + net, 0),
    // Cargas que não se anulam se afastariam sem fim.
    confinement = total ? ASSEMBLY.confinement : 0,
    everyone = bodies.map(() => true);
  let poses = bodies.map(({ center, sites }) => ({
    center,
    at: Float64Array.from(sites.flatMap(({ at }) => at))
  }));

  const { scout, finish } = ASSEMBLY.descent;
  const improve = (moves, settled, starts, holder) => {
    const pairs = createPairs(
        heldBy(bodies, holder).map((body, i) => (moves[i] || settled[i] ? body : { sites: [] })),
        moves
      ),
      active = moves.map((value, i) => value && (settled.some(Boolean) || i !== moves.indexOf(true)));
    const work = pairs.reduce((sum, { terms }) => sum + terms.length / 3, 0),
      attempts = Math.min(starts, Math.floor(ASSEMBLY.workLimit / Math.max(1, work)));
    // As partidas são comparadas numa descida curta; só a melhor é levada até o fim.
    let best = minimize(poses, pairs, moves, confinement, attempts ? scout : finish);
    for (let k = 0; k < attempts; k++) {
      const trial = minimize(scattered(poses, active, settled, random), pairs, moves, confinement, scout);
      if (trial.energy < best.energy - ASSEMBLY.preference) best = trial;
    }
    poses = attempts ? minimize(best.poses, pairs, moves, confinement, finish).poses : best.poses;
  };
  if (settle) improve(everyone, everyone, 0);
  else {
    let settled = everyone.map(() => false);
    const stages = entryStages(bodies);
    for (const { entering, holder } of stages) {
      improve(entering, settled, ASSEMBLY.starts, holder);
      settled = settled.map((value, i) => value || entering[i]);
    }
    if (stages.length > 1) improve(everyone, everyone, 0);
  }
  return place(model, n0, members, bodies, poses, !settle);
}

// Referencial ortonormal de uma parte rígida, pelos átomos `picks` (o centro, o mais distante dele e o que forma com os
// dois a maior área).
function bodyFrame(at, [far, side]) {
  const unit = v => v.map(value => value / Math.hypot(...v)),
    u = unit(at[far]),
    along = dot3(at[side], u),
    v = unit(at[side].map((value, k) => value - along * u[k]));
  return [u, v, cross3(u, v)];
}

// Rotação que devolve à orientação `before` a parte rígida que está em `after` (posições em relação ao centro), ou null
// se ela é linear.
function rotationBack(before, after) {
  const longest = (list, size) => list.reduce((best, p, i) => (size(p) > size(list[best]) ? i : best), 0),
    far = longest(before, p => Math.hypot(...p)),
    area = p => Math.hypot(...cross3(before[far], p)),
    side = longest(before, area);
  if (area(before[side]) < 1e-3) return null;
  const from = bodyFrame(after, [far, side]),
    to = bodyFrame(before, [far, side]);
  return p => {
    const parts = from.map(axis => dot3(p, axis));
    return [0, 1, 2].map(k => parts[0] * to[0][k] + parts[1] * to[1][k] + parts[2] * to[2][k]);
  };
}

// O modelo com as partes nas poses `poses`, centrado na origem. Com `turned`, o conjunto é girado para que a maior parte
// fique com a orientação que tinha ou, se ela é linear ou um só átomo, para que ele acompanhe o desenho.
function place(model, n0, members, bodies, poses, turned) {
  const N = model.atoms.length,
    pointsOf = at =>
      Array.from({ length: at.length / 3 }, (_, k) => Array.from(at.subarray(3 * k, 3 * k + 3))),
    drawnIn = atoms => atoms.filter(i => i < n0).length,
    largest = members.reduce((best, atoms, k) => (drawnIn(atoms) > drawnIn(members[best]) ? k : best), 0);
  let points = [];
  members.forEach((atoms, k) => {
    const { center, at } = poses[k];
    atoms.forEach((i, u) => (points[i] = center.map((value, axis) => value + at[3 * u + axis])));
  });
  if (turned) {
    const back =
      drawnIn(members[largest]) > 2 &&
      rotationBack(
        bodies[largest].sites.map(({ at }) => at),
        pointsOf(poses[largest].at)
      );
    if (back) points = points.map(p => back(sub3(p, poses[largest].center)));
    else {
      const before = Float64Array.from(model.atoms.flatMap(({ x, y, z }) => [x, y, z])),
        aligned = createAlignment(before, n0, N)(Float64Array.from(points.flat()));
      points = points.map((_, i) => [aligned[3 * i], aligned[3 * i + 1], aligned[3 * i + 2]]);
    }
  }
  const center = [0, 1, 2].map(k => points.reduce((sum, p) => sum + p[k], 0) / N);
  return {
    ...model,
    atoms: model.atoms.map((atom, i) => {
      const [x, y, z] = sub3(points[i], center);
      return { ...atom, x, y, z };
    })
  };
}
