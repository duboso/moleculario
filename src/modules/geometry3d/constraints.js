// Vínculos de distância da geometria 3D: comprimentos de ligação, distâncias 1-3 dos
// ângulos ideais, polígonos dos anéis planos, lado dos substituintes de
// ligações duplas (E/Z) e de ligações entre centros sp², cumulenos e a repulsão entre
// átomos afastados na topologia.
import { PI } from '../constants.js';
import { EL } from '../elements.js';
import { doubleBondMarkAt } from '../bond-stereo.js';
import { dot3 } from '../math3d.js';
import { ENERGY, HYDROGEN_BOND, HYPERVALENT, REPULSION, STAGGERING, STIFFNESS } from './parameters.js';

const DEG = PI / 180;
export const vanDerWaalsRadius = e => (EL[e] || { rv: 1.8 }).rv;

// Conjunto de vínculos de distância, um por par de átomos (o último definido vale).
export function createConstraints(key) {
  const map = new Map();
  return {
    set: (i, j, d, k) => map.set(key(i, j), { i: Math.min(i, j), j: Math.max(i, j), d, k }),
    has: (i, j) => map.has(key(i, j)),
    length: (i, j) => map.get(key(i, j)).d,
    list: () => [...map.values()]
  };
}

// Uma lista de vínculos em vetores compactos: as posições dos dois átomos em P, a distância e a rigidez.
export const packPairs = (list, stiffness = ({ k }) => k ?? 1) => ({
  count: list.length,
  first: Int32Array.from(list, c => 3 * c.i),
  second: Int32Array.from(list, c => 3 * c.j),
  target: Float64Array.from(list, c => c.d),
  stiffness: Float64Array.from(list, stiffness)
});

// Distâncias 1-3 pela lei dos cossenos, para todo par de vizinhos de um átomo não linear.
export function addAngleConstraints(structure, constraints, angles, linear) {
  const { N, nb, arranged } = structure;
  for (let c = 0; c < N; c++) {
    if (linear[c] || (nb[c].length >= HYPERVALENT.ligands && !arranged[c])) continue;
    const ns = nb[c];
    for (let p = 0; p < ns.length; p++)
      for (let q = p + 1; q < ns.length; q++) {
        const a = ns[p].n,
          b = ns[q].n;
        if (constraints.has(a, b)) continue;
        const l1 = constraints.length(c, a),
          l2 = constraints.length(c, b),
          th = angles.angle(c, a, b) * DEG;
        constraints.set(a, b, Math.sqrt(l1 * l1 + l2 * l2 - 2 * l1 * l2 * Math.cos(th)), STIFFNESS.angle);
      }
  }
}

// Distâncias mínimas: pares que não podem se aproximar abaixo de `d`, sem distância
// ideal fixa.
//
// Centros com cinco ou mais ligantes e sem pares isolados (PCl₅, SF₆): os ligantes se afastam uns dos outros
// até o ângulo mínimo entre eles (90°), sem ângulos ideais par a par, que dependeriam
// de saber quais ligantes ficam opostos. Com seis, o único arranjo é o octaedro; com
// cinco, um empurrão fraco entre todos os pares escolhe o mais afastado (bipirâmide
// trigonal, e não pirâmide quadrada).
export function hypervalentSpacing({ N, nb, arranged }, constraints) {
  const bounds = [];
  for (let c = 0; c < N; c++) {
    if (nb[c].length < HYPERVALENT.ligands || arranged[c]) continue;
    const ns = nb[c].map(e => e.n);
    for (let p = 0; p < ns.length; p++)
      for (let q = p + 1; q < ns.length; q++) {
        const l1 = constraints.length(c, ns[p]),
          l2 = constraints.length(c, ns[q]),
          th = HYPERVALENT.minimumAngle * DEG;
        bounds.push({
          i: ns[p],
          j: ns[q],
          d: Math.sqrt(l1 * l1 + l2 * l2 - 2 * l1 * l2 * Math.cos(th)),
          k: HYPERVALENT.stiffness
        });
        if (ns.length === HYPERVALENT.ligands)
          bounds.push({ i: ns[p], j: ns[q], d: l1 + l2, k: HYPERVALENT.spread });
      }
  }
  return bounds;
}

// Distância entre os extremos de a–b–c–d com ângulos θ1 (em b) e θ2 (em c) e diedro φ.
function torsionEndDistance(l1, l2, l3, theta1, theta2, phi) {
  const a = [l1 * Math.cos(theta1), l1 * Math.sin(theta1), 0],
    d = [
      l2 - l3 * Math.cos(theta2),
      l3 * Math.sin(theta2) * Math.cos(phi),
      l3 * Math.sin(theta2) * Math.sin(phi)
    ];
  return Math.hypot(a[0] - d[0], a[1] - d[1], a[2] - d[2]);
}

// Ligações simples entre átomos de anéis saturados alternados (ver `puckerRings`):
// cada par de substituintes, um de cada ponta, fica pelo menos à distância do diedro
// gauche (60°). Só a conformação alternada satisfaz os nove pares; assim o ciclo-hexano
// fica em cadeira, e não em barco torcido. Em anéis com outras restrições (anéis
// menores, centros quirais, insaturações) a alternância brigaria com elas.
export function ringStaggering(structure, constraints, angles) {
  const { bonds, nb, puckered } = structure;
  const bounds = [];
  for (const { a: b, b: c, o } of bonds) {
    if (o !== 1 || !puckered[b] || !puckered[c] || puckered[b] === puckered[c]) continue;
    if (nb[b].some(e => e.o !== 1) || nb[c].some(e => e.o !== 1)) continue;
    for (const { n: a } of nb[b]) {
      if (a === c) continue;
      for (const { n: d } of nb[c]) {
        if (d === b || d === a || constraints.has(a, d)) continue;
        const target = torsionEndDistance(
          constraints.length(a, b),
          constraints.length(b, c),
          constraints.length(c, d),
          angles.angle(b, a, c) * DEG,
          angles.angle(c, b, d) * DEG,
          STAGGERING.gauche * DEG
        );
        bounds.push({ i: a, j: d, d: target, k: STAGGERING.stiffness });
      }
    }
  }
  return bounds;
}

// Anéis planos: todas as distâncias do polígono de cada um.
export function addPlanarRingConstraints(constraints, polygons) {
  for (const { ring, points } of polygons)
    for (let p = 0; p < ring.length; p++)
      for (let q = p + 1; q < ring.length; q++) {
        const d = Math.hypot(points[p][0] - points[q][0], points[p][1] - points[q][1]);
        constraints.set(ring[p], ring[q], d, STIFFNESS.planarRing);
      }
}

// Distância entre os extremos de a–b–c–d plano: cis (a e d do mesmo lado) ou trans.
const planarEndDistance = (constraints, angles, [a, b, c, d], cis) =>
  torsionEndDistance(
    constraints.length(a, b),
    constraints.length(b, c),
    constraints.length(c, d),
    angles.angle(b, a, c) * DEG,
    angles.angle(c, b, d) * DEG,
    cis ? 0 : PI
  );

// Ligações duplas com estereoquímica marcada: a distância entre os substituintes
// marcados fixa o lado (cis ou trans).
export function addStereoDoubleConstraints({ bonds }, constraints, rings, angles) {
  for (const db of bonds)
    if (db.o === 2) {
      const left = Math.min(db.a, db.b),
        right = Math.max(db.a, db.b);
      const ml = doubleBondMarkAt(bonds, left, right, left),
        mr = doubleBondMarkAt(bonds, right, left, left);
      if (ml && mr && ml.sub !== mr.sub) {
        const cis = ml.sign !== mr.sign;
        // O próprio anel pequeno já põe os seus átomos do mesmo lado, na distância que ele tem.
        const closed = ring =>
          ring.length < 8 && [left, right, ml.sub, mr.sub].every(atom => ring.includes(atom));
        if (cis && rings.some(closed)) continue;
        const d = planarEndDistance(constraints, angles, [ml.sub, left, right, mr.sub], cis);
        constraints.set(ml.sub, mr.sub, d, STIFFNESS.stereoDouble);
      }
    }
}

// Cumulenos (C=C=…=C) com substituintes nas duas pontas. A torção terminal alterna com
// a quantidade de duplas: pares são ortogonais; ímpares são coplanares, no lado do
// desenho. `addRotor` tenta tratar a cadeia como rotor; em ciclos, onde uma ponta não
// gira isolada, vale uma distância cruzada.
export function addCumulenes(structure, constraints, angles, addRotor) {
  const { n0, bonds, el, hyb, nb, X, seedOK } = structure;
  const doubleNeighbors = Array.from({ length: n0 }, () => []);
  for (const b of bonds)
    if (b.o === 2 && b.a < n0 && b.b < n0 && el[b.a] === 'C' && el[b.b] === 'C') {
      doubleNeighbors[b.a].push(b.b);
      doubleNeighbors[b.b].push(b.a);
    }
  const visitedDouble = new Set();
  const edgeKey = (a, b) => (a < b ? a * structure.N + b : b * structure.N + a);
  for (let start = 0; start < n0; start++) {
    if (hyb[start] !== 2 || doubleNeighbors[start].length !== 1) continue;
    const path = [start],
      edges = [];
    let previous = -1,
      current = start,
      valid = true;
    for (;;) {
      const nexts = doubleNeighbors[current].filter(i => i !== previous);
      if (nexts.length !== 1) {
        valid = false;
        break;
      }
      const next = nexts[0],
        k = edgeKey(current, next);
      if (visitedDouble.has(k)) {
        valid = false;
        break;
      }
      edges.push({ key: k, a: current, b: next });
      path.push(next);
      if (doubleNeighbors[next].length === 1 && hyb[next] === 2) break;
      if (doubleNeighbors[next].length !== 2 || hyb[next] !== 1) {
        valid = false;
        break;
      }
      previous = current;
      current = next;
    }
    for (const edge of edges) visitedDouble.add(edge.key);
    if (!valid || edges.length < 2 || hyb[path[path.length - 1]] !== 2) continue;
    const left = path[0],
      right = path[path.length - 1],
      leftInner = path[1],
      rightInner = path[path.length - 2];
    const leftSub = nb[left].find(e => e.n !== leftInner)?.n,
      rightSub = nb[right].find(e => e.n !== rightInner)?.n;
    if (!Number.isInteger(leftSub) || !Number.isInteger(rightSub) || leftSub === rightSub) continue;
    const backbone = edges.reduce((sum, edge) => sum + constraints.length(edge.a, edge.b), 0);
    const leftLength = constraints.length(left, leftSub),
      rightLength = constraints.length(right, rightSub);
    const leftAngle = angles.angle(left, leftInner, leftSub) * DEG,
      rightAngle = angles.angle(right, rightInner, rightSub) * DEG;
    const axial = backbone - leftLength * Math.cos(leftAngle) - rightLength * Math.cos(rightAngle);
    const leftRadial = leftLength * Math.sin(leftAngle),
      rightRadial = rightLength * Math.sin(rightAngle);
    let radialCos = 0;
    if (edges.length % 2) {
      // Número ímpar de duplas: as pontas ficam coplanares, do lado em que estão no
      // desenho (sem a profundidade aleatória, exceto numa semente 3D).
      const ref = (i, k) => (k === 2 && !seedOK ? 0 : X[i][k]),
        axis0 = [ref(right, 0) - ref(left, 0), ref(right, 1) - ref(left, 1), ref(right, 2) - ref(left, 2)],
        axisLength = Math.hypot(...axis0) || 1,
        axis = axis0.map(v => v / axisLength);
      const radial = (center, sub) => {
        const v = [ref(sub, 0) - ref(center, 0), ref(sub, 1) - ref(center, 1), ref(sub, 2) - ref(center, 2)],
          along = dot3(v, axis);
        return [v[0] - along * axis[0], v[1] - along * axis[1], v[2] - along * axis[2]];
      };
      const orientation = dot3(radial(left, leftSub), radial(right, rightSub));
      radialCos = Math.abs(orientation) > 1e-8 ? Math.sign(orientation) : 1;
    }
    if (addRotor(left, right, leftInner, rightInner, [leftSub], [rightSub], 'cumulene', radialCos)) continue;
    if (constraints.has(leftSub, rightSub)) continue;
    const target = Math.sqrt(
      Math.max(
        0,
        axial * axial +
          leftRadial * leftRadial +
          rightRadial * rightRadial -
          2 * leftRadial * rightRadial * radialCos
      )
    );
    constraints.set(leftSub, rightSub, target, STIFFNESS.cumulene);
  }
}

// Se `end`, ligado ao centro `center`, fica cis ao hidrogênio sem lado no desenho da outra ponta: é o da ligação
// múltipla; sem ela (iminas, C=N–H), só um dos dois vizinhos, o mais leve.
function isCisToUndrawn({ el, nb }, center, other, end) {
  const ends = nb[center].filter(e => e.n !== other);
  // Ao lado de um N com par livre (oximas), o H fica do lado do par, trans à ligação múltipla.
  if (el[center] === 'N' && ends.length === 1) return false;
  if (ends.some(e => e.o >= 2)) return ends.find(e => e.n === end).o >= 2;
  if (ends.length < 2) return false;
  const lightest = [...ends].sort((p, q) => EL[el[p.n]].z - EL[el[q.n]].z || p.n - q.n)[0];
  return lightest.n === end;
}

// Ligação simples entre dois centros sp² fora de anel plano e de rotor: os
// substituintes ficam do mesmo lado (cis) ou de lados opostos, como no desenho. Um
// substituinte sem lado no desenho (o hidrogênio implícito de um OH, alinhado com a
// ligação) fica cis ao vizinho da outra ponta ligado por ligação múltipla, como o H
// do ácido carboxílico (forma syn), e trans aos demais.
export function addConjugationConstraints(structure, constraints, angles, key, planarBonds, flexiblePiBonds) {
  const { n0, bonds, hyb, nb, X } = structure;
  for (const b of bonds) {
    const i = b.a,
      j = b.b;
    if (
      i >= n0 ||
      j >= n0 ||
      hyb[i] !== 2 ||
      hyb[j] !== 2 ||
      planarBonds.has(key(i, j)) ||
      flexiblePiBonds.has(key(i, j))
    )
      continue;
    const ux = X[j][0] - X[i][0],
      uy = X[j][1] - X[i][1];
    for (const ea of nb[i]) {
      const a = ea.n;
      if (a === j) continue;
      const sa = ux * (X[a][1] - X[i][1]) - uy * (X[a][0] - X[i][0]);
      for (const eb of nb[j]) {
        const c = eb.n;
        if (c === i || c === a || constraints.has(a, c)) continue;
        const sb = ux * (X[c][1] - X[i][1]) - uy * (X[c][0] - X[i][0]);
        const undrawnA = Math.abs(sa) < 1e-3 && nb[i].length === 2,
          undrawnC = Math.abs(sb) < 1e-3 && nb[j].length === 2;
        let cis;
        if (Math.abs(sa) >= 1e-3 && Math.abs(sb) >= 1e-3) cis = sa > 0 === sb > 0;
        else if (undrawnA && Math.abs(sb) >= 1e-3) cis = isCisToUndrawn(structure, j, i, c);
        else if (undrawnC && Math.abs(sa) >= 1e-3) cis = isCisToUndrawn(structure, i, j, a);
        else continue;
        const d = planarEndDistance(constraints, angles, [a, i, j, c], cis);
        constraints.set(a, c, d, STIFFNESS.conjugated);
      }
    }
  }
}

// Ligações entre dois centros sp² fora dos anéis planos e dos rotores, duplas ou conjugadas: os ligantes das duas pontas ficam
// no mesmo plano. Perto dele, as distâncias cis e trans quase não mudam com a torção, e estes termos de energia
// (`torsionEnergy`, em energy.js) é que o seguram. O modo rápido não os usa.
export function planarTorsions({ bonds, hyb, nb }, key, planarBonds, flexiblePiBonds) {
  return bonds
    .filter(
      ({ a, b }) =>
        hyb[a] === 2 && hyb[b] === 2 && !planarBonds.has(key(a, b)) && !flexiblePiBonds.has(key(a, b))
    )
    .flatMap(({ a, b, o }) => {
      const ends = (center, other) => nb[center].filter(({ n }) => n !== other).map(({ n }) => n),
        pairs = ends(a, b).flatMap(i => ends(b, a).map(j => [i, a, b, j])),
        weight = (o === 2 ? ENERGY.doubleBond : ENERGY.conjugated) / pairs.length;
      return pairs.map(atoms => ({ atoms, fold: 2, phase: 0, weight }));
    });
}

// Pares a três ou mais ligações sem vínculo de distância: não podem se aproximar abaixo da fração da soma dos raios de
// van der Waals. As partes separadas não se veem aqui: quem as arranja é assembly.js.
export function repulsionPairs({ N, el, nb }, constraints, distances) {
  const pairs = [],
    isDonated = (h, acceptor) =>
      el[h] === 'H' && HYDROGEN_BOND.donors[el[nb[h][0]?.n]] && HYDROGEN_BOND.acceptors[el[acceptor]];
  for (let i = 0; i < N; i++)
    for (let j = i + 1; j < N; j++) {
      if (constraints.has(i, j)) continue;
      const d = distances[i * N + j];
      if (d < 3) continue;
      const factor = isDonated(i, j) || isDonated(j, i) ? REPULSION.hydrogenBond : REPULSION.radiusFactor;
      pairs.push({ i, j, d: factor * (vanDerWaalsRadius(el[i]) + vanDerWaalsRadius(el[j])) });
    }
  return pairs;
}
