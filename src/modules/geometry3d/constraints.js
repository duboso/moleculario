// Vínculos de distância da geometria 3D: comprimentos de ligação, distâncias 1-3 dos
// ângulos ideais, polígonos regulares dos anéis planos, lado dos substituintes de
// ligações duplas (E/Z) e de ligações entre centros sp², cumulenos e a repulsão entre
// átomos afastados na topologia.
import { EL, PI } from '../constants.js';
import { doubleBondMarkAt } from '../bond-stereo.js';
import { dot3 } from '../math3d.js';
import { BOND_ANGLES, BOND_SHORTENING, REPULSION, STIFFNESS } from './parameters.js';
import { geometryOf } from './structure.js';

const DEG = PI / 180;
const covalentRadius = e => (EL[e] || { rc: 1 }).rc;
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

// Comprimento ideal de uma ligação.
export function bondLength({ el, hyb }, key, planarBonds, bond) {
  let d = covalentRadius(el[bond.a]) + covalentRadius(el[bond.b]);
  if (planarBonds.has(key(bond.a, bond.b))) return d * BOND_SHORTENING.aromatic;
  if (bond.o === 2) d *= BOND_SHORTENING.double;
  else if (bond.o === 3) d *= BOND_SHORTENING.triple;
  else d *= Math.sqrt(geometryOf(hyb[bond.a]).single * geometryOf(hyb[bond.b]).single);
  return d;
}

// Ângulo ideal a–c–b, em graus: o de um anel pequeno que contenha os três; senão o da
// hibridização de c, com pares isolados fechando o ângulo dos centros sp³.
export function idealAngle({ el, hyb, nb }, rings, c, a, b) {
  for (const r of rings)
    if (r.length < 6 && r.includes(c) && r.includes(a) && r.includes(b)) {
      const angle = BOND_ANGLES.smallRing[r.length];
      return typeof angle === 'number' ? angle : hyb[c] === 2 ? angle.planar : angle.other;
    }
  if (hyb[c] === 1 || hyb[c] === 2) return geometryOf(hyb[c]).angle;
  const lonePair = BOND_ANGLES.lonePair[el[c]];
  return lonePair && nb[c].length < lonePair.full ? lonePair.angle : BOND_ANGLES.tetrahedral;
}

// Distância entre os extremos a e d de a–b–c–d plano, com ângulos de 120°: cis (a e d
// do mesmo lado) ou trans.
function planarEndDistance(l1, l2, l3, cis) {
  const t = BOND_ANGLES.trigonal * DEG;
  const Ax = l1 * Math.cos(t),
    Ay = l1 * Math.sin(t),
    Dx = l2 - l3 * Math.cos(t),
    Dy = (cis ? 1 : -1) * l3 * Math.sin(t);
  return Math.hypot(Ax - Dx, Ay - Dy);
}

// Distâncias 1-3 pela lei dos cossenos, para todo par de vizinhos de um átomo não linear.
export function addAngleConstraints(structure, constraints, rings, linear) {
  const { N, nb } = structure;
  for (let c = 0; c < N; c++) {
    if (linear[c]) continue;
    const ns = nb[c];
    for (let p = 0; p < ns.length; p++)
      for (let q = p + 1; q < ns.length; q++) {
        const a = ns[p].n,
          b = ns[q].n;
        if (constraints.has(a, b)) continue;
        const l1 = constraints.length(c, a),
          l2 = constraints.length(c, b),
          th = idealAngle(structure, rings, c, a, b) * DEG;
        constraints.set(a, b, Math.sqrt(l1 * l1 + l2 * l2 - 2 * l1 * l2 * Math.cos(th)), STIFFNESS.angle);
      }
  }
}

// Anéis planos: todas as distâncias do polígono regular de lado médio.
export function addPlanarRingConstraints(constraints, planar) {
  for (const r of planar) {
    const m = r.length;
    let s = 0;
    for (let k = 0; k < m; k++) s += constraints.length(r[k], r[(k + 1) % m]);
    s /= m;
    for (let p = 0; p < m; p++)
      for (let q = p + 1; q < m; q++) {
        const kk = Math.min(q - p, m - (q - p));
        constraints.set(r[p], r[q], (s * Math.sin((kk * PI) / m)) / Math.sin(PI / m), STIFFNESS.planarRing);
      }
  }
}

// Ligações duplas com estereoquímica marcada: a distância entre os substituintes
// marcados fixa o lado (cis ou trans).
export function addStereoDoubleConstraints({ bonds }, constraints) {
  for (const db of bonds)
    if (db.o === 2) {
      const left = Math.min(db.a, db.b),
        right = Math.max(db.a, db.b);
      const ml = doubleBondMarkAt(bonds, left, right, left),
        mr = doubleBondMarkAt(bonds, right, left, left);
      if (ml && mr && ml.sub !== mr.sub) {
        const cis = ml.sign !== mr.sign;
        const d = planarEndDistance(
          constraints.length(left, ml.sub),
          constraints.length(left, right),
          constraints.length(right, mr.sub),
          cis
        );
        constraints.set(ml.sub, mr.sub, d, STIFFNESS.stereoDouble);
      }
    }
}

// Cumulenos (C=C=…=C) com substituintes nas duas pontas. A torção terminal alterna com
// a quantidade de duplas: pares são ortogonais; ímpares são coplanares, no lado do
// desenho. `addRotor` tenta tratar a cadeia como rotor; em ciclos, onde uma ponta não
// gira isolada, vale uma distância cruzada.
export function addCumulenes(structure, constraints, rings, addRotor) {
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
    const leftAngle = idealAngle(structure, rings, left, leftInner, leftSub) * DEG,
      rightAngle = idealAngle(structure, rings, right, rightInner, rightSub) * DEG;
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

// Ligação simples entre dois centros sp² fora de anel plano e de rotor: os
// substituintes ficam do mesmo lado (cis) ou de lados opostos, como no desenho.
export function addConjugationConstraints(structure, constraints, key, planarBonds, flexiblePiBonds) {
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
        if (c === i || c === a) continue;
        const sb = ux * (X[c][1] - X[i][1]) - uy * (X[c][0] - X[i][0]);
        if (Math.abs(sa) < 1e-3 || Math.abs(sb) < 1e-3 || constraints.has(a, c)) continue;
        const cis = sa > 0 === sb > 0;
        const d = planarEndDistance(
          constraints.length(i, a),
          constraints.length(i, j),
          constraints.length(j, c),
          cis
        );
        constraints.set(a, c, d, STIFFNESS.conjugated);
      }
    }
  }
}

// Pares a três ou mais ligações (ou em componentes diferentes) sem vínculo de
// distância: não podem se aproximar abaixo da fração da soma dos raios de van der Waals.
export function repulsionPairs({ N, el }, constraints, distances) {
  const pairs = [];
  for (let i = 0; i < N; i++)
    for (let j = i + 1; j < N; j++) {
      if (constraints.has(i, j)) continue;
      const d = distances[i * N + j];
      if (d >= 0 && d < 3) continue;
      pairs.push({ i, j, d: REPULSION.radiusFactor * (vanDerWaalsRadius(el[i]) + vanDerWaalsRadius(el[j])) });
    }
  return pairs;
}
