// Grupo pontual (notação de Schoenflies) de uma geometria 3D.
//
// A geometria do app é aproximada: duas posições equivalentes por simetria contam
// como iguais quando distam menos que uma tolerância, proporcional ao tamanho da
// molécula. Os elementos de simetria
// procurados passam pelo centro de massa; os eixos e planos candidatos vêm dos
// eixos principais de inércia, das direções dos átomos, dos pontos médios e das
// diferenças entre pares de átomos equivalentes e, nos piões esféricos, das
// normais de triângulos de átomos equivalentes.
import { atomicMass } from './elements.js';
import { cross3 as cross, dot3 as dot } from './math3d.js';

const MAX_AXIS_ORDER = 8;
// Tolerância (Å): uma fração do raio da molécula (média quadrática das distâncias ao centro
// de massa), até um máximo. Numa molécula de três átomos, a máxima já confundiria um
// ângulo de 120° com uma reta.
const TOLERANCE = { perRadius: 0.2, maximum: 0.3 };
const toleranceFor = radii =>
  Math.min(
    TOLERANCE.maximum,
    TOLERANCE.perRadius * Math.sqrt(radii.reduce((sum, r) => sum + r * r, 0) / radii.length)
  );
// Diferença relativa abaixo da qual dois momentos de inércia contam como iguais.
const INERTIA_DEGENERACY = 0.08;
// Cosseno acima do qual dois eixos, ou dois planos, achados são o mesmo (os de uma molécula ficam a mais de 20° um do outro).
const SAME_ELEMENT = Math.cos(Math.PI / 18);
// Maior ângulo (radianos) entre duas direções candidatas que contam como a mesma.
const MAX_DIRECTION_ANGLE = 0.1;
// Cosseno abaixo do qual duas direções contam como perpendiculares.
const PERPENDICULAR = 0.08;

const length = a => Math.hypot(a[0], a[1], a[2]);

function rotation(u, angle) {
  const [x, y, z] = u,
    c = Math.cos(angle),
    s = Math.sin(angle),
    t = 1 - c;
  return [
    [t * x * x + c, t * x * y - s * z, t * x * z + s * y],
    [t * x * y + s * z, t * y * y + c, t * y * z - s * x],
    [t * x * z - s * y, t * y * z + s * x, t * z * z + c]
  ];
}
function reflection(n) {
  return [0, 1, 2].map(i => [0, 1, 2].map(j => (i === j ? 1 : 0) - 2 * n[i] * n[j]));
}
function multiply(A, B) {
  return [0, 1, 2].map(i => [0, 1, 2].map(j => A[i][0] * B[0][j] + A[i][1] * B[1][j] + A[i][2] * B[2][j]));
}
const INVERSION = [
  [-1, 0, 0],
  [0, -1, 0],
  [0, 0, -1]
];

// Autovalores e autovetores (colunas de V) de uma matriz simétrica 3×3, por Jacobi.
function eigenSymmetric(M) {
  const A = M.map(row => row.slice()),
    V = [
      [1, 0, 0],
      [0, 1, 0],
      [0, 0, 1]
    ];
  for (let sweep = 0; sweep < 50; sweep++) {
    const off = Math.abs(A[0][1]) + Math.abs(A[0][2]) + Math.abs(A[1][2]);
    if (off < 1e-12) break;
    for (const [p, q] of [
      [0, 1],
      [0, 2],
      [1, 2]
    ]) {
      if (Math.abs(A[p][q]) < 1e-15) continue;
      const theta = (A[q][q] - A[p][p]) / (2 * A[p][q]),
        t = Math.sign(theta || 1) / (Math.abs(theta) + Math.sqrt(theta * theta + 1)),
        c = 1 / Math.sqrt(t * t + 1),
        s = t * c;
      for (let k = 0; k < 3; k++) {
        const akp = A[k][p],
          akq = A[k][q];
        A[k][p] = c * akp - s * akq;
        A[k][q] = s * akp + c * akq;
      }
      for (let k = 0; k < 3; k++) {
        const apk = A[p][k],
          aqk = A[q][k];
        A[p][k] = c * apk - s * aqk;
        A[q][k] = s * apk + c * aqk;
      }
      for (let k = 0; k < 3; k++) {
        const vkp = V[k][p],
          vkq = V[k][q];
        V[k][p] = c * vkp - s * vkq;
        V[k][q] = s * vkp + c * vkq;
      }
    }
  }
  return [0, 1, 2]
    .map(i => ({ value: A[i][i], vector: [V[0][i], V[1][i], V[2][i]] }))
    .sort((a, b) => a.value - b.value);
}

// Conjunto de direções sem repetição (u e −u são a mesma direção).
// Direções diferentes entre si. Duas a menos de `minimumAngle` (radianos) contam como a mesma, e fica a primeira.
function directionSet(minimumAngle) {
  const list = [],
    parallel = Math.cos(minimumAngle);
  return {
    list,
    add(v) {
      const n = length(v);
      if (n < 1e-6) return;
      const u = [v[0] / n, v[1] / n, v[2] / n];
      if (list.some(w => Math.abs(dot(u, w)) > parallel)) return;
      list.push(u);
    }
  };
}

export function pointGroup(atoms, options) {
  const symmetry = symmetryOf(atoms, options);
  return symmetry ? symmetry.group : null;
}

// Grupo pontual, centro de massa e normais (unitárias) dos planos de simetria. Grupos
// com infinitos planos (átomo isolado, moléculas lineares) devolvem a lista vazia.
export function symmetryOf(atoms, { tolerance: requested = null } = {}) {
  if (!atoms || !atoms.length) return null;
  if (atoms.length === 1) return { group: 'Kh', center: [atoms[0].x, atoms[0].y, atoms[0].z], mirrors: [] };
  const masses = atoms.map(a => atomicMass(a.el, a.isotope) || 12);
  const total = masses.reduce((s, m) => s + m, 0);
  const center = [0, 0, 0];
  atoms.forEach((a, i) => {
    center[0] += (masses[i] * a.x) / total;
    center[1] += (masses[i] * a.y) / total;
    center[2] += (masses[i] * a.z) / total;
  });
  const P = atoms.map(a => [a.x - center[0], a.y - center[1], a.z - center[2]]);
  const kinds = atoms.map(a => a.el + (a.isotope || ''));
  const radii = P.map(length);
  const tolerance = requested ?? toleranceFor(radii);

  // Busca em grade: para cada posição transformada, o átomo mais próximo do mesmo elemento.
  const cell = tolerance,
    grid = new Map(),
    key = (i, j, k) => i + ',' + j + ',' + k;
  P.forEach((p, idx) => {
    const k = key(Math.floor(p[0] / cell), Math.floor(p[1] / cell), Math.floor(p[2] / cell));
    if (!grid.has(k)) grid.set(k, []);
    grid.get(k).push(idx);
  });
  // Distância do átomo mais próximo do mesmo elemento, até `tolerance` (senão Infinity).
  function nearest(q, kind) {
    let best = Infinity;
    const ci = Math.floor(q[0] / cell),
      cj = Math.floor(q[1] / cell),
      ck = Math.floor(q[2] / cell);
    for (let i = ci - 1; i <= ci + 1; i++)
      for (let j = cj - 1; j <= cj + 1; j++)
        for (let k = ck - 1; k <= ck + 1; k++) {
          const bucket = grid.get(key(i, j, k));
          if (!bucket) continue;
          for (const idx of bucket) {
            if (kinds[idx] !== kind) continue;
            const p = P[idx];
            const d = Math.hypot(p[0] - q[0], p[1] - q[1], p[2] - q[2]);
            if (d < tolerance && d < best) best = d;
          }
        }
    return best;
  }
  // Maior desvio de uma operação (Infinity se ela não leva a molécula nela mesma).
  function symmetryError(M) {
    let worst = 0;
    for (let idx = 0; idx < P.length; idx++) {
      const p = P[idx],
        d = nearest([dot(M[0], p), dot(M[1], p), dot(M[2], p)], kinds[idx]);
      if (d === Infinity) return Infinity;
      worst = Math.max(worst, d);
    }
    return worst;
  }
  const isSymmetry = M => symmetryError(M) < Infinity;
  const hasImproper = (u, n) => isSymmetry(multiply(reflection(u), rotation(u, (2 * Math.PI) / n)));
  const inversion = isSymmetry(INVERSION);

  // Momentos de inércia.
  const I = [
    [0, 0, 0],
    [0, 0, 0],
    [0, 0, 0]
  ];
  P.forEach((p, idx) => {
    const m = masses[idx],
      r2 = dot(p, p);
    for (let i = 0; i < 3; i++) for (let j = 0; j < 3; j++) I[i][j] += m * ((i === j ? r2 : 0) - p[i] * p[j]);
  });
  const principal = eigenSymmetric(I),
    maxMoment = Math.max(principal[2].value, 1e-9),
    same = (a, b) => Math.abs(a - b) / maxMoment < INERTIA_DEGENERACY;

  // Molécula linear: todos os átomos sobre o eixo de menor momento.
  const linearAxis = principal[0].vector;
  if (P.every(p => length(cross(p, linearAxis)) < tolerance))
    return { group: inversion ? 'D∞h' : 'C∞v', center, mirrors: [] };

  // Eixos principais de momento não degenerado (os degenerados têm direção arbitrária
  // no plano e tomariam o lugar de candidatos melhores).
  // Um eixo ou plano fora do lugar por um ângulo θ afasta os átomos até 2θ vezes o raio: as direções que contam como a mesma
  // não podem diferir pela tolerância.
  const candidates = directionSet(
    Math.min(MAX_DIRECTION_ANGLE, tolerance / (4 * Math.max(...radii, tolerance)))
  );
  principal.forEach((e, i) => {
    if (principal.every((o, j) => j === i || !same(o.value, e.value))) candidates.add(e.vector);
  });
  // O plano de uma molécula plana é sempre um plano de simetria, mesmo com momentos parecidos.
  if (P.every(p => Math.abs(dot(p, principal[2].vector)) < tolerance)) candidates.add(principal[2].vector);
  const asymmetric =
    !same(principal[0].value, principal[1].value) && !same(principal[1].value, principal[2].value);
  if (!asymmetric) {
    // Pares de átomos equivalentes: mesmo elemento e mesma distância ao centro.
    const shells = [];
    P.forEach((p, idx) => {
      if (radii[idx] < tolerance) return;
      candidates.add(p);
      let shell = shells.find(s => s.kind === kinds[idx] && Math.abs(s.radius - radii[idx]) < tolerance);
      if (!shell) shells.push((shell = { kind: kinds[idx], radius: radii[idx], members: [] }));
      shell.members.push(idx);
    });
    for (const { members } of shells)
      for (let a = 0; a < members.length; a++)
        for (let b = a + 1; b < members.length; b++) {
          const p = P[members[a]],
            q = P[members[b]];
          candidates.add([p[0] + q[0], p[1] + q[1], p[2] + q[2]]);
          candidates.add([p[0] - q[0], p[1] - q[1], p[2] - q[2]]);
        }
    const spherical = same(principal[0].value, principal[2].value);
    if (spherical)
      for (const { members } of shells) {
        const first = P[members[0]];
        for (let a = 1; a < members.length; a++)
          for (let b = a + 1; b < members.length; b++) {
            const p = P[members[a]],
              q = P[members[b]];
            candidates.add(
              cross(
                [p[0] - first[0], p[1] - first[1], p[2] - first[2]],
                [q[0] - first[0], q[1] - first[1], q[2] - first[2]]
              )
            );
          }
      }
  }

  const axes = [],
    planes = [];
  for (const u of candidates.list) {
    for (let n = MAX_AXIS_ORDER; n >= 2; n--) {
      const error = symmetryError(rotation(u, (2 * Math.PI) / n));
      if (error === Infinity) continue;
      keepElement(axes, { u, n, error });
      break;
    }
    const error = symmetryError(reflection(u));
    if (error < Infinity) keepElement(planes, { u, n: 1, error });
  }
  const mirrors = planes.map(({ u }) => u);

  const group = (() => {
    // Grupos cúbicos e icosaédricos: mais de um eixo de ordem 3 ou maior.
    if (axes.filter(a => a.n >= 3).length >= 2) {
      if (axes.some(a => a.n === 5)) return inversion ? 'Ih' : 'I';
      if (axes.some(a => a.n === 4)) return inversion ? 'Oh' : 'O';
      return inversion ? 'Th' : mirrors.length ? 'Td' : 'T';
    }
    if (!axes.length) return mirrors.length ? 'Cs' : inversion ? 'Ci' : 'C1';

    // Eixo principal: o de maior ordem; entre eixos de mesma ordem, o que também é S2n.
    const n = Math.max(...axes.map(a => a.n)),
      top = axes.filter(a => a.n === n),
      main = (top.find(a => hasImproper(a.u, 2 * n)) || top[0]).u;
    const perpendicularC2 = axes.some(a => a.u !== main && Math.abs(dot(a.u, main)) < PERPENDICULAR);
    const horizontal = mirrors.some(m => Math.abs(dot(m, main)) > 1 - PERPENDICULAR),
      vertical = mirrors.some(m => Math.abs(dot(m, main)) < PERPENDICULAR);
    if (perpendicularC2) return 'D' + n + (horizontal ? 'h' : vertical ? 'd' : '');
    if (horizontal) return 'C' + n + 'h';
    if (vertical) return 'C' + n + 'v';
    if (hasImproper(main, 2 * n)) return 'S' + 2 * n;
    return 'C' + n;
  })();
  // Com a tolerância, um plano quase certo pode passar: ficam os de menor desvio, na
  // quantidade de planos do grupo.
  return {
    group,
    center,
    mirrors: planes
      .sort((a, b) => a.error - b.error)
      .slice(0, mirrorCount(group))
      .map(({ u }) => u)
  };
}

// Junta aos eixos ou planos já achados mais um, { u, n, error }. Com a tolerância, direções vizinhas passam pelo mesmo
// elemento: de duas quase paralelas, fica a de maior ordem ou, na mesma ordem, a de menor desvio.
function keepElement(found, element) {
  const k = found.findIndex(({ u }) => Math.abs(dot(u, element.u)) > SAME_ELEMENT);
  if (k < 0) found.push(element);
  else if (element.n > found[k].n || (element.n === found[k].n && element.error < found[k].error))
    found[k] = element;
}

// Número de planos de simetria de um grupo pontual finito.
function mirrorCount(group) {
  const fixed = { Cs: 1, Td: 6, Th: 3, Oh: 9, Ih: 15 };
  if (group in fixed) return fixed[group];
  const match = /^([CD])(\d+)([hvd]?)$/.exec(group);
  if (!match) return 0;
  const n = Number(match[2]);
  if (match[1] === 'C') return match[3] === 'h' ? 1 : match[3] === 'v' ? n : 0;
  return match[3] === 'h' ? n + 1 : match[3] === 'd' ? n : 0;
}
