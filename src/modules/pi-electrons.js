// Como os elétrons π se dividem entre os orbitais p de um sistema conjugado, e a densidade deles, pelo método de Hückel.
//
// Cada orbital tem uma energia, que depende do elemento e de quantas ligações o átomo faz, e interage com o dos vizinhos. A
// interação cai com o comprimento da ligação e com o giro entre os dois orbitais. Quem fica com elétrons a mais os segura
// menos (a técnica ω), e por isso a conta se repete até as populações não mudarem.
//
// Os orbitais são os de Slater. A matriz que o método dá vale para orbitais que não se sobrepõem; a sobreposição entra pela
// ortogonalização de Löwdin.
import { dot3, sub3 } from './math3d.js';
import { symmetricEigen } from './symmetric-eigen.js';

/* Parâmetros ajustados às populações e às ordens de ligação π de cálculos B3LYP/6-31G* de 108 moléculas, radicais e íons
   planos. Os do Cl, do Br e do I seguem também a densidade π em volta da ligação deles, em 15 moléculas (no I, com a base
   def2-SVP), e os do S com três ligações, a do SO₃. O tipo de um átomo é o elemento e, fora o C e os halogênios, o número de ligações dele. Na unidade do método, a
   interação entre dois C do benzeno:
     energy    a energia do orbital;
     coupling  a interação de dois vizinhos à distância `length`, em Å. */
const energy = {
    C: 0,
    B3: -0.14,
    N1: 0.13,
    N2: 0.47,
    N3: 0.23,
    O1: 1.2,
    O2: 0.83,
    F: 1.78,
    P2: 0.02,
    S1: 0.95,
    S2: -0.26,
    S3: -0.5,
    Cl: 1,
    Br: 1.1,
    I: 1
  },
  coupling = {
    'C-C': { value: 1, length: 1.397 },
    'B3-C': { value: 0.71, length: 1.55 },
    'B3-N3': { value: 0.93, length: 1.436 },
    'B3-O2': { value: 0.83, length: 1.365 },
    'B3-F': { value: 1.45, length: 1.307 },
    'B3-Cl': { value: 1.19, length: 1.742 },
    'B3-Br': { value: 0.79, length: 2.04 },
    'C-N1': { value: 1.34, length: 1.157 },
    'C-N2': { value: 1.07, length: 1.333 },
    'C-N3': { value: 0.84, length: 1.373 },
    'C-O1': { value: 1.37, length: 1.253 },
    'C-O2': { value: 0.87, length: 1.348 },
    'C-F': { value: 0.87, length: 1.35 },
    'C-P2': { value: 0.72, length: 1.719 },
    'C-S1': { value: 0.91, length: 1.664 },
    'C-S2': { value: 0.37, length: 1.722 },
    'C-Cl': { value: 0.82, length: 1.732 },
    'Br-C': { value: 0.73, length: 1.884 },
    'C-I': { value: 0.77, length: 2.1 },
    'N1-N2': { value: 1.18, length: 1.133 },
    'N2-N2': { value: 0.99, length: 1.314 },
    'N2-N3': { value: 0.7, length: 1.388 },
    'N2-O1': { value: 1.17, length: 1.207 },
    'N2-O2': { value: 0.68, length: 1.43 },
    'N2-S2': { value: 0.29, length: 1.715 },
    'N3-O1': { value: 1.06, length: 1.235 },
    'N3-O2': { value: 0.61, length: 1.43 },
    'O1-S3': { value: 1, length: 1.427 },
    'O1-O2': { value: 0.61, length: 1.318 }
  };
const OTHER_COUPLING = 0.7,
  // Quanto a interação cai por Å, e quanto a energia cai por elétron a mais.
  LENGTH_DECAY = 1.63,
  REPULSION = 1.07;
// Quantos elétrons o orbital dá no átomo neutro, fora os que dão 1.
const NEUTRAL = { N3: 2, O2: 2, F: 2, P3: 2, S2: 2, Cl: 2, Br: 2, I: 2, B3: 0, S3: 3 };
// Um elemento sem parâmetros usa os do vizinho de cima ou de baixo no grupo.
const SIMILAR = {
  Si: 'C',
  Ge: 'C',
  As: 'P',
  Sb: 'P',
  Se: 'S',
  Te: 'S'
};
const UNTYPED = new Set(['C', 'F', 'Cl', 'Br', 'I']);

/* O número quântico efetivo e o expoente do orbital p de cada elemento, pelas regras de Slater. Os expoentes de C, N, O e F
   foram multiplicados pelo fator que melhor reproduz a densidade π dos mesmos cálculos (0,93, 0,90, 0,89 e 0,87);
   os de Cl e Br, ajustados com os parâmetros deles, ficaram em 0,92 e 0,98 do valor das regras. */
const SLATER = {
  B: [2, 1.3],
  C: [2, 1.511],
  N: [2, 1.755],
  O: [2, 2.025],
  F: [2, 2.262],
  Si: [3, 1.383],
  P: [3, 1.6],
  S: [3, 1.817],
  Cl: [3, 1.88],
  Ge: [3.7, 1.527],
  As: [3.7, 1.703],
  Se: [3.7, 1.878],
  Br: [3.7, 2.02],
  Sb: [4, 1.575],
  Te: [4, 1.738],
  I: [4, 1.9]
};
const BOHR = 0.529177;
// Além disto, em Å, a sobreposição e o produto de dois orbitais não contam; e o alcance de um orbital.
const PAIR_RANGE = 3.6,
  OVERLAP_RANGE = 3,
  REACH = 2.5;
/* Junto ao plano em que o orbital é nulo, as duas metades dele quase se tocam. O valor cai mais depressa a menos desta
   distância do plano, em Å, para a grade separar as duas. */
const NODE = 0.15;

function typeOf({ el, arms }) {
  const known = SIMILAR[el] ?? el;
  return UNTYPED.has(known) ? known : known + arms;
}
function couplingOf(a, b, distance) {
  const { value, length } = coupling[[a, b].sort().join('-')] ?? {
    value: OTHER_COUPLING,
    length: distance
  };
  return value * Math.exp(-LENGTH_DECAY * (distance - length));
}

/* Os orbitais moleculares, do mais estável ao menos, recebem dois elétrons cada; os de mesma energia dividem os que
   sobram. Devolve a matriz das populações (na diagonal) e das ordens de ligação. */
function filled(H, electrons) {
  const n = H.length,
    { values, vectors } = symmetricEigen(H.map(row => [...row])),
    order = values.map((_, i) => i).sort((i, j) => values[j] - values[i]),
    P = H.map(() => new Float64Array(n));
  let left = electrons;
  for (let i = 0; left > 1e-9 && i < n;) {
    let end = i + 1;
    while (end < n && values[order[i]] - values[order[end]] < 1e-5) end++;
    const share = Math.min(left, 2 * (end - i)) / (end - i);
    for (const k of order.slice(i, end))
      for (let a = 0; a < n; a++)
        for (let b = 0; b < n; b++) P[a][b] += share * vectors[k][a] * vectors[k][b];
    left -= share * (end - i);
    i = end;
  }
  return P;
}
/* A matriz das populações e das ordens dos orbitais `orbitals`, { el, arms, at, normal, atom, electrons }: o elemento, o número
   de ligações do átomo, a posição em Å, a direção do orbital, o átomo e os elétrons que ele dá. `links`: os pares de átomos
   vizinhos. */
export function piPopulations(orbitals, links) {
  const types = orbitals.map(typeOf),
    linked = new Set(links.flatMap(([a, b]) => [`${a},${b}`, `${b},${a}`])),
    total = orbitals.reduce((sum, { electrons }) => sum + electrons, 0),
    neutral = types.map(type => NEUTRAL[type] ?? 1),
    neutralTotal = neutral.reduce((sum, x) => sum + x, 0) || 1,
    H = orbitals.map((one, i) =>
      orbitals.map((other, j) =>
        linked.has(`${one.atom},${other.atom}`)
          ? couplingOf(types[i], types[j], Math.hypot(...sub3(one.at, other.at))) *
            dot3(one.normal, other.normal)
          : 0
      )
    );
  let populations = neutral.map(x => (x * total) / neutralTotal),
    P;
  for (let round = 0; round < 60; round++) {
    orbitals.forEach((_, i) => {
      H[i][i] = (energy[types[i]] ?? 0) + REPULSION * (neutral[i] - populations[i]);
    });
    P = filled(H, total);
    const change = P.map((row, i) => row[i] - populations[i]);
    if (Math.max(...change.map(Math.abs)) < 1e-3) break;
    populations = populations.map((x, i) => x + 0.4 * change[i]);
  }
  return P;
}

const slaterOf = el => {
  const [n, exponent] = SLATER[el] ?? SLATER.C;
  return {
    n,
    exponent,
    scale: Math.sqrt((2 * exponent) ** (2 * n + 1) / gamma(2 * n + 1)) * Math.sqrt(3 / (4 * Math.PI))
  };
};
// A função gama, pela fórmula de Stirling a partir de x + 8.
function gamma(x) {
  let product = 1;
  for (let k = 0; k < 8; k++) product *= x + k;
  const y = x + 8;
  return (Math.sqrt((2 * Math.PI) / y) * (y / Math.E) ** y * Math.exp(1 / (12 * y))) / product;
}
/* O valor de um orbital p a `r` bohr do núcleo, por bohr na direção dele. */
const radial = ({ n, exponent, scale }, r) => scale * r ** (n - 2) * Math.exp(-exponent * r);

const overlaps = new Map();
/* A sobreposição de dois orbitais p paralelos, perpendiculares à linha entre os átomos. */
function overlapOf(one, other, distance) {
  const key = [one, other].sort().join() + distance.toFixed(2);
  if (overlaps.has(key)) return overlaps.get(key);
  const [a, b] = [one, other].map(slaterOf),
    step = 0.2,
    half = distance / BOHR / 2;
  let sum = 0;
  for (let x = -half - 7; x < half + 7; x += step)
    for (let y = step / 2; y < 7; y += step)
      sum += y ** 3 * radial(a, Math.hypot(x + half, y)) * radial(b, Math.hypot(x - half, y));
  const overlap = Math.PI * sum * step * step;
  overlaps.set(key, overlap);
  return overlap;
}
/* A matriz de `piPopulations` na base dos orbitais de Slater, que se sobrepõem. */
export function piDensityMatrix(orbitals, links) {
  const P = piPopulations(orbitals, links),
    n = orbitals.length,
    S = orbitals.map((one, i) =>
      orbitals.map((other, j) => {
        if (i === j) return 1;
        const distance = Math.hypot(...sub3(one.at, other.at));
        return one.atom !== other.atom && distance < OVERLAP_RANGE
          ? overlapOf(one.el, other.el, distance) * dot3(one.normal, other.normal)
          : 0;
      })
    ),
    { values, vectors } = symmetricEigen(S),
    root = P.map((_, i) =>
      P.map((_, j) =>
        values.reduce(
          (sum, value, k) => sum + (vectors[k][i] * vectors[k][j]) / Math.sqrt(Math.max(value, 0.05)),
          0
        )
      )
    ),
    times = (A, B) =>
      A.map(row => {
        const out = new Float64Array(n);
        for (let k = 0; k < n; k++) for (let j = 0; j < n; j++) out[j] += row[k] * B[k][j];
        return out;
      });
  return times(times(root, P), root);
}

/* Soma a `values` a densidade π, em elétrons por bohr³, vezes `factor`. A grade é { low, size, counts }: o canto, a distância
   entre os pontos, em Å, e quantos há em cada eixo. */
export function addPiDensity(values, { low, size, counts }, orbitals, matrix, factor) {
  const [nx, ny] = counts,
    boxes = orbitals.map(orbital => boxOf(orbital, low, size, counts));
  for (let i = 0; i < orbitals.length; i++)
    for (let j = 0; j <= i; j++) {
      const weight = (i === j ? 1 : 2) * factor * matrix[i][j];
      if (Math.abs(matrix[i][j]) < 3e-3) continue;
      if (Math.hypot(...sub3(orbitals[i].at, orbitals[j].at)) > PAIR_RANGE) continue;
      const [a, b] = [boxes[i], boxes[j]],
        first = a.first.map((x, axis) => Math.max(x, b.first[axis])),
        last = a.last.map((x, axis) => Math.min(x, b.last[axis]));
      for (let z = first[2]; z <= last[2]; z++)
        for (let y = first[1]; y <= last[1]; y++) {
          const fromA = a.rowAt(y, z),
            fromB = b.rowAt(y, z),
            row = (z * ny + y) * nx;
          for (let x = first[0]; x <= last[0]; x++)
            values[row + x] += weight * a.values[fromA + x] * b.values[fromB + x];
        }
    }
}
/* Os valores de um orbital na parte da grade que ele alcança. */
function boxOf({ el, at, normal }, low, size, counts) {
  const slater = slaterOf(el),
    first = at.map((x, axis) => Math.max(0, Math.ceil((x - REACH - low[axis]) / size))),
    last = at.map((x, axis) => Math.min(counts[axis] - 1, Math.floor((x + REACH - low[axis]) / size))),
    width = last[0] - first[0] + 1,
    depth = last[1] - first[1] + 1,
    values = new Float32Array(Math.max(0, width * depth * (last[2] - first[2] + 1))),
    // O orbital chega a zero no alcance dele, sem degrau.
    edge = radial(slater, REACH / BOHR);
  let k = 0;
  for (let iz = first[2]; iz <= last[2]; iz++)
    for (let iy = first[1]; iy <= last[1]; iy++)
      for (let ix = first[0]; ix <= last[0]; ix++, k++) {
        const x = low[0] + ix * size - at[0],
          y = low[1] + iy * size - at[1],
          z = low[2] + iz * size - at[2],
          r = Math.sqrt(x * x + y * y + z * z);
        if (r >= REACH) continue;
        const height = x * normal[0] + y * normal[1] + z * normal[2],
          near = (height / NODE) ** 2;
        values[k] =
          (height / BOHR) *
          (near < 9 ? 1 - Math.exp(-near) : 1) *
          (radial(slater, Math.max(r, 1e-6) / BOHR) - edge);
      }
  return {
    first,
    last,
    values,
    rowAt: (y, z) => ((z - first[2]) * depth + (y - first[1])) * width - first[0]
  };
}
/* A densidade π fora da grade, na mesma soma de `addPiDensity`: uma função que põe em `out` a densidade no ponto e o gradiente
   dela, por Å. */
export function piDensityProbe(orbitals, matrix, factor) {
  const shapes = orbitals.map(({ el, at, normal }) => {
      const slater = slaterOf(el);
      return { slater, at, normal, edge: radial(slater, REACH / BOHR) };
    }),
    // De cada orbital, os outros que somam com ele, com o peso do par.
    pairs = orbitals.map((one, i) =>
      orbitals.flatMap((other, j) =>
        Math.abs(matrix[i][j]) < 3e-3 || Math.hypot(...sub3(one.at, other.at)) > PAIR_RANGE
          ? []
          : [[j, factor * matrix[i][j]]]
      )
    ),
    values = new Float64Array(orbitals.length),
    slopes = new Float64Array(3 * orbitals.length);
  return ([px, py, pz], out) => {
    const reached = [];
    values.fill(0);
    shapes.forEach(({ slater, at, normal, edge }, i) => {
      const x = px - at[0],
        y = py - at[1],
        z = pz - at[2],
        r = Math.max(Math.sqrt(x * x + y * y + z * z), 1e-6);
      if (r >= REACH) return;
      const height = x * normal[0] + y * normal[1] + z * normal[2],
        fade = Math.exp(-((height / NODE) ** 2)),
        size = radial(slater, r / BOHR),
        // A derivada na direção da normal e, dividida por r, a que segue a distância ao átomo.
        across = ((size - edge) * (1 - fade + 2 * (height / NODE) ** 2 * fade)) / BOHR,
        outward =
          ((height / BOHR) * (1 - fade) * size * (((slater.n - 2) * BOHR) / r - slater.exponent)) / BOHR / r;
      values[i] = (height / BOHR) * (1 - fade) * (size - edge);
      slopes[3 * i] = across * normal[0] + outward * x;
      slopes[3 * i + 1] = across * normal[1] + outward * y;
      slopes[3 * i + 2] = across * normal[2] + outward * z;
      reached.push(i);
    });
    out.fill(0);
    for (const i of reached) {
      let sum = 0;
      for (const [j, weight] of pairs[i]) sum += weight * values[j];
      out[0] += values[i] * sum;
      for (let axis = 0; axis < 3; axis++) out[1 + axis] += 2 * slopes[3 * i + axis] * sum;
    }
  };
}
