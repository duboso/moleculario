// Os orbitais de valência de uma molécula, pelo método de Hückel estendido (Hoffmann, 1963; referências completas nos
// créditos).
//
// A base são os orbitais de valência de cada átomo, na forma de Slater, cada um como uma soma de três gaussianas. A interação de dois
// orbitais é proporcional à sobreposição deles e à média das suas energias (Wolfsberg e Helmholz, 1952). A energia desce num átomo
// que perdeu elétrons e sobe num que ganhou, e por isso a conta se repete até as cargas pararem.
//
// Os orbitais ocupados são depois separados em um por ligação ou par livre (Pipek e Mezey, 1989), o que não muda a densidade total,
// e cada um diz quantos dos seus elétrons são das ligações e quantos são de pares livres.
import { cross3, dot3, sub3 } from '../math3d.js';
import { largeSymmetricEigen } from '../symmetric-eigen.js';
import { BOHR, ELEMENTS, GAUSSIANS } from './parameters.js';

// A constante de Wolfsberg e Helmholz.
const INTERACTION = 1.75;
/* Quanto a energia dos orbitais muda por carga do átomo, em eV; quantas vezes a conta se repete; a mudança das cargas em que
   ela para; e que parte da mudança cada vez aceita. Com orbitais d, as cargas oscilam se mudarem depressa. */
const CHARGE = { shift: 3, rounds: 30, tolerance: 0.03, mix: 0.4, mixWithD: 0.15 };
// A distância ao quadrado, em bohr², além da qual dois orbitais não se sobrepõem.
const OVERLAP_RANGE = 600;
/* A separação dos orbitais para quando nenhum par gira mais que `tolerance` radianos. */
const LOCALIZATION = { sweeps: 60, tolerance: 3e-3 };
/* Dois pares livres são iguais até a diferença `tie` na parte deles que está no átomo. Um que não é π passa na frente de um π
   quase igual: ganha `sigmaFirst`. */
const LONE_PAIR = { tie: 0.05, sigmaFirst: 0.1 };
// Num metal, ficam de fora os orbitais com mais que esta parte nele.
const METAL_SHARE = 0.75;
// Abaixo disto, o seno do ângulo entre duas ligações não dá um plano; e o quanto uma ligação pode sair dele.
const STRAIGHT = 0.15,
  OUT_OF_PLANE = 0.25;

const ROOT3 = Math.sqrt(3);
/* As funções reais de cada tipo de orbital (s, p e d), como somas de termos [coeficiente, i, j, k], de xⁱ·yʲ·zᵏ. */
const ANGULAR = [
  [[[1, 0, 0, 0]]],
  [[[1, 1, 0, 0]], [[1, 0, 1, 0]], [[1, 0, 0, 1]]],
  [
    [[1, 1, 1, 0]],
    [[1, 1, 0, 1]],
    [[1, 0, 1, 1]],
    [
      [0.5, 2, 0, 0],
      [-0.5, 0, 2, 0]
    ],
    [
      [1 / ROOT3, 0, 0, 2],
      [-0.5 / ROOT3, 2, 0, 0],
      [-0.5 / ROOT3, 0, 2, 0]
    ]
  ]
];
/* A norma de uma gaussiana de expoente `a` vezes o termo de cada tipo (1, x e x·y). */
const gaussianNorm = (l, a) => ((2 * a) / Math.PI) ** 0.75 * [1, 2 * Math.sqrt(a), 4 * a][l];

const unit = v => {
  const length = Math.hypot(...v);
  return v.map(x => x / length);
};

/* A integral de (x − A)ⁱ·(x − B)ʲ vezes a gaussiana de expoente `p` centrada a `u` de A e a `v` de B, sem o fator √(π/p). */
function moment(i, j, u, v, p) {
  const half = 0.5 / p;
  if (i + j === 0) return 1;
  if (i + j === 1) return i ? u : v;
  if (i === 1 && j === 1) return u * v + half;
  if (i + j === 2) return (i ? u * u : v * v) + half;
  if (i === 2 && j === 1) return u * u * v + half * (v + 2 * u);
  if (i === 1 && j === 2) return v * v * u + half * (u + 2 * v);
  return u * u * v * v + half * (u * u + v * v + 4 * u * v) + 3 * half * half;
}
/* A sobreposição de dois orbitais da base separados pelo vetor `apart`, em bohr. */
function overlapOf(one, other, apart) {
  const distance2 = dot3(apart, apart);
  let sum = 0;
  for (const [a, weightA] of one.gaussians)
    for (const [b, weightB] of other.gaussians) {
      const p = a + b,
        exponent = ((-a * b) / p) * distance2;
      if (exponent < -40) continue;
      let terms = 0;
      for (const [factorA, ...powersA] of one.terms)
        for (const [factorB, ...powersB] of other.terms) {
          let product = factorA * factorB;
          for (let k = 0; k < 3; k++)
            if (powersA[k] + powersB[k])
              product *= moment(powersA[k], powersB[k], (-b / p) * apart[k], (a / p) * apart[k], p);
          terms += product;
        }
      sum += weightA * weightB * Math.exp(exponent) * (Math.PI / p) ** 1.5 * terms;
    }
  return sum;
}

/* A base dos átomos: { functions, of }, com os orbitais { atom, l, m, energy, gaussians, terms } e, em `of`, os índices dos de
   cada átomo. */
function basisOf(atoms) {
  const functions = [],
    of = atoms.map(() => []);
  atoms.forEach(({ el }, atom) => {
    for (const { n, l, energy, slater } of ELEMENTS[el].shells) {
      const gaussians = slater.flatMap(([exponent, weight]) =>
        GAUSSIANS[`${n}${'spd'[l]}`].map(([a, c]) => {
          const scaled = a * exponent * exponent;
          return [scaled, weight * c * gaussianNorm(l, scaled)];
        })
      );
      ANGULAR[l].forEach((terms, m) => {
        const raw = { atom, n, l, m, energy, gaussians, terms },
          norm = 1 / Math.sqrt(overlapOf(raw, raw, [0, 0, 0]));
        of[atom].push(functions.length);
        functions.push({ ...raw, gaussians: gaussians.map(([a, c]) => [a, c * norm]) });
      });
    }
  });
  return { functions, of };
}
/* A matriz das sobreposições, numa lista só. */
function overlapMatrix(functions, points) {
  const n = functions.length,
    S = new Float64Array(n * n);
  for (let a = 0; a < n; a++) {
    S[a * n + a] = 1;
    for (let b = 0; b < a; b++) {
      const [one, other] = [functions[a], functions[b]];
      if (one.atom === other.atom) continue;
      const apart = sub3(points[one.atom], points[other.atom]);
      if (dot3(apart, apart) < OVERLAP_RANGE) S[a * n + b] = S[b * n + a] = overlapOf(one, other, apart);
    }
  }
  return S;
}
/* A matriz S elevada a −1/2, que torna os orbitais da base perpendiculares entre si (Löwdin, 1950). */
function inverseRoot(S, n) {
  const { values, vectors } = largeSymmetricEigen(S, n),
    root = new Float64Array(n * n);
  for (let k = 0; k < n; k++) {
    const weight = 1 / Math.sqrt(values[k]);
    for (let i = 0; i < n; i++) {
      const factor = weight * vectors[k * n + i];
      for (let j = 0; j < n; j++) root[i * n + j] += factor * vectors[k * n + j];
    }
  }
  return root;
}
function multiply(A, B, n) {
  const C = new Float64Array(n * n);
  for (let i = 0; i < n; i++)
    for (let k = 0; k < n; k++) {
      const factor = A[i * n + k];
      if (factor) for (let j = 0; j < n; j++) C[i * n + j] += factor * B[k * n + j];
    }
  return C;
}

/* Os orbitais moleculares ocupados, na base de Löwdin: { paired, single }, com o do elétron sozinho, ou null. */
function occupiedOrbitals(atoms, { functions, of }, S, root) {
  const n = functions.length,
    valence = atoms.map(({ el }) => ELEMENTS[el].electrons),
    electrons = atoms.reduce((sum, { q }, i) => sum + valence[i] - q, 0),
    pairs = Math.floor(electrons / 2),
    isOdd = electrons % 2 === 1,
    mix = functions.some(({ l }) => l === 2) ? CHARGE.mixWithD : CHARGE.mix,
    H = new Float64Array(n * n);
  let charges = atoms.map(() => 0),
    paired,
    single;
  for (let round = 0; round < CHARGE.rounds; round++) {
    const energies = functions.map(({ energy, atom }) => energy - CHARGE.shift * charges[atom]);
    for (let a = 0; a < n; a++)
      for (let b = 0; b < n; b++)
        H[a * n + b] = a === b ? energies[a] : (INTERACTION * S[a * n + b] * (energies[a] + energies[b])) / 2;
    const { values, vectors } = largeSymmetricEigen(multiply(multiply(root, H, n), root, n), n);
    paired = [...values.keys()]
      .sort((a, b) => values[a] - values[b])
      .slice(0, pairs + (isOdd ? 1 : 0))
      .map(k => vectors.slice(k * n, k * n + n));
    single = isOdd ? paired.pop() : null;
    const found = atoms.map(
        (_, i) =>
          valence[i] -
          of[i].reduce(
            (sum, k) => sum + 2 * paired.reduce((part, c) => part + c[k] ** 2, 0) + (single?.[k] ?? 0) ** 2,
            0
          )
      ),
      change = Math.max(...found.map((charge, i) => Math.abs(charge - charges[i])));
    charges = found.map((charge, i) =>
      round ? charges[i] + mix * (charge - charges[i]) : charge / (1 + 0.35 * CHARGE.shift)
    );
    if (change < CHARGE.tolerance) break;
  }
  return { paired, single };
}

/* Separa os orbitais em um por ligação ou par livre, girando-os dois a dois até cada um ficar no menor número de átomos. */
function localize(orbitals, of) {
  for (let sweep = 0, largest = 1; sweep < LOCALIZATION.sweeps && largest > LOCALIZATION.tolerance; sweep++) {
    largest = 0;
    for (let i = 0; i < orbitals.length; i++)
      for (let j = 0; j < i; j++) {
        const [x, y] = [orbitals[i], orbitals[j]];
        let A = 0,
          B = 0;
        for (const group of of) {
          let xx = 0,
            yy = 0,
            xy = 0;
          for (const k of group) {
            xx += x[k] * x[k];
            yy += y[k] * y[k];
            xy += x[k] * y[k];
          }
          A += xy * xy - ((xx - yy) / 2) ** 2;
          B += xy * (xx - yy);
        }
        const angle = Math.hypot(A, B) < 1e-10 ? 0 : Math.atan2(B, -A) / 4;
        if (Math.abs(angle) < 1e-5) continue;
        largest = Math.max(largest, Math.abs(angle));
        const [c, s] = [Math.cos(angle), Math.sin(angle)];
        for (let k = 0; k < x.length; k++) {
          const [u, v] = [x[k], y[k]];
          x[k] = c * u + s * v;
          y[k] = c * v - s * u;
        }
      }
  }
}

/* Quanto de um orbital num átomo é π: a parte p perpendicular ao plano das ligações dele (ou do vizinho, se ele é uma ponta) ou,
   sem plano, à ligação. `usesPlane`: falso para contar sempre pela ligação. */
function piShareAt(x, atom, { functions, of }, points, neighbors, usesPlane = true) {
  const center = neighbors[atom].length > 1 || !usesPlane ? atom : neighbors[atom][0],
    arms = neighbors[center].map(id => unit(sub3(points[id], points[center]))),
    normal = arms.length > 1 ? cross3(arms[0], arms[1]) : [0, 0, 0],
    size = Math.hypot(...normal),
    isFlat = size > STRAIGHT && arms.every(arm => Math.abs(dot3(arm, normal)) / size < OUT_OF_PLANE),
    axis = isFlat ? unit(normal) : unit(sub3(points[atom], points[neighbors[atom][0]]));
  let total = 0,
    inP = 0,
    along = 0;
  for (const k of of[atom]) {
    const { l, m } = functions[k];
    total += x[k] ** 2;
    if (l !== 1) continue;
    inP += x[k] ** 2;
    if (m === 0) along += (axis[0] * x[k] + axis[1] * x[k + 1] + axis[2] * x[k + 2]) ** 2;
  }
  return (isFlat ? along : inP - along) / (total || 1);
}

/* Tira os pares livres de `orbitals`, pelo número `kept` deles que fica em cada átomo. Pares iguais saem na mesma proporção: dos
   três de cada O do sulfato, só dois e meio ficam fora das ligações. */
function removeLonePairs(orbitals, kept, piShare, neighbors) {
  // A ligação σ de uma ponta não é par livre, mesmo quase toda no átomo, como a do Cl no TiCl₄.
  const isBondOf = ({ x, shares }, atom) =>
    neighbors[atom].length === 1 && shares[1].share > 0.2 && piShare(x, atom, false) < 0.5;
  kept.forEach((count, atom) => {
    const own = orbitals
      .filter(o => o.electrons === 2 && o.shares[0].atom === atom && !isBondOf(o, atom))
      .map(o => ({
        orbital: o,
        rank: o.shares[0].share + LONE_PAIR.sigmaFirst * (1 - piShare(o.x, atom))
      }))
      .sort((a, b) => b.rank - a.rank);
    if (count === null) {
      for (const { orbital } of own) if (orbital.shares[0].share > METAL_SHARE) orbital.electrons = 0;
      return;
    }
    if (!count || !own.length) return;
    const limit = own[Math.ceil(Math.min(count, own.length)) - 1].rank,
      first = own.filter(({ rank }) => rank >= limit + LONE_PAIR.tie),
      equal = own.filter(({ rank }) => Math.abs(rank - limit) < LONE_PAIR.tie);
    for (const { orbital } of first) orbital.electrons = 0;
    for (const { orbital } of equal) orbital.electrons = 2 * (1 - (count - first.length) / equal.length);
  });
}

/* Os orbitais de valência ocupados de átomos ligados entre si, ou de um átomo só.
     atoms      { el, at, q }, com a posição em Å;
     neighbors  os vizinhos de cada átomo;
     kept       quantos pares livres de cada átomo ficam fora das ligações, ou null num metal, em que as ligações desenhadas não
                bastam para saber;
     isSpread   se o elétron sozinho, quando há um, se espalha por vários átomos.
   Devolve { points, functions, of, orbitals }: as posições, em bohr, a base e os orbitais { coefficients, atoms, electrons,
   free, isPi }, com os átomos em que cada um está, os elétrons das ligações (`electrons`) e os outros (`free`), dos pares livres
   e do elétron sozinho que não se espalha. */
export function valenceOrbitals({ atoms, neighbors, kept, isSpread }) {
  if (atoms.length === 1) return atomicOrbitals(atoms[0]);
  const points = atoms.map(({ at }) => at.map(x => x / BOHR)),
    basis = basisOf(atoms),
    { functions, of } = basis,
    n = functions.length,
    S = overlapMatrix(functions, points),
    root = inverseRoot(S, n),
    { paired, single } = occupiedOrbitals(atoms, basis, S, root),
    partOf = (x, atom) => of[atom].reduce((sum, k) => sum + x[k] ** 2, 0),
    describe = (x, electrons) => ({
      x,
      electrons,
      shares: atoms.map((_, atom) => ({ share: partOf(x, atom), atom })).sort((a, b) => b.share - a.share)
    });
  localize(paired, of);
  const orbitals = paired.map(x => describe(x, 2)),
    alone = single && { ...describe(single, isSpread ? 1 : 0), free: isSpread ? 0 : 1 };
  removeLonePairs(
    orbitals,
    kept,
    (x, atom, usesPlane) => piShareAt(x, atom, basis, points, neighbors, usesPlane),
    neighbors
  );
  /* Se a maior parte do orbital, nos dois átomos em que ele mais está, é p e perpendicular à ligação entre eles. */
  const isPi = ({ x, shares: [{ atom: a }, { atom: b }] }) => {
      const axis = unit(sub3(points[a], points[b]));
      let across = 0;
      for (const atom of [a, b]) {
        const p = of[atom].filter(k => functions[k].l === 1).map(k => x[k]);
        if (p.length) across += dot3(p, p) - dot3(p, axis) ** 2;
      }
      return across / (partOf(x, a) + partOf(x, b)) > 0.5;
    },
    inBasis = x => {
      const coefficients = new Float64Array(n);
      for (let a = 0; a < n; a++) for (let b = 0; b < n; b++) coefficients[a] += root[a * n + b] * x[b];
      return coefficients;
    };
  return {
    points,
    functions,
    of,
    orbitals: [...orbitals, ...(alone ? [alone] : [])].map(orbital => ({
      coefficients: inBasis(orbital.x),
      atoms: orbital.shares.filter(({ share }) => share > 0.002).map(({ atom }) => atom),
      electrons: orbital.electrons,
      free: orbital.free ?? 2 - orbital.electrons,
      isPi: isPi(orbital)
    }))
  };
}
/* Os de um átomo sozinho: as camadas se enchem da energia mais baixa para a mais alta, com os elétrons divididos por igual entre os
   orbitais de cada uma, o que dá uma esfera. */
function atomicOrbitals(atom) {
  const { functions, of } = basisOf([atom]),
    { electrons, shells } = ELEMENTS[atom.el],
    orbitals = [];
  let left = electrons - atom.q;
  for (const { n, l } of [...shells].sort((a, b) => a.energy - b.energy)) {
    const own = [...functions.keys()].filter(k => functions[k].n === n && functions[k].l === l),
      free = Math.min(left / own.length, 2);
    left -= free * own.length;
    if (free > 0)
      for (const k of own)
        orbitals.push({
          coefficients: Float64Array.from(functions, (_, other) => (other === k ? 1 : 0)),
          atoms: [0],
          electrons: 0,
          free,
          isPi: false
        });
  }
  return { points: [atom.at.map(x => x / BOHR)], functions, of, orbitals };
}
