// Autovalores e autovetores de uma matriz simétrica: por Jacobi, para as pequenas, e por Householder e QL, para as grandes.

/* Por Jacobi, com os autovetores nas linhas de `vectors`. Altera A. */
export function symmetricEigen(A) {
  const n = A.length,
    V = A.map((_, i) => A.map((_, j) => (i === j ? 1 : 0)));
  for (let sweep = 0; sweep < 50; sweep++) {
    let largest = 0;
    for (let p = 0; p < n; p++)
      for (let q = p + 1; q < n; q++) {
        largest = Math.max(largest, Math.abs(A[p][q]));
        if (Math.abs(A[p][q]) < 1e-12) continue;
        const tau = (A[q][q] - A[p][p]) / (2 * A[p][q]),
          t = (tau >= 0 ? 1 : -1) / (Math.abs(tau) + Math.hypot(1, tau)),
          c = 1 / Math.hypot(1, t),
          s = t * c;
        for (let k = 0; k < n; k++) {
          const x = A[k][p],
            y = A[k][q];
          A[k][p] = c * x - s * y;
          A[k][q] = s * x + c * y;
        }
        for (const M of [A, V]) {
          const P = M[p],
            Q = M[q];
          for (let k = 0; k < n; k++) {
            const x = P[k],
              y = Q[k];
            P[k] = c * x - s * y;
            Q[k] = s * x + c * y;
          }
        }
      }
    if (largest < 1e-10) break;
  }
  return { values: A.map((row, i) => row[i]), vectors: V };
}

/* Por Householder e QL (as rotinas tred2 e tql2 do EISPACK): muitas vezes mais rápido numa matriz grande. `A` é a matriz
   n × n numa lista só. Devolve { values, vectors }, com os autovetores nas linhas de `vectors`, também numa lista só. */
export function largeSymmetricEigen(A, n) {
  // As colunas de V são os vetores; `d` é a diagonal, e `e`, o que fica ao lado dela na forma tridiagonal.
  const V = Float64Array.from(A),
    d = new Float64Array(n),
    e = new Float64Array(n);
  tridiagonalize(V, d, e, n);
  const vectors = new Float64Array(n * n);
  for (let i = 0; i < n; i++) for (let j = 0; j < n; j++) vectors[j * n + i] = V[i * n + j];
  diagonalize(vectors, d, e, n);
  return { values: d, vectors };
}
function tridiagonalize(V, d, e, n) {
  for (let j = 0; j < n; j++) d[j] = V[(n - 1) * n + j];
  for (let i = n - 1; i > 0; i--) {
    let scale = 0,
      h = 0;
    for (let k = 0; k < i; k++) scale += Math.abs(d[k]);
    if (scale === 0) {
      e[i] = d[i - 1];
      for (let j = 0; j < i; j++) {
        d[j] = V[(i - 1) * n + j];
        V[i * n + j] = V[j * n + i] = 0;
      }
      d[i] = 0;
      continue;
    }
    for (let k = 0; k < i; k++) {
      d[k] /= scale;
      h += d[k] * d[k];
    }
    let f = d[i - 1],
      g = f > 0 ? -Math.sqrt(h) : Math.sqrt(h);
    e[i] = scale * g;
    h -= f * g;
    d[i - 1] = f - g;
    for (let j = 0; j < i; j++) e[j] = 0;
    for (let j = 0; j < i; j++) {
      f = d[j];
      V[j * n + i] = f;
      g = e[j] + V[j * n + j] * f;
      for (let k = j + 1; k < i; k++) {
        g += V[k * n + j] * d[k];
        e[k] += V[k * n + j] * f;
      }
      e[j] = g;
    }
    f = 0;
    for (let j = 0; j < i; j++) {
      e[j] /= h;
      f += e[j] * d[j];
    }
    const half = f / (h + h);
    for (let j = 0; j < i; j++) e[j] -= half * d[j];
    for (let j = 0; j < i; j++) {
      f = d[j];
      g = e[j];
      for (let k = j; k < i; k++) V[k * n + j] -= f * e[k] + g * d[k];
      d[j] = V[(i - 1) * n + j];
      V[i * n + j] = 0;
    }
    d[i] = h;
  }
  // Junta as transformações.
  for (let i = 0; i < n - 1; i++) {
    V[(n - 1) * n + i] = V[i * n + i];
    V[i * n + i] = 1;
    const h = d[i + 1];
    if (h !== 0) {
      for (let k = 0; k <= i; k++) d[k] = V[k * n + i + 1] / h;
      for (let j = 0; j <= i; j++) {
        let g = 0;
        for (let k = 0; k <= i; k++) g += V[k * n + i + 1] * V[k * n + j];
        for (let k = 0; k <= i; k++) V[k * n + j] -= g * d[k];
      }
    }
    for (let k = 0; k <= i; k++) V[k * n + i + 1] = 0;
  }
  for (let j = 0; j < n; j++) {
    d[j] = V[(n - 1) * n + j];
    V[(n - 1) * n + j] = 0;
  }
  V[n * n - 1] = 1;
}
/* Leva a forma tridiagonal à diagonal, girando junto as linhas de W. */
function diagonalize(W, d, e, n) {
  for (let i = 1; i < n; i++) e[i - 1] = e[i];
  e[n - 1] = 0;
  let shift = 0,
    largest = 0;
  for (let l = 0; l < n; l++) {
    largest = Math.max(largest, Math.abs(d[l]) + Math.abs(e[l]));
    const tolerance = Number.EPSILON * largest;
    let m = l;
    while (m < n - 1 && Math.abs(e[m]) > tolerance) m++;
    while (m > l && Math.abs(e[l]) > tolerance) {
      const g = d[l],
        q = (d[l + 1] - g) / (2 * e[l]),
        r = q < 0 ? -Math.hypot(q, 1) : Math.hypot(q, 1);
      d[l] = e[l] / (q + r);
      d[l + 1] = e[l] * (q + r);
      const next = d[l + 1],
        beside = e[l + 1],
        h = g - d[l];
      for (let i = l + 2; i < n; i++) d[i] -= h;
      shift += h;
      let p = d[m],
        c = 1,
        c2 = 1,
        c3 = 1,
        s = 0,
        s2 = 0;
      for (let i = m - 1; i >= l; i--) {
        c3 = c2;
        c2 = c;
        s2 = s;
        const along = c * e[i],
          across = c * p,
          size = Math.hypot(p, e[i]);
        e[i + 1] = s * size;
        s = e[i] / size;
        c = p / size;
        p = c * d[i] - s * along;
        d[i + 1] = across + s * (c * along + s * d[i]);
        rotateRows(W, (i + 1) * n, i * n, c, s, n);
      }
      p = (-s * s2 * c3 * beside * e[l]) / next;
      e[l] = s * p;
      d[l] = c * p;
    }
    d[l] += shift;
    e[l] = 0;
  }
}
/* Gira entre si duas linhas de W, as que começam em `a` e em `b`. */
function rotateRows(W, a, b, c, s, n) {
  for (let k = 0; k < n; k++) {
    const x = W[a + k],
      y = W[b + k];
    W[a + k] = s * y + c * x;
    W[b + k] = c * y - s * x;
  }
}
