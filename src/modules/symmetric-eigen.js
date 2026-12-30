// Autovalores e autovetores (linhas de `vectors`) de uma matriz simétrica, por Jacobi. Altera A.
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
