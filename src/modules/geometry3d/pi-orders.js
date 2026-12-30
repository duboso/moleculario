// Ordem π das ligações de anéis aromáticos fundidos, pelo método de Hückel: cada átomo dá um elétron, e os orbitais de menor
// energia, com dois elétrons cada, dizem quanto cada ligação tem de dupla. No benzeno, todas têm 2/3; no naftaleno, não.

// Quanto o nitrogênio atrai os elétrons π, na unidade do método (a interação entre dois vizinhos).
const NITROGEN = 0.5;

// Autovalores e autovetores (linhas de V) de uma matriz simétrica, por Jacobi. Altera A.
function eigen(A) {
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
        for (let k = 0; k < n; k++)
          [A[k][p], A[k][q]] = [c * A[k][p] - s * A[k][q], s * A[k][p] + c * A[k][q]];
        for (const M of [A, V])
          for (let k = 0; k < n; k++)
            [M[p][k], M[q][k]] = [c * M[p][k] - s * M[q][k], s * M[p][k] + c * M[q][k]];
      }
    if (largest < 1e-10) break;
  }
  return { values: A.map((row, i) => row[i]), vectors: V };
}

// A ordem π de cada ligação de `bonds`, pares de átomos do sistema. `el`: o elemento de cada átomo.
export function piBondOrders(bonds, el) {
  const atoms = [...new Set(bonds.flat())],
    index = new Map(atoms.map((atom, i) => [atom, i])),
    A = atoms.map(a => atoms.map(b => (a === b && el[a] === 'N' ? NITROGEN : 0)));
  for (const [a, b] of bonds) A[index.get(a)][index.get(b)] = A[index.get(b)][index.get(a)] = 1;
  const { values, vectors } = eigen(A),
    occupied = values
      .map((value, i) => ({ value, i }))
      .sort((x, y) => y.value - x.value)
      .slice(0, atoms.length / 2)
      .map(({ i }) => vectors[i]);
  return bonds.map(([a, b]) => occupied.reduce((sum, v) => sum + 2 * v[index.get(a)] * v[index.get(b)], 0));
}
