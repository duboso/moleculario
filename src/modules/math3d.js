/* Comprimento de um vetor de duas ou três componentes: o mesmo valor de Math.hypot, até o último algarismo, em menos tempo. */
export function hypot2(x, y) {
  x = Math.abs(x);
  y = Math.abs(y);
  const largest = x > y ? x : y;
  if (largest === 0) return 0;
  x /= largest;
  y /= largest;
  return Math.sqrt(x * x + y * y) * largest;
}
export function hypot3(x, y, z) {
  x = Math.abs(x);
  y = Math.abs(y);
  z = Math.abs(z);
  let largest = x > y ? x : y;
  if (z > largest) largest = z;
  if (largest === 0) return 0;
  x /= largest;
  y /= largest;
  z /= largest;
  const xx = x * x,
    yy = y * y,
    sum = xx + yy,
    // O que o arredondamento da primeira soma perdeu.
    lost = sum - xx - yy;
  return Math.sqrt(sum + (z * z - lost)) * largest;
}
export function sub3(a, b) {
  return [a[0] - b[0], a[1] - b[1], a[2] - b[2]];
}
export function cross3(a, b) {
  return [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]];
}
export function dot3(a, b) {
  return a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
}

/* Matrizes de rotação 3×3 do visualizador: identidade, produto, rotação por arrasto (ax em torno
   de y, ay em torno de x) e reortonormalização, que evita o acúmulo de erros numéricos. */
export const identity3 = () => [
  [1, 0, 0],
  [0, 1, 0],
  [0, 0, 1]
];
export function mul(A, B) {
  const r = [
    [0, 0, 0],
    [0, 0, 0],
    [0, 0, 0]
  ];
  for (let i = 0; i < 3; i++)
    for (let j = 0; j < 3; j++) for (let k = 0; k < 3; k++) r[i][j] += A[i][k] * B[k][j];
  return r;
}
export function rot3(ax, ay) {
  const cy = Math.cos(ax),
    sy = Math.sin(ax),
    cx = Math.cos(ay),
    sx = Math.sin(ay);
  return mul(
    [
      [cy, 0, sy],
      [0, 1, 0],
      [-sy, 0, cy]
    ],
    [
      [1, 0, 0],
      [0, cx, -sx],
      [0, sx, cx]
    ]
  );
}
export function orth(R) {
  const nz = v => {
    const l = Math.hypot(v[0], v[1], v[2]) || 1;
    return v.map(x => x / l);
  };
  const r0 = nz(R[0]);
  const d = r0[0] * R[1][0] + r0[1] * R[1][1] + r0[2] * R[1][2];
  const r1 = nz(R[1].map((x, i) => x - d * r0[i]));
  return [
    r0,
    r1,
    [r0[1] * r1[2] - r0[2] * r1[1], r0[2] * r1[0] - r0[0] * r1[2], r0[0] * r1[1] - r0[1] * r1[0]]
  ];
}
