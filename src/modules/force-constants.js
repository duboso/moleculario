// Rigidez das ligações, dos ângulos e das torções nas vibrações: metade da constante de força, em kcal/mol por Å² ou por rad².
// As das ligações e a maioria das dos ângulos são do campo de força aberto OpenFF Sage 2.2.1 (CC BY 4.0; nos créditos do app),
// arredondadas e reunidas por par de elementos. As de Si, B, Ge, As e Se são de cálculos quânticos próprios.

// Para cada par, em ordem alfabética, [comprimento em Å, rigidez], do mais longo ao mais curto. Uma ligação mais curta é mais
// rígida: entre dois pontos, a rigidez varia em progressão geométrica. Assim, ligações iguais no 3D têm a mesma rigidez, seja
// qual for a forma de ressonância desenhada.
const STRETCH = {
  'C-H': [
    [1.094, 358],
    [1.086, 386],
    [1.071, 466]
  ],
  'H-N': [[1.019, 481]],
  'H-O': [[0.975, 538]],
  'H-P': [[1.409, 250]],
  'H-S': [[1.349, 294]],
  'C-C': [
    [1.534, 215],
    [1.468, 267],
    [1.401, 377],
    [1.373, 452],
    [1.214, 1162]
  ],
  'C-N': [
    [1.477, 226],
    [1.39, 329],
    [1.339, 387],
    [1.309, 505],
    [1.166, 1330]
  ],
  'C-O': [
    [1.436, 227],
    [1.363, 294],
    [1.26, 591],
    [1.225, 762]
  ],
  'C-S': [
    [1.837, 144],
    [1.757, 177],
    [1.671, 285],
    [1.589, 432]
  ],
  'C-P': [[1.827, 174]],
  'C-F': [[1.359, 288]],
  'C-Cl': [
    [1.802, 122],
    [1.749, 183]
  ],
  'Br-C': [
    [1.975, 103],
    [1.912, 151]
  ],
  'C-I': [[2.166, 148]],
  'N-N': [
    [1.413, 287],
    [1.337, 330],
    [1.281, 516],
    [1.144, 1237],
    [1.111, 1618]
  ],
  'N-O': [
    [1.412, 221],
    [1.238, 590]
  ],
  'O-O': [[1.455, 214]],
  'N-S': [
    [1.72, 93],
    [1.642, 240],
    [1.521, 496]
  ],
  'O-S': [
    [1.659, 199],
    [1.47, 608]
  ],
  'S-S': [[2.098, 137]],
  'N-P': [
    [1.662, 272],
    [1.592, 367]
  ],
  'O-P': [
    [1.628, 261],
    [1.485, 655]
  ],
  'P-S': [
    [2.137, 122],
    [1.934, 271]
  ],
  'F-N': [[1.458, 227]],
  'Cl-N': [[1.789, 147]],
  'F-P': [[1.64, 440]],
  'Cl-P': [[2.059, 142]],
  'F-S': [[1.6, 375]],
  'Cl-S': [[2.141, 88]],
  'C-Si': [[1.888, 167]],
  'H-Si': [[1.485, 200]],
  'O-Si': [[1.667, 305]],
  'N-Si': [[1.738, 264]],
  'F-Si': [[1.615, 372]],
  'Cl-Si': [[2.078, 174]],
  'B-C': [[1.562, 243]],
  'B-H': [[1.198, 258]],
  'B-F': [[1.318, 457]],
  'B-N': [[1.393, 456]],
  'B-O': [[1.373, 372]],
  'C-Ge': [[1.968, 147]],
  'Ge-H': [[1.547, 177]],
  'As-C': [[1.998, 124]],
  'As-H': [[1.534, 196]],
  'C-Se': [
    [1.979, 127],
    [1.758, 360]
  ],
  'H-Se': [[1.481, 243]]
};
// Os outros pares, com e sem hidrogênio.
const OTHER_STRETCH = { hydrogen: 200, heavy: 150 };

export function stretchConstant(a, b, length) {
  const points = STRETCH[[a, b].sort().join('-')];
  if (!points) return a === 'H' || b === 'H' ? OTHER_STRETCH.hydrogen : OTHER_STRETCH.heavy;
  const next = points.findIndex(([r]) => length >= r);
  if (next === 0) return points[0][1];
  if (next < 0) return points.at(-1)[1];
  const [[r1, k1], [r2, k2]] = [points[next - 1], points[next]],
    share = (r1 - length) / (r1 - r2);
  return k1 * (k2 / k1) ** share;
}

// Ângulo: `hydrogens` conta os H nas pontas.
const BEND = {
  linear: 50,
  planar: [84, 33, 22],
  C: [67, 46, 37],
  N: [79, 54, 40],
  O: [120, 57, 50],
  S: [120, 85, 60],
  P: [90, 50, 35],
  B: [84, 33, 22]
};
export function bendConstant(center, isPlanar, hydrogens) {
  if (isPlanar && center === 'C') return BEND.planar[hydrogens];
  return (BEND[center] ?? BEND.P)[hydrogens];
}
export const LINEAR_BEND = BEND.linear;

// Saída do átomo central do plano dos seus três ligantes, e torção em torno de uma ligação: a soma sobre todos os diedros dela.
export const OUT_OF_PLANE = 12;
export const TWIST = { double: 40, conjugated: 15, single: 8, cumulene: 15 };
