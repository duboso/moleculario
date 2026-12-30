// Alinhamento ao desenho 2D: a geometria 3D é girada para um referencial fixo,
// definido pelo desenho de partida (sem profundidade, salvo numa gaiola em perspectiva), para que a vista padrão
// mostre a molécula como no editor e as cunhas continuem indicando o mesmo lado.
import { cross3, dot3 } from '../math3d.js';

const normalize = v => {
  const d = Math.hypot(v[0], v[1], v[2]) || 1;
  return v.map(x => x / d);
};

// Referencial ortonormal a partir do centro, do átomo `u` e do átomo `v` (só a parte
// perpendicular a u conta).
function makeFrame(pos, center, anchorI, anchorJ) {
  const u = normalize([
    pos[3 * anchorI] - center[0],
    pos[3 * anchorI + 1] - center[1],
    pos[3 * anchorI + 2] - center[2]
  ]);
  let v =
    anchorJ >= 0
      ? [pos[3 * anchorJ] - center[0], pos[3 * anchorJ + 1] - center[1], pos[3 * anchorJ + 2] - center[2]]
      : [0, 0, 0];
  const proj = dot3(v, u);
  v = [v[0] - proj * u[0], v[1] - proj * u[1], v[2] - proj * u[2]];
  if (Math.hypot(...v) < 1e-8) {
    let h = [-u[1], u[0], 0];
    if (Math.hypot(...h) < 1e-8) h = [0, 1, 0];
    const d = dot3(h, u);
    v = [h[0] - d * u[0], h[1] - d * u[1], h[2] - d * u[2]];
  }
  v = normalize(v);
  const w = normalize(cross3(u, v));
  v = normalize(cross3(w, u));
  return [u, v, w];
}

// Centro dos átomos `members`.
function centerOf(pos, members) {
  const center = [0, 0, 0];
  for (const i of members) {
    center[0] += pos[3 * i];
    center[1] += pos[3 * i + 1];
    center[2] += pos[3 * i + 2];
  }
  for (let k = 0; k < 3; k++) center[k] /= members.length;
  return center;
}

// Matriz do giro que melhor sobrepõe `from` a `to` (listas de vetores a partir dos seus centros), por mínimos quadrados: o
// quatérnio é o autovetor de maior autovalor da matriz de Horn, que elevada ao quadrado várias vezes só conserva ele.
function bestRotation(from, to) {
  const s = [0, 1, 2].map(r => [0, 1, 2].map(c => from.reduce((sum, v, i) => sum + v[r] * to[i][c], 0))),
    [[xx, xy, xz], [yx, yy, yz], [zx, zy, zz]] = s;
  let m = [
    [xx + yy + zz, yz - zy, zx - xz, xy - yx],
    [yz - zy, xx - yy - zz, xy + yx, zx + xz],
    [zx - xz, xy + yx, yy - xx - zz, yz + zy],
    [xy - yx, zx + xz, yz + zy, zz - xx - yy]
  ];
  // Somada a norma à diagonal, nenhum autovalor é negativo.
  const norm = Math.hypot(...m.flat()) || 1;
  m = m.map((row, r) => row.map((x, c) => x / norm + (r === c ? 1 : 0)));
  for (let k = 0; k < 30; k++) {
    const squared = m.map(row => m.map((_, c) => row.reduce((sum, x, j) => sum + x * m[j][c], 0))),
      size = Math.hypot(...squared.flat());
    m = squared.map(row => row.map(x => x / size));
  }
  const column = m.reduce((best, row) => (Math.hypot(...row) > Math.hypot(...best) ? row : best)),
    length = Math.hypot(...column),
    [w, x, y, z] = column.map(value => value / length);
  return [
    [1 - 2 * (y * y + z * z), 2 * (x * y - w * z), 2 * (x * z + w * y)],
    [2 * (x * y + w * z), 1 - 2 * (x * x + z * z), 2 * (y * z - w * x)],
    [2 * (x * z - w * y), 2 * (y * z + w * x), 1 - 2 * (x * x + y * y)]
  ];
}

// Sobreposição por mínimos quadrados aos átomos `members` do desenho.
function superposition(anchorP, members, N) {
  const anchorCenter = centerOf(anchorP, members),
    from = (pos, center, i) => [0, 1, 2].map(k => pos[3 * i + k] - center[k]),
    drawn = members.map(i => from(anchorP, anchorCenter, i));
  return pos => {
    const center = centerOf(pos, members),
      rotation = bestRotation(
        members.map(i => from(pos, center, i)),
        drawn
      ),
      out = new Float64Array(pos.length);
    for (let i = 0; i < N; i++) {
      const v = from(pos, center, i);
      for (let k = 0; k < 3; k++) out[3 * i + k] = anchorCenter[k] + dot3(rotation[k], v);
    }
    return out;
  };
}

// Função que leva coordenadas (N átomos) ao referencial do desenho de partida P0: o
// átomo do desenho mais distante do centro define o primeiro eixo, e o que forma com
// ele a maior área, no sentido anti-horário, o segundo. `hasDepth`: por átomo do desenho, se
// a sua profundidade é a do desenho; se há algum assim, a molécula é sobreposta a esses
// átomos, que são de sistemas de anéis e não de cadeias que giram.
export function createAlignment(P0, n0, N, hasDepth = []) {
  const anchorP = new Float64Array(P0);
  for (let i = 0; i < n0; i++) if (!hasDepth[i]) anchorP[3 * i + 2] = 0;
  const members = Array.from({ length: n0 }, (_, i) => i),
    deep = members.filter(i => hasDepth[i]);
  if (deep.length > 2) return superposition(anchorP, deep, N);
  const anchorCenter = centerOf(anchorP, members);
  let anchorI = 0,
    anchorD = -1;
  for (const i of members) {
    const d = Math.hypot(
      anchorP[3 * i] - anchorCenter[0],
      anchorP[3 * i + 1] - anchorCenter[1],
      anchorP[3 * i + 2] - anchorCenter[2]
    );
    if (d > anchorD) {
      anchorD = d;
      anchorI = i;
    }
  }
  let anchorJ = -1,
    anchorArea = 0;
  const refU = normalize([
    anchorP[3 * anchorI] - anchorCenter[0],
    anchorP[3 * anchorI + 1] - anchorCenter[1],
    anchorP[3 * anchorI + 2] - anchorCenter[2]
  ]);
  for (const i of members)
    if (i !== anchorI) {
      const v = [
          anchorP[3 * i] - anchorCenter[0],
          anchorP[3 * i + 1] - anchorCenter[1],
          anchorP[3 * i + 2] - anchorCenter[2]
        ],
        proj = dot3(v, refU),
        perp = [v[0] - proj * refU[0], v[1] - proj * refU[1], v[2] - proj * refU[2]],
        area = Math.hypot(...perp);
      if (cross3(refU, perp)[2] > 1e-8 && area > anchorArea) {
        anchorArea = area;
        anchorJ = i;
      }
    }
  const anchorAxes = makeFrame(anchorP, anchorCenter, anchorI, anchorJ);
  return pos => {
    if (n0 < 2 || anchorD < 1e-8) return new Float64Array(pos);
    const center = centerOf(pos, members),
      axes = makeFrame(pos, center, anchorI, anchorJ),
      out = new Float64Array(pos.length);
    for (let i = 0; i < N; i++) {
      const v = [pos[3 * i] - center[0], pos[3 * i + 1] - center[1], pos[3 * i + 2] - center[2]],
        c = [dot3(v, axes[0]), dot3(v, axes[1]), dot3(v, axes[2])];
      for (let k = 0; k < 3; k++)
        out[3 * i + k] =
          anchorCenter[k] + c[0] * anchorAxes[0][k] + c[1] * anchorAxes[1][k] + c[2] * anchorAxes[2][k];
    }
    return out;
  };
}
