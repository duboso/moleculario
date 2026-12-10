// Alinhamento ao desenho 2D: a geometria 3D é girada para um referencial fixo,
// definido pelo desenho de partida (sem profundidade), para que a vista padrão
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

// Centro dos n0 primeiros átomos (os do desenho).
function centerOf(pos, n0) {
  const center = [0, 0, 0];
  for (let i = 0; i < n0; i++) {
    center[0] += pos[3 * i];
    center[1] += pos[3 * i + 1];
    center[2] += pos[3 * i + 2];
  }
  for (let k = 0; k < 3; k++) center[k] /= n0;
  return center;
}

// Função que leva coordenadas (N átomos) ao referencial do desenho de partida P0: o
// átomo do desenho mais distante do centro define o primeiro eixo, e o que forma com
// ele a maior área, no sentido anti-horário, o segundo.
export function createAlignment(P0, n0, N) {
  const anchorP = new Float64Array(P0);
  for (let i = 0; i < n0; i++) anchorP[3 * i + 2] = 0;
  const anchorCenter = centerOf(anchorP, n0);
  let anchorI = 0,
    anchorD = -1;
  for (let i = 0; i < n0; i++) {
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
  for (let i = 0; i < n0; i++)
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
    const center = centerOf(pos, n0),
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
