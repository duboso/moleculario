// A vista de um quadro do visualizador 3D: a molécula girada e a projeção na tela, as mesmas para o desenho pelo processador
// e pela placa de vídeo. A câmera fica em (eyeX, 0, Dc) e olha para −z; eyeX só difere de zero no anáglifo.
import { LONE_PAIR_REACH } from './lone-pairs.js';

/* Cor do fundo em cada modo. */
const BACKGROUNDS = { dark: [20, 24, 31], light: [255, 255, 255], gray: [124, 131, 140] };
export const backgroundOf = V => BACKGROUNDS[V.bg] || BACKGROUNDS.dark;

/* Direção da luz, na vista. */
const TOWARD_LIGHT = [-0.42, -0.52, 0.74];
export const LIGHT = TOWARD_LIGHT.map(x => x / Math.hypot(...TOWARD_LIGHT));
/* Quanto de uma superfície se vê na sombra e quanto a luz soma. */
export const SHADE = { ambient: 0.3, diffuse: 0.7 };

/* Raio que precisa caber na vista: o da molécula ou o da nuvem do potencial, para a qual já se reserva espaço enquanto
   ela é calculada. */
export const viewRadius = V =>
  V.potentialMode && V.potentialData
    ? Math.max(V.rad, V.potentialData.cloud.radius)
    : V.rad + (V.potentialMode ? 1.5 : 0) + (V.showLonePairs && V.style === 'sf' ? LONE_PAIR_REACH : 0);

/* As posições dos olhos: um só ou, no anáglifo, o esquerdo e o direito. */
export function eyesOf(V) {
  if (!V.stereo) return [0];
  const offset = viewRadius(V) * 0.055;
  return [offset, -offset];
}

/* A vista num alvo de w × h px da página. `P`: os átomos girados; `project` leva um ponto à tela; `sc` é quantos px tem 1 Å
   no centro. */
export function createView(V, { w, h }, eyeX = 0) {
  const { R } = V,
    radius = viewRadius(V),
    sc = (Math.min(w, h) / (2 * radius)) * 0.92 * V.zoom,
    Dc = radius * 4,
    cx = w / 2 + V.px,
    cy = h / 2 + V.py,
    P = V.atoms.map(a => ({
      a,
      x: R[0][0] * a.x + R[0][1] * a.y + R[0][2] * a.z,
      y: R[1][0] * a.x + R[1][1] * a.y + R[1][2] * a.z,
      z: R[2][0] * a.x + R[2][1] * a.y + R[2][2] * a.z
    })),
    visible = p => V.showH || p.a.el !== 'H',
    project = p => {
      const den = Math.max(0.08, Dc - p.z),
        f = Dc / den;
      return { x: cx + (eyeX + (p.x - eyeX) * f) * sc, y: cy - p.y * sc * f };
    };
  return { R, P, visible, project, width: w, radius, sc, Dc, cx, cy, eyeX };
}
