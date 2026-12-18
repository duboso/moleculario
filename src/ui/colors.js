// Cores dos elementos e utilitários de cor para os desenhos 2D e 3D.
import { EL } from '../modules/constants.js';

export const hexToRgb = h => {
  h = h.replace('#', '');
  return [0, 2, 4].map(i => parseInt(h.slice(i, i + 2), 16));
};
export const ELEMENT_RGB = Object.freeze(
  Object.fromEntries(Object.entries(EL).map(([e, v]) => [e, Object.freeze(hexToRgb(v.c))]))
);
const UNKNOWN_ELEMENT_RGB = Object.freeze(hexToRgb('#ff69b4'));
export const rgb = c => `rgb(${c[0] | 0},${c[1] | 0},${c[2] | 0})`;
export const mixc = (a, b, t) => a.map((v, i) => v + (b[i] - v) * t);
export const elRGB = e => ELEMENT_RGB[e] || UNKNOWN_ELEMENT_RGB;
const LITTLE_ENDIAN_PIXELS = new Uint8Array(new Uint32Array([0x01020304]).buffer)[0] === 0x04;
export const rgbaToUint32 = (r, g, b, a = 255) =>
  LITTLE_ENDIAN_PIXELS
    ? ((a << 24) | (b << 16) | (g << 8) | r) >>> 0
    : ((r << 24) | (g << 16) | (b << 8) | a) >>> 0;
// Contraste WCAG de uma cor contra o branco do canvas.
const relativeLuminance = c =>
  c
    .map(v => v / 255)
    .map(v => (v <= 0.03928 ? v / 12.92 : ((v + 0.055) / 1.055) ** 2.4))
    .reduce((sum, v, i) => sum + v * [0.2126, 0.7152, 0.0722][i], 0);
const contrastOnWhite = c => 1.05 / (relativeLuminance(c) + 0.05);
// Rótulo do elemento no 2D: a cor CPK, escurecida só o necessário para chegar ao contraste 4,5:1 sobre o branco
// (texto comum, WCAG AA). O vermelho do O e o amarelo do S, por exemplo, saem um pouco mais escuros.
const labelColors = new Map();
export function labelColor(e) {
  if (e === 'C') return '#222';
  if (!labelColors.has(e)) {
    let c = elRGB(e);
    for (let t = 0; contrastOnWhite(c) < 4.5 && t < 1; t += 0.05) c = mixc(elRGB(e), [0, 0, 0], t + 0.05);
    labelColors.set(e, rgb(c));
  }
  return labelColors.get(e);
}
