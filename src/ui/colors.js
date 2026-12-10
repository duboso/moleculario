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
export function labelColor(e) {
  if (e === 'C') return '#222';
  const c = elRGB(e);
  const l = (0.299 * c[0] + 0.587 * c[1] + 0.114 * c[2]) / 255;
  return rgb(l > 0.6 ? mixc(c, [0, 0, 0], 0.55) : c);
}
