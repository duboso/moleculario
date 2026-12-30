// Cores dos elementos e utilitários de cor para os desenhos 2D e 3D.
import { EL } from '../modules/elements.js';

/* '#rrggbb' ou a forma curta, '#rgb'. */
export const hexToRgb = h => {
  h = h.replace('#', '');
  if (h.length === 3) h = h.replace(/./g, '$&$&');
  return [0, 2, 4].map(i => parseInt(h.slice(i, i + 2), 16));
};
const ELEMENT_RGB = Object.freeze(
  Object.fromEntries(Object.entries(EL).map(([e, v]) => [e, Object.freeze(hexToRgb(v.c))]))
);
const UNKNOWN_ELEMENT_RGB = Object.freeze(hexToRgb('#ff69b4'));
export const rgb = c => `rgb(${c[0] | 0},${c[1] | 0},${c[2] | 0})`;
const mixc = (a, b, t) => a.map((v, i) => v + (b[i] - v) * t);
export const elRGB = e => ELEMENT_RGB[e] || UNKNOWN_ELEMENT_RGB;
const LITTLE_ENDIAN_PIXELS = new Uint8Array(new Uint32Array([0x01020304]).buffer)[0] === 0x04;
export const rgbaToUint32 = (r, g, b, a = 255) =>
  LITTLE_ENDIAN_PIXELS
    ? ((a << 24) | (b << 16) | (g << 8) | r) >>> 0
    : ((r << 24) | (g << 16) | (b << 8) | a) >>> 0;
// Luminância relativa e contraste entre duas cores (WCAG).
const relativeLuminance = c =>
  c
    .map(v => v / 255)
    .map(v => (v <= 0.03928 ? v / 12.92 : ((v + 0.055) / 1.055) ** 2.4))
    .reduce((sum, v, i) => sum + v * [0.2126, 0.7152, 0.0722][i], 0);
function contrast(a, b) {
  const [dark, light] = [a, b].map(relativeLuminance).sort((x, y) => x - y);
  return (light + 0.05) / (dark + 0.05);
}
/* O fundo dos rótulos em cada modo, a cor para a qual eles tendem até ficarem legíveis e a do carbono, a das ligações. O
   fundo escuro é o mais claro em que há rótulos: o da tabela periódica (--paper, em index.template.html). */
const LABEL_MODES = {
    light: { paper: [255, 255, 255], toward: [0, 0, 0], carbon: '#222' },
    dark: { paper: [30, 36, 45], toward: [255, 255, 255], carbon: '#e6eaee' }
  },
  labelColors = { light: new Map(), dark: new Map() };
/* Rótulo do elemento no 2D: a cor CPK, escurecida (ou, no modo escuro, clareada) só o necessário para chegar ao contraste
   4,5:1 com o fundo (texto comum, WCAG AA). O vermelho do O e o amarelo do S, por exemplo, saem um pouco mais escuros sobre
   o branco. */
export function labelColor(e, mode = 'light') {
  const { paper, toward, carbon } = LABEL_MODES[mode],
    known = labelColors[mode];
  if (e === 'C') return carbon;
  if (!known.has(e)) {
    let c = elRGB(e);
    // rgb() arredonda para baixo, e é a cor arredondada que se lê.
    for (let t = 0; contrast(c.map(Math.floor), paper) < 4.5 && t < 1; t += 0.05)
      c = mixc(elRGB(e), toward, t + 0.05);
    known.set(e, rgb(c));
  }
  return known.get(e);
}
