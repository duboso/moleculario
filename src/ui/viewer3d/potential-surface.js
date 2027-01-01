// Superfície do potencial eletrostático: a malha colorida e a legenda da escala.
import { rgb } from '../colors.js';
import { forEachMeshPixel } from './mesh-raster.js';
import { paperOf } from './view.js';

/* As cores do potencial, do extremo negativo ao positivo, a intervalos iguais. A escala comum: vermelho, laranja, amarelo,
   verde (no zero), turquesa, azul-claro e azul. A para daltônicos: o mesmo vermelho e o mesmo azul, que clareiam até o
   cinza do zero. */
const RAINBOW = [
    [224, 32, 32],
    [245, 154, 35],
    [245, 230, 60],
    [76, 196, 76],
    [53, 192, 200],
    [47, 140, 224],
    [42, 79, 208]
  ],
  ZERO_GRAY = 216,
  COLOR_BLIND = RAINBOW.map((_, k) => {
    const middle = (RAINBOW.length - 1) / 2,
      distance = Math.abs(k - middle) / middle;
    return RAINBOW.at(k < middle ? 0 : -1).map(x => Math.round(ZERO_GRAY + (x - ZERO_GRAY) * distance));
  });
export const POTENTIAL_STEPS = RAINBOW.length;
export const potentialColors = V => (V.colorBlindMap ? COLOR_BLIND : RAINBOW);
export const potentialGradient = V => `linear-gradient(90deg, ${potentialColors(V).map(rgb).join(', ')})`;
export const MESH_SPECULAR = 0.045;
const KJ_PER_KCAL = 4.184;
/* O potencial, em kcal·mol⁻¹·e⁻¹, que recebe a cor do extremo; `potScale` e a legenda são em kJ·mol⁻¹·e⁻¹. */
export const potentialRange = V => Math.max(0.01, (V.potScale / KJ_PER_KCAL) * V.potDielectric);

export function renderPotentialMesh(V, mesh, frame) {
  const { surface, shadePixel, eyeX, Dc } = frame,
    { depth, rayX, rayY } = surface,
    colors = potentialColors(V),
    lastStep = POTENTIAL_STEPS - 1,
    scale = potentialRange(V);
  forEachMeshPixel(frame, { ...mesh, values: mesh.potentials }, (idx, depthT, nx, ny, nz, potential) => {
    const place = (Math.max(-1, Math.min(1, potential / scale)) * 0.5 + 0.5) * lastStep,
      step = Math.min(Math.floor(place), lastStep - 1),
      f = place - step,
      from = colors[step],
      to = colors[step + 1],
      hx = eyeX + rayX[idx % surface.w] * depthT,
      hy = rayY[(idx / surface.w) | 0] * depthT,
      hz = Dc - Dc * depthT;
    depth[idx] = depthT;
    shadePixel(
      idx,
      hx,
      hy,
      hz,
      nx,
      ny,
      nz,
      Math.round(from[0] + (to[0] - from[0]) * f),
      Math.round(from[1] + (to[1] - from[1]) * f),
      Math.round(from[2] + (to[2] - from[2]) * f),
      MESH_SPECULAR
    );
  });
}

/* A legenda da escala, na imagem exportada: embaixo e no meio, os valores dos extremos dos lados da barra de cores e a unidade
   embaixo dela. Na tela, ela é um elemento da página (#potentialLegend, em index.template.html), com estas medidas, em px. Numa
   imagem de lado menor maior que `side`, todas crescem na mesma proporção, para a legenda se ler também na imagem reduzida. */
const LEGEND = {
    bottom: 10,
    barWidth: 140,
    barHeight: 8,
    gap: 8,
    line: 16,
    halo: 2,
    text: 12,
    unitText: 11,
    side: 440
  },
  LEGEND_COLORS = {
    dark: { text: '#f0f3f5', unit: '#b4bec9' },
    light: { text: '#222', unit: '#5c5c5c' },
    gray: { text: '#111', unit: '#111' }
  };
export function drawPotentialLegend(V, target) {
  const { context: ctx, dpr = 1 } = target,
    { bottom, barWidth, barHeight, gap, line, halo, text: textSize, unitText } = LEGEND,
    scale = Math.max(1, Math.min(target.w, target.h) / LEGEND.side),
    // Daqui em diante, tudo é medido na escala da legenda.
    width = target.w / scale,
    height = target.h / scale,
    { text, unit } = LEGEND_COLORS[V.bg] || LEGEND_COLORS.dark,
    middle = width / 2,
    left = middle - barWidth / 2,
    right = middle + barWidth / 2,
    barMiddle = height - bottom - 1.5 * line;
  ctx.setTransform(dpr * scale, 0, 0, dpr * scale, 0, 0);
  const gradient = ctx.createLinearGradient(left, 0, right, 0);
  potentialColors(V).forEach((color, k) => gradient.addColorStop(k / (POTENTIAL_STEPS - 1), rgb(color)));
  // O contorno da cor do fundo separa a barra e as letras da molécula, se ela passar por trás.
  ctx.lineJoin = 'round';
  ctx.strokeStyle = rgb(paperOf(V));
  ctx.lineWidth = 2 * halo;
  ctx.fillStyle = gradient;
  ctx.beginPath();
  ctx.roundRect(left, barMiddle - barHeight / 2, barWidth, barHeight, barHeight / 2);
  ctx.stroke();
  ctx.fill();
  ctx.lineWidth = halo;
  ctx.textBaseline = 'middle';
  for (const [label, x, y, align, size, color] of [
    ['−' + V.potScale, left - gap, barMiddle, 'right', textSize, text],
    ['+' + V.potScale, right + gap, barMiddle, 'left', textSize, text],
    ['kJ·mol⁻¹·e⁻¹', middle, barMiddle + line, 'center', unitText, unit]
  ]) {
    ctx.font = `${size}px system-ui`;
    ctx.textAlign = align;
    ctx.strokeText(label, x, y);
    ctx.fillStyle = color;
    ctx.fillText(label, x, y);
  }
}
