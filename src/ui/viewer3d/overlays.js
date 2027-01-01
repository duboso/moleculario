// O que se desenha por cima da imagem 3D: ângulos de ligação, vetores de dipolo, símbolos dos átomos e nome da geometria. `view` é a
// vista do quadro (view.js), com as fatias dos ângulos em `angles`.
import { isPlaceholder, symbolText } from '../../modules/elements.js';
import { drawAngleLabels } from './bond-angles.js';
import { drawBondDipoles } from './bond-dipoles.js';

export function drawOverlays(V, ctx, view, dpr) {
  if (V.showDipoles) drawBondDipoles(V, ctx, view, dpr);
  if (V.showBondAngles) drawAngleLabels(ctx, view, view.angles, V.bg, dpr);
  drawAtomSymbols(ctx, view, dpr, V.labels);
  if (V.showShapeName && V.shape) drawShapeName(V, ctx, view, dpr);
}

/* Nome da forma e a sua notação (AX₄E), acima da molécula: embaixo ficam os botões do visualizador. Com o
   mapa de potencial, os dois vão para baixo do texto do alto. */
function drawShapeName(
  { shape: { name, notation }, bg: background, potentialMode, topNoteBottom },
  ctx,
  { width },
  dpr
) {
  const size = Math.max(15, Math.min(24, width * 0.045)),
    title = name[0].toUpperCase() + name.slice(1),
    titleFont = `bold ${size}px system-ui`,
    x = width / 2;
  ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
  const y = potentialMode && topNoteBottom ? topNoteBottom + size : size * 1.6;
  ctx.textAlign = 'center';
  ctx.textBaseline = 'middle';
  ctx.lineJoin = 'round';
  ctx.lineWidth = 4;
  ctx.strokeStyle = background === 'light' ? 'rgba(255,255,255,.92)' : 'rgba(0,0,0,.72)';
  ctx.fillStyle = background === 'light' ? '#1b2430' : '#fff';
  for (const [text, font, line] of [
    [title, titleFont, 0],
    [notation, `${Math.round(size * 0.72)}px system-ui`, size * 1.05]
  ]) {
    ctx.font = font;
    ctx.strokeText(text, x, y + line);
    ctx.fillText(text, x, y + line);
  }
}

/* Sem os rótulos, só os dos grupos quaisquer, que as esferas não identificam. */
function drawAtomSymbols(ctx, { P, project, visible, sc }, dpr, all) {
  ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
  ctx.font = `bold ${Math.max(10, Math.min(18, sc * 0.45))}px system-ui`;
  ctx.textAlign = 'center';
  ctx.textBaseline = 'middle';
  ctx.lineWidth = 3;
  ctx.strokeStyle = 'rgba(0,0,0,.7)';
  ctx.fillStyle = '#fff';
  for (const p of P) {
    if (!visible(p) || !(all || isPlaceholder(p.a.el))) continue;
    const q = project(p);
    ctx.strokeText(symbolText(p.a.el), q.x, q.y);
    ctx.fillText(symbolText(p.a.el), q.x, q.y);
  }
}
