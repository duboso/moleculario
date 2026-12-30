// Dipolos das ligações no 3D: uma seta sobre cada ligação polar, com a cauda cruzada no átomo positivo e a ponta para o
// mais eletronegativo; quanto maior a diferença de eletronegatividade, mais longa.
import { EL } from '../../modules/elements.js';

const COLOR = '#ffcf3f',
  OUTLINE = 'rgba(8,12,18,.8)',
  // Diferença de eletronegatividade a partir da qual a ligação é tratada como polar.
  SMALLEST_DIFFERENCE = 0.05;
const unit = v => {
  const length = Math.hypot(...v) || 1;
  return v.map(x => x / length);
};
const shifted = (p, v, by) => ({ x: p.x + v[0] * by, y: p.y + v[1] * by, z: p.z + v[2] * by });
const between = (from, to) => [to.x - from.x, to.y - from.y, to.z - from.z];

export function drawBondDipoles(V, ctx, view, dpr) {
  const { P, project, visible, sc } = view;
  ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
  ctx.lineCap = ctx.lineJoin = 'round';
  for (const { a, b } of V.bonds) {
    if (!P[a] || !P[b] || !visible(P[a]) || !visible(P[b])) continue;
    const enA = EL[P[a].a.el]?.en,
      enB = EL[P[b].a.el]?.en,
      difference = Math.abs(enA - enB);
    if (!(difference >= SMALLEST_DIFFERENCE)) continue;
    const [positive, negative] = enA < enB ? [P[a], P[b]] : [P[b], P[a]],
      bond = between(positive, negative),
      bondLength = Math.hypot(...bond),
      axis = unit(bond);
    const length = Math.min(bondLength * 0.95, 0.55 + 0.5 * difference),
      middle = shifted(positive, axis, bondLength / 2);
    drawArrow(
      ctx,
      project(shifted(middle, axis, -length / 2)),
      project(shifted(middle, axis, length / 2)),
      Math.max(2.2, sc * 0.045)
    );
  }
}

/* A seta de `tail` a `tip`, com a cruz na cauda e um contorno escuro. */
function drawArrow(ctx, tail, tip, width) {
  const dx = tip.x - tail.x,
    dy = tip.y - tail.y,
    length = Math.hypot(dx, dy);
  // Vista de ponta, não há direção para mostrar.
  if (length < 9) return;
  const ux = dx / length,
    uy = dy / length,
    head = Math.min(length * 0.5, width * 4.2),
    half = head * 0.45,
    cross = width * 2.1,
    [qx, qy] = [tail.x + ux * width * 2.6, tail.y + uy * width * 2.6];
  for (const [color, outline] of [
    [OUTLINE, 3.5],
    [COLOR, 0]
  ]) {
    ctx.strokeStyle = ctx.fillStyle = color;
    ctx.lineWidth = width + outline;
    ctx.beginPath();
    ctx.moveTo(tail.x, tail.y);
    ctx.lineTo(tip.x - ux * head * 0.8, tip.y - uy * head * 0.8);
    ctx.moveTo(qx - uy * cross, qy + ux * cross);
    ctx.lineTo(qx + uy * cross, qy - ux * cross);
    ctx.stroke();
    ctx.beginPath();
    ctx.moveTo(tip.x, tip.y);
    ctx.lineTo(tip.x - ux * head - uy * half, tip.y - uy * head + ux * half);
    ctx.lineTo(tip.x - ux * head + uy * half, tip.y - uy * head - ux * half);
    ctx.closePath();
    ctx.fill();
    if (outline) {
      ctx.lineWidth = outline;
      ctx.stroke();
    }
  }
}
