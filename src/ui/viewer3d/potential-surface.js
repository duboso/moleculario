// Superfície do potencial eletrostático: a malha colorida e a legenda da escala.
import { rgb } from '../colors.js';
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
/* O potencial, em kcal·mol⁻¹·e⁻¹, que recebe a cor do extremo. */
export const potentialRange = V => Math.max(0.01, V.potScale * V.potDielectric);

/* A malha é extraída uma vez, no cálculo do potencial; durante o giro, os triângulos só são transformados e
   rasterizados. */
export function renderPotentialMesh(V, mesh, frame) {
  const { R, surface, shadePixel, rw, rh, sx, sy, dpr, cx, cy, sc, eyeX, Dc } = frame,
    { depth, rayX, rayY } = surface;
  const positions = mesh.positions,
    normals = mesh.normals,
    potentials = mesh.potentials,
    indices = mesh.indices,
    vertexCount = positions.length / 3;
  if (!vertexCount || !indices.length) return;
  let projected = surface.projectedMesh;
  if (surface.projectedMeshSource !== mesh || !projected || projected.length !== vertexCount * 7) {
    projected = new Float32Array(vertexCount * 7);
    surface.projectedMesh = projected;
    surface.projectedMeshSource = mesh;
  }
  for (let i = 0; i < vertexCount; i++) {
    const i3 = i * 3,
      o = i * 7,
      x = positions[i3],
      y = positions[i3 + 1],
      z = positions[i3 + 2];
    const px = R[0][0] * x + R[0][1] * y + R[0][2] * z,
      py = R[1][0] * x + R[1][1] * y + R[1][2] * z,
      pz = R[2][0] * x + R[2][1] * y + R[2][2] * z;
    const nx = R[0][0] * normals[i3] + R[0][1] * normals[i3 + 1] + R[0][2] * normals[i3 + 2],
      ny = R[1][0] * normals[i3] + R[1][1] * normals[i3 + 1] + R[1][2] * normals[i3 + 2],
      nz = R[2][0] * normals[i3] + R[2][1] * normals[i3 + 1] + R[2][2] * normals[i3 + 2];
    const cameraDepth = Math.max(0.08, Dc - pz),
      factor = Dc / cameraDepth;
    projected[o] = (cx + (eyeX + (px - eyeX) * factor) * sc) * dpr * sx;
    projected[o + 1] = (cy - py * sc * factor) * dpr * sy;
    projected[o + 2] = cameraDepth / Dc;
    projected[o + 3] = nx;
    projected[o + 4] = ny;
    projected[o + 5] = nz;
    projected[o + 6] = potentials[i];
  }
  const colors = potentialColors(V),
    lastStep = POTENTIAL_STEPS - 1,
    scale = potentialRange(V),
    edge = (ax, ay, bx, by, x, y) => (x - ax) * (by - ay) - (y - ay) * (bx - ax);
  for (let ti = 0; ti < indices.length; ti += 3) {
    const ia = indices[ti],
      ib = indices[ti + 1],
      ic = indices[ti + 2],
      oa = ia * 7,
      ob = ib * 7,
      oc = ic * 7;
    const ax = projected[oa],
      ay = projected[oa + 1],
      bx = projected[ob],
      by = projected[ob + 1],
      cx0 = projected[oc],
      cy0 = projected[oc + 1];
    const nxFace = projected[oa + 3] + projected[ob + 3] + projected[oc + 3],
      nyFace = projected[oa + 4] + projected[ob + 4] + projected[oc + 4],
      nzFace = projected[oa + 5] + projected[ob + 5] + projected[oc + 5];
    const da = projected[oa + 2],
      db = projected[ob + 2],
      dc = projected[oc + 2];
    const centerX =
      ((ax / (dpr * sx) - cx) * da + (bx / (dpr * sx) - cx) * db + (cx0 / (dpr * sx) - cx) * dc) / (3 * sc) +
      eyeX * (1 - (da + db + dc) / 3);
    const centerY =
      ((cy - ay / (dpr * sy)) * da + (cy - by / (dpr * sy)) * db + (cy - cy0 / (dpr * sy)) * dc) / (3 * sc);
    const centerZ = Dc * (1 - (da + db + dc) / 3);
    if (nxFace * (eyeX - centerX) + nyFace * -centerY + nzFace * (Dc - centerZ) <= 0) continue;
    const area = edge(ax, ay, bx, by, cx0, cy0);
    if (Math.abs(area) < 1e-8) continue;
    const x0 = Math.max(0, Math.floor(Math.min(ax, bx, cx0))),
      x1 = Math.min(rw - 1, Math.ceil(Math.max(ax, bx, cx0)) - 1);
    const y0 = Math.max(0, Math.floor(Math.min(ay, by, cy0))),
      y1 = Math.min(rh - 1, Math.ceil(Math.max(ay, by, cy0)) - 1);
    if (x0 > x1 || y0 > y1) continue;
    const invArea = 1 / area,
      e0dx = cy0 - by,
      e1dx = ay - cy0,
      e2dx = by - ay,
      e0dy = bx - cx0,
      e1dy = cx0 - ax,
      e2dy = ax - bx;
    const px0 = x0 + 0.5,
      py0 = y0 + 0.5;
    let rowE0 = edge(bx, by, cx0, cy0, px0, py0),
      rowE1 = edge(cx0, cy0, ax, ay, px0, py0),
      rowE2 = edge(ax, ay, bx, by, px0, py0);
    for (let py = y0; py <= y1; py++) {
      let e0 = rowE0,
        e1 = rowE1,
        e2 = rowE2;
      const row = py * rw;
      for (let px = x0; px <= x1; px++) {
        const w0 = e0 * invArea,
          w1 = e1 * invArea,
          w2 = e2 * invArea;
        if (w0 >= -1e-6 && w1 >= -1e-6 && w2 >= -1e-6) {
          const invDepth = w0 / projected[oa + 2] + w1 / projected[ob + 2] + w2 / projected[oc + 2];
          if (invDepth > 0) {
            const depthT = 1 / invDepth,
              idx = row + px;
            if (depthT < depth[idx]) {
              const q0 = w0 / projected[oa + 2] / invDepth,
                q1 = w1 / projected[ob + 2] / invDepth,
                q2 = 1 - q0 - q1;
              let nx = projected[oa + 3] * q0 + projected[ob + 3] * q1 + projected[oc + 3] * q2,
                ny = projected[oa + 4] * q0 + projected[ob + 4] * q1 + projected[oc + 4] * q2,
                nz = projected[oa + 5] * q0 + projected[ob + 5] * q1 + projected[oc + 5] * q2;
              const normalLength = Math.sqrt(nx * nx + ny * ny + nz * nz) || 1;
              nx /= normalLength;
              ny /= normalLength;
              nz /= normalLength;
              const value = Math.max(
                -1,
                Math.min(
                  1,
                  (projected[oa + 6] * q0 + projected[ob + 6] * q1 + projected[oc + 6] * q2) / scale
                )
              );
              const place = (value * 0.5 + 0.5) * lastStep,
                step = Math.min(Math.floor(place), lastStep - 1),
                f = place - step,
                from = colors[step],
                to = colors[step + 1],
                cr = Math.round(from[0] + (to[0] - from[0]) * f),
                cg = Math.round(from[1] + (to[1] - from[1]) * f),
                cb = Math.round(from[2] + (to[2] - from[2]) * f);
              const hx = eyeX + rayX[px] * depthT,
                hy = rayY[py] * depthT,
                hz = Dc - Dc * depthT;
              depth[idx] = depthT;
              shadePixel(idx, hx, hy, hz, nx, ny, nz, cr, cg, cb, MESH_SPECULAR);
            }
          }
        }
        e0 += e0dx;
        e1 += e1dx;
        e2 += e2dx;
      }
      rowE0 += e0dy;
      rowE1 += e1dy;
      rowE2 += e2dy;
    }
  }
}

/* A legenda da escala, na imagem exportada: embaixo e no meio, os valores dos extremos dos lados da barra de cores e a unidade
   embaixo dela. Na tela, ela é um elemento da página (#potentialLegend, em index.template.html), com as mesmas medidas. */
const LEGEND = { bottom: 10, barWidth: 140, barHeight: 8, gap: 8, line: 16, halo: 2 },
  LEGEND_COLORS = {
    dark: { text: '#f0f3f5', unit: '#b4bec9' },
    light: { text: '#222', unit: '#5c5c5c' },
    gray: { text: '#111', unit: '#111' }
  };
export function drawPotentialLegend(V, target) {
  const { context: ctx, dpr = 1, w: width, h: height } = target,
    { bottom, barWidth, barHeight, gap, line, halo } = LEGEND,
    { text, unit } = LEGEND_COLORS[V.bg] || LEGEND_COLORS.dark,
    middle = width / 2,
    left = middle - barWidth / 2,
    right = middle + barWidth / 2,
    barMiddle = height - bottom - 1.5 * line;
  ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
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
    ['−' + V.potScale, left - gap, barMiddle, 'right', 12, text],
    ['+' + V.potScale, right + gap, barMiddle, 'left', 12, text],
    ['kcal·mol⁻¹·e⁻¹', middle, barMiddle + line, 'center', 11, unit]
  ]) {
    ctx.font = `${size}px system-ui`;
    ctx.textAlign = align;
    ctx.strokeText(label, x, y);
    ctx.fillStyle = color;
    ctx.fillText(label, x, y);
  }
}
