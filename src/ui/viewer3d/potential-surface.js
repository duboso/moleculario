// Superfície do potencial eletrostático: a malha colorida e a legenda da escala.
import { rgb } from '../colors.js';

/* As cores dos potenciais extremos, negativo e positivo; no zero, branco. São as pontas da paleta RdYlBu da ColorBrewer
   (licença nos créditos). */
export const POTENTIAL_COLORS = { negative: [215, 48, 39], positive: [69, 117, 180] };
export const MESH_SPECULAR = 0.13;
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
  const { negative, positive } = POTENTIAL_COLORS,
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
              const end = value < 0 ? negative : positive,
                f = Math.abs(value),
                cr = Math.round(255 + (end[0] - 255) * f),
                cg = Math.round(255 + (end[1] - 255) * f),
                cb = Math.round(255 + (end[2] - 255) * f);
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

/* A legenda da escala, para a imagem exportada (na tela, ela é um elemento da página). */
export function drawPotentialLegend(V, target) {
  const ctx = target.context,
    dpr = target.dpr || 1,
    W = target.w;
  const width = Math.min(220, W <= 360 ? W - 116 : W - 20),
    height = 76,
    pad = 9,
    x = W - width - 10,
    y = 10;
  if (width < 150) return;
  const right = x + width - pad,
    barX = x + pad,
    barY = y + 42,
    barW = width - pad * 2,
    barH = 12;
  ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
  ctx.beginPath();
  ctx.moveTo(x + 8, y);
  ctx.lineTo(x + width - 8, y);
  ctx.quadraticCurveTo(x + width, y, x + width, y + 8);
  ctx.lineTo(x + width, y + height - 8);
  ctx.quadraticCurveTo(x + width, y + height, x + width - 8, y + height);
  ctx.lineTo(x + 8, y + height);
  ctx.quadraticCurveTo(x, y + height, x, y + height - 8);
  ctx.lineTo(x, y + 8);
  ctx.quadraticCurveTo(x, y, x + 8, y);
  ctx.closePath();
  ctx.fillStyle = 'rgba(18,23,31,.88)';
  ctx.fill();
  ctx.strokeStyle = 'rgba(255,255,255,.13)';
  ctx.lineWidth = 1;
  ctx.stroke();
  ctx.fillStyle = '#f5f7fa';
  ctx.textAlign = 'left';
  ctx.textBaseline = 'alphabetic';
  ctx.font = '600 11px system-ui';
  ctx.fillText('Potencial eletrostático', barX, y + 19);
  ctx.font = '10px system-ui';
  ctx.fillText('(kcal·mol⁻¹·e⁻¹)', barX, y + 33);
  const gradient = ctx.createLinearGradient(barX, 0, barX + barW, 0);
  gradient.addColorStop(0, rgb(POTENTIAL_COLORS.negative));
  gradient.addColorStop(0.5, '#ffffff');
  gradient.addColorStop(1, rgb(POTENTIAL_COLORS.positive));
  ctx.fillStyle = gradient;
  ctx.fillRect(barX, barY, barW, barH);
  ctx.strokeStyle = 'rgba(255,255,255,.35)';
  ctx.strokeRect(barX, barY, barW, barH);
  ctx.font = '10px system-ui';
  ctx.fillStyle = '#f5f7fa';
  ctx.textBaseline = 'alphabetic';
  ctx.textAlign = 'left';
  ctx.fillText('−' + V.potScale, barX, y + 68);
  ctx.textAlign = 'center';
  ctx.fillText('0', barX + barW / 2, y + 68);
  ctx.textAlign = 'right';
  ctx.fillText('+' + V.potScale, right, y + 68);
}
