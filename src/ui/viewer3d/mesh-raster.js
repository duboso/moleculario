// As malhas de triângulos pelo processador: a superfície do potencial e a nuvem das ligações.

/* Chama `paint(índice, profundidade, nx, ny, nz, valor, outro)` em cada pixel dos triângulos voltados para o olho que não está atrás do
   que já há em `depth`, o z-buffer, com a normal unitária, o `values` da malha nesse ponto e, se houver, o `others`. A malha é extraída uma
   vez; durante o giro, os triângulos só são transformados e rasterizados. */
export function forEachMeshPixel(
  frame,
  { positions, normals, values, others = null, indices },
  paint,
  depth = frame.surface.depth
) {
  const { R, surface, rw, rh, sx, sy, dpr, cx, cy, sc, eyeX, Dc } = frame,
    vertexCount = positions.length / 3;
  if (!vertexCount || !indices.length) return;
  if (surface.projectedMesh?.length !== vertexCount * 8)
    surface.projectedMesh = new Float32Array(vertexCount * 8);
  const projected = surface.projectedMesh;
  for (let i = 0; i < vertexCount; i++) {
    const i3 = i * 3,
      o = i * 8,
      x = positions[i3],
      y = positions[i3 + 1],
      z = positions[i3 + 2],
      px = R[0][0] * x + R[0][1] * y + R[0][2] * z,
      py = R[1][0] * x + R[1][1] * y + R[1][2] * z,
      pz = R[2][0] * x + R[2][1] * y + R[2][2] * z,
      cameraDepth = Math.max(0.08, Dc - pz),
      factor = Dc / cameraDepth;
    projected[o] = (cx + (eyeX + (px - eyeX) * factor) * sc) * dpr * sx;
    projected[o + 1] = (cy - py * sc * factor) * dpr * sy;
    projected[o + 2] = cameraDepth / Dc;
    for (let axis = 0; axis < 3; axis++)
      projected[o + 3 + axis] =
        R[axis][0] * normals[i3] + R[axis][1] * normals[i3 + 1] + R[axis][2] * normals[i3 + 2];
    projected[o + 6] = values[i];
    projected[o + 7] = others ? others[i] : 0;
  }
  const edge = (ax, ay, bx, by, x, y) => (x - ax) * (by - ay) - (y - ay) * (bx - ax);
  for (let ti = 0; ti < indices.length; ti += 3) {
    const oa = indices[ti] * 8,
      ob = indices[ti + 1] * 8,
      oc = indices[ti + 2] * 8,
      ax = projected[oa],
      ay = projected[oa + 1],
      bx = projected[ob],
      by = projected[ob + 1],
      cx0 = projected[oc],
      cy0 = projected[oc + 1],
      // Vistos do olho, os vértices de um triângulo voltado para ele giram no sentido anti-horário; na tela, y vai para baixo.
      area = edge(ax, ay, bx, by, cx0, cy0);
    if (area < 1e-8) continue;
    const x0 = Math.max(0, Math.floor(Math.min(ax, bx, cx0))),
      x1 = Math.min(rw - 1, Math.ceil(Math.max(ax, bx, cx0)) - 1),
      y0 = Math.max(0, Math.floor(Math.min(ay, by, cy0))),
      y1 = Math.min(rh - 1, Math.ceil(Math.max(ay, by, cy0)) - 1);
    if (x0 > x1 || y0 > y1) continue;
    const invArea = 1 / area,
      inverseA = 1 / projected[oa + 2],
      inverseB = 1 / projected[ob + 2],
      inverseC = 1 / projected[oc + 2],
      e0dx = cy0 - by,
      e1dx = ay - cy0,
      e2dx = by - ay,
      e0dy = bx - cx0,
      e1dy = cx0 - ax,
      e2dy = ax - bx;
    let rowE0 = edge(bx, by, cx0, cy0, x0 + 0.5, y0 + 0.5),
      rowE1 = edge(cx0, cy0, ax, ay, x0 + 0.5, y0 + 0.5),
      rowE2 = edge(ax, ay, bx, by, x0 + 0.5, y0 + 0.5);
    for (let py = y0; py <= y1; py++) {
      let e0 = rowE0,
        e1 = rowE1,
        e2 = rowE2;
      for (let px = x0; px <= x1; px++) {
        const w0 = e0 * invArea,
          w1 = e1 * invArea,
          w2 = e2 * invArea;
        if (w0 >= -1e-6 && w1 >= -1e-6 && w2 >= -1e-6) {
          const invDepth = w0 * inverseA + w1 * inverseB + w2 * inverseC,
            depthT = 1 / invDepth,
            idx = py * rw + px;
          if (invDepth > 0 && depthT < depth[idx]) {
            const q0 = w0 * inverseA * depthT,
              q1 = w1 * inverseB * depthT,
              q2 = 1 - q0 - q1,
              nx = projected[oa + 3] * q0 + projected[ob + 3] * q1 + projected[oc + 3] * q2,
              ny = projected[oa + 4] * q0 + projected[ob + 4] * q1 + projected[oc + 4] * q2,
              nz = projected[oa + 5] * q0 + projected[ob + 5] * q1 + projected[oc + 5] * q2,
              shrink = 1 / (Math.sqrt(nx * nx + ny * ny + nz * nz) || 1);
            paint(
              idx,
              depthT,
              nx * shrink,
              ny * shrink,
              nz * shrink,
              projected[oa + 6] * q0 + projected[ob + 6] * q1 + projected[oc + 6] * q2,
              projected[oa + 7] * q0 + projected[ob + 7] * q1 + projected[oc + 7] * q2
            );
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
