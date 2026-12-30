// Planos de simetria: o retângulo de cada um e o desenho, translúcido, sobre a molécula já desenhada no z-buffer.
import { cross3, dot3 } from '../../modules/math3d.js';

/* Um plano de simetria finito, como retângulo que cobre a molécula, em coordenadas dela: centro, normal, eixos u e v no plano e
   limites ao longo deles. */
export function symmetryPlane(atoms, center, n) {
  const rel = atoms.map(a => [a.x - center[0], a.y - center[1], a.z - center[2]]);
  // Primeiro eixo do retângulo: a direção, no plano, do átomo mais afastado da normal.
  let u = null,
    best = -1;
  for (const p of rel) {
    const along = dot3(p, n),
      inPlane = [p[0] - along * n[0], p[1] - along * n[1], p[2] - along * n[2]],
      size = Math.hypot(...inPlane);
    if (size > best) {
      best = size;
      u = inPlane;
    }
  }
  if (best < 1e-6) u = Math.abs(n[0]) < 0.9 ? cross3(n, [1, 0, 0]) : cross3(n, [0, 1, 0]);
  const ul = Math.hypot(...u);
  u = u.map(x => x / ul);
  const v = cross3(n, u);
  const pad = 0.9;
  let u0 = -pad,
    u1 = pad,
    v0 = -pad,
    v1 = pad;
  for (const p of rel) {
    const pu = dot3(p, u),
      pv = dot3(p, v);
    u0 = Math.min(u0, pu - pad);
    u1 = Math.max(u1, pu + pad);
    v0 = Math.min(v0, pv - pad);
    v1 = Math.max(v1, pv + pad);
  }
  return { center, n, u, v, u0, u1, v0, v1 };
}

/* A cor dos planos e a opacidade do miolo e do contorno, que tem PLANE_EDGE px da página. */
export const PLANE_EDGE = 1.4;
export const planeLook = V =>
  V.bg === 'light'
    ? { tint: [36, 124, 104], fill: 0.13, edge: 0.7 }
    : { tint: [126, 224, 192], fill: 0.15, edge: 0.75 };

/* Os planos na vista: um ponto `c`, a normal `n`, os quatro cantos, no espaço (`corners`) e na tela (`screen`), e os lados:
   d = ax·x + ay·y + a0 é a distância de um ponto da tela a cada um, positiva por dentro. A tela é medida em px da página
   vezes toX e toY. Um plano visto de perfil não aparece. */
export function projectedPlanes(V, { R, project }, toX = 1, toY = 1) {
  const turn = v => [
    R[0][0] * v[0] + R[0][1] * v[1] + R[0][2] * v[2],
    R[1][0] * v[0] + R[1][1] * v[1] + R[1][2] * v[2],
    R[2][0] * v[0] + R[2][1] * v[1] + R[2][2] * v[2]
  ];
  return V.symmetryPlanes.flatMap(plane => {
    const c = turn(plane.center),
      u = turn(plane.u),
      v = turn(plane.v),
      corners = [
        [plane.u0, plane.v0],
        [plane.u1, plane.v0],
        [plane.u1, plane.v1],
        [plane.u0, plane.v1]
      ].map(([a, b]) => ({
        x: c[0] + a * u[0] + b * v[0],
        y: c[1] + a * u[1] + b * v[1],
        z: c[2] + a * u[2] + b * v[2]
      })),
      screen = corners.map(corner => {
        const p = project(corner);
        return { x: p.x * toX, y: p.y * toY };
      });
    let area = 0;
    for (let k = 0; k < 4; k++) {
      const p = screen[k],
        q = screen[(k + 1) % 4];
      area += p.x * q.y - q.x * p.y;
    }
    if (Math.abs(area) < 1e-6) return [];
    const sides = screen.map((p, k) => {
      const q = screen[(k + 1) % 4],
        length = Math.hypot(q.x - p.x, q.y - p.y) || 1,
        sign = area > 0 ? 1 : -1,
        ax = (-(q.y - p.y) / length) * sign,
        ay = ((q.x - p.x) / length) * sign;
      return { ax, ay, a0: -(ax * p.x + ay * p.y) };
    });
    return [{ c, n: turn(plane.n), corners, screen, sides }];
  });
}

// Planos de simetria: uma camada a mais no pixel (até 127) ou a marca de contorno.
function addPlaneLayer(layers, idx, edge) {
  const layer = layers[idx];
  if (edge) layers[idx] = layer | 0x80;
  else if ((layer & 0x7f) < 0x7f) layers[idx] = layer + 1;
}

// Uma linha de pixels de um plano de simetria, de x0 a x1 (a faixa coberta pelo
// quadrilátero projetado), em resolução cheia; fora de [inner0, inner1] o pixel está a
// menos da largura do contorno de um dos lados. Os pixels de [skip0, skip1], dentro do
// miolo, ficam com os blocos 2×2 (`scanPlaneBlocks`). Onde o plano fica à frente da
// superfície já desenhada, o pixel ganha uma camada ou a marca de contorno; sem
// superfície (fundo), não há conta de profundidade. Fora do renderizador, com tudo em
// variáveis locais, por ser um dos laços mais quentes do desenho dos planos.
function scanPlaneRow(layers, depth, rayX, row, x0, x1, inner0, inner1, skip0, skip1, nO, nRow, nx) {
  // Os pixels dos blocos que não são contorno formam um trecho, saltado de uma vez.
  const jump0 = Math.max(skip0, inner0),
    jump1 = Math.min(skip1, inner1);
  const ranges = jump0 <= jump1 ? [x0, Math.min(x1, jump0 - 1), Math.max(x0, jump1 + 1), x1] : [x0, x1, 1, 0];
  for (let r = 0; r < 4; r += 2)
    for (let px = ranges[r]; px <= ranges[r + 1]; px++) {
      const edge = px < inner0 || px > inner1;
      if (!edge && px >= skip0 && px <= skip1) continue;
      const idx = row + px,
        surface = depth[idx];
      if (surface !== Infinity) {
        const nD = nRow + nx * rayX[px];
        if (nD > -1e-9 && nD < 1e-9) continue;
        const t = -nO / nD;
        if (t <= 1e-7 || t >= surface) continue;
      }
      addPlaneLayer(layers, idx, edge);
    }
}

// Miolo do plano em blocos de 2×2 pixels alinhados (esta linha, par, e a de baixo, de x0
// a x1, com x0 par e x1 ímpar): a profundidade do plano em cada coluna do bloco,
// comparada com a superfície de cada um dos quatro pixels. Quando o plano fica à frente dos quatro
// (o caso comum), o bloco ganha uma camada na grade de meia resolução `blockLayers`; só
// os blocos na borda de um átomo vão pixel a pixel, e o contorno dos átomos fica nítido.
function scanPlaneBlocks(layers, blockLayers, depth, rayX, row, rw, blockRow, x0, x1, nO, nRow, nx) {
  for (let px = x0; px < x1; px += 2) {
    const idx = row + px,
      below = idx + rw,
      s0 = depth[idx],
      s1 = depth[idx + 1],
      s2 = depth[below],
      s3 = depth[below + 1];
    // Profundidade do plano em cada coluna do bloco (num plano inclinado, ela muda
    // depressa de uma coluna para a outra); só onde há superfície.
    let tLeft = 0,
      tRight = 0;
    if (s0 !== Infinity || s2 !== Infinity) {
      const nD = nRow + nx * rayX[px];
      tLeft = nD > -1e-9 && nD < 1e-9 ? Infinity : -nO / nD;
      if (tLeft <= 1e-7) tLeft = Infinity;
    }
    if (s1 !== Infinity || s3 !== Infinity) {
      const nD = nRow + nx * rayX[px + 1];
      tRight = nD > -1e-9 && nD < 1e-9 ? Infinity : -nO / nD;
      if (tRight <= 1e-7) tRight = Infinity;
    }
    const front0 = tLeft < s0,
      front1 = tRight < s1,
      front2 = tLeft < s2,
      front3 = tRight < s3;
    if (front0 && front1 && front2 && front3) {
      const block = blockRow + (px >> 1);
      if (blockLayers[block] < 0x7f) blockLayers[block]++;
      continue;
    }
    if (front0) addPlaneLayer(layers, idx, false);
    if (front1) addPlaneLayer(layers, idx + 1, false);
    if (front2) addPlaneLayer(layers, below, false);
    if (front3) addPlaneLayer(layers, below + 1, false);
  }
}

// Planos de simetria: retângulos translúcidos com teste de profundidade, pixel a
// pixel: a parte de um átomo à frente do plano fica por cima dele, e a de trás, por
// baixo. Cada raio encontra o plano em t; o plano conta no pixel se a superfície já
// desenhada estiver mais longe. Só se percorre, em cada linha, a faixa coberta pelo
// retângulo projetado; o contorno é medido na tela; o miolo do plano vai em blocos de
// 2×2 pixels, com uma conta de profundidade do plano por bloco; as camadas são
// contadas e misturadas uma vez por pixel.
export function renderSymmetryPlanes(V, frame) {
  const { surface, rw, rh, sx, sy, dpr, eyeX, Dc } = frame,
    { pixels32, depth, rayX, rayY } = surface,
    { tint, fill: fillAlpha, edge: edgeAlpha } = planeLook(V);
  // Camadas de plano em cada pixel: quantos preenchimentos (7 bits) e se há contorno.
  const blockWidth = Math.ceil(rw / 2);
  if (!surface.planeLayers || surface.planeLayers.length !== rw * rh) {
    surface.planeLayers = new Uint8Array(rw * rh);
    surface.planeBlockLayers = new Uint8Array(blockWidth * Math.ceil(rh / 2));
  }
  const layers = surface.planeLayers,
    blockLayers = surface.planeBlockLayers,
    cover = { x0: rw, x1: -1, y0: rh, y1: -1 };
  const toX = dpr * sx,
    toY = dpr * sy,
    edgeWidth = PLANE_EDGE * toX,
    // Folga, além do contorno, entre os lados e o miolo desenhado em blocos 2×2.
    blockMargin = 1.5;
  // O quadrilátero projetado, em pixels do buffer.
  for (const { c, n, screen, sides } of projectedPlanes(V, frame, toX, toY)) {
    const xs = screen.map(p => p.x),
      ys = screen.map(p => p.y);
    const x0Box = Math.max(0, Math.floor(Math.min(...xs) - 1)),
      x1Box = Math.min(rw - 1, Math.ceil(Math.max(...xs) + 1)),
      y0Box = Math.max(0, Math.floor(Math.min(...ys) - 1)),
      y1Box = Math.min(rh - 1, Math.ceil(Math.max(...ys) + 1));
    if (x0Box > x1Box || y0Box > y1Box) continue;
    // Raio: origem (eyeX, 0, Dc), direção (rx, ry, −Dc); n·D varia linearmente com rx.
    const nO = n[0] * (eyeX - c[0]) + n[1] * -c[1] + n[2] * (Dc - c[2]);
    // Faixa coberta pela linha e, dentro dela, o trecho a pelo menos `margin` de
    // todos os lados (as distâncias são lineares em x ao longo da linha).
    const rowSpan = py => {
      const y = py + 0.5;
      let left = Infinity,
        right = -Infinity;
      for (let k = 0; k < 4; k++) {
        const p = screen[k],
          q = screen[(k + 1) % 4];
        if (p.y > y === q.y > y) continue;
        const x = p.x + ((y - p.y) * (q.x - p.x)) / (q.y - p.y);
        if (x < left) left = x;
        if (x > right) right = x;
      }
      if (left > right) return null;
      const x0 = Math.max(x0Box, Math.ceil(left - 0.5)),
        x1 = Math.min(x1Box, Math.floor(right - 0.5));
      if (x0 > x1) return null;
      const inside = margin => {
        let from = x0,
          to = x1;
        for (const { ax, ay, a0 } of sides) {
          const atStart = ax * (x0 + 0.5) + ay * y + a0;
          if (Math.abs(ax) < 1e-12) {
            if (atStart < margin) to = from - 1;
          } else if (ax > 0) from = Math.max(from, Math.ceil(x0 + (margin - atStart) / ax));
          else to = Math.min(to, Math.floor(x0 + (margin - atStart) / ax));
        }
        return [from, to];
      };
      return { x0, x1, inner: inside(edgeWidth), core: inside(edgeWidth + blockMargin) };
    };
    // Linhas aos pares: na de cima, o miolo (`core`) vai em blocos 2×2 que cobrem
    // também a de baixo; o resto das duas linhas, em resolução cheia. O miolo fica a
    // mais de um bloco dos lados, então os blocos não saem do plano.
    let blocks = null;
    for (let py = y0Box; py <= y1Box; py++) {
      const span = rowSpan(py);
      const top = py % 2 === 0;
      if (top) blocks = null;
      if (span) {
        const nRow = n[1] * rayY[py] - n[2] * Dc,
          row = py * rw;
        if (top && py < y1Box) {
          const c0 = span.core[0] + (span.core[0] % 2),
            last = span.core[1] % 2 ? span.core[1] : span.core[1] - 1;
          if (last > c0) {
            blocks = [c0, last];
            scanPlaneBlocks(
              layers,
              blockLayers,
              depth,
              rayX,
              row,
              rw,
              (py >> 1) * blockWidth,
              c0,
              last,
              nO,
              nRow,
              n[0]
            );
          }
        }
        const [skip0, skip1] = blocks || [1, 0];
        scanPlaneRow(
          layers,
          depth,
          rayX,
          row,
          span.x0,
          span.x1,
          span.inner[0],
          span.inner[1],
          skip0,
          skip1,
          nO,
          nRow,
          n[0]
        );
        if (span.x0 < cover.x0) cover.x0 = span.x0;
        if (span.x1 > cover.x1) cover.x1 = span.x1;
        if (py < cover.y0) cover.y0 = py;
        if (py > cover.y1) cover.y1 = py;
      }
      // Blocos que desceram para a linha de baixo também contam na cobertura.
      if (top && blocks && py + 1 > cover.y1) cover.y1 = py + 1;
    }
  }
  // Uma só mistura por pixel, em inteiros (pixels RGBA de 32 bits): k camadas de
  // preenchimento somam 1 − (1 − α)^k; um contorno à frente tem pelo menos a
  // opacidade do contorno. Peso em 1/256 para cada valor de camada.
  const weight = new Uint16Array(256);
  for (let layer = 0; layer < 256; layer++) {
    const fill = 1 - (1 - fillAlpha) ** (layer & 0x7f);
    weight[layer] = Math.round(256 * (layer & 0x80 ? Math.max(edgeAlpha, fill) : fill));
  }
  const [tr, tg, tb] = tint;
  for (let py = cover.y0; py <= cover.y1; py++) {
    const blockRow = (py >> 1) * blockWidth;
    for (let px = cover.x0, idx = py * rw + cover.x0; px <= cover.x1; px++, idx++) {
      const own = layers[idx],
        shared = blockLayers[blockRow + (px >> 1)];
      if (!own && !shared) continue;
      layers[idx] = 0;
      const fill = Math.min(0x7f, (own & 0x7f) + shared),
        w = weight[fill | (own & 0x80)],
        pixel = pixels32[idx],
        r = pixel & 255,
        g = (pixel >>> 8) & 255,
        b = (pixel >>> 16) & 255;
      pixels32[idx] =
        (0xff000000 |
          ((b + (((tb - b) * w) >> 8)) << 16) |
          ((g + (((tg - g) * w) >> 8)) << 8) |
          (r + (((tr - r) * w) >> 8))) >>>
        0;
    }
    if (py % 2 === 1 || py === cover.y1)
      blockLayers.fill(0, blockRow + (cover.x0 >> 1), blockRow + (cover.x1 >> 1) + 1);
  }
}
