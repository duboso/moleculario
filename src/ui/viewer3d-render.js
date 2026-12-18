// Desenho do visualizador 3D num canvas: esferas e ligações com sombreamento, rótulos, ângulos de
// ligação, dipolos, superfície do potencial eletrostático e anáglifo vermelho/ciano. O estado do
// visualizador (V) e o alvo da tela pertencem ao app; aqui só se desenha.
import { EL, PI } from '../modules/constants.js';
import { elRGB, rgb, rgbaToUint32 } from './colors.js';

/* Maior lado, em pixels, de uma imagem 3D exportada. */
export const MAX_3D_EXPORT_RASTER = 1600;

/* `V`: estado do visualizador; `screen3DTarget`: o canvas da tela, com o seu buffer. */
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

// Cor CSS simples (#rgb, #rrggbb, rgb(), rgba()) em [r, g, b, a].
function parseColor(color) {
  const text = String(color).trim();
  if (text[0] === '#') {
    const hex = text.length === 4 ? [...text.slice(1)].map(c => c + c).join('') : text.slice(1, 7);
    return [0, 2, 4].map(i => parseInt(hex.slice(i, i + 2), 16)).concat(1);
  }
  const parts = (text.match(/[\d.]+/g) || []).map(Number);
  return [parts[0] || 0, parts[1] || 0, parts[2] || 0, parts.length > 3 ? parts[3] : 1];
}

// Cores das duas passadas de um traço num olho do anáglifo, guardadas por cor e olho.
const eyeStyleCache = new Map();
function eyeStyles(style, red) {
  const key = (red ? 'r' : 'c') + style;
  let styles = eyeStyleCache.get(key);
  if (!styles) {
    const [r, g, b, a] = parseColor(style);
    styles = red
      ? [`rgba(0,255,255,${a})`, `rgba(${r},0,0,${a})`]
      : [`rgba(255,0,0,${a})`, `rgba(0,${g},${b},${a})`];
    if (eyeStyleCache.size > 256) eyeStyleCache.clear();
    eyeStyleCache.set(key, styles);
  }
  return styles;
}

// Contexto de desenho que pinta só os canais de um olho do anáglifo (o vermelho, do
// esquerdo, ou o verde e o azul, do direito), direto sobre a imagem já juntada. Cada
// traço é desenhado duas vezes: multiplicando os canais do olho por 1 − α (o traço
// encobre o que está embaixo) e somando a cor do traço, vezes α, nesses canais. Traço a
// traço, é a sobreposição comum restrita aos canais do olho; os outros não mudam.
function anaglyphEyeContext(ctx, red) {
  let fillStyle = '#000',
    strokeStyle = '#000';
  const saved = [];
  const paint = (style, property, draw) => {
    const [cover, add] = eyeStyles(style, red),
      operation = ctx.globalCompositeOperation;
    ctx.globalCompositeOperation = 'multiply';
    ctx[property] = cover;
    draw();
    ctx.globalCompositeOperation = 'lighter';
    ctx[property] = add;
    draw();
    ctx.globalCompositeOperation = operation;
  };
  const fills = new Set(['fill', 'fillText', 'fillRect']),
    strokes = new Set(['stroke', 'strokeText', 'strokeRect']);
  return new Proxy(ctx, {
    get(target, key) {
      if (key === 'fillStyle') return fillStyle;
      if (key === 'strokeStyle') return strokeStyle;
      if (fills.has(key)) return (...args) => paint(fillStyle, 'fillStyle', () => target[key](...args));
      if (strokes.has(key)) return (...args) => paint(strokeStyle, 'strokeStyle', () => target[key](...args));
      if (key === 'save')
        return () => {
          saved.push([fillStyle, strokeStyle]);
          target.save();
        };
      if (key === 'restore')
        return () => {
          if (saved.length) [fillStyle, strokeStyle] = saved.pop();
          target.restore();
        };
      const value = target[key];
      return typeof value === 'function' ? value.bind(target) : value;
    },
    set(target, key, value) {
      if (key === 'fillStyle') fillStyle = value;
      else if (key === 'strokeStyle') strokeStyle = value;
      else target[key] = value;
      return true;
    }
  });
}

export function createViewer3DRenderer(V, screen3DTarget) {
  const stereoRenderTargets = new WeakMap();
  function drawBondAngleLabels(ctx, points, angles, project, visible, dpr, scale) {
    if (!angles.length) return;
    ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
    ctx.font = `bold ${Math.max(10, Math.min(13, scale * 0.34))}px system-ui`;
    ctx.textAlign = 'center';
    ctx.textBaseline = 'middle';
    ctx.lineCap = 'round';
    for (const [aIndex, centerIndex, bIndex] of angles) {
      const a = points[aIndex],
        center = points[centerIndex],
        b = points[bIndex];
      if (!a || !center || !b || !visible(a) || !visible(center) || !visible(b)) continue;
      const ax = a.x - center.x,
        ay = a.y - center.y,
        az = a.z - center.z;
      const bx = b.x - center.x,
        by = b.y - center.y,
        bz = b.z - center.z;
      const al = Math.hypot(ax, ay, az),
        bl = Math.hypot(bx, by, bz);
      if (al < 1e-6 || bl < 1e-6) continue;
      const degrees =
        (Math.acos(Math.max(-1, Math.min(1, (ax * bx + ay * by + az * bz) / (al * bl)))) * 180) / PI;
      const pa = project(a),
        pc = project(center),
        pb = project(b);
      const aScreen = Math.hypot(pa.x - pc.x, pa.y - pc.y),
        bScreen = Math.hypot(pb.x - pc.x, pb.y - pc.y);
      if (aScreen < 5 || bScreen < 5) continue;
      let start = Math.atan2(pa.y - pc.y, pa.x - pc.x),
        end = Math.atan2(pb.y - pc.y, pb.x - pc.x);
      let sweep = (end - start + 2 * PI) % (2 * PI);
      if (sweep > PI) {
        const tmp = start;
        start = end;
        end = tmp;
        sweep = 2 * PI - sweep;
      }
      const middle = start + sweep * 0.5,
        radius = Math.max(7, Math.min(16, Math.min(aScreen, bScreen) * 0.34));
      ctx.beginPath();
      ctx.arc(pc.x, pc.y, radius, start, start + sweep);
      ctx.strokeStyle = 'rgba(0,0,0,.88)';
      ctx.lineWidth = 4;
      ctx.stroke();
      ctx.strokeStyle = '#83f1e6';
      ctx.lineWidth = 2;
      ctx.stroke();
      const label = Math.round(degrees) + '°',
        x = pc.x + Math.cos(middle) * (radius + 11),
        y = pc.y + Math.sin(middle) * (radius + 11),
        w = ctx.measureText(label).width + 8,
        h = 16;
      ctx.fillStyle = 'rgba(13,20,28,.94)';
      ctx.fillRect(x - w / 2, y - h / 2, w, h);
      ctx.strokeStyle = 'rgba(131,241,230,.95)';
      ctx.lineWidth = 1;
      ctx.strokeRect(x - w / 2, y - h / 2, w, h);
      ctx.fillStyle = '#f7ffff';
      ctx.fillText(label, x, y);
    }
  }

  function create3DRenderTarget(
    pixelWidth,
    pixelHeight,
    logicalWidth,
    logicalHeight,
    dpr = 1,
    contextOptions = {}
  ) {
    const canvas = document.createElement('canvas');
    canvas.width = Math.max(1, Math.round(pixelWidth));
    canvas.height = Math.max(1, Math.round(pixelHeight));
    const context = canvas.getContext('2d', contextOptions);
    const buffer = document.createElement('canvas');
    const bufferContext = buffer.getContext('2d');
    if (!context || !bufferContext) throw new Error('Não foi possível criar o canvas de exportação.');
    return { canvas, context, buffer, bufferContext, surface: null, w: logicalWidth, h: logicalHeight, dpr };
  }

  function getStereoRenderTargets(target, highQualityExport = false) {
    let pair = stereoRenderTargets.get(target);
    const maxRaster = V.potentialMode ? 600 : 780;
    const dpr =
      target === screen3DTarget && !highQualityExport
        ? Math.min(target.dpr || 1, Math.max(1, maxRaster / (0.84 * Math.max(target.w, target.h, 1))))
        : target.dpr;
    const width = Math.max(1, Math.round(target.w * dpr)),
      height = Math.max(1, Math.round(target.h * dpr));
    if (
      !pair ||
      pair[0].canvas.width !== width ||
      pair[0].canvas.height !== height ||
      pair[0].w !== target.w ||
      pair[0].h !== target.h ||
      pair[0].dpr !== dpr
    ) {
      pair = [0, 1].map(() => create3DRenderTarget(width, height, target.w, target.h, dpr));
      stereoRenderTargets.set(target, pair);
    }
    return pair;
  }

  function draw3Now(highQualityExport = false, target = screen3DTarget) {
    if (!V.stereo) {
      draw3Mono(highQualityExport, target);
      return;
    }
    const [left, right] = getStereoRenderTargets(target, highQualityExport);
    const viewRad =
      V.potentialMode && V.potentialData
        ? Math.max(V.rad, V.potentialData.cloud.radius)
        : V.rad + (V.potentialMode ? 1.5 : 0);
    const eyeOffset = viewRad * 0.055;
    // Os dois olhos são juntados direto nos pixels do rasterizador (o vermelho do olho
    // esquerdo e o verde e o azul do direito), e a imagem vai ao canvas uma vez só; as
    // sobreposições (rótulos, ângulos, dipolos) de cada olho vêm depois, cada uma só nos
    // canais do seu olho.
    if (V.atoms.length) {
      const leftView = draw3Mono(highQualityExport, left, eyeOffset, true),
        rightView = draw3Mono(highQualityExport, right, -eyeOffset, true);
      const leftPixels = left.surface.pixels32,
        rightPixels = right.surface.pixels32;
      for (let i = 0; i < rightPixels.length; i++)
        rightPixels[i] = ((rightPixels[i] & 0xffffff00) | (leftPixels[i] & 0xff)) >>> 0;
      right.bufferContext.putImageData(right.surface.img, 0, 0);
      target.context.setTransform(1, 0, 0, 1, 0, 0);
      target.context.drawImage(right.buffer, 0, 0, target.canvas.width, target.canvas.height);
      const dpr = target.dpr || 1;
      for (const [view, red] of [
        [leftView, true],
        [rightView, false]
      ]) {
        target.context.save();
        draw3DOverlays(
          anaglyphEyeContext(target.context, red),
          view.P,
          view.project,
          view.visible,
          dpr,
          view.scale
        );
        target.context.restore();
      }
      return;
    }
    // Sem molécula: a mensagem do visualizador vazio, como fora do anáglifo.
    draw3Mono(highQualityExport, target);
  }
  // `rasterOnly`: só preenche os pixels do alvo (target.surface), sem levá-los ao canvas
  // nem desenhar as sobreposições; usado pelo anáglifo, que junta os dois olhos direto
  // nos pixels.
  function draw3Mono(highQualityExport = false, target = screen3DTarget, eyeX = 0, rasterOnly = false) {
    const canvas = target.canvas,
      ctx = target.context,
      buffer = target.buffer,
      bufferContext = target.bufferContext;
    const W = target.w,
      H = target.h;
    if (!W || !H) return;
    const at = V.atoms,
      dpr = target.dpr || 1,
      pw = canvas.width,
      ph = canvas.height;
    const maxRaster = highQualityExport
      ? Math.min(MAX_3D_EXPORT_RASTER, Math.max(pw, ph, 1))
      : V.potentialMode
        ? 600
        : 780;
    const quality = highQualityExport
      ? Math.min(1, maxRaster / Math.max(pw, ph, 1))
      : Math.min(0.84, maxRaster / Math.max(pw, ph, 1));
    const rw = Math.max(1, Math.round(pw * quality)),
      rh = Math.max(1, Math.round(ph * quality));
    const sx = rw / pw,
      sy = rh / ph;
    if (buffer.width !== rw) buffer.width = rw;
    if (buffer.height !== rh) buffer.height = rh;
    const bg = { dark: [20, 24, 31], light: [255, 255, 255], gray: [124, 131, 140] }[V.bg] || [20, 24, 31];
    ctx.setTransform(1, 0, 0, 1, 0, 0);
    if (!at.length) {
      ctx.fillStyle = rgb(bg);
      ctx.fillRect(0, 0, pw, ph);
      ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
      ctx.fillStyle = V.bg === 'light' ? '#888' : '#9aa5b1';
      ctx.font = '14px system-ui';
      ctx.textAlign = 'center';
      ctx.textBaseline = 'middle';
      ctx.fillText('Desenhe uma molécula no editor 2D', W / 2, H / 2);
      return;
    }

    const R = V.R,
      viewRad =
        V.potentialMode && V.potentialData
          ? Math.max(V.rad, V.potentialData.cloud.radius)
          : V.rad + (V.potentialMode ? 1.5 : 0),
      sc = (Math.min(W, H) / (2 * viewRad)) * 0.92 * V.zoom,
      Dc = viewRad * 4;
    const P = at.map(a => ({
      a,
      x: R[0][0] * a.x + R[0][1] * a.y + R[0][2] * a.z,
      y: R[1][0] * a.x + R[1][1] * a.y + R[1][2] * a.z,
      z: R[2][0] * a.x + R[2][1] * a.y + R[2][2] * a.z
    }));
    const visible = p => V.showH || p.a.el !== 'H',
      st = V.style;
    const atomRadius = a =>
      st === 'sf'
        ? (EL[a.el] || { rv: 1.7 }).rv
        : st === 'sticks'
          ? 0.2
          : 0.22 * (EL[a.el] || { rv: 1.7 }).rv + 0.12;
    const bondRadius = st === 'wire' ? 0.035 : st === 'sticks' ? 0.12 : 0.14;
    const colors = P.map(p => elRGB(p.a.el));
    if (!target.surface || target.surface.w !== rw || target.surface.h !== rh) {
      const img = bufferContext.createImageData(rw, rh);
      target.surface = {
        w: rw,
        h: rh,
        img,
        data: img.data,
        pixels32: new Uint32Array(img.data.buffer, img.data.byteOffset, img.data.byteLength / 4),
        depth: new Float32Array(rw * rh),
        rayX: new Float32Array(rw),
        rayY: new Float32Array(rh),
        projectedMesh: null,
        projectedMeshSource: null
      };
    }
    const { img, data, pixels32, depth, rayX, rayY } = target.surface;
    depth.fill(Infinity);
    pixels32.fill(rgbaToUint32(bg[0], bg[1], bg[2]));
    const cx = W / 2 + V.px,
      cy = H / 2 + V.py;
    for (let x = 0; x < rw; x++) rayX[x] = ((x + 0.5) / (dpr * sx) - cx) / sc - eyeX;
    for (let y = 0; y < rh; y++) rayY[y] = -((y + 0.5) / (dpr * sy) - cy) / sc;
    const LX = -0.42,
      LY = -0.52,
      LZ = 0.74,
      LL = Math.hypot(LX, LY, LZ),
      lx = LX / LL,
      ly = LY / LL,
      lz = LZ / LL;
    const project = p => {
      const den = Math.max(0.08, Dc - p.z),
        f = Dc / den;
      return { x: cx + (eyeX + (p.x - eyeX) * f) * sc, y: cy - p.y * sc * f };
    };
    const bounds = (x0, y0, x1, y1, pad) => ({
      x0: Math.max(0, Math.floor((Math.min(x0, x1) - pad) * dpr * sx)),
      x1: Math.min(rw - 1, Math.ceil((Math.max(x0, x1) + pad) * dpr * sx)),
      y0: Math.max(0, Math.floor((Math.min(y0, y1) - pad) * dpr * sy)),
      y1: Math.min(rh - 1, Math.ceil((Math.max(y0, y1) + pad) * dpr * sy))
    });
    const putPixel = (idx, t, hx, hy, hz, nx, ny, nz, br, bg0, bb, specular) => {
      if (!(t < depth[idx])) return;
      depth[idx] = t;
      const ndl = Math.max(0, nx * lx + ny * ly + nz * lz);
      const vx = eyeX - hx,
        vy = -hy,
        vz = Dc - hz,
        vl = 1 / Math.sqrt(vx * vx + vy * vy + vz * vz || 1);
      const vxn = vx * vl,
        vyn = vy * vl,
        vzn = vz * vl;
      const rx = 2 * ndl * nx - lx,
        ry = 2 * ndl * ny - ly,
        rz = 2 * ndl * nz - lz;
      const refl = Math.max(0, rx * vxn + ry * vyn + rz * vzn);
      const r2 = refl * refl,
        r4 = r2 * r2,
        r8 = r4 * r4,
        r16 = r8 * r8;
      const shine = r16 * r8 * specular,
        lit = 0.3 + 0.7 * ndl,
        j = idx * 4;
      data[j] = Math.min(255, br * lit + 255 * shine);
      data[j + 1] = Math.min(255, bg0 * lit + 255 * shine);
      data[j + 2] = Math.min(255, bb * lit + 255 * shine);
      data[j + 3] = 255;
    };
    const renderSphere = (p, r, base, specular) => {
      const sp = project(p),
        nearZ = p.z + r,
        den = Math.max(0.08, Dc - nearZ),
        pad = (sc * r * Dc) / den + 2;
      const b = bounds(sp.x, sp.y, sp.x, sp.y, pad);
      if (b.x0 > b.x1 || b.y0 > b.y1) return;
      const ox = eyeX - p.x,
        oy = -p.y,
        oz = Dc - p.z,
        rr = r * r,
        cc = ox * ox + oy * oy + oz * oz - rr;
      for (let py = b.y0; py <= b.y1; py++) {
        const ry = rayY[py],
          row = py * rw;
        for (let px = b.x0; px <= b.x1; px++) {
          const rx = rayX[px],
            aa = rx * rx + ry * ry + Dc * Dc,
            hb = ox * rx + oy * ry - oz * Dc;
          const h = hb * hb - aa * cc;
          if (h < 0) continue;
          const q = Math.sqrt(h);
          let t = (-hb - q) / aa;
          if (t <= 1e-7) t = (-hb + q) / aa;
          const idx = row + px;
          if (t <= 1e-7 || t >= depth[idx]) continue;
          const hx = eyeX + t * rx,
            hy = t * ry,
            hz = Dc - t * Dc,
            dx = hx - p.x,
            dy = hy - p.y,
            dz = hz - p.z,
            nn = Math.sqrt(dx * dx + dy * dy + dz * dz) || 1;
          const nx = (hx - p.x) / nn,
            ny = (hy - p.y) / nn,
            nz = (hz - p.z) / nn;
          putPixel(idx, t, hx, hy, hz, nx, ny, nz, base[0], base[1], base[2], specular);
        }
      }
    };
    const renderCapsule = (a, b, r, ca, cb) => {
      const pa = project(a),
        pb = project(b),
        nearZ = Math.max(a.z, b.z) + r,
        den = Math.max(0.08, Dc - nearZ);
      const pad = (sc * r * Dc) / den + 2,
        box = bounds(pa.x, pa.y, pb.x, pb.y, pad);
      if (box.x0 > box.x1 || box.y0 > box.y1) return;
      const bax = b.x - a.x,
        bay = b.y - a.y,
        baz = b.z - a.z,
        baba = bax * bax + bay * bay + baz * baz;
      if (baba < 1e-10) return;
      const oaX = eyeX - a.x,
        oaY = -a.y,
        oaZ = Dc - a.z,
        rr = r * r;
      for (let py = box.y0; py <= box.y1; py++) {
        const ry = rayY[py],
          row = py * rw;
        for (let px = box.x0; px <= box.x1; px++) {
          const rx = rayX[px],
            rdz = -Dc,
            rd2 = rx * rx + ry * ry + Dc * Dc;
          const bard = bax * rx + bay * ry + baz * rdz,
            baoa = bax * oaX + bay * oaY + baz * oaZ;
          const rdoa = rx * oaX + ry * oaY + rdz * oaZ;
          const qa = baba * rd2 - bard * bard,
            qb = baba * rdoa - baoa * bard;
          const qc = baba * (oaX * oaX + oaY * oaY + oaZ * oaZ) - baoa * baoa - rr * baba;
          const h = qb * qb - qa * qc;
          if (h < 0 || qa <= 1e-12) continue;
          const root = Math.sqrt(h);
          let best = Infinity,
            bestU = 0,
            bnx = 0,
            bny = 0,
            bnz = 1;
          for (let ri = 0; ri < 2; ri++) {
            const t = ri === 0 ? (-qb - root) / qa : (-qb + root) / qa;
            if (t <= 1e-7 || t >= best) continue;
            const along = baoa + t * bard;
            if (along < 0 || along > baba) continue;
            const u = along / baba,
              hx = eyeX + t * rx,
              hy = t * ry,
              hz = Dc - t * Dc;
            const nx0 = a.x + u * bax,
              ny0 = a.y + u * bay,
              nz0 = a.z + u * baz;
            const dx = hx - nx0,
              dy = hy - ny0,
              dz = hz - nz0,
              inv = 1 / Math.sqrt(dx * dx + dy * dy + dz * dz || 1);
            best = t;
            bestU = u;
            bnx = dx * inv;
            bny = dy * inv;
            bnz = dz * inv;
          }
          const idx = row + px;
          if (best >= depth[idx] || !Number.isFinite(best)) continue;
          const hx = eyeX + best * rx,
            hy = best * ry,
            hz = Dc - best * Dc;
          const cr = (ca[0] * (1 - bestU) + cb[0] * bestU) * 0.72;
          const cg = (ca[1] * (1 - bestU) + cb[1] * bestU) * 0.72;
          const cb0 = (ca[2] * (1 - bestU) + cb[2] * bestU) * 0.72;
          putPixel(idx, best, hx, hy, hz, bnx, bny, bnz, cr, cg, cb0, 0.1);
        }
      }
    };

    const potentialReady = V.potentialMode && V.potentialData;
    const renderPotentialMesh = mesh => {
      const positions = mesh.positions,
        normals = mesh.normals,
        potentials = mesh.potentials,
        indices = mesh.indices,
        vertexCount = positions.length / 3;
      if (!vertexCount || !indices.length) return;
      let projected = target.surface.projectedMesh;
      if (target.surface.projectedMeshSource !== mesh || !projected || projected.length !== vertexCount * 7) {
        projected = new Float32Array(vertexCount * 7);
        target.surface.projectedMesh = projected;
        target.surface.projectedMeshSource = mesh;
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
      const scale = Math.max(0.01, V.potScale * V.potDielectric),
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
          ((ax / (dpr * sx) - cx) * da + (bx / (dpr * sx) - cx) * db + (cx0 / (dpr * sx) - cx) * dc) /
            (3 * sc) +
          eyeX * (1 - (da + db + dc) / 3);
        const centerY =
          ((cy - ay / (dpr * sy)) * da + (cy - by / (dpr * sy)) * db + (cy - cy0 / (dpr * sy)) * dc) /
          (3 * sc);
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
                  let cr, cg, cb;
                  if (value < 0) {
                    const f = -value;
                    cr = Math.round(255 + (215 - 255) * f);
                    cg = Math.round(255 + (48 - 255) * f);
                    cb = Math.round(255 + (39 - 255) * f);
                  } else {
                    cr = Math.round(255 + (69 - 255) * value);
                    cg = Math.round(255 + (117 - 255) * value);
                    cb = Math.round(255 + (180 - 255) * value);
                  }
                  const hx = eyeX + rayX[px] * depthT,
                    hy = rayY[py] * depthT,
                    hz = Dc - Dc * depthT;
                  putPixel(idx, depthT, hx, hy, hz, nx, ny, nz, cr, cg, cb, 0.13);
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
    };
    const renderMoleculeSurface = () => {
      // Primeiro os cilindros das ligações e depois as esferas: o z-buffer resolve a oclusão por pixel,
      // independentemente da ordem de desenho, sem saltos quando a molécula gira.
      const wireConnected = st === 'wire' ? new Uint8Array(P.length) : null;
      if (wireConnected)
        for (const bond of V.bonds) {
          const a = P[bond.a],
            b = P[bond.b];
          if (a && b && visible(a) && visible(b)) {
            wireConnected[bond.a] = 1;
            wireConnected[bond.b] = 1;
          }
        }
      if (st !== 'sf')
        for (const bond of V.bonds) {
          const a = P[bond.a],
            b = P[bond.b];
          if (!a || !b || !visible(a) || !visible(b)) continue;
          const axis = [b.x - a.x, b.y - a.y, b.z - a.z],
            al = Math.hypot(...axis) || 1;
          axis[0] /= al;
          axis[1] /= al;
          axis[2] /= al;
          let side = [axis[1], -axis[0], 0],
            sl = Math.hypot(...side);
          if (sl < 1e-5) {
            side = [1, 0, 0];
            sl = 1;
          }
          side = side.map(v => v / sl);
          const radius = st === 'wire' ? 0.035 : bondRadius * (bond.o > 1 ? 0.84 : 1);
          const spacing = radius * 1.35,
            offs =
              bond.o === 1 ? [0] : bond.o === 2 ? [-spacing * 0.5, spacing * 0.5] : [-spacing, 0, spacing];
          for (const off of offs) {
            const aa = { x: a.x + side[0] * off, y: a.y + side[1] * off, z: a.z + side[2] * off };
            const bb = { x: b.x + side[0] * off, y: b.y + side[1] * off, z: b.z + side[2] * off };
            renderCapsule(aa, bb, radius, colors[bond.a], colors[bond.b]);
          }
        }
      P.forEach((p, i) => {
        if (!visible(p)) return;
        if (st === 'wire') {
          if (!wireConnected[i]) renderSphere(p, 0.07, colors[i], 0.18);
        } else renderSphere(p, atomRadius(p.a), colors[i], 0.3);
      });
    };
    // Planos de simetria: retângulos translúcidos com teste de profundidade, pixel a
    // pixel: a parte de um átomo à frente do plano fica por cima dele, e a de trás, por
    // baixo. Cada raio encontra o plano em t; o plano conta no pixel se a superfície já
    // desenhada estiver mais longe. Só se percorre, em cada linha, a faixa coberta pelo
    // retângulo projetado; o contorno é medido na tela; o miolo do plano vai em blocos de
    // 2×2 pixels, com uma conta de profundidade do plano por bloco; as camadas são
    // contadas e misturadas uma vez por pixel.
    const renderSymmetryPlanes = () => {
      const light = V.bg === 'light',
        tint = light ? [36, 124, 104] : [126, 224, 192],
        fillAlpha = light ? 0.13 : 0.15,
        edgeAlpha = light ? 0.7 : 0.75;
      const turn = v => [
        R[0][0] * v[0] + R[0][1] * v[1] + R[0][2] * v[2],
        R[1][0] * v[0] + R[1][1] * v[1] + R[1][2] * v[2],
        R[2][0] * v[0] + R[2][1] * v[1] + R[2][2] * v[2]
      ];
      const planes = V.symmetryPlanes.map(plane => {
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
          }));
        return { c, n: turn(plane.n), corners };
      });
      // Camadas de plano em cada pixel: quantos preenchimentos (7 bits) e se há contorno.
      const blockWidth = Math.ceil(rw / 2);
      if (!target.surface.planeLayers || target.surface.planeLayers.length !== rw * rh) {
        target.surface.planeLayers = new Uint8Array(rw * rh);
        target.surface.planeBlockLayers = new Uint8Array(blockWidth * Math.ceil(rh / 2));
      }
      const layers = target.surface.planeLayers,
        blockLayers = target.surface.planeBlockLayers,
        cover = { x0: rw, x1: -1, y0: rh, y1: -1 };
      const toX = dpr * sx,
        toY = dpr * sy,
        edgeWidth = 1.4 * toX,
        // Folga, além do contorno, entre os lados e o miolo desenhado em blocos 2×2.
        blockMargin = 1.5;
      for (const { c, n, corners } of planes) {
        // Quadrilátero projetado, em pixels do buffer.
        const screen = corners.map(corner => {
            const p = project(corner);
            return { x: p.x * toX, y: p.y * toY };
          }),
          xs = screen.map(p => p.x),
          ys = screen.map(p => p.y);
        const x0Box = Math.max(0, Math.floor(Math.min(...xs) - 1)),
          x1Box = Math.min(rw - 1, Math.ceil(Math.max(...xs) + 1)),
          y0Box = Math.max(0, Math.floor(Math.min(...ys) - 1)),
          y1Box = Math.min(rh - 1, Math.ceil(Math.max(...ys) + 1));
        if (x0Box > x1Box || y0Box > y1Box) continue;
        let area = 0;
        for (let k = 0; k < 4; k++) {
          const p = screen[k],
            q = screen[(k + 1) % 4];
          area += p.x * q.y - q.x * p.y;
        }
        if (Math.abs(area) < 1e-6) continue;
        // Distância a cada lado: d = ax·x + ay·y + a0, positiva por dentro.
        const sides = screen.map((p, k) => {
          const q = screen[(k + 1) % 4],
            length = Math.hypot(q.x - p.x, q.y - p.y) || 1,
            sign = area > 0 ? 1 : -1,
            ax = (-(q.y - p.y) / length) * sign,
            ay = ((q.x - p.x) / length) * sign;
          return { ax, ay, a0: -(ax * p.x + ay * p.y) };
        });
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
    };
    if (potentialReady) {
      // A malha MEP é extraída uma vez; durante o giro só transformamos e rasterizamos triângulos.
      renderPotentialMesh(V.potentialData.mesh);
    } else renderMoleculeSurface();
    if (V.showSymmetryPlanes && V.symmetryPlanes.length) renderSymmetryPlanes();
    if (rasterOnly) return { P, project, visible, scale: sc };
    bufferContext.putImageData(img, 0, 0);
    ctx.setTransform(1, 0, 0, 1, 0, 0);
    ctx.drawImage(buffer, 0, 0, pw, ph);
    draw3DOverlays(ctx, P, project, visible, dpr, sc);
  }
  function draw3DOverlays(ctx, P, project, visible, dpr, scale) {
    if (V.showBondAngles) drawBondAngleLabels(ctx, P, V.bondAngleTriplets, project, visible, dpr, scale);
    if (V.showDipoles) {
      ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
      ctx.lineCap = 'round';
      ctx.lineJoin = 'round';
      for (const bond of V.bonds) {
        const a = P[bond.a],
          b = P[bond.b];
        if (!a || !b || !visible(a) || !visible(b)) continue;
        const ea = EL[a.a.el]?.en,
          eb = EL[b.a.el]?.en;
        if (ea === undefined || eb === undefined) continue;
        const deltaEN = Math.abs(ea - eb);
        if (deltaEN < 0.05) continue;
        const positive = ea < eb ? a : b,
          negative = ea < eb ? b : a;
        const p0 = project(positive),
          p1 = project(negative),
          dx = p1.x - p0.x,
          dy = p1.y - p0.y,
          pixelLen = Math.hypot(dx, dy);
        if (pixelLen < 12) continue;
        const ux = dx / pixelLen,
          uy = dy / pixelLen,
          px = -uy,
          py = ux;
        const endInset = Math.min(pixelLen * 0.14, 12);
        const tx = p0.x + ux * endInset,
          ty = p0.y + uy * endInset;
        const hx = p1.x - ux * endInset,
          hy = p1.y - uy * endInset;
        const arrowLen = Math.hypot(hx - tx, hy - ty);
        const head = Math.min(12, arrowLen * 0.55, Math.max(5.5, arrowLen * 0.24)),
          shaftW = Math.min(4.5, 2.4 + deltaEN * 0.75);
        const shaftEndX = hx - ux * head,
          shaftEndY = hy - uy * head;
        // Halo branco + contorno escuro mantêm o vetor legível em fundos e cores MEP variados.
        ctx.strokeStyle = 'rgba(0,0,0,.9)';
        ctx.lineWidth = shaftW + 5.4;
        ctx.beginPath();
        ctx.moveTo(tx, ty);
        ctx.lineTo(shaftEndX, shaftEndY);
        ctx.stroke();
        ctx.strokeStyle = 'rgba(255,255,255,.98)';
        ctx.lineWidth = shaftW + 2.5;
        ctx.beginPath();
        ctx.moveTo(tx, ty);
        ctx.lineTo(shaftEndX, shaftEndY);
        ctx.stroke();
        ctx.strokeStyle = '#ffd84a';
        ctx.lineWidth = shaftW;
        ctx.beginPath();
        ctx.moveTo(tx, ty);
        ctx.lineTo(shaftEndX, shaftEndY);
        ctx.stroke();
        ctx.fillStyle = '#ffd84a';
        ctx.strokeStyle = 'rgba(0,0,0,.92)';
        ctx.lineWidth = 2.8;
        ctx.beginPath();
        ctx.moveTo(hx, hy);
        ctx.lineTo(hx - ux * head + px * head * 0.58, hy - uy * head + py * head * 0.58);
        ctx.lineTo(hx - ux * head - px * head * 0.58, hy - uy * head - py * head * 0.58);
        ctx.closePath();
        ctx.fill();
        ctx.stroke();
        ctx.strokeStyle = 'rgba(255,255,255,.98)';
        ctx.lineWidth = 1;
        ctx.stroke();
        if (arrowLen >= 15) {
          const qx = tx - ux * 5,
            qy = ty - uy * 5;
          ctx.beginPath();
          ctx.arc(qx, qy, 5.2, 0, 2 * PI);
          ctx.fillStyle = '#fff';
          ctx.fill();
          ctx.lineWidth = 2;
          ctx.strokeStyle = 'rgba(0,0,0,.9)';
          ctx.stroke();
          ctx.font = 'bold 10px system-ui';
          ctx.textAlign = 'center';
          ctx.textBaseline = 'middle';
          ctx.fillStyle = '#111';
          ctx.fillText('+', qx, qy + 0.2);
        }
      }
    }
    if (V.labels) {
      ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
      ctx.font = `bold ${Math.max(10, Math.min(18, scale * 0.45))}px system-ui`;
      ctx.textAlign = 'center';
      ctx.textBaseline = 'middle';
      ctx.lineWidth = 3;
      ctx.strokeStyle = 'rgba(0,0,0,.7)';
      ctx.fillStyle = '#fff';
      for (const p of P) {
        if (!visible(p)) continue;
        const q = project(p);
        ctx.strokeText(p.a.el, q.x, q.y);
        ctx.fillText(p.a.el, q.x, q.y);
      }
    }
  }
  function drawPotentialLegendOnCanvas(target) {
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
    gradient.addColorStop(0, '#d73027');
    gradient.addColorStop(0.5, '#ffffff');
    gradient.addColorStop(1, '#4575b4');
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

  /* Esquece os canvases do anáglifo de um alvo (ao desligar o modo estéreo). */
  function releaseStereoTargets(target) {
    stereoRenderTargets.delete(target);
  }
  return Object.freeze({ draw3Now, create3DRenderTarget, drawPotentialLegendOnCanvas, releaseStereoTargets });
}
