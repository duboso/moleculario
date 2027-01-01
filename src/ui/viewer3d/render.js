// Desenho do visualizador 3D num canvas, o da tela ou o de uma exportação. É feito pela placa de vídeo (gpu/) ou, sem ela,
// pelo processador, que monta o quadro (projeção, z-buffer e sombreamento), chama cada parte
//   molecule-surface.js   esferas e ligações
//   potential-surface.js  superfície do potencial eletrostático
//   lone-pairs.js         pares livres
//   resonance.js          linha tracejada dos elétrons deslocalizados
//   bonding-cloud.js      nuvem dos elétrons
//   bond-angles.js        ângulos de ligação
//   bond-dipoles.js       dipolos das ligações
//   symmetry-planes.js    planos de simetria
//   overlays.js           rótulos, ângulos, dipolos e nome da geometria
// e junta os dois olhos do anáglifo. O estado do visualizador (V) e o alvo da tela pertencem ao app; aqui só se desenha.
import { rgb, rgbaToUint32 } from '../colors.js';
import { drawEmptyHint } from '../empty-hint.js';
import { anaglyphEyeContext } from './anaglyph.js';
import { angleSectors, renderAngleSectors } from './bond-angles.js';
import { blendCloud, cloudLayers, cloudOf, isCloudPending } from './bonding-cloud.js';
import { createGpuRenderer } from './gpu/index.js';
import { LIGHT, SHADE, SOLID_LIGHT } from './light.js';
import { blendLobe, lonePairShapes } from './lone-pairs.js';
import { moleculeSolids, renderSolids, shadeSolids } from './molecule-surface.js';
import { drawOverlays } from './overlays.js';
import { drawPotentialLegend, renderPotentialMesh } from './potential-surface.js';
import { electronsInCloud, resonanceShapes, shownResonance, wholeLines } from './resonance.js';
import { renderSymmetryPlanes } from './symmetry-planes.js';
import { backgroundOf, createView, eyesOf } from './view.js';

/* Cor da frase do painel vazio, em cada fundo. */
const HINT_COLORS = { dark: '#b4bec9', light: '#6b6b6b', gray: '#111' };

/* Maior lado, em pixels, de uma imagem 3D exportada. */
export const MAX_3D_EXPORT_RASTER = 1600;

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
  if (!context || !bufferContext) throw new Error('Não foi possível criar a imagem de exportação.');
  return { canvas, context, buffer, bufferContext, surface: null, w: logicalWidth, h: logicalHeight, dpr };
}

/* A função que dá a cor de um pixel da superfície do potencial, a partir do ponto, com a normal, a cor e o brilho dados: luz
   ambiente, difusa e brilho do modelo de Phong (1975; referência completa nos créditos). */
function createPixelShader({ data }, eyeX, Dc) {
  const [lx, ly, lz] = LIGHT;
  return (idx, hx, hy, hz, nx, ny, nz, br, bg0, bb, specular) => {
    const facing = nx * lx + ny * ly + nz * lz,
      ndl = Math.max(0, facing);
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
      lit = SHADE.ambient + SHADE.diffuse * Math.max(0, (facing + SHADE.wrap) / (1 + SHADE.wrap)),
      j = idx * 4;
    data[j] = Math.min(255, br * lit + 255 * shine);
    data[j + 1] = Math.min(255, bg0 * lit + 255 * shine);
    data[j + 2] = Math.min(255, bb * lit + 255 * shine);
    data[j + 3] = 255;
  };
}

/* O mesmo para um pixel dos sólidos, com a luz de SOLID_LIGHT. `background`: a cor em que o que está longe se dissolve;
   `radius`: o raio da vista. */
function createSolidShader({ data }, eyeX, Dc, background, radius) {
  const [lx, ly, lz] = LIGHT,
    { below, above, diffuse, wrap, sharp, broad, haze } = SOLID_LIGHT;
  return (idx, hx, hy, hz, nx, ny, nz, red, green, blue, specular) => {
    const facing = nx * lx + ny * ly + nz * lz,
      vx = eyeX - hx,
      vy = -hy,
      vz = Dc - hz,
      reflected = (2 * facing * nx - lx) * vx + (2 * facing * ny - ly) * vy + (2 * facing * nz - lz) * vz,
      shine = Math.max(0, reflected / Math.sqrt(vx * vx + vy * vy + vz * vz || 1)),
      shine2 = shine * shine,
      shine4 = shine2 * shine2,
      shine16 = shine4 * shine4 * shine4 * shine4,
      lit = below + (above - below) * (ny * 0.5 + 0.5) + diffuse * Math.max(0, (facing + wrap) / (1 + wrap)),
      gloss = 255 * specular * (shine16 * shine16 * shine16 * sharp + shine4 * broad * Math.max(0, facing)),
      far = haze * Math.min(1, Math.max(0, -hz / radius)),
      j = idx * 4;
    data[j] = (red * lit + gloss) * (1 - far) + background[0] * far;
    data[j + 1] = (green * lit + gloss) * (1 - far) + background[1] * far;
    data[j + 2] = (blue * lit + gloss) * (1 - far) + background[2] * far;
    data[j + 3] = 255;
  };
}

/* O que há no quadro: a superfície do potencial ou os sólidos da molécula, os seus pares livres, a linha da ressonância e
   a nuvem das ligações; e as fatias dos ângulos e os planos de simetria, se ligados. */
function describeScene(V, view) {
  const mesh = V.potentialMode && V.potentialData ? V.potentialData.mesh : null,
    resonance = shownResonance(V),
    cloud = cloudOf(V),
    // Até a nuvem ficar pronta, só os átomos.
    isPending = isCloudPending(V),
    { cylinders, spheres } = mesh
      ? { cylinders: [], spheres: [] }
      : moleculeSolids(V, view, (bond, k) => wholeLines(resonance, bond, k)),
    line = resonance ? resonanceShapes(V, view, resonance) : { cylinders: [], spheres: [] },
    spread = V.style === 'waves' && !mesh && !isPending ? electronsInCloud(V, view) : [],
    { lobes, electrons } = mesh || isPending ? { lobes: [], electrons: [] } : lonePairShapes(V, view);
  return {
    mesh,
    cylinders: [...cylinders, ...line.cylinders],
    spheres: [...spheres, ...line.spheres, ...spread, ...electrons],
    lobes,
    cloud,
    sectors: V.showBondAngles ? angleSectors(V, view) : [],
    planes: V.showSymmetryPlanes && V.symmetryPlanes.length > 0
  };
}

/* `V`: estado do visualizador; `screen3DTarget`: o canvas da tela, com o seu buffer; `onRendererChange`: chamada quando o
   desenho da tela passa do processador para a placa de vídeo, ou volta, e precisa ser refeito; `testing`: aceita uma placa
   simulada. */
export function createViewer3DRenderer(V, screen3DTarget, onRendererChange, { testing = false } = {}) {
  const stereoRenderTargets = new WeakMap();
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

  const gpu = createGpuRenderer({ onChange: () => onRendererChange(), testing });
  /* Os traços por cima da imagem; no anáglifo, os de cada olho só nos canais dele. */
  function drawOver(views, { context, dpr }) {
    if (views.length === 1) {
      drawOverlays(V, context, views[0], dpr || 1);
      return;
    }
    views.forEach((view, eye) => {
      context.save();
      drawOverlays(V, anaglyphEyeContext(context, eye === 0), view, dpr || 1);
      context.restore();
    });
  }
  /* O quadro pela placa de vídeo; falso se ela não pode desenhá-lo. */
  function drawByGpu(target, exporting) {
    if (!gpu.ready || !V.atoms.length || !target.w || !target.h) return false;
    const views = eyesOf(V).map(eyeX => createView(V, target, eyeX)),
      scene = describeScene(V, views[0]);
    if (!gpu.draw(V, scene, views, target, exporting)) return false;
    drawOver(
      views.map(view => ({ ...view, angles: scene.sectors })),
      target
    );
    return true;
  }

  /* Desenha um quadro pela placa de vídeo, quando ela está pronta, ou pelo processador. */
  function draw3Now(highQualityExport = false, target = screen3DTarget) {
    if (drawByGpu(target, highQualityExport)) return;
    if (!V.stereo) {
      draw3Mono(highQualityExport, target);
      return;
    }
    // Os dois olhos são juntados direto nos pixels do rasterizador (o vermelho do olho
    // esquerdo e o verde e o azul do direito), e a imagem vai ao canvas uma vez só.
    if (V.atoms.length && target.w && target.h) {
      const eyes = getStereoRenderTargets(target, highQualityExport),
        views = eyesOf(V).map((eyeX, eye) => draw3Mono(highQualityExport, eyes[eye], eyeX, true)),
        [left, right] = eyes,
        leftPixels = left.surface.pixels32,
        rightPixels = right.surface.pixels32;
      for (let i = 0; i < rightPixels.length; i++)
        rightPixels[i] = ((rightPixels[i] & 0xffffff00) | (leftPixels[i] & 0xff)) >>> 0;
      right.bufferContext.putImageData(right.surface.img, 0, 0);
      target.context.setTransform(1, 0, 0, 1, 0, 0);
      target.context.drawImage(right.buffer, 0, 0, target.canvas.width, target.canvas.height);
      drawOver(views, target);
      return;
    }
    // Sem molécula: a mensagem do visualizador vazio, como fora do anáglifo. Com o painel oculto, nada.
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
    const bg = backgroundOf(V);
    ctx.setTransform(1, 0, 0, 1, 0, 0);
    if (!at.length) {
      ctx.fillStyle = rgb(bg);
      ctx.fillRect(0, 0, pw, ph);
      ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
      drawEmptyHint(ctx, 'Desenhe ou busque uma molécula para vê-la em 3D', {
        width: W,
        height: H,
        color: HINT_COLORS[V.bg] || HINT_COLORS.dark
      });
      return;
    }

    const view = createView(V, target, eyeX),
      { sc, cx, cy, Dc } = view;
    if (!target.surface || target.surface.w !== rw || target.surface.h !== rh) {
      const img = bufferContext.createImageData(rw, rh);
      target.surface = {
        w: rw,
        h: rh,
        img,
        data: img.data,
        pixels32: new Uint32Array(img.data.buffer, img.data.byteOffset, img.data.byteLength / 4),
        depth: new Float32Array(rw * rh),
        // Só valem onde um sólido foi desenhado neste quadro: a distância exata e o índice em frame.solids.
        hit: new Float64Array(rw * rh),
        owner: new Uint16Array(rw * rh),
        // A faixa de cada linha em que há sólidos.
        rowFrom: new Int32Array(rh),
        rowTo: new Int32Array(rh),
        rayX: new Float32Array(rw),
        rayY: new Float32Array(rh),
        projectedMesh: null
      };
    }
    const { img, pixels32, depth, rayX, rayY, rowFrom, rowTo } = target.surface;
    depth.fill(Infinity);
    rowFrom.fill(rw);
    rowTo.fill(-1);
    pixels32.fill(rgbaToUint32(bg[0], bg[1], bg[2]));
    for (let x = 0; x < rw; x++) rayX[x] = ((x + 0.5) / (dpr * sx) - cx) / sc - eyeX;
    for (let y = 0; y < rh; y++) rayY[y] = -((y + 0.5) / (dpr * sy) - cy) / sc;
    const bounds = (x0, y0, x1, y1, pad) => ({
      x0: Math.max(0, Math.floor((Math.min(x0, x1) - pad) * dpr * sx)),
      x1: Math.min(rw - 1, Math.ceil((Math.max(x0, x1) + pad) * dpr * sx)),
      y0: Math.max(0, Math.floor((Math.min(y0, y1) - pad) * dpr * sy)),
      y1: Math.min(rh - 1, Math.ceil((Math.max(y0, y1) + pad) * dpr * sy))
    });
    const frame = {
      // Os átomos, a projeção na tela, a posição do olho e a distância da câmera.
      ...view,
      bounds,
      shadePixel: createPixelShader(target.surface, eyeX, Dc),
      shadeSolidPixel: createSolidShader(target.surface, eyeX, Dc, bg, view.radius),
      // Esferas e cilindros desenhados, à espera da cor (shadeSolids).
      solids: [],
      surface: target.surface,
      // Tamanho do buffer e escala dele em relação ao canvas.
      rw,
      rh,
      sx,
      sy,
      dpr
    };
    const scene = describeScene(V, view);
    if (scene.mesh) renderPotentialMesh(V, scene.mesh, frame);
    else {
      renderSolids(frame, scene);
      shadeSolids(frame);
      // As gotas atrás da nuvem, a nuvem e as gotas na frente dela.
      const layers = scene.cloud && cloudLayers(frame, scene.cloud);
      for (const lobe of scene.lobes) blendLobe(frame, lobe, layers?.front);
      if (layers) {
        blendCloud(frame, layers, scene.cloud);
        for (const lobe of scene.lobes) blendLobe(frame, lobe, layers.front, true);
      }
    }
    if (scene.sectors.length) renderAngleSectors(V, frame, scene.sectors);
    if (scene.planes) renderSymmetryPlanes(V, frame);
    const shown = { ...view, angles: scene.sectors };
    if (rasterOnly) return shown;
    bufferContext.putImageData(img, 0, 0);
    ctx.setTransform(1, 0, 0, 1, 0, 0);
    ctx.drawImage(buffer, 0, 0, pw, ph);
    drawOver([shown], target);
  }

  /* Esquece os canvases do anáglifo de um alvo (ao desligar o modo estéreo). */
  function releaseStereoTargets(target) {
    stereoRenderTargets.delete(target);
  }
  return Object.freeze({
    draw3Now,
    create3DRenderTarget,
    prepareGpu: gpu.prepare,
    get usesGpu() {
      return gpu.ready;
    },
    drawPotentialLegend: target => drawPotentialLegend(V, target),
    releaseStereoTargets
  });
}
