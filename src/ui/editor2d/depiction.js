// O desenho da estrutura em primitivas (textos, pontos, linhas e cunhas), em px da tela. O canvas do editor e o SVG
// exportado saem das mesmas primitivas. `ctx` serve só para medir os textos.
import { hasUnusualHydrogens, lonePairCount } from '../../modules/chemistry.js';
import { BL, PI } from '../../modules/constants.js';
import { EL } from '../../modules/elements.js';
import { labelColor } from '../colors.js';

/* Direção do hidrogênio do rótulo, na tela: à direita ou à esquerda do símbolo, do lado oposto ao das ligações. Se uma
   ligação passaria por cima dele nos dois lados (N no meio de uma cadeia em zigue-zague), acima ou abaixo. */
const LABEL_H_CLEARANCE = PI / 4;
const LABEL_H_SIDES = {
  right: [1, 0],
  left: [-1, 0],
  up: [0, -1],
  down: [0, 1]
};
/* Direções (ângulos na tela) de `count` pares livres: cada um vai para o setor livre que ainda dá o maior espaço, e os
   pares de um mesmo setor ficam igualmente espaçados. Ocupam espaço as ligações e o H do rótulo; no empate, vence o
   setor mais ao alto. */
const LABEL_H_HALF_ANGLE = PI / 6;
// Contorno branco do rótulo e dos pares livres, em px: separa-os de uma ligação que passe por trás.
export const LABEL_HALO = 1;
// Distância entre o símbolo e o hidrogênio acima ou abaixo dele, em relação ao tamanho da letra.
const LABEL_H_STACK = 0.88;
// Acima do símbolo, o índice do H precisa de mais espaço, para não encostar no símbolo nem na carga.
const LABEL_H_STACK_ABOVE_COUNT = 1.1;

export function createDepiction({ model, editor, view: { view, toS }, ctx }) {
  const { hasUnpairedElectron, hasCarbeneElectrons } = model;
  const hasLabel = a =>
    !(
      a.el === 'C' &&
      a.q === 0 &&
      !a.isotope &&
      model.adj.get(a.id).length > 0 &&
      !hasUnusualHydrogens(a, a._bonds)
    );
  const labelFontSize = () => Math.max(11, Math.min(26, 17 * view.s));
  const bondLineWidth = () => Math.max(1.5, 2 * view.s);
  function hydrogenSide(a) {
    const [x, y] = toS(a.x, a.y),
      bonds = (model.adj.get(a.id) || []).map(edge => {
        const neighbor = model.amap.get(edge.n),
          [nx, ny] = toS(neighbor.x, neighbor.y),
          length = Math.hypot(nx - x, ny - y) || 1;
        return [(nx - x) / length, (ny - y) / length];
      }),
      // Ângulo até a ligação mais próxima.
      clearance = side => {
        const [sx, sy] = LABEL_H_SIDES[side];
        return Math.min(
          PI,
          ...bonds.map(([bx, by]) => Math.acos(Math.max(-1, Math.min(1, bx * sx + by * sy))))
        );
      },
      opposite = bonds.reduce((sum, [bx]) => sum + bx, 0) > 1e-6 ? ['left', 'right'] : ['right', 'left'],
      free = opposite.find(side => clearance(side) > LABEL_H_CLEARANCE - 1e-6);
    return (
      free ||
      [...opposite, 'up', 'down'].reduce((best, side) =>
        clearance(side) > clearance(best) + 1e-6 ? side : best
      )
    );
  }
  function visibleLonePairs(a) {
    if (!editor.showLonePairs || a._valenceWarning || EL[a.el].metal) return 0;
    const bondSum = (model.adj.get(a.id) || []).reduce((sum, edge) => sum + edge.b.o, 0);
    return lonePairCount(a.el, a.q, bondSum, a._h || 0);
  }
  function lonePairAngles(a, count) {
    const [x, y] = toS(a.x, a.y),
      blocked = [];
    for (const edge of model.adj.get(a.id) || []) {
      const neighbor = model.amap.get(edge.n),
        [nx, ny] = toS(neighbor.x, neighbor.y);
      blocked.push({ angle: Math.atan2(ny - y, nx - x), half: 0 });
    }
    if (a._h > 0 && hasLabel(a)) {
      const [sx, sy] = LABEL_H_SIDES[hydrogenSide(a)];
      blocked.push({ angle: Math.atan2(sy, sx), half: LABEL_H_HALF_ANGLE });
    }
    if (!blocked.length) return Array.from({ length: count }, (_, i) => -PI / 2 + (i * 2 * PI) / count);
    for (const block of blocked) block.angle = (block.angle + 2 * PI) % (2 * PI);
    blocked.sort((p, q) => p.angle - q.angle);
    const sectors = blocked.map((block, i) => {
      const next = blocked[i + 1] || { ...blocked[0], angle: blocked[0].angle + 2 * PI },
        start = block.angle + block.half;
      return { start, size: Math.max(0, next.angle - next.half - start), pairs: 0 };
    });
    const spacing = sector => sector.size / (sector.pairs + 1),
      height = sector => -Math.sin(sector.start + sector.size / 2);
    for (let i = 0; i < count; i++)
      sectors.reduce((best, sector) => {
        const gain = spacing(sector) - spacing(best);
        return gain > 1e-3 || (gain > -1e-3 && height(sector) > height(best) + 1e-3) ? sector : best;
      }).pairs++;
    return sectors.flatMap(sector =>
      Array.from({ length: sector.pairs }, (_, i) => sector.start + (i + 1) * spacing(sector))
    );
  }
  // Pontos dos pares livres e do elétron desemparelhado de um átomo, em volta do símbolo (ou do vértice, num carbono sem rótulo).
  // Os dois elétrons de um carbeno ou nitreno ficam lado a lado, sempre à mostra e maiores que um par livre.
  function lonePairDots(a, x, y, fs) {
    const unpaired = hasUnpairedElectron(a),
      carbene = hasCarbeneElectrons(a),
      pairs = Math.max(visibleLonePairs(a), carbene ? 1 : 0);
    if (!pairs && !unpaired) return [];
    let halfWidth = 0,
      halfHeight = 0;
    if (hasLabel(a)) {
      ctx.save();
      ctx.font = '600 ' + fs + 'px system-ui,sans-serif';
      halfWidth = ctx.measureText(a.el).width / 2;
      halfHeight = fs * 0.37;
      ctx.restore();
    }
    const rx = halfWidth + fs * 0.26,
      ry = halfHeight + fs * 0.26,
      halfGap = fs * 0.15,
      r = Math.max(1, fs * 0.075),
      color = labelColor(a.el);
    return lonePairAngles(a, pairs + (unpaired ? 1 : 0)).flatMap((angle, k) => {
      const cos = Math.cos(angle),
        sin = Math.sin(angle),
        distance = 1 / Math.hypot(cos / rx, sin / ry);
      return (unpaired && k === 0 ? [0] : [-halfGap, halfGap]).map(offset => ({
        x: x + cos * distance - sin * offset,
        y: y + sin * distance + cos * offset,
        // Sozinho, o ponto precisa ser maior para não se perder.
        r: (unpaired || carbene) && k === 0 ? r * 1.5 : r,
        color
      }));
    });
  }
  function labelLayout(a, x, y, fs) {
    const mainFont = '600 ' + fs + 'px system-ui,sans-serif',
      subFont = '600 ' + fs * 0.7 + 'px system-ui,sans-serif';
    const color = labelColor(a.el),
      runs = [];
    ctx.save();
    try {
      ctx.font = mainFont;
      const elementWidth = ctx.measureText(a.el).width,
        massWidth = (() => {
          if (!a.isotope) return 0;
          ctx.font = subFont;
          return ctx.measureText(String(a.isotope)).width;
        })(),
        left = x - elementWidth / 2 - massWidth;
      let right = x + elementWidth / 2;
      runs.push({ text: a.el, x, y, size: fs, align: 'center', color });
      if (a.isotope)
        runs.push({
          text: String(a.isotope),
          x: x - elementWidth / 2,
          y: y - fs * 0.32,
          size: fs * 0.7,
          align: 'right',
          color
        });
      if (a._h > 0) {
        const side = hydrogenSide(a),
          count = a._h > 1 ? String(a._h) : '';
        ctx.font = mainFont;
        const hydrogenWidth = ctx.measureText('H').width;
        ctx.font = subFont;
        const countWidth = count ? ctx.measureText(count).width : 0;
        if (side === 'up' || side === 'down') {
          const hydrogenY =
            side === 'down'
              ? y + fs * LABEL_H_STACK
              : y - fs * (count ? LABEL_H_STACK_ABOVE_COUNT : LABEL_H_STACK);
          runs.push({ text: 'H', x, y: hydrogenY, size: fs, align: 'center', color });
          if (count)
            runs.push({
              text: count,
              x: x + hydrogenWidth / 2,
              y: hydrogenY + fs * 0.28,
              size: fs * 0.7,
              align: 'left',
              color
            });
        } else if (side === 'right') {
          runs.push({ text: 'H', x: right, y, size: fs, align: 'left', color });
          if (count)
            runs.push({
              text: count,
              x: right + hydrogenWidth,
              y: y + fs * 0.28,
              size: fs * 0.7,
              align: 'left',
              color
            });
          right += hydrogenWidth + countWidth;
        } else {
          if (count)
            runs.push({ text: count, x: left, y: y + fs * 0.28, size: fs * 0.7, align: 'right', color });
          runs.push({ text: 'H', x: left - countWidth, y, size: fs, align: 'right', color });
        }
      }
      if (a.q !== 0) {
        const charge = (Math.abs(a.q) > 1 ? Math.abs(a.q) : '') + (a.q > 0 ? '+' : '−');
        // Com pares livres à mostra, a carga se afasta para o canto, fora da coroa de pontos.
        const apart =
          (visibleLonePairs(a) > 0 || hasUnpairedElectron(a)) && (!a._h || hydrogenSide(a) !== 'right');
        const chargeX = right + (apart ? fs * 0.32 : 1),
          chargeY = y - fs * (apart ? 0.6 : 0.4);
        runs.push({ text: charge, x: chargeX, y: chargeY, size: fs * 0.7, align: 'left', color });
      }
    } finally {
      ctx.restore();
    }
    return runs;
  }
  function bondGeometry(b, fs, wedge = null) {
    const A = model.amap.get(b.a),
      B = model.amap.get(b.b);
    if (!A || !B) return [];
    let [x1, y1] = toS(A.x, A.y),
      [x2, y2] = toS(B.x, B.y);
    const len = Math.hypot(x2 - x1, y2 - y1);
    if (len < 1) return [];
    const ux = (x2 - x1) / len,
      uy = (y2 - y1) / len,
      nx = -uy,
      ny = ux,
      rr = fs * 0.7;
    if (len > 2 * rr + 4) {
      if (hasLabel(A)) {
        x1 += ux * rr;
        y1 += uy * rr;
      }
      if (hasLabel(B)) {
        x2 -= ux * rr;
        y2 -= uy * rr;
      }
    }
    const lineWidth = bondLineWidth(),
      gap = Math.max(4, BL * 0.13 * view.s),
      primitives = [];
    const line = (x1, y1, x2, y2, width = lineWidth) =>
      primitives.push({ type: 'line', x1, y1, x2, y2, width });
    const fill = points => primitives.push({ type: 'fill', points });
    if (wedge) {
      const forward = b.a === wedge.center,
        sx = forward ? x1 : x2,
        sy = forward ? y1 : y2,
        ex = forward ? x2 : x1,
        ey = forward ? y2 : y1,
        dx = ex - sx,
        dy = ey - sy,
        l = Math.hypot(dx, dy) || 1,
        wx = -dy / l,
        wy = dx / l,
        width = Math.max(5, fs * 0.34);
      if (wedge.style === 'solid') {
        fill([
          [sx + wx, sy + wy],
          [ex + (wx * width) / 2, ey + (wy * width) / 2],
          [ex - (wx * width) / 2, ey - (wy * width) / 2]
        ]);
      } else {
        for (let j = 1; j <= 7; j++) {
          const t = j / 8,
            cx = sx + dx * t,
            cy = sy + dy * t,
            w = width * t;
          line(
            cx - (wx * w) / 2,
            cy - (wy * w) / 2,
            cx + (wx * w) / 2,
            cy + (wy * w) / 2,
            Math.max(1, fs * 0.065)
          );
        }
      }
    } else if (b.o === 1) line(x1, y1, x2, y2);
    else if (b.o === 4)
      for (const k of [-1.5, -0.5, 0.5, 1.5]) {
        const side = k * gap * 0.8;
        line(x1 + nx * side, y1 + ny * side, x2 + nx * side, y2 + ny * side);
      }
    else if (b.o === 3) {
      line(x1, y1, x2, y2);
      line(x1 + nx * gap, y1 + ny * gap, x2 + nx * gap, y2 + ny * gap);
      line(x1 - nx * gap, y1 - ny * gap, x2 - nx * gap, y2 - ny * gap);
    } else if (b._c) {
      line(x1, y1, x2, y2);
      const [cx, cy] = toS(b._c[0], b._c[1]),
        sg = (cx - (x1 + x2) / 2) * nx + (cy - (y1 + y2) / 2) * ny >= 0 ? 1 : -1,
        sh = 0.14,
        dx = x2 - x1,
        dy = y2 - y1;
      line(
        x1 + dx * sh + nx * gap * sg,
        y1 + dy * sh + ny * gap * sg,
        x2 - dx * sh + nx * gap * sg,
        y2 - dy * sh + ny * gap * sg
      );
    } else {
      line(x1 + (nx * gap) / 2, y1 + (ny * gap) / 2, x2 + (nx * gap) / 2, y2 + (ny * gap) / 2);
      line(x1 - (nx * gap) / 2, y1 - (ny * gap) / 2, x2 - (nx * gap) / 2, y2 - (ny * gap) / 2);
    }
    return primitives;
  }
  return Object.freeze({ hasLabel, labelFontSize, bondLineWidth, lonePairDots, labelLayout, bondGeometry });
}
