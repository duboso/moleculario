// O desenho da estrutura em primitivas (textos, pontos, linhas e cunhas), em px da tela. O canvas do editor e o SVG
// exportado saem das mesmas primitivas. `ctx` serve só para medir os textos.
import { hasUnusualHydrogens, lonePairCount } from '../../modules/chemistry.js';
import { BL, PI } from '../../modules/constants.js';
import { EL, symbolParts } from '../../modules/elements.js';
import { HYDROGEN_BOND_LENGTH, hydrogenDirections } from '../../modules/hydrogen-directions.js';
import { crossingOf } from '../../modules/layout2d/cage-view.js';
import { resonanceHybrid } from '../../modules/resonance.js';
import { isShownByDepth } from '../../modules/wedges.js';
import {
  chargePlace,
  curveDirections,
  dashes,
  delocalizationPaths,
  pathPoints,
  sideOfLine
} from '../resonance-lines.js';

/* Direção do hidrogênio do rótulo, na tela: à direita ou à esquerda do símbolo, do lado oposto ao das ligações. Se uma
   ligação passaria por cima dele nos dois lados (N no meio de uma cadeia em zigue-zague), acima ou abaixo. */
const LABEL_H_CLEARANCE = PI / 4;
// Num átomo sozinho destes elementos, o H vem antes, como nas fórmulas: H₂O, H₂S, HCl, H₃O⁺; um ânion fica como OH⁻.
const HYDROGEN_FIRST = new Set(['O', 'S', 'Se', 'Te', 'F', 'Cl', 'Br', 'I']);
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

// Cosseno do ângulo, em volta do canto superior direito, em que uma ligação encosta na carga.
const CHARGE_CORNER = Math.cos(PI / 4);
// A carga como aparece no rótulo: +, 2−.
const chargeText = q => (Math.abs(q) > 1 ? Math.abs(q) : '') + (q > 0 ? '+' : '−');
// Em relação ao tamanho da letra: distância da linha tracejada do híbrido ao centro de um símbolo e tamanho da carga escrita
// ao lado dela.
const HYBRID_LABEL_CLEARANCE = 0.68;
const HYBRID_CHARGE_SIZE = 0.8;
// Em comprimentos de ligação: a folga de cada lado da ligação que passa na frente de outra, numa gaiola em perspectiva, e a
// distância do centro do hexágono regular a um lado.
const CROSSING_MARGIN = 0.1;
const RING_APOTHEM = Math.sqrt(3) / 2;
// Menor distância entre as linhas de uma dupla de anel em perspectiva, em relação à usual.
const NARROWEST_DOUBLE = 0.75;
// Quanto a segunda linha de uma dupla é mais curta em cada ponta, em relação ao comprimento da ligação.
const DOUBLE_INSET = 0.14;
// Nos átomos com profundidade, a linha engrossa para o leitor: `rate` por comprimento de ligação de profundidade, em escala exponencial,
// dentro dos limites `min` e `max` em relação à espessura usual.
const DEPTH_WIDTH = { rate: 0.65, min: 0.6, max: 3.3 };
// Limite da espessura das linhas de uma dupla ou tripla, salvo a de fora num anel, para que não se fundam.
const THICKEST_PARALLEL = 1.4;
const widthOfDepth = z =>
  Math.min(DEPTH_WIDTH.max, Math.max(DEPTH_WIDTH.min, Math.exp((DEPTH_WIDTH.rate * z) / BL)));
const NO_HYBRID = {
  systems: [],
  bonds: new Map(),
  rings: [],
  charges: [],
  carriers: new Set(),
  lonePairs: new Map(),
  paths: []
};

export function createDepiction({ model, editor, view: { view, toS }, ctx }) {
  const { hasUnpairedElectron, hasCarbeneElectrons } = model;
  const positionOf = id => {
    const { x, y } = model.amap.get(id);
    return toS(x, y);
  };
  // A profundidade dos átomos nos desenhos em perspectiva. O layout só a dá aos sistemas de anéis e aos ligados diretamente a
  // eles; os outros, e os desenhados depois à mão, ficam na do átomo mais próximo que a tem, contando as ligações.
  let depths = { revision: null, byAtom: new Map() };
  function depthOf({ id }) {
    if (depths.revision !== model.revision) {
      const byAtom = new Map(model.mol.atoms.filter(({ z }) => z !== undefined).map(a => [a.id, a.z]));
      for (const [known, z] of byAtom)
        for (const { n } of model.adj.get(known)) if (!byAtom.has(n)) byAtom.set(n, z);
      depths = { revision: model.revision, byAtom };
    }
    return depths.byAtom.get(id);
  }
  const hasDepth = a => depthOf(a) !== undefined;
  // O híbrido de ressonância à mostra (resonance.js) e os caminhos da linha tracejada; só mudam com a molécula.
  let resonance = { revision: null, hybrid: NO_HYBRID };
  function shownHybrid() {
    if (!editor.showResonance) return NO_HYBRID;
    if (resonance.revision !== model.revision) {
      const hybrid = resonanceHybrid(model.mol),
        ends = new Map(model.mol.bonds.map(({ id, a, b }) => [id, [a, b]]));
      hybrid.paths = delocalizationPaths({
        ...hybrid,
        systems: hybrid.systems.map(bonds => bonds.map(id => ends.get(id))),
        element: id => model.amap.get(id).el,
        position: positionOf,
        neighbors: neighborIds
      });
      resonance = { revision: model.revision, hybrid };
    }
    return resonance.hybrid;
  }
  const neighborIds = id => model.adj.get(id).map(({ n }) => n);
  // A carga mostrada em um átomo: a que se espalha pelo híbrido é escrita à parte.
  const shownCharge = a => (shownHybrid().carriers.has(a.id) ? 0 : a.q);
  // O elétron desemparelhado, se fica no átomo: o que se espalha é mostrado como as cargas.
  const showsUnpairedElectron = a => hasUnpairedElectron(a) && !shownHybrid().carriers.has(a.id);
  const hasLabel = a =>
    !(
      a.el === 'C' &&
      !shownCharge(a) &&
      !a.isotope &&
      model.adj.get(a.id).length > 0 &&
      (shownHybrid().carriers.has(a.id) || !hasUnusualHydrogens(a, a._bonds))
    );
  const labelFontSize = () => Math.max(11, Math.min(26, 17 * view.s));
  const bondLineWidth = () => Math.max(1.5, 2 * view.s);
  function hydrogenSide(a) {
    if (!model.adj.get(a.id)?.length && !(a.q < 0) && HYDROGEN_FIRST.has(a.el)) return 'left';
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
  // Direções dos hidrogênios mostrados como átomos ligados, por átomo; só mudam com a molécula.
  let hydrogens = { revision: null, directions: new Map() };
  function shownHydrogenDirections() {
    if (hydrogens.revision !== model.revision)
      hydrogens = {
        revision: model.revision,
        directions: hydrogenDirections(
          model.mol.atoms,
          id => (model.adj.get(id) || []).map(edge => edge.n),
          BL
        )
      };
    return hydrogens.directions;
  }
  const hydrogenAngles = a =>
    editor.showHydrogens && a._h
      ? (shownHydrogenDirections().get(a.id) || []).map(angle => angle + view.r)
      : [];
  // As cunhas do desenho: { bonds, hydrogens }, por ligação e, com os hidrogênios à mostra, por centro.
  // Onde a profundidade já mostra a configuração, só ficam as postas pelo usuário.
  function drawnWedges() {
    const { bonds, hydrogens } = editor.showHydrogens
        ? model.wedgesShowingHydrogens(shownHydrogenDirections())
        : { bonds: model.wedges(), hydrogens: new Map() },
      byHand = new Set(model.mol.bonds.filter(({ stereoStyle }) => stereoStyle).map(({ id }) => id)),
      isNeeded = id => !isShownByDepth(model.amap.get(id), model.amap);
    return {
      bonds: new Map([...bonds].filter(([id, { center }]) => byHand.has(id) || isNeeded(center))),
      hydrogens: new Map([...hydrogens].filter(([id]) => isNeeded(id)))
    };
  }
  // Os hidrogênios de um átomo, quando estão à mostra: as primitivas das ligações e as letras. `style`: a cunha da
  // ligação, num centro com configuração.
  function hydrogenAtoms(a, x, y, fs, style = null) {
    const reach = BL * HYDROGEN_BOND_LENGTH * view.s,
      size = fs * 0.85,
      start = hasLabel(a) ? fs * 0.62 : 0,
      end = reach - size * 0.6,
      bonds = [],
      labels = [];
    for (const angle of hydrogenAngles(a)) {
      const cos = Math.cos(angle),
        sin = Math.sin(angle),
        ends = [x + cos * start, y + sin * start, x + cos * end, y + sin * end];
      if (style) bonds.push(...wedgePrimitives(...ends, fs, style, 5));
      else {
        const [x1, y1, x2, y2] = ends;
        bonds.push({ type: 'line', x1, y1, x2, y2, width: bondLineWidth() * widthOfDepth(depthOf(a) ?? 0) });
      }
      labels.push({
        text: 'H',
        x: x + cos * reach,
        y: y + sin * reach,
        size,
        align: 'center',
        el: 'H'
      });
    }
    return { bonds, labels };
  }
  function visibleLonePairs(a) {
    if (!editor.showLonePairs || a._valenceWarning || EL[a.el].metal) return 0;
    const bondSum = (model.adj.get(a.id) || []).reduce((sum, edge) => sum + edge.b.o, 0);
    const pairs = lonePairCount(a.el, a.q, bondSum, a._h || 0);
    // No híbrido, só os pares que ficam no átomo em todas as formas.
    return Math.max(0, pairs - (shownHybrid().lonePairs.get(a.id) ?? 0));
  }
  function lonePairAngles(a, count) {
    const [x, y] = toS(a.x, a.y),
      blocked = [];
    for (const edge of model.adj.get(a.id) || []) {
      const neighbor = model.amap.get(edge.n),
        [nx, ny] = toS(neighbor.x, neighbor.y);
      blocked.push({ angle: Math.atan2(ny - y, nx - x), half: 0 });
    }
    for (const angle of hydrogenAngles(a)) blocked.push({ angle, half: 0 });
    if (a._h > 0 && hasLabel(a) && !editor.showHydrogens) {
      const [sx, sy] = LABEL_H_SIDES[hydrogenSide(a)];
      blocked.push({ angle: Math.atan2(sy, sx), half: LABEL_H_HALF_ANGLE });
    }
    if (!blocked.length) return Array.from({ length: count }, (_, i) => -PI / 2 + (i * 2 * PI) / count);
    for (const block of blocked) block.angle = (block.angle + 2 * PI) % (2 * PI);
    blocked.sort((p, q) => p.angle - q.angle);
    const lines = hybridAngles(a);
    const sectors = blocked.map((block, i) => {
      const next = blocked[i + 1] || { ...blocked[0], angle: blocked[0].angle + 2 * PI },
        start = block.angle + block.half,
        size = Math.max(0, next.angle - next.half - start),
        // A linha tracejada passa por aqui.
        hasLine = lines.some(angle => (((angle - start) % (2 * PI)) + 2 * PI) % (2 * PI) < size);
      return { start, size, hasLine, pairs: 0 };
    });
    const spacing = sector => sector.size / (sector.pairs + 1),
      // Entre lugares iguais, o que a linha tracejada deixa livre e, depois, o mais alto.
      preference = sector => -Math.sin(sector.start + sector.size / 2) - (sector.hasLine ? 3 : 0);
    for (let i = 0; i < count; i++)
      sectors.reduce((best, sector) => {
        const gain = spacing(sector) - spacing(best);
        return gain > 1e-3 || (gain > -1e-3 && preference(sector) > preference(best) + 1e-3) ? sector : best;
      }).pairs++;
    return sectors.flatMap(sector =>
      Array.from({ length: sector.pairs }, (_, i) => sector.start + (i + 1) * spacing(sector))
    );
  }
  // Pontos dos pares livres e do elétron desemparelhado de um átomo, em volta do símbolo (ou do vértice, num carbono sem rótulo).
  // Os dois elétrons de um carbeno ou nitreno ficam lado a lado, sempre à mostra e maiores que um par livre.
  function lonePairDots(a, x, y, fs) {
    const unpaired = showsUnpairedElectron(a),
      carbene = hasCarbeneElectrons(a),
      pairs = Math.max(visibleLonePairs(a), carbene ? 1 : 0);
    if (!pairs && !unpaired) return [];
    let halfWidth = 0,
      halfHeight = 0;
    if (hasLabel(a)) {
      ctx.save();
      ctx.font = '600 ' + fs + 'px system-ui,sans-serif';
      halfWidth = ctx.measureText(symbolParts(a.el)[0]).width / 2;
      halfHeight = fs * 0.37;
      ctx.restore();
    }
    const rx = halfWidth + fs * 0.26,
      ry = halfHeight + fs * 0.26,
      halfGap = fs * 0.15,
      r = Math.max(1, fs * 0.075),
      { el } = a;
    return lonePairAngles(a, pairs + (unpaired ? 1 : 0)).flatMap((angle, k) => {
      const cos = Math.cos(angle),
        sin = Math.sin(angle),
        distance = 1 / Math.hypot(cos / rx, sin / ry);
      return (unpaired && k === 0 ? [0] : [-halfGap, halfGap]).map(offset => ({
        x: x + cos * distance - sin * offset,
        y: y + sin * distance + cos * offset,
        // Sozinho, o ponto precisa ser maior para não se perder.
        r: (unpaired || carbene) && k === 0 ? r * 1.5 : r,
        el
      }));
    });
  }
  // Se, num átomo do híbrido de ressonância, uma ligação, a linha tracejada ou a carga do grupo ocupa o canto da carga do
  // átomo, sem H no rótulo que a afaste.
  function isChargeCornerTaken(a) {
    const { bonds, charges } = shownHybrid(),
      edges = model.adj.get(a.id) || [];
    if (charges.some(({ center }) => center === a.id)) return true;
    if ((a._h > 0 && !editor.showHydrogens) || !edges.some(({ b }) => bonds.has(b.id))) return false;
    return [...bondAngles(a), ...hybridAngles(a)].some(angle => Math.cos(angle + PI / 4) > CHARGE_CORNER);
  }
  // Direções, na tela, das ligações de um átomo.
  function bondAngles(a) {
    const [x, y] = toS(a.x, a.y);
    return (model.adj.get(a.id) || []).map(({ n }) => {
      const neighbor = model.amap.get(n),
        [nx, ny] = toS(neighbor.x, neighbor.y);
      return Math.atan2(ny - y, nx - x);
    });
  }
  // Direção da carga de um átomo com os hidrogênios à mostra ou com o canto superior direito ocupado: o meio do maior
  // espaço livre e, no empate, o mais perto desse canto.
  function chargeAngle(a, hydrogens) {
    const dots = visibleLonePairs(a) + (showsUnpairedElectron(a) ? 1 : 0),
      taken = [...hydrogens, ...hybridAngles(a), ...(dots ? lonePairAngles(a, dots) : []), ...bondAngles(a)]
        .map(angle => (angle + 4 * PI) % (2 * PI))
        .sort((p, q) => p - q),
      gaps = taken.map((start, i) => ({ start, size: (taken[i + 1] ?? taken[0] + 2 * PI) - start })),
      widest = Math.max(...gaps.map(({ size }) => size)),
      // Quanto a direção se aproxima do canto superior direito.
      preference = angle => Math.cos(angle + PI / 4);
    return gaps
      .filter(({ size }) => size > widest - 0.1)
      .map(({ start, size }) => start + size / 2)
      .reduce((best, angle) => (preference(angle) > preference(best) + 1e-6 ? angle : best));
  }
  function labelLayout(a, x, y, fs) {
    const mainFont = '600 ' + fs + 'px system-ui,sans-serif',
      subFont = '600 ' + fs * 0.7 + 'px system-ui,sans-serif';
    const { el } = a,
      runs = [];
    ctx.save();
    try {
      ctx.font = mainFont;
      const [letters, number] = symbolParts(a.el),
        elementWidth = ctx.measureText(letters).width,
        massWidth = (() => {
          if (!a.isotope) return 0;
          ctx.font = subFont;
          return ctx.measureText(String(a.isotope)).width;
        })(),
        left = x - elementWidth / 2 - massWidth;
      let right = x + elementWidth / 2;
      runs.push({ text: letters, x, y, size: fs, align: 'center', el });
      if (number) {
        runs.push({ text: number, x: right, y: y - fs * 0.32, size: fs * 0.7, align: 'left', el });
        ctx.font = subFont;
        right += ctx.measureText(number).width;
      }
      if (a.isotope)
        runs.push({
          text: String(a.isotope),
          x: x - elementWidth / 2,
          y: y - fs * 0.32,
          size: fs * 0.7,
          align: 'right',
          el
        });
      if (a._h > 0 && !editor.showHydrogens) {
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
          runs.push({ text: 'H', x, y: hydrogenY, size: fs, align: 'center', el });
          if (count)
            runs.push({
              text: count,
              x: x + hydrogenWidth / 2,
              y: hydrogenY + fs * 0.28,
              size: fs * 0.7,
              align: 'left',
              el
            });
        } else if (side === 'right') {
          runs.push({ text: 'H', x: right, y, size: fs, align: 'left', el });
          if (count)
            runs.push({
              text: count,
              x: right + hydrogenWidth,
              y: y + fs * 0.28,
              size: fs * 0.7,
              align: 'left',
              el
            });
          right += hydrogenWidth + countWidth;
        } else {
          if (count)
            runs.push({ text: count, x: left, y: y + fs * 0.28, size: fs * 0.7, align: 'right', el });
          runs.push({ text: 'H', x: left - countWidth, y, size: fs, align: 'right', el });
        }
      }
      if (shownCharge(a)) {
        const pushCharge = (x, y, align) =>
          runs.push({ text: chargeText(shownCharge(a)), x, y, size: fs * 0.7, align, el });
        const hydrogens = hydrogenAngles(a);
        if (hydrogens.length || isChargeCornerTaken(a)) {
          const angle = chargeAngle(a, hydrogens);
          pushCharge(x + Math.cos(angle) * fs * 0.95, y + Math.sin(angle) * fs * 0.85, 'center');
          return runs;
        }
        // Com pares livres à mostra, a carga se afasta para o canto, fora da coroa de pontos.
        const apart =
          (visibleLonePairs(a) > 0 || showsUnpairedElectron(a)) && (!a._h || hydrogenSide(a) !== 'right');
        const chargeX = right + (apart ? fs * 0.32 : 1),
          chargeY = y - fs * (apart ? 0.6 : 0.4);
        pushCharge(chargeX, chargeY, 'left');
      }
    } finally {
      ctx.restore();
    }
    return runs;
  }
  // Uma cunha de (sx, sy), a ponta, a (ex, ey): cheia ou com `strokes` traços.
  function wedgePrimitives(sx, sy, ex, ey, fs, style, strokes = 7) {
    const dx = ex - sx,
      dy = ey - sy,
      l = Math.hypot(dx, dy) || 1,
      wx = -dy / l,
      wy = dx / l,
      width = Math.max(5, fs * 0.34);
    if (style === 'solid')
      return [
        {
          type: 'fill',
          points: [
            [sx + wx, sy + wy],
            [ex + (wx * width) / 2, ey + (wy * width) / 2],
            [ex - (wx * width) / 2, ey - (wy * width) / 2]
          ]
        }
      ];
    return Array.from({ length: strokes }, (_, j) => {
      const t = (j + 1) / (strokes + 1),
        cx = sx + dx * t,
        cy = sy + dy * t,
        half = (width * t) / 2;
      return {
        type: 'line',
        x1: cx - wx * half,
        y1: cy - wy * half,
        x2: cx + wx * half,
        y2: cy + wy * half,
        width: Math.max(1, fs * 0.065)
      };
    });
  }
  const bondGap = () => Math.max(4, BL * 0.13 * view.s);
  // As medidas da linha tracejada do híbrido, para resonance-lines.js.
  function hybridGeometry(fs) {
    const labeled = id => hasLabel(model.amap.get(id));
    return {
      position: positionOf,
      neighbors: neighborIds,
      margin: 1.7 * bondLineWidth(),
      offset: bondGap,
      clearance: id => (labeled(id) ? fs * HYBRID_LABEL_CLEARANCE : 0),
      trim: id => (labeled(id) ? fs * 0.7 : 0)
    };
  }
  // As linhas tracejadas do híbrido.
  function delocalizationLines(fs) {
    const width = bondLineWidth(),
      geometry = hybridGeometry(fs);
    return shownHybrid().paths.flatMap(path =>
      dashes(pathPoints(path, geometry), path.closed, width * 2.4).flatMap(dash =>
        dash.slice(1).map(([x2, y2], k) => ({ type: 'line', x1: dash[k][0], y1: dash[k][1], x2, y2, width }))
      )
    );
  }
  // As cargas do híbrido, cada uma em um círculo, e os elétrons desemparelhados, como um ponto: no centro do anel ou ao lado
  // da linha tracejada, no átomo do meio. O sinal vai em traços, para ficar no centro exato do círculo. Devolve
  // { shapes, labels, dots }.
  function delocalizedCharges(fs) {
    const { charges, paths } = shownHybrid(),
      geometry = hybridGeometry(fs),
      size = fs * HYBRID_CHARGE_SIZE,
      width = Math.max(1, bondLineWidth() * 0.6),
      drawn = { shapes: [], labels: [], dots: [] };
    for (const { kind, charge, ring, center } of charges) {
      const amount = Math.abs(charge) > 1 ? String(Math.abs(charge)) : '',
        r = size * (kind === 'radical' ? 0.2 : amount ? 0.68 : 0.46);
      let x, y;
      if (ring) {
        const points = ring.map(positionOf);
        [x, y] = [0, 1].map(k => points.reduce((sum, point) => sum + point[k], 0) / points.length);
      } else {
        const { top, direction, angle } = chargePlace(paths, center, geometry),
          here = positionOf(center),
          // A distância em que o círculo cabe entre as ligações do setor e depois da curva.
          fits = (r + 1.5 * bondGap()) / Math.sin(Math.min(angle, PI) / 2),
          beyond = Math.hypot(top[0] - here[0], top[1] - here[1]) + r + 1.8 * bondLineWidth(),
          distance = Math.max(fits, beyond);
        [x, y] = here.map((value, k) => value + direction[k] * distance);
      }
      if (kind === 'radical') {
        drawn.dots.push({ x, y, r, el: 'C' });
        continue;
      }
      const half = size * (amount ? 0.19 : 0.25),
        signX = amount ? x + size * 0.3 : x,
        stroke = { type: 'line', width: width * 1.3 };
      drawn.shapes.push(
        { type: 'circle', x, y, r, width },
        { ...stroke, x1: signX - half, y1: y, x2: signX + half, y2: y }
      );
      if (charge > 0) drawn.shapes.push({ ...stroke, x1: signX, y1: y - half, x2: signX, y2: y + half });
      if (amount)
        drawn.labels.push({
          text: amount,
          x: x - size * 0.24,
          y,
          size: size * 0.85,
          align: 'center',
          el: 'C'
        });
    }
    return drawn;
  }
  // Direções, vistas do átomo, das curvas da linha tracejada em volta dele e da carga do grupo de que ele é o meio.
  function hybridAngles(a) {
    const { charges, paths } = shownHybrid(),
      geometry = hybridGeometry(labelFontSize()),
      directions = curveDirections(paths, a.id, geometry);
    if (charges.some(({ center }) => center === a.id))
      directions.push(chargePlace(paths, a.id, geometry).direction);
    return directions.map(([dx, dy]) => Math.atan2(dy, dx));
  }
  // Numa gaiola em perspectiva, a ligação de trás é interrompida onde outra passa na frente.
  const depthAlong = (from, to, t) => depthOf(from) + (depthOf(to) - depthOf(from)) * t;
  function passingInFront(b) {
    const A = model.amap.get(b.a),
      B = model.amap.get(b.b);
    if (!hasDepth(A) || !hasDepth(B)) return [];
    return model.mol.bonds.flatMap(other => {
      if ([other.a, other.b].some(id => id === b.a || id === b.b)) return [];
      const C = model.amap.get(other.a),
        D = model.amap.get(other.b);
      if (!hasDepth(C) || !hasDepth(D)) return [];
      const crossing = crossingOf(A, B, C, D);
      if (!crossing) return [];
      const front = depthAlong(C, D, crossing.u);
      if (front <= depthAlong(A, B, crossing.t)) return [];
      const extra = Math.max(0, widthOfDepth(front) - 1) * bondLineWidth();
      return [{ ends: [positionOf(C.id), positionOf(D.id)], order: other.o, extra }];
    });
  }
  // As linhas sem o trecho encoberto pelas ligações `front`.
  function interrupted(primitives, front) {
    const margin = BL * CROSSING_MARGIN * view.s;
    for (const { ends, order, extra } of front) {
      const [[cx, cy], [dx, dy]] = ends,
        length = Math.hypot(dx - cx, dy - cy) || 1,
        clear = margin + (order > 1 ? bondGap() / 2 : 0) + extra / 2,
        // Distância, com sinal, até a reta da ligação da frente.
        beside = (x, y) => ((x - cx) * (dy - cy) - (y - cy) * (dx - cx)) / length;
      primitives = primitives.flatMap(line => {
        if (line.type !== 'line') return [line];
        const { x1, y1, x2, y2 } = line,
          [from, to] = [beside(x1, y1), beside(x2, y2)];
        if (from * to > 0 && Math.min(Math.abs(from), Math.abs(to)) >= clear) return [line];
        const at = side => (side - from) / (to - from || 1e-9),
          [start, end] = [at(-clear), at(clear)].sort((p, q) => p - q),
          piece = (t, u) => ({
            ...line,
            x1: x1 + (x2 - x1) * t,
            y1: y1 + (y2 - y1) * t,
            x2: x1 + (x2 - x1) * u,
            y2: y1 + (y2 - y1) * u
          }),
          pieces = [];
        if (start > 0) pieces.push(piece(0, Math.min(1, start)));
        if (end < 1) pieces.push(piece(Math.max(0, end), 1));
        return pieces;
      });
    }
    return primitives;
  }
  // Um traço de pontas redondas com espessuras diferentes, como contorno preenchido.
  function taperedStroke({ x1, y1, x2, y2 }, width1, width2) {
    const angle = Math.atan2(y2 - y1, x2 - x1),
      cap = (x, y, width, start) =>
        Array.from({ length: 7 }, (_, k) => {
          const turn = start + (k * PI) / 6;
          return [x + (Math.cos(turn) * width) / 2, y + (Math.sin(turn) * width) / 2];
        });
    return {
      type: 'fill',
      points: [...cap(x1, y1, width1, angle + PI / 2), ...cap(x2, y2, width2, angle - PI / 2)]
    };
  }
  // As linhas de uma ligação com a espessura da profundidade em cada ponta.
  function tapered(primitives, b) {
    const A = model.amap.get(b.a),
      B = model.amap.get(b.b);
    if (!A || !B || !hasDepth(A) || !hasDepth(B)) return primitives;
    const [ax, ay] = positionOf(b.a),
      [bx, by] = positionOf(b.b),
      length2 = (bx - ax) ** 2 + (by - ay) ** 2 || 1,
      widthAt = (line, x, y) => {
        const t = ((x - ax) * (bx - ax) + (y - ay) * (by - ay)) / length2;
        return bondLineWidth() * Math.min(line.thickest ?? Infinity, widthOfDepth(depthAlong(A, B, t)));
      };
    return primitives.map(line =>
      line.type === 'line'
        ? taperedStroke(line, widthAt(line, line.x1, line.y1), widthAt(line, line.x2, line.y2))
        : line
    );
  }
  function bondGeometry(b, fs, wedge = null) {
    const lines = interrupted(bondLines(b, fs, wedge), passingInFront(b));
    return wedge ? lines : tapered(lines, b);
  }
  /* De que lado de uma dupla fora de anel fica a segunda linha: 1 ou -1, em relação à normal (-uy, ux) de A para B, no lado
     com mais vizinhos. 0 se as duas ficam centradas: sem vizinhos, com uma ponta livre e dois ligantes na outra (cetonas)
     ou entre duplas alinhadas (alenos). */
  function doubleSide(b, A, B) {
    const length = Math.hypot(B.x - A.x, B.y - A.y) || 1,
      sideOf = ({ x, y }) => ((B.x - A.x) * (y - A.y) - (B.y - A.y) * (x - A.x)) / length / BL,
      around = [A, B].map(({ id }) =>
        (model.adj.get(id) || [])
          .filter(edge => edge.b !== b)
          .map(edge => ({ order: edge.b.o, side: sideOf(model.amap.get(edge.n)) }))
      ),
      all = around.flat(),
      isAligned = ({ side }) => Math.abs(side) < 0.2;
    if (!all.length || all.some(other => other.order > 1 && isAligned(other))) return 0;
    if (around.some(list => !list.length) && all.length > 1) return 0;
    const balance = all.reduce((sum, other) => sum + (isAligned(other) ? 0 : Math.sign(other.side)), 0);
    // No empate, o lado de baixo ou, numa ligação vertical, o da direita.
    return (
      Math.sign(balance) ||
      (Math.abs(B.x - A.x) > 0.01 * length ? Math.sign(B.x - A.x) : Math.sign(A.y - B.y))
    );
  }
  function bondLines(b, fs, wedge) {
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
      // O número de um grupo R, no canto de cima à direita, afasta a ligação que sai por ali, na direção (dx, dy).
      numberRoom = (atom, dx, dy) => (symbolParts(atom.el)[1] && dx > 0.3 && dy < 0.25 ? fs * 0.38 : 0),
      // O espaço de uma letra, com a ponta arredondada de uma linha mais grossa; só é descontado se sobrar um traço.
      room = (atom, dx, dy) =>
        hasLabel(atom)
          ? fs * 0.7 +
            numberRoom(atom, dx, dy) +
            (Math.max(0, widthOfDepth(depthOf(atom) ?? 0) - 1) * bondLineWidth()) / 2
          : 0,
      [r1, r2] = [room(A, ux, uy), room(B, -ux, -uy)];
    if (len > r1 + r2 + 4) {
      x1 += ux * r1;
      y1 += uy * r1;
      x2 -= ux * r2;
      y2 -= uy * r2;
    }
    const lineWidth = bondLineWidth(),
      gap = bondGap(),
      primitives = [];
    const line = (x1, y1, x2, y2, thickest = b.o > 1 && !b._c ? THICKEST_PARALLEL : Infinity) =>
      primitives.push({ type: 'line', x1, y1, x2, y2, width: lineWidth, thickest });
    // Uma linha une os átomos, e a outra, mais curta do lado dos vizinhos, fica ao lado, à distância `side` (com sinal).
    const lineAndSecond = side => {
      const shorter = atom => (hasLabel(atom) || model.adj.get(atom.id).length < 2 ? 0 : len * DOUBLE_INSET),
        [s1, s2] = [shorter(A), shorter(B)];
      line(x1, y1, x2, y2, Infinity);
      line(
        x1 + ux * s1 + nx * side,
        y1 + uy * s1 + ny * side,
        x2 - ux * s2 + nx * side,
        y2 - uy * s2 + ny * side
      );
    };
    if (wedge) {
      const forward = b.a === wedge.center;
      primitives.push(
        ...(forward
          ? wedgePrimitives(x1, y1, x2, y2, fs, wedge.style)
          : wedgePrimitives(x2, y2, x1, y1, fs, wedge.style))
      );
    } else if (shownHybrid().bonds.has(b.id)) {
      // Só as linhas inteiras: a tracejada acompanha o grupo todo. A segunda, de uma tripla, vai do outro lado dela.
      const { bonds, paths } = shownHybrid();
      if (bonds.get(b.id) === 2) lineAndSecond(-sideOfLine(paths, b.a, b.b) * gap);
      else line(x1, y1, x2, y2);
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
        sh = DOUBLE_INSET,
        dx = x2 - x1,
        dy = y2 - y1;
      if (hasDepth(A) && hasDepth(B)) {
        // Num anel visto em perspectiva, a linha de dentro se aproxima do centro na mesma proporção em todas as ligações,
        // sem encostar na de fora.
        const inward = bondGap() / (BL * RING_APOTHEM * view.s),
          along = sh - inward / 2,
          apart = inward * Math.abs((cx - x1) * nx + (cy - y1) * ny),
          // Metade do que a linha de fora tem a mais de espessura.
          extra = (Math.max(0, widthOfDepth(depthAlong(A, B, 0.5)) - 1) * lineWidth) / 2,
          push = sg * Math.max(0, NARROWEST_DOUBLE * gap + extra - apart),
          inner = (x, y, side) => [
            x + (cx - x) * inward + dx * along * side + nx * push,
            y + (cy - y) * inward + dy * along * side + ny * push
          ];
        line(...inner(x1, y1, 1), ...inner(x2, y2, -1), THICKEST_PARALLEL);
        return primitives;
      }
      line(
        x1 + dx * sh + nx * gap * sg,
        y1 + dy * sh + ny * gap * sg,
        x2 - dx * sh + nx * gap * sg,
        y2 - dy * sh + ny * gap * sg
      );
    } else if (doubleSide(b, A, B)) {
      // Como no benzeno.
      const extra =
        (Math.max(0, widthOfDepth(hasDepth(A) && hasDepth(B) ? depthAlong(A, B, 0.5) : 0) - 1) * lineWidth) /
        2;
      lineAndSecond(doubleSide(b, A, B) * (gap + extra));
    } else {
      line(x1 + (nx * gap) / 2, y1 + (ny * gap) / 2, x2 + (nx * gap) / 2, y2 + (ny * gap) / 2);
      line(x1 - (nx * gap) / 2, y1 - (ny * gap) / 2, x2 - (nx * gap) / 2, y2 - (ny * gap) / 2);
    }
    return primitives;
  }
  return Object.freeze({
    hasLabel,
    labelFontSize,
    bondLineWidth,
    bondGap,
    lonePairDots,
    labelLayout,
    drawnWedges,
    hydrogenAtoms,
    delocalizationLines,
    delocalizedCharges,
    bondGeometry
  });
}
