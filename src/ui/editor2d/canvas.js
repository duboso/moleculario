// O canvas do editor 2D: grade, estrutura, seleção e o que acompanha o cursor durante um arrasto.
import { BL, MAX_BONDS, MAX_LAYOUT_ATOMS, PI } from '../../modules/constants.js';
import { drawEmptyHint } from '../empty-hint.js';
import { labelColor } from '../colors.js';
import { LABEL_HALO } from './depiction.js';
import { sketchColors } from './palette.js';

// As ferramentas em que um clique numa ligação faz algo.
const BOND_TOOLS = new Set(['draw', 'ring', 'erase']);

// A largura do contorno do destaque do nome, em px.
const NAME_MARK_EDGE = 2;

/* `isDark()`: se o editor está no modo escuro. */
export function createEditorCanvas({
  model,
  editor,
  canvas,
  ctx,
  view: { view, S2, toS, toM },
  depiction,
  construction,
  isDark
}) {
  const {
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
    } = depiction,
    { snapEnd, makeRingPlan } = construction;
  let draw2DFrame = 0,
    colors = sketchColors(false);
  // Rótulo, hidrogênios e pares livres.
  function drawLabel(a, x, y, fs, hydrogenWedge) {
    const hydrogens = hydrogenAtoms(a, x, y, fs, hydrogenWedge),
      runs = [...(hasLabel(a) ? labelLayout(a, x, y, fs) : []), ...hydrogens.labels],
      dots = lonePairDots(a, x, y, fs);
    paint(hydrogens.bonds);
    paintText(runs, dots);
  }
  // Textos e pontos. Os contornos vêm todos antes, para o de um trecho não apagar a borda do vizinho.
  function paintText(runs, dots = []) {
    const mode = isDark() ? 'dark' : 'light';
    ctx.save();
    ctx.strokeStyle = colors.paper;
    ctx.lineWidth = 2 * LABEL_HALO;
    ctx.lineJoin = 'round';
    ctx.textBaseline = 'middle';
    for (const outline of [true, false]) {
      for (const run of runs) {
        ctx.font = '600 ' + run.size + 'px system-ui,sans-serif';
        ctx.textAlign = run.align;
        ctx.fillStyle = labelColor(run.el, mode);
        if (outline) ctx.strokeText(run.text, run.x, run.y);
        else ctx.fillText(run.text, run.x, run.y);
      }
      for (const dot of dots) {
        ctx.fillStyle = labelColor(dot.el, mode);
        ctx.beginPath();
        ctx.arc(dot.x, dot.y, dot.r, 0, 2 * PI);
        if (outline) ctx.stroke();
        else ctx.fill();
      }
    }
    ctx.restore();
  }
  // Ligações e cunhas, já em primitivas.
  function paint(primitives) {
    if (!primitives.length) return;
    ctx.save();
    ctx.strokeStyle = colors.ink;
    ctx.fillStyle = colors.ink;
    for (const primitive of primitives) {
      if (primitive.type === 'fill') {
        ctx.beginPath();
        ctx.moveTo(primitive.points[0][0], primitive.points[0][1]);
        for (let i = 1; i < primitive.points.length; i++)
          ctx.lineTo(primitive.points[i][0], primitive.points[i][1]);
        ctx.closePath();
        ctx.fill();
      } else if (primitive.type === 'circle') {
        ctx.save();
        ctx.fillStyle = colors.paper;
        ctx.lineWidth = primitive.width;
        ctx.beginPath();
        ctx.arc(primitive.x, primitive.y, primitive.r, 0, 2 * PI);
        ctx.fill();
        ctx.stroke();
        ctx.restore();
      } else {
        ctx.lineWidth = primitive.width;
        ctx.beginPath();
        ctx.moveTo(primitive.x1, primitive.y1);
        ctx.lineTo(primitive.x2, primitive.y2);
        ctx.stroke();
      }
    }
    ctx.restore();
  }
  // Grade de guia em favo: lado BL e ligações em 30° + k·60°, a rede do layout 2D. Um vértice fica sobre o
  // primeiro átomo e uma aresta segue a primeira ligação dele, para a molécula cair sobre a grade; sem átomos,
  // parte da origem do modelo. Gira com a vista e some quando o lado fica pequeno demais para guiar.
  // `heldGrid` é o lugar em que ela fica depois que um átomo é movido, { x, y, rot }, até o desenho ser refeito.
  let heldGrid = null;
  function alignedGrid() {
    const anchor = model.mol.atoms[0] || { x: 0, y: 0 },
      edge = model.mol.atoms.length && model.adj.get(anchor.id)?.[0],
      other = edge && model.amap.get(edge.n),
      bondAngle = other ? Math.atan2(other.y - anchor.y, other.x - anchor.x) : PI / 6;
    return { x: anchor.x, y: anchor.y, rot: bondAngle - PI / 6 };
  }
  function holdGrid() {
    heldGrid ??= alignedGrid();
  }
  function alignGrid() {
    heldGrid = null;
  }
  function drawHexGrid(W, H) {
    if (BL * view.s < 12) return;
    // Sem ligações, a grade parte do átomo, para a primeira delas cair sobre ela.
    if (!editor.drag && !model.mol.bonds.length) alignGrid();
    const anchor = heldGrid ?? alignedGrid(),
      { rot } = anchor,
      c = Math.cos(rot),
      sn = Math.sin(rot),
      r3 = Math.sqrt(3);
    // Coordenadas locais: origem no átomo âncora, eixos girados por rot; nelas, a âncora é o vértice a 30° de um hexágono.
    const toLocal = (x, y) => {
      const dx = x - anchor.x,
        dy = y - anchor.y;
      return [dx * c + dy * sn, -dx * sn + dy * c];
    };
    const toScreen = (lx, ly) => toS(anchor.x + lx * c - ly * sn, anchor.y + lx * sn + ly * c);
    const corners = [toM(0, 0), toM(W, 0), toM(0, H), toM(W, H)].map(([x, y]) => toLocal(x, y));
    const lx0 = Math.min(...corners.map(p => p[0])) - 2 * BL,
      lx1 = Math.max(...corners.map(p => p[0])) + 2 * BL,
      ly0 = Math.min(...corners.map(p => p[1])) - 2 * BL,
      ly1 = Math.max(...corners.map(p => p[1])) + 2 * BL;
    const ox = (-BL * r3) / 2,
      oy = -BL / 2,
      dx = BL * r3,
      dy = 1.5 * BL;
    // Três arestas por hexágono (vértices 330°→30°→90°→150°) cobrem o favo sem repetir nenhuma.
    const vertex = [-PI / 6, PI / 6, PI / 2, (5 * PI) / 6].map(t => [BL * Math.cos(t), BL * Math.sin(t)]);
    ctx.save();
    ctx.strokeStyle = colors.grid;
    ctx.lineWidth = 1;
    ctx.beginPath();
    for (let j = Math.floor((ly0 - oy) / dy); j <= Math.ceil((ly1 - oy) / dy); j++) {
      const cy = oy + j * dy,
        shift = ox + (j * dx) / 2;
      for (let i = Math.floor((lx0 - shift) / dx); i <= Math.ceil((lx1 - shift) / dx); i++) {
        const cx = shift + i * dx;
        let [px, py] = toScreen(cx + vertex[0][0], cy + vertex[0][1]);
        ctx.moveTo(px, py);
        for (let k = 1; k < 4; k++) {
          [px, py] = toScreen(cx + vertex[k][0], cy + vertex[k][1]);
          ctx.lineTo(px, py);
        }
      }
    }
    ctx.stroke();
    ctx.restore();
  }
  function draw2D() {
    if (draw2DFrame) {
      cancelAnimationFrame(draw2DFrame);
      draw2DFrame = 0;
    }
    draw2DNow();
  }
  function queueDraw2D() {
    if (draw2DFrame) return;
    draw2DFrame = requestAnimationFrame(() => {
      draw2DFrame = 0;
      draw2DNow();
    });
  }
  /* Destaque do trecho do nome, por baixo da estrutura: uma faixa sobre as ligações entre os átomos dele e um disco em
     cada átomo, em cor opaca, para que as sobreposições não escureçam. O contorno, no modo escuro, é a mesma forma um
     pouco maior, por baixo. */
  function drawNameHighlight(fs) {
    const radius = Math.max(10, fs * 0.72);
    if (colors.nameMarkEdge) fillNameHighlight(colors.nameMarkEdge, radius + NAME_MARK_EDGE);
    fillNameHighlight(colors.nameMark, radius);
  }
  function fillNameHighlight(color, radius) {
    ctx.save();
    ctx.fillStyle = ctx.strokeStyle = color;
    ctx.lineWidth = radius * 2;
    ctx.beginPath();
    for (const bond of model.mol.bonds)
      if (editor.nameHighlightAtoms.has(bond.a) && editor.nameHighlightAtoms.has(bond.b))
        for (const [id, step] of [
          [bond.a, 'moveTo'],
          [bond.b, 'lineTo']
        ]) {
          const atom = model.amap.get(id);
          ctx[step](...toS(atom.x, atom.y));
        }
    ctx.stroke();
    for (const id of editor.nameHighlightAtoms) {
      const atom = model.amap.get(id);
      if (!atom) continue;
      ctx.beginPath();
      ctx.arc(...toS(atom.x, atom.y), radius, 0, 2 * PI);
      ctx.fill();
    }
    ctx.restore();
  }
  /* O anel que um clique poria onde o mouse está, em cinza translúcido: só as ligações novas. */
  function drawRingPreview() {
    const { tool, ringSel, pointer, drag, notice } = editor;
    if (tool !== 'ring' || !ringSel.n || !pointer || notice) return;
    // Um arrasto não põe o anel.
    if (drag && (drag.type !== 'tool' || drag.moved)) return;
    const { a: ha, b: hb } = hitTarget(...pointer),
      plan = makeRingPlan({ ha, hb }, ...toM(...pointer));
    if (
      !plan ||
      model.mol.atoms.length + plan.newAtoms > MAX_LAYOUT_ATOMS ||
      model.mol.bonds.length + plan.newBonds > MAX_BONDS
    )
      return;
    const points = plan.vertices.map(({ atom, x, y }) => (atom ? toS(atom.x, atom.y) : toS(x, y))),
      center = [0, 1].map(axis => points.reduce((sum, point) => sum + point[axis], 0) / points.length),
      // Pontos da segunda linha das duplas, por dentro do anel.
      apothem = Math.hypot(...center.map((c, axis) => c - (points[0][axis] + points[1][axis]) / 2)),
      inner = points.map(point => point.map((p, axis) => p + ((center[axis] - p) * bondGap()) / apothem));
    ctx.save();
    // Um traçado só: as pontas que se encontram não escurecem.
    ctx.strokeStyle = colors.preview;
    ctx.lineJoin = 'round';
    ctx.beginPath();
    for (const { a, b, o, existing } of plan.edges) {
      if (existing) continue;
      for (const line of o === 2 ? [points, inner] : [points]) {
        ctx.moveTo(...line[a]);
        ctx.lineTo(...line[b]);
      }
    }
    ctx.stroke();
    ctx.restore();
  }
  function draw2DNow() {
    const W = S2.w,
      H = S2.h;
    if (!W) return;
    colors = sketchColors(isDark());
    ctx.setTransform(S2.dpr, 0, 0, S2.dpr, 0, 0);
    ctx.fillStyle = colors.paper;
    // Até a borda: o canvas, em px inteiros, pode passar um pouco do tamanho do painel.
    ctx.fillRect(0, 0, W + 1, H + 1);
    if (editor.showHexGrid) drawHexGrid(W, H);
    if (!model.mol.atoms.length && !editor.drag && !editor.notice)
      drawEmptyHint(ctx, 'Clique para desenhar ou busque uma molécula acima', {
        width: W,
        height: H,
        color: colors.hint,
        halo: colors.paper
      });
    const fs = labelFontSize();
    ctx.lineCap = 'round';
    ctx.lineWidth = bondLineWidth();
    ctx.strokeStyle = colors.ink;
    if (editor.nameHighlightAtoms) drawNameHighlight(fs);
    if (editor.hover && editor.hover.b) {
      ctx.save();
      ctx.strokeStyle = colors.hoverBond;
      ctx.lineWidth = 10 * Math.max(0.8, view.s);
      const A = model.amap.get(editor.hover.b.a),
        B = model.amap.get(editor.hover.b.b),
        [a1, a2] = toS(A.x, A.y),
        [b1, b2] = toS(B.x, B.y);
      ctx.beginPath();
      ctx.moveTo(a1, a2);
      ctx.lineTo(b1, b2);
      ctx.stroke();
      ctx.restore();
      ctx.strokeStyle = colors.ink;
    }
    drawRingPreview();
    const wedges = drawnWedges();
    for (const b of model.mol.bonds) paint(bondGeometry(b, fs, wedges.bonds.get(b.id)));
    paint(delocalizationLines(fs));
    const delocalized = delocalizedCharges(fs);
    paint(delocalized.shapes);
    paintText(delocalized.labels, delocalized.dots);
    for (const a of model.mol.atoms) {
      const [x, y] = toS(a.x, a.y);
      if (editor.hover && editor.hover.a === a) {
        ctx.fillStyle = colors.hoverAtom;
        ctx.beginPath();
        ctx.arc(x, y, atomRadius(), 0, 2 * PI);
        ctx.fill();
      }
      // O átomo escolhido só é marcado para quem usa o teclado; no toque e no mouse, ele é só de onde as teclas partem.
      if (editor.usesKeyboard && document.activeElement === canvas && a.id === editor.keyboardAtomId) {
        ctx.save();
        ctx.beginPath();
        ctx.arc(x, y, Math.max(15, fs * 0.95), 0, 2 * PI);
        ctx.strokeStyle = a.id === editor.keyboardBondStartId ? colors.bondStart : colors.focus;
        ctx.lineWidth = 2.5;
        ctx.setLineDash(a.id === editor.keyboardBondStartId ? [4, 3] : []);
        ctx.stroke();
        ctx.restore();
      }
      drawLabel(a, x, y, fs, wedges.hydrogens.get(a.id));
      if (a._valenceWarning) {
        const r = Math.max(6, fs * 0.28),
          wx = x - fs * 0.95,
          wy = y - fs * 0.72;
        ctx.save();
        ctx.fillStyle = colors.warning;
        ctx.beginPath();
        ctx.arc(wx, wy, r, 0, 2 * PI);
        ctx.fill();
        ctx.fillStyle = '#fff';
        ctx.font = 'bold ' + Math.max(10, fs * 0.62) + 'px system-ui';
        ctx.textAlign = 'center';
        ctx.textBaseline = 'middle';
        ctx.fillText('!', wx, wy + 0.5);
        ctx.restore();
      }
    }
    if (
      editor.drag &&
      editor.drag.type === 'tool' &&
      editor.drag.moved &&
      (editor.tool === 'draw' || editor.tool === 'atom')
    ) {
      const st = editor.drag.ha || null;
      let sx, sy;
      if (st) [sx, sy] = toS(st.x, st.y);
      else [sx, sy] = [editor.drag.sx, editor.drag.sy];
      const [mx, my] = toM(editor.drag.cur[0], editor.drag.cur[1]),
        sm = st ? [st.x, st.y] : toM(editor.drag.sx, editor.drag.sy);
      const tgt = hitAtom(editor.drag.cur[0], editor.drag.cur[1]);
      let ex, ey;
      if (tgt && tgt !== st) [ex, ey] = toS(tgt.x, tgt.y);
      else {
        const p = snapEnd(sm, mx, my);
        [ex, ey] = toS(p[0], p[1]);
      }
      ctx.save();
      ctx.setLineDash([5, 4]);
      ctx.strokeStyle = colors.drag;
      ctx.beginPath();
      ctx.moveTo(sx, sy);
      ctx.lineTo(ex, ey);
      ctx.stroke();
      ctx.restore();
      if (editor.angleSnapReleased) drawCursorTag(formatScreenAngle(ex - sx, ey - sy), editor.drag.cur, 0);
    }
    if (editor.drag && editor.drag.type === 'chain' && editor.drag.cur) drawChainCount(editor.drag);
  }
  // Número de carbonos que a cadeia em desenho acrescenta, ao lado do cursor; com Shift, também o ângulo livre.
  function drawChainCount(d) {
    const count = d.chainAtoms.length + (d.rootIsNew ? 1 : 0);
    if (!count) return;
    drawCursorTag(String(count), d.cur, 0);
    if (editor.angleSnapReleased) {
      const [x0, y0] = toS(d.chainStartX, d.chainStartY);
      drawCursorTag(formatScreenAngle(d.cur[0] - x0, d.cur[1] - y0), d.cur, 1);
    }
  }
  // Ângulo na tela, em graus de 0 a 359, contado no sentido anti-horário a partir da horizontal à direita.
  function formatScreenAngle(dx, dy) {
    const deg = Math.round((Math.atan2(-dy, dx) * 180) / PI);
    return (((deg % 360) + 360) % 360) + '°';
  }
  // Texto em negrito ao lado do cursor; row empilha os textos um abaixo do outro.
  function drawCursorTag(text, cur, row) {
    const x = cur[0] + 14,
      y = cur[1] + 16 + row * 16;
    ctx.save();
    ctx.font = 'bold 12px system-ui';
    ctx.textAlign = 'left';
    ctx.textBaseline = 'top';
    ctx.fillStyle = colors.focus;
    ctx.fillText(text, x, y);
    ctx.restore();
  }
  /* O raio, em px, em que o cursor pega um átomo: o do círculo de destaque. */
  const atomRadius = () => Math.max(12, labelFontSize() * 0.8);
  function hitAtom(sx, sy) {
    let best = null,
      bd = atomRadius();
    for (const a of model.mol.atoms) {
      const [x, y] = toS(a.x, a.y),
        d = Math.hypot(x - sx, y - sy);
      if (d < bd) {
        bd = d;
        best = a;
      }
    }
    return best;
  }
  /* Se (sx, sy) está no terço do meio da ligação, ao longo dela. */
  function isNearMiddle(b, sx, sy) {
    const A = model.amap.get(b.a),
      B = model.amap.get(b.b),
      [x1, y1] = toS(A.x, A.y),
      [x2, y2] = toS(B.x, B.y),
      along = ((sx - x1) * (x2 - x1) + (sy - y1) * (y2 - y1)) / ((x2 - x1) ** 2 + (y2 - y1) ** 2 || 1);
    return along > 1 / 3 && along < 2 / 3;
  }
  /* O átomo `a` ou a ligação `b` sob o cursor. O átomo tem preferência, menos no terço do meio de uma ligação dele com as
     ferramentas que agem em ligações: com o zoom afastado, as áreas de dois átomos vizinhos cobrem a ligação toda. */
  function hitTarget(sx, sy) {
    const a = hitAtom(sx, sy),
      b = hitBond(sx, sy);
    if (!a) return { a, b };
    const isBondWanted =
      BOND_TOOLS.has(editor.tool) && b && (b.a === a.id || b.b === a.id) && isNearMiddle(b, sx, sy);
    return isBondWanted ? { a: null, b } : { a, b: null };
  }
  function hitBond(sx, sy) {
    let best = null,
      bd = 8;
    for (const b of model.mol.bonds) {
      const A = model.amap.get(b.a),
        B = model.amap.get(b.b);
      if (!A || !B) continue;
      const [x1, y1] = toS(A.x, A.y),
        [x2, y2] = toS(B.x, B.y),
        dx = x2 - x1,
        dy = y2 - y1,
        l2 = dx * dx + dy * dy || 1;
      let t = ((sx - x1) * dx + (sy - y1) * dy) / l2;
      t = Math.max(0, Math.min(1, t));
      const d = Math.hypot(sx - (x1 + t * dx), sy - (y1 + t * dy));
      if (d < bd) {
        bd = d;
        best = b;
      }
    }
    return best;
  }
  return Object.freeze({ draw2D, queueDraw2D, hitAtom, hitTarget, holdGrid, alignGrid });
}
