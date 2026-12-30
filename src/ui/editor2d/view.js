// A vista do editor 2D: posição, escala e giro da molécula no canvas, e o enquadramento.
import { BL } from '../../modules/constants.js';
import { $ } from '../dom.js';

/* `isNameKnown()`: se o nome da molécula atual já chegou do worker. */
export function createEditorView(model, canvas, isNameKnown) {
  // Tamanho do canvas, em px da página.
  const S2 = { w: 0, h: 0, dpr: 1 };
  const view = { s: 1, x: 0, y: 0, r: 0 };
  let viewFitPending = false,
    fitAwaitsName = null,
    // A vista deixada pelo último enquadramento, com a revisão da molécula, e o último tamanho visível do canvas.
    framed = null,
    lastSize = null;
  const toS = (x, y) => {
    const sx = x * view.s + view.x,
      sy = y * view.s + view.y,
      cx = S2.w / 2,
      cy = S2.h / 2,
      c = Math.cos(view.r),
      s = Math.sin(view.r),
      dx = sx - cx,
      dy = sy - cy;
    return [cx + dx * c - dy * s, cy + dx * s + dy * c];
  };
  const toM = (sx, sy) => {
    if (!Number.isFinite(view.s) || view.s <= 0) return [0, 0];
    const cx = S2.w / 2,
      cy = S2.h / 2,
      c = Math.cos(view.r),
      s = Math.sin(view.r),
      dx = sx - cx,
      dy = sy - cy;
    return [(cx + dx * c + dy * s - view.x) / view.s, (cy - dx * s + dy * c - view.y) / view.s];
  };
  function transformViewBetween(prevX, prevY, nextX, nextY, factor) {
    const [mx, my] = toM(prevX, prevY),
      nextScale = Math.max(0.2, Math.min(5, view.s * factor));
    const cx = S2.w / 2,
      cy = S2.h / 2,
      c = Math.cos(view.r),
      s = Math.sin(view.r),
      dx = nextX - cx,
      dy = nextY - cy;
    view.x = cx + dx * c + dy * s - mx * nextScale;
    view.y = cy - dx * s + dy * c - my * nextScale;
    view.s = nextScale;
  }
  // Faixas do canvas 2D cobertas pelo que flutua sobre ele: a barra de ferramentas em cima; as ações e a faixa de
  // informação embaixo. Juntas, nunca tiram mais de 65% da altura, para a molécula não ficar minúscula.
  function canvasOverlayInsets() {
    const wrap = canvas.parentElement.getBoundingClientRect();
    if (wrap.height <= 0) return { top: 0, bottom: 0 };
    let top = 0,
      bottom = 0;
    const toolbar = $('.panel-2d .toolbar').getBoundingClientRect();
    if (toolbar.height > 0) top = Math.max(0, toolbar.bottom - wrap.top);
    for (const element of [$('.panel-2d .canvas-controls'), $('#info2d')]) {
      const r = element.getBoundingClientRect();
      if (r.height > 0) bottom = Math.max(bottom, wrap.bottom - r.top);
    }
    const limit = wrap.height * 0.65;
    if (top + bottom > limit) {
      const k = limit / (top + bottom);
      top *= k;
      bottom *= k;
    }
    return { top, bottom };
  }
  // overlays: desconta as faixas cobertas (falso na exportação, que desenha sem a interface por cima).
  function fitView(force = false, overlays = true) {
    const rect = canvas.parentElement.getBoundingClientRect();
    if (S2.w <= 0 || S2.h <= 0 || (!force && (rect.width <= 0 || rect.height <= 0))) {
      viewFitPending = true;
      return;
    }
    viewFitPending = false;
    const remember = () => {
      if (overlays) framed = { ...view, revision: model.revision };
    };
    if (!model.mol.atoms.length) {
      view.s = 1;
      view.x = S2.w / 2;
      view.y = S2.h / 2;
      remember();
      return;
    }
    let x0 = 1e9,
      y0 = 1e9,
      x1 = -1e9,
      y1 = -1e9;
    for (const a of model.mol.atoms) {
      x0 = Math.min(x0, a.x);
      x1 = Math.max(x1, a.x);
      y0 = Math.min(y0, a.y);
      y1 = Math.max(y1, a.y);
    }
    const rawW = x1 - x0 + BL * 2.2,
      rawH = y1 - y0 + BL * 2.2,
      cos = Math.abs(Math.cos(view.r)),
      sin = Math.abs(Math.sin(view.r));
    const w = cos * rawW + sin * rawH,
      h = sin * rawW + cos * rawH;
    const { top, bottom } = overlays ? canvasOverlayInsets() : { top: 0, bottom: 0 },
      shift = (top - bottom) / 2;
    view.s = Math.min(S2.w / w, (S2.h - top - bottom) / h, 1.5);
    // O centro da molécula vai para o meio da faixa livre: deslocamento vertical na tela, desfeito da rotação da vista.
    view.x = S2.w / 2 + shift * Math.sin(view.r) - ((x0 + x1) / 2) * view.s;
    view.y = S2.h / 2 + shift * Math.cos(view.r) - ((y0 + y1) / 2) * view.s;
    remember();
    if (overlays) fitAwaitsName = isNameKnown() ? null : { ...view };
  }
  /* Se todos os átomos aparecem na parte livre do canvas. */
  function showsWhole() {
    const { top, bottom } = canvasOverlayInsets();
    return model.mol.atoms.every(({ x, y }) => {
      const [sx, sy] = toS(x, y);
      return sx >= 0 && sx <= S2.w && sy >= top && sy <= S2.h - bottom;
    });
  }
  const isView = saved => ['s', 'x', 'y', 'r'].every(key => view[key] === saved[key]);
  // Uma estrutura nova é enquadrada antes de o nome chegar do worker, e só então se sabe quanto do canvas ele cobre. Uma
  // edição ou um movimento da vista nesse meio-tempo cancela o novo enquadramento.
  function refitForName() {
    if (!fitAwaitsName) return false;
    const awaited = fitAwaitsName;
    fitAwaitsName = null;
    if (!isView(awaited)) return false;
    fitView();
    return true;
  }
  function forgetAwaitedName() {
    fitAwaitsName = null;
  }
  /* O canvas mudou de tamanho. O enquadramento que faltou, porque ele estava oculto, é feito, e o que ainda está como ficou
     é refeito. Depois de uma edição ou de um movimento da vista, o que estava no centro continua nele. */
  function adaptToSize() {
    const { w, h } = S2;
    if (w <= 0 || h <= 0) return;
    const previous = lastSize ?? { w, h },
      isResized = previous.w !== w || previous.h !== h;
    lastSize = { w, h };
    if (viewFitPending || (isResized && framed?.revision === model.revision && isView(framed))) fitView();
    else if (isResized) {
      view.x += (w - previous.w) / 2;
      view.y += (h - previous.h) / 2;
    }
  }
  /* Chama `draw` com a molécula enquadrada num canvas de outro tamanho, sem a interface por cima, e volta à vista atual. */
  function withExportView(width, height, draw) {
    const size = { ...S2 },
      saved = { ...view },
      pending = viewFitPending;
    Object.assign(S2, { w: width, h: height });
    try {
      fitView(true, false);
      return draw();
    } finally {
      Object.assign(S2, size);
      Object.assign(view, saved);
      viewFitPending = pending;
    }
  }
  return Object.freeze({
    view,
    S2,
    toS,
    toM,
    transformViewBetween,
    fitView,
    showsWhole,
    adaptToSize,
    refitForName,
    forgetAwaitedName,
    withExportView
  });
}
