// Exportação da estrutura 2D em SVG e PNG.
import { downloadFile, escapeMarkup, toast } from '../dom.js';
import { LABEL_HALO } from '../editor2d/depiction.js';
import { create2DCaption, draw2DCaption } from './caption.js';
import { downloadCanvasPng } from './png.js';

// Espaço entre a estrutura e a legenda.
const CAPTION_GAP = 24;
// Margem branca em volta do conteúdo das imagens 2D exportadas.
const EXPORT_MARGIN = 20;
const svgNumber = value => (Number.isFinite(value) ? String(Math.round(value * 1000) / 1000) : '0');
function whiteCanvas(width, height) {
  const canvas = document.createElement('canvas');
  canvas.width = Math.ceil(width);
  canvas.height = Math.ceil(height);
  const context = canvas.getContext('2d', { alpha: false });
  if (!context) throw new Error('Não foi possível criar o canvas de exportação.');
  context.fillStyle = '#fff';
  context.fillRect(0, 0, canvas.width, canvas.height);
  return { canvas, context };
}
// Retângulo ocupado pelo desenho (pixels que não são brancos).
function inkBounds(canvas) {
  const { width, height } = canvas,
    pixels = new Uint32Array(canvas.getContext('2d').getImageData(0, 0, width, height).data.buffer);
  let left = width,
    right = -1,
    top = height,
    bottom = -1;
  for (let y = 0, i = 0; y < height; y++)
    for (let x = 0; x < width; x++, i++) {
      if (pixels[i] === 0xffffffff) continue;
      if (x < left) left = x;
      if (x > right) right = x;
      if (y < top) top = y;
      bottom = y;
    }
  return right < 0
    ? { x: 0, y: 0, width, height }
    : { x: left, y: top, width: right - left + 1, height: bottom - top + 1 };
}
// Recorta o branco em volta da estrutura; a legenda, se houver, fica logo abaixo, com as duas centradas.
function crop2DImage({ canvas: drawing, ink, scale }, caption) {
  const margin = EXPORT_MARGIN * scale,
    captionTop = margin + ink.height + CAPTION_GAP * scale,
    contentWidth = caption ? Math.max(ink.width, caption.width * scale) : ink.width,
    contentBottom = caption ? captionTop + caption.height * scale : margin + ink.height,
    { canvas, context } = whiteCanvas(contentWidth + 2 * margin, contentBottom + margin),
    x = Math.round((canvas.width - ink.width) / 2);
  context.drawImage(drawing, ink.x, ink.y, ink.width, ink.height, x, margin, ink.width, ink.height);
  if (caption) {
    context.scale(scale, scale);
    draw2DCaption(context, caption, canvas.width / scale, captionTop / scale);
  }
  return canvas;
}

export function createImage2DExport({ model, editor2D, names, entry }) {
  const { view, depiction } = editor2D,
    { S2, toS } = view,
    { hasLabel, labelFontSize, lonePairDots, labelLayout, bondGeometry } = depiction;
  // Desenho da estrutura na vista atual, como função que monta o SVG de um recorte (em px da tela) na escala pedida.
  function create2DSvg() {
    if (!model.mol.atoms.length) throw new Error('Desenhe ou busque uma molécula antes de exportar.');
    const fs = labelFontSize(),
      parts = [];
    const line = (x1, y1, x2, y2, width) =>
      parts.push(
        '<line x1="' +
          svgNumber(x1) +
          '" y1="' +
          svgNumber(y1) +
          '" x2="' +
          svgNumber(x2) +
          '" y2="' +
          svgNumber(y2) +
          '" stroke="#222" stroke-width="' +
          svgNumber(width) +
          '" stroke-linecap="round"/>'
      );
    const wedges = model.wedges();
    for (const b of model.mol.bonds) {
      for (const primitive of bondGeometry(b, fs, wedges.get(b.id))) {
        if (primitive.type === 'fill') {
          const p = primitive.points;
          parts.push(
            '<path d="M ' +
              svgNumber(p[0][0]) +
              ' ' +
              svgNumber(p[0][1]) +
              ' L ' +
              svgNumber(p[1][0]) +
              ' ' +
              svgNumber(p[1][1]) +
              ' L ' +
              svgNumber(p[2][0]) +
              ' ' +
              svgNumber(p[2][1]) +
              ' Z" fill="#222"/>'
          );
        } else line(primitive.x1, primitive.y1, primitive.x2, primitive.y2, primitive.width);
      }
    }
    for (const atom of model.mol.atoms) {
      const [x, y] = toS(atom.x, atom.y);
      // Contornos em elementos à parte, por baixo: nem todo programa que abre SVG entende paint-order.
      const outline = `fill="#fff" stroke="#fff" stroke-width="${2 * LABEL_HALO}" stroke-linejoin="round"`,
        outlines = [],
        fills = [];
      const add = (color, element) => {
        outlines.push(element(outline));
        fills.push(element(`fill="${escapeMarkup(color)}"`));
      };
      for (const dot of lonePairDots(atom, x, y, fs))
        add(
          dot.color,
          paint =>
            `<circle cx="${svgNumber(dot.x)}" cy="${svgNumber(dot.y)}" r="${svgNumber(dot.r)}" ${paint}/>`
        );
      for (const run of hasLabel(atom) ? labelLayout(atom, x, y, fs) : []) {
        const anchor = run.align === 'center' ? 'middle' : run.align === 'left' ? 'start' : 'end';
        add(
          run.color,
          paint =>
            `<text x="${svgNumber(run.x)}" y="${svgNumber(run.y)}" ${paint} font-family="system-ui,sans-serif"` +
            ` font-size="${svgNumber(run.size)}" font-weight="600" text-anchor="${anchor}"` +
            ` dominant-baseline="central">${escapeMarkup(run.text)}</text>`
        );
      }
      parts.push(...outlines, ...fills);
    }
    return ({ x, y, width, height }, scale) => {
      const box = `x="${svgNumber(x)}" y="${svgNumber(y)}" width="${svgNumber(width)}" height="${svgNumber(height)}"`;
      return (
        `<svg xmlns="http://www.w3.org/2000/svg" width="${svgNumber(width * scale)}" height="${svgNumber(height * scale)}"` +
        ` viewBox="${[x, y, width, height].map(svgNumber).join(' ')}" role="img" aria-label="Estrutura molecular 2D">` +
        `<title>Estrutura molecular 2D</title><rect ${box} fill="#fff"/>${parts.join('')}</svg>`
      );
    };
  }
  function export2DSize() {
    const width = Math.max(320, S2.w || 800),
      height = Math.max(240, S2.h || 600);
    return { width, height, scale: Math.max(1, Math.min(2, 4096 / Math.max(width, height))) };
  }
  function create2DSvgForExport() {
    const { width, height } = export2DSize();
    return view.withExportView(width, height, create2DSvg);
  }
  // Desenha em canvas a área inteira da exportação, de onde sai o retângulo ocupado pela estrutura.
  async function rasterize2D(renderSvg) {
    const { width, height, scale } = export2DSize(),
      svg = renderSvg({ x: 0, y: 0, width, height }, scale),
      url = URL.createObjectURL(new Blob([svg], { type: 'image/svg+xml;charset=utf-8' })),
      image = new Image();
    try {
      await new Promise((resolve, reject) => {
        image.onload = resolve;
        image.onerror = () => reject(new Error('Não foi possível renderizar a estrutura 2D.'));
        image.src = url;
      });
      const { canvas, context } = whiteCanvas(width * scale, height * scale);
      context.drawImage(image, 0, 0, canvas.width, canvas.height);
      return { canvas, ink: inkBounds(canvas), scale };
    } finally {
      URL.revokeObjectURL(url);
    }
  }
  async function download2DSvg() {
    try {
      const renderSvg = create2DSvgForExport(),
        { ink, scale } = await rasterize2D(renderSvg),
        box = {
          x: ink.x / scale - EXPORT_MARGIN,
          y: ink.y / scale - EXPORT_MARGIN,
          width: ink.width / scale + 2 * EXPORT_MARGIN,
          height: ink.height / scale + 2 * EXPORT_MARGIN
        };
      downloadFile('molecula-2d.svg', renderSvg(box, scale), 'image/svg+xml;charset=utf-8');
    } catch (error) {
      console.error(error);
      toast(error.message || 'Não foi possível exportar o SVG 2D.');
    }
  }
  async function download2DPng({ withCaption = false } = {}) {
    try {
      let renderSvg = create2DSvgForExport(),
        caption = null;
      if (withCaption) {
        // O canvas não espera a fonte carregar: sem isso, o nome sairia na fonte reserva.
        const fonts = ['400 23px "Source Serif 4"', 'italic 400 23px "Source Serif 4"'];
        await Promise.all(fonts.map(font => document.fonts.load(font)));
        // Uma estrutura sem nome sai só com a fórmula e a massa, como no editor.
        await names.request().catch(() => {});
        renderSvg = create2DSvgForExport();
        entry.updateInfo2D();
        caption = create2DCaption(export2DSize().width - 2 * EXPORT_MARGIN);
      }
      const image = crop2DImage(await rasterize2D(renderSvg), caption);
      downloadCanvasPng(image, caption ? 'molecula-2d-legenda.png' : 'molecula-2d.png');
    } catch (error) {
      console.error(error);
      toast(error.message || 'Não foi possível exportar o PNG 2D.');
    }
  }
  return Object.freeze({ download2DSvg, download2DPng });
}
