// Exportação da estrutura 2D em SVG e PNG, sobre o fundo escolhido: `background` é 'light', 'dark' ou 'none' (sem fundo,
// com as cores do claro).
import { hexToRgb, labelColor, rgbaToUint32 } from '../colors.js';
import { downloadFile, escapeMarkup, toast } from '../dom.js';
import { LABEL_HALO } from '../editor2d/depiction.js';
import { sketchColors } from '../editor2d/palette.js';
import { create2DCaption, draw2DCaption } from './caption.js';
import { downloadCanvasPng } from './png.js';

// Espaço entre a estrutura e a legenda.
const CAPTION_GAP = 24;
// Margem em volta do conteúdo das imagens 2D exportadas.
const EXPORT_MARGIN = 20;
const svgNumber = value => (Number.isFinite(value) ? String(Math.round(value * 1000) / 1000) : '0');
/* As cores da imagem: `tone`, as dos rótulos e da legenda; `paper`, a do fundo, ou null. */
const exportColors = background => {
  const tone = background === 'dark' ? 'dark' : 'light',
    { paper, ink } = sketchColors(tone === 'dark');
  return { tone, ink, paper: background === 'none' ? null : paper };
};
function paperCanvas(width, height, paper) {
  const canvas = document.createElement('canvas');
  canvas.width = Math.ceil(width);
  canvas.height = Math.ceil(height);
  const context = canvas.getContext('2d', { alpha: !paper });
  if (!context) throw new Error('Não foi possível criar a imagem de exportação.');
  if (paper) {
    context.fillStyle = paper;
    context.fillRect(0, 0, canvas.width, canvas.height);
  }
  return { canvas, context };
}
// Quanto a linha de base das letras fica abaixo do meio do texto (o `middle` do canvas), em fração do tamanho da fonte.
// O SVG leva a linha de base já calculada: fora dos navegadores, muitos programas ignoram dominant-baseline.
function baselineShift() {
  const context = document.createElement('canvas').getContext('2d'),
    size = 100;
  context.font = `600 ${size}px system-ui,sans-serif`;
  const ascent = baseline => {
    context.textBaseline = baseline;
    return context.measureText('H').actualBoundingBoxAscent;
  };
  return (ascent('alphabetic') - ascent('middle')) / size;
}
// Retângulo ocupado pelo desenho (pixels que não têm a cor do fundo ou, sem fundo, os que não são transparentes).
function inkBounds(canvas, paper) {
  const { width, height } = canvas,
    paperPixel = paper ? rgbaToUint32(...hexToRgb(paper)) : 0,
    pixels = new Uint32Array(canvas.getContext('2d').getImageData(0, 0, width, height).data.buffer);
  let left = width,
    right = -1,
    top = height,
    bottom = -1;
  for (let y = 0, i = 0; y < height; y++)
    for (let x = 0; x < width; x++, i++) {
      if (pixels[i] === paperPixel) continue;
      if (x < left) left = x;
      if (x > right) right = x;
      if (y < top) top = y;
      bottom = y;
    }
  return right < 0
    ? { x: 0, y: 0, width, height }
    : { x: left, y: top, width: right - left + 1, height: bottom - top + 1 };
}
// Recorta o fundo em volta da estrutura; a legenda, se houver, fica logo abaixo, com as duas centradas.
function crop2DImage({ canvas: drawing, ink, scale }, paper, caption) {
  const margin = EXPORT_MARGIN * scale,
    captionTop = margin + ink.height + CAPTION_GAP * scale,
    contentWidth = caption ? Math.max(ink.width, caption.width * scale) : ink.width,
    contentBottom = caption ? captionTop + caption.height * scale : margin + ink.height,
    { canvas, context } = paperCanvas(contentWidth + 2 * margin, contentBottom + margin, paper),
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
    {
      hasLabel,
      labelFontSize,
      lonePairDots,
      labelLayout,
      drawnWedges,
      hydrogenAtoms,
      delocalizationLines,
      delocalizedCharges,
      bondGeometry
    } = depiction;
  // Desenho da estrutura na vista atual, como função que monta o SVG de um recorte (em px da tela) na escala pedida.
  function create2DSvg(background) {
    if (!model.mol.atoms.length) throw new Error('Desenhe ou busque uma molécula antes de exportar.');
    const { tone, paper, ink } = exportColors(background),
      fs = labelFontSize(),
      shift = baselineShift(),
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
          '" stroke="' +
          ink +
          '" stroke-width="' +
          svgNumber(width) +
          '" stroke-linecap="round"/>'
      );
    const paint = primitives => {
      for (const { type, points, x1, y1, x2, y2, x, y, r, width } of primitives)
        if (type === 'fill')
          parts.push(
            `<path d="M ${points.map(point => point.map(svgNumber).join(' ')).join(' L ')} Z" fill="${ink}"/>`
          );
        else if (type === 'circle')
          parts.push(
            `<circle cx="${svgNumber(x)}" cy="${svgNumber(y)}" r="${svgNumber(r)}" fill="${paper ?? 'none'}" stroke="${ink}"` +
              ` stroke-width="${svgNumber(width)}"/>`
          );
        else line(x1, y1, x2, y2, width);
    };
    const wedges = drawnWedges();
    for (const b of model.mol.bonds) paint(bondGeometry(b, fs, wedges.bonds.get(b.id)));
    // Textos e pontos. Os contornos vão em elementos à parte, por baixo: nem todo programa que abre SVG entende paint-order.
    // Sem fundo não há contornos, que cobririam o que está atrás da imagem; as ligações já param antes das letras.
    const outline = `fill="${paper}" stroke="${paper}" stroke-width="${2 * LABEL_HALO}" stroke-linejoin="round"`;
    const paintText = (runs, dots = []) => {
      const outlines = [],
        fills = [],
        add = (color, element) => {
          if (paper) outlines.push(element(outline));
          fills.push(element(`fill="${escapeMarkup(color)}"`));
        };
      for (const dot of dots)
        add(
          labelColor(dot.el, tone),
          paint =>
            `<circle cx="${svgNumber(dot.x)}" cy="${svgNumber(dot.y)}" r="${svgNumber(dot.r)}" ${paint}/>`
        );
      for (const run of runs) {
        const anchor = run.align === 'center' ? 'middle' : run.align === 'left' ? 'start' : 'end';
        add(
          labelColor(run.el, tone),
          paint =>
            `<text x="${svgNumber(run.x)}" y="${svgNumber(run.y + shift * run.size)}" ${paint} font-family="system-ui,sans-serif"` +
            ` font-size="${svgNumber(run.size)}" font-weight="600" text-anchor="${anchor}">` +
            `${escapeMarkup(run.text)}</text>`
        );
      }
      parts.push(...outlines, ...fills);
    };
    paint(delocalizationLines(fs));
    const delocalized = delocalizedCharges(fs);
    paint(delocalized.shapes);
    paintText(delocalized.labels, delocalized.dots);
    for (const atom of model.mol.atoms) {
      const [x, y] = toS(atom.x, atom.y),
        hydrogens = hydrogenAtoms(atom, x, y, fs, wedges.hydrogens.get(atom.id));
      paint(hydrogens.bonds);
      paintText(
        [...(hasLabel(atom) ? labelLayout(atom, x, y, fs) : []), ...hydrogens.labels],
        lonePairDots(atom, x, y, fs)
      );
    }
    return ({ x, y, width, height }, scale) => {
      const box = `x="${svgNumber(x)}" y="${svgNumber(y)}" width="${svgNumber(width)}" height="${svgNumber(height)}"`;
      return (
        `<svg xmlns="http://www.w3.org/2000/svg" width="${svgNumber(width * scale)}" height="${svgNumber(height * scale)}"` +
        ` viewBox="${[x, y, width, height].map(svgNumber).join(' ')}" role="img" aria-label="Estrutura molecular 2D">` +
        `<title>Estrutura molecular 2D</title>${paper ? `<rect ${box} fill="${paper}"/>` : ''}${parts.join('')}</svg>`
      );
    };
  }
  function export2DSize() {
    const width = Math.max(320, S2.w || 800),
      height = Math.max(240, S2.h || 600);
    return { width, height, scale: Math.max(1, Math.min(2, 4096 / Math.max(width, height))) };
  }
  function create2DSvgForExport(background) {
    const { width, height } = export2DSize();
    return view.withExportView(width, height, () => create2DSvg(background));
  }
  // Desenha em canvas a área inteira da exportação, de onde sai o retângulo ocupado pela estrutura.
  async function rasterize2D(renderSvg, paper) {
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
      const { canvas, context } = paperCanvas(width * scale, height * scale, paper);
      context.drawImage(image, 0, 0, canvas.width, canvas.height);
      return { canvas, ink: inkBounds(canvas, paper), scale };
    } finally {
      URL.revokeObjectURL(url);
    }
  }
  async function download2DSvg(background) {
    try {
      const renderSvg = create2DSvgForExport(background),
        { ink, scale } = await rasterize2D(renderSvg, exportColors(background).paper),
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
  async function download2DPng(background, { withCaption = false } = {}) {
    try {
      const { tone, paper } = exportColors(background);
      let renderSvg = create2DSvgForExport(background),
        caption = null;
      if (withCaption) {
        // O canvas não espera a fonte carregar: sem isso, o nome sairia na fonte reserva.
        const fonts = ['400 23px "Source Serif 4"', 'italic 400 23px "Source Serif 4"'];
        await Promise.all(fonts.map(font => document.fonts.load(font)));
        // Uma estrutura sem nome sai só com a fórmula e a massa, como no editor.
        await names.request().catch(() => {});
        renderSvg = create2DSvgForExport(background);
        entry.updateInfo2D();
        caption = create2DCaption(export2DSize().width - 2 * EXPORT_MARGIN, tone);
      }
      const image = crop2DImage(await rasterize2D(renderSvg, paper), paper, caption);
      downloadCanvasPng(image, caption ? 'molecula-2d-legenda.png' : 'molecula-2d.png');
    } catch (error) {
      console.error(error);
      toast(error.message || 'Não foi possível exportar o PNG 2D.');
    }
  }
  return Object.freeze({ download2DSvg, download2DPng });
}
