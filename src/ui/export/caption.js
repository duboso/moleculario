// Legenda do PNG 2D: o verbete do editor (#info2d) redesenhado em canvas. Os textos, as fontes e os tamanhos vêm do
// próprio verbete; as quebras de linha são refeitas para a largura da imagem. O aviso de valência fica de fora.
import { $ } from '../dom.js';

const CAPTION_COLUMN_GAP = 22;
// O nome e o resto da legenda em cada fundo: --ink e --ink-soft (index.template.html) no modo claro e no escuro.
const CAPTION_COLORS = {
  light: { name: '#222', rest: '#4a4a4a' },
  dark: { name: '#f0f3f5', rest: '#d5dce2' }
};
// Caracteres de um elemento do verbete, cada um com o estilo do trecho a que pertence.
function captionGlyphs(element, colors) {
  const glyphs = [],
    walker = document.createTreeWalker(element, NodeFilter.SHOW_TEXT),
    color = element.matches('.entry-name,.entry-common') ? colors.name : colors.rest;
  while (walker.nextNode()) {
    const parent = walker.currentNode.parentElement,
      css = getComputedStyle(parent),
      size = parseFloat(css.fontSize),
      baseSize = parseFloat(getComputedStyle(element).fontSize),
      style = {
        font: `${css.fontStyle} ${css.fontWeight} ${size}px ${css.fontFamily}`,
        color,
        dy: parent.tagName === 'SUB' ? baseSize * 0.2 : parent.tagName === 'SUP' ? -baseSize * 0.33 : 0
      };
    for (const char of walker.currentNode.data) glyphs.push({ char, style });
  }
  return glyphs;
}
// Trechos seguidos de mesmo estilo, com a largura de cada um.
function captionRuns(context, glyphs) {
  const runs = [];
  for (const { char, style } of glyphs) {
    const run = runs[runs.length - 1];
    if (run && run.style === style) run.text += char;
    else runs.push({ text: char, style });
  }
  for (const run of runs) {
    context.font = run.style.font;
    run.width = context.measureText(run.text).width;
  }
  return { runs, width: runs.reduce((sum, run) => sum + run.width, 0) };
}
// Quebra depois de espaço ou hífen; um trecho maior que a linha quebra em qualquer ponto.
function captionLines(context, glyphs, maxWidth) {
  const lines = [];
  let start = 0;
  while (start < glyphs.length) {
    let fit = start + 1,
      lastBreak = 0;
    while (fit < glyphs.length && captionRuns(context, glyphs.slice(start, fit + 1)).width <= maxWidth) fit++;
    if (fit < glyphs.length)
      for (let i = start + 1; i <= fit; i++) if (/[\s-]/.test(glyphs[i - 1].char)) lastBreak = i;
    const end = lastBreak || fit;
    lines.push(captionRuns(context, glyphs.slice(start, end)));
    start = end;
  }
  return lines;
}
/* As linhas da legenda, para um texto de até `maxWidth` px sobre o fundo `background` ('light' ou 'dark'). */
export function create2DCaption(maxWidth, background) {
  const info = $('#info2d'),
    colors = CAPTION_COLORS[background];
  const context = document.createElement('canvas').getContext('2d'),
    rows = [],
    name = info.querySelector('.entry-name');
  if (name) {
    const size = parseFloat(getComputedStyle(name).fontSize);
    for (const line of captionLines(context, captionGlyphs(name, colors), maxWidth))
      rows.push({ items: [line], width: line.width, height: size * 1.22 });
    rows[rows.length - 1].height += 3;
  }
  let metaRow = null;
  for (const element of info.querySelectorAll('.entry-meta > :not(.entry-warning)')) {
    for (const line of captionLines(context, captionGlyphs(element, colors), maxWidth)) {
      if (metaRow && metaRow.width + CAPTION_COLUMN_GAP + line.width <= maxWidth) {
        metaRow.items.push(line);
        metaRow.width += CAPTION_COLUMN_GAP + line.width;
      } else rows.push((metaRow = { items: [line], width: line.width, height: 20 }));
    }
  }
  return {
    rows,
    width: Math.max(...rows.map(row => row.width)),
    height: rows.reduce((sum, row) => sum + row.height, 0)
  };
}
export function draw2DCaption(context, caption, width, top) {
  context.textAlign = 'left';
  context.textBaseline = 'alphabetic';
  let y = top;
  for (const row of caption.rows) {
    let x = (width - row.width) / 2;
    for (const item of row.items) {
      for (const { text, style, width: runWidth } of item.runs) {
        context.font = style.font;
        context.fillStyle = style.color;
        context.fillText(text, x, y + row.height * 0.72 + style.dy);
        x += runWidth;
      }
      x += CAPTION_COLUMN_GAP;
    }
    y += row.height;
  }
}
