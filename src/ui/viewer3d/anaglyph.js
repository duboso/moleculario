// Desenho dos traços (rótulos, ângulos, dipolos) de um só olho do anáglifo vermelho/ciano.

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
export function anaglyphEyeContext(ctx, red) {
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
