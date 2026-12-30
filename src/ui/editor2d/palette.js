// As cores do canvas do editor 2D no modo claro e no escuro. As dos átomos vêm de labelColor (colors.js). As imagens
// exportadas usam `paper` e `ink` do fundo escolhido no menu Exportar, qualquer que seja o modo do app.
const LIGHT = {
    paper: '#fff',
    ink: '#222',
    hint: '#6b6b6b',
    grid: 'rgba(34,34,34,.08)',
    preview: 'rgba(34,34,34,.3)',
    hoverBond: 'rgba(43,108,176,.35)',
    hoverAtom: 'rgba(43,108,176,.28)',
    drag: '#2b6cb0',
    focus: '#247c68',
    bondStart: '#b45309',
    // O destaque do nome, com a mesma cor de --name-mark (index.template.html), aqui e no modo escuro.
    nameMark: '#bfe3da',
    nameMarkEdge: null,
    warning: '#b42318'
  },
  DARK = {
    paper: '#14181f',
    ink: '#e6eaee',
    hint: '#aeb8c2',
    grid: 'rgba(255,255,255,.07)',
    preview: 'rgba(230,234,238,.35)',
    hoverBond: 'rgba(120,170,235,.42)',
    hoverAtom: 'rgba(120,170,235,.36)',
    drag: '#8bb8ee',
    focus: '#6fd0b5',
    bondStart: '#f0a04b',
    // O contorno tem a cor de --accent-ink; o fundo é escuro para os rótulos continuarem legíveis.
    nameMark: '#17453a',
    nameMarkEdge: '#6fd0b5',
    warning: '#d4412f'
  };

export const sketchColors = darkMode => (darkMode ? DARK : LIGHT);
