// O editor 2D: junta a molécula, a vista, o desenho, as ferramentas e os controles do painel.
//   molecule.js       a molécula e o histórico         drawn-wedges.js   cunhas desenhadas à mão
//   view.js           posição e escala na tela         depiction.js      a estrutura em primitivas de desenho
//   canvas.js         desenho no canvas                construction.js   geometria do que se desenha
//   tools.js          o que cada ferramenta faz        pointer.js, keyboard.js, toolbar.js   entradas do usuário
import { createEditorCanvas } from './canvas.js';
import { createConstruction } from './construction.js';
import { createDepiction } from './depiction.js';
import { createDrawnWedges } from './drawn-wedges.js';
import { bindKeyboard } from './keyboard.js';
import { bindPointer } from './pointer.js';
import { createToolbar } from './toolbar.js';
import { createTools } from './tools.js';
import { createEditorView } from './view.js';

/* `names`: os nomes da estrutura (structure-names.js); `changed(options)`: chamada depois de cada edição; `cleanUp()`:
   redesenha a molécula com o layout automático. */
export function createEditor2D({ canvas, model, names, changed, cleanUp }) {
  // O que está escolhido e em andamento no editor.
  const editor = {
    tool: 'draw',
    curEl: 'C',
    // Número de massa do átomo que se desenha; 0 é o elemento comum.
    curIsotope: 0,
    bondOrder: 1,
    bondStyle: 'normal',
    ringSel: { n: 6, arom: true },
    // Átomo ou ligação sob o mouse, { a, b }, e o arrasto em andamento.
    hover: null,
    drag: null,
    // Shift apertado: as ligações desenhadas não seguem os degraus de ângulo.
    angleSnapReleased: false,
    keyboardAtomId: null,
    keyboardBondStartId: null,
    showHexGrid: true,
    showLonePairs: false,
    // Átomos do trecho do nome destacado, ou null.
    nameHighlightAtoms: null
  };
  const ctx = canvas.getContext('2d', { alpha: false }),
    view = createEditorView(model, canvas, () => names.known() !== undefined),
    wedges = createDrawnWedges(model),
    depiction = createDepiction({ model, editor, view, ctx }),
    construction = createConstruction({ model, editor, view }),
    draw = createEditorCanvas({ model, editor, canvas, ctx, view, depiction, construction }),
    tools = createTools({ model, editor, view, wedges, construction, draw, canvas, changed }),
    toolbar = createToolbar({ model, editor, canvas, view, draw, tools, names, cleanUp, changed });
  bindKeyboard({ model, editor, canvas, view, draw, tools, toolbar, changed });
  bindPointer({ model, editor, canvas, view, wedges, draw, tools, changed });

  /* Depois de uma mudança na molécula, o que apontava para átomos que não existem mais. */
  function forgetSelection() {
    editor.hover = null;
    if (!model.amap.has(editor.keyboardAtomId)) editor.keyboardAtomId = model.mol.atoms[0]?.id ?? null;
    if (!model.amap.has(editor.keyboardBondStartId)) editor.keyboardBondStartId = null;
  }
  function highlight(atoms) {
    editor.nameHighlightAtoms = atoms;
    draw.draw2D();
  }
  /* Enquadra uma molécula nova, sem o giro da vista anterior. */
  function showWhole() {
    view.view.r = 0;
    view.fitView();
    draw.draw2D();
  }
  return Object.freeze({
    view,
    wedges,
    depiction,
    draw2D: draw.draw2D,
    refreshUI: toolbar.refreshUI,
    setExtrasPanel: toolbar.setExtrasPanel,
    forgetSelection,
    highlight,
    showWhole
  });
}
