// O editor 2D: junta a molécula, a vista, o desenho, as ferramentas e os controles do painel.
//   molecule.js       a molécula e o histórico         drawn-wedges.js   cunhas desenhadas à mão
//   view.js           posição e escala na tela         depiction.js      a estrutura em primitivas de desenho
//   canvas.js         desenho no canvas                construction.js   geometria do que se desenha
//   tools.js          o que cada ferramenta faz        pointer.js, keyboard.js, toolbar.js   entradas do usuário
import { $ } from '../dom.js';
import { createEditorCanvas } from './canvas.js';
import { createConstruction } from './construction.js';
import { createDepiction } from './depiction.js';
import { createDrawnWedges } from './drawn-wedges.js';
import { bindKeyboard } from './keyboard.js';
import { bindPointer } from './pointer.js';
import { createToolbar } from './toolbar.js';
import { createTools } from './tools.js';
import { createEditorView } from './view.js';

/* `names`: os nomes da estrutura (structure-names.js); `changed(options)`: chamada depois de cada edição; `restored()`: um
   passo do histórico foi desfeito ou refeito; `cleanUp()`: redesenha a molécula com o layout automático;
   `onPerspective(enabled)`: a opção mudou; `settings`: as opções guardadas ou comuns aos dois painéis (storage.js). */
export function createEditor2D({
  canvas,
  model,
  names,
  settings,
  changed,
  restored,
  cleanUp,
  onPerspective
}) {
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
    // Onde o mouse está no canvas, [x, y] em px, ou null; o toque não conta.
    pointer: null,
    // Shift apertado: as ligações desenhadas não seguem os degraus de ângulo.
    angleSnapReleased: false,
    // A última ação foi com o teclado, e não com o mouse ou o toque.
    usesKeyboard: false,
    keyboardAtomId: null,
    keyboardBondStartId: null,
    showHexGrid: true,
    showLonePairs: settings.get('lonePairs'),
    // Hidrogênios como átomos ligados, inclusive os dos carbonos; sem isso, só os dos rótulos (OH, NH₂).
    showHydrogens: false,
    // A linha tracejada das ligações conjugadas e as cargas espalhadas, também no 3D.
    showResonance: settings.get('resonance'),
    // Átomos do trecho do nome destacado, ou null.
    nameHighlightAtoms: null,
    // O aviso no lugar do desenho (holdNotice), ou ''.
    notice: ''
  };
  const ctx = canvas.getContext('2d', { alpha: false }),
    view = createEditorView(model, canvas, () => names.known() !== undefined),
    wedges = createDrawnWedges(model),
    depiction = createDepiction({ model, editor, view, ctx }),
    construction = createConstruction({ model, editor, view }),
    isDark = () => settings.get('darkMode'),
    draw = createEditorCanvas({ model, editor, canvas, ctx, view, depiction, construction, isDark }),
    tools = createTools({ model, editor, view, wedges, construction, draw, canvas, changed, restored }),
    toolbar = createToolbar({
      model,
      editor,
      canvas,
      view,
      draw,
      tools,
      names,
      settings,
      cleanUp,
      changed,
      onPerspective
    });
  bindKeyboard({ model, editor, canvas, view, draw, tools, toolbar, changed });
  bindPointer({ model, editor, canvas, view, wedges, draw, tools, changed });

  /* Depois de uma mudança na molécula, o que apontava para átomos que não existem mais. */
  function forgetSelection() {
    editor.hover = null;
    if (!model.amap.has(editor.keyboardAtomId)) {
      // Só quem desenha com o teclado precisa de um átomo escolhido.
      const isDrawingByKeyboard = editor.usesKeyboard && document.activeElement === canvas;
      editor.keyboardAtomId = (isDrawingByKeyboard && model.mol.atoms[0]?.id) || null;
    }
    if (!model.amap.has(editor.keyboardBondStartId)) editor.keyboardBondStartId = null;
  }
  function highlight(atoms) {
    editor.nameHighlightAtoms = atoms;
    draw.draw2D();
  }
  /* Um aviso no lugar do desenho, que fica esmaecido até a função devolvida ser chamada; null se o painel está oculto. */
  function holdNotice(message) {
    const place = $('#drawingNotice');
    if (!place.offsetParent) return null;
    const show = text => {
      place.firstElementChild.textContent = editor.notice = text;
      place.classList.toggle('shown', text !== '');
      draw.draw2D();
    };
    show(message);
    return () => show('');
  }
  /* Resolve quando não há um arrasto em andamento. */
  async function released() {
    while (editor.drag)
      await new Promise(resolve => window.addEventListener('lostpointercapture', resolve, { once: true }));
  }
  /* Enquadra um desenho refeito, com a grade alinhada a ele. */
  function showRedrawn() {
    draw.alignGrid();
    view.fitView();
    draw.draw2D();
  }
  /* O mesmo para uma molécula nova, sem o giro da vista anterior. */
  function showWhole() {
    view.view.r = 0;
    showRedrawn();
  }
  return Object.freeze({
    view,
    wedges,
    depiction,
    draw2D: draw.draw2D,
    refreshUI: toolbar.refreshUI,
    setExtrasPanel: toolbar.setExtrasPanel,
    setRingPanel: toolbar.setRingPanel,
    forgetSelection,
    highlight,
    holdNotice,
    released,
    showRedrawn,
    showWhole
  });
}
