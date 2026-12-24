// Teclado no editor 2D: com o foco no canvas, as setas escolhem um átomo, Enter usa a ferramenta e Espaço liga dois átomos.
// Os atalhos de uma tecla valem com o foco em qualquer parte do painel.
import { $ } from '../dom.js';

export function bindKeyboard({
  model,
  editor,
  canvas,
  view: { S2, toS },
  draw: { draw2D },
  tools,
  toolbar,
  changed
}) {
  const { removeAtom, removeBond, pushUndo } = model,
    { addDrawBond, onToolUp, rollbackDrag, undo, redo } = tools,
    { refreshUI } = toolbar;
  let keyboardNavigationActive = false;
  document.addEventListener(
    'pointerdown',
    () => {
      keyboardNavigationActive = false;
    },
    true
  );
  document.addEventListener(
    'keydown',
    () => {
      keyboardNavigationActive = true;
    },
    true
  );
  function announceKeyboardSelection(message = null) {
    const status = $('#keyboardStatus2d'),
      atom = model.amap.get(editor.keyboardAtomId);
    if (message) {
      status.textContent = message;
      return;
    }
    if (!atom) {
      status.textContent = model.mol.atoms.length
        ? 'Nenhum átomo selecionado.'
        : 'Editor vazio. Pressione Enter para adicionar um átomo no centro.';
      return;
    }
    const degree = (model.adj.get(atom.id) || []).length;
    status.textContent =
      'Átomo ' +
      atom.el +
      (atom.isotope ? '-' + atom.isotope : '') +
      ' selecionado, ' +
      degree +
      ' ligação(ões).' +
      (editor.keyboardBondStartId === atom.id ? ' Ponto inicial da nova ligação.' : '');
  }
  function selectKeyboardNeighbor(dx, dy) {
    if (!model.mol.atoms.length) {
      announceKeyboardSelection('Editor vazio. Pressione Enter para adicionar um átomo no centro.');
      return;
    }
    const current = model.amap.get(editor.keyboardAtomId);
    if (!current) {
      editor.keyboardAtomId = model.mol.atoms[0].id;
      announceKeyboardSelection();
      draw2D();
      return;
    }
    const [cx, cy] = toS(current.x, current.y);
    let best = null,
      bestScore = Infinity;
    for (const atom of model.mol.atoms) {
      if (atom === current) continue;
      const [x, y] = toS(atom.x, atom.y),
        vx = x - cx,
        vy = y - cy,
        forward = vx * dx + vy * dy;
      if (forward <= 0) continue;
      const distance = Math.hypot(vx, vy),
        lateral = Math.abs(vx * dy - vy * dx),
        score = distance + lateral * 1.4;
      if (score < bestScore) {
        best = atom;
        bestScore = score;
      }
    }
    if (!best) {
      announceKeyboardSelection('Não há outro átomo nessa direção.');
      return;
    }
    editor.keyboardAtomId = best.id;
    announceKeyboardSelection();
    draw2D();
  }
  function activateKeyboardTool() {
    const atom = model.amap.get(editor.keyboardAtomId),
      [sx, sy] = atom ? toS(atom.x, atom.y) : [S2.w / 2, S2.h / 2],
      before = model.mol.atoms.length;
    onToolUp({ ha: atom, hb: null, moved: false, sx, sy }, sx, sy);
    if (model.mol.atoms.length > before)
      editor.keyboardAtomId = model.mol.atoms[model.mol.atoms.length - 1].id;
    else if (!model.amap.has(editor.keyboardAtomId)) editor.keyboardAtomId = model.mol.atoms[0]?.id ?? null;
    announceKeyboardSelection();
    draw2D();
  }
  function startOrFinishKeyboardBond() {
    if (editor.tool !== 'draw') {
      activateKeyboardTool();
      return;
    }
    const atom = model.amap.get(editor.keyboardAtomId);
    if (!atom) {
      announceKeyboardSelection('Selecione um átomo antes de iniciar uma ligação.');
      return;
    }
    if (editor.keyboardBondStartId === null) {
      editor.keyboardBondStartId = atom.id;
      announceKeyboardSelection(
        'Início da ligação definido em ' +
          atom.el +
          '. Use as setas para selecionar o destino e pressione Espaço novamente.'
      );
      draw2D();
      return;
    }
    const start = model.amap.get(editor.keyboardBondStartId);
    if (!start) {
      editor.keyboardBondStartId = null;
      announceKeyboardSelection('O átomo inicial não está mais disponível.');
      draw2D();
      return;
    }
    if (start.id === atom.id) {
      announceKeyboardSelection('Escolha um átomo diferente como destino.');
      return;
    }
    pushUndo();
    addDrawBond(start, atom, editor.bondOrder);
    editor.keyboardBondStartId = null;
    changed();
    announceKeyboardSelection('Ligação criada entre ' + start.el + ' e ' + atom.el + '.');
    draw2D();
  }
  canvas.addEventListener('focus', () => {
    if (keyboardNavigationActive && !model.amap.has(editor.keyboardAtomId))
      editor.keyboardAtomId = model.mol.atoms[0]?.id ?? null;
    announceKeyboardSelection();
    draw2D();
  });
  canvas.addEventListener('blur', () => {
    editor.keyboardBondStartId = null;
    draw2D();
  });
  canvas.addEventListener('keydown', event => {
    if (event.altKey || event.ctrlKey || event.metaKey) return;
    const directions = { ArrowLeft: [-1, 0], ArrowRight: [1, 0], ArrowUp: [0, -1], ArrowDown: [0, 1] };
    if (directions[event.key]) {
      event.preventDefault();
      editor.hover = null;
      selectKeyboardNeighbor(...directions[event.key]);
      return;
    }
    if (event.key === 'Home' || event.key === 'End') {
      if (!model.mol.atoms.length) return;
      event.preventDefault();
      editor.hover = null;
      editor.keyboardAtomId =
        event.key === 'Home' ? model.mol.atoms[0].id : model.mol.atoms[model.mol.atoms.length - 1].id;
      announceKeyboardSelection();
      draw2D();
      return;
    }
    if (event.key === 'Enter') {
      event.preventDefault();
      activateKeyboardTool();
      return;
    }
    if (event.key === ' ' || event.key === 'Spacebar') {
      event.preventDefault();
      startOrFinishKeyboardBond();
      return;
    }
    if (event.key === 'Escape') {
      event.preventDefault();
      event.stopPropagation();
      if (editor.keyboardBondStartId !== null) {
        editor.keyboardBondStartId = null;
        announceKeyboardSelection('Criação da ligação cancelada.');
      } else {
        editor.keyboardAtomId = null;
        announceKeyboardSelection(
          'Seleção limpa. Pressione Enter para adicionar um átomo com a ferramenta ativa.'
        );
      }
      draw2D();
      return;
    }
    if (
      (event.key === 'Delete' || event.key === 'Backspace') &&
      !editor.hover &&
      model.amap.has(editor.keyboardAtomId)
    ) {
      event.preventDefault();
      event.stopPropagation();
      if (editor.drag) rollbackDrag();
      if (!model.amap.has(editor.keyboardAtomId)) return;
      pushUndo();
      removeAtom(editor.keyboardAtomId);
      editor.keyboardAtomId = null;
      editor.keyboardBondStartId = null;
      changed();
      announceKeyboardSelection('Átomo apagado.');
      draw2D();
    }
  });

  // Desfazer e refazer valem em toda a página; os atalhos de uma tecla só valem com o foco no painel 2D (canvas ou botões dele): fora dali, uma letra digitada ou
  // ditada por reconhecimento de voz não troca a ferramenta sem querer (WCAG 2.1.4).
  document.addEventListener('keydown', e => {
    if (/INPUT|TEXTAREA|SELECT/.test(e.target.tagName) || document.querySelector('dialog[open]')) return;
    const k = e.key.toLowerCase();
    if ((e.ctrlKey || e.metaKey) && k === 'z') {
      e.preventDefault();
      e.shiftKey ? redo() : undo();
      return;
    }
    if ((e.ctrlKey || e.metaKey) && k === 'y') {
      e.preventDefault();
      redo();
      return;
    }
    if (e.ctrlKey || e.metaKey || e.altKey) return;
    if (!$('#panel2d').contains(e.target)) return;
    if (k === 'delete' || k === 'backspace') {
      if (editor.drag) {
        rollbackDrag();
        return;
      }
      if (editor.hover) {
        pushUndo();
        if (editor.hover.a) {
          const id = editor.hover.a.id;
          removeAtom(id);
          if (editor.keyboardAtomId === id) editor.keyboardAtomId = null;
        } else if (editor.hover.b) removeBond(editor.hover.b);
        editor.hover = null;
        changed();
      }
      return;
    }
    const em = { c: 'C', n: 'N', o: 'O', s: 'S', p: 'P', f: 'F', l: 'Cl', b: 'Br', i: 'I', h: 'H' };
    if (k === 'v') editor.tool = 'select';
    else if (k === 'd') editor.tool = 'draw';
    else if (k === 'e') editor.tool = 'erase';
    else if ('123'.includes(k) && k.length === 1) {
      editor.bondOrder = +k;
      editor.bondStyle = 'normal';
      if (editor.tool !== 'draw' && editor.tool !== 'atom') editor.tool = 'draw';
    } else if (em[k]) {
      editor.curEl = em[k];
      editor.curIsotope = 0;
      editor.tool = 'atom';
    } else return;
    refreshUI();
  });
}
