// Teclado no editor 2D: com o foco no canvas, as setas escolhem um átomo, Enter usa a ferramenta e Espaço, em dois átomos,
// cria a ligação entre eles ou, com a borracha, a apaga.
// Os atalhos de uma tecla valem com o foco em qualquer parte do painel.
import { R_GROUPS } from '../../modules/elements.js';
import { $, toast } from '../dom.js';
import { listed } from '../element-names.js';
import { pk } from './molecule.js';

// O que cada tecla escolhe.
const ELEMENT_KEYS = { c: 'C', n: 'N', o: 'O', s: 'S', p: 'P', f: 'F', l: 'Cl', b: 'Br', i: 'I', h: 'H' },
  TOOL_KEYS = {
    v: 'select',
    d: 'draw',
    e: 'erase',
    a: 'ring',
    z: 'chain',
    g: 'rotate',
    '+': 'charge+',
    '-': 'charge-',
    '.': 'radical'
  },
  // O que se diz da ligação com um vizinho; a simples fica sem nota.
  BOND_NOTES = { 2: ' (dupla)', 3: ' (tripla)' },
  WEDGE_KEYS = { w: 'wedge', t: 'dash' };

export function bindKeyboard({
  model,
  editor,
  canvas,
  view: { S2, toS, toM },
  draw: { draw2D },
  tools,
  toolbar,
  changed
}) {
  const { removeAtom, removeBond, pushUndo } = model,
    { addDrawBond, finishEdit, extendChain, onToolUp, rollbackDrag, undo, redo } = tools,
    { refreshUI } = toolbar;
  document.addEventListener(
    'pointerdown',
    () => {
      editor.usesKeyboard = false;
    },
    true
  );
  document.addEventListener(
    'keydown',
    () => {
      editor.usesKeyboard = true;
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
    const neighbors = (model.adj.get(atom.id) ?? []).map(
      ({ n, b }) => model.amap.get(n).el + (BOND_NOTES[b.o] ?? '')
    );
    status.textContent =
      'Átomo ' +
      atom.el +
      (atom.isotope ? '-' + atom.isotope : '') +
      ' selecionado, ' +
      (neighbors.length ? `ligado a ${listed(neighbors)}.` : 'sem ligações.') +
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
    if (editor.tool === 'select' || editor.tool === 'rotate') {
      toast(
        (editor.tool === 'select' ? 'Mover' : 'Girar') + ' o desenho só funciona com o mouse ou o toque.'
      );
      return;
    }
    if (editor.tool === 'chain') extendChain(atom, ...toM(sx, sy));
    else onToolUp({ ha: atom, hb: null, moved: false, sx, sy }, sx, sy);
    if (model.mol.atoms.length > before)
      editor.keyboardAtomId = model.mol.atoms[model.mol.atoms.length - 1].id;
    else if (!model.amap.has(editor.keyboardAtomId)) editor.keyboardAtomId = model.mol.atoms[0]?.id ?? null;
    announceKeyboardSelection();
    draw2D();
  }
  function startOrFinishKeyboardBond() {
    const isErasing = editor.tool === 'erase';
    if (editor.tool !== 'draw' && !isErasing) {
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
        isErasing
          ? 'Primeiro átomo da ligação: ' +
              atom.el +
              '. Use as setas para selecionar o outro e pressione Espaço para apagar a ligação.'
          : 'Início da ligação definido em ' +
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
    if (isErasing) {
      const bond = model.bpair.get(pk(start.id, atom.id));
      if (!bond) {
        announceKeyboardSelection('Esses átomos não estão ligados. Escolha outro ou pressione Escape.');
        return;
      }
      pushUndo();
      removeBond(bond);
      editor.keyboardBondStartId = null;
      finishEdit();
      announceKeyboardSelection('Ligação entre ' + start.el + ' e ' + atom.el + ' apagada.');
      draw2D();
      return;
    }
    pushUndo();
    addDrawBond(start, atom, editor.bondOrder);
    editor.keyboardBondStartId = null;
    finishEdit();
    announceKeyboardSelection('Ligação criada entre ' + start.el + ' e ' + atom.el + '.');
    draw2D();
  }
  canvas.addEventListener('focus', () => {
    if (editor.usesKeyboard && !model.amap.has(editor.keyboardAtomId))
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
        announceKeyboardSelection('Escolha da ligação cancelada.');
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

  // Desfazer e refazer valem em toda a página; os atalhos de uma tecla só valem com o foco no painel 2D (canvas ou botões
  // dele): fora dali, uma letra digitada ou ditada por reconhecimento de voz não troca a ferramenta sem querer (WCAG 2.1.4).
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
    if (TOOL_KEYS[k]) editor.tool = TOOL_KEYS[k];
    else if (WEDGE_KEYS[k]) Object.assign(editor, { tool: 'draw', bondStyle: WEDGE_KEYS[k], bondOrder: 1 });
    else if ('123'.includes(k) && k.length === 1) {
      editor.bondOrder = +k;
      editor.bondStyle = 'normal';
      editor.tool = 'draw';
    } else if (ELEMENT_KEYS[k]) {
      editor.curEl = ELEMENT_KEYS[k];
      editor.curIsotope = 0;
      editor.tool = 'atom';
    } else if (k === 'r') {
      // Com um grupo R já escolhido, o seguinte.
      const current = editor.tool === 'atom' ? R_GROUPS.indexOf(editor.curEl) : -1;
      Object.assign(editor, {
        curEl: R_GROUPS[(current + 1) % R_GROUPS.length],
        curIsotope: 0,
        tool: 'atom'
      });
    } else return;
    editor.keyboardBondStartId = null;
    // Num botão do painel, o Enter seguinte o acionaria de novo em vez de usar a ferramenta escolhida.
    canvas.focus({ preventScroll: true });
    draw2D();
    refreshUI();
  });
}
