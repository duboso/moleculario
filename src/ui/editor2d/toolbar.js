// Botões e menus do painel 2D: escolha da ferramenta, do elemento, da ligação e do anel, e as opções extras.
import { binaryCompoundOf } from '../../modules/binary-names.js';
import { MAX_LAYOUT_ATOMS } from '../../modules/constants.js';
import { EL, readIsotope } from '../../modules/elements.js';
import { $, $$, copyText, setExpanded, toast } from '../dom.js';
import { createPeriodicTable } from '../periodic-table.js';

// Os isótopos mais usados, com o nome próprio de alguns.
const COMMON_ISOTOPES = [
  '2H',
  '3H',
  '11C',
  '13C',
  '14C',
  '15N',
  '17O',
  '18O',
  '18F',
  '32P',
  '35S',
  '125I',
  '131I'
];
const ISOTOPE_NAMES = { '2H': 'deutério', '3H': 'trítio' };
const isotopeText = (symbol, isotope) =>
  String(isotope).replace(/\d/g, digit => '⁰¹²³⁴⁵⁶⁷⁸⁹'[digit]) + symbol;

/* `cleanUp()`: redesenha a molécula com o layout automático. */
export function createToolbar({
  model,
  editor,
  canvas,
  view: { view, fitView },
  draw: { draw2D },
  tools,
  names,
  cleanUp,
  changed
}) {
  function refreshUI() {
    const setPressed = (button, pressed) => {
      button.classList.toggle('on', pressed);
      button.setAttribute('aria-pressed', String(pressed));
    };
    $$('[data-tool]').forEach(b => setPressed(b, b.dataset.tool === editor.tool));
    canvas.classList.toggle('rotate-view-active', editor.tool === 'rotate');
    canvas.classList.toggle('chain-tool-active', editor.tool === 'chain');
    $$('[data-order]').forEach(b =>
      setPressed(
        b,
        editor.tool === 'draw' && editor.bondStyle === 'normal' && +b.dataset.order === editor.bondOrder
      )
    );
    $$('[data-bond-style]').forEach(b =>
      setPressed(b, editor.tool === 'draw' && editor.bondStyle === b.dataset.bondStyle)
    );
    $$('[data-el]').forEach(b =>
      setPressed(b, editor.tool === 'atom' && !editor.curIsotope && b.dataset.el === editor.curEl)
    );
    const moreElActive =
        editor.tool === 'atom' && (editor.curIsotope > 0 || !['H', 'C', 'N', 'O'].includes(editor.curEl)),
      massSuffix = editor.curIsotope ? '-' + editor.curIsotope : '';
    $('#moreEl').classList.toggle('on', moreElActive);
    $('#moreEl').setAttribute(
      'aria-label',
      moreElActive
        ? `Outros elementos e isótopos: ${editor.curEl}${massSuffix}, ${EL[editor.curEl].name}${massSuffix}`
        : 'Outros elementos e isótopos'
    );
    $('#moreElSymbol').textContent = !moreElActive
      ? ''
      : editor.curIsotope
        ? isotopeText(editor.curEl, editor.curIsotope)
        : editor.curEl;
    $$('[data-ring]').forEach(b =>
      setPressed(
        b,
        editor.tool === 'ring' &&
          ((b.dataset.ring === 'b' && editor.ringSel.arom) ||
            (b.dataset.ring !== 'b' &&
              !editor.ringSel.custom &&
              !editor.ringSel.arom &&
              +b.dataset.ring === editor.ringSel.n))
      )
    );
    $('#ringMenu').value = '';
    $('#ringMenuWrap').classList.toggle(
      'on',
      editor.tool === 'ring' && !editor.ringSel.arom && (editor.ringSel.custom || editor.ringSel.n !== 6)
    );
  }
  /* Muda o que está escolhido no editor. */
  function choose(selection) {
    Object.assign(editor, selection);
    refreshUI();
  }
  const onEach = (selector, action) => $$(selector).forEach(b => (b.onclick = () => action(b.dataset)));
  onEach('[data-tool]', data => choose({ tool: data.tool }));
  onEach('[data-order]', data => choose({ bondOrder: +data.order, bondStyle: 'normal', tool: 'draw' }));
  onEach('[data-bond-style]', data => choose({ bondStyle: data.bondStyle, bondOrder: 1, tool: 'draw' }));
  onEach('[data-el]', data => choose({ curEl: data.el, curIsotope: 0, tool: 'atom' }));
  onEach('[data-ring]', ({ ring }) =>
    choose({
      ringSel: ring === 'b' ? { n: 6, arom: true, custom: false } : { n: +ring, arom: false, custom: false },
      tool: 'ring'
    })
  );
  $('#ringMenu').onchange = e => {
    const value = e.target.value;
    if (!value) return;
    if (value === 'custom') {
      $('#ringAtomCount').value = String(editor.ringSel.custom ? editor.ringSel.n : 8);
      $('#dlgCustomRing').showModal();
      $('#ringAtomCount').focus();
      return;
    }
    choose({ ringSel: { n: +value, arom: false, custom: false }, tool: 'ring' });
  };
  $('#dlgCustomRing').addEventListener('close', refreshUI);
  $('#btnUseCustomRing').onclick = () => {
    const input = $('#ringAtomCount'),
      n = input.valueAsNumber;
    if (!Number.isInteger(n) || n < 3 || n > MAX_LAYOUT_ATOMS) {
      toast('Informe um número inteiro de 3 a ' + MAX_LAYOUT_ATOMS + '.');
      input.focus();
      return;
    }
    $('#dlgCustomRing').close();
    choose({ ringSel: { n, arom: false, custom: true }, tool: 'ring' });
  };
  const selectInTable = createPeriodicTable($('#periodicTable'), symbol => {
    $('#dlgElements').close();
    choose({ curEl: symbol, curIsotope: 0, tool: 'atom' });
  });
  const chooseIsotope = ({ symbol, isotope }) => {
    $('#dlgElements').close();
    choose({ curEl: symbol, curIsotope: isotope, tool: 'atom' });
  };
  const isotopeButtons = COMMON_ISOTOPES.map(text => {
    const choice = readIsotope(text),
      button = document.createElement('button'),
      name = `${EL[choice.symbol].name}-${choice.isotope}`,
      label = ISOTOPE_NAMES[text] ? `${name}, ${ISOTOPE_NAMES[text]}` : name;
    button.type = 'button';
    button.textContent = isotopeText(choice.symbol, choice.isotope);
    button.title = label[0].toUpperCase() + label.slice(1);
    button.setAttribute('aria-label', label);
    button.onclick = () => chooseIsotope(choice);
    return { button, choice };
  });
  $('#isotopeList').append(...isotopeButtons.map(({ button }) => button));
  $('#isotopeForm').onsubmit = event => {
    event.preventDefault();
    const input = $('#isotopeOther'),
      choice = readIsotope(input.value);
    if (choice) return chooseIsotope(choice);
    $('#isotopeError').textContent = 'Escreva o número de massa e o símbolo, como 37Cl.';
    input.focus();
  };
  $('#moreEl').onclick = () => {
    $('#dlgElements').showModal();
    $('#isotopeOther').value = $('#isotopeError').textContent = '';
    for (const { button, choice } of isotopeButtons) {
      const chosen = choice.symbol === editor.curEl && choice.isotope === editor.curIsotope;
      button.classList.toggle('on', chosen);
      button.setAttribute('aria-pressed', String(chosen));
    }
    selectInTable(editor.curEl);
  };

  /* ================= Opções extras ================= */
  function setExtrasPanel(open) {
    setExpanded($('#btnExtras'), $('#extrasPanel'), open);
    $('#btnExtras').classList.toggle('on', open);
  }
  $('#btnExtras').onclick = () => setExtrasPanel($('#extrasPanel').hidden);
  document.addEventListener('pointerdown', event => {
    if (!$('#extrasPanel').contains(event.target) && !$('#btnExtras').contains(event.target))
      setExtrasPanel(false);
  });
  $('#btnUndo').onclick = tools.undo;
  $('#btnRedo').onclick = tools.redo;
  $('#btnClean').onclick = () =>
    cleanUp().catch(e => {
      if (!e.cancelled) toast('Não foi possível reorganizar o desenho (' + e.message + ')');
    });
  $('#btnIUPAC').onclick = async () => {
    setExtrasPanel(false);
    if (!model.mol.atoms.length) {
      toast('Desenhe ou carregue uma estrutura primeiro.');
      return;
    }
    let name = null;
    try {
      // O mesmo nome que o verbete destaca.
      name = binaryCompoundOf(model.mol)?.name ?? (await names.request());
    } catch (e) {
      toast(
        e.cancelled
          ? 'A estrutura mudou antes de o nome ficar pronto.'
          : 'Não foi possível gerar o nome IUPAC (' + (e.message || 'falha inesperada') + ').'
      );
      return;
    }
    if (!name) {
      toast('Não foi possível gerar um nome dentro do escopo local deste app.');
      return;
    }
    copyText(name, 'Nome IUPAC copiado: ' + name, 'Não foi possível copiar o nome IUPAC.');
  };
  $('#chkHexGrid').onchange = e => {
    editor.showHexGrid = e.target.checked;
    draw2D();
  };
  $('#chkLonePairs').onchange = e => {
    editor.showLonePairs = e.target.checked;
    draw2D();
  };
  $('#chkAutoCharge').onchange = e => {
    model.autoFormalCharges = e.target.checked;
    changed();
  };
  $('#btnClear').onclick = () => {
    if (!model.mol.atoms.length) return;
    model.clear();
    changed();
    view.r = 0;
    fitView();
    draw2D();
  };
  return Object.freeze({ refreshUI, setExtrasPanel });
}
