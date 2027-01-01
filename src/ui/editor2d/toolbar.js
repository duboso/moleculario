// Botões e menus do painel 2D: escolha da ferramenta, do elemento, da ligação e do anel, e as opções extras.
import { binaryCompoundOf } from '../../modules/binary-names.js';
import { MAX_LAYOUT_ATOMS } from '../../modules/constants.js';
import { EL, R_GROUPS, isPlaceholder, readIsotope, symbolText } from '../../modules/elements.js';
import { $, $$, copyText, joinTabOrder, setExpanded, toast } from '../dom.js';
import { createPeriodicTable } from '../periodic-table.js';
import { RING_SIZE_MESSAGE } from './construction.js';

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

/* `cleanUp()`: redesenha a molécula com o layout automático. */
export function createToolbar({
  model,
  editor,
  canvas,
  view: { view, fitView },
  draw: { draw2D },
  tools,
  names,
  settings,
  cleanUp,
  changed,
  onPerspective
}) {
  function refreshUI() {
    const setPressed = (button, pressed) => {
      button.classList.toggle('on', pressed);
      button.setAttribute('aria-pressed', String(pressed));
    };
    $$('[data-tool]').forEach(b => setPressed(b, b.dataset.tool === editor.tool));
    canvas.classList.toggle('rotate-view-active', editor.tool === 'rotate');
    showExtrasInUse();
    canvas.classList.toggle('chain-tool-active', editor.tool === 'chain');
    /* As ferramentas de ligação e de elemento traçam as duas coisas: a ligação e o elemento escolhidos por último. O botão
       da ferramenta `own` fica ativo, e o da outra, marcado como em uso. */
    const showChosen = (button, chosen, own, other) => {
      const isInUse = chosen && editor.tool === other;
      setPressed(button, chosen && editor.tool === own);
      button.classList.toggle('in-use', isInUse);
      if (isInUse) button.setAttribute('aria-pressed', 'true');
    };
    const showBond = (button, chosen) => showChosen(button, chosen, 'draw', 'atom');
    $$('[data-order]').forEach(b =>
      showBond(b, editor.bondStyle === 'normal' && +b.dataset.order === editor.bondOrder)
    );
    $$('[data-bond-style]').forEach(b => showBond(b, editor.bondStyle === b.dataset.bondStyle));
    $$('[data-el]').forEach(b =>
      showChosen(b, !editor.curIsotope && b.dataset.el === editor.curEl, 'atom', 'draw')
    );
    const isOtherElement = editor.curIsotope > 0 || !['H', 'C', 'N', 'O'].includes(editor.curEl),
      moreElActive = isOtherElement && ['atom', 'draw'].includes(editor.tool),
      massSuffix = editor.curIsotope ? '-' + editor.curIsotope : '';
    $('#moreEl').classList.toggle('on', isOtherElement && editor.tool === 'atom');
    $('#moreEl').classList.toggle('in-use', isOtherElement && editor.tool === 'draw');
    $('#moreEl').setAttribute(
      'aria-label',
      moreElActive
        ? `Outros elementos, isótopos e grupos R: ${editor.curEl}${massSuffix}, ${EL[editor.curEl].name}${massSuffix}`
        : 'Outros elementos, isótopos e grupos R'
    );
    $('#moreElSymbol').textContent = moreElActive ? symbolText(editor.curEl, editor.curIsotope) : '';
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
    setPressed($('#btnCustomRing'), editor.tool === 'ring' && editor.ringSel.custom);
    showRingInUse(
      editor.tool === 'ring' && !editor.ringSel.arom && (editor.ringSel.custom || editor.ringSel.n !== 6)
    );
  }
  /* O botão dos outros anéis mostra o que está em uso: o ícone dele ou, num anel de outro tamanho, o número de átomos. */
  function showRingInUse(active) {
    const button = $('#ringMenu'),
      { n, custom } = editor.ringSel,
      source = active && !custom ? $(`#ringPanel [data-ring="${n}"]`) : $('#btnCustomRing');
    button.classList.toggle('on', active);
    button.setAttribute('aria-label', active && n ? `Outros anéis: anel de ${n}` : 'Outros anéis');
    button.querySelector('svg').innerHTML = source.querySelector('svg').innerHTML;
    if (active && custom && n) {
      const number = button.querySelector('text');
      number.textContent = n;
      number.setAttribute('font-size', n < 10 ? 9 : n < 100 ? 8 : 6.5);
      number.setAttribute('y', n < 100 ? 15 : 14.3);
    }
  }
  /* Muda o que está escolhido no editor. Numa escolha com o mouse ou o toque, o foco vai para a área de desenho, onde
     valem o Enter e o Espaço; com o teclado, fica no botão. */
  function choose(selection) {
    Object.assign(editor, selection);
    refreshUI();
    if (!editor.usesKeyboard) canvas.focus({ preventScroll: true });
  }
  const onEach = (selector, action) => $$(selector).forEach(b => (b.onclick = () => action(b.dataset)));
  onEach('[data-tool]', data => {
    // A ferramenta de girar fica nas opções extras, que se fecham para liberar a área de desenho.
    const hadFocus = $('#extrasPanel').contains(document.activeElement);
    setExtrasPanel(false);
    if (hadFocus) $('#btnExtras').focus();
    choose({ tool: data.tool });
  });
  onEach('[data-order]', data => choose({ bondOrder: +data.order, bondStyle: 'normal', tool: 'draw' }));
  onEach('[data-bond-style]', data => choose({ bondStyle: data.bondStyle, bondOrder: 1, tool: 'draw' }));
  onEach('[data-el]', data => choose({ curEl: data.el, curIsotope: 0, tool: 'atom' }));
  onEach('[data-ring]', ({ ring }) => {
    setRingPanel(false);
    choose({
      ringSel: ring === 'b' ? { n: 6, arom: true, custom: false } : { n: +ring, arom: false, custom: false },
      tool: 'ring'
    });
  });
  /* O menu dos outros anéis fica sob o botão dele, sem sair do painel. */
  function placeRingPanel() {
    const panel = $('#ringPanel'),
      area = panel.parentElement.getBoundingClientRect(),
      anchor = $('#ringMenu').getBoundingClientRect(),
      margin = 10,
      centered = anchor.left + anchor.width / 2 - area.left - panel.offsetWidth / 2;
    panel.style.left = Math.max(margin, Math.min(area.width - panel.offsetWidth - margin, centered)) + 'px';
    panel.style.top = anchor.bottom - area.top + 8 + 'px';
  }
  const ringInput = $('#ringAtomCount');
  // O último tamanho válido digitado e o que estava escolhido antes de abrir o campo.
  let customRingSize = 8,
    choiceBeforeInput = null;
  function setRingInput(open) {
    ringInput.hidden = !open;
    $('#btnCustomRing').hidden = open;
    ringInput.removeAttribute('aria-invalid');
  }
  function setRingPanel(open) {
    setExpanded($('#ringMenu'), $('#ringPanel'), open);
    setRingInput(false);
    if (open) placeRingPanel();
  }
  $('#ringMenu').onclick = () => setRingPanel($('#ringPanel').hidden);
  joinTabOrder($('#ringMenu'), $('#ringPanel'), () => setRingPanel(false));
  document.addEventListener('pointerdown', event => {
    if (!$('#ringPanel').contains(event.target) && !$('#ringMenu').contains(event.target))
      setRingPanel(false);
  });
  window.addEventListener('resize', () => {
    if (!$('#ringPanel').hidden) placeRingPanel();
  });
  /* O anel do tamanho digitado, que já vale enquanto se digita. Fora dos limites, nenhum (n = 0). */
  function useTypedRing() {
    const typed = ringInput.valueAsNumber,
      isValid = Number.isInteger(typed) && typed >= 3 && typed <= MAX_LAYOUT_ATOMS;
    if (isValid) customRingSize = typed;
    Object.assign(editor, { ringSel: { n: isValid ? typed : 0, arom: false, custom: true }, tool: 'ring' });
    refreshUI();
    return isValid;
  }
  $('#btnCustomRing').onclick = () => {
    choiceBeforeInput = { tool: editor.tool, ringSel: editor.ringSel };
    ringInput.value = String(customRingSize);
    setRingInput(true);
    useTypedRing();
    ringInput.focus();
    ringInput.select();
  };
  ringInput.oninput = () => {
    const isValid = useTypedRing();
    // Um ou dois podem ser o começo de um número maior.
    ringInput.setAttribute('aria-invalid', String(!isValid && !['', '1', '2'].includes(ringInput.value)));
  };
  ringInput.onkeydown = event => {
    if (event.key === 'Escape') {
      Object.assign(editor, choiceBeforeInput);
      refreshUI();
    } else if (event.key === 'Enter') {
      event.preventDefault();
      if (!useTypedRing()) {
        ringInput.setAttribute('aria-invalid', 'true');
        toast(RING_SIZE_MESSAGE);
        return;
      }
      setRingPanel(false);
      // Quem segue com o mouse não precisa ver o foco no canvas; ele aparece com a próxima tecla.
      editor.usesKeyboard = false;
      canvas.classList.add('quiet-focus');
      canvas.focus({ preventScroll: true });
    }
  };
  for (const event of ['keydown', 'blur'])
    canvas.addEventListener(event, () => canvas.classList.remove('quiet-focus'));
  const selectInTable = createPeriodicTable($('#periodicTable'), symbol => {
    $('#dlgElements').close();
    choose({ curEl: symbol, curIsotope: 0, tool: 'atom' });
  });
  const chooseFromList = ({ symbol, isotope }) => {
    $('#dlgElements').close();
    choose({ curEl: symbol, curIsotope: isotope, tool: 'atom' });
  };
  const isotopeButtons = COMMON_ISOTOPES.map(text => {
    const choice = readIsotope(text),
      button = document.createElement('button'),
      name = `${EL[choice.symbol].name}-${choice.isotope}`,
      label = ISOTOPE_NAMES[text] ? `${name}, ${ISOTOPE_NAMES[text]}` : name;
    button.type = 'button';
    button.textContent = symbolText(choice.symbol, choice.isotope);
    button.title = label[0].toUpperCase() + label.slice(1);
    button.setAttribute('aria-label', label);
    button.onclick = () => chooseFromList(choice);
    return { button, choice };
  });
  const groupButtons = R_GROUPS.map(symbol => {
    const button = document.createElement('button');
    button.type = 'button';
    button.textContent = symbolText(symbol);
    button.setAttribute('aria-label', EL[symbol].name);
    button.onclick = () => chooseFromList({ symbol, isotope: 0 });
    return { button, choice: { symbol, isotope: 0 } };
  });
  $('#groupList').append(...groupButtons.map(({ button }) => button));
  $('#isotopeList').append(...isotopeButtons.map(({ button }) => button));
  $('#isotopeForm').onsubmit = event => {
    event.preventDefault();
    const input = $('#isotopeOther'),
      choice = readIsotope(input.value);
    if (choice) return chooseFromList(choice);
    $('#isotopeError').textContent = 'Escreva o número de massa e o símbolo, como 37Cl.';
    input.focus();
  };
  $('#moreEl').onclick = () => {
    $('#dlgElements').showModal();
    $('#isotopeOther').value = $('#isotopeError').textContent = '';
    for (const { button, choice } of [...groupButtons, ...isotopeButtons]) {
      const chosen = choice.symbol === editor.curEl && choice.isotope === editor.curIsotope;
      button.classList.toggle('on', chosen);
      button.setAttribute('aria-pressed', String(chosen));
    }
    selectInTable(editor.curEl);
  };

  /* ================= Opções extras ================= */
  /* O botão das opções extras fica ativo com o menu aberto ou com a ferramenta de girar, que está nele. */
  function showExtrasInUse() {
    const button = $('#btnExtras'),
      rotating = editor.tool === 'rotate';
    button.classList.toggle('on', rotating || !$('#extrasPanel').hidden);
    button.setAttribute('aria-label', rotating ? 'Opções extras: girar visualização 2D' : 'Opções extras');
  }
  function setExtrasPanel(open) {
    setExpanded($('#btnExtras'), $('#extrasPanel'), open);
    showExtrasInUse();
  }
  $('#btnExtras').onclick = () => setExtrasPanel($('#extrasPanel').hidden);
  document.addEventListener('pointerdown', event => {
    if (!$('#extrasPanel').contains(event.target) && !$('#btnExtras').contains(event.target))
      setExtrasPanel(false);
  });
  $('#btnUndo').onclick = tools.undo;
  $('#btnRedo').onclick = tools.redo;
  // aria-disabled, e não disabled: o botão continua com o foco depois do último passo.
  model.onHistory = ({ canUndo, canRedo }) => {
    $('#btnUndo').setAttribute('aria-disabled', String(!canUndo));
    $('#btnRedo').setAttribute('aria-disabled', String(!canRedo));
  };
  const warnIfEmpty = () => {
    if (model.mol.atoms.length) return false;
    toast('Desenhe ou busque uma molécula primeiro.');
    return true;
  };
  const reportFailure = e => {
    if (!e.cancelled) toast('Não foi possível reorganizar o desenho (' + e.message + ')');
  };
  $('#btnClean').onclick = () => {
    if (!warnIfEmpty()) cleanUp().catch(reportFailure);
  };
  $('#btnIUPAC').onclick = async () => {
    setExtrasPanel(false);
    if (warnIfEmpty()) return;
    if (model.mol.atoms.some(({ el }) => isPlaceholder(el))) {
      toast('Com um grupo qualquer, a estrutura representa várias moléculas e não tem um nome só.');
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
      toast('O app ainda não sabe dar nome a esta molécula.');
      return;
    }
    copyText(name, 'Nome IUPAC copiado: ' + name, 'Não foi possível copiar o nome IUPAC.');
  };
  $('#chkHexGrid').onchange = e => {
    editor.showHexGrid = e.target.checked;
    draw2D();
  };
  // As duas opções comuns ao 3D: [opção, caixa, campo do editor].
  for (const [name, id, field] of [
    ['lonePairs', '#chkLonePairs', 'showLonePairs'],
    ['resonance', '#chkResonance', 'showResonance']
  ]) {
    $(id).checked = editor[field];
    $(id).onchange = e => settings.set(name, e.target.checked);
    settings.watch(name, shown => {
      $(id).checked = editor[field] = shown;
      draw2D();
    });
  }
  $('#chkHydrogens').onchange = e => {
    editor.showHydrogens = e.target.checked;
    draw2D();
  };
  $('#chkPerspective').onchange = e => onPerspective(e.target.checked).catch(reportFailure);
  $('#chkAutoCharge').checked = model.autoFormalCharges = settings.get('autoCharges');
  $('#chkAutoCharge').onchange = e => {
    model.autoFormalCharges = e.target.checked;
    settings.set('autoCharges', model.autoFormalCharges);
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
  return Object.freeze({ refreshUI, setExtrasPanel, setRingPanel });
}
