// O menu do modo de vibração: desligado, um modo por vez ou todos.
import { $, $$, setExpanded } from '../dom.js';

const VIBRATION_MODE_NAMES = { off: 'Desligado', individual: 'Modos individuais', all: 'Todos os modos' };

export function createVibrationMenu() {
  const button = $('#btnVibrationMode'),
    options = $('#vibrationModeOptions'),
    choices = $$('[data-vibration-mode]');
  const menu = { mode: 'off', setMode, setDisabled, setOpen, onChoose };
  function setOpen(open) {
    setExpanded(button, options, open);
  }
  function setMode(mode) {
    menu.mode = mode;
    $('#currentVibrationMode').textContent = VIBRATION_MODE_NAMES[mode];
    for (const choice of choices)
      choice.setAttribute('aria-pressed', String(choice.dataset.vibrationMode === mode));
    setOpen(false);
  }
  function setDisabled(disabled) {
    button.disabled = disabled;
    for (const choice of choices) choice.disabled = disabled;
    if (disabled) setOpen(false);
  }
  /* `action(mode)` é chamada quando o usuário escolhe um modo. */
  function onChoose(action) {
    for (const choice of choices) choice.onclick = () => action(choice.dataset.vibrationMode);
  }
  button.onclick = () => setOpen(options.hidden);
  document.addEventListener('pointerdown', event => {
    if (!button.contains(event.target) && !options.contains(event.target)) setOpen(false);
  });
  setMode('off');
  setDisabled(true);
  return menu;
}
