// O menu das vibrações: a chave que as liga e, na caixa das opções, a que mostra um modo por vez em vez de todos.
import { $ } from '../dom.js';

export function createVibrationMenu() {
  const shown = $('#chkVibration'),
    single = $('#chkSingleModes');
  /* `mode`: 'off', 'individual' ou 'all'. */
  const menu = {
    get mode() {
      if (!shown.checked) return 'off';
      return single.checked ? 'individual' : 'all';
    },
    setShown,
    setDisabled,
    onChange
  };
  /* As opções só valem com a vibração ligada. */
  function setShown(on) {
    shown.checked = on;
    $('#vibrationControls').disabled = !on;
  }
  function setDisabled(disabled) {
    shown.disabled = disabled;
    shown.closest('label').classList.toggle('unavailable', disabled);
  }
  /* `action(mode)` é chamada quando o usuário muda uma das duas chaves. */
  function onChange(action) {
    shown.onchange = () => {
      setShown(shown.checked);
      action(menu.mode);
    };
    single.onchange = () => action(menu.mode);
  }
  setShown(false);
  setDisabled(true);
  return menu;
}
