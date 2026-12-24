// Fechar os diálogos: pelo botão e por um clique fora da caixa.
import { $, $$ } from './dom.js';

export function bindDialogs() {
  $$('dialog .close').forEach(b => (b.onclick = () => b.closest('dialog').close()));
  // Um clique fora da caixa (no fundo escurecido) fecha o diálogo, como o Esc. O clique só conta
  // se começar e terminar fora dela: selecionar texto e soltar o botão fora não fecha.
  const outsideDialog = (dialog, e) => {
    if (e.target !== dialog) return false;
    const r = dialog.getBoundingClientRect();
    return e.clientX < r.left || e.clientX > r.right || e.clientY < r.top || e.clientY > r.bottom;
  };
  $$('dialog').forEach(dialog => {
    let pressedOutside = false;
    dialog.addEventListener('pointerdown', e => (pressedOutside = outsideDialog(dialog, e)));
    dialog.addEventListener('click', e => {
      if (pressedOutside && outsideDialog(dialog, e)) dialog.close();
      pressedOutside = false;
    });
  });
  $('#btnCredits').onclick = () => $('#dlgCredits').showModal();
}
