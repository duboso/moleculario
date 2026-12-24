// O que toda a interface usa da página: busca de elementos, avisos, menus, arquivos e área de transferência.
export const $ = selector => document.querySelector(selector),
  $$ = selector => [...document.querySelectorAll(selector)];

export const escapeMarkup = s =>
  String(s).replace(
    /[&<>"']/g,
    c => ({ '&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;', "'": '&#39;' })[c]
  );

/* Avisos passageiros. Dentro de um diálogo aberto, o aviso precisa ser filho dele para aparecer por cima. */
let hideTimer = 0;
const toastEl = $('#toast');
function placeToast() {
  const target = document.querySelector('dialog[open]') || document.body;
  if (toastEl.parentElement !== target) target.append(toastEl);
}
function restoreToast() {
  if (toastEl.parentElement?.tagName === 'DIALOG' && !toastEl.parentElement.open) placeToast();
}
$$('dialog').forEach(d => d.addEventListener('close', restoreToast));
export function toast(message) {
  placeToast();
  toastEl.textContent = message;
  toastEl.style.opacity = 1;
  clearTimeout(hideTimer);
  hideTimer = setTimeout(() => (toastEl.style.opacity = 0), 3800);
}

/* Abre ou fecha um painel ligado a um botão. */
export function setExpanded(button, panel, open) {
  panel.hidden = !open;
  button.setAttribute('aria-expanded', String(open));
}

/* O giro da roda em px, qualquer que seja a unidade do navegador (px, linhas ou páginas). */
export function normalizedWheelDelta(event) {
  return event.deltaY * (event.deltaMode === 1 ? 33 : event.deltaMode === 2 ? 100 : 1);
}

export function downloadFile(name, data, type) {
  const b = data instanceof Blob ? data : new Blob([data], { type: type || 'text/plain' });
  const a = document.createElement('a');
  a.href = URL.createObjectURL(b);
  a.download = name;
  document.body.appendChild(a);
  a.click();
  setTimeout(() => {
    URL.revokeObjectURL(a.href);
    a.remove();
  }, 5000);
}

function copyTextFallback(text) {
  const area = document.createElement('textarea');
  area.value = text;
  area.setAttribute('readonly', '');
  area.style.cssText = 'position:fixed;left:-9999px;opacity:0';
  document.body.appendChild(area);
  area.select();
  area.setSelectionRange(0, text.length);
  let ok = false;
  try {
    ok = document.execCommand('copy');
  } finally {
    area.remove();
  }
  return ok;
}
export function copyText(text, copiedMessage, failureMessage) {
  const onCopied = () => toast(copiedMessage),
    onFailed = () => toast(failureMessage),
    onRefused = () => (copyTextFallback(text) ? onCopied() : onFailed());
  if (navigator.clipboard?.writeText) navigator.clipboard.writeText(text).then(onCopied, onRefused);
  else onRefused();
}
