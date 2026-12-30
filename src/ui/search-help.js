// A ajuda da busca: um painel sob o campo, com o que há de errado no nome digitado, o trecho em questão marcado e nomes
// parecidos que o app lê. Fica aberto até a pessoa mudar o texto, buscar de novo, clicar fora ou apertar Esc.
import { $, escapeMarkup } from './dom.js';

export function createSearchHelp(onChoose) {
  const panel = $('#searchHelp'),
    field = $('#search');
  const hide = () => panel.replaceChildren();
  /* `start` e `end`: o trecho marcado em `typed`, ou null; `label`: o que se diz acima dos nomes. */
  function show({ typed, message, start = null, end = null, label = 'Você quis dizer:', suggestions = [] }) {
    const text = (from, to) => escapeMarkup(typed.slice(from, to)),
      marked =
        start === null ? text(0) : text(0, start) + '<mark>' + text(start, end) + '</mark>' + text(end);
    panel.innerHTML =
      `<p class="help-typed">${marked}</p><p>${escapeMarkup(message)}</p>` +
      (suggestions.length
        ? `<p class="help-label">${escapeMarkup(label)}</p><div class="help-names">` +
          suggestions.map(name => `<button type="button">${escapeMarkup(name)}</button>`).join('') +
          '</div>'
        : '');
    for (const [k, button] of [...panel.querySelectorAll('button')].entries())
      button.onclick = () => {
        field.value = suggestions[k];
        onChoose(suggestions[k]);
      };
  }
  field.addEventListener('input', hide);
  document.addEventListener(
    'pointerdown',
    event => {
      if (!$('#searchForm').contains(event.target)) hide();
    },
    true
  );
  $('#searchForm').addEventListener('keydown', event => {
    if (event.key !== 'Escape' || !panel.firstChild) return;
    event.stopPropagation();
    hide();
    field.focus();
  });
  return { show, hide };
}
