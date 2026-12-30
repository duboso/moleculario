// O modo claro e o escuro: as cores das barras, dos menus e do editor 2D. O fundo do visualizador 3D tem um botão próprio.
import { $ } from './dom.js';

/* Liga o botão do cabeçalho à opção guardada. `onChange()`: o modo mudou, e o que não segue o CSS precisa ser redesenhado. */
export function bindTheme({ settings, onChange }) {
  const button = $('#btnTheme');
  function apply(isDark) {
    document.documentElement.dataset.theme = isDark ? 'dark' : 'light';
    button.title = isDark ? 'Mudar para o modo claro' : 'Mudar para o modo escuro';
    button.setAttribute('aria-label', button.title);
    $('meta[name="theme-color"]').content = isDark ? '#1e242d' : '#ffffff';
  }
  apply(settings.get('darkMode'));
  settings.watch('darkMode', isDark => {
    apply(isDark);
    onChange();
  });
  button.onclick = () => settings.set('darkMode', !settings.get('darkMode'));
}
