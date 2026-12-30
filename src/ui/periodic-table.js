// Tabela periódica para escolher um elemento.
import { EL } from '../modules/elements.js';
import { labelColor } from './colors.js';

const NOBLE_GASES = [2, 10, 18, 36, 54, 86, 118];
// Linha da grade em que ficam os lantanoides; os actinoides vão na seguinte. A linha 8 é um espaço.
const F_BLOCK_ROW = 9;

/* A posição de um elemento, pelo número atômico, numa grade de 18 colunas: { row, column }. As linhas 1 a 7 são os
   períodos. Os lantanoides (57 a 71) e os actinoides (89 a 103) ficam embaixo, fora dos períodos 6 e 7. */
export function periodicPosition(z) {
  const period = NOBLE_GASES.findIndex(last => z <= last) + 1,
    offset = z - (NOBLE_GASES[period - 2] ?? 0),
    fromEnd = NOBLE_GASES[period - 1] - z;
  if (period > 5 && offset > 2 && fromEnd > 14) return { row: F_BLOCK_ROW + period - 6, column: offset };
  const inFirstGroups = offset <= (period === 1 ? 1 : 2);
  return { row: period, column: inFirstGroups ? offset : 18 - fromEnd };
}

const DIRECTIONS = { ArrowLeft: [0, -1], ArrowRight: [0, 1], ArrowUp: [-1, 0], ArrowDown: [1, 0] };

/* Preenche `grid` com um botão por elemento e chama `onChoose(symbol)` quando um é escolhido. O Tab para num botão só,
   e as setas andam pela tabela. Devolve `select(symbol)`, que marca um elemento e põe o foco nele. */
export function createPeriodicTable(grid, onChoose) {
  const cells = new Map();
  for (const [symbol, { z, name }] of Object.entries(EL)) {
    if (!z) continue;
    const { row, column } = periodicPosition(z),
      button = document.createElement('button'),
      number = document.createElement('small');
    button.type = 'button';
    button.dataset.element = symbol;
    button.title = name[0].toUpperCase() + name.slice(1);
    button.setAttribute('aria-label', `${z} ${symbol}, ${name}`);
    button.style.gridArea = `${row} / ${column}`;
    // A folha de estilos usa a cor do modo atual.
    for (const mode of ['light', 'dark']) button.style.setProperty(`--on-${mode}`, labelColor(symbol, mode));
    button.tabIndex = -1;
    number.textContent = z;
    button.append(number, ' ' + symbol);
    cells.set(symbol, { button, row, column });
    grid.append(button);
  }
  for (const [row, range] of [
    [6, '57–71'],
    [7, '89–103']
  ]) {
    const note = document.createElement('span');
    note.textContent = range;
    note.style.gridArea = `${row} / 3`;
    grid.append(note);
  }
  const moveTo = target => {
    for (const { button } of cells.values()) button.tabIndex = button === target ? 0 : -1;
    target.focus();
  };
  grid.addEventListener('click', event => {
    const button = event.target.closest('[data-element]');
    if (button) onChoose(button.dataset.element);
  });
  grid.addEventListener('keydown', event => {
    const direction = DIRECTIONS[event.key],
      from = cells.get(event.target.closest('[data-element]')?.dataset.element);
    if (!direction || !from) return;
    event.preventDefault();
    // O próximo elemento na mesma linha ou coluna, saltando os espaços vazios.
    const [dr, dc] = direction,
      next = [...cells.values()]
        .map(cell => ({ cell, down: cell.row - from.row, right: cell.column - from.column }))
        .filter(({ down, right }) => (dr ? !right && down * dr > 0 : !down && right * dc > 0))
        .sort((a, b) => Math.abs(a.down + a.right) - Math.abs(b.down + b.right))[0];
    if (next) moveTo(next.cell.button);
  });
  return function select(symbol) {
    for (const [other, { button }] of cells) {
      button.classList.toggle('on', other === symbol);
      button.setAttribute('aria-pressed', String(other === symbol));
    }
    const { button } = cells.get(symbol);
    moveTo(button);
    button.scrollIntoView({ block: 'nearest', inline: 'center' });
  };
}
