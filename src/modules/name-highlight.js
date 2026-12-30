// Trechos do nome sistemático que destacam seus átomos no desenho: com o mouse por cima, com um toque ou
// pelo teclado (Tab entra no nome, as setas passam de um trecho a outro, Esc sai).
// `onChange(atoms)` recebe o conjunto de ids dos átomos do trecho ativo, ou null; `describe(atoms)` diz por extenso quais
// são os átomos de uma lista de ids.
// Para leitores de tela, o nome é uma lista (listbox) com o nome inteiro como rótulo, e cada trecho, uma opção com os seus
// átomos por extenso, escolhida pelo foco.
export function createNameHighlight(container, { onChange, describe }) {
  let parts = [],
    elements = [],
    inOrder = [],
    hovered = -1,
    focused = -1,
    active = -1;

  function refresh() {
    const next = hovered >= 0 ? hovered : focused;
    if (next === active) return;
    active = next;
    const lit = active >= 0 ? [active, ...parts[active].within] : [];
    elements.forEach((spans, k) => {
      for (const span of spans) span.classList.toggle('on', lit.includes(k));
      spans[0].setAttribute('aria-selected', String(k === active));
    });
    joinLit();
    onChange(active >= 0 ? new Set(parts[active].atoms) : null);
  }
  /* Os trechos acesos e vizinhos, na mesma linha, formam um destaque só: `joins-next` e `joins-previous` marcam os lados
     em que se encostam. */
  function joinLit() {
    const isLit = piece => piece?.span.classList.contains('on'),
      joined = inOrder.map((piece, i) => {
        const next = inOrder[i + 1];
        if (!isLit(piece) || !isLit(next) || piece.end !== next.start) return false;
        const last = [...piece.span.getClientRects()].at(-1),
          [first] = next.span.getClientRects();
        return Boolean(last && first) && Math.abs(last.bottom - first.bottom) < 1;
      });
    inOrder.forEach(({ span }, i) => {
      span.classList.toggle('joins-next', joined[i]);
      span.classList.toggle('joins-previous', Boolean(joined[i - 1]));
    });
  }
  const partOf = target => {
    const span = target instanceof Element ? target.closest('.name-part') : null;
    return span && container.contains(span) ? Number(span.dataset.part) : -1;
  };
  function focusPart(k) {
    elements.forEach((spans, i) => (spans[0].tabIndex = i === k ? 0 : -1));
    elements[k][0].focus({ preventScroll: true });
  }

  container.addEventListener('pointerover', event => {
    if (event.pointerType === 'touch') return;
    hovered = partOf(event.target);
    refresh();
  });
  container.addEventListener('pointerleave', () => {
    hovered = -1;
    refresh();
  });
  // Um toque mantém o destaque; outro no mesmo trecho, ou fora do nome, o retira. O clique do mouse não faz nada:
  // com ele, o destaque só acompanha o ponteiro.
  let focusedBefore = -1;
  document.addEventListener(
    'pointerdown',
    event => {
      focusedBefore = focused;
      if (focused >= 0 && partOf(event.target) < 0) document.activeElement.blur();
    },
    true
  );
  container.addEventListener('mousedown', event => {
    if (partOf(event.target) >= 0) event.preventDefault();
  });
  container.addEventListener('click', event => {
    const k = partOf(event.target);
    if (k < 0 || event.pointerType === 'mouse') return;
    if (k === focusedBefore) document.activeElement.blur();
    else focusPart(k);
  });
  container.addEventListener('focusin', event => {
    focused = partOf(event.target);
    refresh();
  });
  container.addEventListener('focusout', () => {
    focused = -1;
    refresh();
  });
  container.addEventListener('keydown', event => {
    const k = partOf(event.target);
    if (k < 0 || event.ctrlKey || event.metaKey || event.altKey) return;
    const last = elements.length - 1,
      to = {
        ArrowRight: Math.min(k + 1, last),
        ArrowDown: Math.min(k + 1, last),
        ArrowLeft: Math.max(k - 1, 0),
        ArrowUp: Math.max(k - 1, 0),
        Home: 0,
        End: last
      }[event.key];
    if (to !== undefined) focusPart(to);
    else if (event.key === 'Escape') event.target.blur();
    else return;
    event.preventDefault();
    event.stopPropagation();
  });

  /* Envolve num <span> os caracteres [start, end) do texto de `root`, sem mexer na formatação de dentro. */
  function wrap(root, start, end) {
    const walker = document.createTreeWalker(root, NodeFilter.SHOW_TEXT),
      range = document.createRange();
    let at = 0;
    while (walker.nextNode()) {
      const { length } = walker.currentNode.data;
      if (start >= at && start < at + length) range.setStart(walker.currentNode, start - at);
      if (end > at && end <= at + length) {
        range.setEnd(walker.currentNode, end - at);
        break;
      }
      at += length;
    }
    const span = document.createElement('span');
    span.className = 'name-part';
    span.append(range.extractContents());
    range.insertNode(span);
    return span;
  }

  /* O texto de um trecho com os que ele contém: pedaços vizinhos se juntam, os separados ficam com reticências. */
  function textOf(name, k) {
    const joined = [];
    for (const [start, end] of [k, ...parts[k].within]
      .flatMap(part => parts[part].spans)
      .sort((a, b) => a[0] - b[0]))
      if (joined.length && joined.at(-1)[1] === start) joined.at(-1)[1] = end;
      else joined.push([start, end]);
    return joined.map(([start, end]) => name.slice(start, end)).join(' … ');
  }
  /* Prepara os trechos do nome mostrado em `root` ([{ spans, atoms, within }] de namePartsIUPAC). O conteúdo de
     `root` acabou de ser escrito; o destaque anterior, se havia, termina. */
  function show(root, nextParts) {
    const name = root ? root.textContent : '';
    parts = root && nextParts ? nextParts : [];
    // Do fim para o começo, para que as posições dos trechos anteriores continuem valendo.
    const spans = parts
      .flatMap((part, k) => part.spans.map(([start, end]) => ({ k, start, end })))
      .sort((a, b) => b.start - a.start);
    elements = parts.map(() => []);
    inOrder = [];
    for (const { k, start, end } of spans) {
      const span = wrap(root, start, end);
      span.dataset.part = k;
      elements[k].unshift(span);
      inOrder.unshift({ span, start, end });
    }
    elements.forEach(([first, ...others], k) => {
      first.tabIndex = k === 0 ? 0 : -1;
      first.setAttribute('role', 'option');
      first.setAttribute('aria-selected', 'false');
      for (const span of others) span.setAttribute('aria-hidden', 'true');
      first.setAttribute('aria-label', `${textOf(name, k)}: ${describe(parts[k].atoms)}`);
    });
    if (parts.length) {
      root.setAttribute('role', 'listbox');
      root.setAttribute('aria-label', name);
      root.setAttribute('aria-orientation', 'horizontal');
      // O que sobra entre os trechos (hífens, "de") já está no rótulo da lista.
      for (const node of [...root.childNodes]) {
        if (node instanceof Element && (node.matches('.name-part') || node.querySelector('.name-part')))
          continue;
        const rest = document.createElement('span');
        rest.setAttribute('aria-hidden', 'true');
        node.replaceWith(rest);
        rest.append(node);
      }
    }
    hovered = focused = -1;
    refresh();
  }
  return Object.freeze({ show });
}
