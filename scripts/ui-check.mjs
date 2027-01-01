// Conferência da interface num Chromium sem janela.
//   node scripts/ui-check.mjs              exercita o app e mostra o resultado de cada etapa
//   node scripts/ui-check.mjs --hashes     mostra também a impressão digital dos canvases 2D e 3D,
//                                          para comparar o desenho antes e depois de uma mudança
// Termina com erro se o console do navegador registrar algum erro ou exceção, ou se o destaque do
// nome se comportar mal.
import path from 'node:path';
import { fileURLToPath } from 'node:url';

import { openBrowser, sleep } from './browser.mjs';

const root = path.resolve(path.dirname(fileURLToPath(import.meta.url)), '..');
const page = path.join(root, 'index.html');
// Uma ciclodextrina de 23 açúcares, que demora mais que o tempo do aviso para ser desenhada.
const SLOW_DRAWING =
  'OCC1OC2OC3C(CO)OC(OC4C(CO)OC(OC5C(CO)OC(OC6C(CO)OC(OC7C(CO)OC(OC8C(CO)OC(OC9C(CO)OC(OC%10C(CO)OC(OC%11C(CO)OC(OC%12C(CO)OC(OC%13C(CO)OC(OC%14C(CO)OC(OC%15C(CO)OC(OC%16C(CO)OC(OC%17C(CO)OC(OC%18C(CO)OC(OC%19C(CO)OC(OC%20C(CO)OC(OC%21C(CO)OC(OC%22C(CO)OC(OC%23C(CO)OC(OC%24C(CO)OC(OC1C(O)C2O)C(O)C%24O)C(O)C%23O)C(O)C%22O)C(O)C%21O)C(O)C%20O)C(O)C%19O)C(O)C%18O)C(O)C%17O)C(O)C%16O)C(O)C%15O)C(O)C%14O)C(O)C%13O)C(O)C%12O)C(O)C%11O)C(O)C%10O)C(O)C9O)C(O)C8O)C(O)C7O)C(O)C6O)C(O)C5O)C(O)C4O)C(O)C3O';
// Uma molécula cuja relaxação demora: o paclitaxel, sem a estereoquímica.
const SLOW_RELAXATION =
  'CC1=C2C(C(=O)C3(C(CC4C(C3C(C(C2(C)C)(CC1OC(=O)C(C(c5ccccc5)NC(=O)c6ccccc6)O)O)OC(=O)c7ccccc7)(CO4)OC(=O)C)O)C)OC(=O)C';
const showHashes = process.argv.includes('--hashes');
// Sem placa de vídeo: o visualizador 3D desenha pelo processador.
const { send, evaluate, waitFor, problems, close } = await openBrowser({ args: ['--disable-gpu'] });
// O estado de todos os controles da página.
const CONTROLS = `[...document.querySelectorAll('input, select')]
  .map(e => e.id + '=' + (e.type === 'checkbox' ? e.checked : e.value)).join(' ')`;

try {
  /* Espera o app terminar: nada em cálculo e os textos parados por um tempo maior que o do aviso "calculando o nome"
     (NAME_PENDING_NOTICE_MS, 200 ms), antes do qual a falta do nome não aparece. O tempo é contado na página, que atrasa
     junto com o app num computador ocupado. */
  const settled = () =>
    evaluate(`new Promise(resolve => {
      const start = performance.now(),
        state = () =>
          ['#info2d', '#info3d', '#relaxingNotice', '#toast'].map(id => document.querySelector(id).innerHTML).join('|');
      let last = state(),
        quiet = 0;
      const timer = setInterval(() => {
        const now = state();
        quiet = now === last && !/calculando/i.test(now) ? quiet + 1 : 0;
        last = now;
        const late = performance.now() - start > 30000;
        if (quiet < 16 && !late) return;
        clearInterval(timer);
        requestAnimationFrame(() => requestAnimationFrame(() => resolve(!late)));
      }, 25);
    })`).then(done => done || problems.push('demorou demais: o app não terminou de calcular'));
  const loaded = async () => {
    await waitFor(
      'abrir a página',
      `document.readyState === 'complete' && document.querySelector('#molList option')`
    );
    await settled();
  };
  await send('Page.navigate', { url: 'file://' + page });
  // Na primeira visita, o app abre com o heliceno de oito anéis.
  await waitFor(
    'a molécula da primeira visita',
    `document.querySelector('#info2d')?.textContent.includes('C34H20')`
  );
  await loaded();
  const initialControls = await evaluate(CONTROLS);

  const text = selector => evaluate(`document.querySelector(${JSON.stringify(selector)}).innerText`);
  const click = selector => evaluate(`document.querySelector(${JSON.stringify(selector)}).click()`);
  const hash = selector =>
    evaluate(`(() => {
      const canvas = document.querySelector(${JSON.stringify(selector)}),
        data = canvas.getContext('2d').getImageData(0, 0, canvas.width, canvas.height).data;
      let h = 2166136261;
      for (let i = 0; i < data.length; i++) h = Math.imul(h ^ data[i], 16777619);
      return (h >>> 0).toString(16);
    })()`);
  const search = async query => {
    // O verbete é refeito quando a estrutura é carregada, e a marca some; uma busca recusada só mostra o aviso.
    await evaluate(`(() => {
      document.querySelector('#info2d').append(Object.assign(document.createElement('i'), { id: 'before', hidden: true }));
      document.querySelector('#toast').textContent = '';
      document.querySelector('#searchHelp').replaceChildren();
      document.querySelector('#search').value = ${JSON.stringify(query)};
      document.querySelector('#searchForm').requestSubmit();
    })()`);
    await waitFor(
      'busca ' + query,
      `!document.querySelector('#before') || document.querySelector('#toast').textContent ||
        document.querySelector('#searchHelp').textContent`
    );
    await settled();
    await evaluate(`document.querySelector('#before')?.remove()`);
  };
  const report = async (label, selector = '#info2d', canvas = null) => {
    const line = (await text(selector)).replace(/\n/g, ' | ');
    console.log(`${label}: ${line}${showHashes && canvas ? `  [${await hash(canvas)}]` : ''}`);
  };

  // O modelo é relaxado sozinho; sem isso, a simetria deste é outra.
  const firstModel = await text('#info3d');
  if (firstModel !== 'simetria C2') problems.push(`3D da primeira visita: "${firstModel}"`);
  for (const query of ['cafeína', 'CC(=O)Oc1ccccc1C(=O)O', 'C'.repeat(20), 'ácido 2-(acetiloxi)benzoico']) {
    await search(query);
    await report(query, '#info2d', '#c2d');
    await report(query + ' (3D)', '#info3d', '#c3d');
  }
  // Isótopos na fórmula, avisos do leitor e o editor vazio ao recarregar a página.
  const expect = (label, found, expected) => {
    console.log(label + ': ' + found);
    if (!String(found).includes(expected)) problems.push(`${label}: esperava "${expected}", veio "${found}"`);
  };
  await search('CN(=O)=O');
  const nitro = await text('#info2d');
  expect('nitro com N pentavalente', nitro, 'nitrometano');
  if (nitro.includes('⚠')) problems.push('nitro com N pentavalente: aviso de valência');
  await evaluate(
    `Object.defineProperty(navigator, 'clipboard', { configurable: true, value: { writeText: async text => (window.copied = text) } })`
  );
  await click('#expSmiles');
  await waitFor('copiar o SMILES', 'window.copied');
  expect('nitro com cargas separadas', await evaluate('window.copied'), '[N+]');
  await search('CN(=C)=C');
  expect('N com cinco ligações', await text('#info2d'), '⚠');
  await search('[13CH3:1]C([2H])O');
  expect('aviso de mapa', await text('#toast'), 'mapas de átomos');
  const formula = await text('#info2d');
  await evaluate('window.copied = null');
  expect('fórmula com isótopos', formula.replace(/\s/g, ''), '13C');
  await evaluate(
    `Object.defineProperty(navigator, 'clipboard', { configurable: true, value: { writeText: async text => (window.copied = text) } })`
  );
  await click('#expSmiles');
  await waitFor('copiar o SMILES', 'window.copied');
  expect('SMILES copiado', await evaluate('window.copied'), '[13CH3]');
  // Recarregar traz de volta a molécula e as opções guardadas, e o resto ao padrão: o navegador não pode devolver as
  // marcações de antes, que o app não conhece.
  const controls = () => evaluate(CONTROLS),
    style = () =>
      evaluate(`document.querySelector('[data-style-choice][aria-pressed=true]').dataset.styleChoice`),
    reload = async () => {
      await evaluate('window.beforeReload = true');
      await send('Page.reload');
      await waitFor('recarregar a página', '!window.beforeReload');
      await loaded();
    },
    drawing = await hash('#c2d');
  await reload();
  if ((await text('#info2d')) !== formula)
    problems.push('a molécula não voltou igual: ' + (await text('#info2d')));
  if ((await hash('#c2d')) !== drawing) problems.push('o desenho não voltou igual ao recarregar a página');
  await click('[data-style-choice=sticks]');
  const changed = await evaluate(`(() => {
    // As caixas do 3D ligadas a uma do 2D mudam com ela.
    for (const e of document.querySelectorAll('input[type=checkbox]:not(:disabled, #chkLonePairs3D, #chkResonance3D)')) e.click();
    // As opções do mapa de potencial só valem com ele ligado, o que o laço acabou de fazer.
    document.getElementById('chkColorBlindMap').click();
    for (const [id, value] of [['potScale', 60], ['ringAtomCount', 12]]) document.getElementById(id).value = value;
    return [...document.querySelectorAll('input, select')].filter(e => e.autocomplete !== 'off').map(e => e.id).join(' ');
  })()`);
  if (changed) problems.push('controles que o navegador pode restaurar ao recarregar: ' + changed);
  await reload();
  const kept = ['chkLonePairs', 'chkLonePairs3D', 'chkAutoCharge'].reduce(
    (all, id) => all.replace(id + '=true', id + '=false'),
    initialControls.replace('chkColorBlindMap=false', 'chkColorBlindMap=true')
  );
  if ((await controls()) !== kept)
    problems.push('controles diferentes dos guardados depois de recarregar: ' + (await controls()));
  expect('estilo do 3D depois de recarregar', await style(), 'sticks');
  // A nuvem das ligações: a deslocalização fica indisponível, e um elemento sem parâmetros tira o estilo, que depois volta.
  await click('[data-style-choice=waves]');
  await waitFor(
    'a nuvem das ligações',
    `document.querySelector('#info3d').dataset.note?.startsWith('nuvem')`
  );
  const isOff = id => evaluate(`document.querySelector('${id}').disabled`);
  if (!(await isOff('#chkResonance3D')))
    problems.push('deslocalização disponível junto da nuvem das ligações');
  // As opções da nuvem valem só até a página ser fechada, e os pares livres desligados entram na nuvem.
  await evaluate(`(() => {
    const slider = document.querySelector('#cloudOpacity');
    slider.value = 0.6;
    slider.dispatchEvent(new Event('input', { bubbles: true }));
  })()`);
  await click('[data-cloud-colors=parts]');
  await click('[data-cloud-colors=one]');
  if (/cloud/.test(await evaluate(`localStorage.getItem('moleculario:opcoes')`)))
    problems.push('as opções da nuvem ficaram guardadas');
  // Aqui, os pares livres estão desligados.
  const hasNote = text => `document.querySelector('#info3d').dataset.note?.includes('${text}')`;
  await waitFor('a nuvem com os pares livres', hasNote('valência'));
  await click('#chkLonePairs3D');
  await waitFor('a nuvem só das ligações', hasNote('das ligações'));
  await click('#chkLonePairs3D');
  await waitFor('a nuvem de novo com os pares livres', hasNote('valência'));
  await search('F[U](F)(F)(F)(F)F');
  expect('estilo sem parâmetros', await style(), 'bs');
  if (!(await isOff('[data-style-choice=waves]'))) problems.push('nuvem disponível sem parâmetros');
  await search('CCO');
  expect('estilo de volta', await style(), 'waves');
  // As opções voltam ao padrão, para o resto da conferência, e o editor vazio não deixa nada guardado.
  await evaluate(
    `for (const id of ['chkLonePairs', 'chkAutoCharge', 'chkPotential', 'chkColorBlindMap', 'chkPotential']) document.getElementById(id).click()`
  );
  await click('[data-style-choice=bs]');
  await click('#btnClear');
  await reload();
  if ((await controls()) !== initialControls)
    problems.push('controles fora do padrão depois de recarregar: ' + (await controls()));
  if (await text('#info2d')) problems.push('o app não abriu vazio: ' + (await text('#info2d')));
  expect(
    'dados no navegador com o editor vazio',
    await evaluate('Object.keys(localStorage).sort().join()'),
    'moleculario:opcoes,moleculario:visitado'
  );
  // Um desenho demorado é avisado no lugar dele, e não no rodapé da página.
  const notice = () => evaluate(`document.querySelector('#drawingNotice').textContent`);
  await evaluate(`(() => {
    document.querySelector('#search').value = ${JSON.stringify(SLOW_DRAWING)};
    document.querySelector('#searchForm').requestSubmit();
  })()`);
  await waitFor('o aviso do desenho', `document.querySelector('#drawingNotice').textContent`);
  expect('aviso do desenho', await notice(), 'Desenhando');
  if (await text('#toast')) problems.push('o aviso do desenho apareceu também no rodapé');
  await search('benzeno');
  if (await notice()) problems.push('o aviso do desenho ficou depois de outra busca');
  // Destaque dos átomos a partir do nome: com o mouse, só enquanto ele está em cima; no toque, até o próximo; no teclado,
  // com Tab, setas e Esc.
  await search('ácido 4-aminobenzoico');
  /* O evento foi tratado e o desenho, refeito. */
  const drawn = () =>
    evaluate(
      `new Promise(resolve => requestAnimationFrame(() => requestAnimationFrame(() => setTimeout(resolve, 20))))`
    );
  const mouse = async (type, place, button = {}) => {
      await send('Input.dispatchMouseEvent', { type, ...place, ...button });
      await drawn();
    },
    press = async key => {
      for (const type of ['keyDown', 'keyUp']) await send('Input.dispatchKeyEvent', { type, key, code: key });
      await drawn();
    },
    placeOf = part =>
      evaluate(`(() => {
        const element = [...document.querySelectorAll('.name-part')].find(item => item.textContent === ${JSON.stringify(part)}),
          box = element?.getBoundingClientRect();
        return box ? { x: box.x + box.width / 2, y: box.y + box.height / 2 } : { x: 1, y: 1 };
      })()`),
    outside = { x: 1, y: 1 },
    left = { button: 'left', clickCount: 1 };
  await mouse('mouseMoved', outside);
  // O que um leitor de tela recebe: a descrição do editor com o nome inteiro, e o nome como uma lista de trechos com os
  // seus átomos.
  const { nodes } = (await send('Accessibility.getFullAXTree')).result,
    accessible = nodes
      .filter(node => !node.ignored)
      .map(node => ({
        role: node.role?.value,
        name: node.name?.value ?? '',
        description: node.description?.value ?? ''
      })),
    editor = accessible.find(node => node.name === 'Editor molecular 2D' && node.description),
    list = accessible.find(node => node.role === 'listbox' && node.name === 'ácido 4-aminobenzoico'),
    options = accessible
      .filter(node => node.role === 'option' && node.name.includes(': '))
      .map(node => node.name);
  if (!editor?.description.startsWith('ácido 4-aminobenzoico, '))
    problems.push(`leitor de tela: a descrição do editor é "${editor?.description.slice(0, 80)}"`);
  if (!list) problems.push('leitor de tela: o nome não aparece inteiro');
  if (options.join(' | ') !== 'ácido … benzoico: 7 carbonos e 2 oxigênios | 4-amino: 1 nitrogênio')
    problems.push(`leitor de tela: os trechos são "${options.join(' | ')}"`);
  const amino = await placeOf('4-amino'),
    // Pixels da cor do destaque (NAME_HIGHLIGHT_COLOR). O canvas inteiro não serve de comparação: sem janela, o
    // navegador varia alguns pixels de uma pintura para outra.
    highlighted = () =>
      evaluate(`(() => {
        const canvas = document.querySelector('#c2d'),
          { data } = canvas.getContext('2d').getImageData(0, 0, canvas.width, canvas.height);
        let count = 0;
        for (let i = 0; i < data.length; i += 4)
          if (data[i] === 0xbf && data[i + 1] === 0xe3 && data[i + 2] === 0xda) count++;
        return count;
      })()`);
  const expectLit = async (step, expected) => {
    const lit = await evaluate(
        `[...document.querySelectorAll('.name-part.on')].map(part => part.textContent).join(' … ')`
      ),
      painted = (await highlighted()) > 0;
    if (lit !== expected) problems.push(`destaque (${step}): aceso "${lit}" em vez de "${expected}"`);
    if (painted !== Boolean(expected))
      problems.push(`destaque (${step}): o desenho ${painted ? 'ficou aceso' : 'não acendeu'}`);
  };
  await mouse('mouseMoved', amino);
  await expectLit('mouse', '4-amino');
  await mouse('mouseMoved', await placeOf('benzoico'));
  await expectLit('outro trecho', 'ácido … benzoico');
  await mouse('mouseMoved', amino);
  await mouse('mousePressed', amino, left);
  await mouse('mouseReleased', amino, left);
  await mouse('mouseMoved', outside);
  await expectLit('depois do clique', '');
  await evaluate(`document.querySelector('.name-part[tabindex="0"]').focus()`);
  await press('ArrowRight');
  await expectLit('seta', '4-amino');
  await press('Escape');
  await expectLit('Esc', '');
  await send('Emulation.setTouchEmulationEnabled', { enabled: true });
  for (const [step, expected] of [
    ['toque', '4-amino'],
    ['segundo toque', '']
  ]) {
    await send('Input.dispatchTouchEvent', { type: 'touchStart', touchPoints: [amino] });
    await send('Input.dispatchTouchEvent', { type: 'touchEnd', touchPoints: [] });
    // O navegador ainda manda eventos de mouse depois do toque, que não podem mudar o destaque.
    await sleep(500);
    await expectLit(step, expected);
  }
  await send('Emulation.setTouchEmulationEnabled', { enabled: false });
  console.log('destaque do nome: mouse, clique, teclado, toque e leitor de tela conferidos');
  // Teclado: o Tab entra no menu aberto, sai dele para o botão seguinte da barra e o fecha; o editor diz os vizinhos do átomo.
  const focused = () =>
      evaluate(`(({ id, dataset }) => id || dataset.ring || dataset.el)(document.activeElement)`),
    focus = selector => evaluate(`document.querySelector('${selector}').focus()`);
  for (const [button, first, last, next] of [
    ['#btnViewMenu', 'btnStyleMenu', '#btnStereo', 'btnPropertiesMenu'],
    ['#ringMenu', '3', '#btnCustomRing', 'H']
  ]) {
    await click(button);
    await focus(button);
    await press('Tab');
    expect(`Tab no menu de ${button}`, await focused(), first);
    await focus(last);
    await press('Tab');
    expect(`Tab depois do menu de ${button}`, await focused(), next);
    expect(`menu de ${button}`, await evaluate(`document.querySelector('${button}').ariaExpanded`), 'false');
  }
  await search('ácido acético');
  await focus('#c2d');
  for (const key of ['Home', 'ArrowRight', 'ArrowLeft']) await press(key);
  expect('vizinhos do átomo', await text('#keyboardStatus2d'), 'ligado a C, O (dupla) e O');
  // Editor: a posição dos átomos define E ou Z, e apagar durante um arrasto não deixa ligação solta.
  await click('#btnClear');
  const canvasBox = await evaluate(`(() => {
      const { x, y, width, height } = document.querySelector('#c2d').getBoundingClientRect();
      return { x: x + width / 2, y: y + height / 2 };
    })()`),
    // Um zigue-zague de quatro carbonos com ligações do tamanho padrão (BL), na escala do editor vazio.
    chain = [
      [-52, 10],
      [-17.4, -10],
      [17.3, 10],
      [52, -10]
    ].map(([x, y]) => ({ x: canvasBox.x + x, y: canvasBox.y + y })),
    dragMouse = async (from, to, during = null) => {
      await mouse('mouseMoved', from);
      await mouse('mousePressed', from, left);
      await mouse(
        'mouseMoved',
        { x: (from.x + to.x) / 2, y: (from.y + to.y) / 2 },
        { button: 'left', buttons: 1 }
      );
      await mouse('mouseMoved', to, { button: 'left', buttons: 1 });
      await during?.();
      await mouse('mouseReleased', to, left);
      await settled();
    },
    expectName = async (step, expected) => {
      const name = (await text('#info2d')).split('\n')[0];
      if (name !== expected) problems.push(`editor (${step}): o nome é "${name}" em vez de "${expected}"`);
    };
  for (let k = 0; k < 3; k++) {
    await click(`[data-order="${k === 1 ? 2 : 1}"]`);
    await dragMouse(chain[k], chain[k + 1]);
  }
  await expectName('dupla desenhada', '(2E)-but-2-eno');
  await click('[data-tool="select"]');
  const other = { x: chain[3].x - 17, y: chain[3].y + 55 };
  await dragMouse(chain[3], other);
  await expectName('átomo arrastado para o outro lado', '(2Z)-but-2-eno');
  // O primeiro átomo dá a posição da grade, que não o acompanha.
  const corner2D = () =>
      evaluate(`(() => {
        const canvas = document.querySelector('#c2d');
        return canvas.getContext('2d').getImageData(0, canvas.height - 200, 200, 200).data.join();
      })()`),
    still = await corner2D(),
    lifted = { x: chain[0].x + 6, y: chain[0].y - 18 };
  await dragMouse(chain[0], lifted);
  if ((await corner2D()) !== still) problems.push('a grade se mexeu com o átomo arrastado');
  await dragMouse(lifted, chain[0]);
  await evaluate(`document.querySelector('#c2d').focus()`);
  await dragMouse(other, chain[3], () => press('Delete'));
  await expectName('Delete durante o arrasto', '(2Z)-but-2-eno');
  await mouse('mouseMoved', other);
  await press('Delete');
  await settled();
  await expectName('Delete depois do arrasto', 'propeno');
  console.log('editor: E/Z pela posição e Delete durante o arrasto conferidos');
  // Uma relaxação demorada é avisada, com os controles do 3D desligados; outra molécula a interrompe.
  const relaxing = () =>
    evaluate(`[
      document.querySelector('#relaxingNotice').textContent,
      document.querySelector('#info3d').textContent,
      document.querySelector('.viewer-controls').inert ? 'desligados' : 'ligados'
    ].join('|')`);
  await evaluate(`(() => {
    document.querySelector('#search').value = ${JSON.stringify(SLOW_RELAXATION)};
    document.querySelector('#searchForm').requestSubmit();
  })()`);
  await waitFor('o aviso da relaxação', `document.querySelector('#relaxingNotice').textContent`);
  expect('durante a relaxação', await relaxing(), 'Calculando estrutura…||desligados');
  await waitFor(
    'a contagem das partidas extras',
    `/^Procurando uma forma melhor… \\(\\d de 8\\)$/.test(document.querySelector('#relaxingNotice').textContent)`
  );
  // Um arrasto cancelado no meio dela: o cálculo recomeça.
  await click('[data-tool="chain"]');
  const corner = { x: canvasBox.x - 200, y: canvasBox.y - 150 };
  await mouse('mousePressed', corner, left);
  await mouse('mouseMoved', { ...corner, x: corner.x + 80 }, { button: 'left', buttons: 1 });
  await press('Delete');
  await mouse('mouseReleased', corner, left);
  await waitFor(
    'o 3D depois do arrasto cancelado',
    `document.querySelector('#info3d').textContent === 'Calculando 3D…'`
  );
  await search('benzeno');
  expect('depois da relaxação', await relaxing(), '|simetria D6h|ligados');
  // Fechar uma ponte põe a gaiola em perspectiva, sem mexer no resto do desenho; desfazer devolve o que foi desenhado.
  await click('#btnClear');
  const hexagon = Array.from({ length: 6 }, (_, k) => ({
      x: canvasBox.x + 40 * Math.cos((k * Math.PI) / 3 + Math.PI / 6),
      y: canvasBox.y + 40 * Math.sin((k * Math.PI) / 3 + Math.PI / 6)
    })),
    // Os átomos do editor, com as posições, que ele guarda ao sair da página.
    atomsOf = () =>
      evaluate(`(() => {
        window.dispatchEvent(new Event('pagehide'));
        return JSON.parse(JSON.parse(localStorage.getItem('moleculario:molecula')).mol).atoms;
      })()`),
    deepCount = async () => (await atomsOf()).filter(({ z }) => z !== undefined).length;
  await click('[data-order="1"]');
  await dragMouse(
    { x: canvasBox.x - 150, y: canvasBox.y - 80 },
    { x: canvasBox.x - 110, y: canvasBox.y - 80 }
  );
  const apart = JSON.stringify((await atomsOf()).map(({ x, y }) => [x, y]));
  for (let k = 0; k < 6; k++) await dragMouse(hexagon[k], hexagon[(k + 1) % 6]);
  await dragMouse(hexagon[0], canvasBox);
  expect('sem ponte, nada de perspectiva', await deepCount(), 0);
  await dragMouse(canvasBox, hexagon[3]);
  await sleep(400);
  await settled();
  expect('a ponte fechada põe a gaiola em perspectiva', await deepCount(), 7);
  expect(
    'a outra molécula fica onde estava',
    JSON.stringify((await atomsOf()).slice(0, 2).map(({ x, y }) => [x, y])),
    apart
  );
  await click('#btnUndo');
  await settled();
  expect('desfazer devolve o desenho feito à mão', await deepCount(), 0);
  await expectName('gaiola desfeita', 'biciclo[2.2.1]heptano—etano (1/1)');
  console.log('editor: perspectiva ao fechar uma ponte conferida');
  // Teclado: a cadeia cresce com Enter, e a borracha apaga a ligação entre dois átomos escolhidos com Espaço.
  await click('#btnClear');
  await evaluate(`document.querySelector('#c2d').focus()`);
  for (const key of ['z', 'Enter', 'Enter', 'Enter', 'Enter']) await press(key);
  await settled();
  await expectName('cadeia pelo teclado', 'butano');
  for (const key of ['e', 'Home', ' ', 'ArrowRight', ' ']) await press(key);
  await settled();
  await expectName('ligação apagada pelo teclado', 'propano—metano (1/1)');
  // Com o foco num botão da barra, o atalho o leva para o desenho: o Enter usa a ferramenta, e não o botão.
  await click('#btnClear');
  await evaluate(`document.querySelector('[data-el="N"]').focus()`);
  for (const key of ['z', 'Enter', 'Enter', 'Enter']) await press(key);
  await settled();
  await expectName('cadeia com o foco na barra', 'propano');
  console.log('editor: cadeia e borracha pelo teclado conferidas');
  await click('#moreEl');
  await click('[data-element="S"]');
  if (
    (await evaluate(`document.querySelector('#dlgElements').open`)) ||
    (await text('#moreElSymbol')) !== 'S'
  )
    problems.push('tabela periódica: escolher S não fechou a tabela ou não selecionou o elemento');
  // Um grupo R: pela tabela e pela tecla, que passa ao seguinte. A estrutura fica sem massa.
  await click('#moreEl');
  await click('#groupList button:nth-child(2)');
  if ((await text('#moreElSymbol')) !== 'R¹') problems.push('grupo R: escolher R¹ não o selecionou');
  await press('r');
  if ((await text('#moreElSymbol')) !== 'R²') problems.push('grupo R: a tecla R não passou ao seguinte');
  await click('#btnClear');
  await dragMouse(chain[0], chain[1]);
  await settled();
  if (/g\/mol/.test(await text('#info2d'))) problems.push('grupo R: a massa aparece');
  // O elemento escolhido continua em uso com a ferramenta de ligação.
  await click('#btnClear');
  await click('[data-el="N"]');
  await click('[data-order="2"]');
  await dragMouse(chain[0], chain[1]);
  await expectName('elemento em uso com a ligação', 'diazeno');
  // O itálico dos descritores, do hidrogênio indicado e das letras de fusão.
  await search('morfina');
  const italics = await evaluate(
    `[...document.querySelectorAll('#info2d .entry-name i')].map(i => i.textContent).join('')`
  );
  if (italics !== 'RRSRSHe') problems.push(`itálico do nome da morfina: "${italics}"`);
  // Numa tela de outro tamanho, a molécula é enquadrada como se fosse buscada nela.
  const resize = async (width, height) => {
      await send('Emulation.setDeviceMetricsOverride', {
        width,
        height,
        deviceScaleFactor: 1,
        mobile: false
      });
      await settled();
    },
    // O retângulo do que não é branco nem da grade.
    drawnBox = () =>
      evaluate(`(() => {
        const canvas = document.querySelector('#c2d'),
          { width, height } = canvas,
          { data } = canvas.getContext('2d').getImageData(0, 0, width, height),
          box = [width, height, 0, 0];
        for (let i = 0; i < data.length; i += 4) {
          if (data[i + 1] > 150) continue;
          const x = (i / 4) % width,
            y = Math.floor(i / 4 / width);
          box.splice(0, 4, Math.min(box[0], x), Math.min(box[1], y), Math.max(box[2], x), Math.max(box[3], y));
        }
        return box.join();
      })()`);
  await resize(844, 390);
  const refitted = await drawnBox();
  await search('cafeína');
  await search('morfina');
  expect('tamanho da tela: enquadramento', refitted, await drawnBox());
  await resize(1400, 900);
  console.log('itálico do nome e mudança de tamanho conferidos');
  await search('C1CCCCC');
  expect('anel aberto no SMILES', await text('#toast'), 'SMILES inválido');
  await search('cafeína');
  await search('xyzpto-2-ol');
  expect('nome inválido', (await text('#searchHelp')).replace(/\n+/g, ' | '), 'não faz parte');
  await search('2-cloropropno');
  expect('trecho do erro', await text('#searchHelp mark'), 'propno');
  await click('#searchHelp button');
  await waitFor('sugestão da busca', `!document.querySelector('#searchHelp').textContent`);
  await settled();
  await expectName('sugestão da busca', '2-cloropropano');
  // Sem a carga do metal, o app oferece as possíveis. Hidratos: a forma preferida em destaque e a clássica embaixo.
  await search('sulfato de cobre pentahidratado');
  expect('metal sem a carga', (await text('#searchHelp')).replace(/\n+/g, ' | '), 'Escolha uma:');
  await click('#searchHelp button:nth-of-type(2)');
  await waitFor('escolha da carga', `!document.querySelector('#searchHelp').textContent`);
  await settled();
  await expectName('hidrato', 'sulfato de cobre(2+)—água (1/5)');
  expect(
    'hidrato, linha de baixo',
    await text('#info2d .entry-common'),
    'sulfato de cobre(2+) penta-hidratado'
  );
  // Fosfatos numa cadeia com heteroátomos: embaixo, a forma com eles como prefixos, que chega depois do nome.
  await search('ácido 2,3-bis(fosfono-oxi)propanoico');
  await settled();
  await expectName(
    'fosfatos na cadeia',
    'ácido 1,1,6,6-tetra-hidroxi-1,6-dioxo-2,5-dioxa-1λ⁵,6λ⁵-difosfa-hexano-3-carboxílico'
  );
  await waitFor('forma com prefixos', `!!document.querySelector('#info2d .entry-common')`);
  expect(
    'fosfatos na cadeia, linha de baixo',
    await text('#info2d .entry-common'),
    'ácido 2,3-bis(fosfono-oxi)propanoico'
  );
  await search('glicose mono-hidratada');
  expect('hidrato de nome comum', await text('#info2d .entry-name'), '—água (1/1)');
  // Num aduto, cada parte pode ter um nome comum, e a ordem é a das classes.
  await search('piridina—álcool etílico (1/1)');
  await expectName('aduto', 'etanol—piridina (1/1)');
  // Um nome que serve para duas moléculas oferece as duas.
  await search('trans-1,2-dimetilciclo-hexano');
  expect('trans com duas moléculas', (await text('#searchHelp')).replace(/\n+/g, ' | '), 'Escolha uma:');
  await click('#searchHelp button:nth-of-type(2)');
  await waitFor('escolha da molécula', `!document.querySelector('#searchHelp').textContent`);
  await settled();
  await expectName('escolha da molécula', '(1S,2S)-1,2-dimetilciclo-hexano');
  // O número elevado de um N com sobrescrito composto; as marcas, invisíveis, ficam no texto.
  await search('CNc1ccc(cc1)-c1ccc(cc1)-c1ccc(N)cc1');
  await expectName('N com sobrescrito composto', 'N^(1⁴)-metil[1¹,2¹:2⁴,3¹-terfenil]-1⁴,3⁴-diamina');
  expect('número elevado', await text('#info2d .entry-name sup'), '1⁴');
  // A ferramenta de radical, num carbono desenhado: um elétron, dois elétrons, nenhum.
  await click('#btnClear');
  await click('[data-el="C"]');
  await click('[data-order="1"]');
  await dragMouse(chain[0], chain[1]);
  await click('[data-tool="radical"]');
  for (const name of ['etila', 'etilideno', 'etano']) {
    await dragMouse(chain[1], chain[1]);
    await expectName('ferramenta de radical', name);
  }
  await click('[data-tool="select"]');
  await search('metilideno');
  expect('nome comum do carbeno', await text('#info2d .entry-common'), 'carbeno');
  await search('cafína');
  expect('nome comum parecido', await text('#searchHelp button'), 'cafeína');
  // Nome da geometria: só com um único átomo central, e desligado até alguém pedir. Os pares livres começam ligados.
  const option = id =>
    evaluate(`(({ checked, disabled }) => checked + ' ' + disabled)(document.querySelector('${id}'))`);
  await search('pentafluoreto de iodo');
  const pentafluoride = await text('#info2d');
  // Nos compostos binários, o nome de composição em destaque e o sistemático embaixo.
  expect('halogênio com cinco ligações', pentafluoride, 'iodano');
  expect('nome de composição em destaque', await text('#info2d .entry-name'), 'pentafluoreto de iodo');
  if (pentafluoride.includes('⚠')) problems.push('pentafluoreto de iodo: aviso de valência');
  await search('tetrafluoreto de enxofre');
  expect('nome da geometria no SF₄', await option('#chkShapeName'), 'false false');
  expect('pares livres no 3D', await option('#chkLonePairs3D'), 'true false');
  await click('#chkLonePairs3D');
  await settled();
  const plain = await hash('#c3d');
  await click('#chkShapeName');
  await settled();
  const named = await hash('#c3d');
  await click('#chkLonePairs3D');
  await settled();
  if (new Set([plain, named, await hash('#c3d')]).size !== 3)
    problems.push('o nome da geometria ou os pares livres não mudaram o desenho 3D');
  await click('#chkLonePairs3D');
  for (const id of ['#chkAngles', '#chkDipoles']) {
    const before = await hash('#c3d');
    await click(id);
    await settled();
    if ((await hash('#c3d')) === before) problems.push(`${id}: a opção não mudou o desenho 3D`);
    await click(id);
  }
  await search('cafeína');
  expect('nome da geometria na cafeína', await option('#chkShapeName'), 'false true');
  await click('#btnStereo');
  await settled();
  await report('anáglifo', '#info3d', '#c3d');
  await click('#btnStereo');
  // O mapa de potencial desliga os ângulos, os dipolos e os pares livres; ligar um deles desliga o mapa.
  const hiddenByPotential = ['#chkAngles', '#chkDipoles', '#chkLonePairs3D'],
    checked = id => evaluate(`document.querySelector('${id}').checked`);
  for (const id of hiddenByPotential) await click(id);
  await click('#chkPotential');
  await settled();
  await report('potencial', '#info3d', '#c3d');
  for (const id of hiddenByPotential) {
    if (!(await checked('#chkPotential'))) await click('#chkPotential');
    if (await checked(id)) problems.push(`${id}: continua ligado com o mapa de potencial`);
    await click(id);
    if (await checked('#chkPotential'))
      problems.push(`${id}: ligar a opção não desligou o mapa de potencial`);
    await click(id);
  }
  await settled();
  expect('rodapé do 3D sem o mapa de potencial', await text('#info3d'), 'simetria');
  // Os pares livres e a deslocalização são opções comuns aos dois painéis; com o mapa de potencial, só o 2D mostra os pares.
  const pair = async (id2D, id3D) => `${await checked(id2D)} ${await checked(id3D)}`,
    linked = [
      ['#chkLonePairs', '#chkLonePairs3D'],
      ['#chkResonance', '#chkResonance3D']
    ];
  for (const [id2D, id3D] of linked)
    for (const id of [id2D, id3D]) {
      const before = [await hash('#c2d'), await hash('#c3d')];
      await click(id);
      await settled();
      expect(`${id} ligada nos dois painéis`, await pair(id2D, id3D), 'true true');
      if ((await hash('#c2d')) === before[0] || (await hash('#c3d')) === before[1])
        problems.push(`${id}: a opção não mudou os dois desenhos`);
      await click(id === id2D ? id3D : id2D);
      expect(`${id} desligada pelo outro painel`, await pair(id2D, id3D), 'false false');
    }
  await click('#chkLonePairs');
  await click('#chkPotential');
  expect('pares livres com o mapa de potencial', await pair(...linked[0]), 'true false');
  await click('#chkPotential');
  expect('pares livres sem o mapa de potencial', await pair(...linked[0]), 'true true');
  await click('#chkLonePairs');
  await settled();
  await click('#chkVibration');
  await click('#chkSingleModes');
  await waitFor(
    'modos vibracionais',
    `/^Modo vibracional/.test(document.querySelector('#info3d').textContent)`
  );
  await report('vibrações', '#info3d');
  // Trocar de modo durante a animação, com o clique tratado depois da hora do quadro, como num clique real.
  const switchMode = () =>
    evaluate(`(() => {
      const now = performance.now.bind(performance);
      performance.now = () => now() + 40;
      document.querySelector('#chkSingleModes').click();
      delete performance.now;
    })()`);
  for (const label of ['Superposição', 'Modo vibracional']) {
    await switchMode();
    await waitFor(
      'troca para ' + label,
      `document.querySelector('#info3d').textContent.startsWith('${label}')`
    );
    await sleep(150);
    const before = await hash('#c3d');
    await sleep(150);
    if ((await hash('#c3d')) === before)
      problems.push(`vibrações: a animação parou na troca para "${label}"`);
  }
  // Os controles da vibração: os textos nos dois extremos, cada um numa linha só.
  const slide = (id, value) =>
      evaluate(`(() => {
        const slider = document.querySelector('${id}');
        slider.value = ${value};
        slider.dispatchEvent(new Event('input', { bubbles: true }));
        return document.querySelector('${id}Value').textContent;
      })()`),
    readings = [];
  for (const [id, least, most] of [
    ['#vibReach', 1, 3],
    ['#vibPace', 0, 100],
    ['#vibSpeed', 1, 3]
  ])
    readings.push(await slide(id, most), await slide(id, least));
  expect('controles da vibração', readings.join(', '), '3×, real, 100% igualadas, razão real, 3×, 1×');
  const vibrate = async on => {
    if ((await checked('#chkVibration')) !== on) await click('#chkVibration');
  };
  await vibrate(false);
  // A vibração desliga o mapa de potencial, que continua desligado depois dela; ligar o mapa desliga a vibração.
  await click('#chkPotential');
  await settled();
  await vibrate(true);
  expect('mapa de potencial durante a vibração', await checked('#chkPotential'), false);
  await vibrate(false);
  await settled();
  expect('mapa de potencial depois da vibração', await checked('#chkPotential'), false);
  await vibrate(true);
  await click('#chkPotential');
  await settled();
  expect('mapa de potencial ligado durante a vibração', await checked('#chkPotential'), true);
  expect(
    'vibração depois de ligar o mapa de potencial',
    [
      await checked('#chkVibration'),
      await evaluate(`document.querySelector('#vibrationControls').disabled`)
    ].join(' '),
    'false true'
  );
} finally {
  await close();
}

if (problems.length) {
  console.error('Problemas:\n' + problems.join('\n'));
  process.exitCode = 1;
} else console.log('Sem erros.');
