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
        state = () => ['#info2d', '#info3d', '#toast'].map(id => document.querySelector(id).innerHTML).join('|');
      let last = state(),
        quiet = 0;
      const timer = setInterval(() => {
        const now = state();
        quiet = now === last && !/calculando|relaxando/i.test(now) ? quiet + 1 : 0;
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
  // Recarregar volta tudo ao padrão: o navegador não pode devolver as marcações de antes, que o app não conhece.
  const controls = () => evaluate(CONTROLS);
  const changed = await evaluate(`(() => {
    for (const e of document.querySelectorAll('input[type=checkbox]:not(:disabled)')) e.click();
    for (const [id, value] of [['potScale', 40], ['ringAtomCount', 12]]) document.getElementById(id).value = value;
    const select = document.querySelector('#potDielectric');
    select.selectedIndex = (select.selectedIndex + 1) % select.options.length;
    return [...document.querySelectorAll('input, select')].filter(e => e.autocomplete !== 'off').map(e => e.id).join(' ');
  })()`);
  if (changed) problems.push('controles que o navegador pode restaurar ao recarregar: ' + changed);
  await evaluate('window.beforeReload = true');
  await send('Page.reload');
  await waitFor('recarregar a página', '!window.beforeReload');
  await loaded();
  if ((await controls()) !== initialControls)
    problems.push('controles fora do padrão depois de recarregar: ' + (await controls()));
  if ((await text('#info2d')) === formula) problems.push('o desenho voltou ao recarregar a página');
  expect('dados no navegador depois de recarregar', await evaluate('String(localStorage.length)'), '0');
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
  await evaluate(`document.querySelector('#c2d').focus()`);
  await dragMouse(other, chain[3], () => press('Delete'));
  await expectName('Delete durante o arrasto', '(2Z)-but-2-eno');
  await mouse('mouseMoved', other);
  await press('Delete');
  await settled();
  await expectName('Delete depois do arrasto', 'propeno');
  console.log('editor: E/Z pela posição e Delete durante o arrasto conferidos');
  await click('#moreEl');
  await click('[data-element="S"]');
  if (
    (await evaluate(`document.querySelector('#dlgElements').open`)) ||
    (await text('#moreElSymbol')) !== 'S'
  )
    problems.push('tabela periódica: escolher S não fechou a tabela ou não selecionou o elemento');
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
  // Nome da geometria: só com um único átomo central, e desligado até alguém pedir, como os pares livres.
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
  expect('pares livres no 3D', await option('#chkLonePairs3D'), 'false false');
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
    if (await checked(id)) problems.push(`${id}: continua ligado com o mapa de potencial`);
    if (!(await checked('#chkPotential'))) await click('#chkPotential');
    await click(id);
    if (await checked('#chkPotential'))
      problems.push(`${id}: ligar a opção não desligou o mapa de potencial`);
    await click(id);
  }
  await settled();
  await click('#btnRelax3D');
  await settled();
  await report('relaxação', '#info3d');
  await evaluate(`document.querySelector('[data-vibration-mode="individual"]').click()`);
  await waitFor(
    'modos vibracionais',
    `/^Modo vibracional/.test(document.querySelector('#info3d').textContent)`
  );
  await report('vibrações', '#info3d');
  // Trocar de modo durante a animação, com o clique tratado depois da hora do quadro, como num clique real.
  const switchMode = mode =>
    evaluate(`(() => {
      const now = performance.now.bind(performance);
      performance.now = () => now() + 40;
      document.querySelector('[data-vibration-mode="${mode}"]').click();
      delete performance.now;
    })()`);
  for (const [mode, label] of [
    ['all', 'Superposição'],
    ['individual', 'Modo vibracional']
  ]) {
    await switchMode(mode);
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
  await evaluate(`document.querySelector('[data-vibration-mode="off"]').click()`);
} finally {
  await close();
}

if (problems.length) {
  console.error('Problemas:\n' + problems.join('\n'));
  process.exitCode = 1;
} else console.log('Sem erros.');
