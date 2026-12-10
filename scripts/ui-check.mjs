// Conferência da interface num Chromium sem janela, pelo protocolo de depuração (CDP).
//   node scripts/ui-check.mjs              exercita o app e mostra o resultado de cada etapa
//   node scripts/ui-check.mjs --hashes     mostra também a impressão digital dos canvases 2D e 3D,
//                                          para comparar o desenho antes e depois de uma mudança
// Precisa do Chromium ou do Chrome instalado (ou do caminho em CHROME). Termina com erro se o
// console do navegador registrar algum erro ou exceção.
import { spawn, spawnSync } from 'node:child_process';
import { mkdtempSync, rmSync } from 'node:fs';
import { tmpdir } from 'node:os';
import path from 'node:path';
import { fileURLToPath } from 'node:url';

const root = path.resolve(path.dirname(fileURLToPath(import.meta.url)), '..');
const page = path.join(root, 'index.html');
const showHashes = process.argv.includes('--hashes');
const port = 9300 + Math.floor(Math.random() * 600);
const browser = [
  process.env.CHROME,
  'chromium-browser',
  'chromium',
  'google-chrome',
  'google-chrome-stable'
].find(name => name && spawnSync(name, ['--version']).status === 0);
if (!browser) {
  console.error('Chromium ou Chrome não encontrado; indique o executável em CHROME.');
  process.exit(2);
}

const profile = mkdtempSync(path.join(tmpdir(), 'moleculario-ui-'));
const chrome = spawn(
  browser,
  [
    '--headless=new',
    '--disable-gpu',
    '--no-first-run',
    `--remote-debugging-port=${port}`,
    `--user-data-dir=${profile}`,
    'about:blank'
  ],
  { stdio: 'ignore' }
);
const sleep = ms => new Promise(resolve => setTimeout(resolve, ms));
const problems = [];

try {
  let targets = null;
  for (let attempt = 0; attempt < 50 && !targets; attempt++)
    try {
      targets = await (await fetch(`http://127.0.0.1:${port}/json`)).json();
    } catch {
      await sleep(200);
    }
  const socket = new WebSocket(targets.find(target => target.type === 'page').webSocketDebuggerUrl);
  await new Promise(resolve => (socket.onopen = resolve));
  let sequence = 0;
  const waiting = new Map();
  socket.onmessage = event => {
    const message = JSON.parse(event.data);
    if (message.id && waiting.has(message.id)) {
      waiting.get(message.id)(message);
      waiting.delete(message.id);
    }
    if (message.method === 'Runtime.consoleAPICalled' && message.params.type === 'error')
      problems.push('console: ' + message.params.args.map(arg => arg.value ?? arg.description).join(' '));
    if (message.method === 'Runtime.exceptionThrown')
      problems.push(
        'exceção: ' +
          (message.params.exceptionDetails.exception?.description || message.params.exceptionDetails.text)
      );
  };
  const send = (method, params = {}) =>
    new Promise(resolve => {
      const id = ++sequence;
      waiting.set(id, resolve);
      socket.send(JSON.stringify({ id, method, params }));
    });
  const evaluate = async expression =>
    (await send('Runtime.evaluate', { expression, awaitPromise: true, returnByValue: true })).result?.result
      ?.value;
  await send('Runtime.enable');
  await send('Emulation.setDeviceMetricsOverride', {
    width: 1400,
    height: 900,
    deviceScaleFactor: 1,
    mobile: false
  });
  await send('Page.navigate', { url: 'file://' + page });
  await sleep(1500);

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
  const search = async (query, wait = 2500) => {
    await evaluate(`(() => {
      document.querySelector('#search').value = ${JSON.stringify(query)};
      document.querySelector('#searchForm').requestSubmit();
    })()`);
    await sleep(wait);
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
  await search('xyzpto-2-ol', 800);
  console.log('nome inválido: ' + (await text('#toast')));
  await click('#btnStereo');
  await sleep(800);
  await report('anáglifo', '#info3d', '#c3d');
  await click('#btnStereo');
  await click('#chkPotential');
  await sleep(5000);
  await report('potencial', '#info3d', '#c3d');
  await click('#chkPotential');
  await click('#btnRelax3D');
  await sleep(4000);
  await report('relaxação', '#info3d');
  await evaluate(`document.querySelector('[data-vibration-mode="individual"]').click()`);
  await sleep(4000);
  await report('vibrações', '#info3d');
  await evaluate(`document.querySelector('[data-vibration-mode="off"]').click()`);
  socket.close();
} finally {
  chrome.kill();
  await sleep(300);
  rmSync(profile, { recursive: true, force: true });
}

if (problems.length) {
  console.error('Problemas no console:\n' + problems.join('\n'));
  process.exitCode = 1;
} else console.log('Console sem erros.');
