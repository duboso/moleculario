// Um Chromium sem janela, comandado pelo protocolo de depuração (CDP), para as conferências no navegador. Precisa do Chromium
// ou do Chrome instalado (ou do caminho em CHROME).
import { spawn, spawnSync } from 'node:child_process';
import { existsSync, mkdtempSync, rmSync } from 'node:fs';
import { tmpdir } from 'node:os';
import path from 'node:path';

/* Os executáveis procurados, na ordem. */
export const BROWSERS = [
  process.env.CHROME,
  'chromium-browser',
  'chromium',
  'google-chrome',
  'google-chrome-stable'
].filter(Boolean);
export const sleep = ms => new Promise(resolve => setTimeout(resolve, ms));

// Os sinais que interrompem um script.
const SIGNALS = ['SIGINT', 'SIGTERM', 'SIGHUP'];

/* Abre o navegador com os argumentos dados e uma página de width × height px. Em `problems` ficam os erros do console e as
   exceções; `preload` é um código que roda antes dos da página. */
export async function openBrowser({ args = [], width = 1400, height = 900, preload = '' } = {}) {
  const browser = BROWSERS.find(name => spawnSync(name, ['--version']).status === 0);
  if (!browser) {
    console.error('Chromium ou Chrome não encontrado; indique o executável em CHROME.');
    process.exit(2);
  }
  const port = 9300 + Math.floor(Math.random() * 600),
    profile = mkdtempSync(path.join(tmpdir(), 'moleculario-ui-')),
    chrome = spawn(
      browser,
      [
        '--headless=new',
        ...args,
        '--no-first-run',
        `--remote-debugging-port=${port}`,
        `--user-data-dir=${profile}`,
        'about:blank'
      ],
      { stdio: 'ignore' }
    ),
    problems = [];
  let socket = null;
  // O script pode terminar sem chamar close(), por um erro, process.exit() ou uma interrupção.
  const abandon = () => {
      chrome.kill('SIGKILL');
      // Os processos auxiliares ainda podem recriar a pasta por um instante; aqui só cabe espera síncrona.
      for (let quiet = 0, attempt = 0; quiet < 3 && attempt < 30; attempt++) {
        quiet = existsSync(profile) ? 0 : quiet + 1;
        try {
          rmSync(profile, { recursive: true, force: true });
        } catch {
          quiet = 0;
        }
        Atomics.wait(new Int32Array(new SharedArrayBuffer(4)), 0, 0, 100);
      }
    },
    interrupt = () => process.exit(1);
  process.once('exit', abandon);
  for (const signal of SIGNALS) process.once(signal, interrupt);
  async function close() {
    process.off('exit', abandon);
    for (const signal of SIGNALS) process.off(signal, interrupt);
    socket?.close();
    const closed = new Promise(resolve => chrome.once('exit', resolve));
    chrome.kill();
    await closed;
    // Os processos auxiliares do navegador ainda podem recriar a pasta por um instante.
    for (let quiet = 0, attempt = 0; quiet < 3 && attempt < 50; attempt++) {
      quiet = existsSync(profile) ? 0 : quiet + 1;
      try {
        rmSync(profile, { recursive: true, force: true });
      } catch {
        quiet = 0;
      }
      await sleep(100);
    }
  }

  try {
    let targets = null;
    for (let attempt = 0; attempt < 50 && !targets; attempt++)
      try {
        targets = await (await fetch(`http://127.0.0.1:${port}/json`)).json();
      } catch {
        await sleep(200);
      }
    socket = new WebSocket(targets.find(target => target.type === 'page').webSocketDebuggerUrl);
    await new Promise(resolve => (socket.onopen = resolve));
  } catch (error) {
    await close();
    throw error;
  }
  let sequence = 0;
  const waiting = new Map(),
    describe = ({ exception, text }) => 'exceção: ' + (exception?.description || text);
  socket.onmessage = event => {
    const message = JSON.parse(event.data);
    if (message.id && waiting.has(message.id)) {
      waiting.get(message.id)(message);
      waiting.delete(message.id);
    }
    if (message.method === 'Runtime.consoleAPICalled' && message.params.type === 'error')
      problems.push('console: ' + message.params.args.map(arg => arg.value ?? arg.description).join(' '));
    if (message.method === 'Runtime.exceptionThrown')
      problems.push(describe(message.params.exceptionDetails));
  };
  const send = (method, params = {}) =>
    new Promise(resolve => {
      const id = ++sequence;
      waiting.set(id, resolve);
      socket.send(JSON.stringify({ id, method, params }));
    });
  /* O valor de uma expressão na página, já resolvido se for uma promessa. */
  async function evaluate(expression) {
    const { result } = await send('Runtime.evaluate', {
      expression,
      awaitPromise: true,
      returnByValue: true
    });
    if (result?.exceptionDetails) problems.push(describe(result.exceptionDetails));
    return result?.result?.value;
  }
  /* Espera uma condição da página, em vez de um tempo fixo; se ela não vier, é um problema. */
  async function waitFor(what, condition, limit = 20000) {
    const start = performance.now();
    while (!(await evaluate(`Boolean(${condition})`))) {
      if (performance.now() - start > limit) return problems.push(`demorou demais: ${what}`);
      await sleep(25);
    }
  }
  await send('Runtime.enable');
  await send('Emulation.setDeviceMetricsOverride', { width, height, deviceScaleFactor: 1, mobile: false });
  if (preload) {
    await send('Page.enable');
    await send('Page.addScriptToEvaluateOnNewDocument', { source: preload });
  }
  return { send, evaluate, waitFor, problems, close };
}
