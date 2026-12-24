// Gera a página e roda todas as verificações, ao mesmo tempo quando possível.
//   npm run check              ESLint, Prettier, todos os testes e as conferências no navegador (interface e desenho 3D)
//   npm run check -- --full    e o retrato completo da nomenclatura
//   npm run check -- --all     sem reaproveitar nada
// Os testes não estão no repositório público. Sem a pasta tests/, ficam de fora eles, o desenho 3D e o
// retrato completo, com um aviso no fim.
// Nenhuma outra verificação é deixada de lado: o resultado de uma que passou é reaproveitado só quando todos os arquivos que ela
// usou (os módulos, os retratos e ela mesma, registrados por check-trace.mjs enquanto ela rodava) continuam iguais, byte a
// byte, na mesma versão do Node. Com as mesmas entradas, ela só poderia dar o mesmo resultado. Uma falha nunca é guardada.
import { spawn, spawnSync } from 'node:child_process';
import { createHash } from 'node:crypto';
import {
  existsSync,
  mkdirSync,
  mkdtempSync,
  readdirSync,
  readFileSync,
  rmSync,
  statSync,
  writeFileSync
} from 'node:fs';
import { availableParallelism, tmpdir } from 'node:os';
import path from 'node:path';
import { fileURLToPath, pathToFileURL } from 'node:url';

import { BROWSERS } from './browser.mjs';

const root = path.resolve(path.dirname(fileURLToPath(import.meta.url)), '..'),
  cache = path.join(root, 'node_modules/.cache/moleculario'),
  recordsFile = path.join(cache, 'checks.json'),
  tracer = path.join(root, 'scripts/check-trace.mjs'),
  full = process.argv.includes('--full'),
  all = process.argv.includes('--all');
// Medem tempo, que também depende do computador: rodam sempre.
const ALWAYS = new Set(['tests/nomenclature-performance.test.mjs']);
// O retrato completo contém o rápido e confere os dois.
const COVERED_BY_FULL = 'tests/nomenclature-snapshot.test.mjs';
// Resultados guardados por verificação, para um arquivo que volta ao que era.
const KEPT = 4;

const digest = data => createHash('sha256').update(data).digest('hex');
const started = performance.now(),
  seconds = since => `${((performance.now() - since) / 1000).toFixed(1).replace('.', ',')} s`;

/* O conteúdo atual de um arquivo ou de uma pasta listada, resumido; 'nada' se não existe. */
const contents = new Map();
function contentOf(entry) {
  if (!contents.has(entry)) {
    const [, kind, relative] = /^(\w+) (.*)$/s.exec(entry),
      target = path.resolve(root, relative);
    let content = 'nada';
    if (existsSync(target))
      if (kind === 'dir') content = digest(readdirSync(target).sort().join('\n'));
      else content = statSync(target).isDirectory() ? 'pasta' : digest(readFileSync(target));
    contents.set(entry, content);
  }
  return contents.get(entry);
}
/* Quando a entrada mudou pela última vez, em ms. */
function changedAt(entry) {
  const target = path.resolve(root, entry.slice(entry.indexOf(' ') + 1));
  return existsSync(target) ? statSync(target).ctimeMs : 0;
}

let records = {};
if (existsSync(recordsFile))
  try {
    records = JSON.parse(readFileSync(recordsFile, 'utf8'));
  } catch {
    records = {};
  }
// O que vale para todas: o Node, as dependências instaladas, estes dois scripts e o package.json, de que o Node tira o tipo
// dos módulos (menos a versão do app, que só o teste da página lê).
const manifest = { ...JSON.parse(readFileSync(path.join(root, 'package.json'), 'utf8')), version: null };
const environment = digest(
  [
    process.version,
    process.arch,
    JSON.stringify(manifest),
    ...['package-lock.json', 'scripts/check.mjs', 'scripts/check-trace.mjs'].map(file =>
      contentOf('file ' + file)
    )
  ].join()
);
const passedBefore = ({ name, always }) =>
  !all &&
  !always &&
  (records[name]?.passed ?? []).some(
    passed =>
      passed.environment === environment &&
      Object.entries(passed.inputs).every(([entry, content]) => contentOf(entry) === content)
  );
/* As entradas de uma verificação que passou, ou null se o resultado não pode ser reaproveitado. */
function inputsOf(entries, start) {
  if (!entries.length || entries.some(entry => entry.startsWith('never '))) return null;
  // Um arquivo alterado durante a verificação pode ter sido lido antes ou depois da mudança.
  if (entries.some(entry => changedAt(entry) >= start)) return null;
  contents.clear();
  return Object.fromEntries(entries.map(entry => [entry, contentOf(entry)]));
}

const traces = mkdtempSync(path.join(tmpdir(), 'moleculario-check-'));
const failures = [];
let reused = 0;
/* Roda uma verificação: { name, args, traced ou inputs, always }. `traced`: as entradas são registradas enquanto ela roda;
   `inputs`: são as dadas. */
function run(check, index) {
  if (passedBefore(check)) {
    reused++;
    console.log(`  igual   ${check.name} (nada do que usa mudou)`);
    return null;
  }
  return new Promise(resolve => {
    const trace = path.join(traces, String(index)),
      clock = Date.now(),
      start = performance.now(),
      env = { ...process.env };
    if (check.traced)
      Object.assign(env, {
        CHECK_TRACE: trace,
        NODE_OPTIONS: `${process.env.NODE_OPTIONS ?? ''} --import=${pathToFileURL(tracer)}`.trim()
      });
    const child = spawn(process.execPath, check.args, { cwd: root, env });
    let output = '';
    for (const stream of [child.stdout, child.stderr]) {
      stream.setEncoding('utf8');
      stream.on('data', text => (output += text));
    }
    child.on('close', code => {
      console.log(`  ${code === 0 ? 'passou ' : 'FALHOU '} ${check.name} (${seconds(start)})`);
      if (code !== 0) failures.push({ name: check.name, output });
      else {
        if (check.shows) console.log(output.trimEnd().replace(/^/gm, '          '));
        const entries = check.inputs ?? readTrace(trace),
          inputs = inputsOf(entries, clock),
          earlier = records[check.name]?.passed ?? [];
        records[check.name] = {
          seconds: (performance.now() - start) / 1000,
          passed: inputs ? [{ environment, inputs }, ...earlier].slice(0, KEPT) : earlier
        };
        if (check.covers && inputs) recordCovered(check.covers, inputs);
      }
      resolve();
    });
  });
}
/* O teste `name` conferido por outra verificação, que passou com `inputs`. Vale só se este arquivo de teste, como está, já
   passou alguma vez. */
function recordCovered(name, inputs) {
  const entry = 'file ' + name,
    record = records[name];
  if (record?.passed.some(passed => passed.inputs[entry] === contentOf(entry)))
    record.passed = [
      { environment, inputs: { ...inputs, [entry]: contentOf(entry) } },
      ...record.passed
    ].slice(0, KEPT);
}
function readTrace(trace) {
  if (!existsSync(trace)) return [];
  const lines = readFileSync(trace, 'utf8').split('\n').filter(Boolean);
  return [
    ...new Set(
      lines.map(line => {
        const at = line.indexOf(' ');
        return line.startsWith('never ')
          ? line
          : `${line.slice(0, at)} ${path.relative(root, line.slice(at + 1))}`;
      })
    )
  ];
}
/* As verificações, `limit` por vez, das mais demoradas para as mais rápidas. */
async function runAll(checks, limit) {
  const queue = checks
    .map((check, index) => ({ check, index, time: records[check.name]?.seconds ?? Infinity }))
    .sort((a, b) => b.time - a.time);
  await Promise.all(
    Array.from({ length: limit }, async () => {
      while (queue.length) {
        const { check, index } = queue.shift();
        await run(check, index);
      }
    })
  );
}

const build = spawnSync(process.execPath, ['scripts/build.mjs'], { cwd: root, encoding: 'utf8' });
if (build.status !== 0) {
  console.error(build.stdout + build.stderr);
  process.exit(1);
}
const browser = BROWSERS.map(
  name => `${name} ${spawnSync(name, ['--version'], { encoding: 'utf8' }).stdout ?? ''}`
).join();
const hasTests = existsSync(path.join(root, 'tests'));
const tests = (hasTests ? readdirSync(path.join(root, 'tests')) : [])
  .filter(file => file.endsWith('.test.mjs'))
  .map(file => 'tests/' + file)
  .filter(name => !(full && name === COVERED_BY_FULL))
  .map(name => ({ name, args: [name], traced: true, always: ALWAYS.has(name) }));
const sources = ['src', 'tests', 'scripts', 'eslint.config.js'],
  // O ESLint e o Prettier guardam os seus próprios resultados, por arquivo e pelo conteúdo dele.
  linters = [
    {
      name: 'ESLint',
      always: true,
      args: [
        'node_modules/eslint/bin/eslint.js',
        '--cache',
        '--cache-strategy',
        'content',
        '--cache-location',
        path.join(cache, 'eslint')
      ]
    },
    {
      name: 'Prettier',
      always: true,
      args: [
        'node_modules/prettier/bin/prettier.cjs',
        '--check',
        // Só o .prettierignore: o .gitignore tem a pasta tests/, que também é conferida, se existir.
        '--ignore-path',
        '.prettierignore',
        '--no-error-on-unmatched-pattern',
        '--cache',
        '--cache-strategy',
        'content',
        '--cache-location',
        path.join(cache, 'prettier'),
        ...sources
      ]
    }
  ],
  // Só dependem da página gerada, em que está o app inteiro, do navegador e, no desenho 3D, das cenas.
  inBrowser = ['file index.html', 'file scripts/browser.mjs'],
  uiCheck = {
    name: 'interface (ui-check) ' + digest(browser).slice(0, 8),
    args: ['scripts/ui-check.mjs'],
    inputs: [...inBrowser, 'file scripts/ui-check.mjs']
  },
  renderCheck = hasTests && {
    name: 'desenho 3D (render-check) ' + digest(browser).slice(0, 8),
    args: ['scripts/render-check.mjs'],
    inputs: [
      ...inBrowser,
      'file scripts/render-check.mjs',
      'dir tests/support',
      ...readdirSync(path.join(root, 'tests/support')).map(file => 'file tests/support/' + file)
    ]
  };
mkdirSync(cache, { recursive: true });
try {
  // A conferência da interface quase só espera o navegador: vai além do limite dos testes, que é o do `node --test`. A do
  // desenho 3D, com a placa simulada pelo processador, entra na fila com eles.
  await Promise.all([
    runAll([...linters, ...tests, renderCheck].filter(Boolean), Math.max(1, availableParallelism() - 1)),
    run(uiCheck, 'interface')
  ]);
  if (full && hasTests)
    await run(
      {
        name: 'retrato completo da nomenclatura',
        args: ['scripts/nomenclature-snapshot.mjs', '--full'],
        traced: true,
        shows: true,
        covers: COVERED_BY_FULL
      },
      'completo'
    );
} finally {
  writeFileSync(recordsFile, JSON.stringify(records));
  rmSync(traces, { recursive: true, force: true });
}
if (!hasTests)
  console.log(
    '\nSem a pasta tests/: os testes, o desenho 3D e o retrato da nomenclatura não foram conferidos.'
  );
for (const { name, output } of failures) console.error(`\n===== ${name}\n${output.trimEnd()}`);
console.log(
  `\n${failures.length ? `Falharam: ${failures.map(({ name }) => name).join(', ')}.` : 'Tudo passou.'}` +
    ` Reaproveitadas: ${reused}. Tempo: ${seconds(started)}.`
);
process.exitCode = failures.length ? 1 : 0;
