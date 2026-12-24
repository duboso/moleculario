// Registra os arquivos que um processo do Node usa, para o scripts/check.mjs saber de que depende o resultado de um teste.
// É carregado antes do teste, por NODE_OPTIONS, que também vale para os workers e os processos do Node que o teste abrir.
// Cada linha do registro é uma destas:
//   file <caminho>    módulo carregado, arquivo lido ou caminho cuja existência foi consultada
//   dir <caminho>     pasta listada
//   never <motivo>    o resultado depende de algo que não dá para registrar, e não pode ser reaproveitado
import childProcess from 'node:child_process';
import fs from 'node:fs';
import module from 'node:module';
import path from 'node:path';
import { fileURLToPath } from 'node:url';

const log = process.env.CHECK_TRACE,
  append = fs.appendFileSync,
  seen = new Set();
function record(kind, value) {
  const line = `${kind} ${value}\n`;
  if (seen.has(line)) return;
  seen.add(line);
  // Gravado na hora: um processo encerrado à força não perde o que já registrou.
  append(log, line);
}
function recordPath(kind, target) {
  if (typeof target === 'number') return record('never', 'arquivo aberto por descritor');
  const text = target instanceof URL ? fileURLToPath(target) : String(target);
  if (text !== log) record(kind, path.resolve(text));
}
/* Troca `owner[name]` por uma versão que chama `before(argumentos)` antes. */
function watch(owner, name, before) {
  const original = owner[name];
  owner[name] = function (...args) {
    before(args);
    return Reflect.apply(original, this, args);
  };
}

if (log) {
  // A partir do Node 22.15.
  if (module.registerHooks)
    module.registerHooks({
      load(url, context, next) {
        if (url.startsWith('file:')) recordPath('file', new URL(url));
        return next(url, context);
      }
    });
  else record('never', 'esta versão do Node não informa os módulos carregados');

  const single = ['open', 'readFile', 'stat', 'lstat', 'access', 'realpath'],
    others = ['opendir', 'cp', 'copyFile', 'readlink'];
  for (const [owner, suffixes] of [
    [fs, ['', 'Sync']],
    [fs.promises, ['']]
  ])
    for (const suffix of suffixes) {
      for (const name of single) watch(owner, name + suffix, ([target]) => recordPath('file', target));
      watch(owner, 'readdir' + suffix, ([target]) => recordPath('dir', target));
      for (const name of others) watch(owner, name + suffix, () => record('never', `usa fs.${name}`));
    }
  for (const name of ['exists', 'existsSync']) watch(fs, name, ([target]) => recordPath('file', target));
  for (const name of ['createReadStream', 'glob', 'globSync'])
    if (fs[name]) watch(fs, name, () => record('never', `usa fs.${name}`));

  // Um processo do Node herda este registro, se o ambiente for passado adiante; o que os outros programas leem não se vê.
  for (const name of ['spawn', 'spawnSync', 'execFile', 'execFileSync', 'exec', 'execSync', 'fork'])
    watch(childProcess, name, args => {
      const environment = args.find(arg => arg && typeof arg === 'object' && !Array.isArray(arg))?.env;
      if (
        args[0] !== process.execPath ||
        (environment && environment.NODE_OPTIONS !== process.env.NODE_OPTIONS)
      )
        record('never', `abre outro programa (${name})`);
    });
  // Um teste que sorteia não repete a mesma conta.
  watch(Math, 'random', () => record('never', 'usa números sorteados'));
  module.syncBuiltinESMExports();
}
