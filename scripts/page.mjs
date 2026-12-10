// Montagem da página distribuída: junta o app e os workers num único index.html, com a versão de
// package.json e o hash do script no CSP. Usada pelo build (scripts/build.mjs) e pelo teste que confere
// se o index.html está em dia com src/ (tests/build.test.mjs).
import { createHash } from 'node:crypto';
import { readFile } from 'node:fs/promises';
import path from 'node:path';
import { fileURLToPath } from 'node:url';
import { build } from 'esbuild';

export const root = path.resolve(path.dirname(fileURLToPath(import.meta.url)), '..');

/* O conteúdo do index.html e o hash CSP do script, gerados a partir de src/. */
export async function buildPage() {
  const workerEntries = {
    calculationWorkerSource: 'src/workers/calculation-worker.js',
    potentialWorkerSource: 'src/workers/potential-worker.js',
    gifWorkerSource: 'src/workers/gif-worker.js',
    namingWorkerSource: 'src/workers/naming-worker.js'
  };

  const workerSources = {};
  for (const [name, entry] of Object.entries(workerEntries)) {
    const result = await build({
      absWorkingDir: root,
      entryPoints: [entry],
      bundle: true,
      format: 'iife',
      platform: 'browser',
      target: 'es2022',
      write: false,
      legalComments: 'none'
    });
    workerSources[name] = result.outputFiles[0].text;
  }

  const workerSourcePlugin = {
    name: 'inline-worker-sources',
    setup(buildContext) {
      buildContext.onResolve({ filter: /^virtual:worker-sources$/ }, () => ({
        path: 'worker-sources',
        namespace: 'worker-sources'
      }));
      buildContext.onLoad({ filter: /.*/, namespace: 'worker-sources' }, () => ({
        contents: Object.entries(workerSources)
          .map(([name, source]) => `export const ${name}=${JSON.stringify(source)};`)
          .join('\n'),
        loader: 'js'
      }));
    }
  };

  const appResult = await build({
    absWorkingDir: root,
    entryPoints: ['src/app.js'],
    bundle: true,
    format: 'iife',
    platform: 'browser',
    target: 'es2022',
    write: false,
    legalComments: 'none',
    plugins: [workerSourcePlugin]
  });

  const template = await readFile(path.join(root, 'src/index.template.html'), 'utf8');
  const { version } = JSON.parse(await readFile(path.join(root, 'package.json'), 'utf8'));
  if ((template.match(/<!-- APP_VERSION -->/g) || []).length !== 1) {
    throw new Error('O template precisa conter exatamente um marcador <!-- APP_VERSION -->.');
  }
  if ((template.match(/<!-- APP_SCRIPT -->/g) || []).length !== 1) {
    throw new Error('O template precisa conter exatamente um marcador <!-- APP_SCRIPT -->.');
  }
  if (!/script-src 'sha256-[^']+'/.test(template)) {
    throw new Error('O template precisa conter um hash SHA-256 no script-src do CSP.');
  }

  const script = `\n${appResult.outputFiles[0].text}\n`;
  const digest = createHash('sha256').update(script, 'utf8').digest('base64');
  const html = template
    .replace('<!-- APP_VERSION -->', () => version)
    .replace('<!-- APP_SCRIPT -->', () => `<script>${script}</script>`)
    .replace(/script-src 'sha256-[^']+'/, `script-src 'sha256-${digest}'`);
  return { html, digest };
}
