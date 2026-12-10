import test from 'node:test';
import assert from 'node:assert/strict';
import { createHash } from 'node:crypto';
import { readFile } from 'node:fs/promises';

test('the distributed HTML has one inline app script and a matching CSP hash', async () => {
  const html = await readFile(new URL('../index.html', import.meta.url), 'utf8');
  const scripts = [...html.matchAll(/<script>([\s\S]*?)<\/script>/g)];
  assert.equal(scripts.length, 1);
  const declared = html.match(/script-src 'sha256-([^']+)'/)?.[1];
  assert.ok(declared, 'CSP must contain the inline script hash');
  const actual = createHash('sha256').update(scripts[0][1], 'utf8').digest('base64');
  assert.equal(declared, actual);
  assert.doesNotMatch(html, /buildInlineWorkerSource/);
});

test('the distributed HTML shows the version of package.json', async () => {
  const html = await readFile(new URL('../index.html', import.meta.url), 'utf8');
  const { version } = JSON.parse(await readFile(new URL('../package.json', import.meta.url), 'utf8'));
  assert.match(html, new RegExp(`<b>Versão:</b> ${version.replaceAll('.', '\\.')}<`));
});

// The distributed page must be the build of the current source: otherwise an upload would publish an
// old app. After changing src/, run npm run build.
test('index.html is up to date with src/', async () => {
  const { buildPage } = await import('../scripts/page.mjs');
  const [{ html }, current] = await Promise.all([
    buildPage(),
    readFile(new URL('../index.html', import.meta.url), 'utf8')
  ]);
  assert.ok(html === current, 'index.html está desatualizado: execute npm run build');
});
