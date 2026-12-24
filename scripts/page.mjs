// Montagem da página distribuída: junta o app e os workers num único index.html, com a versão de
// package.json e o hash do script no CSP. O código dos workers vai em blocos <script type="text/plain">, que o navegador não
// executa e o app lê ao abrir. Usada pelo build (scripts/build.mjs).
import { createHash } from 'node:crypto';
import { readFile } from 'node:fs/promises';
import path from 'node:path';
import { fileURLToPath } from 'node:url';
import { build, transform } from 'esbuild';

export const root = path.resolve(path.dirname(fileURLToPath(import.meta.url)), '..');

/* Textos de licença mostrados nos créditos, por marcador do template. */
const LICENSES = {
  '<!-- APP_LICENSE -->': 'LICENSE',
  '<!-- FONT_LICENSE -->': 'src/licenses/source-serif-4-ofl.txt',
  '<!-- COLORBREWER_LICENSE -->': 'src/licenses/colorbrewer.txt',
  '<!-- ICONS_LICENSE -->': 'src/licenses/lucide.txt'
};

/* Um texto de licença em parágrafos HTML: as quebras de linha dentro de um parágrafo e as linhas de
   traços saem, e um título em maiúsculas na primeira linha fica num parágrafo próprio. */
function licenseMarkup(text) {
  return text
    .replace(/^-+$/gm, '')
    .split(/\n\s*\n/)
    .flatMap(paragraph => paragraph.trim().split(/(?<=^[A-Z][A-Z &]+)\n/))
    .map(paragraph => paragraph.replace(/\s+/g, ' '))
    .filter(Boolean)
    .map(
      paragraph =>
        `<p>${paragraph.replaceAll('&', '&amp;').replaceAll('<', '&lt;').replaceAll('>', '&gt;')}</p>`
    )
    .join('\n    ');
}

const BUNDLE_OPTIONS = {
  absWorkingDir: root,
  bundle: true,
  format: 'iife',
  platform: 'browser',
  target: 'es2022',
  charset: 'utf8',
  write: false,
  legalComments: 'none'
};

/* O código com um caractere de tabulação por nível de recuo, em vez de dois espaços, e sem as anotações do esbuild: menor e
   igualmente legível. As linhas de um texto entre crases ficam como estão, porque o recuo faz parte dele. Sem os espaços, só
   esses textos continuam com quebras de linha, e é assim que são reconhecidos. No fim, confere que nada além do espaço em
   branco mudou. */
async function compactIndentation(source) {
  const code = source.replaceAll('/* @__PURE__ */ ', ''),
    withoutSpaces = async text => (await transform(text, { minifyWhitespace: true, charset: 'utf8' })).code,
    reference = await withoutSpaces(code),
    literalLines = reference
      .split('\n')
      .slice(1)
      .map(line => line.split('`')[0])
      .filter(line => line.startsWith('  ')),
    indented = code
      .split('\n')
      .map(line =>
        literalLines.some(literal => line.startsWith(literal))
          ? line
          : line.replace(/^(?: {2})+/, spaces => '\t'.repeat(spaces.length / 2))
      )
      .join('\n');
  if ((await withoutSpaces(indented)) !== reference) throw new Error('A troca do recuo alterou o código.');
  return indented;
}

/* O conteúdo do index.html e o hash CSP do script, gerados a partir de src/. */
export async function buildPage() {
  const workerNames = ['calculation', 'potential', 'gif', 'naming'];
  const workerBlocks = await Promise.all(
    workerNames.map(async name => {
      const result = await build({ ...BUNDLE_OPTIONS, entryPoints: [`src/workers/${name}-worker.js`] }),
        source = await compactIndentation(result.outputFiles[0].text);
      // Encerrariam ou confundiriam o bloco no HTML.
      if (/<\/script|<!--/i.test(source)) throw new Error(`O worker ${name} contém "</script" ou "<!--".`);
      return `<script type="text/plain" id="${name}-worker">\n${source}</script>`;
    })
  );

  const workerSourcePlugin = {
    name: 'inline-worker-sources',
    setup(buildContext) {
      buildContext.onResolve({ filter: /^virtual:worker-sources$/ }, () => ({
        path: 'worker-sources',
        namespace: 'worker-sources'
      }));
      buildContext.onLoad({ filter: /.*/, namespace: 'worker-sources' }, () => ({
        contents: workerNames
          .map(
            name =>
              `export const ${name}WorkerSource = document.getElementById('${name}-worker').textContent;`
          )
          .join('\n'),
        loader: 'js'
      }));
    }
  };

  const appResult = await build({
    ...BUNDLE_OPTIONS,
    entryPoints: ['src/app.js'],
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

  const licenses = {};
  for (const [marker, file] of Object.entries(LICENSES)) {
    if (template.split(marker).length !== 2) {
      throw new Error(`O template precisa conter exatamente um marcador ${marker}.`);
    }
    licenses[marker] = licenseMarkup(await readFile(path.join(root, file), 'utf8'));
  }

  const script = `\n${await compactIndentation(appResult.outputFiles[0].text)}\n`;
  const digest = createHash('sha256').update(script, 'utf8').digest('base64');
  const html = template
    .replace(/<!-- (?:APP|FONT|COLORBREWER|ICONS)_LICENSE -->/g, marker => licenses[marker])
    .replace('<!-- APP_VERSION -->', () => version)
    .replace('<!-- APP_SCRIPT -->', () => `${workerBlocks.join('\n')}\n<script>${script}</script>`)
    .replace(/script-src 'sha256-[^']+'/, `script-src 'sha256-${digest}'`);
  return { html, digest };
}
