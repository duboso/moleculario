// Gera o index.html a partir de src/ (ver scripts/page.mjs).
import { writeFile, rename } from 'node:fs/promises';
import path from 'node:path';
import { buildPage, root } from './page.mjs';

const { html, digest } = await buildPage();
const outputPath = path.join(root, 'index.html');
const temporaryPath = `${outputPath}.tmp`;
await writeFile(temporaryPath, html);
await rename(temporaryPath, outputPath);
console.log(`Gerado index.html com CSP sha256-${digest}`);
