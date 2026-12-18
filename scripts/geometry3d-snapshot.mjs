// Grava ou confere o retrato da geometria 3D (tests/fixtures/geometry3d-snapshot.json).
//   node scripts/geometry3d-snapshot.mjs            confere e lista as moléculas alteradas
//   node scripts/geometry3d-snapshot.mjs --update   grava o comportamento atual (mantém o desenho 2D de entrada)
import { existsSync, readFileSync, writeFileSync } from 'node:fs';
import {
  METRICS,
  compareSnapshots3D,
  summarize3D,
  takeSnapshot3D
} from '../tests/support/geometry3d-snapshot.mjs';

const file = new URL('../tests/fixtures/geometry3d-snapshot.json', import.meta.url);
const previous = existsSync(file) ? JSON.parse(readFileSync(file, 'utf8')) : null;
const started = performance.now();
const snapshot = await takeSnapshot3D(previous);
const seconds = ((performance.now() - started) / 1000).toFixed(1);
if (process.argv.includes('--update') || !previous) {
  writeFileSync(file, JSON.stringify(snapshot) + '\n');
  console.log(`Retrato 3D gravado: ${Object.keys(snapshot.molecules).length} moléculas (${seconds} s).`);
  console.table(summarize3D(snapshot));
} else {
  for (const { name, mode, kind, metrics } of compareSnapshots3D(previous, snapshot)) {
    const detail = metrics
      .map(m => `${m.improved ? 'melhor' : 'pior'}: ${METRICS[m.metric].label} ${m.before} -> ${m.after}`)
      .join('; ');
    console.log(`${kind} ${name} (${mode})${detail ? ' | ' + detail : ' | só coordenadas'}`);
  }
  const count = compareSnapshots3D(previous, snapshot).length;
  console.log(`Resultados alterados: ${count} (${seconds} s)`);
  process.exitCode = count ? 1 : 0;
  console.table(summarize3D(previous));
  console.table(summarize3D(snapshot));
}
