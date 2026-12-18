// Grava ou confere o retrato do layout 2D (tests/fixtures/geometry-snapshot.json).
//   node scripts/geometry-snapshot.mjs            confere e lista as moléculas alteradas, com melhoras e pioras
//   node scripts/geometry-snapshot.mjs --update   grava o comportamento atual
//   node scripts/geometry-snapshot.mjs --summary  mostra só os totais do corpus
import { readFileSync, writeFileSync, existsSync } from 'node:fs';
import { takeSnapshot, compareSnapshots, summarize, METRICS } from '../tests/support/geometry-snapshot.mjs';

const update = process.argv.includes('--update'),
  summaryOnly = process.argv.includes('--summary');
const file = new URL('../tests/fixtures/geometry-snapshot.json', import.meta.url);
const started = performance.now();
const snapshot = takeSnapshot();
const seconds = ((performance.now() - started) / 1000).toFixed(1);
if (update || !existsSync(file)) {
  writeFileSync(file, JSON.stringify(snapshot, null, 0) + '\n');
  console.log(`Retrato gravado: ${Object.keys(snapshot.molecules).length} moléculas (${seconds} s).`);
  console.table(summarize(snapshot));
} else {
  const expected = JSON.parse(readFileSync(file, 'utf8'));
  if (!summaryOnly) {
    const differences = compareSnapshots(expected, snapshot);
    for (const { name, kind, metrics } of differences) {
      const detail = metrics
        .map(m => `${m.improved ? 'melhor' : 'pior'}: ${METRICS[m.metric].label} ${m.before} -> ${m.after}`)
        .join('; ');
      console.log(`${kind} ${name}${detail ? ' | ' + detail : ' | só coordenadas'}`);
    }
    console.log(`Moléculas alteradas: ${differences.length} (${seconds} s)`);
    process.exitCode = differences.length ? 1 : 0;
  }
  console.table(
    Object.fromEntries(
      Object.entries(summarize(snapshot)).map(([k, v]) => [k, { antes: summarize(expected)[k], agora: v }])
    )
  );
}
