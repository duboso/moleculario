// Records or checks the nomenclature snapshot (tests/fixtures/nomenclature-snapshot*.json).
//   node scripts/nomenclature-snapshot.mjs            check the quick snapshot
//   node scripts/nomenclature-snapshot.mjs --full     check the full snapshot (~20 000 structures, minutes),
//                                                     with the counts of its fixed bench (progress)
//   add --update to record the current behaviour instead, --all to list every difference
import { readFileSync, writeFileSync, existsSync } from 'node:fs';
import {
  snapshotCorpus,
  takeSnapshot,
  compareSnapshots,
  differenceKind
} from '../tests/support/nomenclature-snapshot.mjs';

const full = process.argv.includes('--full'),
  update = process.argv.includes('--update'),
  listAll = process.argv.includes('--all');
const file = new URL(`../tests/fixtures/nomenclature-snapshot${full ? '-full' : ''}.json`, import.meta.url);
const snapshot = takeSnapshot(snapshotCorpus({ full }));
const recorded = existsSync(file) ? JSON.parse(readFileSync(file, 'utf8')) : null;

/* The counts of the bench, with the change from those recorded when they differ. */
function printSummary(summary, before) {
  const percent = (part, total) => ((100 * part) / total).toFixed(1).replace('.', ',') + '%';
  const change = (now, then) =>
    then === undefined || now === then ? '' : ` (${now > then ? '+' : ''}${now - then})`;
  const line = (label, [total, named], old = []) =>
    `  ${label.padEnd(24)} ${String(total).padStart(6)}  nomeadas ${String(named).padStart(6)}` +
    `${change(named, old[1]).padEnd(8)} ${percent(named, total).padStart(6)}`;
  console.log('Bancada (estruturas fixas):');
  console.log(line('total', [summary.total, summary.named], before && [before.total, before.named]));
  const titles = {
    families: 'Por família (de esqueleto, ou capítulo do Blue Book):',
    groups: 'Por grupo (o primeiro da estrutura gerada):',
    sections: 'Exemplos do Blue Book por subcapítulo:'
  };
  for (const [table, title] of Object.entries(titles)) {
    if (!summary[table]) continue;
    console.log(title);
    const labels = Object.keys(summary[table]);
    if (table === 'sections') labels.sort((a, b) => Number(a.slice(2)) - Number(b.slice(2)));
    for (const label of labels) console.log(line(label, summary[table][label], before?.[table]?.[label]));
  }
}

if (update || !recorded) {
  writeFileSync(file, JSON.stringify(snapshot, null, 0) + '\n');
  if (snapshot.summary) printSummary(snapshot.summary, recorded?.summary);
  console.log(
    `Retrato gravado: ${Object.keys(snapshot.smiles).length} estruturas, ${Object.keys(snapshot.names).length} nomes.`
  );
} else {
  const differences = compareSnapshots(recorded, snapshot);
  for (const item of listAll ? differences : differences.slice(0, 50))
    console.log(`${item.section} ${item.key} | ${item.expected} -> ${item.actual}`);
  if (snapshot.summary) printSummary(snapshot.summary, recorded.summary);
  const kinds = {};
  for (const item of differences.filter(item => item.section === 'smiles'))
    kinds[differenceKind(item)] = (kinds[differenceKind(item)] ?? 0) + 1;
  console.log(
    `Diferenças: ${differences.length}` +
      (Object.keys(kinds).length
        ? ' (estruturas: ' +
          Object.entries(kinds)
            .map(([kind, n]) => `${n} ${kind}`)
            .join(', ') +
          ')'
        : '')
  );
  process.exitCode = differences.length ? 1 : 0;
}
