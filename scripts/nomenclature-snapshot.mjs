// Records or checks the nomenclature snapshot (tests/fixtures/nomenclature-snapshot*.json).
//   node scripts/nomenclature-snapshot.mjs            check the quick snapshot
//   node scripts/nomenclature-snapshot.mjs --full     check the full snapshot (~25 000 structures, minutes)
//   add --update to record the current behaviour instead, --all to list every difference
import { readFileSync, writeFileSync, existsSync } from 'node:fs';
import { snapshotCorpus, takeSnapshot, compareSnapshots } from '../tests/support/nomenclature-snapshot.mjs';

const full = process.argv.includes('--full'),
  update = process.argv.includes('--update'),
  listAll = process.argv.includes('--all');
const file = new URL(`../tests/fixtures/nomenclature-snapshot${full ? '-full' : ''}.json`, import.meta.url);
const snapshot = takeSnapshot(snapshotCorpus({ full }));
if (update || !existsSync(file)) {
  writeFileSync(file, JSON.stringify(snapshot, null, 0) + '\n');
  console.log(
    `Retrato gravado: ${Object.keys(snapshot.smiles).length} estruturas, ${Object.keys(snapshot.names).length} nomes.`
  );
} else {
  const differences = compareSnapshots(JSON.parse(readFileSync(file, 'utf8')), snapshot);
  for (const item of listAll ? differences : differences.slice(0, 50))
    console.log(`${item.section} ${item.key} | ${item.expected} -> ${item.actual}`);
  console.log(`Diferenças: ${differences.length}`);
  process.exitCode = differences.length ? 1 : 0;
}
