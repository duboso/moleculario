import test from 'node:test';
import assert from 'node:assert/strict';
import { readFileSync } from 'node:fs';
import { snapshotCorpus, takeSnapshot, compareSnapshots } from './support/nomenclature-snapshot.mjs';

// The names generated and read back for the quick corpus must match the recorded snapshot. After an
// intended change of behaviour, record it with: node scripts/nomenclature-snapshot.mjs --update
test('nomenclature behaviour matches the recorded snapshot', () => {
  const expected = JSON.parse(
    readFileSync(new URL('./fixtures/nomenclature-snapshot.json', import.meta.url), 'utf8')
  );
  const differences = compareSnapshots(expected, takeSnapshot(snapshotCorpus()));
  assert.deepEqual(differences.slice(0, 20), [], `${differences.length} diferenças em relação ao retrato`);
});
