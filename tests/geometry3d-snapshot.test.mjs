import test from 'node:test';
import assert from 'node:assert/strict';
import { readFileSync } from 'node:fs';
import { compareSnapshots3D, takeSnapshot3D } from './support/geometry3d-snapshot.mjs';

// A geometria 3D do corpus deve reproduzir o retrato gravado. Depois de uma mudança
// intencional, confira as diferenças e grave: node scripts/geometry3d-snapshot.mjs --update
test('3D geometry matches the recorded snapshot', async () => {
  const expected = JSON.parse(
    readFileSync(new URL('./fixtures/geometry3d-snapshot.json', import.meta.url), 'utf8')
  );
  const differences = compareSnapshots3D(expected, await takeSnapshot3D(expected));
  assert.deepEqual(
    differences.slice(0, 20).map(d => `${d.name} (${d.mode})`),
    [],
    `${differences.length} resultados 3D mudaram`
  );
});
