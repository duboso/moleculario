import test from 'node:test';
import assert from 'node:assert/strict';
import { readFileSync } from 'node:fs';
import { takeSnapshot, compareSnapshots } from './support/geometry-snapshot.mjs';

// O layout 2D do corpus deve reproduzir o retrato gravado. Depois de uma mudança
// intencional, confira as diferenças e grave: node scripts/geometry-snapshot.mjs --update
test('2D layout matches the recorded geometry snapshot', () => {
  const expected = JSON.parse(
    readFileSync(new URL('./fixtures/geometry-snapshot.json', import.meta.url), 'utf8')
  );
  const differences = compareSnapshots(expected, takeSnapshot());
  assert.deepEqual(
    differences.slice(0, 20).map(d => d.name),
    [],
    `${differences.length} moléculas mudaram de desenho`
  );
});
