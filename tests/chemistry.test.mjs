import test from 'node:test';
import assert from 'node:assert/strict';
import {
  ChargeModel,
  implicitH,
  implicitHForManualCharge,
  inferAutoFormalCharge
} from '../src/modules/chemistry.js';

test('implicit hydrogens from the bond sum and the charge', () => {
  assert.equal(implicitH('C', 0, 1), 3); // methyl
  assert.equal(implicitH('N', 1, 3), 1); // ammonium with three bonds
  assert.equal(implicitH('O', -1, 1), 0); // alkoxide
  assert.equal(implicitH('S', 0, 4), 0); // sulfoxide-like S(IV)
  assert.equal(implicitH('C', 1, 3), 0); // carbocation
  assert.equal(implicitH('B', -1, 3), 1); // borate
  assert.equal(implicitH('Na', 1, 0), 0); // metals carry no implicit hydrogens
  assert.equal(implicitH('P', 0, 5), 0);
});

test('formal charges inferred from the valence', () => {
  assert.equal(inferAutoFormalCharge('N', 4), 1);
  assert.equal(inferAutoFormalCharge('O', 1), -1);
  assert.equal(inferAutoFormalCharge('C', 3), null); // a carbocation is never inferred
  assert.equal(inferAutoFormalCharge('N', 1.5), null);
});

test('hydrogens and validity for a charge set by hand', () => {
  assert.equal(implicitHForManualCharge('C', 1, 2), 1); // CH+ with two bonds: valence 3
  assert.equal(implicitHForManualCharge('C', -1, 2), 1);
  assert.equal(implicitHForManualCharge('N', 1, 2), 2);
  assert.ok(ChargeModel.supportsFormalState('C', 1, 3));
  assert.ok(ChargeModel.supportsFormalState('O', 1, 3));
  assert.ok(!ChargeModel.supportsFormalState('O', 1, 2));
});
