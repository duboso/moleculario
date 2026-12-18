// Valência e cargas: a carga formal deduzida da valência (modo automático do editor) e o número de
// hidrogênios implícitos de um átomo, com carga deduzida ou escolhida pelo usuário.
import { EL } from './constants.js';

export const AUTO_FORMAL_STATES = {
  H: { 0: 1, 1: 0 },
  B: { 2: 1, 3: 0, 4: -1 },
  C: { 4: 0 },
  N: { 2: -1, 3: 0, 4: 1 },
  O: { 1: -1, 2: 0, 3: 1, 4: 2 },
  F: { 0: -1, 1: 0, 2: 1 },
  Si: { 4: 0 },
  P: { 3: 0, 4: 1, 5: 0 },
  S: { 1: -1, 2: 0, 3: 1, 4: 0, 5: 1, 6: 0 },
  Se: { 1: -1, 2: 0, 3: 1, 4: 0, 5: 1, 6: 0 },
  Cl: { 0: -1, 1: 0 },
  Br: { 0: -1, 1: 0 },
  I: { 0: -1, 1: 0 }
};

export function inferAutoFormalCharge(el, valence) {
  const v = Math.round(valence);
  if (Math.abs(valence - v) > 1e-6) return null;
  const table = AUTO_FORMAL_STATES[el];
  return table && Object.prototype.hasOwnProperty.call(table, v) ? table[v] : null;
}

export const ChargeModel = Object.freeze({
  inferFormalCharge: inferAutoFormalCharge,
  supportsFormalState: (el, q, valence) =>
    el === 'C' && Math.abs(q) === 1 ? Math.abs(valence - 3) < 1e-6 : inferAutoFormalCharge(el, valence) === q,
  states: AUTO_FORMAL_STATES
});

// Elétrons de valência dos elementos que podem ter pares livres no desenho (metais ficam de fora).
const VALENCE_ELECTRONS = {
  H: 1,
  B: 3,
  C: 4,
  Si: 4,
  N: 5,
  P: 5,
  O: 6,
  S: 6,
  Se: 6,
  F: 7,
  Cl: 7,
  Br: 7,
  I: 7
};

// Pares de elétrons livres: os elétrons de valência que sobram depois da carga e das ligações (H implícitos incluídos).
export function lonePairCount(el, q, bondSum, hydrogens) {
  const free = (VALENCE_ELECTRONS[el] || 0) - q - bondSum - hydrogens;
  return Math.max(0, Math.floor(free / 2 + 1e-6));
}

export function implicitH(el, q, bondSum) {
  const element = EL[el];
  if (!element || element.metal || el === 'H') return 0;
  let valences = element.val;
  if (el === 'C' || el === 'Si') valences = valences.map(v => v - Math.abs(q));
  else if (el === 'B') valences = valences.map(v => v - q);
  else valences = valences.map(v => v + q);
  for (const valence of valences) {
    if (valence >= bondSum - 1e-6) return Math.max(0, Math.round(valence - bondSum));
  }
  return 0;
}

export function implicitHForManualCharge(el, q, bondSum) {
  const states = ChargeModel.states[el];
  if (!states || el === 'H' || EL[el]?.metal) return 0;
  const allowedValences =
    el === 'C' && Math.abs(q) === 1
      ? [3]
      : Object.keys(states)
          .map(Number)
          .filter(valence => states[valence] === q);
  const validHydrogens = allowedValences
    .map(valence => valence - bondSum)
    .filter(h => h >= -1e-6 && Math.abs(h - Math.round(h)) < 1e-6)
    .sort((a, b) => a - b);
  return validHydrogens.length ? Math.max(0, Math.round(validHydrogens[0])) : 0;
}
