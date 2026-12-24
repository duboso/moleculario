// Valência e cargas: a carga formal deduzida da valência (modo automático do editor) e o número de
// hidrogênios implícitos de um átomo, com carga deduzida ou escolhida pelo usuário.
import { EL } from './elements.js';

const AUTO_FORMAL_STATES = {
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
  Cl: { 0: -1, 1: 0, 3: 0, 5: 0, 7: 0 },
  Br: { 0: -1, 1: 0, 3: 0, 5: 0, 7: 0 },
  I: { 0: -1, 1: 0, 3: 0, 5: 0, 7: 0 },
  At: { 0: -1, 1: 0 },
  He: { 0: 0 },
  Ne: { 0: 0 },
  Ar: { 0: 0 },
  Kr: { 0: 0, 2: 0 },
  Xe: { 0: 0, 2: 0, 4: 0, 6: 0, 8: 0 },
  Rn: { 0: 0, 2: 0 },
  Ge: { 4: 0 },
  As: { 3: 0, 4: 1, 5: 0 },
  Sb: { 3: 0, 4: 1, 5: 0 },
  Te: { 1: -1, 2: 0, 3: 1, 4: 0, 5: 1, 6: 0 }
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

/* Elétrons de valência que sobram depois da carga e das ligações (H incluídos); negativo se faltarem.
   null para os metais e outros átomos cujos elétrons o app não conta. */
export const nonbondingElectrons = (el, q, bonds) =>
  EL[el]?.ve === undefined ? null : EL[el].ve - q - bonds;

/* Se o átomo tem um elétron desemparelhado: a contagem é ímpar. Com uma contagem par, como num
   carbeno (`isCarbeneCenter`), a estrutura não diz se os elétrons estão emparelhados, e o app não afirma nada. */
export const isRadical = (el, q, bonds) =>
  !EL[el]?.metal && Math.abs(nonbondingElectrons(el, q, bonds) % 2) === 1;

/* Se o átomo é o de um carbeno ou nitreno: dois H a menos que a valência usual, sem carga. */
export const isCarbeneCenter = (atom, bondSum) =>
  !atom.q &&
  ['C', 'N', 'Si', 'Ge'].includes(atom.el) &&
  hasUnusualHydrogens(atom, bondSum) &&
  implicitH(atom.el, 0, bondSum) - atom.hx === 2;

// Pares de elétrons livres: os elétrons de valência que sobram depois da carga e das ligações (H implícitos incluídos).
export function lonePairCount(el, q, bondSum, hydrogens) {
  return Math.max(0, Math.floor((nonbondingElectrons(el, q, bondSum + hydrogens) ?? 0) / 2 + 1e-6));
}

/* Os hidrogênios implícitos de um átomo de um grafo. `hx` é o único dado guardado: o número indicado na
   entrada ([CH3], [NH4+]) ou ausente, e então ele vem da valência usual. Radicais (`isRadical`) e números de
   ligação fora do padrão (λ) não têm campo próprio: resultam de `hx`, da carga e das ligações. O isótopo de um átomo
   é o seu número de massa, em `isotope`. */
export const hydrogensOf = (atom, bondSum) =>
  Number.isInteger(atom.hx) ? atom.hx : implicitH(atom.el, atom.q || 0, bondSum);

/* Se `hx` diz algo que a valência usual não daria: um radical, um λ não padrão. */
export const hasUnusualHydrogens = (atom, bondSum) =>
  Number.isInteger(atom.hx) && !EL[atom.el]?.metal && atom.hx !== implicitH(atom.el, atom.q || 0, bondSum);

/* Se um átomo com três ligantes e um par livre pode ser um centro estereogênico (sulfóxidos, sulfinatos,
   fosfanos): o par é o quarto ligante. As aminas ficam de fora, porque se invertem. */
export const PYRAMIDAL_STEREO = new Set(['P', 'S', 'As', 'Se', 'Sb', 'Te']);
export const hasStereoLonePair = (atom, neighbors, bondSum) =>
  PYRAMIDAL_STEREO.has(atom.el) &&
  neighbors === 3 &&
  hydrogensOf(atom, bondSum) === 0 &&
  lonePairCount(atom.el, atom.q || 0, bondSum, 0) === 1;

export function implicitH(el, q, bondSum) {
  const element = EL[el];
  if (!element?.val || el === 'H') return 0;
  let valences = element.val;
  if (['C', 'Si', 'Ge'].includes(el)) valences = valences.map(v => v - Math.abs(q));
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
