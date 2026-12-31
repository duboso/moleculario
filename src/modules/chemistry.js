// Valência e cargas: a carga formal deduzida da valência (modo automático do editor) e o número de
// hidrogênios implícitos de um átomo.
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

const TETRAVALENT = ['C', 'Si', 'Ge'];

export function inferAutoFormalCharge(el, valence) {
  const v = Math.round(valence);
  if (Math.abs(valence - v) > 1e-6) return null;
  const table = AUTO_FORMAL_STATES[el];
  return table && Object.prototype.hasOwnProperty.call(table, v) ? table[v] : null;
}

// Ânion de um só átomo com a última camada completa: óxido, sulfeto, nitreto, hidreto.
const isClosedShellAnion = (el, q, valence) =>
  q < 0 && valence === 0 && !EL[el]?.metal && nonbondingElectrons(el, q, 0) === (el === 'H' ? 2 : 8);

// Ânion, ou cátion de carga 1, com oito elétrons em volta do átomo (NH₂⁻, NH²⁻, PH₂⁻, ClH₂⁺), ou um cátion do grupo do
// carbono com seis (CH₃⁺, SiH₃⁺).
function isCompleteShellIon(el, q, valence) {
  // Os gases nobres (valência 0) não ganham hidrogênios.
  if (!q || q > 1 || el === 'H' || !EL[el]?.val || EL[el].metal || EL[el].val.includes(0)) return false;
  const free = nonbondingElectrons(el, q, valence);
  if (free === null || free < 0) return false;
  return free + 2 * valence === (q === 1 && TETRAVALENT.includes(el) ? 6 : 8);
}

export const ChargeModel = Object.freeze({
  inferFormalCharge: inferAutoFormalCharge,
  supportsFormalState: (el, q, valence) =>
    isClosedShellAnion(el, q, valence) ||
    isCompleteShellIon(el, q, valence) ||
    inferAutoFormalCharge(el, valence) === q,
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

/* Se o elétron sozinho de um átomo com dois ligantes fica no plano das ligações, e não num orbital p: o átomo já tem uma ligação
   dupla e nenhum par livre (N do NO₂, C de um radical acila ou vinila). A molécula é angular ali. */
export const hasElectronInPlane = (el, q, bonds, ligands) =>
  ligands === 2 && bonds > ligands && nonbondingElectrons(el, q, bonds) === 1;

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
   fosfanos): o par é o quarto ligante. As aminas se invertem e ficam de fora, menos a que é cabeça de ponte
   (fixed-nitrogen.js): `isBridgehead()` diz se é. */
export const PYRAMIDAL_STEREO = new Set(['P', 'S', 'As', 'Se', 'Sb', 'Te']);
export const hasStereoLonePair = (atom, neighbors, bondSum, isBridgehead = () => false) =>
  neighbors === 3 &&
  (PYRAMIDAL_STEREO.has(atom.el) || atom.el === 'N') &&
  hydrogensOf(atom, bondSum) === 0 &&
  lonePairCount(atom.el, atom.q || 0, bondSum, 0) === 1 &&
  (atom.el !== 'N' || isBridgehead());

/* Os hidrogênios que completam a valência usual do átomo. Com carga, só os que formam um íon conhecido: sem um, como em
   N²⁺ e O³⁺, nenhum. */
export function implicitH(el, q, bondSum) {
  const element = EL[el];
  if (!element?.val || el === 'H') return 0;
  let valences = element.val;
  if (TETRAVALENT.includes(el)) valences = valences.map(v => v - Math.abs(q));
  else if (el === 'B') valences = valences.map(v => v - q);
  else valences = valences.map(v => v + q);
  for (const valence of valences) {
    if (valence >= bondSum - 1e-6)
      return !q || element.metal || ChargeModel.supportsFormalState(el, q, valence)
        ? Math.max(0, Math.round(valence - bondSum))
        : 0;
  }
  return 0;
}
