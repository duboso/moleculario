// O que as cargas parciais precisam saber de cada átomo: o tipo, a carga formal que ele leva e o lado sem ligações.
import { sharedCharges } from '../resonance.js';

// Soma dos vetores unitários das ligações abaixo da qual elas se cancelam: um N plano ou linear.
const BALANCED = 0.35;

/* Os vizinhos de cada átomo. */
export function neighborsOf({ atoms, bonds }) {
  const neighbors = atoms.map(() => []);
  for (const { a, b } of bonds) {
    neighbors[a].push(b);
    neighbors[b].push(a);
  }
  return neighbors;
}

/* Para cada átomo, o vetor [x, y, z] que aponta para o lado oposto às ligações, onde ficam os pares livres e a ponta dos
   halogênios: a soma dos vetores unitários das ligações, com o sinal trocado. É quase nulo quando elas se cancelam. */
export function openSides({ atoms }, neighbors) {
  return atoms.map((atom, i) => {
    const side = [0, 0, 0];
    for (const j of neighbors[i]) {
      const other = atoms[j],
        d = [atom.x - other.x, atom.y - other.y, atom.z - other.z],
        length = Math.hypot(...d) || 1;
      d.forEach((value, k) => (side[k] += value / length));
    }
    return side;
  });
}

/* O tipo de cada átomo: o elemento e o número de vizinhos. O N plano ou linear, cujo par livre participa das ligações π, é
   outro tipo. A ordem das ligações não entra: as formas de ressonância de uma molécula dão os mesmos tipos. */
export const atomTypes = ({ atoms }, neighbors, sides) =>
  atoms.map(({ el }, i) => {
    const count = neighbors[i].length,
      isFlat = el === 'N' && (count === 2 || count === 3) && Math.hypot(...sides[i]) < BALANCED;
    return el + count + (isFlat ? 'p' : '');
  });

/* A carga formal de cada átomo, sem depender da forma de ressonância desenhada:
     - uma carga que se espalha é dividida por igual entre os átomos do mesmo elemento que a levam;
     - cargas opostas em átomos vizinhos se anulam (N⁺–O⁻, S⁺–O⁻), porque são da forma desenhada; as de um aminoácido, que
       estão separadas, ficam. */
export function formalCharges(model, neighbors) {
  const charges = model.atoms.map(({ q }) => q || 0);
  for (const { atoms } of sharedCharges(model)) {
    const total = atoms.reduce((sum, i) => sum + charges[i], 0);
    for (const i of atoms) charges[i] = total / atoms.length;
  }
  charges.forEach((charge, i) => {
    if (charge <= 0) return;
    const negative = neighbors[i].filter(j => charges[j] < 0),
      available = -negative.reduce((sum, j) => sum + charges[j], 0),
      cancelled = Math.min(charge, available);
    if (!cancelled) return;
    charges[i] -= cancelled;
    for (const j of negative) charges[j] *= 1 - cancelled / available;
  });
  return charges;
}
