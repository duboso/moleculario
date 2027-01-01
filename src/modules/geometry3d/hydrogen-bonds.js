// Ligações de hidrogênio dentro da molécula: o H de um OH ou NH aponta para um par livre próximo. Os grupos
// planos ao lado de um OH ou NH num anel já foram virados para ele (turned-groups.js).
import { lonePairCount } from '../chemistry.js';
import { vanDerWaalsRadius } from './constraints.js';
import { HYDROGEN_BOND } from './parameters.js';

const DEG = Math.PI / 180;

// Quanto um H à distância `d` (Å) de um receptor ganha com isso, de 0 a `strength`.
export function attraction(d, { reach, strength }) {
  return strength * Math.min(1, Math.max(0, (reach - d) / (reach - HYDROGEN_BOND.closest)));
}

// A força de um átomo como receptor; 0 se ele não tem um par livre à disposição.
export function acceptorStrength({ el, formalQ, hyb, nb }, i) {
  const strength = HYDROGEN_BOND.acceptors[el[i]];
  if (!strength) return 0;
  // O par de um N plano com três ligantes (amidas, anilinas, pirrol) está na deslocalização.
  if (el[i] === 'N' && hyb[i] === 2 && nb[i].length === 3) return 0;
  const order = nb[i].reduce((sum, e) => sum + e.o, 0);
  if (!lonePairCount(el[i], formalQ[i], order, 0)) return 0;
  // O O de um éster, de um fenol ou do OH de um ácido, com um par na conjugação, atrai menos que o de uma carbonila.
  const isShared = el[i] === 'O' && hyb[i] === 2 && nb[i].length === 2;
  return strength * (isShared ? HYDROGEN_BOND.shared : 1);
}

// A força de um átomo como doador; 0 se ele não tem um H para doar.
export const donorStrength = ({ el, nb }, i) =>
  nb[i].some(e => el[e.n] === 'H') ? (HYDROGEN_BOND.donors[el[i]] ?? 0) : 0;

// Os receptores ao alcance do hidrogênio `h` do átomo `donor`: { atom, reach, strength }.
export function acceptorsFor(structure, distances, h, donor) {
  const { N, el } = structure,
    found = [];
  for (let i = 0; i < N; i++) {
    const steps = distances[h * N + i];
    if (steps < HYDROGEN_BOND.minSteps || steps > HYDROGEN_BOND.maxSteps) continue;
    const strength = acceptorStrength(structure, i);
    if (!strength) continue;
    found.push({
      atom: i,
      reach: vanDerWaalsRadius(el[i]) + vanDerWaalsRadius('H') + HYDROGEN_BOND.margin,
      strength: strength * HYDROGEN_BOND.donors[el[donor]]
    });
  }
  return found;
}

// Os hidrogênios que `acceptor` doaria com pelo menos a mesma força de `donor`: se um deles já aponta para `donor`, a ligação
// entre os dois está feita, e o H de `donor` não pode apontar de volta.
export const rivalHydrogens = ({ el, nb }, acceptor, donor) =>
  HYDROGEN_BOND.donors[el[acceptor]] >= HYDROGEN_BOND.donors[el[donor]]
    ? nb[acceptor].filter(e => el[e.n] === 'H').map(e => e.n)
    : [];

// Os hidrogênios implícitos de OH ligados a um centro plano (fenóis, enóis) não têm lado no desenho. Aqui eles ganham o
// lado do receptor mais próximo, em `structure.X`; sem nenhum, ficam alinhados, e addConjugationConstraints decide.
export function pointUndrawnHydrogens(structure, distances) {
  const { n0, el, hyb, nb, X } = structure,
    apart = (p, q) => Math.hypot(p[0] - q[0], p[1] - q[1]),
    free = [],
    placed = [];
  for (let donor = 0; donor < n0; donor++) {
    if (el[donor] !== 'O' || hyb[donor] !== 2 || nb[donor].length !== 2) continue;
    const h = nb[donor].find(e => e.n >= n0)?.n,
      center = nb[donor].find(e => e.n < n0)?.n;
    if (h === undefined || center === undefined || hyb[center] !== 2) continue;
    // Num ácido, o H fica do lado da carbonila dele.
    if (nb[center].some(e => e.o >= 2 && el[e.n] !== 'C' && el[e.n] !== 'N')) continue;
    free.push({ donor, h, center, acceptors: acceptorsFor(structure, distances, h, donor) });
  }

  // Um receptor que também é um desses OH recebe um H só, e nunca o de quem já recebe o dele.
  const isTaken = (atom, donor) =>
    free.some(other => other.donor === atom) &&
    placed.some(
      ({ h, acceptor, donor: from }) =>
        acceptor === atom || (from === atom && apart(X[h], X[donor]) < HYDROGEN_BOND.taken)
    );
  const place = ({ donor, h, center, acceptors }) => {
    const length = apart(X[donor], X[h]),
      away = Math.atan2(X[donor][1] - X[center][1], X[donor][0] - X[center][0]),
      open = acceptors.filter(({ atom }) => !isTaken(atom, donor)),
      sides = [-1, 1].map(side => {
        const angle = away + side * 60 * DEG,
          at = [X[donor][0] + length * Math.cos(angle), X[donor][1] + length * Math.sin(angle), X[h][2]];
        let best = { at, gain: 0, acceptor: null };
        if (placed.some(other => apart(X[other.h], at) < HYDROGEN_BOND.blocked)) return { ...best, gain: -1 };
        for (const acceptor of open) {
          const gain = attraction(apart(X[acceptor.atom], at), acceptor);
          if (gain > best.gain) best = { at, gain, acceptor: acceptor.atom };
        }
        return best;
      }),
      [worst, best] = sides.sort((p, q) => p.gain - q.gain);
    if (best.gain - worst.gain < 1e-3) return false;
    X[h] = best.at;
    placed.push({ donor, h, acceptor: best.acceptor });
    return true;
  };
  // Na segunda volta, os que sobraram fogem de um H já posto ao lado deles.
  free.filter(item => !place(item)).forEach(place);
}
