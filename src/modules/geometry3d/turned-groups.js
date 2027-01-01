// Ligações simples entre um anel plano e um grupo plano (C–CHO, C–OCH₃, C–NH–CO…): o grupo segue o lado do desenho, mas dá
// meia-volta em torno da ligação quando isso aproxima um par livre dele do OH ou NH vizinho no anel, ou quando um ligante dele está
// encostado no vizinho. Nos dois casos, só se o outro lado está livre.
import { vanDerWaalsRadius } from './constraints.js';
import { acceptorStrength, donorStrength } from './hydrogen-bonds.js';
import { ROTORS } from './parameters.js';
import { branchBeyond } from './topology.js';

const DEG = Math.PI / 180;
// Elementos que doam e recebem uma ligação de hidrogênio.
const HYDROGEN_BONDING = new Set(['N', 'O']);

// Meia-volta do ramo `moving`, que começa em `start`, em torno da ligação dele com `fixed`, em X no lugar. É um giro, e conserva
// os centros quirais. O eixo fica no plano do desenho, para um H alinhado com a sua ligação continuar alinhado.
function turnHalfway(X, moving, start, fixed) {
  const [x0, y0, z0] = X[start],
    axis = [X[fixed][0] - x0, X[fixed][1] - y0],
    square = axis[0] ** 2 + axis[1] ** 2;
  for (const atom of moving) {
    const [x, y, z] = X[atom],
      along = (2 * ((x - x0) * axis[0] + (y - y0) * axis[1])) / square;
    X[atom] = [2 * x0 + along * axis[0] - x, 2 * y0 + along * axis[1] - y, 2 * z0 - z];
  }
}

// Muda `structure.X`, o desenho de partida. `skipped`: as ligações que já giram como rotor.
export function turnPlanarGroups(structure, { key, bridges, planarBonds, skipped, lengthOf, angles }) {
  const { n0, bonds, el, hyb, nb, X } = structure,
    lengths = new Map(bonds.map(b => [key(b.a, b.b), lengthOf(b)])),
    others = (center, ...known) => nb[center].map(e => e.n).filter(n => !known.includes(n)),
    hasHydrogen = i => nb[i].some(e => el[e.n] === 'H');

  // Se a e s se encostam: a–j–i–c–s no mesmo plano, com as duas pontas do mesmo lado. O contato com um H é pequeno, e um dos
  // dois lados sempre o tem.
  const isTight = ([a, j, i, c, s]) => {
    if (el[a] === 'H' || el[s] === 'H') return false;
    // Um H aponta para o O ou N do outro lado: uma ligação de hidrogênio ou, com um C–H, um contato fraco que também atrai.
    if (HYDROGEN_BONDING.has(el[a]) && hasHydrogen(s)) return false;
    if (HYDROGEN_BONDING.has(el[s]) && HYDROGEN_BONDING.has(el[a]) && hasHydrogen(a)) return false;
    // j na origem e i no eixo x.
    const length = (p, q) => lengths.get(key(p, q)),
      atJ = angles.angle(j, a, i) * DEG,
      atI = Math.PI - angles.angle(i, j, c) * DEG,
      atC = atI + Math.PI - angles.angle(c, i, s) * DEG,
      x =
        length(i, j) +
        length(i, c) * Math.cos(atI) +
        length(c, s) * Math.cos(atC) -
        length(a, j) * Math.cos(atJ),
      y = length(i, c) * Math.sin(atI) + length(c, s) * Math.sin(atC) - length(a, j) * Math.sin(atJ),
      clearance = ROTORS.contactScale[4] * (vanDerWaalsRadius(el[a]) + vanDerWaalsRadius(el[s]));
    return Math.hypot(x, y) < clearance;
  };

  for (const { a: first, b: second, o } of bonds) {
    if (o !== 1 || first >= n0 || second >= n0 || !bridges.has(key(first, second))) continue;
    if (skipped.has(key(first, second)) || hyb[first] !== 2 || hyb[second] !== 2) continue;
    const ringNeighbors = i => others(i).filter(n => planarBonds.has(key(i, n)));
    for (const [i, j] of [
      [first, second],
      [second, first]
    ]) {
      const ring = ringNeighbors(i);
      if (ring.length !== 2 || ringNeighbors(j).length) continue;
      const side = n => (X[j][0] - X[i][0]) * (X[n][1] - X[i][1]) - (X[j][1] - X[i][1]) * (X[n][0] - X[i][0]),
        ends = others(j, i);
      // Um ligante alinhado com a ligação não tem lado no desenho.
      if ([...ring, ...ends].some(n => Math.abs(side(n)) < 1e-3)) continue;
      const contacts = isTurned =>
        ends.flatMap(a =>
          ring
            .filter(c => (side(c) > 0 === side(a) > 0) !== isTurned)
            .map(c => ({ a, c, next: others(c, i).filter(s => !planarBonds.has(key(c, s))) }))
        );
      const isCrowded = ({ a, c, next }) => next.some(s => isTight([a, j, i, c, s])),
        // Dois pares livres de frente um para o outro: o do N do anel e o de um O ou N do grupo.
        facesPair = ({ a, c }) => el[c] === 'N' && nb[c].length === 2 && HYDROGEN_BONDING.has(el[a]);
      // A ligação de hidrogênio mais forte entre o grupo e o vizinho do anel.
      const bonding = list =>
        Math.max(
          0,
          ...list.flatMap(({ a, next }) =>
            next.map(s => acceptorStrength(structure, a) * donorStrength(structure, s))
          )
        );
      const gain = bonding(contacts(true)) - bonding(contacts(false));
      if (gain < 0 || (!gain && !contacts(false).some(isCrowded))) continue;
      if (contacts(true).some(contact => isCrowded(contact) || facesPair(contact))) continue;
      const [beyondJ, beyondI] = [branchBeyond(structure, i, j), branchBeyond(structure, j, i)];
      if (beyondJ.length <= beyondI.length) turnHalfway(X, beyondJ, j, i);
      else turnHalfway(X, beyondI, i, j);
    }
  }
}
