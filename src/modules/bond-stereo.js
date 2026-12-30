// Marcas de direção do SMILES ("/" e "\\") em torno de uma ligação dupla, como em F/C=C/F.
// Para a ponta `center` da ligação dupla center=other, procura uma ligação simples marcada que leve
// a um substituinte. `left` é a ponta tomada como referência para as duas (a de menor índice, que
// num SMILES é a lida primeiro): a marca vale no sentido da leitura, então o sinal depende de a
// ligação ter sido escrita a partir de `center` ou do substituinte.
// Devolve { sub, sign }, ou null se não houver marca. Comparando as duas pontas: sinais iguais
// põem os substituintes em lados opostos (F/C=C/F, trans); diferentes, no mesmo lado (cis).
export function doubleBondMarkAt(bonds, center, other, left) {
  for (const bond of bonds) {
    if (bond.o !== 1 || !bond.dir) continue;
    const substituent = bond.a === center ? bond.b : bond.b === center ? bond.a : -1;
    if (substituent < 0 || substituent === other) continue;
    const fromCenter = bond.dirFrom === center;
    const followsPath = center === left ? !fromCenter : fromCenter;
    return { sub: substituent, sign: (bond.dir === '/' ? 1 : -1) * (followsPath ? 1 : -1) };
  }
  return null;
}

// Menor anel em que uma dupla tem isômeros E e Z (P-93.5.1.4.1): num menor, os átomos do anel ficam do
// mesmo lado, e a marca que diz isso não acrescenta nada.
const SMALLEST_STEREO_RING = 8;
/* O menor anel com a ligação a–b, se tem menos de oito átomos: os átomos de a até b pelo outro lado; ou
   null. `neighborsOf(atom)` dá os vizinhos de um átomo. */
export function smallRingWith(a, b, neighborsOf) {
  const paths = [[a]],
    seen = new Set([a]);
  for (const path of paths) {
    if (path.length === SMALLEST_STEREO_RING - 1) return null;
    const last = path.at(-1);
    for (const next of neighborsOf(last)) {
      if (last === a && next === b) continue;
      if (next === b) return [...path, b];
      if (seen.has(next)) continue;
      seen.add(next);
      paths.push([...path, next]);
    }
  }
  return null;
}
