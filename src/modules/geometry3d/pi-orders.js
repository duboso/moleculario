// Ordem π das ligações de anéis aromáticos fundidos, pelo método de Hückel: cada átomo dá um elétron, e os orbitais de menor
// energia, com dois elétrons cada, dizem quanto cada ligação tem de dupla. No benzeno, todas têm 2/3; no naftaleno, não.
import { symmetricEigen } from '../symmetric-eigen.js';

// Quanto o nitrogênio atrai os elétrons π, na unidade do método (a interação entre dois vizinhos): com uma ligação dupla, só
// com simples (ele dá dois elétrons) e preso a um metal, onde as duas formas se confundem.
const NITROGEN = { double: 0.5, single: 1.5, bound: 1 };

// A ordem π de cada ligação de `bonds`, pares de átomos do sistema. `el`: o elemento de cada átomo; `electrons`: quantos
// elétrons π cada um dá (Map; sem ele, um); `isBound(i)`: se o átomo está preso a um metal.
export function piBondOrders(bonds, el, { electrons = null, isBound = () => false } = {}) {
  const atoms = [...new Set(bonds.flat())],
    index = new Map(atoms.map((atom, i) => [atom, i])),
    given = atom => electrons?.get(atom) ?? 1,
    attraction = atom => {
      if (el[atom] !== 'N') return 0;
      if (isBound(atom)) return NITROGEN.bound;
      return given(atom) === 2 ? NITROGEN.single : NITROGEN.double;
    },
    A = atoms.map(a => atoms.map(b => (a === b ? attraction(a) : 0)));
  for (const [a, b] of bonds) A[index.get(a)][index.get(b)] = A[index.get(b)][index.get(a)] = 1;
  const { values, vectors } = symmetricEigen(A),
    occupied = values
      .map((value, i) => ({ value, i }))
      .sort((x, y) => y.value - x.value)
      .slice(0, atoms.reduce((sum, atom) => sum + given(atom), 0) / 2)
      .map(({ i }) => vectors[i]);
  return bonds.map(([a, b]) => occupied.reduce((sum, v) => sum + 2 * v[index.get(a)] * v[index.get(b)], 0));
}
