// Cargas parciais, dipolos e quadrupolos dos átomos, na geometria 3D: a equalização da eletronegatividade em que a carga só passa de um átomo
// a outro pelas ligações (split-charge equilibration). Cada ligação leva a carga que minimiza
//   Σ χ·q + ½ Σ η·q² + Σ J(r)·q·q′ + ½ Σ κ·p²,
// com q, a carga de cada átomo, igual à formal mais o que as ligações trazem (p). Como não há ligação entre as partes de um sal,
// a carga de cada uma se conserva. Os dipolos e os quadrupolos têm o eixo do lado oposto às ligações e só
// dependem do tipo do átomo: são os pares livres e, nos halogênios, a ponta positiva com uma cinta negativa em volta.
import { atomTypes, formalCharges, neighborsOf, openSides } from './atom-types.js';
import { ATOMS, COULOMB_EV, ELEMENTS, OTHER_HARDNESS } from './parameters.js';

const elementOf = type => type.match(/^[A-Z][a-z]?/)[0],
  countOf = type => Number(type.match(/\d+/)[0]);
/* Os parâmetros de um tipo ou, se ele não tem, os do mesmo elemento com o número de vizinhos mais próximo. */
function atomParameters(type) {
  if (ATOMS[type]) return ATOMS[type];
  const distance = other => Math.abs(countOf(other) - countOf(type)),
    [closest] = Object.keys(ATOMS)
      .filter(other => elementOf(other) === elementOf(type))
      .sort((a, b) => distance(a) - distance(b));
  return ATOMS[closest];
}

// Resolve A·x = b, com A simétrica e positiva definida, por Cholesky. Altera A e b.
function solvePositive(A, b) {
  const n = b.length;
  for (let j = 0; j < n; j++) {
    for (let k = 0; k < j; k++) A[j][j] -= A[j][k] ** 2;
    A[j][j] = Math.sqrt(A[j][j]);
    for (let i = j + 1; i < n; i++) {
      for (let k = 0; k < j; k++) A[i][j] -= A[i][k] * A[j][k];
      A[i][j] /= A[j][j];
    }
  }
  for (let i = 0; i < n; i++) {
    for (let k = 0; k < i; k++) b[i] -= A[i][k] * b[k];
    b[i] /= A[i][i];
  }
  for (let i = n - 1; i >= 0; i--) {
    for (let k = i + 1; k < n; k++) b[i] -= A[k][i] * b[k];
    b[i] /= A[i][i];
  }
  return b;
}

/* `charges` (e) e `poles` ({ axis, dipole, quadrupole }, em e·Å e e·Å²) de cada átomo, e `unsupported`, os elementos com ligações e sem parâmetros. Um
   átomo sem parâmetros fica com a sua carga formal. */
export function partialCharges(model) {
  const { atoms } = model,
    neighbors = neighborsOf(model),
    sides = openSides(model, neighbors),
    formal = formalCharges(model, neighbors),
    parameters = atomTypes(model, neighbors, sides).map(atomParameters),
    hardness = atoms.map(({ el }) => ELEMENTS[el]?.hardness ?? OTHER_HARDNESS),
    resistance = atoms.map(({ el }) => ELEMENTS[el]?.resistance),
    links = model.bonds.filter(({ a, b }) => parameters[a] && parameters[b]),
    // A repulsão entre duas cargas, que a curta distância tende à média das durezas dos dois átomos (Ohno).
    repulsion = atoms.map((p, i) =>
      atoms.map((q, j) => {
        const distance = Math.hypot(p.x - q.x, p.y - q.y, p.z - q.z);
        return COULOMB_EV / Math.hypot(distance, (2 * COULOMB_EV) / (hardness[i] + hardness[j]));
      })
    ),
    // A eletronegatividade de cada átomo na presença das cargas formais.
    level = atoms.map((_, i) =>
      parameters[i]
        ? parameters[i].electronegativity + formal.reduce((sum, q, j) => sum + repulsion[i][j] * q, 0)
        : 0
    ),
    matrix = links.map(({ a, b }, row) =>
      links.map(({ a: c, b: d }, column) => {
        const coupling = repulsion[a][c] - repulsion[a][d] - repulsion[b][c] + repulsion[b][d];
        return row === column ? coupling + resistance[a] + resistance[b] : coupling;
      })
    ),
    transfers = solvePositive(
      matrix,
      links.map(({ a, b }) => level[b] - level[a])
    ),
    charges = Float64Array.from(formal);
  links.forEach(({ a, b }, k) => {
    charges[a] += transfers[k];
    charges[b] -= transfers[k];
  });
  return {
    charges,
    poles: sides.map((axis, i) => ({
      axis,
      dipole: parameters[i]?.dipole ?? 0,
      quadrupole: parameters[i]?.quadrupole ?? 0
    })),
    unsupported: [
      ...new Set(atoms.filter((_, i) => !parameters[i] && neighbors[i].length).map(({ el }) => el))
    ]
  };
}
