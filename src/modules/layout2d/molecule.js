// Informação do grafo molecular usada por todo o layout 2D, calculada uma vez.
import { nonbondingElectrons } from '../chemistry.js';
import { doubleBondMarkAt } from '../bond-stereo.js';

// Ciclos candidatos de menor comprimento por ligação. O percurso inclui macrociclos
// e preserva a ordem das arestas, inclusive quando dois ciclos usam os mesmos átomos.
function layoutCycles(neighbors, bonds) {
  const cycles = [],
    keys = new Set();
  for (const [excluded, bond] of bonds.entries()) {
    const previous = new Int16Array(neighbors.length).fill(-1);
    const queue = [bond.a];
    previous[bond.a] = bond.a;
    for (let h = 0; h < queue.length && previous[bond.b] < 0; h++) {
      for (const edge of neighbors[queue[h]]) {
        if (edge.id === excluded || previous[edge.to] >= 0) continue;
        previous[edge.to] = queue[h];
        queue.push(edge.to);
      }
    }
    if (previous[bond.b] < 0) continue;
    const cycle = [];
    for (let i = bond.b; i !== bond.a; i = previous[i]) cycle.push(i);
    cycle.push(bond.a);
    const key = cycle
      .map((a, i) => {
        const b = cycle[(i + 1) % cycle.length];
        return Math.min(a, b) * neighbors.length + Math.max(a, b);
      })
      .sort((a, b) => a - b)
      .join(',');
    if (keys.has(key)) continue;
    keys.add(key);
    cycles.push(cycle);
  }
  return cycles.sort((a, b) => a.length - b.length);
}

// Ligações duplas com estereoquímica marcada: para cada uma, os dois substituintes
// de referência e se eles ficam do mesmo lado (sign = +1) ou em lados opostos (−1).
function markedDoubleBonds(bonds) {
  const marked = [];
  for (const { a, b, o } of bonds) {
    if (o !== 2) continue;
    const left = Math.min(a, b),
      right = Math.max(a, b);
    const l = doubleBondMarkAt(bonds, left, right, left),
      r = doubleBondMarkAt(bonds, right, left, left);
    if (l && r && l.sub !== r.sub)
      marked.push({ left, right, l: l.sub, r: r.sub, sign: l.sign === r.sign ? -1 : 1 });
  }
  return marked;
}

// Lado pedido pelas marcas E/Z para a e d, vizinhos de b e de c na ligação b–c: +1 se
// ficam do mesmo lado dela, −1 se ficam em lados opostos, 0 se a ligação não tem
// marca. A marca pode citar o outro substituinte de uma ponta, que fica do lado oposto.
export function markedSide(markedDoubles, a, b, c, d) {
  const double = markedDoubles.find(
    ({ left, right }) => (left === b && right === c) || (left === c && right === b)
  );
  if (!double) return 0;
  const [l, r] = double.left === b ? [a, d] : [d, a];
  return double.sign * (l === double.l ? 1 : -1) * (r === double.r ? 1 : -1);
}

// Vizinhança, distâncias topológicas, componentes conexos, ciclos e átomos lineares
// (sp: ligação tripla ou duas duplas acumuladas; com elétrons livres, como no S do SO₂ e no N do NO₂, o átomo é angular).
export function analyzeMolecule(atoms, bonds, perspective = true, isOrdered = false) {
  const n = atoms.length;
  const neighbors = atoms.map(() => []);
  const distances = new Int16Array(n * n).fill(-1);
  // Soma das distâncias de cada átomo aos demais: quanto menor, mais central.
  const reach = new Float64Array(n);
  for (const [id, { a, b, o }] of bonds.entries()) {
    neighbors[a].push({ to: b, id, o });
    neighbors[b].push({ to: a, id, o });
  }
  // Uma busca em largura a partir de cada átomo dá as distâncias; a primeira busca
  // que alcança um átomo define o seu componente.
  const components = [],
    assigned = new Uint8Array(n);
  for (let s = 0; s < n; s++) {
    const queue = [s],
      offset = s * n;
    distances[offset + s] = 0;
    for (let h = 0; h < queue.length; h++) {
      const u = queue[h],
        d = distances[offset + u];
      reach[s] += d;
      for (const { to } of neighbors[u]) {
        if (distances[offset + to] >= 0) continue;
        distances[offset + to] = d + 1;
        queue.push(to);
      }
    }
    if (assigned[s]) continue;
    for (const i of queue) assigned[i] = 1;
    components.push(queue);
  }
  const linear = neighbors.map(
    (list, i) =>
      list.length === 2 &&
      (list.some(e => e.o === 3) ||
        (list.every(e => e.o === 2) && !(nonbondingElectrons(atoms[i].el, atoms[i].q || 0, 4) > 0)))
  );
  return {
    atoms,
    bonds,
    n,
    neighbors,
    distances,
    reach,
    components,
    cycles: layoutCycles(neighbors, bonds),
    markedDoubles: markedDoubleBonds(bonds),
    linear,
    perspective,
    isOrdered
  };
}
