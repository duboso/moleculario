// Escrita de SMILES a partir de um grafo (átomos com el, q, hx, isotope, stereo; ligações com a, b, o, dir,
// dirFrom). O resultado, lido de volta, dá a mesma estrutura. Os anéis aromáticos saem na forma de Kekulé, e
// a ordem dos átomos segue a do grafo: não é um SMILES canônico.
import { doubleBondMarkAt } from './bond-stereo.js';
import { hydrogensOf, implicitH } from './chemistry.js';
import { R_GROUPS, symbolParts } from './elements.js';

const ORGANIC = new Set(['B', 'C', 'N', 'O', 'P', 'S', 'F', 'Cl', 'Br', 'I', '*']);
const BOND_SYMBOLS = { 1: '', 1.5: ':', 2: '=', 3: '#', 4: '$' };

const oddPermutation = (from, to) => {
  const order = from.map(item => to.indexOf(item));
  let inversions = 0;
  for (let i = 0; i < order.length; i++)
    for (let j = i + 1; j < order.length; j++) if (order[i] > order[j]) inversions++;
  return inversions % 2 === 1;
};

/* Direções a escrever nas ligações simples ao lado das duplas E/Z. Uma marca do grafo vale no sentido em que
   ele foi lido, e a ordem dos átomos muda na escrita: cada dupla dá uma relação entre as suas duas marcas, e
   as relações são resolvidas em conjunto. Devolve Map ligação → +1 se ela sobe de `a` para `b`. */
function directions(bonds, bondsOf) {
  const relations = new Map();
  const relate = (x, y, product) => {
    for (const [from, to] of [
      [x, y],
      [y, x]
    ])
      relations.set(from, [...(relations.get(from) ?? []), { to, product }]);
  };
  const away = (bond, center) => (bond.a === center ? 1 : -1);
  for (const double of bonds) {
    if (double.o !== 2) continue;
    const left = Math.min(double.a, double.b),
      right = Math.max(double.a, double.b),
      l = doubleBondMarkAt(bonds, left, right, left),
      r = doubleBondMarkAt(bonds, right, left, left);
    if (!l || !r) continue;
    const bondTo = (center, sub) => bondsOf[center].find(bond => bond.a === sub || bond.b === sub),
      first = bondTo(left, l.sub),
      second = bondTo(right, r.sub);
    // Do mesmo lado, as duas sobem ou descem a partir da dupla.
    relate(first, second, (l.sign === r.sign ? -1 : 1) * away(first, left) * away(second, right));
  }
  // Duas ligações marcadas na mesma ponta de uma dupla ficam uma de cada lado dela: C/C=C\\C(\\C=C\\C)=C\\C.
  for (const double of bonds) {
    if (double.o !== 2) continue;
    for (const center of [double.a, double.b]) {
      const [first, second] = bondsOf[center].filter(bond => bond !== double && relations.has(bond));
      if (second) relate(first, second, -away(first, center) * away(second, center));
    }
  }
  const up = new Map();
  for (const start of relations.keys()) {
    if (up.has(start)) continue;
    up.set(start, 1);
    const queue = [start];
    for (const bond of queue)
      for (const { to, product } of relations.get(bond))
        if (!up.has(to)) {
          up.set(to, up.get(bond) * product);
          queue.push(to);
        }
  }
  return up;
}

export function writeSMILES(graph) {
  const index = new Map(graph.atoms.map((atom, i) => [atom.id ?? i, i])),
    atoms = graph.atoms,
    bonds = graph.bonds.map(bond => ({
      ...bond,
      a: index.get(bond.a),
      b: index.get(bond.b),
      dirFrom: index.get(bond.dirFrom)
    })),
    bondsOf = atoms.map(() => []);
  for (const bond of bonds) {
    bondsOf[bond.a].push(bond);
    bondsOf[bond.b].push(bond);
  }
  const otherEnd = (bond, i) => (bond.a === i ? bond.b : bond.a),
    up = directions(bonds, bondsOf);

  // Percurso em profundidade: a árvore dá os ramos; as outras ligações são fechamentos de anel.
  const children = atoms.map(() => []),
    closures = atoms.map(() => []),
    state = new Uint8Array(atoms.length),
    roots = [],
    used = new Set();
  for (let root = 0; root < atoms.length; root++) {
    if (state[root]) continue;
    roots.push(root);
    state[root] = 1;
    const stack = [{ atom: root, next: 0 }];
    while (stack.length) {
      const top = stack[stack.length - 1],
        bond = bondsOf[top.atom][top.next++];
      if (!bond) {
        stack.pop();
        continue;
      }
      if (used.has(bond)) continue;
      used.add(bond);
      const to = otherEnd(bond, top.atom);
      if (state[to]) {
        closures[to].push(bond);
        closures[top.atom].push(bond);
      } else {
        state[to] = 1;
        children[top.atom].push(bond);
        stack.push({ atom: to, next: 0 });
      }
    }
  }

  const labels = new Map(),
    freeLabels = [];
  let lastLabel = 0;
  const ringLabel = n => (n < 10 ? String(n) : n < 100 ? '%' + n : '%(' + n + ')');
  const symbolOf = (bond, from) => {
    if (bond.o === 1 && up.has(bond)) return up.get(bond) * (bond.a === from ? 1 : -1) > 0 ? '/' : '\\';
    return BOND_SYMBOLS[bond.o];
  };
  const atomText = (i, order) => {
    const atom = atoms[i],
      // Um grupo R é um átomo qualquer, e o número dele, o do mapa: R1 é [*:1].
      [symbol, map] = R_GROUPS.includes(atom.el) ? ['*', symbolParts(atom.el)[1]] : [atom.el, ''],
      sum = bondsOf[i].reduce((total, bond) => total + bond.o, 0),
      hydrogens = hydrogensOf(atom, sum),
      q = atom.q || 0;
    let mark = '';
    if (atom.stereo) {
      const refs = atom.stereo.refs.map(ref => (ref === null ? null : (index.get(ref) ?? ref)));
      mark = atom.stereo.parity * (oddPermutation(refs, order) ? -1 : 1) > 0 ? '@' : '@@';
    }
    if (
      !q &&
      !mark &&
      !atom.isotope &&
      !map &&
      ORGANIC.has(symbol) &&
      hydrogens === implicitH(atom.el, 0, sum)
    )
      return symbol;
    return (
      '[' +
      (atom.isotope || '') +
      symbol +
      mark +
      (hydrogens ? 'H' + (hydrogens > 1 ? hydrogens : '') : '') +
      (q ? (q > 0 ? '+' : '-') + (Math.abs(q) > 1 ? Math.abs(q) : '') : '') +
      (map && ':' + map) +
      ']'
    );
  };

  const out = [];
  for (const root of roots) {
    if (out.length) out.push('.');
    // Pilha de textos e átomos a escrever, para não depender da profundidade de recursão.
    const stack = [{ atom: root, from: null }];
    while (stack.length) {
      const item = stack.pop();
      if (item.text !== undefined) {
        out.push(item.text);
        continue;
      }
      const { atom, from } = item,
        neighbors = [...closures[atom], ...children[atom]].map(bond => otherEnd(bond, atom));
      if (from) out.push(symbolOf(from, otherEnd(from, atom)));
      const order = from ? [otherEnd(from, atom)] : [];
      if (atoms[atom].stereo?.refs.includes(null)) order.push(null);
      out.push(atomText(atom, [...order, ...neighbors]));
      const released = [];
      for (const bond of closures[atom]) {
        const open = labels.get(bond);
        if (open !== undefined) {
          out.push(ringLabel(open));
          released.push(open);
        } else {
          const label = freeLabels.length ? freeLabels.shift() : ++lastLabel;
          labels.set(bond, label);
          out.push(symbolOf(bond, atom) + ringLabel(label));
        }
      }
      // Um rótulo fechado aqui só é reaproveitado a partir do próximo átomo.
      freeLabels.push(...released);
      freeLabels.sort((a, b) => a - b);
      const branches = children[atom];
      for (let k = branches.length - 1; k >= 0; k--) {
        const next = { atom: otherEnd(branches[k], atom), from: branches[k] };
        if (k === branches.length - 1) stack.push(next);
        else stack.push({ text: ')' }, next, { text: '(' });
      }
    }
  }
  return out.join('');
}
