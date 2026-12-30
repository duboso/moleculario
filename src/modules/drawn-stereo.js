// E/Z das ligações duplas no editor: a posição dos átomos define o lado.
//
// O resto do app lê as marcas de direção das ligações simples (bond-stereo.js); aqui elas são
// escritas a partir do desenho. Só as duplas mexidas pelo usuário são recalculadas: uma dupla está
// mexida quando é nova ou quando um dos seus átomos, ou dos vizinhos deles, mudou de posição, entrou
// ou saiu. As demais mantêm a marca que tinham.
//
// Ficam sem descritor as duplas que não admitem E/Z, as desenhadas com os substituintes em linha reta
// e as que vieram de um SMILES ou nome sem essa indicação (bond.ezUnknown), até um átomo delas ser
// movido. As marcas ficam em ligações simples, que duas duplas podem dividir: se as de duas vizinhas
// definirem também uma dupla sem descritor entre elas, vale para ela a posição, como nas outras.
import { doubleBondMarkAt, smallRingWith } from './bond-stereo.js';
import { admitsDoubleBondDescriptor } from './nomenclature/cip.js';

// Seno do ângulo com a reta da dupla abaixo do qual um substituinte está em linha com ela.
const IN_LINE = 0.17;

const cross = (a, b, c) => (b.x - a.x) * (c.y - a.y) - (b.y - a.y) * (c.x - a.x);

/* Vizinhos de cada átomo: Map id → [{ id, bond }]. */
function neighborsOf({ atoms, bonds }) {
  const neighbors = new Map(atoms.map(atom => [atom.id, []]));
  for (const bond of bonds) {
    neighbors.get(bond.a)?.push({ id: bond.b, bond });
    neighbors.get(bond.b)?.push({ id: bond.a, bond });
  }
  return neighbors;
}

/* Se a ligação está num anel pequeno demais para ter isômeros E e Z. */
const inSmallRing = (neighbors, { a, b }) =>
  smallRingWith(a, b, id => neighbors.get(id).map(next => next.id)) !== null;

/* As duplas que têm isômeros E e Z, entre as de `bonds`. */
function stereogenicDoubles(graph, neighbors, bonds) {
  const candidates = bonds.filter(
    bond =>
      [bond.a, bond.b].every(end => {
        const others = neighbors.get(end).filter(next => next.bond !== bond);
        return others.length && others.length < 3 && others.every(next => next.bond.o === 1);
      }) && !inSmallRing(neighbors, bond)
  );
  if (!candidates.length) return new Set();
  const index = new Map(graph.atoms.map((atom, i) => [atom.id, i]));
  const indexed = {
    atoms: graph.atoms.map(atom => ({
      ...atom,
      stereo: atom.stereo && {
        ...atom.stereo,
        refs: atom.stereo.refs.map(ref => (ref === null ? null : index.get(ref)))
      },
      id: undefined
    })),
    bonds: graph.bonds.map(bond => ({
      a: index.get(bond.a),
      b: index.get(bond.b),
      o: bond.o,
      dir: bond.dir,
      dirFrom: index.get(bond.dirFrom)
    }))
  };
  return new Set(
    candidates.filter(bond => admitsDoubleBondDescriptor(indexed, indexed.bonds[graph.bonds.indexOf(bond)]))
  );
}

/* Relação entre os lados de duas ligações simples, uma em cada ponta da dupla:
   { double, left, right, opposite }. A da posição é null se algum substituinte está em linha com a
   dupla, ou se os dois de uma ponta estão do mesmo lado. */
function drawnRelation(atomOf, neighbors, double) {
  const [left, right] = [Math.min(double.a, double.b), Math.max(double.a, double.b)],
    from = atomOf.get(left),
    to = atomOf.get(right),
    length = Math.hypot(to.x - from.x, to.y - from.y);
  const chosen = [left, right].map(end => {
    const center = atomOf.get(end);
    const sides = neighbors
      .get(end)
      .filter(next => next.bond !== double)
      .map(({ id, bond }) => {
        const atom = atomOf.get(id),
          reach = Math.hypot(atom.x - center.x, atom.y - center.y);
        return { bond, side: length && reach ? cross(from, to, atom) / (length * reach) : 0 };
      })
      .sort((a, b) => Math.abs(b.side) - Math.abs(a.side));
    const [first, second] = sides;
    if (Math.abs(first.side) < IN_LINE) return null;
    if (second && Math.abs(second.side) >= IN_LINE && second.side * first.side > 0) return null;
    return first;
  });
  if (chosen.includes(null)) return null;
  const [l, r] = chosen;
  return { double, left: l.bond, right: r.bond, opposite: l.side * r.side < 0 };
}
function markedRelation({ bonds }, neighbors, double) {
  const [left, right] = [Math.min(double.a, double.b), Math.max(double.a, double.b)],
    l = doubleBondMarkAt(bonds, left, right, left),
    r = doubleBondMarkAt(bonds, right, left, left);
  if (!l || !r) return null;
  const bondTo = (end, id) => neighbors.get(end).find(next => next.id === id).bond;
  return {
    double,
    left: bondTo(left, l.sub),
    right: bondTo(right, r.sub),
    opposite: l.sign === r.sign
  };
}

/* Escreve as marcas que põem cada relação no desenho. Uma marca é uma direção (+1 "/", −1 "\"),
   contada a partir de bond.a. As relações ligadas entre si que não têm solução ficam sem marca. */
function writeMarks({ bonds }, neighbors, relations) {
  const links = new Map();
  const link = (first, second, product) => {
    for (const [from, to] of [
      [first, second],
      [second, first]
    ]) {
      if (!links.has(from)) links.set(from, []);
      links.get(from).push({ to, product });
    }
  };
  const leaves = (bond, end) => (bond.a === end ? 1 : -1);
  for (const { double, left, right, opposite } of relations) {
    const [l, r] = [Math.min(double.a, double.b), Math.max(double.a, double.b)];
    link(left, right, (opposite ? 1 : -1) * -leaves(left, l) * leaves(right, r));
  }
  // Os dois substituintes de uma ponta ficam em lados opostos, se ambos levarem marca.
  for (const { double } of relations)
    for (const end of [double.a, double.b]) {
      const marked = neighbors.get(end).filter(next => next.bond !== double && links.has(next.bond));
      if (marked.length === 2)
        link(marked[0].bond, marked[1].bond, -leaves(marked[0].bond, end) * leaves(marked[1].bond, end));
    }
  for (const bond of bonds) {
    delete bond.dir;
    delete bond.dirFrom;
  }
  const direction = new Map();
  for (const start of links.keys()) {
    if (direction.has(start)) continue;
    direction.set(start, 1);
    const group = [start];
    let consistent = true;
    for (const bond of group)
      for (const { to, product } of links.get(bond)) {
        const expected = direction.get(bond) * product;
        if (!direction.has(to)) {
          direction.set(to, expected);
          group.push(to);
        } else if (direction.get(to) !== expected) consistent = false;
      }
    if (consistent)
      for (const bond of group) {
        bond.dir = direction.get(bond) > 0 ? '/' : '\\';
        bond.dirFrom = bond.a;
      }
  }
}

/* Acompanha as duplas do editor. O grafo tem átomos { id, el, x, y, … } e ligações { id, a, b, o, … }. */
export function createDrawnStereo() {
  let known = new Map();

  const geometryOf = (atomOf, neighbors, bond) =>
    new Map(
      [bond.a, bond.b, ...[bond.a, bond.b].flatMap(end => neighbors.get(end).map(next => next.id))].map(
        id => [id, atomOf.get(id).x + ',' + atomOf.get(id).y]
      )
    );
  const isEdited = (bond, geometry) => {
    const before = known.get(bond.id);
    if (!before) return true;
    const moved = [...before].some(([id, place]) => geometry.has(id) && geometry.get(id) !== place);
    if (bond.ezUnknown) return moved;
    return moved || before.size !== geometry.size || [...geometry.keys()].some(id => !before.has(id));
  };
  const doublesOf = graph => graph.bonds.filter(bond => bond.o === 2);

  /* Aceita as marcas do grafo como estão (desfazer, refazer, reorganizar). */
  function accept(graph) {
    const atomOf = new Map(graph.atoms.map(atom => [atom.id, atom])),
      neighbors = neighborsOf(graph);
    known = new Map(doublesOf(graph).map(bond => [bond.id, geometryOf(atomOf, neighbors, bond)]));
  }

  /* Estrutura que acabou de vir de um SMILES ou nome: as duplas sem marca ficam sem descritor. */
  function load(graph) {
    const neighbors = neighborsOf(graph),
      unmarked = doublesOf(graph).filter(bond => !markedRelation(graph, neighbors, bond));
    for (const bond of stereogenicDoubles(graph, neighbors, unmarked)) bond.ezUnknown = true;
    accept(graph);
  }

  /* Depois de uma edição: recalcula as duplas mexidas. */
  function update(graph) {
    const atomOf = new Map(graph.atoms.map(atom => [atom.id, atom])),
      neighbors = neighborsOf(graph),
      doubles = doublesOf(graph),
      // Uma dupla que perdeu a marca numa edição vizinha também é lida pela posição.
      edited = doubles.filter(
        bond =>
          isEdited(bond, geometryOf(atomOf, neighbors, bond)) ||
          (!bond.ezUnknown && !markedRelation(graph, neighbors, bond))
      );
    for (const bond of graph.bonds) if (bond.o !== 2) delete bond.ezUnknown;
    const lost = [...known.keys()].some(id => !doubles.some(bond => bond.id === id));
    if (edited.length || lost) {
      const stereogenic = stereogenicDoubles(graph, neighbors, edited),
        relations = new Map();
      for (const double of doubles) {
        if (edited.includes(double)) delete double.ezUnknown;
        const relation = edited.includes(double)
          ? stereogenic.has(double) && drawnRelation(atomOf, neighbors, double)
          : !double.ezUnknown && markedRelation(graph, neighbors, double);
        if (relation) relations.set(double, relation);
      }
      writeMarks(graph, neighbors, [...relations.values()]);
      for (;;) {
        const implied = doubles.filter(
            double => !relations.has(double) && markedRelation(graph, neighbors, double)
          ),
          before = relations.size;
        for (const double of stereogenicDoubles(graph, neighbors, implied)) {
          const relation = drawnRelation(atomOf, neighbors, double);
          if (!relation) continue;
          delete double.ezUnknown;
          relations.set(double, relation);
        }
        if (relations.size === before) break;
        writeMarks(graph, neighbors, [...relations.values()]);
      }
    }
    accept(graph);
  }

  return Object.freeze({ accept, load, update });
}

/* Se alguma dupla está marcada como E (trans) dentro de um anel pequeno, que quase nunca a comporta. */
export function hasTransDoubleInSmallRing(graph) {
  const neighbors = neighborsOf(graph);
  return graph.bonds.some(bond => {
    if (bond.o !== 2) return false;
    const ring = smallRingWith(bond.a, bond.b, id => neighbors.get(id).map(next => next.id));
    if (!ring) return false;
    const left = Math.min(bond.a, bond.b),
      marks = [bond.a, bond.b].map(end =>
        doubleBondMarkAt(graph.bonds, end, end === bond.a ? bond.b : bond.a, left)
      );
    if (marks.includes(null)) return false;
    // A marca pode estar no substituinte de fora do anel, do lado oposto ao do anel.
    const ringSide = marks.map(({ sub, sign }, k) => (sub === ring.at(k ? -2 : 1) ? sign : -sign));
    return ringSide[0] === ringSide[1];
  });
}
