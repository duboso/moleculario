// Operações sobre o grafo molecular: gerador pseudoaleatório com semente, semente e assinatura de
// uma estrutura, ciclos pequenos, ângulos entre ligações e validação de um grafo recebido.
import { MAX_BONDS, MAX_CHARGE, MAX_LAYOUT_ATOMS } from './constants.js';
import { EL } from './elements.js';

export function createSeededRandom(seed) {
  let state = seed >>> 0 || 0x6d2b79f5;
  return () => {
    state = (state + 0x6d2b79f5) | 0;
    let t = state;
    t = Math.imul(t ^ (t >>> 15), t | 1);
    t ^= t + Math.imul(t ^ (t >>> 7), t | 61);
    return ((t ^ (t >>> 14)) >>> 0) / 4294967296;
  };
}

export function moleculeSeed(atoms, bonds, includeCoordinates = false) {
  const indexes = new Map(atoms.map((atom, i) => [atom.id === undefined ? i : atom.id, i]));
  const atomPart = atoms
    .map(
      atom =>
        atom.el +
        ':' +
        (atom.q || 0) +
        ':' +
        (atom._h === undefined ? (Number.isInteger(atom.hx) ? atom.hx : '') : atom._h)
    )
    .join('|');
  const bondPart = bonds
    .map(bond => {
      const a = indexes.has(bond.a) ? indexes.get(bond.a) : bond.a;
      const b = indexes.has(bond.b) ? indexes.get(bond.b) : bond.b;
      return Math.min(a, b) + '-' + Math.max(a, b) + ':' + bond.o;
    })
    .sort()
    .join('|');
  const coordPart = includeCoordinates
    ? '|' +
      atoms.map(atom => Math.round((atom.x || 0) * 1000) + ',' + Math.round((atom.y || 0) * 1000)).join(';')
    : '';
  const source = atomPart + '#' + bondPart + coordPart;
  let hash = 2166136261;
  for (let i = 0; i < source.length; i++) hash = Math.imul(hash ^ source.charCodeAt(i), 16777619);
  return hash >>> 0 || 1;
}

// O menor anel de cada ligação, até `longest` átomos, sem repetir.
export function findRings(n, edges, longest = 12) {
  const neighbors = Array.from({ length: n }, () => []);
  for (const [a, b] of edges) {
    neighbors[a].push(b);
    neighbors[b].push(a);
  }
  const seen = new Set(),
    out = [];
  for (const [a, b] of edges) {
    const previous = new Array(n).fill(-1),
      distance = new Array(n).fill(-1);
    distance[a] = 0;
    const queue = [a];
    let found = false;
    for (let h = 0; h < queue.length && !found; h++) {
      const u = queue[h];
      for (const v of neighbors[u]) {
        if (u === a && v === b) continue;
        if (distance[v] < 0) {
          distance[v] = distance[u] + 1;
          previous[v] = u;
          if (v === b) {
            found = true;
            break;
          }
          queue.push(v);
        }
      }
    }
    if (!found) continue;
    const ring = [];
    let current = b;
    while (current !== -1) {
      ring.push(current);
      current = previous[current];
    }
    if (ring.length > longest) continue;
    const key = [...ring].sort((x, y) => x - y).join(',');
    if (!seen.has(key)) {
      seen.add(key);
      out.push(ring);
    }
  }
  return out;
}

export function moleculeGraphSignature(graph) {
  const atoms = graph.atoms
    .map(
      atom =>
        atom.id +
        ':' +
        atom.el +
        ':' +
        (atom.q || 0) +
        ':' +
        (Number.isInteger(atom.hx) ? atom.hx : '') +
        ':' +
        (atom.isotope || '') +
        ':' +
        (atom._valenceWarning ? 1 : 0) +
        ':' +
        (atom.stereo
          ? atom.stereo.parity + '[' + atom.stereo.refs.map(ref => (ref === null ? 'H' : ref)).join(',') + ']'
          : '')
    )
    .sort()
    .join('|');
  const bonds = graph.bonds
    .map(
      bond =>
        Math.min(bond.a, bond.b) +
        '-' +
        Math.max(bond.a, bond.b) +
        ':' +
        bond.o +
        ':' +
        (bond.dir || '') +
        ':' +
        (bond.dirFrom || '')
    )
    .sort()
    .join('|');
  return atoms + '#' + bonds;
}

export function buildBondAngleTriplets(atoms, bonds) {
  const neighbors = Array.from({ length: atoms.length }, () => new Set());
  for (const bond of bonds) {
    if (
      !Number.isInteger(bond.a) ||
      !Number.isInteger(bond.b) ||
      bond.a < 0 ||
      bond.b < 0 ||
      bond.a >= atoms.length ||
      bond.b >= atoms.length ||
      bond.a === bond.b
    )
      continue;
    neighbors[bond.a].add(bond.b);
    neighbors[bond.b].add(bond.a);
  }
  const angles = [];
  for (let center = 0; center < neighbors.length; center++) {
    const attached = [...neighbors[center]];
    for (let i = 0; i < attached.length; i++) {
      for (let j = i + 1; j < attached.length; j++) angles.push([attached[i], center, attached[j]]);
    }
  }
  return angles;
}

export function validateGraph(graph) {
  if (!graph || !Array.isArray(graph.atoms) || !Array.isArray(graph.bonds))
    throw new Error('Estrutura molecular inválida');
  const n = graph.atoms.length;
  if (n > MAX_LAYOUT_ATOMS || graph.bonds.length > MAX_BONDS) {
    throw new Error(
      'A estrutura está limitada a ' + MAX_LAYOUT_ATOMS + ' átomos e ' + MAX_BONDS + ' ligações.'
    );
  }
  for (let i = 0; i < graph.atoms.length; i++) {
    const atom = graph.atoms[i];
    if (!atom || !EL[atom.el])
      throw new Error('Elemento químico não suportado: ' + ((atom && atom.el) || '(vazio)'));
    if (!Number.isFinite(atom.x) || !Number.isFinite(atom.y))
      throw new Error('Coordenadas atômicas inválidas');
    if (atom.q !== undefined && (!Number.isInteger(atom.q) || Math.abs(atom.q) > MAX_CHARGE))
      throw new Error('Carga formal inválida');
    if (atom.isotope !== undefined && !(Number.isInteger(atom.isotope) && atom.isotope > 0))
      throw new Error('Número de massa inválido');
    if (atom.stereo) {
      const refs = atom.stereo.refs;
      if (
        ![1, -1].includes(atom.stereo.parity) ||
        !Array.isArray(refs) ||
        refs.length !== 4 ||
        refs.some(
          ref => ref !== null && (!Number.isInteger(ref) || ref < 0 || ref >= graph.atoms.length || ref === i)
        ) ||
        refs.filter(ref => ref === null).length > 1 ||
        new Set(refs.filter(ref => ref !== null)).size !== refs.filter(ref => ref !== null).length
      ) {
        throw new Error('Configuração estereoquímica inválida no grafo.');
      }
    }
  }
  for (const bond of graph.bonds) {
    if (
      !bond ||
      !Number.isInteger(bond.a) ||
      !Number.isInteger(bond.b) ||
      bond.a < 0 ||
      bond.b < 0 ||
      bond.a >= n ||
      bond.b >= n ||
      bond.a === bond.b
    )
      throw new Error('Ligação aponta para um átomo inválido');
    if (![1, 1.5, 2, 3, 4].includes(bond.o)) throw new Error('Ordem de ligação não suportada');
    if (
      bond.dir &&
      (!['/', '\\'].includes(bond.dir) || bond.o !== 1 || ![bond.a, bond.b].includes(bond.dirFrom))
    ) {
      throw new Error('Direção de ligação estereoquímica inválida.');
    }
  }
}

/* Os rótulos dos átomos refinados pelas vizinhanças: três rodadas de Weisfeiler-Lehman (1968; referência completa nos
   créditos), em que cada átomo junta ao seu rótulo os dos vizinhos com a ordem da ligação. `neighbours[i]` é a lista de
   [vizinho, ordem]. Dois grafos equivalentes têm os mesmos rótulos, mas o contrário nem sempre vale: a comparação deles não
   identifica uma estrutura sozinha. */
export function refinedLabels(labels, neighbours) {
  for (let round = 0; round < 3; round++)
    labels = labels.map((label, i) => {
      const around = neighbours[i].map(([j, order]) => order + labels[j]).sort();
      return `${label}(${around.join(',')})`;
    });
  return labels;
}
