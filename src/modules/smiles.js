// Leitura de SMILES: átomos do subconjunto orgânico e entre colchetes (carga, hidrogênios e
// quiralidade @/@@), ligações, ramos, rótulos de anel (inclusive %nn), componentes separados por "."
// e marcas de direção / e \ das ligações duplas. Os anéis aromáticos são convertidos numa estrutura
// de Kekulé. Isótopos e mapas de átomos não são aceitos. Toda entrada inválida dá um erro com uma
// mensagem para o usuário.
import { EL, MAX_BONDS, MAX_LAYOUT_ATOMS, MAX_SEARCH_CHARS, MAX_SMILES_BRANCH_DEPTH } from './constants.js';

export function parseSMILES(s, normalizeNonStereogenicTetrahedralMarks) {
  if (typeof s !== 'string') throw new Error('A busca deve ser texto.');
  if (s.length > MAX_SEARCH_CHARS)
    throw new Error('A entrada excede o limite de ' + MAX_SEARCH_CHARS + ' caracteres.');
  s = s.trim();
  if (/\s/.test(s)) throw new Error('SMILES não pode conter espaços; use "." para separar componentes.');
  if (!s) throw new Error('SMILES vazio');
  const atoms = [],
    bonds = [],
    stack = [],
    ring = new Map(),
    bondPairs = new Set();
  let prev = -1,
    po = 0,
    pendingDir = '',
    i = 0;
  const addStereoRef = (center, neighbor) => {
    if (atoms[center] && atoms[center].stereo) atoms[center].stereo.refs.push(neighbor);
  };
  const addParsedBond = (a, b, o, dir = '', dirFrom = null) => {
    if (a === b) throw new Error('Uma ligação de anel não pode conectar um átomo a si mesmo.');
    if (bonds.length >= MAX_BONDS)
      throw new Error('A estrutura excede o limite de ' + MAX_BONDS + ' ligações.');
    const key = a < b ? a + ',' + b : b + ',' + a;
    if (bondPairs.has(key)) throw new Error('O SMILES repete uma ligação entre os mesmos átomos.');
    if (![1, 1.5, 2, 3].includes(o)) throw new Error('Ordem de ligação inválida no SMILES.');
    if (dir && (!['/', '\\'].includes(dir) || o !== 1 || ![a, b].includes(dirFrom)))
      throw new Error('Direção de ligação estereoquímica inválida.');
    const bond = { a, b, o };
    if (dir) {
      bond.dir = dir;
      bond.dirFrom = dirFrom;
    }
    bonds.push(bond);
    bondPairs.add(key);
  };
  const addA = (el, q, arom, hx, stereo = 0) => {
    if (!EL[el]) throw new Error('Elemento não suportado: ' + el);
    if (atoms.length >= MAX_LAYOUT_ATOMS)
      throw new Error('A estrutura está limitada a ' + MAX_LAYOUT_ATOMS + ' átomos.');
    atoms.push({ el, q, arom, hx, stereo: stereo ? { parity: stereo, refs: hx > 0 ? [null] : [] } : null });
    const k = atoms.length - 1;
    if (prev >= 0) {
      const o = po || (arom && atoms[prev].arom ? 1.5 : 1);
      if (pendingDir && o !== 1) throw new Error('As marcas "/" e "\\" só podem indicar ligações simples.');
      addParsedBond(prev, k, o, pendingDir, pendingDir ? prev : null);
      addStereoRef(prev, k);
      if (atoms[k].stereo && hx > 0) atoms[k].stereo.refs.unshift(prev);
      else addStereoRef(k, prev);
    } else if (po || pendingDir) throw new Error('Uma ligação não pode aparecer antes do primeiro átomo.');
    po = 0;
    pendingDir = '';
    prev = k;
  };
  while (i < s.length) {
    const c = s[i];
    if (c === '(') {
      if (prev < 0 || po || pendingDir) throw new Error('Ramo inválido no SMILES.');
      if (stack.length >= MAX_SMILES_BRANCH_DEPTH)
        throw new Error('O aninhamento de ramos excede o limite do parser.');
      stack.push({ atom: prev, atomCount: atoms.length });
      i++;
    } else if (c === ')') {
      if (!stack.length) throw new Error('Há um ")" sem um "(" correspondente no SMILES.');
      if (po || pendingDir) throw new Error('O ramo termina com uma ligação incompleta.');
      const branch = stack.pop();
      if (atoms.length === branch.atomCount || prev === branch.atom) throw new Error('Ramo vazio no SMILES.');
      prev = branch.atom;
      i++;
    } else if (c === '.') {
      if (prev < 0 || po || pendingDir || stack.length)
        throw new Error('Separador de componentes em posição inválida.');
      prev = -1;
      i++;
    } else if (c === '/' || c === '\\') {
      if (prev < 0 || po || pendingDir) throw new Error('Marca de direção em posição inválida ou duplicada.');
      pendingDir = c;
      i++;
    } else if ('-=#:'.includes(c)) {
      if (prev < 0 || po || pendingDir)
        throw new Error('Operador de ligação em posição inválida ou duplicado.');
      po = { '-': 1, '=': 2, '#': 3, ':': 1.5 }[c];
      i++;
    } else if (/[0-9%]/.test(c)) {
      let num;
      if (c === '%') {
        num = s.slice(i + 1, i + 3);
        if (!/^\d{2}$/.test(num))
          throw new Error('Um rótulo de anel iniciado por "%" deve ter exatamente dois algarismos.');
        i += 3;
      } else {
        num = c;
        i++;
      }
      if (prev < 0) throw new Error('O rótulo de anel "' + num + '" aparece antes de qualquer átomo.');
      if (ring.has(num)) {
        const r = ring.get(num);
        if (r.o && po) throw new Error('Ordem de ligação de anel especificada duas vezes.');
        if (r.dir && pendingDir) throw new Error('Direção de ligação de anel especificada duas vezes.');
        const o = po || r.o || (atoms[prev].arom && atoms[r.a].arom ? 1.5 : 1),
          dir = r.dir || pendingDir,
          dirFrom = r.dir ? r.dirFrom : pendingDir ? prev : null;
        if (dir && o !== 1) throw new Error('As marcas "/" e "\\" só podem indicar ligações simples.');
        addParsedBond(r.a, prev, o, dir, dirFrom);
        if (r.stereoSlot >= 0) atoms[r.a].stereo.refs[r.stereoSlot] = prev;
        else addStereoRef(r.a, prev);
        addStereoRef(prev, r.a);
        ring.delete(num);
      } else {
        if (ring.size >= MAX_LAYOUT_ATOMS) throw new Error('Há rótulos de anel demais abertos no SMILES.');
        const stereoSlot = atoms[prev].stereo ? atoms[prev].stereo.refs.push(null) - 1 : -1;
        ring.set(num, { a: prev, o: po, dir: pendingDir, dirFrom: pendingDir ? prev : null, stereoSlot });
      }
      po = 0;
      pendingDir = '';
    } else if (c === '[') {
      const j = s.indexOf(']', i);
      if (j < 0) throw new Error('Colchete sem par');
      const m = /^(\d*)(\*|[A-Z][a-z]?|[a-z][a-z]?)(@{0,2})(?:H(\d*))?(?:(\++|-+)(\d*))?(?::(\d+))?$/.exec(
        s.slice(i + 1, j)
      );
      if (!m) throw new Error('Átomo inválido: ' + s.slice(i, j + 1));
      if (m[1]) throw new Error('Isótopos em SMILES não são suportados; remova o número isotópico.');
      if (m[7]) throw new Error('Mapeamento de átomos em SMILES (":n") não é suportado; remova o mapa.');
      const arom = /[a-z]/.test(m[2][0]);
      const el = m[2][0].toUpperCase() + m[2].slice(1);
      let q = 0;
      if (m[5]) {
        const sg = m[5][0] === '+' ? 1 : -1;
        q = m[6] ? sg * +m[6] : sg * m[5].length;
      }
      const hx = m[4] === undefined ? 0 : m[4] === '' ? 1 : +m[4];
      addA(el, q, arom, hx, m[3] === '@' ? 1 : m[3] === '@@' ? -1 : 0);
      i = j + 1;
    } else {
      const two = s.slice(i, i + 2);
      if (two === 'Cl' || two === 'Br') {
        addA(two, 0, false, null);
        i += 2;
      } else if ('BCNOPSFI'.includes(c)) {
        addA(c, 0, false, null);
        i++;
      } else if ('bcnops'.includes(c)) {
        addA(c.toUpperCase(), 0, true, null);
        i++;
      } else throw new Error('O caractere "' + c + '" não é um átomo ou operador SMILES reconhecido.');
    }
  }
  if (!atoms.length || prev < 0) throw new Error('O SMILES termina com um componente vazio.');
  if (ring.size)
    throw new Error(
      'Rótulo(s) de anel sem fechamento: ' +
        [...ring.keys()].join(', ') +
        '. Cada rótulo precisa aparecer em dois átomos.'
    );
  if (stack.length) throw new Error('Há um "(" sem um ")" correspondente no SMILES.');
  if (po) throw new Error('A estrutura termina com um operador de ligação incompleto.');
  if (pendingDir) throw new Error('Marca de direção sem ligação seguinte.');
  for (const a of atoms)
    if (a.stereo) {
      const refs = a.stereo.refs;
      if (
        refs.length !== 4 ||
        refs.filter(x => x === null).length > 1 ||
        new Set(refs.filter(x => x !== null)).size !== refs.filter(x => x !== null).length
      )
        throw new Error('A marca "@" ou "@@" exige quatro vizinhos distintos no centro tetraédrico.');
    }
  kekulize(atoms, bonds);
  validateBracketHydrogens(atoms, bonds);
  const graph = { atoms, bonds };
  normalizeNonStereogenicTetrahedralMarks(graph);
  return graph;
}
function kekulize(atoms, bonds) {
  const ab = bonds.filter(b => b.o === 1.5);
  if (!ab.length) return;
  const nb = atoms.map(() => []);
  for (const b of bonds) {
    nb[b.a].push(b);
    nb[b.b].push(b);
  }
  const need = atoms.map((a, i) => {
    if (!nb[i].some(b => b.o === 1.5)) return false;
    if (nb[i].some(b => b.o === 2 || b.o === 3)) return false;
    const deg = nb[i].length + (a.hx || 0);
    switch (a.el) {
      case 'C':
        if (a.q === 0) return true;
        if (Math.abs(a.q) !== 1 || deg < 2 || deg > 3)
          throw new Error('Estado de carga ou valência não suportado para carbono aromático.');
        return deg === 2;
      case 'N':
      case 'P':
        return a.q === 0 ? deg === 2 : a.q === 1 ? deg === 3 : false;
      case 'O':
      case 'S':
      case 'Se':
        return a.q === 1 && deg === 3;
      default:
        return false;
    }
  });
  const aromaticNeighbors = atoms.map(() => []);
  for (const b of ab)
    if (need[b.a] && need[b.b]) {
      aromaticNeighbors[b.a].push({ i: b.b, b });
      aromaticNeighbors[b.b].push({ i: b.a, b });
    }
  const components = [],
    seen = new Uint8Array(atoms.length);
  for (let start = 0; start < need.length; start++)
    if (need[start] && !seen[start]) {
      const component = [start];
      seen[start] = 1;
      for (let p = 0; p < component.length; p++)
        for (const e of aromaticNeighbors[component[p]])
          if (!seen[e.i]) {
            seen[e.i] = 1;
            component.push(e.i);
          }
      components.push(component);
    }
  const matchedBonds = new Set();
  let steps = 0;
  const MAX_KEKULE_SEARCH_STEPS = 100_000;
  for (const component of components) {
    if (component.length % 2)
      throw new Error('O sistema aromático não possui uma estrutura de Kekulé válida.');
    const matched = new Uint8Array(atoms.length),
      chosen = [];
    const solve = () => {
      if (++steps > MAX_KEKULE_SEARCH_STEPS)
        throw new Error('A busca por uma estrutura de Kekulé excedeu o limite de tentativas.');
      let u = -1,
        options = null;
      for (const i of component)
        if (!matched[i]) {
          const available = aromaticNeighbors[i].filter(e => !matched[e.i]);
          if (!available.length) return false;
          if (options === null || available.length < options.length) {
            u = i;
            options = available;
            if (options.length === 1) break;
          }
        }
      if (u < 0) return true;
      for (const e of options) {
        if (++steps > MAX_KEKULE_SEARCH_STEPS)
          throw new Error('A busca por uma estrutura de Kekulé excedeu o limite de tentativas.');
        matched[u] = matched[e.i] = 1;
        chosen.push(e.b);
        if (solve()) return true;
        chosen.pop();
        matched[u] = matched[e.i] = 0;
      }
      return false;
    };
    if (!solve()) throw new Error('O sistema aromático não possui uma estrutura de Kekulé válida.');
    for (const b of chosen) matchedBonds.add(b);
  }
  for (const b of ab) b.o = matchedBonds.has(b) ? 2 : 1;
}
function validateBracketHydrogens(atoms, bonds) {
  const bondSums = new Array(atoms.length).fill(0);
  for (const b of bonds) {
    bondSums[b.a] += b.o;
    bondSums[b.b] += b.o;
  }
  for (let i = 0; i < atoms.length; i++) {
    const a = atoms[i];
    if (!Number.isInteger(a.hx)) continue;
    if (a.el === 'H') {
      if (a.hx !== 0) throw new Error('Contagem de hidrogênios inválida em um átomo de hidrogênio.');
      continue;
    }
    const element = EL[a.el];
    if (!element) continue;
    if (element.metal) {
      if (a.hx !== 0) throw new Error('H explícitos em átomos metálicos não são suportados.');
      continue;
    }
    const q = a.q || 0,
      total = bondSums[i] + a.hx;
    const valences = (element.val || []).map(v =>
      a.el === 'C' || a.el === 'Si' ? v - Math.abs(q) : a.el === 'B' ? v - q : v + q
    );
    if (!valences.some(v => Math.abs(v - total) < 1e-6)) {
      const h = a.hx ? 'H' + a.hx : '';
      const charge = q ? (q > 0 ? '+' : '−') + (Math.abs(q) > 1 ? Math.abs(q) : '') : '';
      throw new Error(
        'O átomo [' + a.el + h + charge + '] exige uma valência ou estado radical não suportado pelo editor.'
      );
    }
  }
}
