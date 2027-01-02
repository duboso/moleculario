// Leitura de SMILES, com toda a sintaxe do OpenSMILES: átomos do subconjunto orgânico e entre colchetes
// (isótopo, carga, hidrogênios, quiralidade), ligações, ramos, rótulos de anel (%nn e %(nnn)),
// componentes separados por "." e marcas de direção / e \ das ligações duplas. Os anéis aromáticos são
// convertidos numa estrutura de Kekulé. O que o app lê mas não mostra (mapas de átomos, quiralidade que
// não é a tetraédrica) vai para `notices`, avisos para o usuário. Toda entrada inválida dá um erro com uma
// mensagem para o usuário.
import {
  MAX_BONDS,
  MAX_CHARGE,
  MAX_LAYOUT_ATOMS,
  MAX_SEARCH_CHARS,
  MAX_SMILES_BRANCH_DEPTH
} from './constants.js';
import { EL } from './elements.js';
import { PYRAMIDAL_STEREO, lonePairCount, nonbondingElectrons } from './chemistry.js';
import { isBridgeheadCenter } from './fixed-nitrogen.js';

// Formas de quiralidade do OpenSMILES e quantas configurações cada uma tem.
const CHIRAL_CLASSES = { TH: 2, AL: 2, SP: 3, TB: 20, OH: 30 };
const AROMATIC_ELEMENTS = new Set(['B', 'C', 'N', 'O', 'P', 'S', 'As', 'Se', 'Te']);
// Entre colchetes: isótopo, símbolo, quiralidade, hidrogênios, carga e mapa.
const BRACKET_ATOM =
  /^(\d*)(\*|R\d?(?![a-z])|[A-Z][a-z]?|[a-z][a-z]?)(@@|@(?:(TH|AL|SP|TB|OH)(\d+))?)?(?:H(\d*))?(?:(\++|-+)(\d*))?(?::(\d+))?$/;
const NOTICES = {
  map: 'Os mapas de átomos do SMILES foram ignorados.',
  shape: 'A marca de quiralidade não tetraédrica do SMILES foi ignorada: o editor não tem como mostrá-la.',
  pyramid:
    'A marca de quiralidade num centro com hidrogênio e par de elétrons, ou que se inverte, foi ignorada.'
};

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
    bondPairs = new Set(),
    notices = new Set();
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
    if (![1, 1.5, 2, 3, 4].includes(o)) throw new Error('Ordem de ligação inválida no SMILES.');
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
  const addA = (el, q, arom, hx, stereo = 0, isotope = 0) => {
    if (!EL[el]) throw new Error('Elemento não suportado: ' + el);
    if (atoms.length >= MAX_LAYOUT_ATOMS)
      throw new Error('A estrutura está limitada a ' + MAX_LAYOUT_ATOMS + ' átomos.');
    atoms.push({ el, q, arom, hx, stereo: stereo ? { parity: stereo, refs: hx > 0 ? [null] : [] } : null });
    if (isotope) atoms.at(-1).isotope = isotope;
    if (stereo) atoms.at(-1).stereo.first = prev < 0;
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
      if (prev < 0) throw new Error('Separador de componentes em posição inválida.');
      if (atoms.length === branch.atomCount || prev === branch.atom) throw new Error('Ramo vazio no SMILES.');
      prev = branch.atom;
      i++;
    } else if (c === '.') {
      if (prev < 0 || po || pendingDir) throw new Error('Separador de componentes em posição inválida.');
      prev = -1;
      i++;
    } else if (c === '/' || c === '\\') {
      if (prev < 0 || po || pendingDir) throw new Error('Marca de direção em posição inválida ou duplicada.');
      pendingDir = c;
      i++;
    } else if ('-=#$:'.includes(c)) {
      if (prev < 0 || po || pendingDir)
        throw new Error('Operador de ligação em posição inválida ou duplicado.');
      po = { '-': 1, '=': 2, '#': 3, $: 4, ':': 1.5 }[c];
      i++;
    } else if (/[0-9%]/.test(c)) {
      let num;
      if (c === '%') {
        const label = /^%(?:(\d{2})|\((\d{1,5})\))/.exec(s.slice(i, i + 9));
        if (!label)
          throw new Error(
            'Um rótulo de anel iniciado por "%" deve ter dois algarismos, ou mais entre parênteses.'
          );
        num = String(Number(label[1] ?? label[2]));
        i += label[0].length;
      } else {
        num = c;
        i++;
      }
      if (prev < 0) throw new Error('O rótulo de anel "' + num + '" aparece antes de qualquer átomo.');
      if (ring.has(num)) {
        const r = ring.get(num);
        if (r.o && po && r.o !== po) throw new Error('Ordem de ligação de anel especificada duas vezes.');
        // Marcada nas duas pontas, a mesma ligação tem sentidos opostos: "/" numa é "\\" na outra.
        if (r.dir && r.dir === pendingDir)
          throw new Error('As duas marcas de direção de uma ligação de anel se contradizem.');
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
      const m = BRACKET_ATOM.exec(s.slice(i + 1, j)),
        invalid = () => new Error('Átomo inválido: ' + s.slice(i, j + 1));
      if (!m) throw invalid();
      const [, isotope, symbol, mark, shape, shapeNumber, hydrogens, sign, amount, map] = m,
        arom = /[a-z]/.test(symbol[0]),
        el = symbol[0].toUpperCase() + symbol.slice(1),
        q = sign ? (sign[0] === '+' ? 1 : -1) * (amount ? Number(amount) : sign.length) : 0,
        hx = hydrogens === undefined ? 0 : hydrogens === '' ? 1 : Number(hydrogens);
      if ((arom && EL[el] && !AROMATIC_ELEMENTS.has(el)) || (amount && sign.length > 1)) throw invalid();
      if (shape && !(shapeNumber >= 1 && shapeNumber <= CHIRAL_CLASSES[shape])) throw invalid();
      if (isotope && !(isotope >= 1 && isotope <= 999))
        throw new Error('Número de massa inválido: ' + isotope);
      if (Math.abs(q) > MAX_CHARGE) throw new Error('Carga inválida: ' + s.slice(i, j + 1));
      // [*:1] e [*] são as escritas de R1 e R que outros programas leem.
      const group = el === '*' && !isotope ? 'R' + (map ? Number(map) : '') : '';
      if (map && !EL[group]) notices.add(NOTICES.map);
      const tetrahedral = mark && (!shape || shape === 'TH');
      if (mark && !tetrahedral) notices.add(NOTICES.shape);
      addA(
        EL[group] ? group : el,
        q,
        arom,
        hx,
        tetrahedral ? (mark === '@' || shapeNumber === '1' ? 1 : -1) : 0,
        Number(isotope)
      );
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
      } else if (c === '*') {
        addA('R', 0, false, null);
        i++;
      } else throw new Error('O caractere "' + c + '" não é um átomo ou operador SMILES reconhecido.');
    }
  }
  if (!atoms.length || prev < 0) throw new Error('O SMILES termina com um componente vazio.');
  if (ring.size)
    throw new Error(
      (ring.size === 1 ? 'Anel sem fechamento: ' : 'Anéis sem fechamento: ') +
        [...ring.keys()].join(', ') +
        '. Cada número de anel precisa aparecer em dois átomos.'
    );
  if (stack.length) throw new Error('Há um "(" sem um ")" correspondente no SMILES.');
  if (po) throw new Error('A estrutura termina com um operador de ligação incompleto.');
  if (pendingDir) throw new Error('Marca de direção sem ligação seguinte.');
  kekulize(atoms, bonds);
  validateBracketHydrogens(atoms, bonds);
  completeStereoRefs(atoms, bonds, notices);
  const graph = { atoms, bonds };
  normalizeNonStereogenicTetrahedralMarks(graph);
  if (notices.size) graph.notices = [...notices];
  return graph;
}
const neighborsIn = bonds => atom => bonds.flatMap(({ a, b }) => (a === atom ? [b] : b === atom ? [a] : []));
/* Confere os quatro ligantes de cada centro marcado. O par livre de um centro piramidal (sulfóxidos,
   fosfanos) ocupa, na ordem dos ligantes, o lugar que um hidrogênio teria: depois do átomo anterior. */
function completeStereoRefs(atoms, bonds, notices) {
  atoms.forEach((atom, i) => {
    if (!atom.stereo) return;
    const { refs, first } = atom.stereo;
    delete atom.stereo.first;
    const own = bonds.filter(b => b.a === i || b.b === i),
      sum = own.reduce((total, b) => total + b.o, 0);
    if (refs.length === 3 && lonePairCount(atom.el, atom.q, sum, atom.hx || 0) === 1) {
      const fixed =
        PYRAMIDAL_STEREO.has(atom.el) || (atom.el === 'N' && isBridgeheadCenter(i, neighborsIn(bonds)));
      if (!fixed || refs.includes(null)) {
        notices.add(NOTICES.pyramid);
        atom.stereo = null;
        return;
      }
      refs.splice(first ? 0 : 1, 0, null);
    }
    // "@" sem a forma, num centro que não é tetraédrico, vale por @AL1 (duas duplas), @TB1 ou @OH1 (5 ou 6 ligantes).
    const allenic = refs.length === 2 && own.length === 2 && own.every(b => b.o === 2);
    if (allenic || refs.length === 5 || refs.length === 6) {
      notices.add(NOTICES.shape);
      atom.stereo = null;
      return;
    }
    const drawn = refs.filter(ref => ref !== null);
    if (refs.length !== 4 || drawn.length < 3 || new Set(drawn).size !== drawn.length)
      throw new Error(
        'A marca "@" ou "@@" exige quatro ligantes distintos, contando um hidrogênio ou, em S, P e análogos, um par de elétrons.'
      );
  });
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
      case 'As':
        return a.q === 0 ? deg === 2 : a.q === 1 ? deg === 3 : false;
      case 'O':
      case 'S':
      case 'Se':
      case 'Te':
        // A cation of three bonds: pyrylium with two neighbors, S-methylthiophenium with three.
        return a.q === 1 && deg === 2;
      case 'B':
        return a.q === 0 && deg === 2;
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
/* Um átomo sem pares livres que recebeu um hídron, como o do metânio, [CH5+] (P-73.1.1.2): tem uma ligação a
   mais do que os elétrons permitem, porque um par é dividido por três átomos. N, O e F ficam de fora: já com a
   valência usual têm pares livres, que é onde o hídron entra. */
const isHydronAdduct = ({ el, q }, bonds) =>
  q === 1 && !['N', 'O', 'F'].includes(el) && nonbondingElectrons(el, 0, bonds - 1) === 0;
/* Os hidrogênios entre colchetes valem como estão, inclusive num radical ou num λ não padrão. Só é recusado
   o átomo com mais ligações do que os seus elétrons permitem. */
function validateBracketHydrogens(atoms, bonds) {
  const bondSums = new Array(atoms.length).fill(0);
  for (const b of bonds) {
    bondSums[b.a] += b.o;
    bondSums[b.b] += b.o;
  }
  atoms.forEach((a, i) => {
    if (!Number.isInteger(a.hx)) return;
    if (a.el === 'H') {
      if (a.hx !== 0) throw new Error('Contagem de hidrogênios inválida em um átomo de hidrogênio.');
      return;
    }
    if (EL[a.el].metal || !((nonbondingElectrons(a.el, a.q, bondSums[i] + a.hx) ?? 0) < 0)) return;
    if (isHydronAdduct(a, bondSums[i] + a.hx)) return;
    const h = a.hx ? 'H' + (a.hx > 1 ? a.hx : '') : '',
      charge = a.q ? (Math.abs(a.q) > 1 ? Math.abs(a.q) : '') + (a.q > 0 ? '+' : '−') : '';
    throw new Error('O átomo [' + a.el + h + charge + '] tem mais ligações do que a sua valência permite.');
  });
}
