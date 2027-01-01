// Busca por fórmula: lê uma fórmula digitada e diz que compostos conhecidos a têm. A comparação é pela contagem de átomos e
// pela carga, e não pela ordem dos símbolos: CH3COOH e C2H4O2 são a mesma. As contagens vêm das estruturas da biblioteca e
// dos nomes que o app lê.
import { hydrogensOf } from './chemistry.js';
import { EL } from './elements.js';
import { molecularFormula } from './formula.js';
import {
  FORMULA_ANIONS,
  FORMULA_CATIONS,
  FORMULA_NAMES,
  LIB,
  LIB_ALIASES,
  SUGGESTED_NAMES
} from './library.js';
import { parseSMILES } from './smiles.js';

const DIGITS = { '₀₁₂₃₄₅₆₇₈₉': '0123456789', '⁰¹²³⁴⁵⁶⁷⁸⁹': '0123456789' },
  MAX_COUNT = 999;
const plain = (text, digits) =>
  [...text].map(c => (digits.includes(c) ? DIGITS[digits][digits.indexOf(c)] : c)).join('');

/* Conta os átomos de um texto sem carga, ou null se ele não é uma fórmula. */
function countAtoms(text) {
  const total = {};
  // As partes de um hidrato ou aduto: CuSO4·5H2O.
  for (const part of text.split(/[·•.*]/)) {
    const [, times, body] = /^(\d*)(.*)$/.exec(part),
      stack = [{}];
    if (!body) return null;
    let i = 0;
    while (i < body.length) {
      const [token, open, close, symbol, digits] = /^(?:([([])|([)\]])|([A-Z][a-z]?))?(\d*)/.exec(
          body.slice(i)
        ),
        n = digits ? Number(digits) : 1;
      if (!token || n < 1 || n > MAX_COUNT) return null;
      if (open) {
        if (digits) return null;
        stack.push({});
      } else if (close) {
        const inner = stack.pop();
        if (!stack.length || !Object.keys(inner).length) return null;
        for (const el in inner) stack.at(-1)[el] = (stack.at(-1)[el] || 0) + inner[el] * n;
      } else if (symbol) {
        // "Co" é cobalto; "Ch" não é um elemento, e a letra minúscula não cabe em nenhum.
        if (!EL[symbol]?.z) return null;
        stack.at(-1)[symbol] = (stack.at(-1)[symbol] || 0) + n;
      } else return null;
      i += token.length;
    }
    if (stack.length > 1) return null;
    for (const el in stack[0]) total[el] = (total[el] || 0) + stack[0][el] * (times ? Number(times) : 1);
  }
  return total;
}
const keyOf = (counts, charge) =>
  Object.keys(counts)
    .sort()
    .map(el => el + counts[el])
    .join('') +
  ':' +
  charge;

/* As leituras possíveis de uma fórmula, como chaves de composição, ou null se o texto não é uma fórmula com dois átomos ou
   mais. A carga vem no fim: NH4+, SO4^2-, SO₄²⁻. Em SO42-, o 2 pode ser da carga ou do oxigênio. */
export function readFormula(text) {
  const [subscripts, superscripts] = Object.keys(DIGITS),
    typed = plain(text.trim(), subscripts).replace(/[−⁻]/g, '-').replace(/⁺/g, '+'),
    [, body, mark, charge, sign] = /^(.*?)(\^?)([⁰¹²³⁴⁵⁶⁷⁸⁹]*)([+-]?)$/.exec(typed),
    readings = [];
  const add = (atoms, q) => {
    const counts = countAtoms(atoms);
    if (counts && Object.values(counts).reduce((sum, n) => sum + n, 0) > 1) readings.push(keyOf(counts, q));
  };
  if (!sign) {
    if (!mark && !charge) add(body, 0);
  } else {
    const unit = sign === '+' ? 1 : -1;
    if (charge) add(body, unit * Number(plain(charge, superscripts)));
    else if (body.includes('^')) {
      const [atoms, value] = body.split('^');
      if (/^\d*$/.test(value)) add(atoms, unit * Number(value || 1));
    } else {
      add(body, unit);
      const last = /^(.*\D\d*)(\d)$/.exec(body);
      if (last) add(last[1], unit * Number(last[2]));
    }
  }
  return readings.length ? readings : null;
}

/* A composição de um grafo e a sua fórmula como o app a escreve, sem a carga. */
function describe({ atoms, bonds }) {
  const sums = atoms.map(() => 0);
  for (const { a, b, o } of bonds) {
    sums[a] += o;
    sums[b] += o;
  }
  const counted = atoms.map((atom, i) => ({
      id: i,
      el: atom.el,
      q: atom.q || 0,
      _h: hydrogensOf(atom, sums[i])
    })),
    { terms, charge } = molecularFormula(counted, bonds),
    counts = {};
  for (const { el, _h } of counted) {
    counts[el] = (counts[el] || 0) + 1;
    if (_h) counts.H = (counts.H || 0) + _h;
  }
  const write = parts =>
    parts
      .map(([unit, n]) => (Array.isArray(unit) ? '(' + write(unit) + ')' : unit) + (n > 1 ? n : ''))
      .join('');
  return {
    key: keyOf(counts, charge),
    text: charge ? null : terms.map(({ count, parts }) => (count > 1 ? count : '') + write(parts)).join('·'),
    // Duas entradas da mesma estrutura são o mesmo composto.
    structure: bonds
      .map(({ a, b, o }) => [atoms[a].el + sums[a], atoms[b].el + sums[b]].sort().join(o))
      .sort()
      .join()
  };
}

/* `readName` lê um nome e devolve o grafo, ou lança um erro. O índice é montado na primeira busca. */
export function createFormulaIndex(readName) {
  let byKey = null;
  function build() {
    byKey = new Map();
    const names = new Set(),
      add = (name, read) => {
        if (names.has(name)) return;
        names.add(name);
        try {
          const graph = read();
          if (!graph) return;
          const { key, text, structure } = describe(graph),
            list = byKey.get(key) ?? byKey.set(key, []).get(key);
          list.push({ name, text, structure });
        } catch {
          // Um nome que o leitor recusa não entra.
        }
      };
    for (const [[name], smiles] of LIB) add(name, () => parseSMILES(smiles, () => {}));
    for (const name of [...SUGGESTED_NAMES, ...FORMULA_NAMES]) add(name, () => readName(name));
    for (const [anion, charge] of FORMULA_ANIONS) {
      add(anion, () => readName(anion));
      for (const [cation, q] of FORMULA_CATIONS) {
        const single = anion + ' de ' + cation,
          // Mais de um hidrogenofosfato: bis(di-hidrogenofosfato) de cálcio.
          name =
            /^di-/.test(anion) && q > charge
              ? ['', '', 'bis', 'tris'][q] + '(' + anion + ') de ' + cation
              : single;
        add(name, () => readName(name));
      }
    }
    // O nome de uso, se houver: frutose, e não β-D-fructopiranose.
    for (const [names, iupac] of LIB_ALIASES)
      add(names.find(name => !/^[αβ]-/.test(name)) ?? names[0], () => readName(iupac));
  }
  /* Os compostos de uma fórmula: `names`, os nomes, sem repetir um composto; `written`, os dos que o app escreve
     exatamente como o texto. */
  return function compoundsOf(text) {
    const readings = readFormula(text);
    if (!readings) return { names: [], written: [] };
    if (!byKey) build();
    const seen = new Set(),
      found = readings
        .flatMap(key => byKey.get(key) ?? [])
        .filter(({ structure }) => !seen.has(structure) && seen.add(structure));
    // Um hidrato: o composto da primeira parte, com a água.
    const hydrate = /^(.+)[·•.*](\d*)H[2₂]O$/.exec(plain(text.trim(), Object.keys(DIGITS)[0]));
    if (!found.length && hydrate) {
      const base = compoundsOf(hydrate[1]);
      return { names: base.names.map(name => name + '—água (1/' + (hydrate[2] || 1) + ')'), written: [] };
    }
    return {
      names: found.map(({ name }) => name),
      written: found.filter(entry => entry.text === text).map(({ name }) => name)
    };
  };
}
