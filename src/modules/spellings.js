// Grafias equivalentes: a mesma molécula pode ser desenhada com cargas separadas ou sem elas (nitro com
// N pentavalente, sulfóxido S⁺–O⁻), ou um sal, com uma ligação entre os íons. Aqui todas viram a forma que
// a nomenclatura usa, sem mexer no desenho do usuário.
import { EL } from './elements.js';

// Metais que só formam íons nos sais comuns, com a carga de cada um.
const IONIC_METALS = { Li: 1, Na: 1, K: 1, Rb: 1, Cs: 1, Mg: 2, Ca: 2, Sr: 2, Ba: 2 };
// Átomos que recebem a carga negativa quando a ligação com o metal se separa.
const ANION_CENTERS = new Set(['F', 'Cl', 'Br', 'I', 'O', 'S', 'Se', 'N']);
// Centros cuja ligação com O⁻ (ou S⁻, Se⁻) se escreve como dupla, sem cargas: P=O, S=O.
const NEUTRAL_OXIDES = new Set(['P', 'As', 'S', 'Se', 'Te']);

const other = (bond, atom) => (bond.a === atom ? bond.b : bond.a);
const explicit = atom => (Number.isInteger(atom.hx) ? atom.hx : 0);

/* Num N com cinco ligações, a que se escreve com uma ordem a menos e cargas separadas: C–N(=O)=O → C–N⁺(=O)–O⁻;
   C–N=N#N → C–N=N⁺=N⁻; R₃N=O → R₃N⁺–O⁻. undefined se não há. `last`: o átomo que só leva a carga negativa se
   nenhum outro puder. */
function chargedEndOfNitrogen(id, atoms, bonds, last = null) {
  const bondsOf = atom => bonds.filter(bond => bond.a === atom || bond.b === atom),
    own = bondsOf(id);
  if (own.reduce((sum, bond) => sum + bond.o, 0) + explicit(atoms.get(id)) !== 5) return undefined;
  const end = bond => atoms.get(other(bond, id));
  return (
    own
      // O⁻ só tem uma ligação; o N da ponta fica com uma ou duas.
      .filter(bond =>
        end(bond).el === 'N' ? bond.o > 1 : bond.o === 2 && ['O', 'S', 'Se'].includes(end(bond).el)
      )
      .filter(bond => !end(bond).q && !explicit(end(bond)) && bondsOf(other(bond, id)).length === 1)
      // No N=N#N, a carga fica no N da ponta; num nitro, em qualquer dos dois oxigênios.
      .sort(
        (a, b) =>
          (other(a, id) === last) - (other(b, id) === last) ||
          b.o - a.o ||
          EL[end(b).el].en - EL[end(a).el].en
      )[0]
  );
}

/* Passa os N com cinco ligações do desenho para a forma de cargas separadas, a que respeita o octeto. Muda o
   próprio `graph`, cujos átomos têm id, e devolve se mudou algo. Se a ligação N⁺–O⁻ de um nitro foi trocada
   por uma dupla, a carga negativa vai para o outro O (a outra forma de ressonância). */
export function separateNitrogenCharges(graph) {
  let atoms = null,
    changed = false;
  for (const nitrogen of graph.atoms) {
    if (nitrogen.el !== 'N' || (nitrogen.q && nitrogen.q !== 1)) continue;
    const own = graph.bonds.filter(bond => bond.a === nitrogen.id || bond.b === nitrogen.id);
    if (own.reduce((sum, bond) => sum + bond.o, 0) !== 5 - explicit(nitrogen)) continue;
    atoms ??= new Map(graph.atoms.map(atom => [atom.id, atom]));
    const charged = own
      .filter(bond => bond.o > 1)
      .map(bond => atoms.get(other(bond, nitrogen.id)))
      .find(atom => atom.q === -1);
    // Cargas que não são as desta grafia ficam como o usuário as deu.
    if (nitrogen.q === 1 && !charged && nitrogen.qManual) continue;
    const before = [nitrogen, charged].filter(Boolean).map(atom => [atom, atom.q]);
    for (const [atom] of before) atom.q = 0;
    const bond = chargedEndOfNitrogen(nitrogen.id, atoms, graph.bonds, charged?.id);
    if (!bond) {
      for (const [atom, q] of before) atom.q = q;
      continue;
    }
    bond.o--;
    const end = atoms.get(other(bond, nitrogen.id));
    if (charged) charged.qManual = false;
    // A carga do N é a que o editor deduz de quatro ligações: se o O sair, ela sai junto.
    Object.assign(nitrogen, { q: 1, qManual: false, qAuto: true });
    Object.assign(end, { q: -1, qManual: true, qAuto: false });
    changed = true;
  }
  return changed;
}

/* A estrutura com as grafias normalizadas. Devolve o próprio `graph` se nada muda; senão, uma cópia com os
   mesmos ids. */
export function normalizeSpellings(graph) {
  const idOf = (atom, i) => atom.id ?? i,
    atoms = new Map(graph.atoms.map((atom, i) => [idOf(atom, i), { ...atom }])),
    bonds = graph.bonds.map(bond => ({ ...bond })),
    changed = new Set();
  const bondsOf = id => bonds.filter(bond => bond.a === id || bond.b === id);
  const charge = (id, change) => {
    const atom = atoms.get(id);
    atom.q = (atom.q || 0) + change;
    changed.add(id);
  };

  for (const [id, atom] of atoms) {
    // [Na]Cl, [Na]OC: só se todas as ligações do metal forem com átomos que levam a carga.
    if (IONIC_METALS[atom.el] && !atom.q) {
      const own = bondsOf(id);
      if (
        own.length === IONIC_METALS[atom.el] &&
        !explicit(atom) &&
        own.every(bond => bond.o === 1 && ANION_CENTERS.has(atoms.get(other(bond, id)).el)) &&
        own.every(bond => !atoms.get(other(bond, id)).q)
      )
        for (const bond of own) {
          const anion = other(bond, id);
          // Os hidrogênios do ânion continuam os mesmos sem a ligação.
          bonds.splice(bonds.indexOf(bond), 1);
          charge(id, 1);
          charge(anion, -1);
        }
    }
    const terminal = atom.el === 'N' && !atom.q && chargedEndOfNitrogen(id, atoms, bonds);
    if (terminal) {
      terminal.o--;
      charge(id, 1);
      charge(other(terminal, id), -1);
    }
    // C=O sem hidrogênio nem outra ligação, o monóxido de carbono: ⁻C≡O⁺.
    const [carbonyl, ...others] = atom.el === 'C' && atom.hx === 0 && !atom.q ? bondsOf(id) : [];
    if (carbonyl?.o === 2 && !others.length) {
      const oxygen = other(carbonyl, id);
      if (atoms.get(oxygen).el === 'O' && !atoms.get(oxygen).q && bondsOf(oxygen).length === 1) {
        carbonyl.o = 3;
        charge(id, -1);
        charge(oxygen, 1);
      }
    }
    // C–S⁺(–O⁻)–C → C–S(=O)–C; R₃P⁺–O⁻ → R₃P=O. Um S⁺ ou P⁺ que não fecha a valência fica como está.
    while (NEUTRAL_OXIDES.has(atom.el) && atom.q > 0) {
      const oxide = bondsOf(id).find(bond => {
        const end = atoms.get(other(bond, id));
        return (
          bond.o === 1 &&
          end.q === -1 &&
          ['O', 'S', 'Se'].includes(end.el) &&
          bondsOf(other(bond, id)).length === 1
        );
      });
      if (!oxide) break;
      oxide.o = 2;
      delete oxide.dir;
      delete oxide.dirFrom;
      charge(id, -1);
      charge(other(oxide, id), 1);
    }
  }
  if (!changed.size) return graph;
  // O aviso de valência do editor era da grafia antiga.
  for (const id of changed) delete atoms.get(id)._valenceWarning;
  return { ...graph, atoms: [...atoms.values()], bonds };
}
