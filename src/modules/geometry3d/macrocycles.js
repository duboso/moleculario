// Anéis grandes aromáticos, como o da porfina e o do [18]anuleno: planos, com os elétrons π espalhados por todo o anel.
import { EL } from '../elements.js';
import { findRings } from '../graph.js';
import { MACROCYCLE } from './parameters.js';
import { piBondOrders } from './pi-orders.js';

const bondsOf = ring => ring.map((atom, k) => [atom, ring[(k + 1) % ring.length]]);

// Quantos elétrons π cada átomo de `atoms` dá: 1 com uma ligação dupla em `bonds`, 2 num N só de ligações simples. null se
// algum não participa da conjugação.
function piElectrons({ el, nb }, key, atoms, bonds) {
  const electrons = new Map();
  for (const atom of atoms) {
    const isDouble = nb[atom].some(e => e.o === 2 && bonds.has(key(atom, e.n)));
    if (!isDouble && (el[atom] !== 'N' || nb[atom].some(e => e.o > 1))) return null;
    electrons.set(atom, isDouble ? 1 : 2);
  }
  return electrons;
}

/* Como o anel grande passa por cada átomo, visto de dentro dele: 'around', por três átomos de um anel pequeno, que fica do
   lado de fora (o N da porfina); 'beside', pela ponta desse anel; nos outros, 'convex' ou 'reflex', como no desenho. */
function cornersOf({ A }, ring, planar) {
  const n = ring.length,
    point = k => A[ring[(k + n) % n]],
    turn = k => {
      const [p, c, q] = [point(k - 1), point(k), point(k + 1)];
      return (c.x - p.x) * (q.y - c.y) - (c.y - p.y) * (q.x - c.x);
    },
    area = ring.reduce((sum, _, k) => sum + point(k).x * point(k + 1).y - point(k + 1).x * point(k).y, 0);
  return ring.map((atom, k) => {
    const ends = [ring[(k + n - 1) % n], ring[(k + 1) % n]],
      shared = Math.max(
        0,
        ...planar.filter(r => r.includes(atom)).map(r => ends.filter(end => r.includes(end)).length)
      );
    if (shared) return shared === 2 ? 'around' : 'beside';
    return turn(k) * area < 0 ? 'reflex' : 'convex';
  });
}

/* Os anéis grandes aromáticos da estrutura, { ring, corners }: só de C e N sp², com 4n + 2 elétrons π e ângulos que fecham no
   plano. Um que passa por três ou mais átomos de um benzeno (ciclofanos) não é aromático inteiro. Os metais do centro não
   contam como parte do anel. `planar`: os anéis planos pequenos, e `planarBonds`, as suas ligações. */
export function aromaticMacrocycles(structure, key, planar, planarBonds) {
  const { n0, bonds, el, hyb } = structure,
    joins = i => i < n0 && hyb[i] === 2 && !EL[el[i]]?.metal,
    edges = bonds.filter(({ a, b }) => joins(a) && joins(b)).map(({ a, b }) => [a, b]);
  if (edges.length < MACROCYCLE.shortest) return [];
  return findRings(n0, edges, MACROCYCLE.longest)
    .filter(ring => ring.length >= MACROCYCLE.shortest && ring.every(i => el[i] === 'C' || el[i] === 'N'))
    .map(ring => ({ ring, corners: cornersOf(structure, ring, planar) }))
    .filter(({ ring, corners }) => {
      if (planar.some(r => r.length > 5 && r.filter(i => ring.includes(i)).length > 2)) return false;
      const own = new Set([...planarBonds, ...bondsOf(ring).map(([a, b]) => key(a, b))]),
        electrons = piElectrons(structure, key, ring, own);
      if (!electrons || [...electrons.values()].reduce((s, v) => s + v, 0) % 4 !== 2) return false;
      const sum = corners.reduce((total, corner) => total + MACROCYCLE.corner[corner], 0);
      return Math.abs(sum - 180 * (ring.length - 2)) <= MACROCYCLE.closure;
    });
}

// A ordem π das ligações de cada anel grande e dos anéis planos ligados a ele: Map chave → { order }.
export function macrocycleOrders(structure, key, planar, macrocycles) {
  const { el, nb } = structure,
    orders = new Map();
  for (const { ring } of macrocycles) {
    const group = [ring];
    let electrons = null;
    for (const member of group)
      for (const other of planar) {
        if (group.includes(other) || other.some(i => el[i] !== 'C' && el[i] !== 'N')) continue;
        if (other.filter(i => member.includes(i)).length < 2) continue;
        const own = new Set([...group, other].flatMap(bondsOf).map(([a, b]) => key(a, b)));
        if (piElectrons(structure, key, other, own)) group.push(other);
      }
    const bonds = new Map(group.flatMap(bondsOf).map(([a, b]) => [key(a, b), [a, b]]));
    electrons = piElectrons(structure, key, new Set(group.flat()), new Set(bonds.keys()));
    if (!electrons) continue;
    const isBound = i => nb[i].some(({ n }) => EL[el[n]]?.metal);
    const values = piBondOrders([...bonds.values()], el, { electrons, isBound });
    [...bonds.keys()].forEach((bond, k) => orders.set(bond, values[k]));
  }
  return orders;
}
