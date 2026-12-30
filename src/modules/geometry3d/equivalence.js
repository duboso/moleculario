// Ligações e ângulos equivalentes por ressonância: onde uma carga ou um elétron desemparelhado se espalha (carboxilato,
// alila, guanidínio, ciclopentadienila), as posições que só diferem pela forma desenhada têm a mesma medida.
import { resonanceHybrid } from '../resonance.js';

// Classe de cada átomo pela vizinhança, sem olhar cargas nem ordens de ligação: começa pelo elemento e, a cada rodada, junta
// as classes dos vizinhos, até o número de classes parar de crescer.
function neighborhoodClasses({ el, nb }) {
  let classes = el,
    count = new Set(el).size;
  for (;;) {
    const numbers = new Map(),
      next = classes.map((own, i) => {
        const signature = `${own}|${nb[i].map(({ n }) => classes[n]).sort()}`;
        if (!numbers.has(signature)) numbers.set(signature, numbers.size);
        return numbers.get(signature);
      });
    if (numbers.size === count) return next;
    classes = next;
    count = numbers.size;
  }
}

/* As equivalências da estrutura:
     bondClass(a, b)       a classe da ligação, ou null se a ressonância não a iguala a outra;
     angleClass(c, a, b)   a do ângulo entre os vizinhos a e b do centro c, do mesmo modo;
     aromaticRings         os anéis só de carbono com a carga ou o elétron espalhado e 4n + 2 elétrons π. */
export function resonanceEquivalence(structure) {
  const { n0, el, formalQ, hc, bonds, nb } = structure,
    heavy = bonds.map((bond, id) => ({ ...bond, id })).filter(({ a, b }) => a < n0 && b < n0),
    hybrid = resonanceHybrid({
      atoms: Array.from({ length: n0 }, (_, id) => ({ id, el: el[id], q: formalQ[id], hx: hc[id] })),
      bonds: heavy
    }),
    systemAt = new Map();
  hybrid.systems.forEach((system, k) => {
    const ends = new Set(system.flatMap(id => [bonds[id].a, bonds[id].b]));
    if (hybrid.charges.some(({ carriers }) => carriers.some(atom => ends.has(atom))))
      for (const id of system) {
        const { a, b } = bonds[id];
        systemAt.set(`${a}:${b}`, k);
        systemAt.set(`${b}:${a}`, k);
      }
  });
  const classes = systemAt.size ? neighborhoodClasses(structure) : [],
    pair = (a, b) => [classes[a], classes[b]].sort((x, y) => x - y).join('-'),
    aromaticRings = hybrid.charges
      .filter(({ ring, charge, kind }) => {
        if (!ring || ring.some(i => el[i] !== 'C')) return false;
        return (ring.length - (kind === 'radical' ? 0 : charge)) % 4 === 2;
      })
      .map(({ ring }) => ring);
  return {
    aromaticRings,
    bondClass(a, b) {
      const system = systemAt.get(`${a}:${b}`);
      return system === undefined ? null : `${system}:${pair(a, b)}`;
    },
    angleClass(c, a, b) {
      return nb[c].some(({ n }) => systemAt.has(`${c}:${n}`)) ? pair(a, b) : null;
    }
  };
}
