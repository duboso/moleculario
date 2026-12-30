// O que numa estrutura do editor pode pedir um desenho com profundidade. É só uma triagem barata, feita a cada edição: quem
// decide é o layout, que põe em perspectiva apenas os sistemas que não cabem bem no plano.
import { EL } from '../modules/elements.js';

const inOrder = ids => [...ids].sort((a, b) => a - b);

/* As causas, um Map de uma chave para os átomos (ids): dois anéis com dois ou mais átomos em comum; e um íon metálico solto com
   um anel de carga negativa, que podem formar um sanduíche. A chave muda se a causa muda. */
export function depthCauses({ mol, amap, adj, rings }) {
  const causes = new Map(),
    keys = rings.map(ring => inOrder(ring).join());
  rings.forEach((ring, k) => {
    const members = new Set(ring);
    for (let other = k + 1; other < rings.length; other++)
      if (rings[other].filter(id => members.has(id)).length > 1)
        causes.set([keys[k], keys[other]].sort().join('|'), [...new Set([...ring, ...rings[other]])]);
  });
  for (const { id, el, q } of mol.atoms) {
    if (!EL[el].metal || q <= 0 || adj.get(id).length) continue;
    rings.forEach((ring, k) => {
      if (ring.some(member => amap.get(member).q < 0)) causes.set(`${id}:${q}|${keys[k]}`, [id, ...ring]);
    });
  }
  return causes;
}

/* A parte do desenho em que estão os átomos `ids`: os ligados a eles e, com um deles numa causa, também os outros dela. */
export function partOf({ adj }, causes, ids) {
  const part = new Set(ids);
  for (const id of part) {
    for (const { n } of adj.get(id)) part.add(n);
    for (const members of causes.values())
      if (members.includes(id)) members.forEach(member => part.add(member));
  }
  return part;
}
