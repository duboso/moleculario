// Numeração dos átomos pela estrutura. Nos sistemas de anéis com pontes há muitos desenhos de energia parecida, e a escolha
// entre eles dependeria da ordem em que os átomos foram criados; com esta numeração, a mesma molécula tem sempre o mesmo
// desenho, venha de uma busca ou do editor.
import { refinedLabels } from '../graph.js';

/* Se há anéis com três ou mais átomos em comum ou um sistema em que todo átomo tem três ou mais ligações de anel (cubano,
   prismano). */
export function hasBridges({ cycles, neighbors }) {
  const sets = cycles.map(cycle => new Set(cycle));
  if (sets.some((set, k) => cycles.slice(k + 1).some(other => other.filter(i => set.has(i)).length >= 3)))
    return true;
  const joined = new Set(
    cycles.flatMap(cycle =>
      cycle.map((i, k) => [i, cycle[(k + 1) % cycle.length]].sort((a, b) => a - b).join())
    )
  );
  const ringNeighbors = i =>
    neighbors[i].filter(({ to }) => joined.has([i, to].sort((a, b) => a - b).join()));
  return cycles.some(cycle => {
    const reached = new Set([cycle[0]]);
    for (const i of reached) {
      const around = ringNeighbors(i);
      if (around.length < 3) return false;
      for (const { to } of around) reached.add(to);
    }
    return true;
  });
}

/* Os índices dos átomos na nova ordem. Enquanto há átomos equivalentes, um deles é separado dos outros. */
export function structuralOrder({ atoms, neighbors }) {
  const linked = neighbors.map(list => list.map(({ to, o }) => [to, o])),
    // Posições na ordem dos textos, com o mesmo número de algarismos.
    place = k => String(k).padStart(4, '0'),
    ranked = labels => {
      const places = new Map([...new Set(labels)].sort().map((label, k) => [label, place(k)]));
      return labels.map(label => places.get(label));
    },
    classes = labels => new Set(labels).size;
  let labels = ranked(atoms.map(({ el, q, stereo }) => [el, q || 0, stereo ? 1 : 0].join()));
  for (;;) {
    const refined = ranked(refinedLabels(labels, linked));
    if (classes(refined) > classes(labels)) {
      labels = refined;
      continue;
    }
    const tied = [...labels].sort().find((label, k, sorted) => label === sorted[k + 1]);
    if (tied === undefined) break;
    const chosen = labels.indexOf(tied);
    labels = ranked(labels.map((label, k) => label + (k === chosen ? '-' : '.')));
  }
  const positions = new Map(labels.map((label, i) => [label, i]));
  return atoms.map((_, k) => positions.get(place(k)));
}

/* O grafo com os átomos na ordem `order`, com as ligações também ordenadas. */
export function renumbered(atoms, bonds, order) {
  const index = new Map(order.map((i, k) => [i, k])),
    to = i => (i === null ? null : index.get(i));
  return {
    atoms: order.map(i => {
      const { stereo } = atoms[i];
      return stereo ? { ...atoms[i], stereo: { ...stereo, refs: stereo.refs.map(to) } } : atoms[i];
    }),
    bonds: bonds
      .map(bond => {
        const renamed = { ...bond, a: to(bond.a), b: to(bond.b) };
        if (bond.dirFrom !== undefined) renamed.dirFrom = to(bond.dirFrom);
        // Uma ligação com direção mantém o seu sentido.
        return bond.dir || renamed.a < renamed.b ? renamed : { ...renamed, a: renamed.b, b: renamed.a };
      })
      .sort((p, q) => Math.min(p.a, p.b) - Math.min(q.a, q.b) || Math.max(p.a, p.b) - Math.max(q.a, q.b))
  };
}
