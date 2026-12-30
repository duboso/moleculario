// Sanduíches (ferroceno): um cátion metálico entre dois anéis que dividem uma carga negativa por todos os seus átomos, vistos
// quase de lado, com o metal no meio. O reconhecimento é pela estrutura, sem lista de compostos.
import { EL } from '../elements.js';
import { resonanceHybrid, sharedAnions } from '../resonance.js';
import { SANDWICH } from './parameters.js';

/* Os sanduíches entre os componentes, como { metal, ligands: [{ component, ring }, …] }, com índices de `components`. As
   cargas dos anéis anulam a do metal. */
export function findSandwiches({ atoms, bonds, components }) {
  const metals = components.flatMap((component, k) =>
    component.length === 1 && EL[atoms[component[0]].el].metal && atoms[component[0]].q > 0 ? [k] : []
  );
  if (!metals.length) return [];
  const groups = sharedAnions({ atoms, bonds }),
    charged = resonanceHybrid({ atoms: atoms.map((atom, id) => ({ ...atom, id })), bonds }).charges.filter(
      ({ kind, ring }) =>
        kind === 'negative' && ring && groups.some(group => ring.every(atom => group.includes(atom)))
    ),
    free = components.flatMap((atomsOf, component) => {
      const own = charged.filter(({ ring }) => atomsOf.includes(ring[0]));
      return own.length === 1 ? [{ component, ring: own[0].ring, charge: own[0].charge }] : [];
    });
  return metals.flatMap(metal => {
    const { q } = atoms[components[metal][0]];
    for (const [k, first] of free.entries()) {
      const second = free.findIndex((other, j) => j > k && first.charge + other.charge === -q);
      if (second < 0) continue;
      const ligands = [first, free[second]];
      free.splice(second, 1);
      free.splice(k, 1);
      return [{ metal, ligands }];
    }
    return [];
  });
}

const distance = (p, q) => Math.hypot(p.x - q.x, p.y - q.y);

/* Os ramos de um anel: { root, atoms }, com `root` null se o ramo se liga a mais de um átomo do anel. */
function branchesOf({ neighbors }, component, ring) {
  const seen = new Set(ring),
    branches = [];
  for (const start of component) {
    if (seen.has(start)) continue;
    const atoms = new Set([start]),
      roots = new Set();
    for (const i of atoms)
      for (const { to } of neighbors[i])
        if (ring.includes(to)) roots.add(to);
        else atoms.add(to);
    for (const i of atoms) seen.add(i);
    branches.push({ root: roots.size === 1 ? [...roots][0] : null, atoms: [...atoms] });
  }
  return branches;
}

/* O anel inclinado, com o centro na altura `level`, uma aresta na frente e o átomo `ring[turn]` ao lado dela, à direita. Um
   ramo mantém o seu desenho plano e sai do anel na direção que a ligação dele tem na perspectiva, encurtada por ela. */
function tilted(drawn, ring, branches, { level, turn, direction }) {
  const points = new Map(),
    step = (2 * Math.PI) / ring.length,
    radius = 0.5 / Math.sin(step / 2),
    // Um ponto do plano do anel: `x` para a direita e `front` para o leitor.
    seen = (x, front) => ({
      x,
      y: level + front * Math.sin(SANDWICH.tilt),
      z: front * Math.cos(SANDWICH.tilt)
    }),
    angleOf = k => Math.PI / 2 - step / 2 - direction * (k - turn) * step;
  ring.forEach((atom, k) => {
    points.set(atom, seen(radius * Math.cos(angleOf(k)), radius * Math.sin(angleOf(k))));
  });
  const center = { x: 0, y: 0 };
  for (const atom of ring) {
    center.x += drawn.get(atom).x / ring.length;
    center.y += drawn.get(atom).y / ring.length;
  }
  // O sentido em que o anel é percorrido no desenho plano: se for o oposto, os ramos são espelhados.
  const [a, b] = [drawn.get(ring[0]), drawn.get(ring[1])],
    winding = Math.sign((a.x - center.x) * (b.y - center.y) - (a.y - center.y) * (b.x - center.x)),
    mirror = winding === -direction ? 1 : -1;
  for (const { root, atoms } of branches) {
    const anchor = root ?? ring[0],
      from = drawn.get(anchor),
      flat = Math.atan2(from.y - center.y, from.x - center.x),
      outward = angleOf(ring.indexOf(anchor)),
      place = points.get(anchor),
      shortened =
        root === null
          ? 0
          : 1 -
            Math.max(
              SANDWICH.shortest,
              Math.hypot(Math.cos(outward), Math.sin(outward) * Math.sin(SANDWICH.tilt))
            ),
      out =
        root === null ? outward : Math.atan2(Math.sin(outward) * Math.sin(SANDWICH.tilt), Math.cos(outward));
    for (const atom of atoms) {
      const p = drawn.get(atom),
        dx = p.x - from.x,
        dy = p.y - from.y,
        // Ao longo da ligação e de lado.
        along = dx * Math.cos(flat) + dy * Math.sin(flat) - shortened,
        aside = mirror * (dy * Math.cos(flat) - dx * Math.sin(flat)),
        x = along * Math.cos(out) - aside * Math.sin(out),
        y = along * Math.sin(out) + aside * Math.cos(out);
      if (root === null) {
        const onPlane = seen(x, y);
        points.set(atom, { x: place.x + onPlane.x, y: place.y + onPlane.y - level, z: place.z + onPlane.z });
      } else points.set(atom, { x: place.x + x, y: place.y + y });
    }
  }
  return points;
}

/* O desenho de um sanduíche como um só componente: { component, points }. `drawings`: o desenho plano de cada componente. */
export function drawSandwich(molecule, drawings, { metal, ligands }) {
  const { atoms, components } = molecule,
    placed = new Map([[components[metal][0], { x: 0, y: 0, z: 0 }]]),
    // O maior anel fica em cima.
    ordered = [...ligands].sort((p, q) => components[q.component].length - components[p.component].length);
  ordered.forEach(({ component, ring }, k) => {
    const drawn = new Map(components[component].map((atom, i) => [atom, drawings[component].points[i]])),
      branches = branchesOf(molecule, components[component], ring),
      isMarked = atom => atoms[atom].q || branches.some(({ root }) => root === atom);
    let best = null;
    for (const direction of [1, -1])
      for (let turn = 0; turn < ring.length; turn++) {
        const points = tilted(drawn, ring, branches, {
          level: k ? SANDWICH.height : -SANDWICH.height,
          turn,
          direction
        });
        let cost = 0;
        // Os ramos e a carga ficam dos lados, de preferência à direita, e longe dos outros átomos.
        for (const atom of ring) {
          const { x } = points.get(atom);
          if (isMarked(atom)) cost += SANDWICH.sideways * (1 - Math.abs(x)) - SANDWICH.right * x;
        }
        const others = [...placed.values()];
        for (const { atoms: branch } of branches)
          for (const atom of branch)
            for (const other of [...others, ...ring.map(i => points.get(i))])
              cost += Math.max(0, SANDWICH.clearance - distance(points.get(atom), other)) ** 2;
        if (!best || cost < best.cost - 1e-6) best = { cost, points };
      }
    for (const [atom, point] of best.points) placed.set(atom, point);
  });
  return { component: [...placed.keys()], points: [...placed.values()] };
}
