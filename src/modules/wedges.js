// Cunhas do desenho 2D: a que ligação de cada centro quiral dar uma cunha, cheia ou tracejada, para que
// o desenho mostre a configuração do centro.
import { cross3, dot3, sub3 } from './math3d.js';

/* Map id da ligação → { center, style: 'solid' | 'hashed' }. As cunhas postas pelo usuário ficam como
   estão; nos outros centros, a escolha prefere ligações fora de anel e, numa gaiola em perspectiva, uma cunha do mesmo
   lado que a profundidade do vizinho. `atomOf` e `neighborsOf` são Maps
   por id do átomo ([{ n: vizinho, b: ligação }]). */
export function stereoWedges(mol, atomOf, neighborsOf, inRing) {
  const out = new Map(),
    reserved = new Set(),
    manualCenters = new Set();
  for (const b of mol.bonds)
    if (b.stereoStyle && Number.isInteger(b.stereoFrom) && [b.a, b.b].includes(b.stereoFrom)) {
      out.set(b.id, { center: b.stereoFrom, style: b.stereoStyle });
      reserved.add(b.id);
      manualCenters.add(b.stereoFrom);
    }
  for (const a of mol.atoms) {
    if (!a.stereo || manualCenters.has(a.id)) continue;
    const refs = a.stereo.refs,
      explicit = refs.filter(id => id !== null),
      actual = (neighborsOf.get(a.id) || []).map(e => e.n).sort((x, y) => x - y),
      expected = explicit.slice().sort((x, y) => x - y);
    if (actual.length !== expected.length || actual.some((id, i) => id !== expected[i])) continue;
    const candidates = mol.bonds
      .filter(b => b.o === 1 && (b.a === a.id || b.b === a.id) && explicit.includes(b.a === a.id ? b.b : b.a))
      .sort((x, y) => Number(inRing(x)) - Number(inRing(y)) || x.id - y.id);
    let against = null;
    for (const b of candidates) {
      if (reserved.has(b.id)) continue;
      const end = b.a === a.id ? b.b : b.a,
        neighbors = refs.map(id => {
          if (id === null) return null;
          const atom = atomOf.get(id);
          return atom ? [atom.x - a.x, -(atom.y - a.y), 0] : null;
        });
      if (neighbors.some((p, i) => p === null && refs[i] !== null)) continue;
      const sums = [0, 0];
      let avg = 0,
        count = 0;
      for (const p of neighbors)
        if (p) {
          const d = Math.hypot(p[0], p[1]) || 1;
          sums[0] += p[0] / d;
          sums[1] += p[1] / d;
          avg += d;
          count++;
        }
      if (refs.includes(null)) {
        const h = [-sums[0], -sums[1]],
          l = Math.hypot(h[0], h[1]);
        if (l > 1e-6) {
          const r = avg / (count || 1);
          neighbors[refs.indexOf(null)] = [(h[0] / l) * r, (h[1] / l) * r, 0];
        } else neighbors[refs.indexOf(null)] = [0, 0, 0];
      }
      const k = refs.indexOf(end);
      if (k < 0) continue;
      neighbors[k][2] = 1;
      if (refs.includes(null)) neighbors[refs.indexOf(null)][2] = -1;
      const u = sub3(neighbors[0], neighbors[3]),
        v = sub3(neighbors[1], neighbors[3]),
        w = sub3(neighbors[2], neighbors[3]),
        volume = dot3(u, cross3(v, w));
      if (Math.abs(volume) < 1e-7) continue;
      const style = volume * a.stereo.parity > 0 ? 'solid' : 'hashed',
        depth = (atomOf.get(end).z - a.z) * (style === 'solid' ? 1 : -1);
      // Sem profundidade no desenho, `depth` é NaN e vale a primeira.
      if (depth < 0) {
        against ??= { b, style };
        continue;
      }
      against = null;
      out.set(b.id, { center: a.id, style });
      reserved.add(b.id);
      break;
    }
    if (against) {
      out.set(against.b.id, { center: a.id, style: against.style });
      reserved.add(against.b.id);
    }
  }
  return out;
}

/* Se a profundidade do desenho já mostra a configuração do centro, sem cunha: ele e os vizinhos têm profundidade, e o volume
   orientado deles tem o sinal da paridade. O hidrogênio, no lugar vago, equivale ao próprio centro. */
export function isShownByDepth(center, atomOf) {
  if (!center.stereo) return false;
  const points = center.stereo.refs.map(ref => {
    const { x, y, z } = (ref === null ? center : atomOf.get(ref)) ?? {};
    return [x, -y, z];
  });
  const [u, v, w] = points.slice(0, 3).map(point => sub3(point, points[3]));
  // Sem profundidade em um deles, a conta dá NaN.
  return dot3(u, cross3(v, w)) * center.stereo.parity > 0;
}

/* As cunhas quando os hidrogênios estão à mostra: { bonds, hydrogens }, com as cunhas das ligações, como em `wedges`, e o
   estilo da ligação ao hidrogênio de cada centro com configuração e um só H, por id. `directions`: a direção de cada
   hidrogênio (hydrogen-directions.js).
   A cunha de um substituinte fica, e o H recebe a oposta. A de uma ligação de anel ou entre dois centros sai, e o H fica
   com a única cunha do centro. As postas pelo usuário não mudam. */
export function wedgesWithHydrogens(mol, wedges, atomOf, neighborsOf, inRing, directions) {
  const bonds = new Map(wedges),
    hydrogens = new Map();
  const depthOf = style => (style === 'solid' ? 1 : -1);
  for (const center of mol.atoms) {
    const refs = center.stereo?.refs,
      angles = directions.get(center.id);
    if (!refs?.includes(null) || angles?.length !== 1) continue;
    const edges = neighborsOf.get(center.id) || [];
    if (refs.some(id => id !== null && !edges.some(edge => edge.n === id))) continue;
    // Se o desenho, com o H na profundidade `depth` e a cunha `wedged` (ou nenhuma), mostra a configuração do centro.
    const shows = (depth, wedged) => {
      const points = refs.map(id => {
        if (id === null) return [Math.cos(angles[0]), -Math.sin(angles[0]), depth];
        const { x, y } = atomOf.get(id),
          length = Math.hypot(x - center.x, y - center.y) || 1;
        return [
          (x - center.x) / length,
          -(y - center.y) / length,
          wedged?.end === id ? depthOf(wedged.style) : 0
        ];
      });
      const [u, v, w] = points.slice(0, 3).map(point => sub3(point, points[3]));
      return dot3(u, cross3(v, w)) * center.stereo.parity > 1e-7;
    };
    const edge = edges.find(({ b }) => bonds.get(b.id)?.center === center.id),
      byHand = edge?.b.stereoStyle && edge.b.stereoFrom === center.id;
    if (edge && (byHand || (!inRing(edge.b) && !atomOf.get(edge.n).stereo))) {
      const { style } = bonds.get(edge.b.id),
        opposite = style === 'solid' ? 'hashed' : 'solid';
      if (shows(depthOf(opposite), { end: edge.n, style })) {
        hydrogens.set(center.id, opposite);
        continue;
      }
      if (byHand) continue;
    }
    const style = ['hashed', 'solid'].find(option => shows(depthOf(option)));
    if (!style) continue;
    if (edge) bonds.delete(edge.b.id);
    hydrogens.set(center.id, style);
  }
  return { bonds, hydrogens };
}

/* O modelo que a geometria 3D recebe: em cada centro com cunha, o ligante dela e o seu lado. */
export function modelWithWedges(mol, wedges) {
  const atoms = mol.atoms.map(atom => ({ ...atom, stereo: atom.stereo ? { ...atom.stereo } : null })),
    atomById = new Map(atoms.map(atom => [atom.id, atom]));
  for (const bond of mol.bonds) {
    const wedge = wedges.get(bond.id),
      stereo = wedge && atomById.get(wedge.center)?.stereo;
    if (!stereo) continue;
    stereo.wedgeRef = bond.a === wedge.center ? bond.b : bond.a;
    stereo.wedgeSign = wedge.style === 'solid' ? 1 : -1;
  }
  return { atoms, bonds: mol.bonds.map(bond => ({ ...bond })) };
}
