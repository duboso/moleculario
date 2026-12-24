// Cunhas do desenho 2D: a que ligação de cada centro quiral dar uma cunha, cheia ou tracejada, para que
// o desenho mostre a configuração do centro.
import { cross3, dot3, sub3 } from './math3d.js';

/* Map id da ligação → { center, style: 'solid' | 'hashed' }. As cunhas postas pelo usuário ficam como
   estão; nos outros centros, a escolha prefere ligações fora de anel. `atomOf` e `neighborsOf` são Maps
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
      out.set(b.id, { center: a.id, style: volume * a.stereo.parity > 0 ? 'solid' : 'hashed' });
      reserved.add(b.id);
      break;
    }
  }
  return out;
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
