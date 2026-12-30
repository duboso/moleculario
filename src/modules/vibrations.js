// Modos vibracionais qualitativos: um campo de forças simples (estiramento, ângulos, planaridade de
// centros sp², torções e a fase de cumulenos) dá a matriz hessiana ponderada pelas massas, que é
// diagonalizada pelo método de Jacobi. Os modos servem à animação; não são frequências reais.
import { EL, atomicMass } from './elements.js';
import { LINEAR_BEND, OUT_OF_PLANE, TWIST, bendConstant, stretchConstant } from './force-constants.js';
import { cross3 as cross, dot3 as dot } from './math3d.js';

// Quadrado do seno abaixo do qual um ângulo aberto conta como reto.
const NEARLY_LINEAR = 0.0064;

// ħ em u·Å²/ps, e quanto vale 1 kcal/mol em u·Å²/ps².
const REDUCED_PLANCK = 6.35078,
  KCAL_PER_MOL = 418.4;

/* Os modos internos, do mais lento ao mais rápido: `disp`, o deslocamento de cada átomo (x, y, z), com o maior igual a 1;
   `freq`, a frequência em relação à do modo mais rápido; `reach`, em Å, quanto se desloca no estado fundamental o átomo que
   mais se move, até o ponto de retorno clássico, √(ħ/ω) na coordenada do modo. */
export async function buildVibrationalModes(model, isCancelled = () => false, onProgress = null) {
  const atoms = model.atoms,
    n = atoms.length,
    dim = 3 * n;
  if (n < 2) return [];
  if (n > 90) throw new Error('Para manter a interface fluida, a animação é limitada a 90 átomos.');
  const adj = Array.from({ length: n }, () => []),
    orders = new Map(),
    key = (i, j) => (i < j ? i * n + j : j * n + i);
  for (const b of model.bonds) {
    adj[b.a].push(b.b);
    adj[b.b].push(b.a);
    orders.set(key(b.a, b.b), b.o || 1);
  }
  const H = new Float64Array(dim * dim),
    mass = atoms.map(a => Math.max(0.5, atomicMass(a.el, a.isotope))),
    im = mass.map(m => 1 / Math.sqrt(m));
  function addQuadratic(gradients, k) {
    for (let a = 0; a < gradients.length; a++)
      for (let b = 0; b < gradients.length; b++) {
        const ga = gradients[a],
          gb = gradients[b],
          ia = 3 * ga.i,
          ib = 3 * gb.i,
          f = k * im[ga.i] * im[gb.i];
        for (let x = 0; x < 3; x++)
          if (ga.v[x])
            for (let y = 0; y < 3; y++) if (gb.v[y]) H[(ia + x) * dim + ib + y] += f * ga.v[x] * gb.v[y];
      }
  }
  function addBondStretch(i, j) {
    const a = atoms[i],
      b = atoms[j],
      r = [b.x - a.x, b.y - a.y, b.z - a.z],
      d = Math.hypot(...r);
    if (d < 1e-7) return;
    const u = r.map(x => x / d);
    addQuadratic(
      [
        { i, v: u.map(x => -x) },
        { i: j, v: u }
      ],
      stretchConstant(a.el, b.el, d)
    );
  }
  for (const bond of model.bonds) {
    if (isCancelled()) return null;
    addBondStretch(bond.a, bond.b);
  }
  const hybridization = atoms.map((atom, i) => {
    let doubles = 0,
      triples = 0,
      aromatic = 0,
      bondOrder = 0;
    for (const j of adj[i]) {
      const order = orders.get(key(i, j)) || 1;
      if (order >= 2.5) triples++;
      else if (order >= 1.75) doubles++;
      else if (order >= 1.4) aromatic++;
      bondOrder += order;
    }
    const total = adj[i].length,
      e = atom.el;
    let hybrid = 3;
    if (triples || doubles >= 2) {
      const nonbonding = (EL[e]?.ve ?? 0) - (atom.q || 0) - bondOrder;
      hybrid = total === 2 && nonbonding >= 2 ? 2 : 1;
    } else if (doubles || aromatic >= 2) hybrid = 2;
    else if (e === 'N' && total <= 3 && adj[i].some(j => (orders.get(key(i, j)) || 1) >= 1.4)) hybrid = 2;
    else if ((e === 'O' || e === 'S') && total === 2 && adj[i].some(j => (orders.get(key(i, j)) || 1) >= 1.4))
      hybrid = 2;
    if ((e === 'S' || e === 'P') && total >= 3) hybrid = 3;
    return hybrid;
  });
  for (let center = 0; center < n; center++) {
    const neighbors = adj[center];
    for (let p = 0; p < neighbors.length; p++)
      for (let q = p + 1; q < neighbors.length; q++) {
        if (isCancelled()) return null;
        const a = neighbors[p],
          b = neighbors[q],
          ra = [atoms[a].x - atoms[center].x, atoms[a].y - atoms[center].y, atoms[a].z - atoms[center].z],
          rb = [atoms[b].x - atoms[center].x, atoms[b].y - atoms[center].y, atoms[b].z - atoms[center].z];
        const la = Math.hypot(...ra),
          lb = Math.hypot(...rb);
        if (la < 1e-7 || lb < 1e-7) continue;
        const u = ra.map(x => x / la),
          v = rb.map(x => x / lb),
          cos = Math.max(-1, Math.min(1, dot(u, v))),
          sin2 = 1 - cos * cos;
        if (cos < 0 && sin2 < NEARLY_LINEAR) {
          // Vetor u×v tem duas curvaturas independentes no limite linear, onde dθ/dx é singular.
          for (let component = 0; component < 3; component++) {
            const ga = [0, 0, 0],
              gb = [0, 0, 0];
            for (let axis = 0; axis < 3; axis++) {
              const e = [0, 0, 0];
              e[axis] = 1;
              const du = e.map((x, t) => (x - u[t] * u[axis]) / la),
                dv = e.map((x, t) => (x - v[t] * v[axis]) / lb);
              ga[axis] = cross(du, v)[component];
              gb[axis] = cross(u, dv)[component];
            }
            addQuadratic(
              [
                { i: a, v: ga },
                { i: b, v: gb },
                { i: center, v: ga.map((x, t) => -x - gb[t]) }
              ],
              LINEAR_BEND
            );
          }
        } else {
          // Gradiente do cosseno; o do ângulo é o mesmo dividido pelo seno.
          const ga = u.map((x, t) => (v[t] - cos * x) / la),
            gb = v.map((x, t) => (u[t] - cos * x) / lb),
            hydrogens = (atoms[a].el === 'H') + (atoms[b].el === 'H');
          addQuadratic(
            [
              { i: a, v: ga },
              { i: b, v: gb },
              { i: center, v: ga.map((x, t) => -x - gb[t]) }
            ],
            bendConstant(atoms[center].el, hybridization[center] === 2, hydrogens) / Math.max(sin2, 0.05)
          );
        }
      }
  }
  // Centros sp² têm uma curvatura fora do plano definida pelo volume orientado dos três ligantes.
  for (let center = 0; center < n; center++)
    if (hybridization[center] === 2 && adj[center].length >= 3) {
      const ns = adj[center];
      for (let a = 0; a < ns.length; a++)
        for (let b = a + 1; b < ns.length; b++)
          for (let c = b + 1; c < ns.length; c++) {
            const ids = [ns[a], ns[b], ns[c]],
              r = ids.map(i => [
                atoms[i].x - atoms[center].x,
                atoms[i].y - atoms[center].y,
                atoms[i].z - atoms[center].z
              ]);
            const scale = Math.max(0.1, r.reduce((sum, v) => sum + Math.hypot(...v), 0) / 3),
              g = [cross(r[1], r[2]), cross(r[2], r[0]), cross(r[0], r[1])].map(v =>
                v.map(x => x / (scale * scale))
              ),
              gc = [0, 1, 2].map(k => -g[0][k] - g[1][k] - g[2][k]);
            addQuadratic(
              [
                { i: center, v: gc },
                { i: ids[0], v: g[0] },
                { i: ids[1], v: g[1] },
                { i: ids[2], v: g[2] }
              ],
              OUT_OF_PLANE
            );
          }
    }
  const positions = atoms.map(a => [a.x, a.y, a.z]);
  function dihedral(path) {
    const [a, b, c, d] = path,
      p0 = positions[a],
      p1 = positions[b],
      p2 = positions[c],
      p3 = positions[d],
      axis0 = [p2[0] - p1[0], p2[1] - p1[1], p2[2] - p1[2]],
      length = Math.hypot(...axis0);
    if (length < 1e-7) return null;
    const axis = axis0.map(x => x / length),
      left = [p0[0] - p1[0], p0[1] - p1[1], p0[2] - p1[2]],
      right = [p3[0] - p2[0], p3[1] - p2[1], p3[2] - p2[2]],
      lp = left.map((x, k) => x - dot(left, axis) * axis[k]),
      rp = right.map((x, k) => x - dot(right, axis) * axis[k]);
    if (Math.hypot(...lp) < 1e-7 || Math.hypot(...rp) < 1e-7) return null;
    return Math.atan2(dot(cross(axis, lp), rp), dot(lp, rp));
  }
  function addNumericalCoordinate(ids, k, evaluate, periodic = false) {
    const h = 1e-5,
      gradients = [],
      unique = [...new Set(ids)];
    if (evaluate() === null) return;
    for (const i of unique) {
      const v = [0, 0, 0];
      for (let axis = 0; axis < 3; axis++) {
        positions[i][axis] += h;
        const plus = evaluate();
        positions[i][axis] -= 2 * h;
        const minus = evaluate();
        positions[i][axis] += h;
        if (plus === null || minus === null) return;
        let delta = plus - minus;
        if (periodic)
          delta = ((((delta + 3 * Math.PI) % (2 * Math.PI)) + 2 * Math.PI) % (2 * Math.PI)) - Math.PI;
        v[axis] = delta / (2 * h);
      }
      gradients.push({ i, v });
    }
    addQuadratic(gradients, k);
  }
  function addTorsion(path, k) {
    addNumericalCoordinate(path, k, () => dihedral(path), true);
  }
  for (const bond of model.bonds) {
    const i = bond.a,
      j = bond.b,
      order = bond.o || 1;
    if (order < 1 || order > 2 || adj[i].length < 2 || adj[j].length < 2) continue;
    const left = adj[i].filter(k => k !== j),
      right = adj[j].filter(k => k !== i),
      count = left.length * right.length;
    if (!count) continue;
    const kind =
        order > 1 ? 'double' : hybridization[i] === 2 && hybridization[j] === 2 ? 'conjugated' : 'single',
      k = TWIST[kind] / count;
    for (const a of left) for (const d of right) if (a !== d) addTorsion([a, i, j, d], k);
  }
  // Eixos cumulênicos têm uma fase axial que não aparece em ângulos locais de três átomos.
  const piNeighbors = adj.map((list, i) =>
      list.filter(j => {
        const order = orders.get(key(i, j)) || 1;
        return order >= 1.75 && order < 2.5;
      })
    ),
    seenCumuleneAxes = new Set();
  for (let start = 0; start < n; start++)
    if (hybridization[start] === 2 && piNeighbors[start].length === 1) {
      const path = [start];
      let previous = -1,
        current = start,
        valid = true;
      while (true) {
        const next = piNeighbors[current].filter(i => i !== previous);
        if (next.length !== 1) {
          valid = false;
          break;
        }
        const atom = next[0];
        path.push(atom);
        if (hybridization[atom] === 2 && piNeighbors[atom].length === 1) break;
        if (hybridization[atom] !== 1 || piNeighbors[atom].length !== 2) {
          valid = false;
          break;
        }
        previous = current;
        current = atom;
      }
      if (!valid || path.length < 3) continue;
      const signature = path
        .slice(1)
        .map((atom, k) => key(path[k], atom))
        .sort((a, b) => a - b)
        .join(',');
      if (seenCumuleneAxes.has(signature)) continue;
      seenCumuleneAxes.add(signature);
      const pathAtoms = new Set(path),
        left = adj[start].filter(i => !pathAtoms.has(i)),
        end = path[path.length - 1],
        right = adj[end].filter(i => !pathAtoms.has(i)),
        count = left.length * right.length;
      if (!count) continue;
      function axialPhase(a, d) {
        const p = positions[start],
          q = positions[end],
          axis0 = [q[0] - p[0], q[1] - p[1], q[2] - p[2]],
          length = Math.hypot(...axis0);
        if (length < 1e-7) return null;
        const axis = axis0.map(x => x / length),
          lv = [positions[a][0] - p[0], positions[a][1] - p[1], positions[a][2] - p[2]],
          rv = [positions[d][0] - q[0], positions[d][1] - q[1], positions[d][2] - q[2]],
          l = lv.map((x, k) => x - dot(lv, axis) * axis[k]),
          r = rv.map((x, k) => x - dot(rv, axis) * axis[k]);
        if (Math.hypot(...l) < 1e-7 || Math.hypot(...r) < 1e-7) return null;
        return Math.atan2(dot(axis, cross(l, r)), dot(l, r));
      }
      for (const a of left)
        for (const d of right)
          addNumericalCoordinate([start, end, a, d], TWIST.cumulene / count, () => axialPhase(a, d), true);
    }
  const components = [],
    seen = new Uint8Array(n);
  for (let start = 0; start < n; start++)
    if (!seen[start]) {
      const component = [start];
      seen[start] = 1;
      for (let h = 0; h < component.length; h++)
        for (const j of adj[component[h]])
          if (!seen[j]) {
            seen[j] = 1;
            component.push(j);
          }
      components.push(component);
    }
  let external = 0;
  for (const component of components) {
    if (component.length === 1) {
      external += 3;
      continue;
    }
    if (component.length === 2) {
      external += 5;
      continue;
    }
    const center = [0, 0, 0];
    for (const i of component) {
      center[0] += atoms[i].x;
      center[1] += atoms[i].y;
      center[2] += atoms[i].z;
    }
    for (let k = 0; k < 3; k++) center[k] /= component.length;
    let axisAtom = component[0],
      far = -1;
    for (const i of component) {
      const a = atoms[i],
        d = Math.hypot(a.x - center[0], a.y - center[1], a.z - center[2]);
      if (d > far) {
        far = d;
        axisAtom = i;
      }
    }
    const u = [atoms[axisAtom].x - center[0], atoms[axisAtom].y - center[1], atoms[axisAtom].z - center[2]],
      length = Math.hypot(...u) || 1;
    for (let k = 0; k < 3; k++) u[k] /= length;
    let perpendicular = 0;
    for (const i of component) {
      const a = atoms[i],
        v = [a.x - center[0], a.y - center[1], a.z - center[2]],
        along = dot(v, u);
      perpendicular = Math.max(
        perpendicular,
        Math.hypot(v[0] - along * u[0], v[1] - along * u[1], v[2] - along * u[2])
      );
    }
    external += perpendicular < 1e-3 ? 5 : 6;
  }
  // Cada linha é um autovetor, para que os laços o percorram em sequência na memória.
  const eigVec = new Float64Array(dim * dim);
  for (let i = 0; i < dim; i++) eigVec[i * dim + i] = 1;
  let scale = 0;
  for (let i = 0; i < dim; i++) scale = Math.max(scale, Math.abs(H[i * dim + i]));
  if (scale < 1e-12) return [];
  const tolerance = scale * 1e-9,
    maxSweeps = 16;
  for (let sweep = 0; sweep < maxSweeps; sweep++) {
    for (let p = 0; p < dim - 1; p++)
      for (let q = p + 1; q < dim; q++) {
        const pq = p * dim + q,
          apq = H[pq];
        if (Math.abs(apq) < tolerance * 0.05) continue;
        const pp = p * dim + p,
          qq = q * dim + q,
          app = H[pp],
          aqq = H[qq],
          tau = (aqq - app) / (2 * apq);
        const t = (tau >= 0 ? 1 : -1) / (Math.abs(tau) + Math.sqrt(1 + tau * tau)),
          c = 1 / Math.sqrt(1 + t * t),
          sn = t * c;
        H[pp] = app - t * apq;
        H[qq] = aqq + t * apq;
        H[pq] = H[q * dim + p] = 0;
        for (let k = 0; k < dim; k++)
          if (k !== p && k !== q) {
            const kp = k * dim + p,
              kq = k * dim + q,
              akp = H[kp],
              akq = H[kq];
            H[kp] = H[p * dim + k] = c * akp - sn * akq;
            H[kq] = H[q * dim + k] = sn * akp + c * akq;
          }
        for (let k = 0; k < dim; k++) {
          const kp = p * dim + k,
            kq = q * dim + k,
            vp = eigVec[kp],
            vq = eigVec[kq];
          eigVec[kp] = c * vp - sn * vq;
          eigVec[kq] = sn * vp + c * vq;
        }
      }
    let maxOff = 0;
    for (let p = 0; p < dim - 1; p++)
      for (let q = p + 1; q < dim; q++) maxOff = Math.max(maxOff, Math.abs(H[p * dim + q]));
    if (onProgress) onProgress(Math.round(((sweep + 1) / maxSweeps) * 100));
    if (maxOff < tolerance) break;
    await new Promise(resolve => setTimeout(resolve, 0));
    if (isCancelled()) return null;
  }
  const order = Array.from({ length: dim }, (_, i) => i).sort((a, b) => H[a * dim + a] - H[b * dim + b]);
  const maxEig = Math.max(...order.map(i => Math.max(0, H[i * dim + i])));
  if (maxEig <= 0) return [];
  const threshold = maxEig * 1e-9,
    modes = [];
  for (let oi = Math.min(external, dim); oi < dim; oi++) {
    const col = order[oi],
      lambda = H[col * dim + col];
    if (lambda <= threshold) continue;
    const disp = new Float32Array(dim);
    let maxAtom = 0;
    for (let i = 0; i < n; i++) {
      const x = eigVec[col * dim + 3 * i] * im[i],
        y = eigVec[col * dim + 3 * i + 1] * im[i],
        z = eigVec[col * dim + 3 * i + 2] * im[i];
      disp[3 * i] = x;
      disp[3 * i + 1] = y;
      disp[3 * i + 2] = z;
      maxAtom = Math.max(maxAtom, Math.hypot(x, y, z));
    }
    if (maxAtom < 1e-10) continue;
    for (let i = 0; i < dim; i++) disp[i] /= maxAtom;
    // A rigidez é metade da constante de força (force-constants.js).
    const angular = Math.sqrt(2 * KCAL_PER_MOL * lambda);
    modes.push({
      disp,
      freq: Math.sqrt(lambda / maxEig),
      reach: maxAtom * Math.sqrt(REDUCED_PLANCK / angular)
    });
  }
  return modes;
}
