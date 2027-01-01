// Esferas dos átomos e cilindros das ligações: a lista deles (moleculeSolids) e o desenho pelo processador, com o raio de cada
// pixel calculado contra cada sólido. Desenhar um sólido só registra, em cada pixel, a distância e quem está na frente; a cor
// vem depois, em shadeSolids.
import { EL } from '../../modules/elements.js';
import { elRGB } from '../colors.js';

/* Brilho dos cilindros e quanto as cores deles são escurecidas em relação às dos átomos. */
export const CYLINDER = { specular: 0.1, tone: 0.72 };

/* O trecho de uma linha do quadro em que a·x² + 2·b·x + c ≥ 0, com x = rayX: é onde o raio encontra o sólido. Vai com um
   pixel de folga de cada lado, porque o teste exato é feito depois, em cada pixel. Escreve em `span`. */
const span = { x0: 0, x1: -1 };
function rowSpan(frame, box, a, b, c) {
  span.x0 = box.x0;
  span.x1 = box.x1;
  // Só com a < 0 a região é um intervalo; do contrário (o olho dentro do sólido prolongado), a linha inteira.
  if (!(a < 0)) return;
  const square = b * b,
    d = square - a * c;
  if (d < -1e-9 * square) {
    span.x1 = span.x0 - 1;
    return;
  }
  const root = Math.sqrt(Math.max(0, d)),
    { sc, cx, dpr, sx, eyeX } = frame,
    column = x => ((x + eyeX) * sc + cx) * dpr * sx - 0.5,
    first = Math.floor(column((-b + root) / a)) - 1,
    last = Math.ceil(column((-b - root) / a)) + 1;
  if (first > span.x0) span.x0 = first;
  if (last < span.x1) span.x1 = last;
}

function renderSphere(frame, p, r, color, specular) {
  const { project, bounds, solids, surface, rw, sc, eyeX, Dc } = frame,
    { depth, rayX, rayY, hit, owner, rowFrom, rowTo } = surface;
  const sp = project(p),
    nearZ = p.z + r,
    den = Math.max(0.08, Dc - nearZ),
    pad = (sc * r * Dc) / den + 2;
  const b = bounds(sp.x, sp.y, sp.x, sp.y, pad);
  if (b.x0 > b.x1 || b.y0 > b.y1) return;
  const id = solids.push({ a: p, ca: color, cb: null, specular }) - 1;
  const ox = eyeX - p.x,
    oy = -p.y,
    oz = Dc - p.z,
    rr = r * r,
    cc = ox * ox + oy * oy + oz * oz - rr;
  for (let py = b.y0; py <= b.y1; py++) {
    const ry = rayY[py],
      row = py * rw,
      along = oy * ry - oz * Dc;
    rowSpan(frame, b, ox * ox - cc, ox * along, along * along - (ry * ry + Dc * Dc) * cc);
    const { x0, x1 } = span;
    if (x0 > x1) continue;
    if (x0 < rowFrom[py]) rowFrom[py] = x0;
    if (x1 > rowTo[py]) rowTo[py] = x1;
    for (let px = x0; px <= x1; px++) {
      const rx = rayX[px],
        aa = rx * rx + ry * ry + Dc * Dc,
        hb = ox * rx + oy * ry - oz * Dc;
      const h = hb * hb - aa * cc;
      if (h < 0) continue;
      const q = Math.sqrt(h);
      let t = (-hb - q) / aa;
      if (t <= 1e-7) t = (-hb + q) / aa;
      const idx = row + px;
      if (t <= 1e-7 || t >= depth[idx]) continue;
      depth[idx] = t;
      hit[idx] = t;
      owner[idx] = id;
    }
  }
}

/* Um cilindro de `a` a `b`, com a cor passando de `ca` a `cb`. */
function renderCapsule(frame, a, b, r, ca, cb) {
  const { project, bounds, solids, surface, rw, sc, eyeX, Dc } = frame,
    { depth, rayX, rayY, hit, owner, rowFrom, rowTo } = surface;
  const pa = project(a),
    pb = project(b),
    nearZ = Math.max(a.z, b.z) + r,
    den = Math.max(0.08, Dc - nearZ);
  const pad = (sc * r * Dc) / den + 2,
    box = bounds(pa.x, pa.y, pb.x, pb.y, pad);
  if (box.x0 > box.x1 || box.y0 > box.y1) return;
  const bax = b.x - a.x,
    bay = b.y - a.y,
    baz = b.z - a.z,
    baba = bax * bax + bay * bay + baz * baz;
  if (baba < 1e-10) return;
  const oaX = eyeX - a.x,
    oaY = -a.y,
    oaZ = Dc - a.z,
    rr = r * r,
    rdz = -Dc,
    baoa = bax * oaX + bay * oaY + baz * oaZ,
    qc = baba * (oaX * oaX + oaY * oaY + oaZ * oaZ) - baoa * baoa - rr * baba,
    // qa e qb como polinômios em rayX, para o trecho de cada linha.
    qa2 = baba - bax * bax,
    qb1 = baba * oaX - baoa * bax,
    id = solids.push({ a, ca, cb, specular: CYLINDER.specular, bax, bay, baz, baba, baoa }) - 1;
  for (let py = box.y0; py <= box.y1; py++) {
    const ry = rayY[py],
      row = py * rw,
      bard0 = bay * ry + baz * rdz,
      qa0 = baba * (ry * ry + Dc * Dc) - bard0 * bard0,
      qb0 = baba * (ry * oaY + rdz * oaZ) - baoa * bard0;
    rowSpan(frame, box, qb1 * qb1 - qa2 * qc, qb1 * qb0 + bax * bard0 * qc, qb0 * qb0 - qa0 * qc);
    const { x0, x1 } = span;
    if (x0 > x1) continue;
    if (x0 < rowFrom[py]) rowFrom[py] = x0;
    if (x1 > rowTo[py]) rowTo[py] = x1;
    for (let px = x0; px <= x1; px++) {
      const rx = rayX[px],
        rd2 = rx * rx + ry * ry + Dc * Dc;
      const bard = bax * rx + bay * ry + baz * rdz;
      const rdoa = rx * oaX + ry * oaY + rdz * oaZ;
      const qa = baba * rd2 - bard * bard,
        qb = baba * rdoa - baoa * bard;
      const h = qb * qb - qa * qc;
      if (h < 0 || qa <= 1e-12) continue;
      const root = Math.sqrt(h);
      let best = (-qb - root) / qa,
        along = baoa + best * bard;
      if (best <= 1e-7 || along < 0 || along > baba) {
        best = (-qb + root) / qa;
        along = baoa + best * bard;
        if (best <= 1e-7 || along < 0 || along > baba) continue;
      }
      const idx = row + px;
      if (best >= depth[idx]) continue;
      depth[idx] = best;
      hit[idx] = best;
      owner[idx] = id;
    }
  }
}

/* Dá cor aos sólidos do quadro (`frame.solids`), depois de todos: cada pixel é sombreado uma vez só, para o sólido que ficou
   na frente. */
export function shadeSolids(frame) {
  const { solids, surface, shadeSolidPixel, rw, rh, eyeX, Dc } = frame,
    { depth, rayX, rayY, hit, owner, rowFrom, rowTo } = surface;
  for (let py = 0; py < rh; py++) {
    const hyPerT = rayY[py],
      row = py * rw;
    for (let px = rowFrom[py], end = rowTo[py]; px <= end; px++) {
      const idx = row + px;
      if (depth[idx] === Infinity) continue;
      const solid = solids[owner[idx]],
        t = hit[idx],
        rx = rayX[px],
        hx = eyeX + t * rx,
        hy = t * hyPerT,
        hz = Dc - t * Dc,
        { a, ca, cb } = solid;
      if (cb) {
        const { bax, bay, baz, baba, baoa } = solid,
          u = (baoa + t * (bax * rx + bay * hyPerT + baz * -Dc)) / baba,
          dx = hx - (a.x + u * bax),
          dy = hy - (a.y + u * bay),
          dz = hz - (a.z + u * baz),
          inv = 1 / Math.sqrt(dx * dx + dy * dy + dz * dz || 1),
          red = (ca[0] * (1 - u) + cb[0] * u) * CYLINDER.tone,
          green = (ca[1] * (1 - u) + cb[1] * u) * CYLINDER.tone,
          blue = (ca[2] * (1 - u) + cb[2] * u) * CYLINDER.tone;
        shadeSolidPixel(idx, hx, hy, hz, dx * inv, dy * inv, dz * inv, red, green, blue, solid.specular);
      } else {
        const dx = hx - a.x,
          dy = hy - a.y,
          dz = hz - a.z,
          n = Math.sqrt(dx * dx + dy * dy + dz * dz) || 1;
        shadeSolidPixel(idx, hx, hy, hz, dx / n, dy / n, dz / n, ca[0], ca[1], ca[2], solid.specular);
      }
    }
  }
}

/* Raio de um átomo no estilo dado. */
export function atomRadius(a, style) {
  const { rv } = EL[a.el] || { rv: 1.7 };
  if (style === 'sf') return rv;
  if (style === 'wire') return 0.07;
  if (style === 'waves') return a.el === 'H' ? 0.2 : 0.3 * Math.sqrt((EL[a.el]?.rc ?? EL.C.rc) / EL.C.rc);
  return style === 'sticks' ? 0.2 : 0.22 * rv + 0.12;
}

/* Os sólidos da molécula no estilo V.style (bolas e bastões, bastões, esferas, fios ou, no da nuvem, só os átomos): os cilindros { a, b, r, ca, cb } e as
   esferas { p, r, color, specular }, com as posições na vista. O z-buffer resolve a oclusão por pixel, qualquer que seja a
   ordem. `lineCount(ligação, índice)`: quantos cilindros ela tem. */
export function moleculeSolids(V, { P, visible }, lineCount = bond => bond.o) {
  const cylinders = [],
    spheres = [],
    st = V.style;
  const bondRadius = st === 'sticks' ? 0.12 : 0.14,
    colors = P.map(p => elRGB(p.a.el));
  const wireConnected = st === 'wire' ? new Uint8Array(P.length) : null;
  if (wireConnected)
    for (const bond of V.bonds) {
      const a = P[bond.a],
        b = P[bond.b];
      if (a && b && visible(a) && visible(b)) {
        wireConnected[bond.a] = 1;
        wireConnected[bond.b] = 1;
      }
    }
  if (st !== 'sf' && st !== 'waves')
    for (const [k, bond] of V.bonds.entries()) {
      const a = P[bond.a],
        b = P[bond.b];
      if (!a || !b || !visible(a) || !visible(b)) continue;
      const count = lineCount(bond, k),
        axis = [b.x - a.x, b.y - a.y, b.z - a.z],
        al = Math.hypot(...axis) || 1;
      axis[0] /= al;
      axis[1] /= al;
      axis[2] /= al;
      let side = [axis[1], -axis[0], 0],
        sl = Math.hypot(...side);
      if (sl < 1e-5) {
        side = [1, 0, 0];
        sl = 1;
      }
      side = side.map(v => v / sl);
      const radius = st === 'wire' ? 0.035 : bondRadius * (count > 1 ? 0.84 : 1);
      const spacing = radius * 1.35,
        offs =
          count === 1
            ? [0]
            : count === 2
              ? [-spacing * 0.5, spacing * 0.5]
              : count === 4
                ? [-1.5, -0.5, 0.5, 1.5].map(k => k * spacing)
                : [-spacing, 0, spacing];
      for (const off of offs) {
        const aa = { x: a.x + side[0] * off, y: a.y + side[1] * off, z: a.z + side[2] * off };
        const bb = { x: b.x + side[0] * off, y: b.y + side[1] * off, z: b.z + side[2] * off };
        cylinders.push({ a: aa, b: bb, r: radius, ca: colors[bond.a], cb: colors[bond.b] });
      }
    }
  P.forEach((p, i) => {
    if (!visible(p)) return;
    if (st === 'wire') {
      if (!wireConnected[i]) spheres.push({ p, r: 0.07, color: colors[i], specular: 0.18 });
    } else spheres.push({ p, r: atomRadius(p.a, st), color: colors[i], specular: 0.3 });
  });
  return { cylinders, spheres };
}

/* Desenha os sólidos no quadro, pelo processador. */
export function renderSolids(frame, { cylinders, spheres }) {
  for (const { a, b, r, ca, cb } of cylinders) renderCapsule(frame, a, b, r, ca, cb);
  for (const { p, r, color, specular } of spheres) renderSphere(frame, p, r, color, specular);
}
