// Geometria do que se desenha à mão: ângulos em degraus, posição livre em volta de um átomo e encaixe de anéis.
import { BL, MAX_LAYOUT_ATOMS, PI } from '../../modules/constants.js';
import { pk } from './molecule.js';

// Ligações desenhadas à mão mudam de direção em degraus de 15°, contados na tela (com a vista girada também).
// Com Shift apertado, o ângulo fica livre.
const DRAW_ANGLE_STEP = PI / 12;

export const RING_SIZE_MESSAGE = `O anel precisa ter de 3 a ${MAX_LAYOUT_ATOMS} átomos.`;

export function createConstruction({ model, editor, view: { view } }) {
  const { addAtom, addBond, flippableRingBonds, flipRing } = model;
  function snapDrawAngle(angle) {
    if (editor.angleSnapReleased) return angle;
    return Math.round((angle + view.r) / DRAW_ANGLE_STEP) * DRAW_ANGLE_STEP - view.r;
  }
  function snapEnd(st, mx, my) {
    const sx = Array.isArray(st) ? st[0] : st.x,
      sy = Array.isArray(st) ? st[1] : st.y;
    const a = snapDrawAngle(Math.atan2(my - sy, mx - sx));
    return [sx + BL * Math.cos(a), sy + BL * Math.sin(a)];
  }
  function freeAngle(a, forRing) {
    const ns = model.adj.get(a.id).map(e => ({ o: model.amap.get(e.n), b: e.b }));
    if (!ns.length) return forRing ? -PI / 2 : -PI / 6;
    const ang = ns.map(t => Math.atan2(t.o.y - a.y, t.o.x - a.x));
    if (ns.length === 1) {
      if (forRing || ns[0].b.o === 3) return ang[0] + PI;
      const cands = [ang[0] + (2 * PI) / 3, ang[0] - (2 * PI) / 3];
      let best = cands[0],
        bd = -1;
      for (const c of cands) {
        const px = a.x + BL * Math.cos(c),
          py = a.y + BL * Math.sin(c);
        let md = 1e9;
        for (const o of model.mol.atoms) {
          if (o === a) continue;
          md = Math.min(md, Math.hypot(o.x - px, o.y - py));
        }
        if (md > bd) {
          bd = md;
          best = c;
        }
      }
      return best;
    }
    const s = [...ang].sort((x, y) => x - y);
    let bg = -1,
      bm = 0;
    for (let i = 0; i < s.length; i++) {
      const nx = i + 1 < s.length ? s[i + 1] : s[0] + 2 * PI,
        g = nx - s[i];
      if (g > bg) {
        bg = g;
        bm = s[i] + g / 2;
      }
    }
    return bm;
  }
  /* O anel escolhido (editor.ringSel) sobre a ligação ou o átomo clicados, ou solto em (mx, my): os átomos e as ligações
     que ele aproveita e os que cria. Devolve null se as ordens das ligações não combinam. */
  function makeRingPlan(d, mx, my) {
    const { n, arom } = editor.ringSel,
      st = (2 * PI) / n,
      ord = (i, fl) => {
        if (!arom) return 1;
        const order = i % 2 === 0 ? 2 : 1;
        return fl ? 3 - order : order;
      };
    const vertices = [];
    let orders = [],
      sharedBond = null,
      flipBonds = null;
    if (d.hb) {
      const A = model.amap.get(d.hb.a),
        B = model.amap.get(d.hb.b);
      if (!A || !B) return null;
      const l = Math.hypot(B.x - A.x, B.y - A.y) || BL,
        mxp = (A.x + B.x) / 2,
        myp = (A.y + B.y) / 2;
      let nx = -(B.y - A.y) / l,
        ny = (B.x - A.x) / l,
        side = 0;
      for (const at of [A, B])
        for (const edge of model.adj.get(at.id) || []) {
          const other = model.amap.get(edge.n);
          if (!other || other === A || other === B) continue;
          side += Math.sign((other.x - mxp) * nx + (other.y - myp) * ny);
        }
      if (side > 0 || (side === 0 && (mx - mxp) * nx + (my - myp) * ny < 0)) {
        nx = -nx;
        ny = -ny;
      }
      const R = l / (2 * Math.sin(PI / n)),
        ap = l / (2 * Math.tan(PI / n)),
        cx = mxp + nx * ap,
        cy = myp + ny * ap;
      const tA = Math.atan2(A.y - cy, A.x - cx),
        tB = Math.atan2(B.y - cy, B.x - cx);
      let df = tB - (tA + st);
      df = Math.atan2(Math.sin(df), Math.cos(df));
      const dir = Math.abs(df) < 0.1 ? 1 : -1;
      sharedBond = d.hb;
      if (arom && d.hb.o !== 1 && d.hb.o !== 2) return null;
      if (arom && d.hb.o === 1) flipBonds = flippableRingBonds(d.hb);
      const fl = arom && (d.hb.o === 2 || !!flipBonds);
      vertices.push({ atom: A }, { atom: B });
      for (let k = 2; k < n; k++) {
        const t = tA + dir * k * st;
        vertices.push({ x: cx + R * Math.cos(t), y: cy + R * Math.sin(t) });
      }
      orders = Array.from({ length: n }, (_, i) => ord((i + n - 1) % n, fl));
      orders[0] = flipBonds ? 3 - d.hb.o : d.hb.o;
    } else if (d.ha) {
      const a = d.ha,
        ang = freeAngle(a, true),
        R = BL / (2 * Math.sin(PI / n)),
        cx = a.x + R * Math.cos(ang),
        cy = a.y + R * Math.sin(ang);
      const t0 = Math.atan2(a.y - cy, a.x - cx),
        hasD = (model.adj.get(a.id) || []).some(e => e.b.o >= 2);
      vertices.push({ atom: a });
      for (let k = 1; k < n; k++) {
        const t = t0 + k * st;
        vertices.push({ x: cx + R * Math.cos(t), y: cy + R * Math.sin(t) });
      }
      orders = Array.from({ length: n }, (_, i) => ord(i, hasD));
    } else {
      const R = BL / (2 * Math.sin(PI / n));
      for (let k = 0; k < n; k++) {
        const t = -PI / 2 + k * st;
        vertices.push({ x: mx + R * Math.cos(t), y: my + R * Math.sin(t) });
      }
      orders = Array.from({ length: n }, (_, i) => ord(i, false));
    }
    const used = new Set(vertices.filter(v => v.atom).map(v => v.atom.id)),
      matches = [],
      snap = BL * 0.18;
    for (let i = 0; i < vertices.length; i++)
      if (!vertices[i].atom)
        for (const atom of model.mol.atoms) {
          if (atom.el !== 'C' || used.has(atom.id)) continue;
          const distance = Math.hypot(atom.x - vertices[i].x, atom.y - vertices[i].y);
          if (distance <= snap) matches.push({ i, atom, distance });
        }
    matches.sort((a, b) => a.distance - b.distance || a.i - b.i || a.atom.id - b.atom.id);
    for (const match of matches)
      if (!vertices[match.i].atom && !used.has(match.atom.id)) {
        vertices[match.i].atom = match.atom;
        used.add(match.atom.id);
      }
    const edges = [],
      newIds = vertices.map(v => (v.atom ? v.atom.id : null)),
      existingBonds = new Map(model.mol.bonds.map(b => [pk(b.a, b.b), b])),
      flipSet = new Set(flipBonds || []);
    for (let i = 0; i < n; i++) {
      const j = (i + 1) % n,
        aId = newIds[i],
        bId = newIds[j],
        existing = aId !== null && bId !== null ? existingBonds.get(pk(aId, bId)) || null : null;
      const postFlip = existing && flipSet.has(existing) ? 3 - existing.o : existing?.o;
      if (existing && postFlip !== orders[i]) return null;
      edges.push({ a: i, b: j, o: orders[i], existing });
    }
    const newAtoms = vertices.filter(v => !v.atom).length,
      newBonds = edges.filter(e => !e.existing).length;
    return { vertices, edges, sharedBond, flipBonds, newAtoms, newBonds };
  }
  function addRing(plan) {
    if (plan.flipBonds && !flipRing(plan.sharedBond)) return false;
    const vertices = plan.vertices.map(v => v.atom || addAtom('C', v.x, v.y));
    if (vertices.some(v => !v)) return false;
    for (const edge of plan.edges) {
      const a = vertices[edge.a],
        b = vertices[edge.b],
        existing = edge.existing;
      if (existing) {
        if (existing.o !== edge.o) return false;
        continue;
      }
      if (!addBond(a, b, edge.o)) return false;
    }
    return true;
  }
  return Object.freeze({ snapDrawAngle, snapEnd, freeAngle, makeRingPlan, addRing });
}
