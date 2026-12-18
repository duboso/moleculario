// Estrutura de partida da geometria 3D: átomos e ligações indexados, hibridização,
// hidrogênios implícitos tornados explícitos e coordenadas iniciais (o desenho 2D com
// profundidade aleatória, ou uma geometria anterior compatível usada como semente).
import { BL, MAX_3D_ATOMS, PI } from '../constants.js';
import { findRings } from '../graph.js';
import { HYBRIDIZATION, INITIAL, VALENCE_ELECTRONS } from './parameters.js';

// Número estérico (ligantes mais pares isolados) de um centro só com ligações simples,
// ou null para elementos sem contagem de elétrons de valência. Três sem par isolado
// (BF₃, carbocátions): trigonal plano.
function stericNumber(el, formalQ, bondOrder, ligands) {
  if (!(el in VALENCE_ELECTRONS)) return null;
  const nonbonding = VALENCE_ELECTRONS[el] - formalQ - bondOrder;
  return nonbonding >= 0 ? ligands + Math.floor(nonbonding / 2) : null;
}

// Hibridização de cada átomo do modelo (1 = sp, 2 = sp², 3 = sp³), pelas ligações
// múltiplas e pela conjugação com vizinhos insaturados.
function hybridizations(el, formalQ, hc, nbh) {
  const multi = i => nbh[i].some(e => e.o >= 2);
  return el.map((e, i) => {
    let doubles = 0,
      triples = 0,
      bondOrder = hc[i];
    for (const edge of nbh[i]) {
      if (edge.o === 3) triples++;
      else if (edge.o === 2) doubles++;
      bondOrder += edge.o;
    }
    const total = nbh[i].length + hc[i];
    let h = 3;
    if (triples || doubles >= 2) {
      const nonbonding = VALENCE_ELECTRONS[e] - formalQ[i] - bondOrder;
      h = total === 2 && nonbonding >= 2 ? 2 : 1;
    } else if (doubles) h = 2;
    else if (stericNumber(e, formalQ[i], bondOrder, total) === 3) h = 2;
    else if (e === 'N' && total <= 3 && nbh[i].some(x => multi(x.n))) h = 2;
    else if ((e === 'O' || e === 'S') && total === 2 && nbh[i].some(x => multi(x.n))) h = 2;
    if ((e === 'S' || e === 'P') && total >= 3) h = 3;
    return h;
  });
}

// Se `seed` (uma geometria 3D anterior) tem os mesmos átomos e ligações do modelo.
function seedMatches(seed, atoms, bonds, n0, expectedN) {
  const bondSignature = b => Math.min(b.a, b.b) + ':' + Math.max(b.a, b.b) + ':' + b.o;
  if (!seed || !Array.isArray(seed.atoms) || !Array.isArray(seed.bonds) || seed.atoms.length !== expectedN)
    return false;
  const seedBonds = new Set(seed.bonds.filter(b => b.a < n0 && b.b < n0).map(bondSignature)),
    currentBonds = new Set(bonds.map(bondSignature));
  return (
    atoms.every(
      (a, i) =>
        seed.atoms[i] && seed.atoms[i].el === a.el && (Number(seed.atoms[i].q) || 0) === (Number(a.q) || 0)
    ) &&
    seedBonds.size === currentBonds.size &&
    [...currentBonds].every(k => seedBonds.has(k))
  );
}

export function prepareStructure(model, seed, random) {
  const A = model.atoms;
  const n0 = A.length,
    idx = new Map(A.map((a, i) => [a.id === undefined ? i : a.id, i])),
    byId = new Map(A.map((a, i) => [a.id === undefined ? i : a.id, a]));
  // Escala: o comprimento médio de ligação do desenho vira INITIAL.bondLength.
  let drawnLength = 0;
  for (const b of model.bonds) {
    const p = byId.get(b.a),
      q = byId.get(b.b);
    drawnLength += Math.hypot(p.x - q.x, p.y - q.y);
  }
  const scale = INITIAL.bondLength / ((model.bonds.length ? drawnLength / model.bonds.length : BL) || BL);
  let cx = 0,
    cy = 0;
  for (const a of A) {
    cx += a.x;
    cy += a.y;
  }
  cx /= n0;
  cy /= n0;
  const el = A.map(a => a.el),
    formalQ = A.map(a => a.q || 0),
    hc = A.map(a => a._h || 0),
    expectedN = n0 + hc.reduce((s, x) => s + x, 0);
  if (expectedN > MAX_3D_ATOMS)
    throw new Error(
      'A geometria 3D está limitada a ' + MAX_3D_ATOMS + ' átomos, incluindo hidrogênios implícitos.'
    );
  const bonds = model.bonds.map(b => {
    const t = { a: idx.get(b.a), b: idx.get(b.b), o: b.o };
    if (b.dir) {
      t.dir = b.dir;
      t.dirFrom = idx.get(b.dirFrom);
    }
    return t;
  });
  const seedOK = seedMatches(seed, A, bonds, n0, expectedN);
  // Começa com profundidade real distribuída; o otimizador relaxa comprimentos e ângulos.
  const X = A.map((a, i) => {
    const s = seedOK ? seed.atoms[i] : null;
    return s ? [s.x, s.y, s.z] : [(a.x - cx) * scale, -(a.y - cy) * scale, (random() - 0.5) * INITIAL.depth];
  });
  const nbh = A.map(() => []);
  for (const b of bonds) {
    nbh[b.a].push({ n: b.b, o: b.o });
    nbh[b.b].push({ n: b.a, o: b.o });
  }
  const hyb = hybridizations(el, formalQ, hc, nbh);
  const { side: puckered, start: puckerStart } = puckerRings(A, bonds, hyb);
  if (!seedOK) puckerStart.forEach((side, i) => side && (X[i][2] = side * INITIAL.ringPucker));
  const hIds = addHydrogens({ n0, hc, hyb, nbh, X, el, formalQ, bonds, seed: seedOK ? seed : null, random });
  if (!seedOK) placeWedges(A, idx, hIds, X);
  const N = X.length,
    nb = X.map(() => []);
  for (const b of bonds) {
    nb[b.a].push({ n: b.b, o: b.o });
    nb[b.b].push({ n: b.a, o: b.o });
  }
  return { A, n0, idx, el, formalQ, hc, hyb, bonds, hIds, X, N, nb, seedOK, puckered };
}

// Anéis saturados de seis átomos sem centros quirais (cujas cunhas já decidem a
// profundidade): lado de cada átomo numa cadeira (1 ou −1; 0 fora desses anéis), que
// alterna ao longo do anel e dos anéis vizinhos (decalina, adamantano). Anéis que
// dividem quatro ou mais átomos com outro (biciclo[2.2.2]octano, twistano) são
// forçados a barco e ficam de fora. Um átomo que
// receberia os dois lados fica com 0. As ligações entre lados opostos recebem a
// conformação alternada (`ringStaggering`). `start`: os átomos partem desse lado do
// plano do desenho, já que da profundidade aleatória o anel pode partir de um barco, de
// onde o otimizador não chega à cadeira; anéis com ponte (que dividem mais de dois
// átomos com outro anel) precisam se dobrar um contra o outro e partem do aleatório.
function puckerRings(A, bonds, hyb) {
  const n0 = A.length,
    side = new Int8Array(n0);
  const allRings = findRings(
    n0,
    bonds.map(b => [b.a, b.b])
  );
  const shared = (r, limit) => allRings.some(o => o !== r && o.filter(i => r.includes(i)).length > limit);
  const bridged = r => shared(r, 2);
  const rings = allRings.filter(
    r => r.length === 6 && r.every(i => hyb[i] === 3 && !A[i].stereo) && !shared(r, 3)
  );
  const start = new Int8Array(n0);
  if (!rings.length) return { side, start };
  const links = Array.from({ length: n0 }, () => []);
  for (const r of rings)
    for (let k = 0; k < r.length; k++) {
      const a = r[k],
        b = r[(k + 1) % r.length];
      links[a].push(b);
      links[b].push(a);
    }
  const conflict = new Uint8Array(n0);
  for (let start = 0; start < n0; start++) {
    if (side[start] || !links[start].length) continue;
    side[start] = 1;
    const queue = [start];
    for (let h = 0; h < queue.length; h++) {
      const u = queue[h];
      for (const v of links[u]) {
        if (!side[v]) {
          side[v] = -side[u];
          queue.push(v);
        } else if (side[v] === side[u]) conflict[u] = conflict[v] = 1;
      }
    }
  }
  for (let i = 0; i < n0; i++) if (conflict[i]) side[i] = 0;
  for (const r of rings) if (!bridged(r)) for (const i of r) start[i] = side[i];
  return { side, start };
}

// Hidrogênios implícitos como átomos explícitos, no lado oposto aos vizinhos (no
// plano, em centros planos; espalhados em profundidade, em centros sp³).
function addHydrogens({ n0, hc, hyb, nbh, X, el, formalQ, bonds, seed, random }) {
  const { distance, sp3Spread, sp3Depth, planarDepth, collinear } = INITIAL.hydrogen;
  const hIds = Array.from({ length: n0 }, () => []);
  for (let i = 0; i < n0; i++) {
    if (!hc[i]) continue;
    let sx = 0,
      sy = 0;
    for (const e of nbh[i]) {
      const dx = X[e.n][0] - X[i][0],
        dy = X[e.n][1] - X[i][1],
        l = Math.hypot(dx, dy) || 1;
      sx += dx / l;
      sy += dy / l;
    }
    let ang = Math.atan2(-sy, -sx);
    if (Math.hypot(sx, sy) < collinear) ang = random() * 2 * PI;
    for (let k = 0; k < hc[i]; k++) {
      let t = ang,
        z;
      if (hyb[i] < 3) {
        if (hc[i] === 2) t = ang + ((k ? 1 : -1) * PI) / 3;
        else if (hc[i] > 2) t = ang + (k * 2 * PI) / hc[i];
        z = planarDepth * (random() - 0.5);
      } else {
        t = ang + (random() - 0.5) * sp3Spread;
        z = (random() - 0.5) * sp3Depth;
      }
      const hi = X.length;
      el.push('H');
      hyb.push(0);
      formalQ.push(0);
      const hs = seed ? seed.atoms[hi] : null;
      X.push(
        hs && hs.el === 'H'
          ? [hs.x, hs.y, hs.z]
          : [X[i][0] + distance * Math.cos(t), X[i][1] + distance * Math.sin(t), X[i][2] + z]
      );
      bonds.push({ a: i, b: hi, o: 1 });
      hIds[i].push(hi);
    }
  }
  return hIds;
}

// Ligante em cunha: à frente (cunha cheia) ou atrás (tracejada) do centro quiral, e o
// hidrogênio implícito do centro do outro lado.
function placeWedges(A, idx, hIds, X) {
  for (let i = 0; i < A.length; i++) {
    const stereo = A[i].stereo;
    if (!stereo || !Number.isInteger(stereo.wedgeRef) || ![-1, 1].includes(stereo.wedgeSign)) continue;
    const neighbor = idx.get(stereo.wedgeRef);
    if (!Number.isInteger(neighbor)) continue;
    const depth = INITIAL.wedgeDepth * stereo.wedgeSign;
    X[neighbor][2] = X[i][2] + depth;
    if (stereo.refs.includes(null) && hIds[i].length) X[hIds[i][0]][2] = X[i][2] - depth;
  }
}

// Hibridização-padrão dos átomos sem tabela (hidrogênios, 0).
export const geometryOf = h => HYBRIDIZATION[h] || HYBRIDIZATION[3];
