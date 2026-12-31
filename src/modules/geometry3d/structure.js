// Estrutura de partida da geometria 3D: átomos e ligações indexados, hibridização,
// hidrogênios implícitos tornados explícitos e coordenadas iniciais (o desenho 2D com
// profundidade aleatória, ou uma geometria anterior compatível usada como semente).
import { hasElectronInPlane, lonePairCount } from '../chemistry.js';
import { BL, MAX_3D_ATOMS, PI } from '../constants.js';
import { EL } from '../elements.js';
import { findRings } from '../graph.js';
import { dot3 } from '../math3d.js';
import { sixLigandShape } from '../vsepr.js';
import { resonanceEquivalence } from './equivalence.js';
import { HYBRIDIZATION, INITIAL } from './parameters.js';
import { DISTORTED_OCTAHEDRON, SEESAW } from './reference-values.js';

const DEG = PI / 180;

// Número estérico de cada átomo do modelo (VSEPR): ligantes mais pares isolados, ou o elétron sozinho que
// ocupa um lugar no plano, como o do N no NO₂; null para os átomos cujos elétrons não se contam (metais de transição).
function stericNumbers(el, formalQ, hc, nbh) {
  return el.map((e, i) => {
    if (EL[e]?.ve === undefined) return null;
    const bondOrder = nbh[i].reduce((sum, edge) => sum + edge.o, 0);
    return (
      nbh[i].length +
      hc[i] +
      lonePairCount(e, formalQ[i], bondOrder, hc[i]) +
      hasElectronInPlane(e, formalQ[i], bondOrder + hc[i], nbh[i].length + hc[i])
    );
  });
}

// Hibridização de cada átomo do modelo (1 = sp, 2 = sp², 3 = sp³): a do número estérico,
// salvo nos átomos com par isolado conjugado a um vizinho insaturado, que ficam planos.
// Os centros com cinco ou mais direções têm o seu próprio arranjo (`arrangements`).
function hybridizations(el, hc, nbh, steric) {
  const multi = i => nbh[i].some(e => e.o >= 2);
  return el.map((e, i) => {
    const total = nbh[i].length + hc[i];
    // O boro trivalente recebe o par isolado do N (aminoboranos, borazina), que fica plano.
    const conjugated = nbh[i].some(x => multi(x.n) || (e === 'N' && el[x.n] === 'B' && steric[x.n] === 3));
    if (
      conjugated &&
      ((e === 'N' && total <= 3) ||
        (e === 'C' && total === 3) ||
        (['O', 'S', 'Se', 'Te'].includes(e) && total === 2))
    )
      return steric[i] === 2 ? 1 : 2;
    return steric[i] === 2 ? 1 : steric[i] === 3 ? 2 : 3;
  });
}

// Centros com cinco ou sete direções, ou seis com par isolado: ângulo entre
// cada par de ligantes, { angle(a, b) }. Com cinco (bipirâmide trigonal, PF₅), os pares ficam
// no equador: gangorra (SF₄), T (ClF₃), linear (ICl₂⁻). Com seis (octaedro), o primeiro
// par ocupa um vértice e o segundo o oposto: pirâmide quadrada (BrF₅), quadrado (ICl₄⁻).
// Ficam no eixo da bipirâmide os ligantes mais eletronegativos, por ligação simples, e no
// vértice da pirâmide o contrário; dois ligantes de um mesmo anel pequeno nunca ficam
// opostos, se houver escolha.
function arrangements({ A, el, nb, steric, smallRings }) {
  return nb.map((edges, c) => {
    const count = edges.length;
    if (steric[c] === 7 && count >= 5) return sevenDirections({ A, el }, c, edges);
    if (!(steric[c] === 5 || (steric[c] === 6 && count < 6)) || count < 2) return null;
    const axialRank = e => (e.o > 1 ? -10 : 0) + (EL[el[e.n]]?.en ?? 0);
    const ligands = [...edges].sort((a, b) => axialRank(b) - axialRank(a) || a.n - b.n).map(e => e.n);
    const together = (a, b) => smallRings.some(r => r.includes(c) && r.includes(a) && r.includes(b));
    const opposite = [];
    let free = steric[c] === 6 && count === 5 ? ligands.slice(0, 4) : ligands;
    for (let pairs = steric[c] === 5 ? 1 : 2; pairs > 0; pairs--) {
      const choices = free.flatMap((a, k) => free.slice(k + 1).map(b => [a, b]));
      const pair = choices.find(([a, b]) => !together(a, b)) ?? choices[0];
      opposite.push(pair);
      free = free.filter(i => !pair.includes(i));
    }
    const axis = opposite[0];
    const { axes, axialEquatorial, equatorial } =
      count === 5 || count === 2 ? { axes: 180, axialEquatorial: 90, equatorial: 120 } : SEESAW;
    return {
      // Pares de ligantes a 180° um do outro.
      straight: steric[c] === 6 || axes === 180 ? opposite : [],
      axis: steric[c] === 5 ? axis : [],
      angle(a, b) {
        const isOpposite = opposite.some(pair => pair.includes(a) && pair.includes(b));
        if (steric[c] === 6) return isOpposite ? 180 : 90;
        if (isOpposite) return axes;
        return axis.includes(a) || axis.includes(b) ? axialEquatorial : equatorial;
      }
    };
  });
}

// Centros com sete direções: bipirâmide pentagonal (IF₇), pentágono plano (XeF₅⁻) e, com um par isolado, pirâmide
// pentagonal ou octaedro distorcido (`sixLigandShape`). Os ligantes ocupam os lugares na ordem em que aparecem em volta do
// centro no desenho, e não na geometria anterior: assim, cada um fica no mesmo lugar ao relaxar. Os hidrogênios implícitos, que
// o desenho não tem, vêm depois.
function sevenDirections({ A, el }, c, edges) {
  const drawnAngle = i => (A[i] ? Math.atan2(A[c].y - A[i].y, A[i].x - A[c].x) : 2 * PI + i),
    around = list => list.map(e => e.n).sort((a, b) => drawnAngle(a) - drawnAngle(b)),
    at = (polar, turn) => [
      Math.sin(polar) * Math.cos(turn),
      Math.sin(polar) * Math.sin(turn),
      Math.cos(polar)
    ],
    sites = new Map(),
    straight = [];
  const count = edges.length,
    shape = count === 6 ? sixLigandShape(edges.map(e => el[e.n])) : '';
  if (shape.startsWith('octaédrica')) {
    const distorted = shape !== 'octaédrica',
      [open, closed] = distorted
        ? DISTORTED_OCTAHEDRON
        : [Math.acos(1 / Math.sqrt(3)) / DEG, Math.acos(-1 / Math.sqrt(3)) / DEG];
    around(edges).forEach((i, k) => sites.set(i, at((k % 2 ? closed : open) * DEG, (k * PI) / 3)));
  } else {
    // No eixo, primeiro as ligações múltiplas.
    const ranked = [...edges].sort((a, b) => b.o - a.o || a.n - b.n),
      axial = ranked.slice(0, count - 5);
    axial.forEach((e, k) => sites.set(e.n, at(k * PI, 0)));
    around(ranked.slice(count - 5)).forEach((i, k) => sites.set(i, at(PI / 2, (k * 2 * PI) / 5)));
    if (axial.length === 2) straight.push(axial.map(e => e.n));
  }
  return {
    straight,
    axis: [],
    angle: (a, b) => Math.acos(Math.max(-1, Math.min(1, dot3(sites.get(a), sites.get(b))))) / DEG
  };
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
  // Começa com a profundidade do desenho, numa gaiola em perspectiva, ou distribuída ao acaso; o otimizador relaxa
  // comprimentos e ângulos.
  const X = A.map((a, i) => {
    const s = seedOK ? seed.atoms[i] : null;
    return s
      ? [s.x, s.y, s.z]
      : [
          (a.x - cx) * scale,
          -(a.y - cy) * scale,
          a.z === undefined ? (random() - 0.5) * INITIAL.depth : a.z * scale
        ];
  });
  const nbh = A.map(() => []);
  for (const b of bonds) {
    nbh[b.a].push({ n: b.b, o: b.o });
    nbh[b.b].push({ n: b.a, o: b.o });
  }
  const steric = stericNumbers(el, formalQ, hc, nbh),
    hyb = hybridizations(el, hc, nbh, steric);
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
  const smallRings = findRings(
    n0,
    model.bonds.map(b => [idx.get(b.a), idx.get(b.b)])
  ).filter(r => r.length < 8);
  const arranged = arrangements({ A, el, nb, steric, smallRings });
  const isotopes = A.map(a => a.isotope || 0);
  return {
    A,
    n0,
    idx,
    isotopes,
    el,
    formalQ,
    hc,
    hyb,
    steric,
    arranged,
    bonds,
    equivalence: resonanceEquivalence({ n0, el, formalQ, hc, bonds, nb }),
    hIds,
    X,
    N,
    nb,
    seedOK,
    puckered
  };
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
