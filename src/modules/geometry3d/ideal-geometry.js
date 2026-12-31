// Comprimentos e ângulos ideais da estrutura: os da tabela (`reference-values.js`), ajustados para que sejam
// compatíveis entre si. Num anel plano, os ângulos fecham o polígono de lados diferentes; num centro com ângulos
// presos por anéis pequenos (ciclopropano, espiros, cubano), os demais se abrem.
import { hasElectronInPlane } from '../chemistry.js';
import { EL, HALOGENS } from '../elements.js';
import { macrocycleOrders } from './macrocycles.js';
import { BOND_SHORTENING, MACROCYCLE } from './parameters.js';
import { piBondOrders } from './pi-orders.js';
import {
  ACYL_HALIDE,
  ALDEHYDE_HYDROGEN,
  AROMATIC,
  AXIAL,
  AZIDE,
  BENT,
  CARBON_NITRO,
  CARBON_PHOSPHORYL,
  CARBON_RADIUS,
  CARBON_SINGLE,
  CARBON_SULFONYL,
  CUMULATED,
  CYCLOPROPENE_DOUBLE,
  DICARBONYL,
  DOUBLE,
  EXOCYCLIC,
  FIVE_RING,
  GEMINAL_FLUORINE,
  HETEROAROMATIC,
  LEAN_TO_HETEROATOM,
  LONE_PAIR,
  NITRO,
  NITROGEN_DIOXIDE,
  OXIDIZED_SINGLE,
  PHOSPHORYL_CHLORIDE,
  PI_ORDER,
  PLANAR_RING_ANGLE,
  SILOXANE,
  SINGLE,
  SMALL_RING_CARBON,
  SULFINYL,
  SULFINYL_CHLORIDE,
  SULFUR_DIOXIDE,
  TETRAHEDRAL,
  TRIGONAL,
  TRIPLE,
  UNPAIRED
} from './reference-values.js';

const DEG = Math.PI / 180;
const covalentRadius = e => (EL[e] || { rc: 1 }).rc;
const isPolar = e => e === 'O' || HALOGENS.includes(e);

// Ligações de sistemas aromáticos com os elétrons igualmente distribuídos: anéis planos em que todo átomo tem uma
// ligação dupla dentro do sistema. Anéis de seis valem sozinhos; os outros, só num conjunto que obedeça à regra de
// Hückel (azuleno, mas não pentaleno). `chargedRings` são os que têm uma carga espalhada (ciclopentadienila, tropílio).
// Devolve as ligações deles e, em `orders`, a ordem π das que estão em anéis neutros fundidos, só de C e N.
function delocalizedBonds({ el, nb }, key, planar, planarBonds, chargedRings) {
  const alternating = planar.filter(ring =>
    ring.every(i => nb[i].some(e => e.o === 2 && planarBonds.has(key(i, e.n))))
  );
  const accepted = new Set(alternating.filter(ring => ring.length === 6)),
    pending = new Set(alternating);
  for (const first of alternating) {
    if (!pending.delete(first)) continue;
    const group = [first];
    for (const ring of group)
      for (const other of [...pending])
        if (other.filter(i => ring.includes(i)).length === 2) {
          pending.delete(other);
          group.push(other);
        }
    if (new Set(group.flat()).size % 4 === 2) for (const ring of group) accepted.add(ring);
  }
  const bonds = new Set();
  for (const ring of [...accepted, ...chargedRings])
    ring.forEach((a, k) => bonds.add(key(a, ring[(k + 1) % ring.length])));
  return { bonds, orders: fusedOrders([...accepted], el, key) };
}

// A ordem π de cada ligação dos conjuntos de dois ou mais anéis de `rings` com uma ligação em comum.
function fusedOrders(rings, el, key) {
  const orders = new Map(),
    pending = new Set(rings);
  for (const first of rings) {
    if (!pending.delete(first)) continue;
    const group = [first];
    for (const ring of group)
      for (const other of [...pending])
        if (other.filter(i => ring.includes(i)).length === 2) {
          pending.delete(other);
          group.push(other);
        }
    if (group.length < 2 || group.flat().some(i => el[i] !== 'C' && el[i] !== 'N')) continue;
    const bonds = new Map(
      group.flatMap(ring =>
        ring.map((a, k) => [a, ring[(k + 1) % ring.length]]).map(([a, b]) => [key(a, b), [a, b]])
      )
    );
    const values = piBondOrders([...bonds.values()], el);
    [...bonds.keys()].forEach((bond, k) => orders.set(bond, values[k]));
  }
  return orders;
}

// Ligações dos anéis planos de cinco com um heteroátomo que cede o par isolado.
function heteroaromaticBonds({ el, nb }, key, planar, planarBonds) {
  const bonds = new Set();
  for (const ring of planar) {
    if (ring.length !== 5) continue;
    const donors = ring.filter(i => !nb[i].some(e => e.o >= 2));
    if (donors.length !== 1 || el[donors[0]] === 'C') continue;
    if (!ring.every(i => i === donors[0] || nb[i].some(e => e.o === 2 && planarBonds.has(key(i, e.n)))))
      continue;
    ring.forEach((a, k) => bonds.add(key(a, ring[(k + 1) % 5])));
  }
  return bonds;
}

// Comprimento ideal de cada ligação: função da ligação. As equivalentes por ressonância têm a média delas.
export function idealLengths(structure, key, { rings, planar, planarBonds, macrocycles }) {
  const { el, hyb, nb, steric, formalQ } = structure;
  const { aromaticRings, bondClass } = structure.equivalence;
  const { bonds: delocalized, orders: piOrders } = delocalizedBonds(
      structure,
      key,
      planar,
      planarBonds,
      aromaticRings
    ),
    heteroaromatic = heteroaromaticBonds(structure, key, planar, planarBonds),
    macrocycleOrder = macrocycleOrders(structure, key, planar, macrocycles);
  const isTerminalOxygen = i => el[i] === 'O' && nb[i].length === 1;
  // N com dois ou mais oxigênios terminais, um deles O⁻ (nitro, nitrato): as ligações são iguais.
  const isNitro = i => el[i] === 'N' && nb[i].filter(e => isTerminalOxygen(e.n)).length > 1;
  // Um O⁻ terminal e um =O no mesmo centro (carboxilato, sulfonato, fosfato) têm o mesmo comprimento, a média.
  const sharesCharge = i =>
    nb[i].some(e => e.o === 2 && isTerminalOxygen(e.n)) &&
    nb[i].some(e => e.o === 1 && isTerminalOxygen(e.n) && formalQ[e.n] === -1);

  // Menor anel, de três ou quatro átomos, que contém a ligação.
  const smallRing = (a, b) =>
    rings
      .filter(ring => ring.length < 5 && ring.includes(a) && ring.includes(b))
      .sort((r, s) => r.length - s.length)[0];
  const isCarbonyl = i => el[i] === 'C' && nb[i].some(e => e.o === 2 && el[e.n] === 'O');

  function carbonSingle(a, b) {
    const ring = hyb[a] === 3 && hyb[b] === 3 && smallRing(a, b);
    if (ring?.length === 4) return SMALL_RING_CARBON.four;
    if (ring) return SMALL_RING_CARBON[ring.every(i => el[i] === 'C') ? 'three' : 'heteroThree'];
    if (isCarbonyl(a) && isCarbonyl(b)) return DICARBONYL;
    return CARBON_RADIUS[hyb[a]] + CARBON_RADIUS[hyb[b]];
  }
  function carbonToHetero(carbon, other, radii) {
    const element = el[other];
    if (isNitro(other)) return CARBON_NITRO;
    if (element === 'H' && isCarbonyl(carbon)) return ALDEHYDE_HYDROGEN;
    const ligands = nb[other].length;
    if (element === 'S' && hyb[carbon] !== 1 && (ligands === 4 || (ligands === 3 && hyb[carbon] === 2)))
      return CARBON_SULFONYL;
    if (element === 'P' && hyb[carbon] === 2 && ligands > 3) return CARBON_PHOSPHORYL;
    const byHybridization = CARBON_SINGLE[element];
    if (!byHybridization) return radii;
    const length =
      byHybridization[hyb[carbon]] ?? byHybridization[3] + CARBON_RADIUS[hyb[carbon]] - CARBON_RADIUS[3];
    if (element !== 'F') return length;
    return length + GEMINAL_FLUORINE * (nb[carbon].filter(e => el[e.n] === 'F').length - 1);
  }

  function tabulated(a, b, order) {
    const [first, second] = [el[a], el[b]].sort(),
      pair = `${first}-${second}`,
      radii = covalentRadius(el[a]) + covalentRadius(el[b]);
    if (order >= 3) return TRIPLE[pair] ?? radii * BOND_SHORTENING.triple;
    if (order === 2) {
      if (pair === 'O-S') {
        const sulfur = el[a] === 'S' ? a : b;
        if (steric[sulfur] === 4 && nb[sulfur].length === 3) return SULFINYL;
      }
      if (pair === 'N-N' && (hyb[a] === 1 || hyb[b] === 1)) {
        const end = hyb[a] === 1 ? b : a;
        if (formalQ[end === a ? b : a] === 1) return nb[end].length === 1 ? AZIDE.terminal : AZIDE.inner;
      }
      if (pair === 'C-O') {
        const carbon = el[a] === 'C' ? a : b;
        if (nb[carbon].some(e => HALOGENS.includes(el[e.n]))) return ACYL_HALIDE;
      }
      if (pair === 'C-C' && smallRing(a, b)?.length === 3 && hyb[a] === 2 && hyb[b] === 2)
        return CYCLOPROPENE_DOUBLE;
      const cumulated = (hyb[a] === 1 || hyb[b] === 1) && CUMULATED[pair];
      return cumulated || (DOUBLE[pair] ?? radii * BOND_SHORTENING.double);
    }
    if (pair === 'C-C') return carbonSingle(a, b);
    if (el[a] === 'C') return carbonToHetero(a, b, radii);
    if (el[b] === 'C') return carbonToHetero(b, a, radii);
    if (pair === 'Cl-S' && nb[el[a] === 'S' ? a : b].some(e => e.o === 2 && el[e.n] === 'O'))
      return SULFINYL_CHLORIDE;
    if (pair === 'Cl-P' && nb[el[a] === 'P' ? a : b].length === 4) return PHOSPHORYL_CHLORIDE;
    const oxidized = i => (el[i] === 'S' && nb[i].length > 2) || (el[i] === 'P' && nb[i].length > 3);
    if (OXIDIZED_SINGLE[pair] && (oxidized(a) || oxidized(b))) return OXIDIZED_SINGLE[pair];
    return SINGLE[pair] ?? radii;
  }

  const axialFactor = (center, end) => {
    if (steric[center] !== 5 || !structure.arranged[center]) return 1;
    const factors = nb[center].length === 5 ? AXIAL.full : AXIAL.lonePair;
    return structure.arranged[center].axis.includes(end) ? factors.axial : factors.equatorial;
  };

  const ownLength = ({ a, b, o }) => {
    const [first, second] = [el[a], el[b]].sort(),
      pair = `${first}-${second}`,
      bond = key(a, b);
    // Sem medida do par no anel, a média entre a simples e a dupla.
    const halfway = () => (tabulated(a, b, 1) + tabulated(a, b, 2)) / 2;
    if (pair === 'C-C' && piOrders.has(bond))
      return AROMATIC[pair] - PI_ORDER.shortening * (piOrders.get(bond) - PI_ORDER.benzene);
    if (delocalized.has(bond)) return AROMATIC[pair] ?? halfway();
    if (macrocycleOrder.has(bond) && AROMATIC[pair])
      return (
        MACROCYCLE.length[pair] - MACROCYCLE.shortening[pair] * (macrocycleOrder.get(bond) - PI_ORDER.benzene)
      );
    if (heteroaromatic.has(bond)) {
      const length = HETEROAROMATIC[o === 2 ? 'double' : 'single'][pair];
      if (length) return length;
      if (pair === 'N-N') return halfway();
    }
    for (const [center, end] of [
      [a, b],
      [b, a]
    ]) {
      if (!isTerminalOxygen(end)) continue;
      if (isNitrogenDioxide(structure, center)) return NITROGEN_DIOXIDE;
      if (isNitro(center)) return NITRO;
      if (sharesCharge(center) && (o === 2 || formalQ[end] === -1))
        return (tabulated(center, end, 1) + tabulated(center, end, 2)) / 2;
    }
    return tabulated(a, b, o) * axialFactor(a, b) * axialFactor(b, a);
  };
  const shared = averageByClass(
    structure.bonds.map(bond => ({ group: bondClass(bond.a, bond.b), value: ownLength(bond) }))
  );
  return bond => shared.get(bondClass(bond.a, bond.b)) ?? ownLength(bond);
}

// A média dos valores de cada classe: Map classe → média. As entradas sem classe ficam de fora.
function averageByClass(entries) {
  const groups = new Map();
  for (const { group, value } of entries)
    if (group !== null) groups.set(group, [...(groups.get(group) ?? []), value]);
  return new Map(
    [...groups].map(([group, values]) => [group, values.reduce((s, v) => s + v, 0) / values.length])
  );
}

// Ângulos internos (radianos) do polígono plano com esses lados, os mais próximos de `targets`: `sides[k]` liga os
// vértices k e k + 1. Método de Lagrange, linearizado a cada passo. `weights` maiores mudam menos.
function polygonAngles(sides, targets, weights) {
  const n = sides.length,
    total = (n - 2) * Math.PI;
  let angles = [...targets];
  for (let step = 0; step < 30; step++) {
    // Direção de cada lado: gira π − ângulo em cada vértice.
    let direction = 0,
      x = 0,
      y = 0;
    const tails = [];
    for (let k = 0; k < n; k++) {
      if (k) direction += Math.PI - angles[k];
      const dx = sides[k] * Math.cos(direction),
        dy = sides[k] * Math.sin(direction);
      x += dx;
      y += dy;
      tails.push([dx, dy]);
    }
    const residual = [angles.reduce((sum, v) => sum + v, 0) - total, x, y];
    // Derivadas: girar o vértice k move todos os lados a partir dele.
    const jacobian = angles.map((_, k) => {
      if (!k) return [1, 0, 0];
      let sx = 0,
        sy = 0;
      for (let j = k; j < n; j++) {
        sx += tails[j][0];
        sy += tails[j][1];
      }
      return [1, sy, -sx];
    });
    const goal = residual.map(
      (r, c) => -r + jacobian.reduce((sum, row, k) => sum + row[c] * (angles[k] - targets[k]), 0)
    );
    const matrix = [0, 1, 2].map(r =>
      [0, 1, 2].map(c => jacobian.reduce((sum, row, k) => sum + (row[r] * row[c]) / weights[k], 0))
    );
    const multipliers = solve3(matrix, goal);
    if (!multipliers) return null;
    const next = targets.map(
      (t, k) => t + jacobian[k].reduce((sum, v, c) => sum + v * multipliers[c], 0) / weights[k]
    );
    const change = Math.max(...next.map((v, k) => Math.abs(v - angles[k])));
    angles = next;
    if (change < 1e-7)
      return angles.every((v, k) => v > 0.3 && v < (targets[k] > Math.PI ? 2 : 1) * Math.PI) ? angles : null;
  }
  return null;
}

// Sistema linear 3×3 pela regra de Cramer; null se for singular.
function solve3(m, v) {
  const det = ([a, b, c]) =>
    a[0] * (b[1] * c[2] - b[2] * c[1]) -
    a[1] * (b[0] * c[2] - b[2] * c[0]) +
    a[2] * (b[0] * c[1] - b[1] * c[0]);
  const base = det(m);
  if (Math.abs(base) < 1e-12) return null;
  return [0, 1, 2].map(c => det(m.map((row, r) => row.map((x, k) => (k === c ? v[r] : x)))) / base);
}

// Ângulos possíveis entre quatro direções em torno de um centro, os mais próximos dos pedidos. `pairs` traz
// { a, b, angle, fixed }, com a e b de 0 a 3 e o ângulo em graus.
function reconcileTetrahedral(pairs) {
  const P = [
    [1, 1, 1],
    [1, -1, -1],
    [-1, 1, -1],
    [-1, -1, 1]
  ].map(v => v.map(x => x / Math.sqrt(3)));
  for (let step = 0; step < 300; step++) {
    let largest = 0;
    for (const { a, b, angle, fixed } of pairs) {
      const target = 2 * Math.sin((angle * DEG) / 2),
        d = P[a].map((v, k) => v - P[b][k]),
        length = Math.hypot(...d) || 1e-6,
        push = (fixed ? 0.45 : 0.06) * (target / length - 1);
      largest = Math.max(largest, Math.abs(push));
      for (let k = 0; k < 3; k++) {
        P[a][k] += d[k] * push;
        P[b][k] -= d[k] * push;
      }
    }
    for (const p of P) {
      const norm = Math.hypot(...p) || 1;
      for (let k = 0; k < 3; k++) p[k] /= norm;
    }
    if (largest < 1e-5) break;
  }
  return pairs.map(({ a, b, angle, fixed }) => {
    if (fixed) return angle;
    const cos = P[a].reduce((sum, v, k) => sum + v * P[b][k], 0);
    return Math.acos(Math.max(-1, Math.min(1, cos))) / DEG;
  });
}

// Ângulos ideais da estrutura: { angle(c, a, b), polygons, curved }, em graus, com `polygons` o polígono de cada anel plano
// ({ ring, points }) e `curved` os centros em que três anéis se encontram com ângulos que somam menos de 360°, como o pentágono
// e os dois hexágonos do coranuleno: eles não cabem num plano sem se deformar. `length(i, j)` dá o comprimento de cada ligação.
export function idealAngles(structure, { rings, planar, macrocycles }, length) {
  const { N, el, hyb, nb, arranged } = structure;
  const { angleClass } = structure.equivalence;
  const table = Array.from({ length: N }, () => new Map()),
    pairOf = (a, b) => (a < b ? `${a}:${b}` : `${b}:${a}`);

  // Ângulos dentro dos anéis: polígono nos planos e nos de quatro, triângulo nos de três.
  const inRing = Array.from({ length: N }, () => new Map());
  const polygons = [];
  const setRingAngle = (c, a, b, degrees) => {
    const k = pairOf(a, b);
    if (!inRing[c].has(k)) inRing[c].set(k, degrees);
  };
  const isPlanar = new Set(planar),
    inPlanarRing = Array.from({ length: N }, () => 0);
  const cornersOf = new Map(macrocycles.map(({ ring, corners }) => [ring, corners]));
  for (const ring of planar) for (const i of ring) if (!cornersOf.has(ring)) inPlanarRing[i] = ring.length;
  for (const ring of [...rings].sort((r, s) => r.length - s.length)) {
    const n = ring.length;
    if (n > 5 && !isPlanar.has(ring)) continue;
    const at = k => ring[(k + n) % n];
    if (n === 5 && !isPlanar.has(ring)) {
      ring.forEach((c, k) => {
        const degrees = FIVE_RING[el[c]] ?? (hyb[c] === 2 ? FIVE_RING.sp2 : FIVE_RING.sp3);
        setRingAngle(c, at(k - 1), at(k + 1), degrees);
      });
      continue;
    }
    const sides = ring.map((c, k) => length(c, at(k + 1))),
      regular = 180 - 360 / n;
    const corners = cornersOf.get(ring);
    const targets = ring.map((c, k) => {
      if (corners) {
        // O anel pequeno, do lado de fora, já tem o seu ângulo; na ponta dele, os outros dois dividem o resto.
        const small = [...inRing[c].values()][0];
        if (corners[k] === 'around') return 360 - small;
        return corners[k] === 'beside' ? (360 - small) / 2 : MACROCYCLE.corner[corners[k]];
      }
      if (n === 5) {
        const special = PLANAR_RING_ANGLE[el[c]];
        if (el[c] === 'N') return nb[c].length === 3 ? special.three : special.two;
        return special ?? regular;
      }
      return (n === 6 && nb[c].length === 2 && PLANAR_RING_ANGLE.six[el[c]]) || regular;
    });
    const weights = ring.map((c, k) =>
      corners ? MACROCYCLE.weight[corners[k]] : targets[k] === regular ? 1 : 4
    );
    const angles =
      polygonAngles(
        sides,
        targets.map(t => t * DEG),
        weights
      ) ?? ring.map(() => regular * DEG);
    ring.forEach((c, k) =>
      setRingAngle(c, at(k - 1), at(k + 1), Math.min(angles[k], 2 * Math.PI - angles[k]) / DEG)
    );
    if (isPlanar.has(ring)) polygons.push({ ring, points: polygonPoints(sides, angles) });
  }

  for (let c = 0; c < N; c++) {
    const edges = nb[c],
      pairs = [];
    for (let a = 0; a < edges.length; a++)
      for (let b = a + 1; b < edges.length; b++) {
        const ringAngle = inRing[c].get(pairOf(edges[a].n, edges[b].n));
        const angle = arranged[c]
          ? arranged[c].angle(edges[a].n, edges[b].n)
          : (ringAngle ?? freeAngle(structure, c, edges[a], edges[b]));
        pairs.push({ a, b, angle, fixed: ringAngle !== undefined });
      }
    if (!arranged[c]) {
      const groupOf = ({ a, b }) => angleClass(c, edges[a].n, edges[b].n),
        free = pairs.filter(p => !p.fixed),
        shared = averageByClass(free.map(p => ({ group: groupOf(p), value: p.angle })));
      for (const p of free) p.angle = shared.get(groupOf(p)) ?? p.angle;
    }
    if (!arranged[c] && hyb[c] === 2 && edges.length === 3) {
      // Num plano, os três ângulos somam 360°; os que não são de anel dividem a diferença.
      const free = pairs.filter(p => !p.fixed);
      if (free.length === 2 && inPlanarRing[c]) {
        // O ligante de fora de um anel plano divide o espaço por igual, salvo a inclinação para um heteroátomo.
        const lean = LEAN_TO_HETEROATOM[inPlanarRing[c]] ?? {},
          ringEnds = pairs.find(p => p.fixed);
        for (const p of free) {
          const inner = p.a === ringEnds.a || p.a === ringEnds.b ? p.a : p.b;
          p.angle = 120 - (el[c] === 'C' ? (lean[el[edges[inner].n]] ?? 0) : 0);
        }
      }
      const excess = 360 - pairs.reduce((sum, p) => sum + p.angle, 0);
      for (const p of free) p.angle += excess / free.length;
    } else if (!arranged[c] && hyb[c] === 3 && edges.length === 4) {
      const ringPairs = pairs.filter(p => p.fixed);
      if (ringPairs.length === 1) {
        // Os dois ligantes de fora do anel.
        const [{ a, b, angle }] = ringPairs,
          outside = pairs.find(p => ![p.a, p.b].some(i => i === a || i === b));
        outside.angle = EXOCYCLIC.base + EXOCYCLIC.slope * (EXOCYCLIC.base - angle);
        outside.fixed = true;
      }
      reconcileTetrahedral(pairs).forEach((angle, k) => (pairs[k].angle = angle));
    }
    for (const { a, b, angle } of pairs) table[c].set(pairOf(edges[a].n, edges[b].n), angle);
  }
  const curved = new Set(
    nb.flatMap((list, c) => {
      const angles = [...inRing[c].values()];
      return list.length === 3 && angles.length === 3 && angles.reduce((s, v) => s + v, 0) < 355 ? [c] : [];
    })
  );
  return { angle: (c, a, b) => table[c].get(pairOf(a, b)), polygons, curved };
}

// Vértices do polígono com esses lados e ângulos internos.
function polygonPoints(sides, angles) {
  let x = 0,
    y = 0,
    direction = 0;
  return sides.map((side, k) => {
    if (k) direction += Math.PI - angles[k];
    const point = [x, y];
    x += side * Math.cos(direction);
    y += side * Math.sin(direction);
    return point;
  });
}

// O N do NO₂, com qualquer das formas de ressonância desenhada: o elétron sozinho no N ou num dos oxigênios.
const isNitrogenDioxide = ({ el, nb, formalQ }, c) =>
  el[c] === 'N' &&
  nb[c].length === 2 &&
  nb[c].every(({ n }) => el[n] === 'O' && nb[n].length === 1) &&
  nb[c].reduce((sum, { n }) => sum + formalQ[n], formalQ[c]) === 0;

// Se o centro c tem um elétron sozinho no plano das suas duas ligações.
const isBentRadical = ({ el, nb, formalQ }, c) =>
  hasElectronInPlane(
    el[c],
    formalQ[c],
    nb[c].reduce((sum, e) => sum + e.o, 0),
    nb[c].length
  );

// Ângulo entre duas ligações do centro c fora de anéis pequenos e planos, pela tabela.
function freeAngle({ el, hyb, nb, formalQ }, c, first, second) {
  const center = el[c],
    count = nb[c].length,
    [p, q] = [el[first.n], el[second.n]];
  const hydrogens = (p === 'H') + (q === 'H'),
    doubles = (first.o === 2) + (second.o === 2);
  if (hyb[c] === 1) return 180;
  if (hyb[c] === 2) {
    if (count === 2) {
      if (isNitrogenDioxide({ el, nb, formalQ }, c)) return UNPAIRED.N;
      if (isBentRadical({ el, nb, formalQ }, c)) {
        if (center === 'N') return UNPAIRED.N;
        return nb[c].some(e => e.o === 2 && el[e.n] === 'O') ? UNPAIRED.acyl : UNPAIRED.vinyl;
      }
      if (center === 'S' && doubles) return SULFUR_DIOXIDE;
      const bent = BENT[center];
      if (!bent || (doubles && center !== 'N')) return 120;
      if (center === 'N') return p === 'C' && q === 'C' ? bent.other : bent.polar;
      if (!hydrogens) return bent.other;
      return bent.polar && [p, q].some(e => isPolar(e) || e === 'N') ? bent.polar : bent.hydrogen;
    }
    const centerDoubles = nb[c].filter(e => e.o === 2).length;
    if (count !== 3 || centerDoubles !== 1) return 120;
    if (center === 'N') {
      const terminal = e => el[e.n] === 'O' && nb[e.n].length === 1;
      return terminal(first) && terminal(second) ? TRIGONAL.nitro : (360 - TRIGONAL.nitro) / 2;
    }
    if (doubles) {
      if (nb[c].some(e => e.o === 1 && isPolar(el[e.n]))) return TRIGONAL.polarDouble;
      return p === 'C' && q === 'C' ? TRIGONAL.carbonDouble : TRIGONAL.double;
    }
    return isPolar(p) || isPolar(q) ? TRIGONAL.polarSingle : TRIGONAL.single;
  }
  if (count === 4) {
    if (center === 'P' && nb[c].some(e => e.o === 2))
      return TETRAHEDRAL.phosphoryl[doubles ? 'mixed' : 'single'];
    if (nb[c].some(e => e.o === 2)) return TETRAHEDRAL.oxo[['single', 'mixed', 'double'][doubles]];
    if (hydrogens === 2)
      return nb[c].some(e => HALOGENS.includes(el[e.n])) ? TETRAHEDRAL.haloHydrogens : TETRAHEDRAL.hydrogens;
    if (hydrogens) return TETRAHEDRAL.mixed;
    const polar = isPolar(p) + isPolar(q);
    return [TETRAHEDRAL.heavy, TETRAHEDRAL.polar, TETRAHEDRAL.halogens][polar];
  }
  if (count === 3 && nb[c].some(e => e.o === 2)) return TETRAHEDRAL.sulfinyl[doubles ? 'double' : 'single'];
  const lonePair = LONE_PAIR[center];
  if (!lonePair || count > 3) return 109.5;
  if (center === 'O') {
    const silicon = (p === 'Si') + (q === 'Si');
    if (silicon) return SILOXANE[silicon === 2 ? 'two' : 'one'];
  }
  // Um ligante N, O, S ou halogênio fecha o ângulo; no N, só com dois deles.
  const hetero = [p, q].filter(e => isPolar(e) || e === 'N' || (e === 'S' && center !== 'O')).length;
  return hetero > (center === 'N' ? 1 : 0) ? lonePair[3] : lonePair[hydrogens];
}
