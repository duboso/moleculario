// Modelo de energia do layout 2D: um único conjunto de termos mede a qualidade
// de um desenho e é usado em três momentos: na escolha da posição de cada átomo
// (só os termos que envolvem os átomos novos), na comparação entre desenhos
// alternativos (todos os termos) e no refinamento contínuo (o gradiente dos
// termos contínuos).
//
// Termos contínuos, com gradiente:
//   ligação           comprimento 1;
//   ângulo de anel    ângulo interno do polígono regular (anéis de até RIGID_RING_SIZE
//                     átomos); em macrociclos, só uma corda 1-3 que evita dobras;
//   ângulo de cadeia  120° (180° em átomo linear) num átomo fora de anel com dois vizinhos;
//   setores           os setores entre ligações consecutivas que não são o interior
//                     de um anel ficam iguais entre si (substituinte na bissetriz,
//                     centros trigonais e tetraédricos regulares), e nenhum setor
//                     fica abaixo de 60°;
//   convenção de cadeia num carbono quaternário da cadeia principal, os dois ramos
//                     opostos e simétricos em relação à cadeia;
//   contato           átomos não ligados afastados pela folga entre rótulos;
//   folga de ligação  átomo encostado no interior de uma ligação.
// Termos discretos, só na avaliação: cruzamento de ligações, substituinte dentro
// de um anel, substituinte do lado errado de uma ligação dupla E/Z e cadeia fora do
// zigue-zague (dois átomos de uma cadeia, separados por três ligações, do mesmo
// lado da ligação central).
//
// Energias por termo: peso × desvio²; desvios em comprimentos de ligação ou radianos.
import { definesChainDirection } from './backbone.js';
import { markedSide } from './molecule.js';
import { DEGENERATE_SIDE, ENERGY, LABEL_GAP, RIGID_RING_SIZE } from './parameters.js';
import { TAU, cross, distance, insidePolygon, segmentsCross } from './plane.js';

const unlabeledCarbon = (atoms, i) => atoms[i].el === 'C' && !atoms[i].q;

// Folga desejada entre dois átomos não ligados: carbonos sem rótulo podem chegar
// mais perto que átomos com símbolo escrito.
function labelGap(atoms, a, b) {
  const hiddenA = unlabeledCarbon(atoms, a),
    hiddenB = unlabeledCarbon(atoms, b);
  if (hiddenA && hiddenB) return LABEL_GAP.hiddenPair;
  if (hiddenA || hiddenB) return LABEL_GAP.hiddenOne;
  return LABEL_GAP.labeled;
}

// Quatro átomos consecutivos de uma cadeia, com os dois do meio não lineares: o
// primeiro e o último devem ficar em lados opostos da ligação central. Uma ponta
// escolhida entre átomos terminais intercambiáveis não define lado, e numa ligação
// dupla com E/Z marcado o lado é o da marca (stereoTerm).
function zigzagQuadruples(drawing) {
  const quadruples = [];
  for (const path of drawing.chains)
    for (let k = 0; k + 3 < path.length; k++) {
      const [a, b, c, d] = path.slice(k, k + 4);
      if (
        !drawing.linear[b] &&
        !drawing.linear[c] &&
        definesChainDirection(drawing, b, a) &&
        definesChainDirection(drawing, c, d) &&
        !markedSide(drawing.doubles, a, b, c, d)
      )
        quadruples.push({ a, b, c, d });
    }
  return quadruples;
}

// Termos fixos de um componente, indexados também por átomo para avaliar só os que
// envolvem os átomos recém-posicionados.
export function createEnergyModel(drawing) {
  const { atoms, bonds, n, neighbors, component, rings, ringAtoms, edgeIds, doubles, linear } = drawing;
  const angles = [],
    angleDifferences = [],
    chords = [],
    sectors = [],
    zigzags = [];
  const byAtom = Array.from({ length: n }, () => ({
    zigzags: [],
    angles: [],
    angleDifferences: [],
    chords: [],
    sectors: [],
    doubles: [],
    rings: []
  }));
  const register = (list, key, term, members) => {
    list.push(term);
    for (const i of new Set(members)) byAtom[i][key].push(term);
  };

  // Pares de vizinhos que delimitam o interior de um anel, por átomo central.
  const ringPairs = new Map();
  for (const ring of rings) {
    const ideal = Math.PI - TAU / ring.length;
    for (let k = 0; k < ring.length; k++) {
      const a = ring[(k + ring.length - 1) % ring.length],
        c = ring[k],
        b = ring[(k + 1) % ring.length];
      if (!ringPairs.has(c)) ringPairs.set(c, new Set());
      ringPairs.get(c).add(Math.min(a, b) * n + Math.max(a, b));
      if (ring.length <= RIGID_RING_SIZE)
        register(angles, 'angles', { a, c, b, ideal, weight: ENERGY.ringAngle }, [a, c, b]);
      else
        register(
          chords,
          'chords',
          { a, b, length: 2 * Math.sin(ideal / 2), weight: ENERGY.macrocycleChord },
          [a, b]
        );
    }
    for (const i of ring) byAtom[i].rings.push(ring);
  }

  // Carbono quaternário no meio de uma cadeia: a cadeia segue o zigue-zague (120°) e
  // os dois ramos ficam opostos e simétricos em relação a ela, em vez de quatro
  // setores iguais.
  const chainCenters = new Map();
  for (const path of drawing.chains)
    for (let k = 1; k + 1 < path.length; k++) {
      const c = path[k],
        spine = [path[k - 1], path[k + 1]];
      if (
        neighbors[c].length !== 4 ||
        chainCenters.has(c) ||
        !spine.every(x => definesChainDirection(drawing, c, x))
      )
        continue;
      const branches = neighbors[c].map(({ to }) => to).filter(to => !spine.includes(to));
      chainCenters.set(c, { spine, branches });
    }

  for (const c of component) {
    const attached = neighbors[c].map(e => e.to);
    if (attached.length < 2) continue;
    const weight =
      atoms[c].el === 'C' && neighbors[c].some(({ o }) => o >= 2)
        ? ENERGY.sector.unsaturatedCarbonWeight
        : ENERGY.sector.weight;
    const ringPairsAtCenter = ringPairs.get(c) ?? new Set();
    register(
      sectors,
      'sectors',
      { c, attached, weight, ringPairs: ringPairsAtCenter, equalize: !chainCenters.has(c) },
      [c, ...attached]
    );
    if (attached.length === 2 && !ringAtoms.has(c)) {
      const [a, b] = attached;
      register(angles, 'angles', { a, c, b, ideal: linear[c] ? Math.PI : (2 * Math.PI) / 3, weight }, [
        a,
        c,
        b
      ]);
    }
  }

  for (const [c, { spine, branches }] of chainCenters) {
    const weight = ENERGY.sector.weight;
    register(angles, 'angles', { a: spine[0], c, b: spine[1], ideal: (2 * Math.PI) / 3, weight }, [
      c,
      ...spine
    ]);
    register(
      angles,
      'angles',
      { a: branches[0], c, b: branches[1], ideal: Math.PI, weight: ENERGY.chainBranches.opposite },
      [branches[0], c, branches[1]]
    );
    for (const x of branches)
      register(
        angleDifferences,
        'angleDifferences',
        { c, x, a: spine[0], b: spine[1], weight: ENERGY.chainBranches.symmetric },
        [c, x, ...spine]
      );
  }
  for (const double of doubles)
    for (const i of [double.left, double.right, double.l, double.r]) byAtom[i].doubles.push(double);
  for (const term of zigzagQuadruples(drawing))
    register(zigzags, 'zigzags', term, [term.a, term.b, term.c, term.d]);

  return {
    atoms,
    bonds,
    n,
    component,
    rings,
    ringAtoms,
    edgeIds,
    doubles,
    angles,
    angleDifferences,
    chords,
    sectors,
    zigzags,
    byAtom,
    distance: (i, j) => drawing.distances[i * n + j]
  };
}

/* ---------- Termos contínuos: energia e, com `forces`, forças (−gradiente) ---------- */

// Penalidade de um desvio angular δ: 2w(1 − cos δ), igual a wδ² para desvios
// pequenos e limitada a 4w. Um ângulo muito errado não pode custar mais que um
// erro de leitura grave, como um cruzamento.
const angularPenalty = (weight, deviation) => 2 * weight * (1 - Math.cos(deviation));
const angularSlope = (weight, deviation) => 2 * weight * Math.sin(deviation);

// forces = { fx, fy, k }: forças e rigidez diagonal (para o passo precondicionado).
function addForce(forces, i, x, y, stiffness) {
  forces.fx[i] += x;
  forces.fy[i] += y;
  forces.k[i] += stiffness;
}

// Termo que depende só da distância d entre i e j, com derivada dEdd.
function applyDistanceGradient(p, forces, i, j, d, dEdd, stiffness) {
  let ux = p[j].x - p[i].x,
    uy = p[j].y - p[i].y;
  if (d < 1e-8) {
    ux = Math.cos(i + j);
    uy = Math.sin(i + j);
  } else {
    ux /= d;
    uy /= d;
  }
  addForce(forces, i, dEdd * ux, dEdd * uy, stiffness);
  addForce(forces, j, -dEdd * ux, -dEdd * uy, stiffness);
}

function springTerm(p, i, j, length, weight, forces) {
  const d = Math.hypot(p[j].x - p[i].x, p[j].y - p[i].y);
  if (forces) applyDistanceGradient(p, forces, i, j, d, 2 * weight * (d - length), 2 * weight);
  return weight * (d - length) ** 2;
}

// Maior distância em que um contato ainda tem custo.
const CONTACT_RANGE = Math.max(
  LABEL_GAP.labeled,
  LABEL_GAP.hiddenOne,
  LABEL_GAP.hiddenPair,
  ENERGY.contact.overlapDistance
);

function contactTerm(p, atoms, i, j, forces) {
  const dx = p[j].x - p[i].x,
    dy = p[j].y - p[i].y;
  if (Math.abs(dx) >= CONTACT_RANGE || Math.abs(dy) >= CONTACT_RANGE) return 0;
  const d = Math.hypot(dx, dy);
  const gap = labelGap(atoms, i, j),
    weight =
      unlabeledCarbon(atoms, i) && unlabeledCarbon(atoms, j) ? ENERGY.contact.hidden : ENERGY.contact.labeled;
  const near = Math.max(0, gap - d),
    overlap = Math.max(0, ENERGY.contact.overlapDistance - d);
  if (!near && !overlap) return 0;
  if (forces)
    applyDistanceGradient(
      p,
      forces,
      i,
      j,
      d,
      -2 * weight * near - 2 * ENERGY.contact.overlap * overlap,
      2 * weight + (overlap ? 2 * ENERGY.contact.overlap : 0)
    );
  return weight * near ** 2 + ENERGY.contact.overlap * overlap ** 2;
}

// Ângulo θ (0 a π) em c entre os braços até a e até b, com ∂θ/∂a e ∂θ/∂b
// (∂θ/∂c = −∂θ/∂a − ∂θ/∂b).
function angleWithGradient(p, a, c, b) {
  const ux = p[a].x - p[c].x,
    uy = p[a].y - p[c].y,
    vx = p[b].x - p[c].x,
    vy = p[b].y - p[c].y;
  const lu = Math.hypot(ux, uy),
    lv = Math.hypot(vx, vy);
  if (lu < 1e-8 || lv < 1e-8) return null;
  const cosine = Math.max(-1, Math.min(1, (ux * vx + uy * vy) / (lu * lv)));
  const theta = Math.acos(cosine),
    sine = Math.sin(theta);
  // Direções em que cada extremo fecha o ângulo (−|u|·∂θ/∂a).
  let ax, ay, bx, by;
  if (sine > 1e-6) {
    ax = (vx / lv - (cosine * ux) / lu) / sine;
    ay = (vy / lv - (cosine * uy) / lu) / sine;
    bx = (ux / lu - (cosine * vx) / lv) / sine;
    by = (uy / lu - (cosine * vy) / lv) / sine;
  } else {
    // Braços sobrepostos (0°) ou opostos (180°): a direção de fechamento não é
    // definida. Sem uma escolha, átomos sobrepostos ou uma ponte reta ficariam
    // num equilíbrio falso. A perpendicular é escolhida por uma referência fixa,
    // e não pela ordem dos braços: um átomo de dois anéis tem dois termos com os
    // braços em ordens opostas, que se anulariam, e os átomos de um mesmo trecho
    // reto precisam curvar para o mesmo lado.
    let nx = -uy / lu,
      ny = ux / lu;
    if (nx * DEGENERATE_SIDE[0] + ny * DEGENERATE_SIDE[1] < 0) {
      nx = -nx;
      ny = -ny;
    }
    // Fechar a 180° leva os dois extremos para o mesmo lado; abrir a 0° os
    // separa, o de menor índice para o lado de referência.
    const sign = cosine > 0 ? (a < b ? -1 : 1) : -1;
    ax = sign * nx;
    ay = sign * ny;
    bx = cosine > 0 ? -ax : ax;
    by = cosine > 0 ? -ay : ay;
  }
  return { theta, ga: [-ax / lu, -ay / lu], gb: [-bx / lv, -by / lv] };
}

// Aplica a força de um termo com derivada dE/dθ = h sobre o ângulo a–c–b.
function applyAngleGradient(forces, a, c, b, angle, h, stiffness) {
  const [gax, gay] = angle.ga,
    [gbx, gby] = angle.gb;
  addForce(forces, a, -h * gax, -h * gay, stiffness);
  addForce(forces, b, -h * gbx, -h * gby, stiffness);
  addForce(forces, c, h * (gax + gbx), h * (gay + gby), 2 * stiffness);
}

function angleTerm(p, { a, c, b, ideal, weight }, forces) {
  const angle = angleWithGradient(p, a, c, b);
  if (!angle) return 0;
  const deviation = angle.theta - ideal;
  if (forces) applyAngleGradient(forces, a, c, b, angle, angularSlope(weight, deviation), 2 * weight);
  return angularPenalty(weight, deviation);
}

// Ramo x simétrico em relação aos dois vizinhos a e b de c: ângulos x–c–a e x–c–b iguais.
function angleDifferenceTerm(p, { c, x, a, b, weight }, forces) {
  const first = angleWithGradient(p, x, c, a),
    second = angleWithGradient(p, x, c, b);
  if (!first || !second) return 0;
  const difference = first.theta - second.theta;
  if (forces) {
    applyAngleGradient(forces, x, c, a, first, angularSlope(weight, difference), 2 * weight);
    applyAngleGradient(forces, x, c, b, second, -angularSlope(weight, difference), 2 * weight);
  }
  return angularPenalty(weight, difference);
}

// Setores entre ligações consecutivas de c. Cada setor tem dE/dg = h; a direção
// φ de uma ligação varia com o vizinho como (−dy, dx)/r². O termo é avaliado a
// cada passo do refinamento para cada átomo, por isso usa vetores de trabalho
// reaproveitados em vez de criar objetos.
const MAX_RAYS = 16;
const ray = {
  atom: new Int32Array(MAX_RAYS),
  phi: new Float64Array(MAX_RAYS),
  gx: new Float64Array(MAX_RAYS),
  gy: new Float64Array(MAX_RAYS)
};
const gap = {
  width: new Float64Array(MAX_RAYS),
  h: new Float64Array(MAX_RAYS),
  free: new Uint8Array(MAX_RAYS)
};

function sectorTerm(p, { c, attached, weight, ringPairs, equalize }, n, forces) {
  // Direções das ligações posicionadas, em ordem de ângulo (inserção: poucas).
  let count = 0;
  for (const i of attached) {
    if (!p[i] || count === MAX_RAYS) continue;
    const dx = p[i].x - p[c].x,
      dy = p[i].y - p[c].y,
      r2 = dx * dx + dy * dy;
    if (r2 < 1e-12) continue;
    const phi = Math.atan2(dy, dx);
    let k = count++;
    for (; k > 0 && ray.phi[k - 1] > phi; k--) {
      ray.atom[k] = ray.atom[k - 1];
      ray.phi[k] = ray.phi[k - 1];
      ray.gx[k] = ray.gx[k - 1];
      ray.gy[k] = ray.gy[k - 1];
    }
    ray.atom[k] = i;
    ray.phi[k] = phi;
    ray.gx[k] = -dy / r2;
    ray.gy[k] = dx / r2;
  }
  if (count < 2) return 0;
  // Setor k: da ligação k à seguinte, no sentido anti-horário.
  let energy = 0,
    freeCount = 0,
    freeSum = 0;
  for (let k = 0; k < count; k++) {
    const next = (k + 1) % count;
    const width = k + 1 < count ? ray.phi[next] - ray.phi[k] : ray.phi[next] + TAU - ray.phi[k];
    const a = ray.atom[k],
      b = ray.atom[next];
    // O interior de um anel é um setor convexo (< 180°) entre dois vizinhos do
    // anel; se algo estiver dentro dele, o setor entre esses vizinhos é o externo.
    const ringSector = count > 2 && width < Math.PI && ringPairs.has(Math.min(a, b) * n + Math.max(a, b));
    const shortfall = Math.max(0, ENERGY.minSector.angle - width);
    energy += ENERGY.minSector.weight * shortfall ** 2;
    gap.width[k] = width;
    gap.h[k] = -2 * ENERGY.minSector.weight * shortfall;
    gap.free[k] = ringSector ? 0 : 1;
    if (!ringSector) {
      freeCount++;
      freeSum += width;
    }
  }
  // Setores livres iguais entre si: a média é o espaço que os anéis deixam.
  if (equalize && attached.length >= 3 && count === attached.length && freeCount >= 2) {
    const mean = freeSum / freeCount;
    // A média depende de todos os setores livres: ∂E/∂g_k = s_k − média(s).
    let slopeSum = 0;
    for (let k = 0; k < count; k++) if (gap.free[k]) slopeSum += angularSlope(weight, gap.width[k] - mean);
    const meanSlope = slopeSum / freeCount;
    for (let k = 0; k < count; k++)
      if (gap.free[k]) {
        energy += angularPenalty(weight, gap.width[k] - mean);
        gap.h[k] += angularSlope(weight, gap.width[k] - mean) - meanSlope;
      }
  }
  if (forces) {
    const stiffness = 2 * Math.max(weight, ENERGY.minSector.weight);
    for (let k = 0; k < count; k++) {
      const h = gap.h[k];
      if (!h) continue;
      const next = (k + 1) % count;
      addForce(forces, ray.atom[next], -h * ray.gx[next], -h * ray.gy[next], stiffness);
      addForce(forces, ray.atom[k], h * ray.gx[k], h * ray.gy[k], stiffness);
      addForce(forces, c, h * (ray.gx[next] - ray.gx[k]), h * (ray.gy[next] - ray.gy[k]), 2 * stiffness);
    }
  }
  return energy;
}

// Átomo q encostado no interior da ligação a–b.
function clearanceTerm(p, q, a, b, forces) {
  const { endMargin, near, nearWeight, touch, touchWeight } = ENERGY.clearance;
  // Rejeição rápida, só com aritmética: a maioria dos pares está longe.
  const dx = p[b].x - p[a].x,
    dy = p[b].y - p[a].y,
    qx = p[q].x - p[a].x,
    qy = p[q].y - p[a].y;
  const length2 = dx * dx + dy * dy;
  if (length2 < 1e-12) return 0;
  const t = (qx * dx + qy * dy) / length2;
  if (t <= endMargin || t >= 1 - endMargin) return 0;
  const signedGap = (dx * qy - dy * qx) / Math.sqrt(length2),
    gap = Math.abs(signedGap);
  if (gap >= near) return 0;
  const nearShortfall = near - gap,
    touchShortfall = Math.max(0, touch - gap);
  if (forces) {
    // Normal unitária do segmento, do lado de q (qualquer lado se q está sobre ele).
    const length = Math.sqrt(length2),
      side = signedGap < 0 ? -1 : 1,
      nx = (-dy / length) * side,
      ny = (dx / length) * side;
    const dEdg = -2 * nearWeight * nearShortfall - 2 * touchWeight * touchShortfall;
    const stiffness = 2 * nearWeight + (touchShortfall ? 2 * touchWeight : 0);
    addForce(forces, q, -dEdg * nx, -dEdg * ny, stiffness);
    addForce(forces, a, dEdg * (1 - t) * nx, dEdg * (1 - t) * ny, stiffness * (1 - t));
    addForce(forces, b, dEdg * t * nx, dEdg * t * ny, stiffness * t);
  }
  return nearWeight * nearShortfall ** 2 + touchWeight * touchShortfall ** 2;
}

/* ---------- Termos discretos ---------- */

function stereoTerm(p, { left, right, l, r, sign }) {
  const area = cross(p[left], p[right], p[l]) * cross(p[left], p[right], p[r]) * sign;
  return area <= 0 ? ENERGY.stereo.wrongSide : Math.max(0, ENERGY.stereo.minArea - area);
}

// a e d do mesmo lado da reta b–c.
function zigzagTerm(p, { a, b, c, d }) {
  return cross(p[b], p[c], p[a]) * cross(p[b], p[c], p[d]) > 1e-9 ? ENERGY.zigzag : 0;
}

/* ---------- Avaliação ---------- */

const placed = (p, list) => list.every(i => p[i]);

// Termos de uma lista que envolvem algum átomo de `fresh` (todos, se fresh é null).
function select(model, key, fresh) {
  if (!fresh) return model[key];
  const chosen = new Set();
  for (const i of fresh) for (const term of model.byAtom[i][key]) chosen.add(term);
  return chosen;
}

// Energia do desenho atual p, contando só termos com todos os átomos posicionados.
// Com `fresh`, só os termos que envolvem algum desses átomos: a diferença de
// energia causada por posicioná-los. Com `tally`, conta em tally.defects os erros de
// leitura: átomos no mesmo ponto, cruzamentos, substituintes dentro de anel e lados
// errados de E/Z. Os átomos de `provisional`, cuja posição ainda vai mudar, não contam
// como no mesmo ponto que outro.
export function evaluateEnergy(model, p, fresh = null, tally = null, provisional = null) {
  const { atoms, bonds, n, component, edgeIds, ringAtoms } = model;
  const isFresh = i => !fresh || fresh.has(i);
  const defect = cost => {
    if (tally && cost > 0) tally.defects++;
    return cost;
  };
  let energy = 0;

  for (const term of select(model, 'angles', fresh))
    if (placed(p, [term.a, term.c, term.b])) energy += angleTerm(p, term);
  for (const term of select(model, 'angleDifferences', fresh))
    if (placed(p, [term.c, term.x, term.a, term.b])) energy += angleDifferenceTerm(p, term);
  for (const term of select(model, 'chords', fresh))
    if (placed(p, [term.a, term.b])) energy += springTerm(p, term.a, term.b, term.length, term.weight);
  for (const term of select(model, 'sectors', fresh)) if (p[term.c]) energy += sectorTerm(p, term, n);
  for (const double of select(model, 'doubles', fresh))
    if (placed(p, [double.left, double.right, double.l, double.r])) {
      const cost = stereoTerm(p, double);
      energy += cost >= ENERGY.stereo.wrongSide ? defect(cost) : cost;
    }
  for (const term of select(model, 'zigzags', fresh))
    if (placed(p, [term.a, term.b, term.c, term.d])) energy += zigzagTerm(p, term);

  // Ligações novas (com algum extremo em `fresh`) e todas as já posicionadas.
  const placedEdges = edgeIds.filter(id => p[bonds[id].a] && p[bonds[id].b]);
  const newEdges = placedEdges.filter(id => isFresh(bonds[id].a) || isFresh(bonds[id].b));
  for (const id of newEdges) {
    const { a, b } = bonds[id],
      cost = springTerm(p, a, b, 1, ENERGY.bond),
      length = distance(p[a], p[b]);
    const misshapen =
      (length < ENERGY.bondLimits.min || length > ENERGY.bondLimits.max) &&
      !provisional?.has(a) &&
      !provisional?.has(b);
    energy += misshapen ? defect(cost) : cost;
  }
  const newEdgeSet = new Set(newEdges),
    boxes = placedEdges.map(id => {
      const a = p[bonds[id].a],
        b = p[bonds[id].b];
      return {
        id,
        left: Math.min(a.x, b.x),
        right: Math.max(a.x, b.x),
        bottom: Math.min(a.y, b.y),
        top: Math.max(a.y, b.y)
      };
    });
  for (const box of boxes) {
    const { id, left, right, bottom, top } = box;
    if (!newEdgeSet.has(id)) continue;
    for (const other of boxes) {
      // Ligações em caixas separadas não se cruzam: é o caso da maioria dos pares.
      if (other.left > right || other.right < left || other.bottom > top || other.top < bottom) continue;
      if (other === box || (other.id < id && newEdgeSet.has(other.id))) continue;
      const { a, b } = bonds[id],
        { a: c, b: d } = bonds[other.id];
      if (a !== c && a !== d && b !== c && b !== d && segmentsCross(p[a], p[b], p[c], p[d]))
        energy += defect(ENERGY.crossing);
    }
  }

  // Pares de átomos: contato e folga de ligação.
  const placedAtoms = component.filter(i => p[i]);
  const focus = fresh ? placedAtoms.filter(i => fresh.has(i)) : placedAtoms;
  for (const i of focus)
    for (const j of placedAtoms) {
      // Longe um do outro, sem custo: é o caso da maioria dos pares.
      if (Math.abs(p[j].x - p[i].x) >= CONTACT_RANGE || Math.abs(p[j].y - p[i].y) >= CONTACT_RANGE) continue;
      if (j === i || (isFresh(j) && j < i) || model.distance(i, j) === 1) continue;
      const cost = contactTerm(p, atoms, i, j);
      const confused =
        distance(p[i], p[j]) < ENERGY.contact.overlapDistance && !provisional?.has(i) && !provisional?.has(j);
      energy += confused ? defect(cost) : cost;
    }
  const { near } = ENERGY.clearance;
  for (const { id, left, right, bottom, top } of boxes) {
    const { a, b } = bonds[id];
    const edgeIsNew = newEdgeSet.has(id);
    for (const q of edgeIsNew ? placedAtoms : focus) {
      const { x, y } = p[q];
      if (x < left - near || x > right + near || y < bottom - near || y > top + near) continue;
      if (q !== a && q !== b) energy += clearanceTerm(p, q, a, b);
    }
  }

  // Substituinte dentro de um anel completo.
  const completeRings = model.rings.filter(ring => placed(p, ring));
  for (const ring of completeRings) {
    const ringIsNew = ring.some(isFresh),
      polygon = ring.map(i => p[i]);
    for (const q of ringIsNew ? placedAtoms : focus)
      if (!ringAtoms.has(q) && insidePolygon(p[q], polygon)) energy += defect(ENERGY.insideRing);
  }
  return energy;
}

// Qualidade de um desenho completo: primeiro o número de erros de leitura, depois a
// energia. Um erro de leitura (átomos que se confundem, ligação de comprimento absurdo,
// cruzamento, substituinte dentro de anel, lado errado de uma ligação dupla) pesa mais que qualquer deformação de
// ligações e ângulos.
export function evaluateQuality(model, p, provisional = null) {
  const tally = { defects: 0 };
  const energy = evaluateEnergy(model, p, null, tally, provisional);
  return { defects: tally.defects, energy };
}

export const betterQuality = (a, b) =>
  a.defects < b.defects || (a.defects === b.defects && a.energy < b.energy - 1e-9);

/* ---------- Gradiente, para o refinamento ---------- */

// Margem das listas de vizinhos: um par entra na lista se estiver a menos do
// alcance do termo mais esta margem, e a lista vale enquanto nenhum átomo se mover
// mais que metade dela (assim nenhum par fora da lista pode ter chegado ao alcance).
const NEIGHBOR_SKIN = 0.5;

// Termos contínuos entre os átomos presentes num refinamento. Contatos e folgas de
// ligação usam listas de vizinhos, refeitas por updateNeighborLists.
export function continuousTerms(model, present, p) {
  const { atoms, bonds, edgeIds } = model;
  const has = i => present.has(i);
  const all = list => list.every(has);
  const list = [...present];
  const contactCandidates = [];
  for (let x = 0; x < list.length; x++)
    for (let y = x + 1; y < list.length; y++)
      if (model.distance(list[x], list[y]) !== 1) contactCandidates.push([list[x], list[y]]);
  const edges = edgeIds
    .filter(id => has(bonds[id].a) && has(bonds[id].b))
    .map(id => [bonds[id].a, bonds[id].b]);
  const terms = {
    atoms,
    edges,
    contactCandidates,
    contacts: [],
    clearances: [],
    reference: new Map(),
    angles: model.angles.filter(t => all([t.a, t.c, t.b])),
    angleDifferences: model.angleDifferences.filter(t => all([t.c, t.x, t.a, t.b])),
    chords: model.chords.filter(t => all([t.a, t.b])),
    sectors: model.sectors.filter(t => has(t.c)),
    atomsPresent: list,
    n: model.n
  };
  updateNeighborLists(terms, p);
  return terms;
}

function pointSegmentDistance(q, a, b) {
  const dx = b.x - a.x,
    dy = b.y - a.y,
    length2 = dx * dx + dy * dy;
  const t = length2 < 1e-12 ? 0 : Math.max(0, Math.min(1, ((q.x - a.x) * dx + (q.y - a.y) * dy) / length2));
  return Math.hypot(a.x + t * dx - q.x, a.y + t * dy - q.y);
}

export function updateNeighborLists(terms, p) {
  terms.contacts = terms.contactCandidates.filter(
    ([i, j]) => Math.hypot(p[i].x - p[j].x, p[i].y - p[j].y) < CONTACT_RANGE + NEIGHBOR_SKIN
  );
  terms.clearances = [];
  const reach = ENERGY.clearance.near + NEIGHBOR_SKIN;
  for (const [a, b] of terms.edges) {
    const left = Math.min(p[a].x, p[b].x) - reach,
      right = Math.max(p[a].x, p[b].x) + reach,
      bottom = Math.min(p[a].y, p[b].y) - reach,
      top = Math.max(p[a].y, p[b].y) + reach;
    for (const q of terms.atomsPresent) {
      const { x, y } = p[q];
      if (x < left || x > right || y < bottom || y > top) continue;
      if (q !== a && q !== b && pointSegmentDistance(p[q], p[a], p[b]) < reach)
        terms.clearances.push([q, a, b]);
    }
  }
  for (const i of terms.atomsPresent) terms.reference.set(i, p[i]);
}

// Se algum átomo se moveu mais que meia margem desde a última lista de vizinhos.
export function neighborListsExpired(terms, p) {
  for (const i of terms.atomsPresent) {
    const q = terms.reference.get(i);
    if (Math.hypot(p[i].x - q.x, p[i].y - q.y) > NEIGHBOR_SKIN / 2) return true;
  }
  return false;
}

// Energia dos termos contínuos de `terms`; com `forces`, soma nele as forças.
export function continuousEnergy(terms, p, forces = null) {
  let energy = 0;
  for (const [a, b] of terms.edges) energy += springTerm(p, a, b, 1, ENERGY.bond, forces);
  for (const term of terms.angles) energy += angleTerm(p, term, forces);
  for (const term of terms.angleDifferences) energy += angleDifferenceTerm(p, term, forces);
  for (const term of terms.chords) energy += springTerm(p, term.a, term.b, term.length, term.weight, forces);
  for (const term of terms.sectors) energy += sectorTerm(p, term, terms.n, forces);
  for (const [i, j] of terms.contacts) energy += contactTerm(p, terms.atoms, i, j, forces);
  for (const [q, a, b] of terms.clearances) energy += clearanceTerm(p, q, a, b, forces);
  return energy;
}
