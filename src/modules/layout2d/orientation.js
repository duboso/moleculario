// Orientação final de cada componente. As orientações candidatas são as que levam as
// ligações à rede hexagonal usual dos desenhos (30° + k·60°: hexágonos com arestas
// verticais, cadeias em zigue-zague horizontal), com e sem espelhamento. A rede é
// definida pelos ângulos entre ligações; sem ângulos (etano, alcinos, CO2) ou sem
// rede (ligações em direções desencontradas), as candidatas deixam na horizontal a
// cadeia principal ou, sem ela, o eixo principal de inércia. Entre as candidatas,
// vence a melhor por uma lista de critérios em ordem, cada um só desempatando o
// anterior:
//   1. cadeia principal (molécula sem anéis) o mais horizontal possível;
//   2. desenho mais largo que alto;
//   3. grupo carbonílico de referência à direita do seu vizinho e
//   4. com o oxigênio acima do carbono;
//   5. heteroátomo de maior prioridade à direita do centro e
//   6. acima do centro.

// Direção de uma cadeia desenhada: a reta pelos pontos médios da primeira e da
// última ligação. Num zigue-zague regular todos os pontos médios ficam sobre essa
// reta; a reta entre os átomos extremos só coincide com ela quando o número de
// ligações é par, e com número ímpar deixaria o zigue-zague inclinado.
export function chainAxisAngle(points) {
  if (points.length < 2) return null;
  const last = points.length - 1;
  if (last === 1) return Math.atan2(points[1].y - points[0].y, points[1].x - points[0].x);
  const fromX = (points[0].x + points[1].x) / 2,
    fromY = (points[0].y + points[1].y) / 2;
  const toX = (points[last - 1].x + points[last].x) / 2,
    toY = (points[last - 1].y + points[last].y) / 2;
  return Math.atan2(toY - fromY, toX - fromX);
}

// Coerência mínima das direções das ligações com uma rede hexagonal (|média de
// e^{6iφ}|) para que a rede defina as orientações candidatas.
const LATTICE_COHERENCE = 0.3;
// Desvio (em 6φ) até o qual duas ligações contam como alinhadas à mesma rede (2,5° em φ), e
// passos para centrar a fase no grupo.
const ALIGNED_SPREAD = (6 * 2.5 * Math.PI) / 180;
const ALIGNMENT_STEPS = 20;
// Abaixo desta anisotropia (relativa) o desenho é quase circular e o eixo de inércia
// não é confiável; vale a reta entre os dois átomos topologicamente mais distantes.
const ISOTROPY = 0.08;
// Ângulo entre duas ligações de um átomo abaixo do qual elas formam um ângulo de
// verdade, e não uma linha reta, que não define rede.
const STRAIGHT_ANGLE = (170 * Math.PI) / 180;
// Diferença relativa de largura abaixo da qual duas orientações são igualmente largas
// e as convenções de leitura decidem.
const WIDTH_TOLERANCE = 0.01;

// Prioridade de leitura dos elementos para escolher o lado direito do desenho.
const ELEMENT_RANK = { F: 9, Cl: 9, Br: 9, I: 9, O: 8, N: 7, S: 6, P: 5, C: 4, B: 3 };

// Rotações da rede hexagonal. Se as direções forem coerentes com uma rede, a fase dela é a
// do maior grupo de ligações alinhadas entre si, e não a média de todas: as ligações de um
// anel de cinco inclinariam o hexágono a que ele está fundido. Devolve null se as direções
// não forem coerentes com rede alguma.
function latticeRotations(segments) {
  const phases = segments.map(([dx, dy]) => 6 * Math.atan2(dy, dx));
  const mean = weight => {
    let c = 0,
      s = 0;
    for (const phase of phases) {
      const w = weight(phase);
      c += w * Math.cos(phase);
      s += w * Math.sin(phase);
    }
    return { phase: Math.atan2(s, c), size: Math.hypot(c, s) };
  };
  const all = mean(() => 1);
  if (!phases.length || all.size < LATTICE_COHERENCE * phases.length) return null;
  // Peso de uma ligação pelo desvio em relação a uma fase de referência.
  const near = reference => phase => Math.exp((Math.cos(phase - reference) - 1) / ALIGNED_SPREAD ** 2);
  let best = mean(near(all.phase));
  for (const start of phases) {
    const group = mean(near(start));
    if (group.size > best.size * (1 + 1e-6)) best = group;
  }
  for (let step = 0; step < ALIGNMENT_STEPS; step++) best = mean(near(best.phase));
  const base = (best.phase - Math.PI) / 6;
  return Array.from({ length: 6 }, (_, k) => base + (k * Math.PI) / 3);
}

// Eixo principal de inércia dos pontos (já centrados); num desenho quase circular, a
// reta entre os dois átomos topologicamente mais distantes.
function inertiaAxis(points, farthestPair) {
  let sxx = 0,
    syy = 0,
    sxy = 0;
  for (const { x, y } of points) {
    sxx += x * x;
    syy += y * y;
    sxy += x * y;
  }
  if (Math.hypot(sxx - syy, 2 * sxy) < (sxx + syy) * ISOTROPY && farthestPair) {
    const [a, b] = farthestPair;
    return Math.atan2(b.y - a.y, b.x - a.x);
  }
  return 0.5 * Math.atan2(2 * sxy, sxx - syy);
}

// Se algum átomo tem duas ligações formando um ângulo (não uma linha reta).
function hasBondAngle(heavy, heavyNeighbors, at) {
  return heavy.some(c => {
    const rays = heavyNeighbors(c).map(i => Math.atan2(at(i).y - at(c).y, at(i).x - at(c).x));
    return rays.some((u, k) =>
      rays.slice(k + 1).some(v => {
        const angle = Math.abs(Math.atan2(Math.sin(u - v), Math.cos(u - v)));
        return angle < STRAIGHT_ANGLE;
      })
    );
  });
}

// Grupo carbonílico de referência: ácido > éster > outro C(=O)O > amida >
// cetona/aldeído; entre iguais, o mais central. Devolve a ligação que deve apontar
// para a direita (from → to) e o oxigênio carbonílico.
function carbonylAnchor(atoms, neighbors, component, heavyDegree, reach, priority) {
  let anchor = null;
  for (const i of component) {
    if (atoms[i].el !== 'C') continue;
    const edges = el => neighbors[i].filter(({ to }) => atoms[to].el === el);
    const doubleO = edges('O').filter(({ o }) => o >= 1.75);
    if (!doubleO.length) continue;
    const singleO = edges('O').filter(({ o }) => o < 1.75);
    const singleN = edges('N').filter(({ o }) => o < 1.75);
    const carbons = edges('C').filter(({ o }) => o < 1.75);
    const acid = singleO.some(({ to }) => heavyDegree.get(to) === 1);
    const ester = singleO.some(({ to }) => heavyDegree.get(to) > 1);
    const score = acid ? 5 : ester ? 4 : singleO.length ? 3 : singleN.length ? 2 : 1;
    let from, to;
    if (carbons.length) {
      carbons.sort(
        (a, b) => reach.get(b.to) - reach.get(a.to) || priority(b.to) - priority(a.to) || a.to - b.to
      );
      [from, to] = [carbons[0].to, i];
    } else if (singleO.length) [from, to] = [i, singleO[0].to];
    else if (singleN.length) [from, to] = [i, singleN[0].to];
    else [from, to] = [doubleO[0].to, i];
    const candidate = { from, to, carbon: i, oxygen: doubleO[0].to, score, reach: reach.get(from) };
    if (
      !anchor ||
      candidate.score > anchor.score ||
      (candidate.score === anchor.score &&
        (candidate.reach < anchor.reach ||
          (candidate.reach === anchor.reach && candidate.from < anchor.from)))
    )
      anchor = candidate;
  }
  return anchor;
}

// Pontos orientados de um componente (alinhados com `component`). `mainChain` é a
// cadeia principal de uma molécula sem anéis (vazia, se houver anéis). `cage`: os átomos de
// uma gaiola em perspectiva que domina o desenho, já alinhada, ou null: ela só se vira, com
// os substituintes de preferência para cima.
export function orientComponent(molecule, component, points, mainChain, cage = null) {
  const { atoms, neighbors, distances, n } = molecule;
  if (points.length < 2) return points.map(q => ({ x: 0, y: 0, ...q }));
  const index = new Map(component.map((i, k) => [i, k]));
  const heavy = component.filter(i => atoms[i].el !== 'H');
  const heavyDegree = new Map(
    component.map(i => [i, neighbors[i].filter(({ to }) => atoms[to].el !== 'H').length])
  );
  const reach = new Map(
    component.map(i => [i, heavy.reduce((sum, j) => sum + Math.max(0, distances[i * n + j]), 0)])
  );
  const priority = i =>
    (ELEMENT_RANK[atoms[i].el] || 1) * 100 +
    (heavyDegree.get(i) === 1 ? 30 : 0) +
    (atoms[i].q ? Math.min(10, Math.abs(atoms[i].q)) : 0);
  const anchor = carbonylAnchor(atoms, neighbors, component, heavyDegree, reach, priority);
  // Heteroátomo de referência (sem carbonila): o de maior prioridade; entre iguais,
  // o mais periférico.
  const marker = heavy
    .filter(i => atoms[i].el !== 'C')
    .sort((a, b) => priority(b) - priority(a) || reach.get(b) - reach.get(a) || a - b)[0];

  const cx = points.reduce((sum, q) => sum + q.x, 0) / points.length,
    cy = points.reduce((sum, q) => sum + q.y, 0) / points.length;
  const centered = points.map(q => ({ ...q, x: q.x - cx, y: q.y - cy }));
  const at = i => centered[index.get(i)];
  const heavyNeighbors = i => neighbors[i].filter(({ to }) => atoms[to].el !== 'H').map(({ to }) => to);
  const segments = [];
  for (const i of heavy)
    for (const j of heavyNeighbors(i)) if (j > i) segments.push([at(j).x - at(i).x, at(j).y - at(i).y]);
  let rotations = cage
    ? [0, Math.PI]
    : hasBondAngle(heavy, heavyNeighbors, at)
      ? latticeRotations(segments)
      : null;
  if (!rotations) {
    let farthest = null;
    for (const i of heavy)
      for (const j of heavy)
        if (j > i && (!farthest || distances[i * n + j] > farthest.d))
          farthest = { d: distances[i * n + j], pair: [at(i), at(j)] };
    const axis =
      mainChain.length >= 2 ? chainAxisAngle(mainChain.map(at)) : inertiaAxis(centered, farthest?.pair);
    rotations = [axis, axis + Math.PI];
  }
  const transforms = rotations.flatMap(theta => [1, -1].map(mirror => ({ theta, mirror })));

  const apply = ({ theta, mirror }) => {
    const c = Math.cos(theta),
      s = Math.sin(theta);
    // Espelhada, uma gaiola é vista do outro lado.
    return centered.map(({ x, y, z }) => ({
      x: x * c + y * s,
      y: mirror * (-x * s + y * c),
      ...(z !== undefined && { z: mirror * z })
    }));
  };
  const sign = value => (value > 1e-6 ? 1 : value < -1e-6 ? -1 : 0);
  // Critérios, do mais importante ao menos; cada um dá um número (maior é melhor) e
  // a tolerância abaixo da qual dois valores empatam. Em y, para cima é negativo.
  const degree = i => neighbors[i].length;
  const tips = (cage ?? []).filter(i => degree(i) === 1);
  const criteria = [
    q => {
      if (mainChain.length < 2) return [0, 0];
      const angle = chainAxisAngle(mainChain.map(i => q[index.get(i)]));
      return [-Math.abs(Math.sin(angle)), 1e-3];
    },
    q => {
      const total = q.reduce((sum, { x, y }) => sum + x * x + y * y, 0) || 1;
      return [q.reduce((sum, { x }) => sum + x * x, 0) / total, WIDTH_TOLERANCE];
    },
    q => [tips.length > 1 ? sign(-tips.reduce((sum, i) => sum + q[index.get(i)].y, 0)) : 0, 0.5],
    q => [anchor ? sign(q[index.get(anchor.to)].x - q[index.get(anchor.from)].x) : 0, 0.5],
    q => [anchor ? sign(q[index.get(anchor.carbon)].y - q[index.get(anchor.oxygen)].y) : 0, 0.5],
    q => [marker !== undefined ? sign(q[index.get(marker)].x) : 0, 0.5],
    q => [marker !== undefined ? sign(-q[index.get(marker)].y) : 0, 0.5]
  ];
  let best = null,
    bestScores = null;
  for (const transform of transforms) {
    const q = apply(transform);
    const scores = criteria.map(criterion => criterion(q));
    let better = !best;
    for (let k = 0; !better && k < scores.length; k++) {
      const [value, tolerance] = scores[k],
        [reference] = bestScores[k];
      if (value > reference + tolerance) better = true;
      else if (value < reference - tolerance) break;
    }
    if (better) {
      best = q;
      bestScores = scores;
    }
  }
  return best;
}
