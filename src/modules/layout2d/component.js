// Desenho de um componente conexo. Cada sistema de anéis é desenhado antes, como
// um molde (ringsystems.js); a construção parte do maior sistema (ou da cadeia
// principal, ou do átomo mais central), cresce por camadas e encaixa cada sistema
// alcançado como peça rígida. Entre algumas variantes, fica a de menor energia,
// que então é refinada por inteiro e, se ainda tiver erro de leitura, corrigida
// movendo ramos (untangle.js).
import { backboneNeighborMap, chainPaths, longestCarbonBackbone, zigzagPoints } from './backbone.js';
import { expansionOptions } from './branches.js';
import { cageMembers } from './cages.js';
import { betterQuality, createEnergyModel } from './energy.js';
import { LAYOUT_TRIES } from './parameters.js';
import { commitCheapest } from './placement.js';
import { refine } from './relaxation.js';
import { findRingSystems, ringSystemTemplates, templatePlacements } from './ringsystems.js';
import { untangle } from './untangle.js';

// Estado do desenho de um componente, compartilhado pelas etapas da construção.
// p[i] é a posição do átomo i (null enquanto não foi desenhado).
export function createDrawing(molecule, component) {
  const { bonds, n, cycles, markedDoubles } = molecule;
  const member = new Set(component);
  const rings = cycles.filter(ring => member.has(ring[0]));
  const ringEdges = new Set();
  for (const ring of rings)
    for (let k = 0; k < ring.length; k++) {
      const next = ring[(k + 1) % ring.length];
      ringEdges.add(molecule.neighbors[ring[k]].find(e => e.to === next).id);
    }
  const drawing = {
    ...molecule,
    component,
    edgeIds: bonds.map((b, id) => (member.has(b.a) ? id : -1)).filter(id => id >= 0),
    rings,
    ringAtoms: new Set(rings.flat()),
    ringEdges,
    doubles: markedDoubles.filter(db => member.has(db.left)),
    backbone: [],
    backboneSet: new Set(),
    backboneNeighbors: new Map(),
    // Gaiolas em perspectiva: as de cada átomo e, nos átomos já desenhados, o lugar dos seus substituintes.
    cagesOf: new Map(),
    exits: new Map(),
    // Anéis grandes que podem ter substituintes do lado de dentro: os átomos dos ramos longos, que não podem.
    roomyRings: new Map(),
    p: new Array(n).fill(null)
  };
  // Sem anéis, a cadeia principal é desenhada primeiro, em zigue-zague.
  if (!rings.length) {
    drawing.backbone = longestCarbonBackbone(drawing);
    drawing.backboneSet = new Set(drawing.backbone);
    drawing.backboneNeighbors = backboneNeighborMap(drawing.backbone);
  }
  drawing.chains = chainPaths(drawing);
  drawing.energy = createEnergyModel(drawing);
  return drawing;
}

// Posiciona juntos todos os vizinhos livres de `from`. Um vizinho que pertence a um
// sistema de anéis ainda não desenhado traz o molde inteiro: cada direção é
// combinada com cada encaixe do molde (com e sem espelhamento), para que o sistema
// caiba onde vai ficar.
function expand(drawing, ringSystems, templates, from, flip) {
  const { exits, p } = drawing;
  // Numa gaiola, o lugar dos substituintes é o da vista.
  let options = exits.has(from)
    ? [
        {
          entries: drawing.neighbors[from]
            .filter(({ to }) => !p[to])
            .map(({ to }) => [to, exits.get(from).get(to)])
        }
      ]
    : expansionOptions(drawing, from, flip);
  const arriving = drawing.neighbors[from]
    .filter(({ to }) => !p[to] && ringSystems.systemOf.has(to))
    .map(({ to }) => to);
  for (const anchor of arriving) {
    const system = ringSystems.systems[ringSystems.systemOf.get(anchor)];
    options = options.flatMap(option => {
      p[anchor] = option.entries.find(([i]) => i === anchor)[1];
      const combined = templatePlacements(drawing, system, templates[system.index], anchor, from).map(
        placement => ({
          entries: [...option.entries, ...placement.entries],
          penalty: option.penalty,
          cages: [...(option.cages ?? []), ...(placement.exits ? [{ system, anchor, ...placement }] : [])]
        })
      );
      p[anchor] = null;
      return combined;
    });
  }
  for (const { system, anchor, depth, exits: placed } of commitCheapest(drawing, options).cages ?? []) {
    p[anchor] = { ...p[anchor], z: depth };
    p[from] = { z: placed.get(from).z, ...p[from] };
    for (const i of system.atoms) exits.set(i, placed);
  }
}

// Completa o desenho a partir do que já está posicionado, expandindo um átomo por
// vez. Crescimento por camadas: primeiro os átomos mais próximos do que foi
// desenhado de início, para que cada substituinte ocupe o seu lugar antes de os
// ramos mais distantes chegarem perto.
function drawRemaining(drawing, ringSystems, templates, variant, pendingRank) {
  const { component, neighbors, rings, p } = drawing;
  const start = component.filter(i => p[i]);
  const depth = new Map(
    component.map(i => [i, Math.min(...start.map(s => drawing.distances[s * drawing.n + i]))])
  );
  for (let expansion = 0; component.some(i => !p[i]); expansion++) {
    let from = -1,
      layer = Infinity,
      rank = -Infinity;
    for (const c of component) {
      if (!p[c]) continue;
      const free = neighbors[c].filter(({ to }) => !p[to]);
      if (!free.length) continue;
      const candidate = Math.max(...free.map(({ to }) => pendingRank[to]));
      if (
        depth.get(c) < layer ||
        (depth.get(c) === layer && (candidate > rank || (candidate === rank && variant % 2)))
      ) {
        from = c;
        layer = depth.get(c);
        rank = candidate;
      }
    }
    // Em cadeias abertas, cada variante alterna de um jeito o lado preferido.
    const flip = rings.length ? variant % 2 : (variant >> (expansion % 4)) & 1;
    expand(drawing, ringSystems, templates, from, flip);
  }
}

export function drawComponent(molecule, component) {
  const drawing = createDrawing(molecule, component);
  const { atoms, neighbors, reach, rings, ringEdges, backbone, p } = drawing;
  const backbonePoints = zigzagPoints(drawing);
  const rootCandidates = component
    .filter(i => atoms[i].el !== 'H')
    .sort((a, b) => reach[b] - reach[a] || a - b);
  // Ordem de crescimento dos ramos: átomos de anel primeiro, depois os mais
  // centrais; hidrogênios por último.
  const pendingRank = atoms.map(
    (a, i) =>
      neighbors[i].filter(e => ringEdges.has(e.id)).length * component.length * 2 -
      reach[i] -
      (a.el === 'H' ? component.length ** 2 : 0)
  );
  const ringSystems = findRingSystems(drawing);
  const alternatives = ringSystems.systems.map(system => ringSystemTemplates(drawing, system)),
    templates = alternatives.map(([best]) => best);
  for (const system of ringSystems.systems)
    if (templates[system.index].exits)
      for (const i of cageMembers(drawing, system))
        drawing.cagesOf.set(i, [...(drawing.cagesOf.get(i) ?? []), system.index]);
  for (const { roomy = [] } of templates)
    for (const [ring, longBranches] of roomy) drawing.roomyRings.set(ring, longBranches);
  if (drawing.cagesOf.size || drawing.roomyRings.size) drawing.energy = createEnergyModel(drawing);
  // Os cruzamentos que a profundidade já mostra não são defeitos a corrigir.
  const accepted = templates.reduce((sum, { crossings = 0 }) => sum + crossings, 0),
    hasDefects = () => bestQuality.defects > accepted;
  // O desenho parte do maior sistema de anéis.
  const root = ringSystems.systems.reduce(
    (largest, system) =>
      !largest ||
      system.atoms.length > largest.atoms.length ||
      (system.atoms.length === largest.atoms.length && system.rings.length > largest.rings.length)
        ? system
        : largest,
    null
  );

  let best = null,
    bestQuality = null;
  const consider = quality => {
    if (!bestQuality || betterQuality(quality, bestQuality)) {
      bestQuality = quality;
      best = component.map(i => p[i]);
    }
    for (const i of component) p[i] = null;
    drawing.exits.clear();
  };

  const tries =
    component.length > LAYOUT_TRIES.largeSize
      ? LAYOUT_TRIES.large
      : rings.length
        ? LAYOUT_TRIES.cyclic
        : LAYOUT_TRIES.acyclic;
  const draw = variant => {
    if (root) {
      const { points, exits } = templates[root.index];
      for (const [i, q] of points) {
        p[i] = q;
        if (exits) drawing.exits.set(i, exits);
      }
    } else if (backbone.length) for (const [k, i] of backbone.entries()) p[i] = backbonePoints[k];
    else p[rootCandidates[variant % Math.max(1, rootCandidates.length)] ?? component[0]] = { x: 0, y: 0 };
    drawRemaining(drawing, ringSystems, templates, variant, pendingRank);
    consider(refine(drawing, component));
  };
  for (let variant = 0; variant < tries; variant++) {
    draw(variant);
    if (!hasDefects() && (accepted || bestQuality.energy < 1e-8)) break;
  }
  // O melhor molde isolado nem sempre dá o melhor desenho com os substituintes.
  if (root)
    for (const template of alternatives[root.index].slice(1)) {
      if (!hasDefects()) break;
      templates[root.index] = template;
      draw(0);
    }
  if (hasDefects()) {
    component.forEach((i, k) => (p[i] = best[k]));
    untangle(drawing, bestQuality, accepted);
    best = component.map(i => p[i]);
  }
  // Numa molécula sem anéis, a cadeia principal orienta o desenho.
  // Uma gaiola que é a maior parte da molécula já está na posição de leitura.
  const rootCage = root && templates[root.index].exits ? cageMembers(drawing, root) : [];
  return {
    points: best,
    mainChain: backbone,
    cage: 2 * rootCage.length > component.length ? rootCage : null,
    folded: templates.some(({ folded }) => folded)
  };
}
