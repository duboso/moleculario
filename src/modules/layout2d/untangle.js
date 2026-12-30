// Correção de desenhos com erro de leitura (átomos no mesmo ponto, cruzamento,
// substituinte dentro de anel, lado errado de E/Z). O refinamento contínuo não leva um
// ramo para o outro lado de uma ligação; aqui os ramos inteiros são movidos como peças
// rígidas, em torno das ligações fora de anel:
//   espelhar   o ramo, em relação à reta da ligação que o prende;
//   girar      o ramo, em torno do átomo a que está preso;
//   trocar     dois ramos do mesmo átomo.
// A cada rodada, os movimentos mais promissores são refinados e fica o melhor.
import { inSameCage } from './cages.js';
import { betterQuality, evaluateQuality } from './energy.js';
import { UNTANGLE } from './parameters.js';
import { bearing } from './plane.js';
import { refine } from './relaxation.js';

// Átomos do ramo que sai de `from` por `to`, ligação fora de anel.
function branchAtoms(drawing, from, to) {
  const branch = [to],
    seen = new Set([from, to]);
  for (let h = 0; h < branch.length; h++)
    for (const edge of drawing.neighbors[branch[h]])
      if (!seen.has(edge.to)) {
        seen.add(edge.to);
        branch.push(edge.to);
      }
  return branch;
}

function rotated(p, atoms, center, angle) {
  const c = Math.cos(angle),
    s = Math.sin(angle),
    o = p[center];
  return atoms.map(i => {
    const x = p[i].x - o.x,
      y = p[i].y - o.y;
    return [i, { ...p[i], x: o.x + x * c - y * s, y: o.y + x * s + y * c }];
  });
}

function mirrored(p, atoms, from, to) {
  const angle = 2 * bearing(p[from], p[to]),
    c = Math.cos(angle),
    s = Math.sin(angle),
    o = p[from];
  return atoms.map(i => {
    const x = p[i].x - o.x,
      y = p[i].y - o.y;
    // Espelhada, uma gaiola é vista do outro lado.
    const z = p[i].z === undefined ? {} : { z: -p[i].z };
    return [i, { x: o.x + x * c + y * s, y: o.y + x * s - y * c, ...z }];
  });
}

// Novas posições ([átomo, ponto]) de cada movimento possível. Os ramos de uma gaiola só se
// espelham: a direção da ligação é a da vista.
function* moves(drawing, branches) {
  const { cagesOf, p } = drawing;
  const isFixed = ({ from, to }) => inSameCage(cagesOf, from, to);
  for (const { from, to, atoms } of branches) {
    if (atoms.length > 1) yield mirrored(p, atoms, from, to);
    if (!isFixed({ from, to })) for (const angle of UNTANGLE.angles) yield rotated(p, atoms, from, angle);
  }
  for (const [k, first] of branches.entries())
    for (const second of branches.slice(k + 1)) {
      if (first.from !== second.from || isFixed(first) || isFixed(second)) continue;
      const turn = bearing(p[first.from], p[second.to]) - bearing(p[first.from], p[first.to]);
      yield [...rotated(p, first.atoms, first.from, turn), ...rotated(p, second.atoms, first.from, -turn)];
    }
}

// Melhora o desenho completo em drawing.p, até restarem `accepted` defeitos; devolve a sua qualidade.
export function untangle(drawing, initialQuality, accepted = 0) {
  const { component, neighbors, ringEdges, p } = drawing;
  let quality = initialQuality;
  if (quality.defects <= accepted || component.length > UNTANGLE.maxAtoms) return quality;
  const branches = component.flatMap(from =>
    neighbors[from]
      .filter(({ id }) => !ringEdges.has(id))
      .map(({ to }) => ({ from, to, atoms: branchAtoms(drawing, from, to) }))
      // Mover um lado ou o outro de uma ligação dá o mesmo desenho: basta o menor.
      .filter(({ atoms }) => 2 * atoms.length <= component.length)
  );
  const place = entries => entries.forEach(([i, q]) => (p[i] = q));
  for (let round = 0; round < UNTANGLE.rounds && quality.defects > accepted; round++) {
    const current = component.map(i => [i, p[i]]);
    const candidates = [];
    for (const entries of moves(drawing, branches)) {
      place(entries);
      candidates.push({ entries, quality: evaluateQuality(drawing.energy, p) });
      place(current);
    }
    candidates.sort((a, b) => a.quality.defects - b.quality.defects || a.quality.energy - b.quality.energy);
    let best = null;
    for (const { entries } of candidates.slice(0, UNTANGLE.refined)) {
      place(entries);
      const refinedQuality = refine(drawing, component);
      if (betterQuality(refinedQuality, best?.quality ?? quality))
        best = { quality: refinedQuality, entries: component.map(i => [i, p[i]]) };
      place(current);
    }
    if (!best) break;
    place(best.entries);
    quality = best.quality;
  }
  return quality;
}
