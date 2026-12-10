// Arranjo de vários componentes (íons, misturas) em linhas, da esquerda para a direita.
import { BL } from '../constants.js';
import { COMPONENT_MARGIN, ROW_WIDTH_FACTOR } from './parameters.js';

// `drawings`: para cada componente, os átomos e os pontos (em comprimentos de
// ligação). Devolve as posições em pixels, num vetor plano x0, y0, x1, y1…
export function packComponents(n, drawings) {
  const positions = new Float64Array(n * 2);
  const boxes = drawings.map(({ component, points }) => {
    const xs = points.map(q => q.x),
      ys = points.map(q => q.y);
    const x0 = Math.min(...xs),
      y0 = Math.min(...ys);
    return { component, points, x0, y0, width: Math.max(...xs) - x0, height: Math.max(...ys) - y0 };
  });
  const margin = COMPONENT_MARGIN;
  const rowWidth = Math.max(
    ...boxes.map(d => d.width + margin),
    Math.sqrt(boxes.reduce((sum, d) => sum + (d.width + margin) * (d.height + margin), 0)) * ROW_WIDTH_FACTOR
  );
  let x = 0,
    y = 0,
    rowHeight = 0;
  for (const { component, points, x0, y0, width, height } of boxes) {
    if (x && x + width + margin > rowWidth) {
      x = 0;
      y += rowHeight + margin;
      rowHeight = 0;
    }
    for (const [k, i] of component.entries()) {
      positions[2 * i] = (points[k].x - x0 + x) * BL;
      positions[2 * i + 1] = (points[k].y - y0 + y) * BL;
    }
    x += width + margin;
    rowHeight = Math.max(rowHeight, height);
  }
  return positions;
}
