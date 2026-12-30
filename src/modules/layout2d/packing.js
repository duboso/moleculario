// Arranjo de vários componentes (íons, misturas) em linhas, da esquerda para a direita.
import { COMPONENT_MARGIN, ROW_WIDTH_FACTOR } from './parameters.js';

// `drawings`: para cada componente, os átomos e os pontos (em comprimentos de
// ligação). Devolve os pontos de cada um no arranjo, na mesma ordem.
export function packComponents(drawings) {
  const placed = [];
  const boxes = drawings.map(({ points }) => {
    const xs = points.map(q => q.x),
      ys = points.map(q => q.y);
    const x0 = Math.min(...xs),
      y0 = Math.min(...ys);
    return { points, x0, y0, width: Math.max(...xs) - x0, height: Math.max(...ys) - y0 };
  });
  const margin = COMPONENT_MARGIN;
  const rowWidth = Math.max(
    ...boxes.map(d => d.width + margin),
    Math.sqrt(boxes.reduce((sum, d) => sum + (d.width + margin) * (d.height + margin), 0)) * ROW_WIDTH_FACTOR
  );
  let x = 0,
    y = 0,
    rowHeight = 0;
  for (const { points, x0, y0, width, height } of boxes) {
    if (x && x + width + margin > rowWidth) {
      x = 0;
      y += rowHeight + margin;
      rowHeight = 0;
    }
    const [dx, dy] = [x - x0, y - y0];
    placed.push(points.map(q => ({ ...q, x: q.x + dx, y: q.y + dy })));
    x += width + margin;
    rowHeight = Math.max(rowHeight, height);
  }
  return placed;
}
