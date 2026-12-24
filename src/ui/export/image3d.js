// Exportação da vista 3D em PNG, em resolução maior que a da tela.
import { toast } from '../dom.js';
import { MAX_3D_EXPORT_RASTER } from '../viewer3d/render.js';
import { downloadCanvasPng } from './png.js';

export function downloadHighQuality3DPng({ viewer, draw3 }, name) {
  const { V, renderer } = viewer;
  if (viewer.geometryStatus !== 'idle') {
    toast('Aguarde o cálculo da geometria 3D.');
    return;
  }
  if (!viewer.model) {
    toast('Nenhum modelo 3D disponível para exportar.');
    return;
  }
  let exportCanvas = null,
    renderError = null;
  const exportWidth = viewer.target.w || 800,
    exportHeight = viewer.target.h || 600,
    exportDpr = viewer.target.dpr || window.devicePixelRatio || 1;
  const savedWidth = Math.max(1, Math.round(exportWidth * exportDpr)),
    savedHeight = Math.max(1, Math.round(exportHeight * exportDpr));
  const scale = Math.max(1, Math.min(2, MAX_3D_EXPORT_RASTER / Math.max(savedWidth, savedHeight, 1)));
  try {
    const target = renderer.create3DRenderTarget(
      savedWidth * scale,
      savedHeight * scale,
      exportWidth,
      exportHeight,
      exportDpr * scale
    );
    draw3(true, target);
    if (V.potentialMode && V.potentialData) renderer.drawPotentialLegend(target);
    exportCanvas = target.canvas;
  } catch (error) {
    renderError = error;
  }
  if (renderError) {
    console.error(renderError);
    toast('Não foi possível renderizar o PNG 3D em alta qualidade.');
    return;
  }
  downloadCanvasPng(exportCanvas, name);
}
