// Um quadro do modelo 3D para as imagens exportadas, com o fundo escolhido: 'light', 'dark', 'gray' ou 'none' (sem fundo).

/* Desenha em `target` a vista atual, com a legenda do mapa de potencial, se ele estiver ligado. */
function drawFrame({ viewer: { V, renderer }, draw3 }, target, look) {
  const saved = { bg: V.bg, matte: V.matte, topNoteBottom: V.topNoteBottom };
  try {
    // O texto do alto não sai na imagem.
    Object.assign(V, { matte: null, ...look, topNoteBottom: 0 });
    draw3(true, target);
    if (V.potentialMode && V.potentialData) renderer.drawPotentialLegend(target);
  } finally {
    Object.assign(V, saved);
  }
}

/* O quadro, em ImageData. Sem fundo, ele é desenhado sobre o branco e sobre o preto: a diferença entre os dois é o quanto
   cada pixel deixa ver do fundo, e assim os contornos e os pares livres ficam translúcidos. As letras e os planos têm as cores
   do fundo claro. No anáglifo, em que cada canal é de um olho, vale o canal mais opaco. */
export function frame3DPixels(viewer3D, target, background) {
  const { width, height } = target.canvas,
    pixelsOf = look => {
      drawFrame(viewer3D, target, look);
      return target.context.getImageData(0, 0, width, height);
    };
  if (background !== 'none') return pixelsOf({ bg: background });
  const image = pixelsOf({ bg: 'light', matte: [255, 255, 255] }),
    onWhite = image.data,
    onBlack = pixelsOf({ bg: 'light', matte: [0, 0, 0] }).data;
  for (let i = 0; i < onWhite.length; i += 4) {
    const seeThrough = Math.max(
      0,
      Math.min(onWhite[i] - onBlack[i], onWhite[i + 1] - onBlack[i + 1], onWhite[i + 2] - onBlack[i + 2])
    );
    const alpha = 255 - seeThrough;
    for (let k = i; k < i + 3; k++) onWhite[k] = alpha ? ((onWhite[k] - seeThrough) * 255) / alpha : 0;
    onWhite[i + 3] = alpha;
  }
  return image;
}

/* O quadro num canvas: o próprio alvo ou, sem fundo, outro, que aceita transparência. */
export function frame3DCanvas(viewer3D, target, background) {
  if (background !== 'none') {
    drawFrame(viewer3D, target, { bg: background });
    return target.canvas;
  }
  const image = frame3DPixels(viewer3D, target, background),
    canvas = document.createElement('canvas');
  canvas.width = image.width;
  canvas.height = image.height;
  canvas.getContext('2d').putImageData(image, 0, 0);
  return canvas;
}
