import { downloadFile, toast } from '../dom.js';

export function downloadCanvasPng(canvas, name) {
  try {
    canvas.toBlob(blob => {
      if (!blob) {
        toast('Não foi possível exportar a imagem PNG.');
        return;
      }
      downloadFile(name, blob, 'image/png');
    }, 'image/png');
  } catch (error) {
    console.error(error);
    toast('Não foi possível exportar a imagem PNG.');
  }
}
