// O menu Exportar.
import { writeSMILES } from '../../modules/smiles-writer.js';
import { $, $$, copyText, setExpanded, toast } from '../dom.js';
import { createImage2DExport } from './image2d.js';
import { downloadHighQuality3DPng } from './image3d.js';
import { createVibrationGifExport } from './vibration-gif.js';

export function bindExportMenu({
  canvas3D,
  model,
  editor2D,
  viewer3D,
  names,
  entry,
  loader,
  gifWorkerSource
}) {
  const { download2DSvg, download2DPng } = createImage2DExport({ model, editor2D, names, entry });
  function setExportMenu(open) {
    setExpanded($('#btnExport'), $('#exportMenu'), open);
    if (open && !$('#expGif').disabled) $('#gifStatus').textContent = '';
  }
  // Submenus 2D e 3D: abrir um fecha o outro.
  const exportGroups = $$('.export-group');
  for (const group of exportGroups)
    group.onclick = () => {
      const open = group.getAttribute('aria-expanded') !== 'true';
      for (const other of exportGroups)
        setExpanded(other, $('#' + other.getAttribute('aria-controls')), other === group && open);
    };
  $('#btnExport').onclick = () => setExportMenu($('#exportMenu').hidden);
  document.addEventListener('pointerdown', event => {
    if (!$('#exportDropdown').contains(event.target)) setExportMenu(false);
  });
  /* Um item do menu, que se fecha depois de escolhido. */
  const onChoose = (selector, action) =>
    ($(selector).onclick = () => {
      action();
      setExportMenu(false);
    });
  onChoose('#expPng2', () => download2DPng());
  onChoose('#expPng2Caption', () => download2DPng({ withCaption: true }));
  onChoose('#expSvg2', download2DSvg);
  onChoose('#expPng3', () => downloadHighQuality3DPng(viewer3D, 'molecula-3d.png'));
  $('#expSmiles').onclick = () => {
    if (!model.mol.atoms.length) return toast('Desenhe ou busque uma molécula antes de exportar.');
    const smiles = writeSMILES(model.mol);
    copyText(smiles, 'SMILES copiado: ' + smiles, 'Não foi possível copiar o SMILES.');
    setExportMenu(false);
  };
  // O menu fica aberto, para mostrar o andamento da gravação.
  $('#expGif').onclick = createVibrationGifExport({
    canvas: canvas3D,
    model,
    viewer3D,
    loader,
    workerSource: gifWorkerSource
  });
  return Object.freeze({ setExportMenu });
}
