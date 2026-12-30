// O menu Exportar.
import { writeSMILES } from '../../modules/smiles-writer.js';
import { $, $$, copyText, setExpanded, toast } from '../dom.js';
import { createGifExport } from './gif3d.js';
import { createImage2DExport } from './image2d.js';
import { downloadHighQuality3DPng } from './image3d.js';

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
  // A escolha do fundo é um grupo de botões só, que aparece embaixo da imagem pedida: { button, exportImage, allowGray }.
  const backgroundChoice = $('#exportBackground');
  let pending = null;
  function askBackground(request) {
    if (pending) setExpanded(pending.button, backgroundChoice, false);
    pending = request;
    if (!request) return;
    backgroundChoice.querySelector('[data-background="gray"]').hidden = !request.allowGray;
    request.button.after(backgroundChoice);
    setExpanded(request.button, backgroundChoice, true);
  }
  function setExportMenu(open) {
    setExpanded($('#btnExport'), $('#exportMenu'), open);
    if (!open) askBackground(null);
    if (open && !$('#expGif').disabled) $('#gifStatus').textContent = '';
  }
  // Submenus 2D e 3D: abrir um fecha o outro.
  const exportGroups = $$('.export-group');
  for (const group of exportGroups)
    group.onclick = () => {
      const open = group.getAttribute('aria-expanded') !== 'true';
      askBackground(null);
      for (const other of exportGroups)
        setExpanded(other, $('#' + other.getAttribute('aria-controls')), other === group && open);
    };
  $('#btnExport').onclick = () => setExportMenu($('#exportMenu').hidden);
  document.addEventListener('pointerdown', event => {
    if (!$('#exportDropdown').contains(event.target)) setExportMenu(false);
  });
  function hasMolecule() {
    if (model.mol.atoms.length) return true;
    toast('Desenhe ou busque uma molécula antes de exportar.');
    return false;
  }
  /* Um item que exporta uma imagem, depois da escolha do fundo, que no 3D inclui o cinza (`allowGray`). O menu se fecha em
     seguida, a não ser com `keepOpen`. */
  function onImage(selector, action, { allowGray = false, keepOpen = false } = {}) {
    const button = $(selector);
    button.onclick = () => {
      if (pending?.button === button) askBackground(null);
      else if (hasMolecule())
        askBackground({
          button,
          allowGray,
          exportImage: background => {
            action(background);
            if (keepOpen) askBackground(null);
            else setExportMenu(false);
          }
        });
    };
  }
  for (const option of backgroundChoice.querySelectorAll('button'))
    option.onclick = () => pending?.exportImage(option.dataset.background);
  onImage('#expPng2', background => download2DPng(background));
  onImage('#expPng2Caption', background => download2DPng(background, { withCaption: true }));
  onImage('#expSvg2', download2DSvg);
  onImage('#expPng3', background => downloadHighQuality3DPng(viewer3D, 'molecula-3d.png', background), {
    allowGray: true
  });
  $('#expSmiles').onclick = () => {
    if (!hasMolecule()) return;
    const smiles = writeSMILES(model.mol);
    copyText(smiles, 'SMILES copiado: ' + smiles, 'Não foi possível copiar o SMILES.');
    setExportMenu(false);
  };
  // O menu fica aberto, para mostrar o andamento da gravação.
  const exportGif = createGifExport({
    canvas: canvas3D,
    model,
    viewer3D,
    loader,
    workerSource: gifWorkerSource
  });
  for (const [selector, vibrating] of [
    ['#expGif', false],
    ['#expGifVibrating', true]
  ])
    onImage(selector, background => exportGif(background, { vibrating }), {
      allowGray: true,
      keepOpen: true
    });
  return Object.freeze({ setExportMenu });
}
