// Monta o app: cria as partes da interface, liga umas às outras e cuida do que é da página inteira (tamanho dos canvases,
// menus). A química fica em src/modules/; cada parte da interface, em src/ui/.
import {
  calculationWorkerSource,
  potentialWorkerSource,
  gifWorkerSource,
  namingWorkerSource
} from 'virtual:worker-sources';
import { createDrawnStereo } from './modules/drawn-stereo.js';
import { createCalculations } from './ui/calculations.js';
import { bindDialogs } from './ui/dialogs.js';
import { $, $$ } from './ui/dom.js';
import { createEditor2D } from './ui/editor2d/index.js';
import { createMolecule } from './ui/editor2d/molecule.js';
import { bindExportMenu } from './ui/export/menu.js';
import { createNameEntry } from './ui/name-entry.js';
import { bindSearch } from './ui/search.js';
import { createStructureLoader } from './ui/structure-loader.js';
import { createStructureNames } from './ui/structure-names.js';
import { createViewer3D } from './ui/viewer3d/index.js';

const canvas2D = $('#c2d'),
  canvas3D = $('#c3d'),
  model = createMolecule(),
  names = createStructureNames(model, namingWorkerSource),
  calculations = createCalculations(calculationWorkerSource),
  // E/Z das duplas a partir da posição dos átomos.
  drawnStereo = createDrawnStereo();

const editor2D = createEditor2D({
    canvas: canvas2D,
    model,
    names,
    changed,
    cleanUp: () => loader.cleanUp()
  }),
  viewer3D = createViewer3D({ canvas: canvas3D, model, calculations, potentialWorkerSource }),
  entry = createNameEntry({
    model,
    names,
    onHighlight: editor2D.highlight,
    // O nome pode cobrir parte do desenho: a molécula recém-enquadrada é enquadrada de novo.
    onNameKnown: () => {
      if (editor2D.view.refitForName()) editor2D.draw2D();
    }
  }),
  loader = createStructureLoader({ model, editor2D, viewer3D, names, entry, calculations, changed }),
  exports = bindExportMenu({ canvas3D, model, editor2D, viewer3D, names, entry, loader, gifWorkerSource });
bindSearch({ names, loader });
bindDialogs();

/* Atualiza tudo o que depende da molécula, depois de qualquer mudança nela.
   `doubleBonds`: 'update' depois de uma edição; 'load' para uma estrutura nova; 'accept' para manter as marcas E/Z. */
function changed({ reindexStructure = true, refreshInfo = true, doubleBonds = 'update' } = {}) {
  editor2D.view.forgetAwaitedName();
  loader.abandon();
  viewer3D.interrupt();
  model.revision++;
  if (reindexStructure) model.reindex();
  else model.updateRingCenters();
  editor2D.wedges.refreshManualStereoWedges();
  drawnStereo[doubleBonds](model.mol);
  editor2D.forgetSelection();
  editor2D.draw2D();
  if (refreshInfo) entry.updateInfo2D();
  viewer3D.schedule3D();
}

// Escape fecha o menu flutuante aberto (exportar, opções extras do 2D, menus do 3D) e devolve o foco ao seu botão.
document.addEventListener('keydown', event => {
  if (event.key !== 'Escape' || document.querySelector('dialog[open]')) return;
  const menus = [
    ['btnExport', 'exportMenu', () => exports.setExportMenu(false)],
    ['btnExtras', 'extrasPanel', () => editor2D.setExtrasPanel(false)],
    ['btnVibrationMenu', 'vibrationPanel', () => viewer3D.set3DMenu('vibration', false)],
    ['btnViewMenu', 'viewPanel', () => viewer3D.set3DMenu('view', false)],
    ['btnPropertiesMenu', 'propertiesPanel', () => viewer3D.set3DMenu('properties', false)]
  ];
  for (const [buttonId, panelId, close] of menus) {
    const panel = $('#' + panelId);
    if (!panel || panel.hidden) continue;
    const hadFocus = panel.contains(document.activeElement);
    close();
    if (hadFocus) $('#' + buttonId).focus();
    event.preventDefault();
  }
});

/* ================= Tamanho dos canvases ================= */
function resizeAll() {
  for (const [cv, S] of [
    [canvas2D, editor2D.view.S2],
    [canvas3D, viewer3D.viewer.target]
  ]) {
    const r = cv.parentElement.getBoundingClientRect();
    S.dpr = window.devicePixelRatio || 1;
    S.w = r.width;
    S.h = r.height;
    cv.width = Math.max(1, Math.round(r.width * S.dpr));
    cv.height = Math.max(1, Math.round(r.height * S.dpr));
  }
  entry.sizeEntryName();
  editor2D.view.fitIfPending();
  editor2D.draw2D();
  viewer3D.draw3();
}
let resizeFrame = 0;
const scheduleCanvasResize = () => {
  if (resizeFrame) return;
  resizeFrame = requestAnimationFrame(() => {
    resizeFrame = 0;
    resizeAll();
  });
};
let dprMediaQuery = null;
const watchDevicePixelRatio = () => {
  if (!window.matchMedia) return;
  if (dprMediaQuery) {
    if (dprMediaQuery.removeEventListener)
      dprMediaQuery.removeEventListener('change', handleDevicePixelRatioChange);
    else if (dprMediaQuery.removeListener) dprMediaQuery.removeListener(handleDevicePixelRatioChange);
  }
  dprMediaQuery = window.matchMedia('(resolution: ' + (window.devicePixelRatio || 1) + 'dppx)');
  if (dprMediaQuery.addEventListener) dprMediaQuery.addEventListener('change', handleDevicePixelRatioChange);
  else if (dprMediaQuery.addListener) dprMediaQuery.addListener(handleDevicePixelRatioChange);
};
const handleDevicePixelRatioChange = () => {
  scheduleCanvasResize();
  watchDevicePixelRatio();
};
window.addEventListener('resize', () => {
  scheduleCanvasResize();
  watchDevicePixelRatio();
});
watchDevicePixelRatio();
const canvasResizeObserver = new ResizeObserver(scheduleCanvasResize);
$$('main .canvaswrap').forEach(w => canvasResizeObserver.observe(w));
$$('.panel-switch-button').forEach(link =>
  link.addEventListener('click', event => {
    if (!window.matchMedia('(max-width:820px)').matches) return;
    event.preventDefault();
    document.body.classList.toggle('mobile-show-3d', link.getAttribute('href') === '#panel3d');
    scheduleCanvasResize();
  })
);
editor2D.refreshUI();
resizeAll();
