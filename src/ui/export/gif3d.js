// Exportação de um GIF em que a molécula dá uma volta, parada ou vibrando em todos os modos. Durante a gravação, os
// controles 3D ficam bloqueados; no fim, o visualizador volta ao que mostrava.
import { PI } from '../../modules/constants.js';
import { mul, orth, rot3 } from '../../modules/math3d.js';
import { createWorkerClient } from '../../modules/worker-client.js';
import { $, downloadFile, toast } from '../dom.js';
import { atomsInAllModes } from '../viewer3d/vibrations.js';
import { frame3DPixels } from './frame3d.js';

const GIF_FPS = 24,
  GIF_TURNS = 1,
  GIF_TURN_SECONDS = 8.75;
const GIF_FRAME_COUNT = Math.round(GIF_FPS * GIF_TURNS * GIF_TURN_SECONDS),
  GIF_DURATION_SECONDS = GIF_FRAME_COUNT / GIF_FPS;

/* Num GIF, um pixel é opaco ou transparente: os que têm ao menos a opacidade SOLID_FROM (de 0 a 255) ficam com a cor deles
   sobre o branco. */
const SOLID_FROM = 26;
function hardenAlpha(rgba) {
  for (let i = 0; i < rgba.length; i += 4) {
    const alpha = rgba[i + 3];
    if (alpha === 255) continue;
    const solid = alpha >= SOLID_FROM;
    for (let k = i; k < i + 3; k++) rgba[k] = solid ? 255 - ((255 - rgba[k]) * alpha) / 255 : 0;
    rgba[i + 3] = solid ? 255 : 0;
  }
  return rgba;
}

export function createGifExport({ canvas, model: editorModel, viewer3D, loader, workerSource }) {
  const { viewer, frames, potential, navigation, computeModes, setControlsLocked, draw3 } = viewer3D,
    { V } = viewer;
  /* `background`: o fundo do GIF (frame3d.js); o da tela não muda. `vibrating`: se a molécula vibra enquanto
     gira. O mapa de potencial, que é da geometria parada, só aparece se ela não vibra. */
  async function exportGif(background, { vibrating }) {
    const buttons = [$('#expGif'), $('#expGifVibrating')],
      status = $('#gifStatus');
    if (buttons[0].disabled) return;
    const model = viewer.model;
    if (!model) return toast('Nenhum modelo 3D disponível');
    if (viewer.geometryStatus !== 'idle') return toast('Aguarde o cálculo da geometria 3D.');
    if (loader.busy) return toast('Aguarde o cálculo do layout 2D.');
    if (!vibrating && V.potentialMode && !V.potentialData)
      return toast('Aguarde o cálculo do mapa de potencial.');
    if (V.vibrating && !viewer.vibrationState) return toast('Aguarde o cálculo dos modos vibracionais.');
    if (V.vibrating && viewer.vibrationState.base !== model)
      return toast('A geometria 3D mudou; reinicie as vibrações antes de exportar.');
    const activeVibration = V.vibrating ? viewer.vibrationState : null,
      revision = editorModel.revision,
      runSerial = viewer.geometryRun;
    const exportControls = [$('#expPng2'), $('#expPng2Caption'), $('#expSvg2'), $('#expPng3'), ...buttons];
    const exportControlStates = exportControls.map(control => control.disabled);
    const canvasPointerEvents = canvas.style.pointerEvents,
      canvasTabIndex = canvas.tabIndex;
    const saved = {
      atoms: V.atoms,
      bonds: V.bonds,
      bondAngleTriplets: V.bondAngleTriplets,
      rad: V.rad,
      R: V.R,
      zoom: V.zoom,
      px: V.px,
      py: V.py,
      auto: V.auto,
      showDipoles: V.showDipoles,
      showBondAngles: V.showBondAngles,
      potentialMode: V.potentialMode,
      potentialData: V.potentialData,
      potScale: V.potScale,
      potDielectric: V.potDielectric,
      vibrating: V.vibrating,
      vibrationState: viewer.vibrationState,
      vibrationBase: viewer.vibrationBase,
      potentialLegendHidden: $('#potentialLegend').hidden,
      info: [...$('#info3d').childNodes].map(node => node.cloneNode(true)),
      s3w: viewer.target.w || 800,
      s3h: viewer.target.h || 600
    };
    const pendingPotential = saved.potentialMode && !saved.potentialData && !saved.vibrating;
    // Uma edição durante a gravação a interrompe.
    const requireSameGeometry = () => {
      if (viewer.model !== model || editorModel.revision !== revision || viewer.geometryRun !== runSerial)
        throw new Error('A geometria mudou durante a gravação.');
    };
    const encoder = createWorkerClient(workerSource, 'Falha no codificador de GIF.');
    exportControls.forEach(control => (control.disabled = true));
    setControlsLocked('gif', true);
    canvas.style.pointerEvents = 'none';
    canvas.tabIndex = -1;
    canvas.blur();
    navigation.releasePointers();
    status.textContent = vibrating ? 'Preparando modos vibracionais…' : 'Preparando a gravação…';
    try {
      if (pendingPotential) potential.cancel();
      frames.cancelAll();
      V.auto = false;
      V.vibrating = false;
      if (vibrating) {
        V.potentialMode = false;
        $('#potentialLegend').hidden = true;
      }

      let modesState = activeVibration;
      if (vibrating && !modesState) {
        V.vibrating = true;
        const modes = await computeModes(
          model,
          p => (status.textContent = 'Calculando modos vibracionais… ' + p + '%')
        );
        V.vibrating = false;
        if (!modes || !modes.length) throw new Error('Não foram encontrados modos vibracionais internos.');
        modesState = { base: model, modes };
      }
      await viewer3D.cloud.update();
      requireSameGeometry();

      const scale = 480 / Math.max(1, saved.s3w, saved.s3h);
      const width = Math.max(1, Math.round(saved.s3w * scale)),
        height = Math.max(1, Math.round(saved.s3h * scale));
      const gifTarget = viewer.renderer.create3DRenderTarget(width, height, width, height, 1, {
        willReadFrequently: true
      });
      const fps = GIF_FPS,
        frameCount = GIF_FRAME_COUNT,
        turns = GIF_TURNS;
      const sampleIndices = [...new Set([0, 0.25, 0.5, 0.75, 1].map(t => Math.round((frameCount - 1) * t)))],
        sampleFrames = new Map();
      const renderFrame = frame => {
        const previousAtoms = V.atoms,
          previousBonds = V.bonds,
          previousRotation = V.R;
        try {
          const elapsed = frame / fps;
          V.atoms = vibrating ? atomsInAllModes(modesState, elapsed) : V.restAtoms;
          V.bonds = model.bonds;
          const angle = (2 * PI * turns * frame) / frameCount;
          V.R = orth(mul(rot3(angle, 0), saved.R));
          return hardenAlpha(frame3DPixels(viewer3D, gifTarget, background).data);
        } finally {
          V.atoms = previousAtoms;
          V.bonds = previousBonds;
          V.R = previousRotation;
        }
      };
      for (let i = 0; i < sampleIndices.length; i++) {
        requireSameGeometry();
        sampleFrames.set(sampleIndices[i], renderFrame(sampleIndices[i]));
        status.textContent = 'Ajustando paleta de cores… amostra ' + (i + 1) + ' de ' + sampleIndices.length;
        await new Promise(resolve => setTimeout(resolve, 0));
      }
      const samples = sampleIndices.map(index => sampleFrames.get(index).buffer);
      await encoder.request('init', { width, height, samples, transparent: background === 'none' });
      for (let frame = 0; frame < frameCount; frame++) {
        requireSameGeometry();
        const rgba = sampleFrames.get(frame) || renderFrame(frame);
        sampleFrames.delete(frame);
        // O GIF conta o tempo em centésimos de segundo: o arredondamento é do instante de cada quadro, e não se acumula.
        const instant = k => Math.round((100 * k) / fps),
          delay = instant(frame + 1) - instant(frame);
        const acknowledged = encoder.request(
          'frame',
          { pixels: rgba.buffer, delay },
          { transfer: [rgba.buffer] }
        );
        if (frame % 8 === 0 || frame === frameCount - 1)
          status.textContent = 'Montando GIF… quadro ' + (frame + 1) + ' de ' + frameCount;
        await acknowledged;
        await new Promise(resolve => setTimeout(resolve, 0));
      }
      status.textContent = 'Finalizando o arquivo GIF…';
      const file = await encoder.request('finish');
      const turnLabel = GIF_TURNS === 1 ? 'volta' : 'voltas',
        durationLabel = GIF_DURATION_SECONDS.toLocaleString('pt-BR', {
          minimumFractionDigits: 2,
          maximumFractionDigits: 2
        });
      downloadFile(
        (vibrating ? 'molecula-vibrando-' : 'molecula-girando-') + GIF_TURNS + '-' + turnLabel + '.gif',
        new Blob([file], { type: 'image/gif' })
      );
      status.textContent =
        'GIF de ' +
        GIF_TURNS +
        ' ' +
        turnLabel +
        ' exportado (' +
        durationLabel +
        ' s; ' +
        GIF_FPS +
        ' fps).';
    } catch (error) {
      console.error(error);
      status.textContent = error.message || 'Não foi possível exportar o GIF.';
      toast(status.textContent);
    } finally {
      encoder.dispose('Gravação encerrada.');
      const sameModel = viewer.model === model && editorModel.revision === revision;
      Object.assign(V, {
        R: saved.R,
        zoom: saved.zoom,
        px: saved.px,
        py: saved.py,
        auto: saved.auto,
        showDipoles: saved.showDipoles,
        showBondAngles: saved.showBondAngles,
        vibrating: sameModel ? saved.vibrating : V.vibrating
      });
      if (sameModel) {
        Object.assign(V, {
          atoms: saved.atoms,
          bonds: saved.bonds,
          bondAngleTriplets: saved.bondAngleTriplets,
          rad: saved.rad,
          potentialMode: saved.potentialMode,
          potentialData: saved.potentialData,
          potScale: saved.potScale,
          potDielectric: saved.potDielectric
        });
        viewer.vibrationState = saved.vibrationState;
        viewer.vibrationBase = saved.vibrationBase;
        $('#potentialLegend').hidden = saved.potentialLegendHidden;
        $('#info3d').replaceChildren(...saved.info);
      } else if ($('#chkPotential').checked) {
        // A molécula mudou com o potencial suspenso pela gravação: ele volta para a nova, já ou quando a geometria chegar.
        if (V.potentialData || viewer.geometryStatus === 'idle') potential.setPotentialMode(true);
        else V.potentialMode = true;
      }
      setControlsLocked('gif', false);
      canvas.style.pointerEvents = canvasPointerEvents;
      canvas.tabIndex = canvasTabIndex;
      draw3();
      exportControls.forEach((control, index) => (control.disabled = exportControlStates[index]));
      if (sameModel && pendingPotential && V.potentialMode) potential.schedule();
      frames.startLoop();
    }
  }
  return exportGif;
}
