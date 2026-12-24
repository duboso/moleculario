// Exportação de um GIF em que a molécula vibra em todos os modos enquanto dá uma volta. Durante a gravação, os controles 3D
// ficam bloqueados; no fim, o visualizador volta ao que mostrava.
import { PI } from '../../modules/constants.js';
import { mul, orth, rot3 } from '../../modules/math3d.js';
import { createWorkerClient } from '../../modules/worker-client.js';
import { $, downloadFile, toast } from '../dom.js';
import { atomsInAllModes } from '../viewer3d/vibrations.js';

const GIF_FPS = 20,
  GIF_TURNS = 1,
  GIF_TURN_SECONDS = 8.75;
const GIF_FRAME_COUNT = Math.round(GIF_FPS * GIF_TURNS * GIF_TURN_SECONDS),
  GIF_DURATION_SECONDS = GIF_FRAME_COUNT / GIF_FPS;

export function createVibrationGifExport({ canvas, model: editorModel, viewer3D, loader, workerSource }) {
  const { viewer, frames, potential, navigation, computeModes, draw3 } = viewer3D,
    { V } = viewer;
  async function exportVibrationGif() {
    const button = $('#expGif'),
      status = $('#gifStatus');
    if (button.disabled) return;
    const model = viewer.model;
    if (!model) return toast('Nenhum modelo 3D disponível');
    if (V.relaxing) return toast('Aguarde o fim do relaxamento 3D.');
    if (viewer.geometryStatus !== 'idle') return toast('Aguarde o cálculo da geometria 3D.');
    if (loader.busy) return toast('Aguarde o cálculo do layout 2D.');
    if (V.vibrating && !viewer.vibrationState) return toast('Aguarde o cálculo dos modos vibracionais.');
    if (V.vibrating && viewer.vibrationState.base !== model)
      return toast('A geometria 3D mudou; reinicie as vibrações antes de exportar.');
    const activeVibration = V.vibrating ? viewer.vibrationState : null,
      revision = editorModel.revision,
      runSerial = viewer.geometryRun;
    const exportControls = [$('#expPng2'), $('#expPng2Caption'), $('#expSvg2'), $('#expPng3'), button];
    const exportControlStates = exportControls.map(control => control.disabled);
    const viewerControls = $('.panel-3d .viewer-controls'),
      viewerControlsWasInert = viewerControls.inert,
      viewerControlsWasLocked = viewerControls.classList.contains('gif-export-lock');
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
      relaxing: V.relaxing,
      vibrating: V.vibrating,
      vibrationState: viewer.vibrationState,
      vibrationBase: viewer.vibrationBase,
      potentialControls: $('#potentialControls').style.display,
      potentialLegend: $('#potentialLegend').style.display,
      potentialDisabled: $('#chkPotential').disabled,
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
    const pausedAt = performance.now();
    const encoder = createWorkerClient(workerSource, 'Falha no codificador de GIF.');
    exportControls.forEach(control => (control.disabled = true));
    viewerControls.classList.add('gif-export-lock');
    viewerControls.inert = true;
    if (viewerControls.contains(document.activeElement)) document.activeElement.blur();
    canvas.style.pointerEvents = 'none';
    canvas.tabIndex = -1;
    canvas.blur();
    navigation.releasePointers();
    status.textContent = 'Preparando modos vibracionais…';
    try {
      if (pendingPotential) potential.cancel();
      frames.cancelAll();
      V.auto = false;
      V.relaxing = false;
      V.vibrating = false;
      V.potentialMode = false;
      $('#potentialLegend').style.display = 'none';

      let modesState = activeVibration;
      if (!modesState) {
        V.vibrating = true;
        const modes = await computeModes(
          model,
          p => (status.textContent = 'Calculando modos vibracionais… ' + p + '%')
        );
        V.vibrating = false;
        if (!modes || !modes.length) throw new Error('Não foram encontrados modos vibracionais internos.');
        modesState = { base: model, modes };
      }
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
          V.atoms = atomsInAllModes(modesState, elapsed);
          V.bonds = modesState.base.bonds;
          const angle = (2 * PI * turns * frame) / frameCount;
          V.R = orth(mul(rot3(angle, 0), saved.R));
          draw3(true, gifTarget);
          return gifTarget.context.getImageData(0, 0, width, height).data;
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
      await encoder.request('init', { width, height, samples });
      for (let frame = 0; frame < frameCount; frame++) {
        requireSameGeometry();
        const rgba = sampleFrames.get(frame) || renderFrame(frame);
        sampleFrames.delete(frame);
        const delay = Math.max(1, Math.round(100 / fps));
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
        'molecula-vibrando-' + GIF_TURNS + '-' + turnLabel + '.gif',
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
      if (sameModel && saved.vibrating && saved.vibrationState)
        saved.vibrationState.start += performance.now() - pausedAt;
      Object.assign(V, {
        R: saved.R,
        zoom: saved.zoom,
        px: saved.px,
        py: saved.py,
        auto: saved.auto,
        showDipoles: saved.showDipoles,
        showBondAngles: saved.showBondAngles,
        relaxing: sameModel ? saved.relaxing : V.relaxing,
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
        $('#potentialControls').style.display = saved.potentialControls;
        $('#potentialLegend').style.display = saved.potentialLegend;
        $('#chkPotential').disabled = saved.potentialDisabled;
        $('#info3d').replaceChildren(...saved.info);
      } else if ($('#chkPotential').checked) {
        // A molécula mudou com o potencial suspenso pela gravação: ele volta para a nova, já ou quando a geometria chegar.
        if (V.potentialData || viewer.geometryStatus === 'idle') potential.setPotentialMode(true);
        else V.potentialMode = true;
      }
      viewerControls.inert = viewerControlsWasInert;
      viewerControls.classList.toggle('gif-export-lock', viewerControlsWasLocked);
      canvas.style.pointerEvents = canvasPointerEvents;
      canvas.tabIndex = canvasTabIndex;
      draw3();
      exportControls.forEach((control, index) => (control.disabled = exportControlStates[index]));
      if (sameModel && pendingPotential && V.potentialMode) potential.schedule();
      frames.startLoop();
    }
  }
  return exportVibrationGif;
}
