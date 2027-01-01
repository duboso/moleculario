// O mapa de potencial eletrostático: cargas parciais, nuvem e superfície, calculadas num worker próprio.
import { MAX_POTENTIAL_ATOMS } from '../../modules/constants.js';
import { isPlaceholder } from '../../modules/elements.js';
import { createWorkerClient } from '../../modules/worker-client.js';
import { $, toast } from '../dom.js';
import { potentialGradient } from './potential-surface.js';
import { createWaitNotice } from './wait-notice.js';

/* `describeGeometry()`: põe de volta no rodapé a descrição da geometria; `onModeChange()`: o mapa foi ligado ou desligado. */
export function createPotentialMap(viewer, workerSource, { draw3, describeGeometry, onModeChange }) {
  const { V } = viewer,
    client = createWorkerClient(workerSource, 'Falha no cálculo do potencial eletrostático.'),
    notice = createWaitNotice('Calculando o mapa de potencial…');
  window.addEventListener('pagehide', () => client.dispose('A página foi fechada.'));

  /* O cálculo não consulta cancelamentos: abandoná-lo é encerrar o worker, que também devolve a memória. */
  function cancel() {
    notice.stop();
    client.restart('Cálculo do potencial abandonado.');
  }
  const showLegend = visible => ($('#potentialLegend').hidden = !visible);
  /* Abandona o cálculo e o mapa pronto, que são de outra geometria. */
  function discard() {
    cancel();
    V.potentialData = null;
    if (V.potentialMode) showLegend(false);
  }
  /* Desliga o modo sem redesenhar. */
  function turnOff() {
    V.potentialData = null;
    V.potentialMode = false;
    onModeChange();
    $('#chkPotential').checked = false;
    showLegend(false);
  }
  function fail(message) {
    turnOff();
    notice.fail();
    $('#info3d').textContent = message;
    toast(message);
    draw3();
  }
  function updatePotentialColors() {
    $('#potentialLegend .pot-bar').style.background = potentialGradient(V);
    if (!V.potentialData) return;
    $('#potMin').textContent = '−' + V.potScale;
    $('#potMax').textContent = '+' + V.potScale;
    $('#potScaleValue').textContent = '±' + V.potScale;
  }
  async function schedule() {
    cancel();
    const model = viewer.model;
    if (!model || !V.potentialMode) return;
    if (model.atoms.some(({ el }) => isPlaceholder(el))) {
      fail('Com um grupo qualquer na estrutura, não há como calcular o mapa de potencial.');
      return;
    }
    if (model.atoms.length > MAX_POTENTIAL_ATOMS) {
      fail('O mapa de potencial eletrostático está limitado a ' + MAX_POTENTIAL_ATOMS + ' átomos.');
      return;
    }
    const showProgress = percent =>
      ($('#info3d').textContent = 'Calculando o mapa de potencial… ' + percent + '%');
    showProgress(0);
    notice.start();
    try {
      V.potentialData = await client.request('potential', model, { onProgress: showProgress });
    } catch (error) {
      if (!error.cancelled) fail(error.message);
      return;
    }
    // O worker só volta a ser preciso para outra geometria.
    cancel();
    updatePotentialColors();
    const { unsupported } = V.potentialData,
      warning = unsupported.length ? ` · sem parâmetros: ${unsupported.join(', ')}` : '';
    $('#info3d').textContent = `Potencial aproximado · ajustado a cálculos quânticos${warning}`;
    notice.finish(`Mapa de potencial pronto${warning}`);
    showLegend(true);
    draw3();
  }
  function setPotentialMode(enabled) {
    V.potentialMode = !!enabled;
    onModeChange();
    showLegend(V.potentialMode && V.potentialData);
    if (V.potentialMode && !V.potentialData) {
      schedule();
      return;
    }
    if (V.potentialMode) updatePotentialColors();
    else {
      cancel();
      if (viewer.model && viewer.geometryStatus === 'idle' && !V.vibrating) describeGeometry();
    }
    draw3();
  }
  return Object.freeze({ schedule, cancel, discard, turnOff, setPotentialMode, updatePotentialColors });
}
