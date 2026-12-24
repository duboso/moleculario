// O mapa de potencial eletrostático: cargas parciais, nuvem e superfície, calculadas num worker próprio.
import { MAX_MEP_ATOMS } from '../../modules/constants.js';
import { createWorkerClient } from '../../modules/worker-client.js';
import { $, toast } from '../dom.js';

export function createPotentialMap(viewer, workerSource, draw3) {
  const { V } = viewer,
    client = createWorkerClient(workerSource, 'Falha no cálculo do potencial eletrostático.');
  window.addEventListener('pagehide', () => client.dispose('A página foi fechada.'));

  /* O cálculo não consulta cancelamentos: abandoná-lo é encerrar o worker, que também devolve a memória. */
  const cancel = () => client.restart('Cálculo do potencial abandonado.');
  const showLegend = visible => ($('#potentialLegend').style.display = visible ? 'block' : 'none');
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
    $('#chkPotential').checked = false;
    $('#potentialControls').style.display = 'none';
    showLegend(false);
  }
  function fail(message) {
    turnOff();
    $('#info3d').textContent = message;
    toast(message);
    draw3();
  }
  function updatePotentialColors() {
    const data = V.potentialData;
    if (!data) return;
    $('#potMin').textContent = '−' + V.potScale;
    $('#potMax').textContent = '+' + V.potScale;
    $('#potScaleValue').textContent = '±' + V.potScale;
  }
  async function schedule() {
    cancel();
    const model = viewer.model;
    if (!model || !V.potentialMode) return;
    if (model.atoms.length > MAX_MEP_ATOMS) {
      fail('O mapa de potencial eletrostático está limitado a ' + MAX_MEP_ATOMS + ' átomos.');
      return;
    }
    const showProgress = percent =>
      ($('#info3d').textContent = 'Calculando cargas parciais e mapa MEP… ' + percent + '%');
    showProgress(0);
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
    $('#info3d').textContent = `MEP aproximado · PEOE–Gasteiger${warning}`;
    showLegend(true);
    draw3();
  }
  function setPotentialMode(enabled) {
    V.potentialMode = !!enabled;
    $('#potentialControls').style.display = V.potentialMode ? 'inline-flex' : 'none';
    showLegend(V.potentialMode && V.potentialData);
    if (V.potentialMode && !V.potentialData) {
      schedule();
      return;
    }
    if (V.potentialMode) updatePotentialColors();
    else cancel();
    draw3();
  }
  return Object.freeze({ schedule, cancel, discard, turnOff, setPotentialMode, updatePotentialColors });
}
