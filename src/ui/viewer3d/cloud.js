// A nuvem dos elétrons: as malhas dela, calculadas num worker próprio enquanto a molécula já aparece.
import { createWorkerClient } from '../../modules/worker-client.js';
import { $, toast } from '../dom.js';
import { meshKind, shownCloud } from './bonding-cloud.js';
import { hasPairsInCloud } from './resonance.js';
import { createWaitNotice } from './wait-notice.js';

// O cálculo que passa deste tempo é anunciado.
const NOTICE_MS = 500,
  NOTICE = 'Calculando a nuvem…',
  FAILURE = 'Não foi possível calcular a nuvem dos elétrons.';

export function createCloud(viewer, workerSource, { draw3 }) {
  const { V } = viewer,
    client = createWorkerClient(workerSource, FAILURE),
    notice = createWaitNotice(NOTICE, 'Nuvem pronta.');
  window.addEventListener('pagehide', () => client.dispose('A página foi fechada.'));
  // O cálculo em andamento: { shown, kind, done }, com a nuvem de que ele é, o tipo de malha e a promessa do fim dele.
  let running = null,
    timer = 0,
    molecules = 0;
  /* A nuvem à mostra que ainda não tem as malhas, ou null. Uma geometria provisória não tem nuvem, e a de uma geometria que
     está para ser trocada não interessa mais. */
  function missing() {
    const shown = V.isProvisional || viewer.geometryStatus !== 'idle' ? null : shownCloud(V);
    return shown && !shown.meshes[meshKind(V)] && !shown.hasFailed ? shown : null;
  }
  function hideNotice() {
    clearTimeout(timer);
    const box = $('#relaxingNotice');
    if (box.textContent === NOTICE) box.textContent = '';
  }
  function stop() {
    running = null;
    hideNotice();
    notice.stop();
  }
  async function compute(shown, kind) {
    notice.start();
    timer = setTimeout(() => ($('#relaxingNotice').textContent = NOTICE), NOTICE_MS);
    try {
      shown.molecule ??= ++molecules;
      shown.meshes[kind] = await client.request('cloud', {
        molecule: shown.molecule,
        parts: shown.parts,
        isSplit: V.cloudColors === 'split',
        hasLonePairs: hasPairsInCloud(V)
      });
    } catch (error) {
      if (error.cancelled) {
        if (running?.shown === shown && running.kind === kind) stop();
        return;
      }
      console.error(error);
      shown.hasFailed = true;
      notice.fail();
      toast(FAILURE);
    }
    running = null;
    hideNotice();
    notice.finish();
    draw3();
  }
  /* Calcula as malhas que faltam e abandona as que deixaram de interessar. O cálculo não consulta cancelamentos: abandoná-lo é
     encerrar o worker. Devolve a promessa do fim do cálculo. */
  function update() {
    const shown = missing(),
      kind = meshKind(V);
    if (running && running.shown === shown && running.kind === kind) return running.done;
    if (running) {
      stop();
      client.restart('Cálculo da nuvem abandonado.');
    }
    if (!shown) return Promise.resolve();
    running = { shown, kind };
    running.done = compute(shown, kind);
    return running.done;
  }
  return Object.freeze({ update });
}
