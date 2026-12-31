// A nuvem dos elétrons deslocalizados: a malha dela, calculada num worker próprio enquanto a molécula já aparece.
import { createWorkerClient } from '../../modules/worker-client.js';
import { $, toast } from '../dom.js';
import { shownResonance } from './resonance.js';
import { createWaitNotice } from './wait-notice.js';

// O cálculo que passa deste tempo é anunciado.
const NOTICE_MS = 500,
  NOTICE = 'Calculando a nuvem…',
  FAILURE = 'Não foi possível calcular a nuvem dos elétrons deslocalizados.';

export function createCloud(viewer, workerSource, { draw3 }) {
  const { V } = viewer,
    client = createWorkerClient(workerSource, FAILURE),
    notice = createWaitNotice(NOTICE, 'Nuvem pronta.');
  window.addEventListener('pagehide', () => client.dispose('A página foi fechada.'));
  // O cálculo em andamento: { shown, done }, com a ressonância de que ele é e a promessa do fim dele.
  let running = null,
    timer = 0;
  /* A ressonância à mostra que ainda não tem a malha, ou null. Uma geometria provisória não tem nuvem, e a de uma geometria que
     está para ser trocada não interessa mais. */
  function missing() {
    const shown = V.isProvisional || viewer.geometryStatus !== 'idle' ? null : shownResonance(V);
    return shown && !shown.mesh && !shown.hasFailed ? shown : null;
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
  async function compute(shown) {
    notice.start();
    timer = setTimeout(() => ($('#relaxingNotice').textContent = NOTICE), NOTICE_MS);
    try {
      shown.mesh = await client.request('cloud', shown.clouds);
    } catch (error) {
      if (error.cancelled) {
        if (running?.shown === shown) stop();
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
  /* Calcula a malha que falta e abandona a que deixou de interessar. O cálculo não consulta cancelamentos: abandoná-lo é
     encerrar o worker. Devolve a promessa do fim do cálculo. */
  function update() {
    const shown = missing();
    if (running?.shown === shown) return running.done;
    if (running) {
      stop();
      client.restart('Cálculo da nuvem abandonado.');
    }
    if (!shown) return Promise.resolve();
    running = { shown };
    running.done = compute(shown);
    return running.done;
  }
  return Object.freeze({ update });
}
