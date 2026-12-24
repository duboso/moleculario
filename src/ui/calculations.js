// Os cálculos demorados do app (layout 2D, geometria 3D e vibrações) num worker. Só um roda por vez: um pedido novo
// abandona o anterior.
import { createWorkerClient } from '../modules/worker-client.js';

export function createCalculations(workerSource) {
  const client = createWorkerClient(workerSource, 'O cálculo local falhou.');
  window.addEventListener('pagehide', () => client.dispose('A página foi fechada.'));
  /* `kind`: 'layout', 'geometry' ou 'vibrations' (calculation-worker.js). */
  function run(kind, payload, onProgress) {
    client.cancel('Cálculo substituído por uma operação mais recente.');
    return client.request(kind, payload, { onProgress });
  }
  /* Abandona o cálculo em andamento, se houver (e se for do tipo dado). */
  const cancel = (reason, kind) => client.cancel(reason, kind);
  return Object.freeze({ run, cancel });
}
