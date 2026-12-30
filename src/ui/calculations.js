// Os cálculos demorados do app (layout 2D, geometria 3D, relaxação e vibrações) num worker. Só um roda por vez: um pedido
// novo abandona o anterior. As partidas extras da relaxação são divididas com um segundo worker, se sobra um núcleo do
// processador para o resto do app; ele é criado na primeira vez em que faz falta.
import { RELAX } from '../modules/geometry3d/parameters.js';
import { relaxedModel } from '../modules/geometry3d/starts.js';
import { createWorkerClient } from '../modules/worker-client.js';

// Tempo máximo do layout 2D e da geometria 3D rápida. A relaxação e as vibrações mostram o andamento e têm limites próprios.
const TIME_LIMIT_MS = 15000;

/* `cores`: os núcleos virtuais do processador. */
export function createCalculations(
  workerSource,
  { timeLimit = TIME_LIMIT_MS, cores = navigator.hardwareConcurrency } = {}
) {
  const createClient = () => createWorkerClient(workerSource, 'O cálculo local falhou.'),
    client = createClient(),
    helper = cores > 2 ? createClient() : null;
  // Os layouts em andamento.
  const layouts = new Set();
  window.addEventListener('pagehide', () => {
    client.dispose('A página foi fechada.');
    helper?.dispose('A página foi fechada.');
  });
  /* Abandona o cálculo em andamento, se houver (e se for do tipo dado). O layout não consulta o worker enquanto roda: para
     não atrasar o próximo pedido, o worker é encerrado com ele. */
  function cancel(reason, kind = null) {
    if (layouts.size && (!kind || kind === 'layout')) client.restart(reason);
    else client.cancel(reason, kind);
    helper?.cancel(reason, kind);
  }
  /* `kind`: 'layout', 'geometry' ou 'vibrations' (calculation-worker.js). `isLimited`: se vale o tempo máximo; passado ele, a
     promessa rejeita com error.timedOut. */
  function run(kind, payload, { onProgress = null, isLimited = false } = {}) {
    cancel('Cálculo substituído por uma operação mais recente.');
    const request = client.request(kind, payload, { onProgress, timeLimit: isLimited ? timeLimit : 0 });
    if (kind !== 'layout') return request;
    layouts.add(request);
    return request.finally(() => layouts.delete(request));
  }
  /* Relaxa `seed`, a geometria rápida de `model`; `onPreview` recebe as geometrias intermediárias, e
     `onAttempt`, o número da partida extra em andamento e o da última (relaxedModel). */
  async function relax({ model, seed, randomSeed }, { onPreview, onAttempt }) {
    cancel('Cálculo substituído por uma operação mais recente.');
    const deadline = performance.now() + RELAX.maxDuration,
      timeLeft = () => deadline - performance.now(),
      startOn = worker => index =>
        worker.request(
          'relaxation',
          { model, seed, randomSeed, index, duration: timeLeft() },
          { onProgress: onPreview }
        ),
      relaxed = await relaxedModel([client, helper].filter(Boolean).map(startOn), {
        hasTime: () => timeLeft() > 0,
        onBest: onPreview,
        onAttempt
      });
    // Uma partida que ainda esteja em andamento não é mais necessária.
    cancel('A relaxação terminou.');
    return relaxed;
  }
  return Object.freeze({ run, relax, cancel });
}
