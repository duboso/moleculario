// Cálculos em segundo plano do app: layout 2D, geometria 3D (com prévias durante a relaxação) e modos
// vibracionais. Cada pedido { type: 'run', id, kind, payload } pode ser cancelado por { type: 'cancel', id }.
import { createSeededRandom } from '../modules/graph.js';
import { layout2D, build3D } from '../modules/geometry.js';
import { buildVibrationalModes } from '../modules/vibrations.js';

const running = new Set();
const cancelled = new Set();

self.onmessage = event => {
  const message = event.data;
  if (message.type === 'cancel') {
    if (running.has(message.id)) cancelled.add(message.id);
    return;
  }
  if (message.type !== 'run') return;
  const { id, kind, payload } = message;
  const isCancelled = () => cancelled.has(id);
  running.add(id);
  (async () => {
    try {
      let result;
      if (kind === 'layout') result = layout2D(payload.atoms, payload.bonds);
      else if (kind === 'geometry') {
        result = await build3D(
          payload.model,
          payload.relax,
          payload.seed,
          createSeededRandom(payload.randomSeed),
          isCancelled,
          (model, progress) => {
            if (!isCancelled()) self.postMessage({ id, type: 'preview', model, progress });
          }
        );
      } else if (kind === 'vibrations') {
        result = await buildVibrationalModes(payload.model, isCancelled, value => {
          if (!isCancelled()) self.postMessage({ id, type: 'progress', value });
        });
      } else throw new Error('Cálculo local desconhecido.');
      if (!isCancelled()) {
        const transfer = kind === 'vibrations' && result ? result.map(mode => mode.disp.buffer) : [];
        self.postMessage({ id, type: 'result', result }, transfer);
      }
    } catch (error) {
      if (!isCancelled())
        self.postMessage({
          id,
          type: 'error',
          message: (error && error.message) || 'Falha no cálculo local.'
        });
    } finally {
      running.delete(id);
      cancelled.delete(id);
    }
  })();
};
