// Cálculos em segundo plano do app: layout 2D, geometria 3D, cada partida da relaxação dela (cujo andamento é a prévia) e
// modos vibracionais.
import { createSeededRandom } from '../modules/graph.js';
import { layout2D, build3D, relaxationStart } from '../modules/geometry.js';
import { buildVibrationalModes } from '../modules/vibrations.js';
import { serve } from './serve.js';

serve(
  {
    layout: ({ atoms, bonds, perspective }) => layout2D(atoms, bonds, { perspective }),
    geometry: ({ model, randomSeed }, { isCancelled }) =>
      build3D(model, createSeededRandom(randomSeed), isCancelled),
    relaxation: ({ model, ...start }, { progress, isCancelled }) =>
      relaxationStart(model, start, isCancelled, progress),
    async vibrations({ model }, { progress, isCancelled, transfer }) {
      const modes = await buildVibrationalModes(model, isCancelled, progress);
      if (modes) transfer(modes.map(mode => mode.disp.buffer));
      return modes;
    }
  },
  { failureMessage: 'Falha no cálculo local.' }
);
