// Cálculos em segundo plano do app: layout 2D, geometria 3D (cujo andamento traz a prévia da relaxação) e modos
// vibracionais.
import { createSeededRandom } from '../modules/graph.js';
import { layout2D, build3D } from '../modules/geometry.js';
import { buildVibrationalModes } from '../modules/vibrations.js';
import { serve } from './serve.js';

serve(
  {
    layout: ({ atoms, bonds }) => layout2D(atoms, bonds),
    geometry: ({ model, relax, seed, randomSeed }, { progress, isCancelled }) =>
      build3D(model, relax, seed, createSeededRandom(randomSeed), isCancelled, (preview, percent) =>
        progress({ preview, percent })
      ),
    async vibrations({ model }, { progress, isCancelled, transfer }) {
      const modes = await buildVibrationalModes(model, isCancelled, progress);
      if (modes) transfer(modes.map(mode => mode.disp.buffer));
      return modes;
    }
  },
  { failureMessage: 'Falha no cálculo local.' }
);
