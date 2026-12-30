// Cálculo do mapa de potencial eletrostático (cargas, nuvem e superfície) em segundo plano.
import { buildPotentialData } from '../modules/potential/index.js';
import { serve } from './serve.js';

serve(
  {
    potential(model, { progress, transfer }) {
      const result = buildPotentialData(model, progress),
        { positions, normals, potentials, indices } = result.mesh;
      transfer([result.charges, positions, normals, potentials, indices].map(array => array.buffer));
      return result;
    }
  },
  { failureMessage: 'Falha no cálculo do mapa de potencial' }
);
