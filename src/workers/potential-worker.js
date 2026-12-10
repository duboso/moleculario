// Cálculo do mapa de potencial eletrostático (cargas, nuvem e superfície) em segundo plano.
import { buildPotentialData } from '../modules/potential.js';

self.onmessage = event => {
  try {
    const result = buildPotentialData(event.data, value => self.postMessage({ type: 'progress', value }));
    self.postMessage({ type: 'result', result }, [
      result.charges.buffer,
      result.mesh.positions.buffer,
      result.mesh.normals.buffer,
      result.mesh.potentials.buffer,
      result.mesh.indices.buffer
    ]);
  } catch (error) {
    self.postMessage({ type: 'error', message: (error && error.message) || 'Falha no cálculo do MEP' });
  }
};
