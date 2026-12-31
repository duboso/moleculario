// A malha da nuvem dos elétrons deslocalizados em segundo plano.
import { cloudMesh } from '../modules/delocalized-cloud.js';
import { serve } from './serve.js';

serve(
  {
    cloud(clouds, { transfer }) {
      const mesh = cloudMesh(clouds);
      transfer([mesh.positions, mesh.normals, mesh.indices].map(array => array.buffer));
      return mesh;
    }
  },
  { failureMessage: 'Falha no cálculo da nuvem.' }
);
