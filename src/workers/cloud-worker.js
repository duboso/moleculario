// A nuvem dos elétrons em segundo plano. Os orbitais e a densidade da última molécula ficam guardados: trocar as cores só pede outra
// superfície, e incluir os pares livres, outra densidade.
import { cloudMeshes, electronDensity } from '../modules/bonding-cloud/index.js';
import { valenceOrbitals } from '../modules/bonding-cloud/orbitals.js';
import { serve } from './serve.js';

let last = { molecule: 0 };

serve(
  {
    /* `molecule`: o número da molécula, que só muda com ela. */
    cloud({ molecule, parts, isSplit, hasLonePairs }, { transfer }) {
      if (last.molecule !== molecule) last = { molecule, orbitals: parts.map(valenceOrbitals) };
      if (last.density === undefined || last.hasLonePairs !== hasLonePairs) {
        last.density = electronDensity(last.orbitals, hasLonePairs);
        last.hasLonePairs = hasLonePairs;
      }
      const meshes = cloudMeshes(parts, last.density, isSplit);
      transfer(
        meshes
          .flatMap(({ positions, normals, indices, shares, free, carriers }) => [
            positions,
            normals,
            indices,
            shares,
            free,
            carriers.ids,
            carriers.weights
          ])
          .map(array => array.buffer)
      );
      return meshes;
    }
  },
  { failureMessage: 'Falha no cálculo da nuvem.' }
);
