// O mapa de potencial eletrostático: a superfície da molécula (surface.js) com o potencial das cargas, dos dipolos e dos
// quadrupolos dos átomos (charges.js) em cada ponto dela. Os parâmetros (parameters.js) foram ajustados a potenciais quânticos.
import { partialCharges } from './charges.js';
import { molecularSurface } from './surface.js';

/* Constante de Coulomb, em kcal·Å·mol⁻¹·e⁻²: N_A·e²/(4πε₀), com os valores do CODATA 2018 (referência completa nos
   créditos). */
const COULOMB = 332.06371;

/* O potencial, em kcal·mol⁻¹·e⁻¹, nos pontos de `positions` (x, y e z de cada um, em seguida). */
export function potentialAt(positions, { atoms }, { charges, poles }) {
  const potentials = new Float32Array(positions.length / 3);
  for (let k = 0; k < potentials.length; k++) {
    let sum = 0;
    for (let i = 0; i < atoms.length; i++) {
      const dx = positions[3 * k] - atoms[i].x,
        dy = positions[3 * k + 1] - atoms[i].y,
        dz = positions[3 * k + 2] - atoms[i].z,
        r2 = dx * dx + dy * dy + dz * dz,
        { axis, dipole, quadrupole } = poles[i],
        [ux, uy, uz] = axis,
        along = ux * dx + uy * dy + uz * dz,
        spread = (3 * along * along) / r2 - (ux * ux + uy * uy + uz * uz);
      sum += (charges[i] + (dipole * along + (quadrupole * spread) / 2) / r2) / Math.sqrt(r2);
    }
    potentials[k] = COULOMB * sum;
  }
  return potentials;
}
/* `radius`: o da esfera, em torno da origem, que contém a superfície; `unsupported`: os elementos sem parâmetros. */
export function buildPotentialData(model, onProgress = () => {}) {
  const partial = partialCharges(model),
    { mesh, radius } = molecularSurface(model, onProgress);
  return {
    charges: partial.charges,
    unsupported: partial.unsupported,
    radius,
    mesh: { ...mesh, potentials: potentialAt(mesh.positions, model, partial) }
  };
}
