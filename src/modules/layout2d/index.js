// Layout 2D de uma molécula a partir do grafo (átomos e ligações), em pixels.
//
// Etapas: análise do grafo (molecule.js); desenho de cada componente conexo
// (component.js), com um molde para cada sistema de anéis (ringsystems.js, rings.js),
// ramos (branches.js) e refinamento (relaxation.js), tudo decidido por um único
// modelo de energia (energy.js); orientação de cada componente (orientation.js);
// arranjo dos componentes (packing.js). O resultado é determinístico.
import { MAX_LAYOUT_ATOMS } from '../constants.js';
import { drawComponent } from './component.js';
import { analyzeMolecule } from './molecule.js';
import { orientComponent } from './orientation.js';
import { packComponents } from './packing.js';

export function layout2D(atoms, bonds) {
  const n = atoms.length;
  if (!n) return [];
  if (n > MAX_LAYOUT_ATOMS)
    throw new Error(
      'O layout 2D está limitado a ' + MAX_LAYOUT_ATOMS + ' átomos para manter a interface responsiva.'
    );
  const molecule = analyzeMolecule(atoms, bonds);
  // Cada componente é desenhado e orientado separadamente; depois são arranjados.
  const drawings = molecule.components.map(component => {
    const { points, mainChain } = drawComponent(molecule, component);
    return { component, points: orientComponent(molecule, component, points, mainChain) };
  });
  const positions = packComponents(n, drawings);
  return Array.from({ length: n }, (_, i) => ({ x: positions[2 * i], y: positions[2 * i + 1] }));
}
