// Layout 2D de uma molécula a partir do grafo (átomos e ligações), em pixels.
//
// Etapas: análise do grafo (molecule.js) e, com pontes, numeração pela estrutura
// (atom-order.js); desenho de cada componente conexo (component.js), com um molde para cada
// sistema de anéis (ringsystems.js, rings.js), ramos (branches.js) e refinamento
// (relaxation.js), tudo decidido por um único modelo de energia (energy.js); orientação de
// cada componente (orientation.js); arranjo dos componentes, em linhas (packing.js) ou, nos
// sais, com os íons de carga oposta lado a lado (ions.js). O resultado é determinístico. Os
// átomos de uma gaiola em perspectiva (cages.js) e os dos sistemas com cruzamentos trazem
// também a profundidade z, positiva para o leitor.
import { BL, MAX_LAYOUT_ATOMS } from '../constants.js';
import { hasBridges, renumbered, structuralOrder } from './atom-order.js';
import { drawComponent } from './component.js';
import { arrangeSalt, isSalt } from './ions.js';
import { analyzeMolecule } from './molecule.js';
import { orientComponent } from './orientation.js';
import { packComponents } from './packing.js';
import { drawSandwich, findSandwiches } from './sandwich.js';

const inPixels = ({ x, y, z }) => ({
  x: x * BL,
  y: y * BL,
  ...(z !== undefined && { z: z * BL })
});

/* `perspective`: se os sistemas de anéis que não cabem bem no plano ganham profundidade. */
export function layout2D(atoms, bonds, { perspective = true } = {}) {
  const n = atoms.length;
  if (!n) return [];
  if (n > MAX_LAYOUT_ATOMS)
    throw new Error(
      'O layout 2D está limitado a ' + MAX_LAYOUT_ATOMS + ' átomos para manter a interface responsiva.'
    );
  const given = analyzeMolecule(atoms, bonds, perspective);
  if (!perspective || !hasBridges(given)) {
    const { positions, folded } = drawMolecule(given);
    if (!folded) return positions;
  }
  const order = structuralOrder(given),
    graph = renumbered(atoms, bonds, order),
    { positions: drawn } = drawMolecule(analyzeMolecule(graph.atoms, graph.bonds, perspective, true)),
    positions = [];
  order.forEach((i, k) => (positions[i] = drawn[k]));
  return positions;
}

// `folded`: se algum sistema de anéis sem pontes passa sobre si mesmo no plano.
function drawMolecule(molecule) {
  // Cada componente é desenhado e orientado separadamente; depois são arranjados.
  let isFolded = false,
    drawings = molecule.components.map(component => {
      const { points, mainChain, cage, folded } = drawComponent(molecule, component);
      isFolded ||= folded;
      return { component, points: orientComponent(molecule, component, points, mainChain, cage) };
    });
  // Um sanduíche entra no arranjo como um só componente.
  if (molecule.perspective) {
    const sandwiches = findSandwiches(molecule),
      layers = new Set(sandwiches.flatMap(({ metal, ligands }) => [metal, ...ligands.map(l => l.component)])),
      stacked = sandwiches.map(sandwich => drawSandwich(molecule, drawings, sandwich));
    if (stacked.length) drawings = [...stacked, ...drawings.filter((_, k) => !layers.has(k))];
  }
  const placed = isSalt(molecule.atoms, drawings)
      ? arrangeSalt(molecule, drawings)
      : packComponents(drawings),
    positions = [];
  drawings.forEach(({ component }, k) =>
    component.forEach((atom, i) => {
      positions[atom] = inPixels(placed[k][i]);
    })
  );
  return { positions, folded: isFolded };
}
