// A geometria mostrada no visualizador 3D, com a simetria dela.
import { EL, isPlaceholder } from '../../modules/elements.js';
import { buildBondAngleTriplets } from '../../modules/graph.js';
import { symmetryOf } from '../../modules/symmetry.js';
import { molecularShape } from '../../modules/vsepr.js';
import { $, setAvailable } from '../dom.js';
import { symmetryPlane } from './symmetry-planes.js';

const NO_MOLECULE = 'Desenhe uma molécula';

/* `onMolecule`: chamada quando a molécula muda, antes do desenho. */
export function createShownModel(
  viewer,
  { potential, stopVibrations, setVibrationsDisabled, onMolecule, draw3 }
) {
  const { V } = viewer;
  // Grupo pontual (legenda) e planos de simetria.
  function updateSymmetry(m) {
    // A simetria depende do que está no lugar de um grupo qualquer.
    const isOpen = m?.atoms.some(({ el }) => isPlaceholder(el));
    V.symmetry = m && !isOpen ? symmetryOf(m.atoms) : null;
    V.symmetryPlanes = V.symmetry
      ? V.symmetry.mirrors.map(n => symmetryPlane(m.atoms, V.symmetry.center, n))
      : [];
    const count = V.symmetryPlanes.length,
      checkbox = $('#chkSymmetryPlanes');
    checkbox.closest('label').title =
      'Mostrar os planos de simetria da molécula' + (count ? ' (' + count + ')' : '');
    setAvailable(
      checkbox,
      count
        ? ''
        : !m
          ? NO_MOLECULE
          : isOpen
            ? 'Dependem do grupo qualquer'
            : V.symmetry?.group.includes('∞')
              ? 'A molécula tem infinitos planos'
              : 'A molécula não tem nenhum'
    );
  }
  // Nome da geometria: a opção só existe em moléculas com um único átomo central. A escolha é lembrada para a próxima.
  function updateShape(m) {
    V.shape = m && molecularShape(m.atoms, m.bonds);
    const checkbox = $('#chkShapeName');
    setAvailable(checkbox, V.shape ? '' : m ? 'Só com um único átomo central, como CH₄' : NO_MOLECULE);
    checkbox.checked = !!V.shape && V.showShapeName;
  }
  function showAtoms(m, isProvisional) {
    V.isProvisional = isProvisional;
    V.atoms = V.restAtoms = m.atoms;
    V.bonds = m.bonds;
    onMolecule();
    V.bondAngleTriplets = V.showBondAngles ? buildBondAngleTriplets(m.atoms, m.bonds) : [];
    let r = 0;
    for (const a of m.atoms) r = Math.max(r, Math.hypot(a.x, a.y, a.z) + (EL[a.el] || { rv: 1.7 }).rv);
    V.rad = Math.max(r, 2.5);
    draw3();
  }
  /* Troca a geometria; null esvazia o visualizador. */
  function setMol3(m) {
    if (V.vibrating) stopVibrations();
    potential.cancel();
    V.potentialData = null;
    viewer.model = m;
    setVibrationsDisabled(!m);
    updateSymmetry(m);
    updateShape(m);
    if (!m) {
      V.atoms = V.restAtoms = [];
      V.bonds = [];
      V.bondAngleTriplets = [];
      onMolecule();
      potential.turnOff();
      draw3();
      return;
    }
    showAtoms(m, V.relaxing);
    // O mapa espera a relaxação, que muda a geometria.
    if (V.potentialMode && !V.relaxing) potential.schedule();
  }
  /* Mostra uma geometria intermediária da relaxação, que não substitui a atual. */
  function setMol3Preview(m) {
    potential.discard();
    showAtoms(m, true);
  }
  return Object.freeze({ setMol3, setMol3Preview });
}
