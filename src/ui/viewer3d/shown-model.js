// A geometria mostrada no visualizador 3D, com a simetria dela.
import { EL } from '../../modules/elements.js';
import { buildBondAngleTriplets } from '../../modules/graph.js';
import { symmetryOf } from '../../modules/symmetry.js';
import { molecularShape } from '../../modules/vsepr.js';
import { $ } from '../dom.js';
import { symmetryPlane } from './symmetry-planes.js';

export function createShownModel(viewer, { potential, stopVibrations, setVibrationsDisabled, draw3 }) {
  const { V } = viewer;
  // Grupo pontual (legenda) e planos de simetria.
  function updateSymmetry(m) {
    V.symmetry = m ? symmetryOf(m.atoms) : null;
    V.symmetryPlanes = V.symmetry
      ? V.symmetry.mirrors.map(n => symmetryPlane(m.atoms, V.symmetry.center, n))
      : [];
    const available = V.symmetryPlanes.length > 0;
    $('#chkSymmetryPlanes').disabled = !available;
    $('#lblSymmetryPlanes').title = available
      ? 'Mostrar os planos de simetria da molécula (' + V.symmetryPlanes.length + ')'
      : V.symmetry && V.symmetry.group.includes('∞')
        ? 'A molécula tem infinitos planos de simetria'
        : 'A molécula não tem planos de simetria';
  }
  // Nome da geometria: a opção só existe em moléculas com um único átomo central. A escolha é lembrada para a próxima.
  function updateShape(m) {
    V.shape = m && molecularShape(m.atoms, m.bonds);
    const checkbox = $('#chkShapeName');
    checkbox.disabled = !V.shape;
    checkbox.checked = !!V.shape && V.showShapeName;
    $('#lblShapeName').title = V.shape
      ? 'Mostrar o nome da geometria molecular (VSEPR)'
      : 'Só em moléculas com um único átomo central, como CH₄ e SF₄';
  }
  function showAtoms(m) {
    V.atoms = V.restAtoms = m.atoms;
    V.bonds = m.bonds;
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
    $('#btnRelax3D').disabled = !m;
    setVibrationsDisabled(!m);
    updateSymmetry(m);
    updateShape(m);
    if (!m) {
      V.atoms = V.restAtoms = [];
      V.bonds = [];
      V.bondAngleTriplets = [];
      potential.turnOff();
      draw3();
      return;
    }
    showAtoms(m);
    if (V.potentialMode) potential.schedule();
  }
  /* Mostra uma geometria intermediária da relaxação, que não substitui a atual. */
  function setMol3Preview(m) {
    potential.discard();
    showAtoms(m);
  }
  return Object.freeze({ setMol3, setMol3Preview });
}
