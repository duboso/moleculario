// Botões e menus do painel 3D.
import { buildBondAngleTriplets } from '../../modules/graph.js';
import { $, $$, setExpanded } from '../dom.js';

const STYLE_NAMES = { bs: 'Bolas e bastões', sticks: 'Bastões', sf: 'Esferas (CPK)', wire: 'Fios' };
const BG_MODES = ['dark', 'light', 'gray'],
  BG_NAMES = { dark: 'escuro', light: 'claro', gray: 'cinza' };
// Menus suspensos: [botão, painel].
const MENUS = {
  vibration: ['#btnVibrationMenu', '#vibrationPanel'],
  view: ['#btnViewMenu', '#viewPanel'],
  properties: ['#btnPropertiesMenu', '#propertiesPanel']
};

export function bindControls(viewer, { menu, potential, geometry, draw3, resetView }) {
  const { V } = viewer,
    setStyleOptions = open => setExpanded($('#btnStyleMenu'), $('#styleOptions'), open);
  /* Abre ou fecha um menu; os outros se fecham. */
  function set3DMenu(name, open) {
    for (const [key, [buttonSelector, panelSelector]] of Object.entries(MENUS)) {
      const active = key === name && open;
      setExpanded($(buttonSelector), $(panelSelector), active);
      $(buttonSelector).classList.toggle('on', active);
      if (key === 'view' && !active) setStyleOptions(false);
      if (key === 'vibration' && !active) menu.setOpen(false);
    }
  }
  for (const [name, [button, panel]] of Object.entries(MENUS))
    $(button).onclick = () => set3DMenu(name, $(panel).hidden);
  document.addEventListener('pointerdown', ({ target }) => {
    if (!$('#btnStyleMenu').contains(target) && !$('#styleOptions').contains(target)) setStyleOptions(false);
    if (
      !Object.values(MENUS)
        .flat()
        .some(selector => $(selector).contains(target))
    )
      set3DMenu(null, false);
  });

  function syncStyleMenu() {
    $('#currentStyle').textContent = STYLE_NAMES[V.style];
    $$('[data-style-choice]').forEach(button =>
      button.setAttribute('aria-pressed', String(button.dataset.styleChoice === V.style))
    );
  }
  $('#btnStyleMenu').onclick = () => setStyleOptions($('#styleOptions').hidden);
  $$('[data-style-choice]').forEach(
    button =>
      (button.onclick = () => {
        V.style = button.dataset.styleChoice;
        syncStyleMenu();
        setStyleOptions(false);
        draw3();
      })
  );
  syncStyleMenu();
  $('#btnStereo').onclick = () => {
    V.stereo = !V.stereo;
    $('#btnStereo').setAttribute('aria-pressed', String(V.stereo));
    if (!V.stereo) viewer.renderer.releaseStereoTargets(viewer.target);
    draw3();
  };
  $('#chkH').onchange = e => {
    V.showH = e.target.checked;
    draw3();
  };
  $('#chkLab').onchange = e => {
    V.labels = e.target.checked;
    draw3();
  };
  function syncBackgroundButton() {
    const button = $('#btnCycleBackground'),
      mode = V.bg,
      next = BG_MODES[(BG_MODES.indexOf(mode) + 1) % BG_MODES.length];
    const label = 'Fundo ' + BG_NAMES[mode] + '; clique para alternar para ' + BG_NAMES[next];
    button.dataset.bg = mode;
    button.title = label;
    button.setAttribute('aria-label', label);
  }
  $('#btnCycleBackground').onclick = () => {
    V.bg = BG_MODES[(BG_MODES.indexOf(V.bg) + 1) % BG_MODES.length];
    set3DMenu(null, false);
    syncBackgroundButton();
    draw3();
  };
  syncBackgroundButton();
  $('#chkAuto').onchange = e => geometry.setAutoRotation(e.target.checked);
  $('#btnReset').onclick = () => {
    resetView();
    draw3();
  };
  // O que não aparece junto com a superfície do potencial: ligar um lado desliga o outro.
  const HIDDEN_BY_POTENTIAL = [
    ['#chkAngles', 'showBondAngles'],
    ['#chkDipoles', 'showDipoles'],
    ['#chkLonePairs3D', 'showLonePairs']
  ];
  $('#chkPotential').onchange = e => {
    if (e.target.checked) for (const [id, option] of HIDDEN_BY_POTENTIAL) $(id).checked = V[option] = false;
    potential.setPotentialMode(e.target.checked);
  };
  for (const [id, option] of HIDDEN_BY_POTENTIAL)
    $(id).onchange = e => {
      V[option] = e.target.checked;
      if (option === 'showBondAngles')
        V.bondAngleTriplets = V.showBondAngles ? buildBondAngleTriplets(V.atoms, V.bonds) : [];
      if (e.target.checked && $('#chkPotential').checked) {
        $('#chkPotential').checked = false;
        potential.setPotentialMode(false);
      } else draw3();
    };
  $('#chkShapeName').onchange = e => {
    V.showShapeName = e.target.checked;
    draw3();
  };
  $('#chkSymmetryPlanes').onchange = e => {
    V.showSymmetryPlanes = e.target.checked;
    draw3();
  };
  $('#potScale').oninput = e => {
    V.potScale = +e.target.value;
    potential.updatePotentialColors();
    draw3();
  };
  $('#potDielectric').onchange = e => {
    V.potDielectric = +e.target.value;
    potential.updatePotentialColors();
    draw3();
  };
  $('#btnRelax3D').onclick = geometry.relax;
  return Object.freeze({ set3DMenu });
}
