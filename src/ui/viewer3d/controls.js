// Botões e menus do painel 3D.
import { elementsWithoutCloud } from '../../modules/bonding-cloud/index.js';
import { symbolText } from '../../modules/elements.js';
import { buildBondAngleTriplets } from '../../modules/graph.js';
import { $, $$, joinTabOrder, setAvailable, setExpanded } from '../dom.js';
import { styleShowsLines } from './resonance.js';

const STYLE_NAMES = {
  bs: 'Bolas e bastões',
  sticks: 'Bastões',
  sf: 'Esferas (CPK)',
  wire: 'Fios',
  waves: 'Elétrons como ondas'
};
const CLOUD_COLORS = { one: 'Uma só', parts: 'Parte π colorida', split: 'σ e π separadas' };
const BG_MODES = ['dark', 'light', 'gray'],
  BG_NAMES = { dark: 'escuro', light: 'claro', gray: 'cinza' };
// Menus suspensos: [botão, painel].
const MENUS = {
  vibration: ['#btnVibrationMenu', '#vibrationPanel'],
  view: ['#btnViewMenu', '#viewPanel'],
  properties: ['#btnPropertiesMenu', '#propertiesPanel'],
  potential: ['#btnPotentialMenu', '#potentialPanel']
};

export function bindControls(viewer, { settings, potential, geometry, vibrations, draw3, resetView }) {
  const { V } = viewer,
    setStyleOptions = open => setExpanded($('#btnStyleMenu'), $('#styleOptions'), open),
    setCloudOptions = open => setExpanded($('#btnCloudColors'), $('#cloudColorOptions'), open),
    setMediumOptions = open => setExpanded($('#btnMediumMenu'), $('#mediumOptions'), open);
  /* Abre ou fecha um menu; os outros se fecham. */
  function set3DMenu(name, open) {
    for (const [key, [buttonSelector, panelSelector]] of Object.entries(MENUS)) {
      const active = key === name && open;
      setExpanded($(buttonSelector), $(panelSelector), active);
      $(buttonSelector).classList.toggle('on', active);
      if (key === 'view' && !active) {
        setStyleOptions(false);
        setCloudOptions(false);
      }
      if (key === 'potential' && !active) setMediumOptions(false);
    }
  }
  for (const [name, [button, panel]] of Object.entries(MENUS)) {
    $(button).onclick = () => set3DMenu(name, $(panel).hidden);
    joinTabOrder($(button), $(panel), () => set3DMenu(name, false));
  }
  document.addEventListener('pointerdown', ({ target }) => {
    if (!$('#btnStyleMenu').contains(target) && !$('#styleOptions').contains(target)) setStyleOptions(false);
    if (!$('#btnCloudColors').contains(target) && !$('#cloudColorOptions').contains(target))
      setCloudOptions(false);
    if (!$('#btnMediumMenu').contains(target) && !$('#mediumOptions').contains(target))
      setMediumOptions(false);
    if (
      !Object.values(MENUS)
        .flat()
        .some(selector => $(selector).contains(target))
    )
      set3DMenu(null, false);
  });

  // O estilo escolhido, que volta quando a molécula permite.
  let chosenStyle = Object.hasOwn(STYLE_NAMES, settings.get('style3D')) ? settings.get('style3D') : 'bs';
  /* O estilo à mostra, as opções dele e o que ele não mostra. */
  function syncStyle() {
    const unknown = elementsWithoutCloud(V.restAtoms, V.bonds),
      waves = $('[data-style-choice=waves]');
    waves.disabled = unknown.length > 0;
    waves.querySelector('.option-reason').textContent = unknown.length
      ? `Sem parâmetros para ${unknown.map(el => symbolText(el)).join(', ')}`
      : '';
    V.style = chosenStyle === 'waves' && unknown.length ? 'bs' : chosenStyle;
    $('#currentStyle').textContent = STYLE_NAMES[V.style];
    $$('[data-style-choice]').forEach(button =>
      button.setAttribute('aria-pressed', String(button.dataset.styleChoice === V.style))
    );
    $('#cloudControls').hidden = V.style !== 'waves';
    if (V.style !== 'waves') setCloudOptions(false);
    const hasLines = styleShowsLines(V.style);
    setAvailable(
      $('#chkResonance3D'),
      hasLines
        ? ''
        : V.style === 'waves'
          ? 'Os elétrons já estão na nuvem'
          : 'Só em estilos com as ligações à mostra'
    );
    $('#chkResonance3D').checked = V.showResonance && hasLines;
  }
  $('#btnStyleMenu').onclick = () => setStyleOptions($('#styleOptions').hidden);
  $$('[data-style-choice]').forEach(
    button =>
      (button.onclick = () => {
        chosenStyle = button.dataset.styleChoice;
        settings.set('style3D', chosenStyle);
        syncStyle();
        setStyleOptions(false);
        draw3();
      })
  );
  syncStyle();
  function syncCloudControls() {
    $('#currentCloudColors').textContent = CLOUD_COLORS[V.cloudColors];
    $$('[data-cloud-colors]').forEach(button =>
      button.setAttribute('aria-pressed', String(button.dataset.cloudColors === V.cloudColors))
    );
    const opacity = V.cloudOpacity[V.bg];
    $('#cloudOpacity').value = opacity;
    $('#cloudOpacityValue').textContent = Math.round(100 * opacity) + '%';
  }
  $('#btnCloudColors').onclick = () => setCloudOptions($('#cloudColorOptions').hidden);
  $$('[data-cloud-colors]').forEach(
    button =>
      (button.onclick = () => {
        V.cloudColors = button.dataset.cloudColors;
        syncCloudControls();
        setCloudOptions(false);
        draw3();
      })
  );
  $('#cloudOpacity').oninput = e => {
    V.cloudOpacity[V.bg] = +e.target.value;
    syncCloudControls();
    draw3();
  };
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
    // A moldura do foco muda com o fundo.
    button.dataset.bg = $('#c3d').dataset.bg = mode;
    button.title = label;
    button.setAttribute('aria-label', label);
  }
  $('#btnCycleBackground').onclick = () => {
    V.bg = BG_MODES[(BG_MODES.indexOf(V.bg) + 1) % BG_MODES.length];
    settings.set('background3D', V.bg);
    set3DMenu(null, false);
    syncBackgroundButton();
    syncCloudControls();
    draw3();
  };
  if (!BG_MODES.includes(V.bg)) V.bg = BG_MODES[0];
  syncBackgroundButton();
  syncCloudControls();
  $('#chkAuto').onchange = e => geometry.setAutoRotation(e.target.checked);
  $('#btnReset').onclick = () => {
    resetView();
    draw3();
  };
  /* O que não aparece junto com o mapa de potencial: ligar um lado desliga o outro, e desligar o mapa traz de volta o que
     ele escondeu. */
  const HIDDEN_BY_POTENTIAL = [
      ['#chkAngles', 'showBondAngles'],
      ['#chkDipoles', 'showDipoles'],
      ['#chkSymmetryPlanes', 'showSymmetryPlanes']
    ],
    // O que está ligado, mesmo que o mapa o esconda.
    chosen = Object.fromEntries(HIDDEN_BY_POTENTIAL.map(([, option]) => [option, V[option]]));
  function closePotential() {
    $('#chkPotential').checked = false;
    potential.setPotentialMode(false);
  }
  $('#chkPotential').onchange = e => {
    const shown = e.target.checked;
    // O mapa é da geometria parada, que volta antes de ele ser calculado.
    if (shown) vibrations.stopVibrations();
    potential.setPotentialMode(shown);
  };
  for (const [id, option] of HIDDEN_BY_POTENTIAL)
    $(id).onchange = e => {
      chosen[option] = e.target.checked;
      if (e.target.checked && V.potentialMode) return closePotential();
      syncWithPotential();
      draw3();
    };
  /* Os pares livres são uma opção comum ao 2D, que continua ligada lá enquanto o mapa os esconde aqui. */
  function syncLonePairs() {
    $('#chkLonePairs3D').checked = V.showLonePairs = settings.get('lonePairs') && !V.potentialMode;
  }
  /* O nome da geometria é desenhado embaixo do texto do alto, que pode ter mais de uma linha. */
  function measureTopNote() {
    const note = $('#info3d'),
      bottom = V.potentialMode && note.offsetHeight ? note.offsetTop + note.offsetHeight : 0;
    if (bottom === V.topNoteBottom) return;
    V.topNoteBottom = bottom;
    draw3();
  }
  new ResizeObserver(measureTopNote).observe($('#info3d'));
  /* O mapa foi ligado ou desligado: o que ele esconde e as opções dele, que só valem com ele ligado. */
  function syncWithPotential() {
    $('#potentialControls').disabled = !V.potentialMode;
    if (!V.potentialMode) setMediumOptions(false);
    $('#info3d').classList.toggle('at-top', V.potentialMode);
    measureTopNote();
    for (const [id, option] of HIDDEN_BY_POTENTIAL)
      $(id).checked = V[option] = chosen[option] && !V.potentialMode;
    V.bondAngleTriplets = V.showBondAngles ? buildBondAngleTriplets(V.atoms, V.bonds) : [];
    syncLonePairs();
  }
  $('#chkLonePairs3D').onchange = e => {
    const shown = e.target.checked;
    if (shown && V.potentialMode) closePotential();
    settings.set('lonePairs', shown);
  };
  settings.watch('lonePairs', () => {
    syncLonePairs();
    draw3();
  });
  syncLonePairs();
  $('#chkResonance3D').onchange = e => settings.set('resonance', e.target.checked);
  settings.watch('resonance', shown => {
    V.showResonance = shown;
    syncStyle();
    draw3();
  });
  $('#chkShapeName').onchange = e => {
    V.showShapeName = e.target.checked;
    draw3();
  };
  $('#potScale').oninput = e => {
    V.potScale = +e.target.value;
    potential.updatePotentialColors();
    draw3();
  };
  $('#chkColorBlindMap').checked = V.colorBlindMap;
  $('#chkColorBlindMap').onchange = e => {
    V.colorBlindMap = e.target.checked;
    settings.set('colorBlindMap', V.colorBlindMap);
    potential.updatePotentialColors();
    draw3();
  };
  $('#btnMediumMenu').onclick = () => setMediumOptions($('#mediumOptions').hidden);
  $$('[data-dielectric]').forEach(
    (button, i, buttons) =>
      (button.onclick = () => {
        V.potDielectric = +button.dataset.dielectric;
        $('#currentMedium').textContent = button.firstChild.data.trim();
        for (const other of buttons) other.setAttribute('aria-pressed', String(other === button));
        setMediumOptions(false);
        potential.updatePotentialColors();
        draw3();
      })
  );
  // Quem mantém os controles desligados: 'geometry' (a relaxação) ou 'gif' (a gravação).
  const locks = new Set();
  function setLocked(holder, locked) {
    if (locked) locks.add(holder);
    else locks.delete(holder);
    $('.panel-3d .viewer-controls').inert = locks.size > 0;
  }
  return Object.freeze({ set3DMenu, setLocked, syncStyle, syncWithPotential });
}
