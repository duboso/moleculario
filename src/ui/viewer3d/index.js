// O visualizador 3D: junta o estado, o desenho, o cálculo da geometria e os controles do painel.
//   geometry.js       cálculo e relaxação               shown-model.js   a geometria mostrada e a simetria
//   cloud.js          nuvem dos elétrons
//   potential-map.js  potencial eletrostático           vibrations.js, vibration-menu.js   modos vibracionais
//   frames.js         quando redesenhar                 render.js        o desenho, com as suas partes
//   navigation.js, controls.js   entradas do usuário
import { identity3 } from '../../modules/math3d.js';
import { $ } from '../dom.js';
import { whenIdle } from '../idle.js';
import { cloudOf } from './bonding-cloud.js';
import { createCloud } from './cloud.js';
import { createFrames } from './frames.js';
import { createGeometry } from './geometry.js';
import { bindControls } from './controls.js';
import { bindNavigation } from './navigation.js';
import { createPotentialMap } from './potential-map.js';
import { createViewer3DRenderer } from './render.js';
import { hasPairsInCloud } from './resonance.js';
import { createShownModel } from './shown-model.js';
import { createVibrationMenu } from './vibration-menu.js';
import { createVibrations } from './vibrations.js';

/* A nota da nuvem, conforme as cores dela e se ela inclui os pares livres, e a de uma molécula em que não há o que mostrar. */
const CLOUD_NOTES = {
    one: 'nuvem: densidade aproximada dos elétrons das ligações',
    parts: 'nuvem: elétrons das ligações, com a parte π em magenta',
    split: 'nuvens: elétrons σ em azul e π em magenta (ampliada)',
    none: 'sem ligações covalentes, não há nuvem'
  },
  CLOUD_NOTES_WITH_PAIRS = {
    one: 'nuvem: densidade aproximada dos elétrons de valência (ligantes e pares livres)',
    parts: 'nuvem: elétrons de valência, com a parte π em magenta e os pares livres em cinza',
    split: 'nuvens: elétrons σ em azul, π em magenta (ampliada) e pares livres em cinza',
    none: 'não há nuvem para mostrar'
  };

/* `model`: a molécula do editor 2D, de onde sai a geometria; `settings`: as opções guardadas ou
   comuns aos dois painéis (storage.js). */
export function createViewer3D({
  canvas,
  model,
  settings,
  calculations,
  potentialWorkerSource,
  cloudWorkerSource
}) {
  const buffer = document.createElement('canvas'),
    // O canvas da tela, com o tamanho em px da página; as exportações usam outros alvos.
    target = {
      canvas,
      context: canvas.getContext('2d', { alpha: false }),
      buffer,
      bufferContext: buffer.getContext('2d'),
      surface: null,
      w: 0,
      h: 0,
      dpr: 1
    };
  // O que o desenho usa: a geometria na tela, a vista e as opções.
  const V = {
    atoms: [],
    bonds: [],
    bondAngleTriplets: [],
    rad: 3,
    R: identity3(),
    zoom: 1,
    px: 0,
    py: 0,
    style: 'bs',
    showH: true,
    labels: false,
    bg: settings.get('background3D'),
    matte: null,
    auto: false,
    showDipoles: false,
    showBondAngles: false,
    showSymmetryPlanes: false,
    showLonePairs: settings.get('lonePairs'),
    // A nuvem do estilo "Elétrons como ondas": o que já foi calculado (bonding-cloud.js), as cores ('one', 'parts' ou 'split') e
    // a opacidade em cada fundo.
    bondingCloud: null,
    cloudColors: 'one',
    cloudOpacity: { dark: 0.15, light: 0.35, gray: 0.35 },
    // Os átomos da geometria em repouso, de que `atoms` se afasta numa vibração.
    restAtoms: [],
    // As direções já calculadas dos pares livres (lone-pairs.js).
    lonePairs: null,
    // Se a linha da ressonância está ligada, e o que já foi calculado dela (resonance.js).
    showResonance: settings.get('resonance'),
    resonance: null,
    // A forma da VSEPR, só em moléculas com um único átomo central, e se o nome dela aparece.
    shape: null,
    showShapeName: false,
    symmetry: null,
    symmetryPlanes: [],
    potentialMode: false,
    // Até onde vai, em px, o texto que fica no alto com o mapa de potencial.
    topNoteBottom: 0,
    potentialData: null,
    potScale: 160,
    potDielectric: 1,
    // As cores do mapa que se distinguem também com daltonismo.
    colorBlindMap: settings.get('colorBlindMap'),
    relaxing: false,
    // Se a geometria mostrada ainda vai mudar com a relaxação, em andamento ou interrompida.
    isProvisional: false,
    vibrating: false,
    stereo: false
  };
  const viewer = {
    V,
    target,
    renderer: createViewer3DRenderer(V, target, () => draw3()),
    // A geometria calculada, que V.atoms deixa de ser durante uma prévia ou uma vibração.
    model: null,
    geometryStatus: 'idle',
    geometryRun: 0,
    vibrationState: null,
    vibrationBase: null
  };
  /* A nota do rodapé enquanto a nuvem aparece. */
  function describeCloud() {
    const footer = $('#info3d'),
      meshes = cloudOf(V)?.meshes,
      notes = hasPairsInCloud(V) ? CLOUD_NOTES_WITH_PAIRS : CLOUD_NOTES,
      note = meshes && V.atoms.length ? notes[meshes.length ? V.cloudColors : 'none'] : '';
    if ((footer.dataset.note ?? '') === note) return;
    if (note) footer.dataset.note = note;
    else delete footer.dataset.note;
  }
  function resetView() {
    V.R = identity3();
    V.zoom = 1;
    V.px = V.py = 0;
  }

  // As partes dependem umas das outras; as funções entre elas são resolvidas só quando chamadas.
  const menu = createVibrationMenu(),
    frames = createFrames(
      viewer,
      now => vibrations.updateVibrationFrame(now),
      () => {
        cloud.update();
        describeCloud();
      }
    ),
    { draw3 } = frames,
    cloud = createCloud(viewer, cloudWorkerSource, { draw3 }),
    potential = createPotentialMap(viewer, potentialWorkerSource, {
      draw3,
      describeGeometry: () => geometry.describeGeometry(),
      onModeChange: () => controls.syncWithPotential()
    }),
    { setMol3, setMol3Preview } = createShownModel(viewer, {
      potential,
      draw3,
      stopVibrations: () => vibrations.stopVibrations(false),
      setVibrationsDisabled: menu.setDisabled,
      onMolecule: () => controls.syncStyle()
    }),
    geometry = createGeometry(viewer, {
      model,
      calculations,
      frames,
      menu,
      setMol3,
      setMol3Preview,
      lockControls: locked => controls.setLocked('geometry', locked)
    }),
    vibrations = createVibrations(viewer, {
      menu,
      calculations,
      potential,
      setMol3,
      describeGeometry: geometry.describeGeometry,
      abandonGeometry: geometry.abandonGeometry,
      frames
    }),
    controls = bindControls(viewer, { settings, potential, geometry, vibrations, draw3, resetView }),
    navigation = bindNavigation(viewer, { canvas, draw3, resetView });
  whenIdle(viewer.renderer.prepareGpu);

  /* Interrompe o que estava em andamento na geometria anterior, depois de uma edição. */
  function interrupt() {
    if (V.vibrating) vibrations.stopVibrations();
    calculations.cancel('A estrutura foi alterada.');
    geometry.abandonGeometry();
  }
  return Object.freeze({
    viewer,
    frames,
    potential,
    cloud,
    navigation,
    draw3,
    resetView,
    interrupt,
    computeModes: vibrations.computeModes,
    abandonGeometry: geometry.abandonGeometry,
    schedule3D() {
      geometry.schedule3D();
      cloud.update();
    },
    set3DMenu: controls.set3DMenu,
    setControlsLocked: controls.setLocked
  });
}
