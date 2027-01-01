// Animação dos modos vibracionais: o cálculo no worker e a posição dos átomos a cada quadro.
//   viewer.vibrationBase    a geometria em repouso, desde o pedido
//   viewer.vibrationState   { base, modes, lastMode, last, phases, current }, quando os modos estão prontos: o modo escrito no
//                           rodapé, a hora do último quadro, as fases de todos os modos e o modo da vez
import { isPlaceholder } from '../../modules/elements.js';
import { $, toast } from '../dom.js';
import { createWaitNotice } from './wait-notice.js';

const OPEN_STRUCTURE = 'Com um grupo qualquer na estrutura, não há como calcular as vibrações.';
/* Os controles do menu. `reachTimes`: quantas vezes a amplitude do estado fundamental; `evenness`: de 0, as frequências na
   razão calculada, a 1, todas iguais à do modo mais rápido, que faz FASTEST oscilações por segundo; `speed`:
   quantas vezes mais depressa vão todos. */
const FASTEST = 2.6,
  reachTimes = () => +$('#vibReach').value,
  evenness = () => $('#vibPace').value / 100,
  speed = () => +$('#vibSpeed').value,
  hertz = mode => speed() * FASTEST * (mode.freq + (1 - mode.freq) * evenness()),
  startPhase = m => m * 2.399963229728653;

/* Os átomos deslocados da posição de repouso `base` por `shift(m)` vezes o deslocamento de cada modo m. */
function displaced(base, modes, shift) {
  const sum = new Float64Array(base.atoms.length * 3);
  modes.forEach((mode, m) => {
    const factor = shift(m) * mode.reach * reachTimes();
    if (factor) for (let k = 0; k < sum.length; k++) sum[k] += factor * mode.disp[k];
  });
  return base.atoms.map((a, i) => ({
    el: a.el,
    q: a.q || 0,
    x: a.x + sum[3 * i],
    y: a.y + sum[3 * i + 1],
    z: a.z + sum[3 * i + 2]
  }));
}

/* Os átomos no instante `elapsed` (s), com todos os modos superpostos. */
export const atomsInAllModes = ({ base, modes }, elapsed) =>
  displaced(base, modes, m => Math.sin(2 * Math.PI * hertz(modes[m]) * elapsed + startPhase(m)));

export function createVibrations(
  viewer,
  { menu, calculations, potential, setMol3, describeGeometry, abandonGeometry, frames }
) {
  const { V } = viewer,
    notice = createWaitNotice('Calculando modos vibracionais…');
  function updateVibrationFrame(now) {
    const s = viewer.vibrationState;
    if (!s || !V.vibrating) return false;
    // As fases avançam quadro a quadro, para que mover os controles não faça a molécula saltar.
    const step = Math.min(0.1, Math.max(0, now - (s.last ?? now)) / 1000);
    s.last = now;
    if (menu.mode === 'all') {
      s.phases ??= s.modes.map((_, m) => startPhase(m));
      s.modes.forEach((mode, m) => (s.phases[m] += 2 * Math.PI * hertz(mode) * step));
      V.atoms = displaced(s.base, s.modes, m => Math.sin(s.phases[m]));
      if (s.lastMode !== -2) {
        $('#info3d').textContent =
          'Superposição: todos os ' + s.modes.length + ' modos · harmônicos aproximados';
        s.lastMode = -2;
      }
    } else {
      // Cada modo dura o menor número de oscilações inteiras que passa de 1,6 s.
      s.current ??= { index: 0, time: 0, cycles: 0 };
      const { current } = s,
        before = Math.floor(current.cycles);
      current.time += step;
      current.cycles += hertz(s.modes[current.index]) * step;
      if (current.time >= 1.6 && Math.floor(current.cycles) > before)
        s.current = { index: (current.index + 1) % s.modes.length, time: 0, cycles: 0 };
      const { index, cycles } = s.current;
      V.atoms = displaced(s.base, s.modes, m => (m === index ? Math.sin(2 * Math.PI * cycles) : 0));
      if (index !== s.lastMode) {
        $('#info3d').textContent =
          'Modo vibracional ' + (index + 1) + ' / ' + s.modes.length + ' · harmônico aproximado';
        s.lastMode = index;
      }
    }
    V.bonds = s.base.bonds;
    return true;
  }
  function stopVibrations(restore = true) {
    if (!V.vibrating && !viewer.vibrationBase && !viewer.vibrationState) return;
    const base = viewer.vibrationBase;
    notice.stop();
    calculations.cancel('Vibrações interrompidas.', 'vibrations');
    viewer.vibrationState = null;
    viewer.vibrationBase = null;
    V.vibrating = false;
    menu.setShown(false);
    if (restore && base) {
      setMol3(base);
      describeGeometry();
    }
  }
  /* Os modos vibracionais de uma geometria; `onProgress` recebe a porcentagem. */
  const isOpen = model => model.atoms.some(({ el }) => isPlaceholder(el));
  const computeModes = async (model, onProgress) => {
    if (isOpen(model)) throw new Error(OPEN_STRUCTURE);
    return calculations.run('vibrations', { model }, { onProgress });
  };
  async function startVibrations() {
    if (!viewer.model) return;
    if (viewer.geometryStatus !== 'idle') {
      menu.setShown(false);
      return toast('Aguarde o cálculo da geometria 3D.');
    }
    if (isOpen(viewer.model)) {
      menu.setShown(false);
      return toast(OPEN_STRUCTURE);
    }
    if (V.vibrating) stopVibrations(true);
    const base = viewer.model;
    calculations.cancel('Cálculo substituído pelo cálculo dos modos vibracionais.');
    abandonGeometry();
    viewer.vibrationBase = base;
    V.vibrating = true;
    // O mapa é da geometria parada: ligar a vibração o desliga, e ligá-lo desliga a vibração (controls.js).
    potential.cancel();
    potential.turnOff();
    frames.draw3();
    $('#info3d').textContent = 'Calculando modos vibracionais…';
    notice.start();
    try {
      const modes = await computeModes(
        base,
        p => ($('#info3d').textContent = 'Calculando modos vibracionais… ' + p + '%')
      );
      if (!modes || !modes.length) {
        stopVibrations(true);
        toast('Não foram encontrados modos vibracionais internos.');
        return;
      }
      viewer.vibrationState = { base, modes, lastMode: -1 };
      notice.finish(`Animação de ${modes.length} modos vibracionais.`);
      frames.startLoop();
    } catch (err) {
      if (err.cancelled) return;
      console.error(err);
      stopVibrations(true);
      toast(err.message || 'Falha ao calcular os modos vibracionais.');
    }
  }
  function restartVibrationFrame() {
    if (!viewer.vibrationState || !V.vibrating) return;
    Object.assign(viewer.vibrationState, {
      lastMode: -1,
      last: undefined,
      phases: undefined,
      current: undefined
    });
    updateVibrationFrame(performance.now());
    frames.draw3();
  }
  function showSettings() {
    const reach = reachTimes(),
      pace = $('#vibPace').value,
      times = x => x.toLocaleString('pt-BR') + '×',
      show = (id, text) => {
        $(id + 'Value').textContent = text;
        $(id).setAttribute('aria-valuetext', text);
      };
    show('#vibReach', reach === 1 ? 'real' : times(reach));
    show('#vibPace', pace === '0' ? 'razão real' : pace + '% igualadas');
    show('#vibSpeed', times(speed()));
  }
  for (const id of ['#vibReach', '#vibPace', '#vibSpeed']) $(id).addEventListener('input', showSettings);
  showSettings();
  menu.onChange(mode => {
    if (mode === 'off') stopVibrations(true);
    else if (!V.vibrating) startVibrations();
    else restartVibrationFrame();
  });
  return Object.freeze({ stopVibrations, updateVibrationFrame, computeModes });
}
