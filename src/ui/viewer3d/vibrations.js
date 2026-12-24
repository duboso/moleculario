// Animação dos modos vibracionais: o cálculo no worker e a posição dos átomos a cada quadro.
//   viewer.vibrationBase    a geometria em repouso, desde o pedido
//   viewer.vibrationState   { base, modes, start, lastMode }, quando os modos estão prontos
import { $, toast } from '../dom.js';

/* Os átomos no instante `elapsed` (s), com todos os modos superpostos. */
export function atomsInAllModes(s, elapsed) {
  const dim = s.base.atoms.length * 3,
    sum = new Float32Array(dim),
    amp = 0.12;
  for (let m = 0; m < s.modes.length; m++) {
    const mode = s.modes[m],
      phase = 2 * Math.PI * (0.8 + 1.8 * mode.freq) * elapsed + m * 2.399963229728653,
      factor = amp * Math.sin(phase),
      disp = mode.disp;
    for (let k = 0; k < dim; k++) sum[k] += factor * disp[k];
  }
  let maxAtom = 0;
  for (let i = 0; i < s.base.atoms.length; i++)
    maxAtom = Math.max(maxAtom, Math.hypot(sum[3 * i], sum[3 * i + 1], sum[3 * i + 2]));
  const scale = maxAtom > 0.32 ? 0.32 / maxAtom : 1;
  return s.base.atoms.map((a, i) => ({
    el: a.el,
    q: a.q || 0,
    x: a.x + scale * sum[3 * i],
    y: a.y + scale * sum[3 * i + 1],
    z: a.z + scale * sum[3 * i + 2]
  }));
}

export function createVibrations(
  viewer,
  { menu, calculations, potential, setMol3, setRelaxing, abandonGeometry, frames }
) {
  const { V } = viewer;
  function updateVibrationFrame(now) {
    const s = viewer.vibrationState;
    if (!s || !V.vibrating) return false;
    // A hora do quadro pode ser um pouco anterior ao clique que começou a animação.
    const elapsed = Math.max(0, now - s.start) / 1000,
      allModes = menu.mode === 'all';
    let modeIndex = -1;
    if (allModes) {
      V.atoms = atomsInAllModes(s, elapsed);
      if (s.lastMode !== -2) {
        $('#info3d').textContent =
          'Superposição: todos os ' + s.modes.length + ' modos · harmônicos aproximados';
        s.lastMode = -2;
      }
    } else {
      const duration = 1600;
      modeIndex = Math.floor((elapsed * 1000) / duration) % s.modes.length;
      const local = ((elapsed * 1000) % duration) / 1000,
        mode = s.modes[modeIndex];
      const amp = 0.28,
        phase = 2 * Math.PI * (0.8 + 1.8 * mode.freq) * local,
        factor = amp * Math.sin(phase);
      V.atoms = s.base.atoms.map((a, i) => ({
        el: a.el,
        q: a.q || 0,
        x: a.x + factor * mode.disp[3 * i],
        y: a.y + factor * mode.disp[3 * i + 1],
        z: a.z + factor * mode.disp[3 * i + 2]
      }));
      if (modeIndex !== s.lastMode) {
        $('#info3d').textContent =
          'Modo vibracional ' + (modeIndex + 1) + ' / ' + s.modes.length + ' · harmônico aproximado';
        s.lastMode = modeIndex;
      }
    }
    V.bonds = s.base.bonds;
    return true;
  }
  function stopVibrations(restore = true) {
    if (!V.vibrating && !viewer.vibrationBase && !viewer.vibrationState) return;
    const base = viewer.vibrationBase;
    calculations.cancel('Vibrações interrompidas.', 'vibrations');
    viewer.vibrationState = null;
    viewer.vibrationBase = null;
    V.vibrating = false;
    menu.setMode('off');
    $('#chkPotential').disabled = false;
    setRelaxing(false);
    if (restore && base) {
      setMol3(base);
      if (!V.potentialMode) $('#info3d').textContent = 'Geometria base restaurada';
    }
  }
  /* Os modos vibracionais de uma geometria; `onProgress` recebe a porcentagem. */
  const computeModes = (model, onProgress) => calculations.run('vibrations', { model }, onProgress);
  async function startVibrations() {
    if (!viewer.model) return;
    if (viewer.geometryStatus !== 'idle') {
      menu.setMode('off');
      return toast('Aguarde o cálculo da geometria 3D.');
    }
    if (V.vibrating) stopVibrations(true);
    const base = viewer.model;
    calculations.cancel('Cálculo substituído pelo cálculo dos modos vibracionais.');
    abandonGeometry();
    viewer.vibrationBase = base;
    V.vibrating = true;
    $('#chkPotential').disabled = true;
    potential.discard();
    frames.draw3();
    $('#info3d').textContent = 'Calculando modos vibracionais…';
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
      viewer.vibrationState = { base, modes, start: performance.now(), lastMode: -1 };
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
    viewer.vibrationState.start = performance.now();
    viewer.vibrationState.lastMode = -1;
    updateVibrationFrame(viewer.vibrationState.start);
    frames.draw3();
  }
  menu.onChoose(mode => {
    menu.setMode(mode);
    if (mode === 'off') stopVibrations(true);
    else if (!V.vibrating) startVibrations();
    else restartVibrationFrame();
  });
  return Object.freeze({ stopVibrations, updateVibrationFrame, computeModes });
}
