// O cálculo da geometria 3D: rápido depois de cada edição e, a pedido, a relaxação com prévias.
//   viewer.geometryStatus   'idle', 'scheduled' ou 'running'
//   viewer.geometryRun      número do último cálculo pedido; um cálculo de número menor não vale mais
import { hasTransDoubleInSmallRing } from '../../modules/drawn-stereo.js';
import { moleculeSeed } from '../../modules/graph.js';
import { modelWithWedges } from '../../modules/wedges.js';
import { $, toast } from '../dom.js';

// Grupo pontual da geometria mostrada, em notação de Schoenflies (C₂ᵥ: "C" e o índice "2v").
function appendPointGroup(target, group) {
  if (!group) return;
  const symbol = document.createElement('span'),
    index = document.createElement('sub');
  symbol.title = 'Grupo pontual da geometria 3D mostrada';
  symbol.append(group[0]);
  index.textContent = group.slice(1);
  symbol.append(index);
  target.append((target.textContent ? ' · ' : '') + 'simetria ', symbol);
}

export function createGeometry(
  viewer,
  { model, calculations, frames, menu, setMol3, setMol3Preview, stopVibrations }
) {
  const { V } = viewer;
  let t3 = 0,
    tRelax3D = 0,
    autoRotationAfterRelax = null;
  /* A relaxação suspende a rotação automática, que volta quando ela termina. */
  function setRelaxing(active) {
    if (active) {
      if (autoRotationAfterRelax === null) autoRotationAfterRelax = V.auto;
      V.relaxing = true;
      V.auto = false;
      frames.stopLoop();
    } else {
      V.relaxing = false;
      if (autoRotationAfterRelax !== null) {
        V.auto = autoRotationAfterRelax;
        autoRotationAfterRelax = null;
      }
      if (V.auto) frames.startLoop();
    }
  }
  function setAutoRotation(active) {
    if (V.relaxing) {
      autoRotationAfterRelax = active;
      return;
    }
    V.auto = active;
    if (active) frames.startLoop();
    else {
      frames.restartClock();
      frames.draw3();
    }
  }
  /* Abandona o cálculo pedido ou em andamento, cujo resultado não serve mais. */
  function abandonGeometry() {
    if (V.relaxing) setRelaxing(false);
    clearTimeout(t3);
    t3 = 0;
    clearTimeout(tRelax3D);
    tRelax3D = 0;
    viewer.geometryRun++;
    viewer.geometryStatus = 'idle';
  }
  function schedule3D() {
    calculations.cancel('Cálculo geométrico substituído.');
    abandonGeometry();
    viewer.geometryStatus = 'scheduled';
    $('#btnRelax3D').disabled = true;
    menu.setDisabled(true);
    $('#info3d').textContent = 'Calculando 3D…';
    t3 = setTimeout(() => run3D(false), 220);
  }
  async function run3D(relax = false) {
    const runId = ++viewer.geometryRun,
      revision = model.revision;
    viewer.geometryStatus = 'running';
    setRelaxing(relax);
    if (relax) {
      menu.setDisabled(true);
    }
    try {
      const drawn = modelWithWedges(model.mol, model.wedges());
      const seed = relax ? viewer.model : null,
        m = await calculations.run(
          'geometry',
          { model: drawn, relax, seed, randomSeed: moleculeSeed(drawn.atoms, drawn.bonds, true) },
          ({ preview, percent }) => {
            if (runId !== viewer.geometryRun || revision !== model.revision) return;
            setMol3Preview(preview);
            $('#info3d').textContent =
              'Relaxando geometria 3D… ' +
              percent +
              '%' +
              (V.potentialMode ? ' · MEP recalculado ao final' : '');
          }
        );
      if (runId !== viewer.geometryRun) return;
      if (revision !== model.revision) {
        setRelaxing(false);
        if (viewer.model) setMol3(viewer.model);
        else $('#btnRelax3D').disabled = true;
        return;
      }
      setRelaxing(false);
      if (m?.wrongConfiguration) {
        setMol3(null);
        $('#info3d').textContent = hasTransDoubleInSmallRing(model.mol)
          ? 'A dupla E (trans) não cabe neste anel; o ciclo só existe com a dupla Z (cis)'
          : 'Não foi possível montar em 3D a configuração (R/S, E/Z) do desenho';
        return;
      }
      setMol3(m);
      const summary = m && relax ? 'relaxada' : '';
      $('#info3d').replaceChildren(summary);
      if (m && V.symmetry) appendPointGroup($('#info3d'), V.symmetry.group);
    } catch (err) {
      if (err.cancelled || runId !== viewer.geometryRun) return;
      setRelaxing(false);
      console.error(err);
      if (!relax) setMol3(null);
      else {
        $('#btnRelax3D').disabled = !viewer.model;
        menu.setDisabled(!viewer.model);
      }
      const msg = (err && err.message) || 'Erro ao gerar 3D';
      $('#info3d').textContent = msg;
      toast(msg);
    } finally {
      if (runId === viewer.geometryRun) viewer.geometryStatus = 'idle';
    }
  }
  function relax() {
    if (!viewer.model) return;
    if (V.vibrating) stopVibrations();
    abandonGeometry();
    viewer.geometryStatus = 'scheduled';
    setRelaxing(true);
    $('#btnRelax3D').disabled = true;
    $('#info3d').textContent = 'Relaxando geometria 3D (até 10 s)…';
    tRelax3D = setTimeout(() => {
      tRelax3D = 0;
      run3D(true);
    }, 20);
  }
  return Object.freeze({ setRelaxing, setAutoRotation, abandonGeometry, schedule3D, relax });
}
