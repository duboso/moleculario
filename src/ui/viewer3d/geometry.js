// O cálculo da geometria 3D depois de cada mudança: a rápida aparece logo, e a relaxação dela vem em seguida, com prévias.
//   viewer.geometryStatus   'idle', 'scheduled' ou 'running'
//   viewer.geometryRun      número do último cálculo pedido; um cálculo de número menor não vale mais
import { hasTransDoubleInSmallRing } from '../../modules/drawn-stereo.js';
import { isPlaceholder } from '../../modules/elements.js';
import { moleculeSeed } from '../../modules/graph.js';
import { modelWithWedges } from '../../modules/wedges.js';
import { $, toast } from '../dom.js';
import { createWaitNotice } from './wait-notice.js';

// A espera por outra mudança antes de calcular.
const SETTLE_MS = 220,
  // A relaxação que passa deste tempo é anunciada.
  RELAXING_NOTICE_MS = 500,
  RELAXING_NOTICE = 'Calculando estrutura…',
  // As partidas extras da relaxação, em que a molécula fica parada na tela até uma delas ser melhor.
  attemptNotice = (index, last) => `Procurando uma forma melhor… (${index} de ${last})`;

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

/* `lockControls(locked)`: desliga ou religa os controles do painel. */
export function createGeometry(
  viewer,
  { model, calculations, frames, menu, setMol3, setMol3Preview, lockControls }
) {
  const { V } = viewer,
    notice = createWaitNotice('Calculando 3D…', 'Modelo 3D pronto.');
  let t3 = 0,
    tNotice = 0,
    relaxingNotice = '';
  /* O rodapé da geometria mostrada: a sua simetria ou, com um grupo qualquer, o que a esfera dele quer dizer. */
  function describeGeometry() {
    const group = viewer.model?.atoms.find(({ el }) => isPlaceholder(el))?.el;
    $('#info3d').textContent = group
      ? `${group === '*' ? '*' : 'R'}: grupo qualquer, mostrado como uma esfera`
      : '';
    if (V.symmetry) appendPointGroup($('#info3d'), V.symmetry.group);
  }
  /* A relaxação suspende a rotação automática e desliga os controles. O aviso toma o lugar do rodapé, que é de antes dela. */
  function setRelaxing(active) {
    if (active === V.relaxing) return;
    V.relaxing = active;
    lockControls(active);
    clearTimeout(tNotice);
    relaxingNotice = active ? RELAXING_NOTICE : '';
    if (active) {
      frames.stopLoop();
      tNotice = setTimeout(() => {
        $('#info3d').textContent = '';
        $('#relaxingNotice').textContent = relaxingNotice;
      }, RELAXING_NOTICE_MS);
    } else {
      $('#relaxingNotice').textContent = '';
      frames.startLoop();
    }
  }
  /* Troca o texto do aviso, se ele já está na tela ou para quando aparecer. */
  function announceAttempt(index, last) {
    relaxingNotice = attemptNotice(index, last);
    if ($('#relaxingNotice').textContent) $('#relaxingNotice').textContent = relaxingNotice;
  }
  function setAutoRotation(active) {
    V.auto = active;
    if (active) frames.startLoop();
    else {
      frames.restartClock();
      frames.draw3();
    }
  }
  /* Abandona o cálculo pedido ou em andamento, cujo resultado não serve mais. */
  function abandonGeometry() {
    setRelaxing(false);
    clearTimeout(t3);
    t3 = 0;
    notice.stop();
    viewer.geometryRun++;
    viewer.geometryStatus = 'idle';
  }
  function schedule3D() {
    calculations.cancel('Cálculo geométrico substituído.');
    abandonGeometry();
    viewer.geometryStatus = 'scheduled';
    menu.setDisabled(true);
    $('#info3d').textContent = 'Calculando 3D…';
    notice.start();
    t3 = setTimeout(run3D, SETTLE_MS);
  }
  async function run3D() {
    const runId = ++viewer.geometryRun,
      revision = model.revision,
      isReplaced = () => runId !== viewer.geometryRun,
      // Um arrasto em andamento ou cancelado muda a molécula sem pedir outro cálculo.
      isOutdated = () => revision !== model.revision;
    viewer.geometryStatus = 'running';
    try {
      const drawn = modelWithWedges(model.mol, model.wedges()),
        randomSeed = moleculeSeed(drawn.atoms, drawn.bonds, true),
        fast = await calculations.run('geometry', { model: drawn, randomSeed }, { isLimited: true });
      if (isReplaced()) return;
      if (isOutdated()) return schedule3D();
      if (fast?.wrongConfiguration) {
        setMol3(null);
        const reason = hasTransDoubleInSmallRing(model.mol)
          ? 'A dupla E (trans) não cabe neste anel; o ciclo só existe com a dupla Z (cis)'
          : 'Não foi possível montar em 3D a configuração (R/S, E/Z) do desenho';
        $('#info3d').textContent = reason;
        notice.finish(reason);
        return;
      }
      setRelaxing(Boolean(fast));
      setMol3(fast);
      if (!fast) {
        notice.finish('');
        return describeGeometry();
      }
      const relaxed = await calculations.relax(
        { model: drawn, seed: fast, randomSeed },
        {
          onPreview: preview => {
            if (isReplaced()) return;
            if (isOutdated()) schedule3D();
            else setMol3Preview(preview);
          },
          onAttempt: (index, last) => {
            if (!isReplaced()) announceAttempt(index, last);
          }
        }
      );
      if (isReplaced()) return;
      if (isOutdated()) return schedule3D();
      setRelaxing(false);
      setMol3(relaxed.wrongConfiguration ? fast : relaxed);
      describeGeometry();
      notice.finish();
    } catch (err) {
      if (err.cancelled || isReplaced()) return;
      if (!err.timedOut) console.error(err);
      // Sem a relaxação, fica a geometria rápida.
      const kept = V.relaxing ? viewer.model : null;
      setRelaxing(false);
      setMol3(kept);
      notice.fail();
      const msg = err.timedOut
        ? 'O cálculo do 3D passou do tempo máximo'
        : (err && err.message) || 'Erro ao gerar 3D';
      $('#info3d').textContent = msg;
      toast(msg);
    } finally {
      if (!isReplaced()) viewer.geometryStatus = 'idle';
    }
  }
  return Object.freeze({ setAutoRotation, abandonGeometry, schedule3D, describeGeometry });
}
