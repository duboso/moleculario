// O nome IUPAC da estrutura do editor, calculado num worker próprio: dar nome a uma estrutura grande não trava o editor
// nem interrompe o cálculo 3D. Só um pedido de nome fica em andamento por vez. Se a estrutura mudar enquanto ele roda, o
// nome da atual é pedido quando ele terminar; e se o pedido já sem utilidade passar de NAME_RESTART_MS, o worker é
// recriado para não fazer o usuário esperar. A busca, que usa o mesmo worker, passa à frente do nome pela mesma regra.
import { mayHaveGeneralName } from '../modules/nomenclature/usual-names.js';
import { createWorkerClient } from '../modules/worker-client.js';
import { whenIdle } from './idle.js';

const NAME_RESTART_MS = 400,
  NAME_PENDING_NOTICE_MS = 200;
/* O tempo máximo de um pedido. As moléculas grandes levam até 2 s num computador, e várias vezes isso num celular; em
   algumas gaiolas, como o C₆₀, o cálculo não termina. */
const NAME_TIME_LIMIT_MS = 15000;
/* Um nome comum, com anel, amida e éster, que passa pelas partes mais usadas da leitura e da escrita. */
const WARM_UP_NAME = '4-acetamidobenzoato de etila';

export function createStructureNames(model, workerSource, { timeLimit = NAME_TIME_LIMIT_MS } = {}) {
  const client = createWorkerClient(workerSource, 'Falha na nomenclatura.');
  // O que a busca sabe da estrutura carregada: { name, iupac, source, signature }.
  let searched = null,
    iupacNameCache = null,
    iupacNameJob = null,
    // O pedido de nome que o worker está calculando, e o que a busca interrompeu: { signature, onReady }.
    runningJob = null,
    interrupted = null,
    iupacNoticeSignature = null,
    iupacNoticeTimer = 0;
  window.addEventListener('pagehide', () => client.dispose('A página foi fechada.'));
  const ask = (type, payload) => client.request(type, payload, { timeLimit });
  /* Um pedido da busca: espera o nome em andamento só até NAME_RESTART_MS, e depois o interrompe. Terminada a busca, o
     nome interrompido é pedido de novo, se a estrutura ainda for a mesma. */
  async function askFirst(type, payload) {
    const job = runningJob;
    if (job) {
      const wait = Math.max(0, job.started + NAME_RESTART_MS - performance.now());
      await Promise.race([job.promise.catch(() => {}), new Promise(resolve => setTimeout(resolve, wait))]);
      if (runningJob === job) client.restart('A busca passou à frente do nome.');
    }
    try {
      return await ask(type, payload);
    } finally {
      const resumed = interrupted;
      interrupted = null;
      if (resumed && model.signature() === resumed.signature) resumed.onReady();
    }
  }
  /* Lê um nome IUPAC: resolve com o grafo (ou null, se o nome não tem forma conhecida) e rejeita com a mensagem do leitor
     (error.refusal indica um nome inválido). */
  const parse = name => askFirst('parse', name);
  /* Os compostos conhecidos com uma fórmula (formula-index.js), e o nome de um grafo que não é o do editor. */
  const formula = text => askFirst('formula', text),
    nameOf = graph => askFirst('name', graph);
  /* Com a página já aberta e ociosa, carrega o worker e lê e escreve um nome, para que o primeiro nome do usuário não espere
     por isso. */
  const warmUp = () =>
    parse(WARM_UP_NAME)
      .then(graph => ask('name', graph))
      .catch(error => error.cancelled || console.error(error));
  whenIdle(warmUp);
  /* O que há de errado num nome que o leitor não lê: { message, start, end, label, suggestions }. */
  const explain = name => askFirst('explain', name);
  /* Os trechos do nome com os átomos de cada um, ou null se o leitor não o divide. */
  const parts = name => ask('parts', { name, graph: { atoms: model.mol.atoms, bonds: model.mol.bonds } });
  /* Os metadados da busca, se ainda são da estrutura de assinatura `signature`. */
  const metadataOf = signature => (searched?.signature === signature ? searched : null);
  /* O nome já conhecido da estrutura: o dos metadados (biblioteca) ou o já calculado; undefined se ainda não foi
     calculado. */
  function known(signature = model.signature()) {
    const metadata = metadataOf(signature);
    if (metadata && metadata.iupac && metadata.source !== 'parsed-name') return metadata.iupac;
    if (iupacNameCache && iupacNameCache.signature === signature) return iupacNameCache.name;
    return undefined;
  }
  /* O nome da estrutura atual (de assinatura `signature`): resolve com o nome, ou null quando não há
     nome no escopo do app; rejeita com error.cancelled se a estrutura mudar antes do cálculo. */
  function request(signature = model.signature()) {
    const name = known(signature);
    if (name !== undefined) return Promise.resolve(name);
    if (iupacNameJob && iupacNameJob.signature === signature) return iupacNameJob.promise;
    const previous = iupacNameJob,
      job = { signature, started: null, done: false };
    iupacNameJob = job;
    if (previous && previous.started !== null && !previous.done) {
      const wait = Math.max(0, previous.started + NAME_RESTART_MS - performance.now());
      setTimeout(() => {
        if (!previous.done && iupacNameJob !== previous) client.restart('Cálculo do nome substituído.');
      }, wait);
    }
    job.promise = (previous ? previous.promise.catch(() => {}) : Promise.resolve())
      .then(() => {
        if (iupacNameJob !== job || model.signature() !== signature)
          throw Object.assign(new Error('A estrutura mudou.'), { cancelled: true });
        job.started = performance.now();
        runningJob = job;
        return ask('name', { atoms: model.mol.atoms, bonds: model.mol.bonds });
      })
      .then(
        name => name || null,
        error => {
          if (error.cancelled) throw error;
          if (error.timedOut) job.timedOut = true;
          else console.error(error);
          return null;
        }
      )
      .then(name => {
        iupacNameCache = { signature, name, timedOut: !!job.timedOut };
        return name;
      })
      .finally(() => {
        job.done = true;
        if (runningJob === job) runningJob = null;
        if (iupacNameJob === job) iupacNameJob = null;
      });
    job.promise.catch(() => {});
    return job.promise;
  }
  /* O nome para mostrar: { name, pending, timedOut }. Se ainda não é conhecido, é pedido, e `onReady` é chamada quando ele chegar; o
     aviso "calculando" só aparece se a espera passar de NAME_PENDING_NOTICE_MS, para não piscar a cada edição. */
  function displayed(signature, onReady) {
    const name = known(signature);
    if (name !== undefined)
      return {
        name: name || '',
        pending: false,
        timedOut: !name && iupacNameCache?.signature === signature && iupacNameCache.timedOut
      };
    request(signature).then(
      () => {
        if (model.signature() === signature) onReady();
      },
      () => {
        // Interrompido pela busca, e não por uma edição.
        if (model.signature() === signature) interrupted = { signature, onReady };
      }
    );
    if (iupacNoticeSignature !== signature) {
      iupacNoticeSignature = signature;
      clearTimeout(iupacNoticeTimer);
      iupacNoticeTimer = setTimeout(() => {
        iupacNoticeTimer = 0;
        if (model.signature() === signature && known(signature) === undefined) onReady();
      }, NAME_PENDING_NOTICE_MS);
      return { name: '', pending: false };
    }
    return { name: '', pending: !iupacNoticeTimer };
  }
  /* O nome da estrutura na nomenclatura geral (nameInGeneralNomenclature): '' se não há ou
     enquanto não chega; `onReady` é chamada quando ela chegar. */
  let general = null;
  function generalForm(signature, name, onReady) {
    if (!name || !mayHaveGeneralName(name)) return '';
    if (general?.signature === signature) return general.name;
    const asked = (general = { signature, name: '' });
    ask('general', { atoms: model.mol.atoms, bonds: model.mol.bonds }).then(
      found => {
        asked.name = found || '';
        if (found && general === asked && model.signature() === signature) onReady();
      },
      error => {
        // Um pedido abandonado é refeito na próxima atualização.
        if (general === asked) general = null;
        if (!error.cancelled) console.error(error);
      }
    );
    return '';
  }
  function setMetadata(metadata) {
    searched = metadata ? { ...metadata, signature: model.signature() } : null;
  }
  return Object.freeze({
    parse,
    formula,
    nameOf,
    explain,
    parts,
    known,
    request,
    displayed,
    generalForm,
    metadataOf,
    setMetadata
  });
}
