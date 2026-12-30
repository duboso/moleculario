// Cliente de um worker, criado a partir do código-fonte embutido no app: o único jeito de o app usar workers. O outro
// lado do protocolo é src/workers/serve.js.
// Cada pedido { id, type, payload } recebe uma resposta { id, type: 'result', result } ou
// { id, type: 'error', message, refusal }, com avisos { id, type: 'progress', value } antes dela. { id, type: 'cancel' }
// diz ao worker que o resultado de um pedido não interessa mais. O worker é criado no primeiro pedido e recriado depois
// de `restart` ou de uma falha.
export function createWorkerClient(source, failureMessage) {
  let worker = null,
    url = null,
    nextId = 0;
  const pending = new Map();

  function start() {
    if (worker) return worker;
    if (typeof Worker === 'undefined') throw new Error('Este navegador não oferece trabalhadores locais.');
    if (!url) url = URL.createObjectURL(new Blob([source], { type: 'text/javascript' }));
    worker = new Worker(url);
    worker.onmessage = event => {
      const { id, type, value, result, message, refusal } = event.data,
        request = pending.get(id);
      if (!request) return;
      if (type === 'progress') {
        request.onProgress?.(value);
        return;
      }
      pending.delete(id);
      if (type === 'result') request.resolve(result);
      else request.reject(Object.assign(new Error(message || failureMessage), { refusal: !!refusal }));
    };
    worker.onerror = event => {
      event.preventDefault();
      console.error(event.message);
      stop(failureMessage, false);
    };
    return worker;
  }
  /* Resolve com o resultado; rejeita com o erro do worker (error.refusal) ou, se abandonado, com error.cancelled.
     `timeLimit`: em milissegundos; um pedido que passa dele rejeita com error.timedOut, e o worker é encerrado, porque
     um cálculo que não termina prenderia os seguintes.
     `transfer`: os buffers do pedido que passam para o worker em vez de serem copiados. */
  function request(type, payload, { onProgress = null, transfer = [], timeLimit = 0 } = {}) {
    return new Promise((resolve, reject) => {
      const id = ++nextId;
      let timer = 0;
      const settle = action => value => {
        clearTimeout(timer);
        action(value);
      };
      pending.set(id, { type, resolve: settle(resolve), reject: settle(reject), onProgress });
      if (timeLimit)
        timer = setTimeout(() => {
          pending.delete(id);
          reject(Object.assign(new Error('O cálculo passou do tempo máximo.'), { timedOut: true }));
          restart('O worker foi encerrado.');
        }, timeLimit);
      try {
        start().postMessage({ id, type, payload }, transfer);
      } catch (error) {
        pending.delete(id);
        settle(reject)(error);
      }
    });
  }
  function abandon(ids, reason, cancelled) {
    const requests = ids.map(id => pending.get(id));
    for (const id of ids) pending.delete(id);
    for (const request of requests) request.reject(Object.assign(new Error(reason), { cancelled }));
  }
  /* Abandona os pedidos em andamento (só os do tipo dado, se houver) e avisa o worker, que continua vivo. Serve para
     operações que consultam `isCancelled`; as outras só param com `restart`. */
  function cancel(reason, type = null) {
    const ids = [...pending.keys()].filter(id => !type || pending.get(id).type === type);
    for (const id of ids) worker?.postMessage({ id, type: 'cancel' });
    abandon(ids, reason, true);
  }
  function stop(reason, cancelled) {
    if (worker) worker.terminate();
    worker = null;
    abandon([...pending.keys()], reason, cancelled);
  }
  /* Encerra o worker e abandona os pedidos em andamento; um pedido posterior o recria. */
  function restart(reason) {
    stop(reason, true);
  }
  /* Encerra o worker e libera o código-fonte; um pedido posterior o recria. */
  function dispose(reason) {
    restart(reason);
    if (url) URL.revokeObjectURL(url);
    url = null;
  }
  return Object.freeze({ request, cancel, restart, dispose });
}
