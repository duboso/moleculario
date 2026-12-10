// Cliente de um worker de pedido e resposta, criado a partir do código-fonte embutido no app.
// Cada pedido { id, type, payload } recebe uma resposta { id, type: 'result', result } ou
// { id, type: 'error', message, refusal }. O worker é criado no primeiro pedido e recriado depois de
// `restart` (que abandona os pedidos em andamento) ou de uma falha.
export function createWorkerClient(source, failureMessage) {
  let worker = null,
    url = null,
    nextId = 0;
  const pending = new Map();

  function rejectAll(reason, cancelled) {
    const requests = [...pending.values()];
    pending.clear();
    for (const request of requests) request.reject(Object.assign(new Error(reason), { cancelled }));
  }
  function start() {
    if (worker) return worker;
    if (typeof Worker === 'undefined') throw new Error('Este navegador não oferece trabalhadores locais.');
    if (!url) url = URL.createObjectURL(new Blob([source], { type: 'text/javascript' }));
    worker = new Worker(url);
    worker.onmessage = event => {
      const { id, type, result, message, refusal } = event.data,
        request = pending.get(id);
      if (!request) return;
      pending.delete(id);
      if (type === 'result') request.resolve(result);
      else request.reject(Object.assign(new Error(message || failureMessage), { refusal: !!refusal }));
    };
    worker.onerror = event => {
      event.preventDefault();
      restart(failureMessage, false);
    };
    return worker;
  }
  /* Resolve com o resultado; rejeita com o erro do worker (error.refusal) ou, se abandonado, com
     error.cancelled. */
  function request(type, payload) {
    return new Promise((resolve, reject) => {
      const id = ++nextId;
      pending.set(id, { resolve, reject });
      try {
        start().postMessage({ id, type, payload });
      } catch (error) {
        pending.delete(id);
        reject(error);
      }
    });
  }
  /* Encerra o worker; os pedidos em andamento são rejeitados (como cancelados, ou como falha). */
  function restart(reason, cancelled = true) {
    if (worker) worker.terminate();
    worker = null;
    rejectAll(reason, cancelled);
  }
  /* Encerra o worker e libera o código-fonte; um pedido posterior o recria. */
  function dispose(reason) {
    restart(reason);
    if (url) URL.revokeObjectURL(url);
    url = null;
  }
  return Object.freeze({ request, restart, dispose });
}
