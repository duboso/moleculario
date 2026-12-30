// Lado do worker do protocolo descrito em src/modules/worker-client.js.
// `operations`: uma função por tipo de pedido, `(payload, task) => resultado` (ou uma promessa dele), em que `task` tem
//   progress(value)   avisa o andamento
//   isCancelled()     diz se o pedido foi abandonado; nesse caso, nada mais é enviado
//   transfer(buffers) buffers do resultado que passam para o app em vez de serem copiados
// `isRefusal(error)`: separa uma recusa esperada (nome inválido) de um defeito do código, que vai para o console.
export function serve(operations, { failureMessage, isRefusal = null }) {
  const running = new Set(),
    cancelled = new Set();

  self.onmessage = async event => {
    const { id, type, payload } = event.data;
    if (type === 'cancel') {
      if (running.has(id)) cancelled.add(id);
      return;
    }
    let buffers = [];
    const isCancelled = () => cancelled.has(id),
      reply = (message, transfer = []) => {
        if (!isCancelled()) self.postMessage({ id, ...message }, transfer);
      },
      task = {
        progress: value => reply({ type: 'progress', value }),
        isCancelled,
        transfer: list => (buffers = list)
      };
    running.add(id);
    try {
      const operation = operations[type];
      if (!operation) throw new Error(`Operação desconhecida: ${type}.`);
      const result = await operation(payload, task);
      reply({ type: 'result', result }, buffers);
    } catch (error) {
      const refusal = Boolean(isRefusal?.(error));
      if (isRefusal && !refusal) console.error(error);
      reply({ type: 'error', message: error?.message || failureMessage, refusal });
    } finally {
      running.delete(id);
      cancelled.delete(id);
    }
  };
}
