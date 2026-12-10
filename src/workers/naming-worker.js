// Nomenclatura IUPAC fora da thread principal: dar nome à estrutura desenhada e ler um nome digitado.
// Mensagens: { id, type: 'name', payload: grafo } e { id, type: 'parse', payload: nome }.
// Respostas: { id, type: 'result', result } ou { id, type: 'error', message, refusal }, em que
// `refusal` indica uma recusa das regras (nome inválido), e não um defeito do código.
import { createNomenclature } from '../modules/nomenclature.js';
import { NomenclatureError } from '../modules/nomenclature/errors.js';

const nomenclature = createNomenclature();
const operations = {
  name: graph => nomenclature.nameMoleculeIUPAC(graph),
  parse: name => nomenclature.parseIUPACName(name)
};

self.onmessage = event => {
  const { id, type, payload } = event.data;
  try {
    const operation = operations[type];
    if (!operation) throw new Error('Operação de nomenclatura desconhecida.');
    self.postMessage({ id, type: 'result', result: operation(payload) });
  } catch (error) {
    const refusal = error instanceof NomenclatureError;
    if (!refusal) console.error(error);
    self.postMessage({
      id,
      type: 'error',
      message: (error && error.message) || 'Falha na nomenclatura.',
      refusal
    });
  }
};
