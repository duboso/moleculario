// Nomenclatura IUPAC fora da thread principal. Operações: `name`, o nome de um grafo; `general`, o nome dele na
// nomenclatura geral, quando há um para mostrar embaixo; `parse`, o grafo de um nome digitado; `formula`, os compostos
// conhecidos com uma fórmula; `explain`, o que há de errado num nome que não é lido; `parts`, os trechos de um nome com os
// átomos de cada um.
import { createFormulaIndex } from '../modules/formula-index.js';
import { createNomenclature } from '../modules/nomenclature.js';
import { NomenclatureError } from '../modules/nomenclature/errors.js';
import { serve } from './serve.js';

const nomenclature = createNomenclature(),
  compoundsOf = createFormulaIndex(nomenclature.parseIUPACName);

serve(
  {
    name: graph => nomenclature.nameMoleculeIUPAC(graph),
    general: graph => nomenclature.nameInGeneralNomenclature(graph),
    parse: name => nomenclature.parseIUPACName(name),
    formula: text => compoundsOf(text),
    explain: name => nomenclature.explainUnreadName(name),
    parts: ({ name, graph }) => nomenclature.namePartsIUPAC(name, graph)
  },
  { failureMessage: 'Falha na nomenclatura.', isRefusal: error => error instanceof NomenclatureError }
);
