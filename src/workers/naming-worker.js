// Nomenclatura IUPAC fora da thread principal. Operações: `name`, o nome de um grafo; `general`, a sua forma com os
// fosfatos como prefixos, quando o nome os põe na cadeia; `parse`, o grafo de um nome
// digitado; `explain`, o que há de errado num nome que não é lido; `parts`, os trechos de um nome com os átomos de cada um.
import { createNomenclature } from '../modules/nomenclature.js';
import { NomenclatureError } from '../modules/nomenclature/errors.js';
import { serve } from './serve.js';

const nomenclature = createNomenclature();

serve(
  {
    name: graph => nomenclature.nameMoleculeIUPAC(graph),
    general: graph => nomenclature.nameWithPhosphatePrefixes(graph),
    parse: name => nomenclature.parseIUPACName(name),
    explain: name => nomenclature.explainUnreadName(name),
    parts: ({ name, graph }) => nomenclature.namePartsIUPAC(name, graph)
  },
  { failureMessage: 'Falha na nomenclatura.', isRefusal: error => error instanceof NomenclatureError }
);
