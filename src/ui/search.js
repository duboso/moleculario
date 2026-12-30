// Busca: nomes comuns da biblioteca, fórmulas, nomes IUPAC e SMILES, nessa ordem; por fim, um nome comum aproximado.
import { MAX_SEARCH_CHARS, norm } from '../modules/constants.js';
import {
  COMMON_NAMES,
  IUPAC_TO_NAME,
  LIB,
  LIB_ALIASES,
  NAME_TO_IUPAC,
  SUGGESTED_NAMES
} from '../modules/library.js';
import { readFormula } from '../modules/formula-index.js';
import { commonNameIn, nearestCommonNames } from '../modules/library-nearest.js';
import { renameComponents } from '../modules/nomenclature/adduct-names.js';
import { normalizeNonStereogenicTetrahedralMarks } from '../modules/nomenclature/cip.js';
import { parseSMILES } from '../modules/smiles.js';
import { $, escapeMarkup, toast } from './dom.js';
import { createSearchHelp } from './search-help.js';

export const readSMILES = text => parseSMILES(text, normalizeNonStereogenicTetrahedralMarks);
/* Se o texto só tem símbolos de SMILES: aí a mensagem de erro é a do SMILES. */
function isSmilesTokenSequence(text) {
  const value = text.trim();
  if (!value) return false;
  for (let i = 0; i < value.length;) {
    const c = value[i];
    if (c === '[') {
      const end = value.indexOf(']', i + 1);
      if (end < 0) return true;
      i = end + 1;
      continue;
    }
    if (value.startsWith('Cl', i) || value.startsWith('Br', i)) {
      i += 2;
      continue;
    }
    if ('BCNOPSFIbcnops'.includes(c) || /[0-9]/.test(c) || '%-=#$*:()./\\@+'.includes(c)) {
      i++;
      continue;
    }
    return false;
  }
  return true;
}
// Quantos compostos de uma mesma fórmula são oferecidos.
const MAX_FORMULA_NAMES = 8;
// As sugestões da busca, só em português.
const searchNames = [
  ...new Set([
    ...LIB.flatMap(m => m[0]),
    ...LIB_ALIASES.flatMap(([aliases]) => aliases),
    ...Object.values(NAME_TO_IUPAC),
    ...SUGGESTED_NAMES
  ])
];

/* Devolve `follow({ loaded })`, a chamar a cada mudança da molécula: quando ela deixa de ser a que a busca abriu, o texto
   buscado sai do campo. */
export function bindSearch({ names, loader, model }) {
  let searchedText = null,
    loadedSignature = null;
  $('#molList').innerHTML = searchNames.map(name => `<option value="${escapeMarkup(name)}">`).join('');
  let searchSerial = 0;
  const help = createSearchHelp(name => searchMol(name));

  const loadOrWarn = (graph, metadata, failure) =>
      loader.load(graph, metadata).catch(e => {
        if (!e.cancelled) toast(failure + ' (' + e.message + ')');
      }),
    loadNamed = (graph, name, iupac) =>
      loadOrWarn(graph, { name, iupac, source: 'parsed-name' }, 'Não foi possível interpretar esse nome');
  function loadLibraryEntry([entryNames, smiles]) {
    const name = entryNames[0];
    loadOrWarn(
      readSMILES(smiles),
      { name, iupac: NAME_TO_IUPAC[norm(name)] || '' },
      'Não foi possível carregar a molécula'
    );
  }
  /* A estrutura de um nome IUPAC da biblioteca, ou null se o leitor o recusa. */
  const readLibraryName = iupac => names.parse(iupac).catch(() => null);

  /* Mostra o que há de errado num nome que ninguém leu, com nomes parecidos. */
  async function explain(q, superseded) {
    const typed = q.trim(),
      known = commonNameIn(typed),
      common = known ? [known.name] : nearestCommonNames(typed);
    let found = null;
    try {
      found = await names.explain(typed);
      // O erro não está no nome comum que o texto contém: procura-se no resto, com espaços no lugar dele.
      if (known && found && found.start !== null && found.start < known.end && found.end > known.start) {
        const rest =
          typed.slice(0, known.start) + ' '.repeat(known.end - known.start) + typed.slice(known.end);
        found = await names.explain(rest);
        if (found?.start === null) found = null;
      }
    } catch (error) {
      if (error.cancelled) return;
      if (!error.timedOut) console.error(error);
    }
    if (superseded()) return;
    // O nome serve para mais de uma molécula: só elas são oferecidas.
    if (found?.label) {
      help.show({ ...found, typed });
      return;
    }
    // Um nome comum parecido explica melhor o erro do que o trecho desconhecido.
    if (!found || (!known && common.length && !/\d/.test(typed)))
      found = { message: 'Este nome não foi reconhecido.', suggestions: found?.suggestions ?? [] };
    help.show({ ...found, typed, suggestions: [...new Set([...common, ...found.suggestions])].slice(0, 4) });
  }
  /* Um texto que é uma fórmula. Verdadeiro se a busca acabou aqui; falso se ele deve ser lido como nome ou SMILES. */
  async function searchFormula(q, superseded) {
    let graph = null;
    try {
      graph = readSMILES(q);
    } catch {
      // Não é um SMILES: só pode ser uma fórmula.
    }
    // Um SMILES com um elemento repetido, como CCO, não é o jeito de escrever uma fórmula, nem o índice 1, como em C1CC, um
    // SMILES com o anel aberto.
    const symbols = q.match(/[A-Z][a-z]?/g),
      isBrokenSMILES = !graph && isSmilesTokenSequence(q);
    if (graph && new Set(symbols).size < symbols.length) return false;
    if (isBrokenSMILES && /(^|\D)1(\D|$)/.test(q)) return false;
    let found;
    try {
      found = await names.formula(q);
    } catch (error) {
      if (!error.cancelled) console.error(error);
      return Boolean(error.cancelled);
    }
    if (superseded()) return true;
    if (graph) {
      // CO é o monóxido de carbono, como fórmula, e o metanol, como SMILES.
      if (!found.written.length) return false;
      const other = await names.nameOf(graph).catch(() => null);
      if (superseded()) return true;
      if (!other || found.written.includes(other)) return false;
      help.show({
        typed: q,
        message: 'Como fórmula, é ' + found.written.join(' ou ') + '; como SMILES, é ' + other + '.',
        label: 'Escolha uma:',
        suggestions: [...found.written, other]
      });
      return true;
    }
    if (found.names.length > 1)
      help.show({
        typed: q,
        message: 'Mais de uma molécula tem esta fórmula. Outras, que não estão aqui, também podem ter.',
        label: 'Escolha uma:',
        suggestions: found.names.slice(0, MAX_FORMULA_NAMES)
      });
    else if (found.names.length) await searchMol(found.names[0]);
    // Sem nenhum índice, é um SMILES que não pôde ser lido, como o de uma cadeia longa demais.
    else if (isBrokenSMILES && !/\d/.test(q)) return false;
    else
      help.show({
        typed: q,
        message:
          'Isto é uma fórmula, e o app não conhece um composto com ela. Moléculas diferentes podem ter a mesma fórmula: busque pelo nome ou pelo SMILES.'
      });
    return true;
  }
  async function searchMol(q) {
    help.hide();
    searchedText = q.trim();
    if (q.length > MAX_SEARCH_CHARS) {
      toast('A busca excede o limite de ' + MAX_SEARCH_CHARS + ' caracteres.');
      return;
    }
    const nq = norm(q);
    if (!nq) return;
    const serial = ++searchSerial,
      superseded = () => serial !== searchSerial;
    const iupacOf = entry => norm(NAME_TO_IUPAC[norm(entry[0][0])] || ''),
      hit =
        LIB.find(([names, , , searched = []]) => [...names, ...searched].some(x => norm(x) === nq)) ||
        LIB.find(m => iupacOf(m) === nq);
    if (hit) {
      loadLibraryEntry(hit);
      return;
    }
    // Num hidrato ou aduto, cada parte pode ter um nome comum: glicose mono-hidratada.
    const adduct = renameComponents(q.trim(), name => NAME_TO_IUPAC[norm(name)] ?? name),
      mappedIUPAC = adduct && adduct !== q.trim() ? adduct : NAME_TO_IUPAC[nq];
    if (mappedIUPAC) {
      const graph = await readLibraryName(mappedIUPAC);
      if (superseded()) return;
      if (graph) {
        // Buscada por um nome em inglês ou por uma fórmula, ela mostra o nome comum em português (IUPAC_TO_NAME).
        loadNamed(graph, COMMON_NAMES[nq] ?? '', mappedIUPAC);
        return;
      }
    }
    if (readFormula(q) && ((await searchFormula(q, superseded)) || superseded())) return;
    let named;
    try {
      named = await names.parse(q);
    } catch (error) {
      if (superseded() || error.cancelled) return;
      if (!error.refusal && !error.timedOut) console.error(error);
      if (error.refusal) await explain(q, superseded);
      else
        toast(
          error.timedOut ? 'A leitura desse nome passou do tempo máximo.' : 'Não foi possível ler esse nome.'
        );
      return;
    }
    if (superseded()) return;
    if (named) {
      // O texto lido é um nome sistemático, talvez em inglês: não é o nome comum da molécula.
      loadNamed(named, '', q.trim());
      return;
    }
    let parsedSMILES = null,
      smilesError = null;
    try {
      parsedSMILES = readSMILES(q);
    } catch (error) {
      smilesError = error;
    }
    if (parsedSMILES) {
      loadOrWarn(parsedSMILES, null, 'Não foi possível carregar esse SMILES');
      return;
    }
    if (nq.length < 3) {
      toast('A busca parcial exige pelo menos 3 caracteres; nenhum resultado exato foi encontrado.');
      return;
    }
    const startsOrIncludes = (entries, namesOf) =>
      entries.find(entry => namesOf(entry).some(name => name.startsWith(nq))) ||
      entries.find(entry => namesOf(entry).some(name => name.includes(nq)));
    const partialHit = startsOrIncludes(LIB, entry =>
      [...entry[0], ...(entry[3] ?? [])].map(norm).concat(iupacOf(entry))
    );
    if (partialHit) {
      toast('Mostrando resultado aproximado: ' + partialHit[0][0] + '.');
      loadLibraryEntry(partialHit);
      return;
    }
    const partialAliasHit = LIB_ALIASES.find(([aliases, iupac, searched = []]) =>
      [...aliases, ...searched, iupac].some(name => norm(name).includes(nq))
    );
    if (partialAliasHit) {
      const [, iupac] = partialAliasHit,
        name = IUPAC_TO_NAME[norm(iupac)] || iupac,
        graph = await readLibraryName(iupac);
      if (superseded()) return;
      if (graph) {
        toast('Mostrando resultado aproximado: ' + name + '.');
        loadNamed(graph, name, iupac);
        return;
      }
    }
    if (isSmilesTokenSequence(q)) toast('SMILES inválido: ' + smilesError.message);
    else await explain(q, superseded);
  }
  $('#searchForm').onsubmit = e => {
    e.preventDefault();
    const q = $('#search').value.trim();
    if (q) searchMol(q);
  };
  function follow({ loaded }) {
    if (loaded) {
      loadedSignature = model.signature();
      return;
    }
    if (loadedSignature === null || model.signature() === loadedSignature) return;
    loadedSignature = null;
    help.hide();
    if ($('#search').value.trim() === searchedText) $('#search').value = '';
  }
  return { follow };
}
