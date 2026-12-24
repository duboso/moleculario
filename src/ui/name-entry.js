// O verbete sob o editor 2D: nome sistemático (dividido em trechos que destacam os seus átomos), nome comum, fórmula e
// massa, com o que os leitores de tela recebem dele. Nos compostos binários sem carbono, o destaque é o nome de
// composição (pentafluoreto de iodo), e o sistemático vai para a linha de baixo; nos hidratos, ela tem a forma
// clássica do nome (penta-hidratado), e nas cadeias com fosfatos, a forma com eles como prefixos (fosfono-oxi).
import { binaryCompoundOf } from '../modules/binary-names.js';
import { norm } from '../modules/constants.js';
import { molecularFormula } from '../modules/formula.js';
import { libraryNameOf } from '../modules/library-structures.js';
import { IUPAC_TO_NAME } from '../modules/library.js';
import { createNameHighlight } from '../modules/name-highlight.js';
import { classicalNameOfHydrate } from '../modules/nomenclature/adduct-names.js';
import { $, escapeMarkup } from './dom.js';
import { describeAtoms } from './element-names.js';

/* Nome sistemático com o itálico das convenções do Blue Book: hidrogênio indicado (1H), localizantes que são
   símbolos de elementos (N, O, S…), descritores entre parênteses (E, Z, R, S) e o, m, p, cis, trans, sec, terc.
   Em N^(1⁴), o número sobe com o seu sobrescrito, e as marcas somem da vista mas ficam no texto: o destaque dos trechos
   e a cópia contam com elas. */
function formatSystematicName(name) {
  return escapeMarkup(name)
    .replace(/(\d)H(?=[-,)\]]|$)/g, '$1<i>H</i>')
    .replace(/(^|[\s,([-])(N|O|S|P|B|Se|Te|As|Si)(?=[\d⁰¹²³⁴⁵⁶⁷⁸⁹ᵃᵇᶜᵈᵉᶠᵍʰⁱ′'’]*[,-]|′*\^\()/g, '$1<i>$2</i>')
    .replace(
      /\^\(([^()]*)\)/g,
      '<span class="plain-mark">^&#40;</span><sup>$1</sup><span class="plain-mark">&#41;</span>'
    )
    .replace(/\(([^()]*)\)/g, (all, inner) =>
      /^(?:\d*[EZRS]|[EZRS]?\*?)(?:,\d*[EZRS])*$/.test(inner)
        ? '(' + inner.replace(/(\d*)([EZRS])/g, '$1<i>$2</i>') + ')'
        : all
    )
    .replace(/(^|[\s([-])(o|m|p|cis|trans|sec|terc|tert)(?=-)/g, '$1<i>$2</i>');
}
/* Anúncio para leitores de tela: só o nome (sistemático e comum) e só quando ele muda, depois de uma pausa; a faixa
   inteira do verbete, que muda a cada átomo desenhado, não é anunciada. */
const NAME_ANNOUNCE_DELAY_MS = 900;
/* Um nome que ocuparia mais de quatro linhas sai em letra menor, para cobrir menos o desenho. */
const MAX_NAME_LINES = 4;

/* `onHighlight(atoms)`: os ids dos átomos do trecho destacado, ou null; `onNameKnown()`: chamada quando o verbete mostra o
   nome definitivo da estrutura. */
export function createNameEntry({ model, names, onHighlight, onNameKnown }) {
  function stats() {
    const { parts, charge: q, mass: mw } = molecularFormula(model.mol.atoms, model.mol.bonds);
    const f =
      parts
        .map(
          ([el, n, isotope]) =>
            (isotope ? '<sup>' + isotope + '</sup>' : '') +
            escapeMarkup(el) +
            (n > 1 ? '<sub>' + n + '</sub>' : '')
        )
        .join('') +
      (q ? '<sup>' + (Math.abs(q) > 1 ? Math.abs(q) : '') + (q > 0 ? '+' : '−') + '</sup>' : '');
    return { f, mw };
  }
  let announcedName = '',
    nameAnnounceTimer = 0;
  function announceName(text) {
    clearTimeout(nameAnnounceTimer);
    if (text === announcedName) return;
    nameAnnounceTimer = setTimeout(() => {
      announcedName = text;
      $('#nameStatus2d').textContent = text;
    }, NAME_ANNOUNCE_DELAY_MS);
  }
  /* Trechos do nome mostrado, com os átomos de cada um (name-highlight.js). O pedido espera o nome aparecer e não atrasa nada;
     sem trechos (nomes que o leitor não divide, nomes comuns), o nome fica sem destaque. */
  let nameParts = null;
  const nameHighlight = createNameHighlight($('#info2d'), {
    onChange: onHighlight,
    describe: ids => describeAtoms(ids.map(id => model.amap.get(id).el))
  });
  /* A descrição do editor para leitores de tela: o texto do verbete, sem a divisão do nome em trechos. */
  function describeEditor() {
    const entries = $('#info2d').querySelectorAll('.entry-name,.entry-meta > span');
    $('#infoText2d').textContent =
      [...entries]
        .map(entry => entry.textContent)
        .filter(Boolean)
        .join(', ') || 'Editor vazio';
  }
  function showNameParts(name, signature, ready = null) {
    const key = name + ' ' + signature,
      show = () => nameHighlight.show($('#info2d .entry-name'), nameParts.parts);
    if (ready) nameParts = { key, parts: ready };
    if (nameParts?.key === key) return show();
    nameHighlight.show(null, null);
    const request = (nameParts = { key, parts: null });
    names.parts(name).then(
      parts => {
        if (nameParts !== request) return;
        request.parts = parts;
        if (parts && model.signature() === signature) show();
      },
      error => {
        // Um pedido abandonado é refeito na próxima atualização.
        if (nameParts === request) nameParts = null;
        if (!error.cancelled) console.error(error);
      }
    );
  }
  function sizeEntryName() {
    const name = $('#info2d .entry-name');
    if (!name) return;
    name.classList.remove('long');
    const lines = name.offsetHeight / parseFloat(getComputedStyle(name).lineHeight);
    name.classList.toggle('long', Math.round(lines) > MAX_NAME_LINES);
  }
  function updateInfo2D() {
    if (!model.mol.atoms.length) {
      $('#info2d').innerHTML = 'Editor vazio';
      describeEditor();
      nameHighlight.show(null, null);
      announceName('');
      return;
    }
    const s = stats(),
      bad = model.mol.atoms.filter(a => a._valenceWarning).length;
    const signature = model.signature(),
      metadata = names.metadataOf(signature);
    const { name: iupac, pending, timedOut } = names.displayed(signature, updateInfo2D);
    // O nome comum vem da busca quando ela usou um nome comum; senão (estrutura desenhada ou buscada pelo nome IUPAC
    // ou pelo SMILES), da biblioteca: pelo nome IUPAC ou, para o que a nomenclatura não nomeia, pela própria estrutura.
    const searchedName =
      metadata && metadata.name && norm(metadata.name) !== norm(iupac || metadata.iupac || '')
        ? metadata.name
        : '';
    const commonName =
      searchedName ||
      (iupac && IUPAC_TO_NAME[norm(iupac)]) ||
      (!iupac && !pending && libraryNameOf(model.mol)) ||
      '';
    const binary = pending ? null : binaryCompoundOf(model.mol),
      systematic = iupac && formatSystematicName(iupac),
      classical =
        iupac &&
        (classicalNameOfHydrate(iupac) || (!pending && names.generalForm(signature, iupac, updateInfo2D))),
      // A entrada do verbete é o nome sistemático; o nome comum só vai para a linha de baixo quando é outro nome.
      shown = [
        binary && [binary.name, escapeMarkup(binary.name)],
        iupac && [iupac, systematic],
        classical && [classical, formatSystematicName(classical)],
        commonName && [commonName, escapeMarkup(commonName)]
      ].filter(Boolean),
      [main, second] = shown.filter(([name], k) => !k || norm(name) !== norm(shown[0][0])),
      below = pending ? shown[0] : second;
    const headword = pending
      ? '<span class="entry-name pending">calculando o nome IUPAC…</span>'
      : main
        ? '<span class="entry-name">' + main[1] + '</span>'
        : timedOut
          ? '<span class="entry-name pending">sem nome: o cálculo passou do tempo máximo</span>'
          : '';
    const common = below ? '<span class="entry-common">' + below[1] + '</span>' : '';
    $('#info2d').innerHTML =
      headword +
      '<span class="entry-meta">' +
      common +
      '<span>' +
      s.f +
      '</span><span>' +
      s.mw.toLocaleString('pt-BR', { minimumFractionDigits: 2, maximumFractionDigits: 2 }) +
      ' g/mol</span>' +
      (bad ? '<span class="entry-warning">⚠ ' + bad + ' valência(s) fora do modelo automático</span>' : '') +
      '</span>';
    sizeEntryName();
    describeEditor();
    if (names.known(signature) !== undefined) onNameKnown();
    if (binary) showNameParts(binary.name, signature, binary.parts);
    else if (iupac && !pending) showNameParts(iupac, signature);
    else nameHighlight.show(null, null);
    if (!pending)
      announceName(
        [main, second]
          .map(name => name?.[0])
          .filter(Boolean)
          .join(', ')
      );
  }
  return Object.freeze({ updateInfo2D, sizeEntryName });
}
