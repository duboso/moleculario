// O verbete sob o editor 2D: nome sistemático (dividido em trechos que destacam os seus átomos), nome comum, fórmula e
// massa, com o que os leitores de tela recebem dele. Nos compostos binários sem carbono, o destaque é o nome de
// composição (pentafluoreto de iodo), e o sistemático vai para a linha de baixo; nos hidratos, ela tem a forma
// clássica do nome (penta-hidratado), e nas cadeias com fosfatos, a forma com eles como prefixos (fosfono-oxi).
import { binaryCompoundOf } from '../modules/binary-names.js';
import { norm } from '../modules/constants.js';
import { symbolParts } from '../modules/elements.js';
import { molecularFormula } from '../modules/formula.js';
import { libraryEntryOf } from '../modules/library-structures.js';
import { IUPAC_TO_NAME } from '../modules/library.js';
import { createNameHighlight } from '../modules/name-highlight.js';
import { classicalNameOfHydrate } from '../modules/nomenclature/adduct-names.js';
import { usualNameOfSalt } from '../modules/nomenclature/usual-names.js';
import { $, escapeMarkup } from './dom.js';
import { describeAtoms } from './element-names.js';

// O que pode vir depois do número de um localizante: 4a, 4′, 4′a, 4a¹.
const LOCANT_END = '[a-z⁰¹²³⁴⁵⁶⁷⁸⁹′]*';
const INDICATED_HYDROGEN = new RegExp(`(\\d${LOCANT_END})H(?=[-,)\\]]|$)`, 'g');
// Um descritor pode ter localizante composto, e então a lista vai entre colchetes: [11(18)Z,3E].
const STEREODESCRIPTOR = `(?:\\d+${LOCANT_END}(?:\\(\\d+${LOCANT_END}\\))?)?[EZRSrs]\\*?`;
const STEREODESCRIPTORS = new RegExp(`[([]${STEREODESCRIPTOR}(?:,${STEREODESCRIPTOR})*[)\\]](?=-|$)`, 'g');
// As letras de uma fusão, sozinhas (benzo[a], benzo[pqr]) ou depois de localizantes (furo[3,2-b]).
const FUSION_LETTERS = /^(\d+[a-z]?′*-)?([a-z′]+)$/;
const areConsecutive = letters =>
  [...letters].every((letter, i) => !i || letter.charCodeAt(0) === letters.charCodeAt(i - 1) + 1);
const italicFusion = descriptor =>
  descriptor.replace(/[^,:]+/g, piece => {
    const [, locant = '', letters = ''] = piece.match(FUSION_LETTERS) || [];
    return letters && (locant || areConsecutive(letters.replaceAll('′', '')))
      ? locant + letters.replace(/[a-z]+/g, '<i>$&</i>')
      : piece;
  });
/* Nome sistemático com o itálico das convenções do Blue Book (P-16.6): hidrogênio indicado (1H), localizantes que são
   símbolos de elementos (N, O, S…), descritores entre parênteses (E, Z, R, S, r, s), letras de fusão (benzo[a]) e o, m, p,
   cis, trans, sec, terc. Em N^(1⁴), o número sobe com o seu sobrescrito, e as marcas somem da vista mas ficam no texto: o
   destaque dos trechos e a cópia contam com elas. */
function formatSystematicName(name) {
  return escapeMarkup(name)
    .replace(/([a-z])\[([^[\]]*)\]/g, (all, before, descriptor) => `${before}[${italicFusion(descriptor)}]`)
    .replace(INDICATED_HYDROGEN, '$1<i>H</i>')
    .replace(
      /(^|[\s,([-])(N|O|S|P|B|Se|Te|As|Si)(?=[\d⁰¹²³⁴⁵⁶⁷⁸⁹ᵃᵇᶜᵈᵉᶠᵍʰⁱʲᵏˡᵐⁿ′'’]*[,-]|′*\^\()/g,
      '$1<i>$2</i>'
    )
    .replace(
      /\^\(([^()]*)\)/g,
      '<span class="plain-mark">^&#40;</span><sup>$1</sup><span class="plain-mark">&#41;</span>'
    )
    .replace(STEREODESCRIPTORS, list => list.replace(/[EZRSrs](?=\*?[,)\]])/g, '<i>$&</i>'))
    .replace(/(^|[\s([-])(o|m|p|cis|trans|sec|terc|tert)(?=-)/g, '$1<i>$2</i>');
}
/* O símbolo numa fórmula: o número de um grupo R vai em cima e, se há mais de um igual, o grupo vai entre parênteses. */
function symbolMarkup(symbol, count) {
  const [letters, number] = symbolParts(symbol),
    text = escapeMarkup(letters) + (number && `<sup>${number}</sup>`);
  return number && count > 1 ? `(${text})` : text;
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
    const { terms, charge: q, mass: mw } = molecularFormula(model.mol.atoms, model.mol.bonds),
      markup = parts =>
        parts
          .map(
            ([unit, n, isotope]) =>
              (isotope ? '<sup>' + isotope + '</sup>' : '') +
              (Array.isArray(unit) ? '(' + markup(unit) + ')' : symbolMarkup(unit, n)) +
              (n > 1 ? '<sub>' + n + '</sub>' : '')
          )
          .join(''),
      f =
        terms.map(({ count, parts }) => (count > 1 ? count : '') + markup(parts)).join('·') +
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
    const { name: found, pending, timedOut } = names.displayed(signature, updateInfo2D),
      binary = pending ? null : binaryCompoundOf(model.mol),
      // O que a nomenclatura não nomeia (HCl, O₂) tem o nome da biblioteca, achado pela própria estrutura.
      // Num radical como o NO₂, o sistemático depende da forma de ressonância desenhada, e vale só o de composição.
      iupac = binary?.isRadical ? binary.name : found || (!pending && libraryEntryOf(model.mol)?.iupac) || '';
    // O nome comum vem da busca quando ela usou um nome comum; senão (estrutura desenhada ou buscada pelo nome IUPAC
    // ou pelo SMILES), da biblioteca, pelo nome IUPAC.
    const searchedName =
      metadata && metadata.name && norm(metadata.name) !== norm(iupac || metadata.iupac || '')
        ? metadata.name
        : '';
    const commonName = searchedName || (iupac && IUPAC_TO_NAME[norm(iupac)]) || '';
    const systematic = iupac && formatSystematicName(iupac),
      classical =
        iupac &&
        (usualNameOfSalt(iupac) ||
          classicalNameOfHydrate(iupac) ||
          (!pending && names.generalForm(signature, iupac, updateInfo2D))),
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
      '</span>' +
      // Com um grupo qualquer, não há massa.
      (s.mw === null
        ? ''
        : '<span>' +
          s.mw.toLocaleString('pt-BR', { minimumFractionDigits: 2, maximumFractionDigits: 2 }) +
          ' g/mol</span>') +
      (bad
        ? '<span class="entry-warning">⚠ ' +
          bad +
          (bad === 1 ? ' átomo' : ' átomos') +
          ' com valência incomum</span>'
        : '') +
      '</span>';
    sizeEntryName();
    describeEditor();
    if (names.known(signature) !== undefined) onNameKnown();
    if (binary) showNameParts(binary.name, signature, binary.parts);
    else if (found && !pending) showNameParts(found, signature);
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
