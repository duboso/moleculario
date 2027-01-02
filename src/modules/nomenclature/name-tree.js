import { CHALCOGEN_ACID_PREFIXES, CHALCOGEN_ACYLS, REPLACED_ACID_PREFIXES } from './chalcogen-acyls.js';
import { bondingNumberOf, lambdaOf } from './bonding-numbers.js';
import { CHALCOGENS } from '../elements.js';
import { chainEndPair, heteroChainNamed, impliesAttachment } from './hetero-chains.js';
import {
  citeLocant,
  IUPAC_COMPLEX_MULTIPLIERS,
  IUPAC_MULTIPLIERS,
  IUPAC_NUMERICAL_DESCRIPTOR,
  IUPAC_STEMS,
  LOCANT_PATTERN,
  NITROGEN_POSITION_PATTERN,
  parentBase,
  unsaturatedHydrideBase,
  mononuclearGroupStem,
  withMultipleBonds,
  citeComponentBond
} from './lexicon.js';
import { heteromonocycleHydrideName, hydroPrefix, withDehydroPrefixes } from './heteromonocycles.js';
import { fusedHydrideSpelling } from './fused-rings.js';
import { ACIDS_OF_CARBONIC_ACYLS } from './carbonic-acyls.js';
import { takesComplexMultiplier } from './name-multipliers.js';
import { ringAssemblyName } from './ring-assemblies.js';
import { phaneName } from './phanes.js';
import { oxoacylAcid, oxoacylName, singleInfixes } from './oxoacid-names.js';
import { comparePrefixLocants, beginsWithLocant } from './locants.js';
import { citeStereodescriptors, withoutDescriptors } from './stereodescriptors.js';
import { groupPrefixLocantsImplied, samePrefix } from './implied-locants.js';
/* Substituent prefixes as a tree (P-29, P-16).

   A prefix is described by what it is made of, not by its spelling: an alkyl group by its length,
   free-valence locant and own prefixes; an alkoxy group by its alkyl group; an amino group by its
   N-substituents, and so on. The spelling is derived from the description in one place (this
   module), together with the citation rules of P-16 (enclosing marks, multiplying prefixes) and the
   alphanumerical order of P-14.5.

   Nodes are immutable and interned: structurally equal prefixes are the same object, so they can
   be compared with === and used as Map keys. Every node carries its spelling in `text`.

   Kinds
     simple       {name}                               chloro, hydroxy, oxo, amino, cyano…
     alkyl        {length, attachment, prefixes,       methyl, propan-2-yl, 2-chloroethyl (P-29.2),
                   doubles, triples, stereo}           ethenyl, prop-2-en-1-yl (P-32.1),
                                                       (1S)-1-chloroethyl (P-93.5)
     alkylidene   {length, attachment, prefixes,       ethylidene, propan-2-ylidene (P-29.2),
                   doubles, triples, stereo}           diaminomethylidene (P-66.4.1.2.1.3)
     ring         {size, aromatic, prefixes,           phenyl, cyclohexyl, 4-chlorophenyl (P-29.2),
                   doubles, triples}                   cyclohex-2-en-1-yl (P-32.1)
     (the ring kinds below and ring take `bond: 2` for a double free valence: cyclohexylidene,
      piperidin-4-ylidene, 9H-fluoren-9-ylidene, P-29.2, P-31.1.4.2.4)
     heteroRing   {hetero, attachment, prefixes}       piridin-2-il, 1H-pirrol-1-il, (5-metilfuran-2-il),
                                                       3,4-di-hidro-2H-piran-2-il, piridin-1(2H)-il
     fusedRing    {fused, attachment, prefixes}        naftalen-2-il, 1H-indol-3-il,
                                                       1,2,3,4-tetra-hidronaftalen-1-il
                                                       (P-29.3, P-32.2.1); hetero: {elements, indicated,
                                                       mancude}, as in heteromonocycles.js
     ringSystem   {system, attachment, doubles,         biciclo[2.2.1]heptan-2-il,
                   triples, prefixes}                  biciclo[2.2.2]oct-5-en-2-il, espiro[4.5]decan-
                                                       8-il (P-23, P-24, P-29.3, P-32.1.3); system:
                                                       {size, stem, replacement}
     ringAssembly {assembly, attachment, prefixes}     [1,1′-biphenyl]-4-yl, [2,2′-bipyridin]-5-yl,
                                                       4′-chloro[1,1′-biphenyl]-4-yl (P-28, P-29.3);
                                                       assembly as in ring-assemblies.js
     chalcogenyl  {group, ending}                      ethoxy, (propan-2-yl)oxy, phenoxy, methylsulfanyl,
                                                       ethylperoxy, methylazanylylidene (P-63.2.2, P-68)
     amino        {substituents}                       dimethylamino, ethyl(methyl)amino (P-62.2.1.1.1)
     mononuclearyl {element, substituents}             silil, trimetilsilil, dimetilfosfanil, boranil
                                                       (P-29.3, P-68.1, P-68.2, P-68.3); pentafluoro-λ⁶-sulfanil
                                                       (P-14.1.3), with `bond: 2` fosfanilideno
     phosphoryl   {element, infixes, organyls, groups}                   dimethoxyphosphoryl, hydroxy(methylphosphonoyl),
                                                       dimethylphosphinoyl (P-67.1.4.1.1)
     acyl         {name, substituted, source?}         ethanoyl, benzoyl, methanesulfonyl (P-65.1.7)
     acyloxy      {acyl}                               ethanoyloxy (P-65.6.3.3)
     oxycarbonyl  {oxy, chalcogen}                     methoxycarbonyl, phenoxycarbonyl (P-65.6.3.2.3)
     carbamoyl    {substituents, chalcogen}                       methylcarbamoyl, ethyl(methyl)carbamoyl (P-66.1.1.4.3)
     sulfamoyl    {substituents}                       dimethylsulfamoyl (P-66.1.1.4.2)
     carbamimidoyl {amino, imino, stereo?}                N′-ethyl-N,N-dimethylcarbamimidoyl (P-66.4.1.3.1)
     acylamino    {name, substituted, source?}         acetamido, propanamido (P-66.1.1.4.4)
     cationyl     {cation, substituted}                azaniumyl, trimethylphosphaniumyl,
                                                       N,N-dimethylmethanaminiumyl (P-73.6)
     heteroChainyl {chain, attachment, prefixes}        disilanyl, disiloxanyl, trisilan-2-yl
     hydrazinyl   {unit, bond, prefixes}               hydrazinyl, 2-phenylhydrazin-1-yl,
                                                       (propan-2-ylidene)hydrazinyl, hydrazinylidene,
                                                       phenyldiazenyl (P-68.3.1.2.1, P-68.3.1.3.1);
                                                       unit "hidrazin" or "diazen", bond the order of
                                                       the free valence at nitrogen 1

   `prefixes` are lists of {loc, prefix}. `source` is the description of the acid, amide or hydrazide that an acyl or
   acylamino prefix comes from (acyl-prefixes.js); the groups of the acids that are functional parents have none.
   The generator builds these trees from the structure (substituents.js), the parser reads them from
   a name (readPrefixTree in prefixes.js) and the graph builder turns them back into atoms
   (addPrefix in graph-builder.js). */

/* ---------------------------------------------------------------- citation rules (P-16) */

/* P-16.5.4: enclosing marks nest as ( ), [ ( ) ], { [ ( ) ] }, ( { [ ( ) ] } ) … */
const IUPAC_ENCLOSING_MARKS = Object.freeze([
  ['(', ')'],
  ['[', ']'],
  ['{', '}']
]);
/* P-28.2.1: the brackets around a ring assembly name with its junction locants belong to that name,
   not to the nesting of enclosing marks: ([1,1′-biphenyl]-4-yl)methanol. The text without them. */
const ASSEMBLY_NAME_START = new RegExp(
  `\\[(?:[^\\[\\]()]*-)?${LOCANT_PATTERN},${LOCANT_PATTERN}(?::${LOCANT_PATTERN},${LOCANT_PATTERN})*-(?:bi(?!s)|ter|quater|quinque|sexi)`,
  'g'
);
function withoutAssemblyNames(text) {
  let result = text;
  for (let at = result.search(ASSEMBLY_NAME_START); at >= 0; at = result.search(ASSEMBLY_NAME_START)) {
    let depth = 0,
      close = -1;
    for (let k = at; k < result.length && close < 0; k++)
      if ('([{'.includes(result[k])) depth++;
      else if (')]}'.includes(result[k]) && --depth === 0) close = k;
    if (close < 0) break;
    result = result.slice(0, at) + result.slice(close + 1);
  }
  return result;
}
/* P-16.5.4.1.1: the parentheses of added hydrogen, (2H), (1H,3H), do not count in the nesting. */
const ADDED_HYDROGEN = /\(\d+[a-z]?\d*′*H(?:,\d+[a-z]?\d*′*H)*\)/g;
/* P-16.5.2.1, P-16.5.4: so do the brackets of a spiro name made of component names
   (espiro[ciclo-hexano-1,1′-indeno], 1,1′-espirobi[indeno]): the text without them. */
const SPIRO_OPENING = /spiro(?:bi|ter)?(?=[[{])/;
function withoutSpiroBrackets(text) {
  let result = text;
  for (let match = SPIRO_OPENING.exec(result); match; match = SPIRO_OPENING.exec(result)) {
    const open = match.index + match[0].length;
    let depth = 0,
      close = -1;
    for (let k = open; k < result.length && close < 0; k++)
      if ('([{'.includes(result[k])) depth++;
      else if (')]}'.includes(result[k]) && --depth === 0) close = k;
    if (close < 0) break;
    result = result.slice(0, open) + result.slice(open + 1, close) + result.slice(close + 1);
  }
  return result;
}
function enclosureDepth(text) {
  let depth = 0,
    deepest = 0;
  for (const ch of withoutAssemblyNames(withoutSpiroBrackets(String(text)))
    .replace(IUPAC_NUMERICAL_DESCRIPTOR, '')
    .replace(ADDED_HYDROGEN, '')) {
    if ('([{'.includes(ch)) deepest = Math.max(deepest, ++depth);
    else if (')]}'.includes(ch)) depth--;
  }
  return deepest;
}
export function enclose(text) {
  const [open, close] = IUPAC_ENCLOSING_MARKS[enclosureDepth(text) % IUPAC_ENCLOSING_MARKS.length];
  return open + text + close;
}
/* P-16.5.1: compound prefixes, and simple prefixes containing locants, are enclosed when cited
   inside another name. */
export function citeInComposite(prefix) {
  // P-82.2.1: the locants of an isotope descriptor are in its own parentheses, 4-(2-¹⁴C)etil.
  return prefix.compound || /\d/.test(prefix.text.replace(ISOTOPES, '')) ? enclose(prefix.text) : prefix.text;
}
/* P-16.3.6(a,b): mononuclear groups that also form chains (–S–S–, –O–O–…) take bis, tris…,
   since di/tri would name the polynuclear group (bis(sulfanyl), not disulfanyl). */
/* P-65.3.2.3: the locant that tells the sulfur atom from the nitrogen one in a group with =NH: S-metoxissulfinimidoil. */
export const acylLocant = ending =>
  CHALCOGEN_ACYLS[ending]?.doubles.some(key => key === 'imide' || key === 'hydrazone')
    ? CHALCOGEN_ACYLS[ending].element + '-'
    : '';
const IUPAC_MONONUCLEAR_CHAIN_PREFIXES = new Set([
  'sulfanil',
  'selanil',
  'telanil',
  'fosfanil',
  'arsanil',
  'estibanil',
  'bismutanil',
  ...['boranil', 'alumanil', 'galanil', 'indiganil', 'talanil'],
  'sulfanilideno',
  'selanilideno',
  'telanilideno',
  'oxi',
  'sulfinil',
  'sulfonil',
  'azo',
  'metileno'
]);
/* P-16.3.4(c,d): stems that begin with a numerical term (decyl, dodecyl, tridecyl…). */
const IUPAC_NUMERICAL_TERM_STEMS = Object.freeze(
  Object.values(IUPAC_STEMS).filter(stem => stem.includes('dec'))
);
function multiplicationNeedsComplexPrefix(prefix) {
  return (
    prefix.compound ||
    IUPAC_MONONUCLEAR_CHAIN_PREFIXES.has(prefix.text) ||
    takesComplexMultiplier(prefix.text)
  );
}
function multipliedSimplePrefixNeedsEnclosure(text) {
  return (
    /[\d()[\]{}]/.test(text) ||
    IUPAC_NUMERICAL_TERM_STEMS.some(stem => text.startsWith(stem)) ||
    Object.values(IUPAC_MULTIPLIERS).some(multiplier => text.startsWith(multiplier))
  );
}
/* P-16.3.3–P-16.3.6: di, tri… for simple prefixes, enclosed when they carry locants or begin
   with a numerical term (di(propan-2-yl), tri(decyl)); bis, tris… for compound prefixes and
   to avoid ambiguity (bis(2-chloroethyl), bis(sulfanyl)). */
export function multipliedPrefix(prefix, count) {
  if (count === 1) return citeInComposite(prefix);
  if (multiplicationNeedsComplexPrefix(prefix)) {
    const complex = IUPAC_COMPLEX_MULTIPLIERS[count];
    return complex ? complex + enclose(prefix.text) : null;
  }
  const basic = IUPAC_MULTIPLIERS[count];
  if (!basic) return null;
  return basic + (multipliedSimplePrefixNeedsEnclosure(prefix.text) ? enclose(prefix.text) : prefix.text);
}
/* Cites one kind of prefix with its locants (numerals or N/N′) and multiplying prefix. */
export function citePrefix(prefix, locants, omitLocants = false) {
  const body = multipliedPrefix(prefix, locants.length);
  if (!body) return null;
  return (omitLocants || !locants.length ? '' : locants.map(citeLocant).join(',') + '-') + body;
}
/* An organyl group cited as a separate word, the substituent name with the ending -a in
   Portuguese (metila, 2-cloroetila), multiplied like a prefix: dimetila, bis(2-cloroetila),
   di(propan-2-ila) (P-65.6.3.2.1, P-16.3). `spellLocant` writes one locant (1-S). */
export function citeOrganylGroup(prefix, locants, citeLocants = true, spellLocant = citeLocant) {
  const word = prefix.text + 'a',
    count = locants.length;
  let body;
  // As a prefix with a locant before it: 1-(2-cloroetila), 4-(propan-2-ila).
  if (count === 1)
    body =
      citeLocants &&
      (multiplicationNeedsComplexPrefix(prefix) || multipliedSimplePrefixNeedsEnclosure(prefix.text))
        ? enclose(word)
        : word;
  else if (multiplicationNeedsComplexPrefix(prefix))
    body = IUPAC_COMPLEX_MULTIPLIERS[count] && IUPAC_COMPLEX_MULTIPLIERS[count] + enclose(word);
  else
    body =
      IUPAC_MULTIPLIERS[count] &&
      IUPAC_MULTIPLIERS[count] + (multipliedSimplePrefixNeedsEnclosure(prefix.text) ? enclose(word) : word);
  if (!body) return null;
  return (citeLocants ? locants.map(spellLocant).join(',') + '-' : '') + body;
}
/* P-16.5.1.3: without locants, prefixes after the first cited one are enclosed even when simple;
   a multiplying prefix stays outside (dichloro(fluoro)methyl, ethyldi(methyl)phosphane). */
export function citeUnlocatedLaterPrefix(prefix, count) {
  if (count === 1) return enclose(prefix.text);
  if (multiplicationNeedsComplexPrefix(prefix)) return multipliedPrefix(prefix, count);
  const basic = IUPAC_MULTIPLIERS[count];
  return basic ? basic + enclose(prefix.text) : null;
}

/* ---------------------------------------------------------------- alphanumerical order (P-14.5) */

/* P-14.5.2: a prefix is alphabetized under its complete name, locants and enclosing marks aside. */
const ISOTOPES = /\([^()]*[⁰¹²³⁴⁵⁶⁷⁸⁹]+[A-Z][a-z]?[₀₁₂₃₄₅₆₇₈₉]*(?:,[^()]*)?\)/g;
function prefixAlphaKey(name) {
  // Stereodescriptors do not take part in the alphanumerical order (P-14.5).
  return (
    withoutDescriptors(String(name))
      // P-82.2.2.1: isotope descriptors tell apart only prefixes that are otherwise the same.
      .replace(ISOTOPES, '')
      // P-14.5.2: the italic "terc" is not considered.
      .replace(/terc-?(?=but)/g, '')
      // Italic element locants (N,N-dimetil…, N′-, O-) are locants, not letters (P-14.5.2).
      .replace(/(?<![A-Za-z])(?:N|O|S|P|As|Se|Te)[′\d⁰¹²³⁴⁵⁶⁷⁸⁹ᵃᵇᶜᵈᵉᶠᵍʰⁱʲᵏˡᵐⁿ]*(?=[,:-])/g, '')
      // The same in a prefix read inside a name, in lower case (n-benzilbenzenossulfonamido).
      .replace(/(?<=^|[([,-])[no][′\d⁰¹²³⁴⁵⁶⁷⁸⁹ᵃᵇᶜᵈᵉᶠᵍʰⁱʲᵏˡᵐⁿ]*(?=[,-])/g, '')
      .normalize('NFD')
      .replace(/[̀-ͯ]/g, '')
      .toLowerCase()
      .replace(/^\(?\d+(?:,\d+)*-/, '')
      .replace(/[()[\]{}]/g, '')
      .replace(/[\dλ⁰¹²³⁴⁵⁶⁷⁸⁹\s,:′-]/g, '')
  );
}
const ISOTOPIC = /[⁰¹²³⁴⁵⁶⁷⁸⁹][A-Z][a-z]?[₀₁₂₃₄₅₆₇₈₉]*[,)]/;
/* Compares two prefix spellings: letters first, then the locants inside them (P-14.5.4). */
export function comparePrefixNames(a, b) {
  const byLetters = prefixAlphaKey(a).localeCompare(prefixAlphaKey(b), 'pt');
  if (byLetters) return byLetters;
  const modified = Number(ISOTOPIC.test(b)) - Number(ISOTOPIC.test(a));
  if (modified) return modified;
  const aLocants = (String(a).match(/\d+/g) || []).map(Number),
    bLocants = (String(b).match(/\d+/g) || []).map(Number);
  for (let i = 0; i < Math.max(aLocants.length, bLocants.length); i++) {
    const difference = (aLocants[i] ?? Infinity) - (bLocants[i] ?? Infinity);
    if (difference) return difference;
  }
  return String(a).localeCompare(String(b), 'pt');
}
/* Two lists of prefix names, each in order of citation. */
export function comparePrefixNameLists(left, right) {
  for (let k = 0; k < Math.max(left.length, right.length); k++) {
    const difference = comparePrefixNames(left[k] ?? '', right[k] ?? '');
    if (difference) return difference;
  }
  return 0;
}
/* P-45.5: names compared letter by letter, locants (N locants included) aside, then by their
   locants in order of citation. */
const CITED_LOCANT = `(?:N${NITROGEN_POSITION_PATTERN}|\\d+′*)`,
  LOCANT_SET = new RegExp(`${CITED_LOCANT}(?:,${CITED_LOCANT})*-`, 'g');
export function compareNamesAlphanumerically(left, right) {
  const letters = name => name.replace(LOCANT_SET, '');
  return comparePrefixNames(letters(left), letters(right)) || comparePrefixNames(left, right);
}
export function comparePrefixes(a, b) {
  return comparePrefixNames(a.text, b.text);
}
/* Groups {loc, prefix} entries by prefix: Map prefix → locants, in order of first appearance. */
export function groupPrefixLocants(entries) {
  const grouped = new Map();
  for (const { prefix, loc } of entries) {
    if (!grouped.has(prefix)) grouped.set(prefix, []);
    grouped.get(prefix).push(loc);
  }
  return grouped;
}
/* Cites a set of substituent prefixes (Map prefix → locants) in alphanumerical order (P-14.5);
   null if one cannot be cited. Without locants, P-16.5.1.3 encloses every prefix after the first. */
export function citePrefixGroups(grouped, omitLocants = false) {
  const sorted = [...grouped].sort((left, right) => comparePrefixes(left[0], right[0]));
  const parts = sorted.map(([prefix, locants], index) =>
    omitLocants && index > 0
      ? citeUnlocatedLaterPrefix(prefix, locants.length)
      : citePrefix(prefix, locants.slice().sort(comparePrefixLocants), omitLocants)
  );
  return parts.some(part => !part) ? null : parts.join(omitLocants ? '' : '-');
}

/* ---------------------------------------------------------------- spelling of each kind */

/* P-29.2: a free valence on a chain end gives methyl, ethyl, propyl…; elsewhere the "yl"
   suffix follows the alkane name with its locant (propan-2-yl). P-32.1: an unsaturated group is
   named from the alkene or alkyne, its free valence always located (prop-2-en-1-yl), except
   where every locant is implied, as in unsubstituted ethenyl and ethynyl (P-14.3.4.2 (d); but
   2-chloroethen-1-yl, P-14.3.4.4). */
function alkylPrefixName(length, attachment, doubles = [], triples = [], substituted = false) {
  const stem = IUPAC_STEMS[length];
  if (!stem || !Number.isInteger(attachment) || attachment < 1 || attachment > length) return null;
  if (!doubles.length && !triples.length)
    return attachment === 1 ? stem + 'il' : stem + 'an-' + attachment + '-il';
  if (length === 2)
    return (
      parentBase(length, false, false, doubles, triples, true) +
      (substituted ? '-' + attachment + '-il' : 'il')
    );
  const base = parentBase(length, false, false, doubles, triples);
  return base && base + '-' + attachment + '-il';
}
const isSaturated = group => !group.doubles.length && !group.triples.length;
/* P-29.2: alkylidene prefixes follow the same rule as alkyl ones (propylidene, propan-2-ylidene). */
function alkylidenePrefixName(length, attachment) {
  const alkyl = alkylPrefixName(length, attachment);
  return alkyl ? alkyl + 'ideno' : null;
}
/* P-63.2.2.2: methoxy, ethoxy, propoxy and butoxy are contracted (and keep their substituents,
   2-methylpropoxy); other alkoxy prefixes are alkyl + oxy (pentyloxy, (propan-2-yl)oxy). */
export const IUPAC_CONTRACTED_ALKOXY_MAX_LENGTH = 4;
function isContractedAlkoxy(node) {
  const { group } = node;
  return (
    node.ending === 'oxi' &&
    group.kind === 'alkyl' &&
    group.attachment === 1 &&
    isSaturated(group) &&
    group.length <= IUPAC_CONTRACTED_ALKOXY_MAX_LENGTH &&
    // P-57.4: benziloxi, not fenilmetoxi.
    !retainedGroupName(group)
  );
}
function isPhenoxy(node) {
  return node.ending === 'oxi' && isPhenyl(node.group);
}
const isPhenyl = node =>
  node.kind === 'ring' && node.aromatic && node.size === 6 && node.bond !== 2 && !node.dehydro.length;
/* P-62.2.1.1.1: C6H5-NH- is anilino, substituted on the ring and on the nitrogen (4-cloroanilino,
   N-metilanilino). The phenyl group of an amino prefix that makes it; of two, the one that leaves
   more prefixes, then lower locants (P-45.2). */
function anilineRing(node) {
  const [best] = node.substituents.filter(isPhenyl).sort((a, b) => {
    const locants = [a, b].map(ring => ring.prefixes.map(entry => entry.loc).sort((x, y) => x - y)),
      differing = locants[0].findIndex((loc, k) => loc !== locants[1][k]);
    return (
      b.prefixes.length - a.prefixes.length ||
      (differing < 0 ? 0 : locants[0][differing] - locants[1][differing])
    );
  });
  return best;
}
/* Prefixes on a one-carbon group carry no locants (P-14.3.4). */
function citeOwnPrefixes(prefixes, length) {
  return prefixes.length ? citePrefixGroups(groupPrefixLocants(prefixes), length === 1) : '';
}
/* P-14.3.4.5: those of an alkyl or carbocyclic group, without locants where the substitution implies them
   (pentafluorofenil, pentafluoroetoxi). */
const citeGroupPrefixes = ({ prefixes, ...group }) =>
  citeOwnPrefixes(
    prefixes,
    group.length === 1 || (prefixes.length && groupPrefixLocantsImplied({ prefixes, ...group }, samePrefix))
      ? 1
      : 0
  );
const IUPAC_RING_PREFIX_ENDINGS = Object.freeze({ aromatic6: 'fenil' });
/* The ending of a ring group named from its hydride: "-il", or "-ilideno" for a double free
   valence (P-29.2: piperidin-4-ilideno). */
/* P-29.2: what the "-il" ending of a free valence takes for one of two or three bonds. */
export const YL_ENDINGS = Object.freeze({ 2: 'ideno', 3: 'idino' });
const freeValenceEnding = node => (node.bond === 2 ? '-ilideno' : '-il');
function ringPrefixBase({ size, aromatic, doubles, triples }) {
  if (aromatic) return size === 6 ? IUPAC_RING_PREFIX_ENDINGS.aromatic6 : null;
  if (!IUPAC_STEMS[size] || size < 3) return null;
  if (!doubles.length && !triples.length) return 'ciclo' + IUPAC_STEMS[size] + 'il';
  // P-32.1: in an unsaturated group the free valence, at locant 1, is cited (ciclo-hex-2-en-1-il).
  const base = parentBase(size, true, false, doubles, triples);
  return base && base + '-1-il';
}
/* P-31.1.4.3.4: added hydrogen, after the locant it goes with: 1(2H). */
const citeAddedHydrogen = added =>
  added.length ? '(' + added.map(loc => citeLocant(loc) + 'H').join(',') + ')' : '';
/* P-29.6.1, P-29.6.2.1, P-57.1.2: benzyl, benzylidene and tert-butyl, the retained groups that are
   preferred prefixes, unsubstituted only; [alkyl or alkylidene node → name], null for any other. They
   are simple prefixes (dibenzil, 1,2-di-terc-butil). The hyphen of "terc-butil" is added with the
   Portuguese spelling (lexicon.js). */
function retainedGroupName(node) {
  const [entry, other] = node.prefixes;
  if (!entry || other || node.isotopes || node.stereo.length || node.doubles.length || node.triples.length)
    return null;
  const { prefix, loc } = entry;
  if (node.length === 1)
    return isPhenyl(prefix) && !prefix.isotopes && !prefix.prefixes.length && !prefix.stereo.length
      ? 'benzil'
      : null;
  return node.length === 3 &&
    node.attachment === 2 &&
    loc === 2 &&
    prefix.kind === 'alkyl' &&
    prefix.text === 'metil'
    ? 'tercbutil'
    : null;
}
const isTertButoxy = node =>
  node.ending === 'oxi' && node.group.kind === 'alkyl' && node.group.text === 'tercbutil';
// (²H₃)metoxi.
const groupIsotopes = ({ group }) => (group.isotopes ? `(${group.isotopes})` : '');
const SPELL = {
  simple: node => node.name,
  alkyl: node => {
    const retained = retainedGroupName(node);
    if (retained) return retained;
    // P-14.3.4: no locants on a one-carbon group, nor where the substitution implies them
    // (pentafluoroetil, cloroetinil, tricloroetenil; locant-omission.js); a substituted ethenyl
    // or ethynyl group then needs no free-valence locant either (P-14.3.4.4).
    const ownUnlocated =
        node.length === 1 || (node.prefixes.length > 0 && groupPrefixLocantsImplied(node, samePrefix)),
      base = alkylPrefixName(
        node.length,
        node.attachment,
        node.doubles,
        node.triples,
        node.prefixes.length > 0 && !ownUnlocated
      ),
      own =
        base &&
        (node.prefixes.length ? citePrefixGroups(groupPrefixLocants(node.prefixes), ownUnlocated) : '');
    return base && own !== null
      ? citeStereodescriptors(node.stereo, { unlocated: node.length === 1 }) + own + base
      : null;
  },
  alkylidene: node => {
    if (!node.prefixes.length && !node.doubles.length && !node.triples.length && !node.stereo.length)
      return alkylidenePrefixName(node.length, node.attachment);
    const alkyl = SPELL.alkyl({ ...node, bond: 2 });
    return alkyl && alkyl + 'ideno';
  },
  ring: node => {
    const ring = ringPrefixBase(node),
      base = ring && withDehydroPrefixes(node.dehydro, ring),
      own = base && citeGroupPrefixes(node);
    if (!base || own === null || (node.aromatic && node.bond === 2)) return null;
    return (
      citeStereodescriptors(node.stereo) +
      own +
      (own && beginsWithLocant(base) ? '-' : '') +
      base +
      (node.bond === 2 ? 'ideno' : '')
    );
  },
  // P-29.3, P-32.2.1: the name of the heteromonocycle without its final vowel, the locant of the
  // free valence, "il": piridin-2-il, furan-2-il, 1H-pirrol-1-il, (5-metilfuran-2-il).
  heteroRing: node => {
    const name = heteromonocycleHydrideName(
        node.hetero.elements,
        node.hetero.elements.map((_, k) => node.hetero.indicated.includes(k + 1)),
        node.hetero.mancude
      ),
      own = name && citeOwnPrefixes(node.prefixes, node.hetero.elements.length),
      hydro = hydroPrefix(node.hetero.hydro);
    if (!name || own === null || hydro === null) return null;
    const base = withDehydroPrefixes(
      node.dehydro,
      hydro + (hydro && beginsWithLocant(name.base) ? '-' : '') + name.base
    );
    if (base === null) return null;
    return (
      citeStereodescriptors(node.stereo) +
      own +
      (own && beginsWithLocant(base) ? '-' : '') +
      base +
      '-' +
      citeLocant(node.attachment) +
      citeAddedHydrogen(node.hetero.added) +
      freeValenceEnding(node)
    );
  },
  // P-29.3, P-25: the name of the fused system (hydro prefixes, indicated hydrogen) without its
  // final vowel, the locant of the free valence with its added hydrogen, "il": naftalen-2-il,
  // 1H-indol-3-il, naftalen-4a(2H)-il (P-58.2.2).
  fusedRing: node => {
    const hydride = fusedHydrideSpelling(node.fused),
      name = hydride && withMultipleBonds(hydride, node.doubles, node.triples, citeComponentBond),
      base = name && withDehydroPrefixes(node.dehydro, name.base),
      own = base && citeOwnPrefixes(node.prefixes, 0);
    if (!base || own === null) return null;
    return (
      citeStereodescriptors(node.stereo) +
      own +
      (own && beginsWithLocant(base) ? '-' : '') +
      base +
      (name.closing ?? '') +
      '-' +
      citeLocant(node.attachment) +
      citeAddedHydrogen(node.fused.added) +
      freeValenceEnding(node)
    );
  },
  // P-23, P-24, P-29.3, P-32.1.3: the von Baeyer or spiro name with its unsaturation endings, the
  // locant of the free valence, "il": biciclo[2.2.1]heptan-2-il, 7-oxabiciclo[2.2.1]hept-5-en-2-il.
  ringSystem: node => {
    const { size, stem, replacement } = node.system,
      base = unsaturatedHydrideBase(stem, node.doubles, node.triples, { highestLocant: size }),
      own = base && citeOwnPrefixes(node.prefixes, size);
    if (!base || own === null) return null;
    const name = replacement + base;
    return (
      citeStereodescriptors(node.stereo) +
      own +
      (own && beginsWithLocant(name) ? '-' : '') +
      name +
      '-' +
      citeLocant(node.attachment) +
      freeValenceEnding(node)
    );
  },
  // P-28, P-29.3: the assembly name in brackets (its indicated hydrogen before them), then the
  // locant of the free valence: [1,1′-bifenil]-4-il, [2,2′-bipiridin]-5-il,
  // [1¹,2¹:2⁴,3¹-terfenil]-1⁴-il.
  ringAssembly: node => {
    const name = ringAssemblyName(node.assembly, true),
      own = name && citeOwnPrefixes(node.prefixes, 0);
    if (!name || own === null) return null;
    return (
      citeStereodescriptors(node.stereo) +
      own +
      (own && beginsWithLocant(name.base) ? '-' : '') +
      name.base +
      name.closing +
      '-' +
      citeLocant(node.attachment) +
      '-il'
    );
  },
  // P-26, P-29.3: the phane, then the locant of the free valence: 1,7(1),3,5(1,4)-tetrabenzena-
  // heptafan-7⁴-il.
  phane: node => {
    const name = phaneName(node.phane, node.doubles, node.triples),
      own = name && citeOwnPrefixes(node.prefixes, 0);
    if (!name || own === null) return null;
    return (
      citeStereodescriptors(node.stereo) +
      own +
      (own && beginsWithLocant(name.base) ? '-' : '') +
      name.base +
      '-' +
      citeLocant(node.attachment) +
      '-il'
    );
  },
  chalcogenyl: node => {
    // P-63.2.2.2: phenoxy is contracted like the short alkoxy groups (4-chlorophenoxy).
    if (isPhenoxy(node)) {
      const own = citeGroupPrefixes(node.group);
      return own === null ? null : own + groupIsotopes(node) + 'fenoxi';
    }
    // P-63.2.2.2: terc-butoxi.
    if (isTertButoxy(node)) return 'tercbutoxi';
    if (!isContractedAlkoxy(node)) return acylLocant(node.ending) + citeInComposite(node.group) + node.ending;
    const own = citeGroupPrefixes(node.group);
    return own === null
      ? null
      : citeStereodescriptors(node.group.stereo) +
          own +
          groupIsotopes(node) +
          IUPAC_STEMS[node.group.length] +
          'oxi';
  },
  amino: node => {
    // P-67.1.4.3.2: nitramido, from nitramide (metilnitramido).
    const nitro = node.substituents.findIndex(prefix => isPrefix(prefix, 'nitro'));
    if (nitro !== -1) {
      const others = node.substituents.filter((_, k) => k !== nitro),
        own = citePrefixGroups(groupPrefixLocants(others.map(prefix => ({ prefix, loc: 'N' }))), true);
      return own === null ? null : own + 'nitramido';
    }
    const aniline = anilineRing(node);
    if (aniline) {
      const others = node.substituents.filter((_, k) => k !== node.substituents.indexOf(aniline)),
        own = citePrefixGroups(
          groupPrefixLocants([...others.map(prefix => ({ prefix, loc: 'N' })), ...aniline.prefixes])
        );
      return own === null ? null : own + 'anilino';
    }
    const own = citePrefixGroups(
      groupPrefixLocants(node.substituents.map(prefix => ({ prefix, loc: 'N' }))),
      true
    );
    // P-93.4.2.1.3: the double bond of the group to its nitrogen ((E)-benzilidenoamino).
    return own === null
      ? null
      : citeStereodescriptors(node.stereo ?? NO_STEREO, { unlocated: true }) + own + 'amino';
  },
  carbamoyl: node => {
    const own = citePrefixGroups(
      groupPrefixLocants(node.substituents.map(prefix => ({ prefix, loc: 'N' }))),
      true
    );
    return own === null ? null : own + CARBAMOYL_NAMES[node.chalcogen];
  },
  sulfamoyl: node => {
    const own = citePrefixGroups(
      groupPrefixLocants(node.substituents.map(prefix => ({ prefix, loc: 'N' }))),
      true
    );
    return own === null ? null : own + 'sulfamoil';
  },
  // P-66.4.1.3.1: the amino nitrogen is N and the imino one N′.
  carbamimidoyl: node => {
    const own = citePrefixGroups(
      groupPrefixLocants([
        ...node.amino.map(prefix => ({ prefix, loc: 'N' })),
        ...node.imino.map(prefix => ({ prefix, loc: 'N′' }))
      ])
    );
    return own === null
      ? null
      : citeStereodescriptors(node.stereo ?? NO_STEREO, { unlocated: true }) + own + 'carbamimidoil';
  },
  acyl: node => node.name,
  acyloxy: node => citeInComposite(node.acyl) + 'oxi',
  // P-65.6.3.2.3: an ester group -CO-OR whose carbon is not in a chain, "<R-oxy>carbonyl".
  oxycarbonyl: node => citeInComposite(node.oxy) + CARBONYL_NAMES[node.chalcogen],
  acylamino: node => node.name,
  // P-73.6 (1): the cation name with "il" added (azânio → azanioil).
  cationyl: node => (node.ring ? node.cation : node.cation + (node.bond === 2 ? 'ilideno' : 'il')),
  // P-68.3.1.2.1, P-29.2: the free valence takes locant 1 (2-fenilhidrazin-1-il); the locants are
  // left out when the prefixes can be on no other nitrogen (P-14.3.4: hidrazinil,
  // (propan-2-ilideno)hidrazinil, fenil-hidrazinilideno, fenildiazenil).
  mononuclearyl: node => {
    const stem = mononuclearGroupStem(node.element) + (YL_ENDINGS[node.bond] ?? '');
    if (!node.substituents.length) return stem;
    const own = citePrefixGroups(
      groupPrefixLocants(node.substituents.map(prefix => ({ prefix, loc: 1 }))),
      true
    );
    return own === null ? null : own + (stem.startsWith('λ') ? '-' : '') + stem;
  },
  // P-67.1.4.1.1.5: hydroxy and alkoxy groups are added to the acyl group, whose own organyl groups
  // stay with it: dimetoxifosforil, metoxi(metilfosfonoil).
  phosphoryl: ({ element, infixes, organyls, groups }) => {
    const cite = prefixes =>
        prefixes.length
          ? citePrefixGroups(groupPrefixLocants(prefixes.map(prefix => ({ prefix, loc: 1 }))), true)
          : '',
      base = cite(organyls),
      added = cite(groups);
    if (base === null || added === null) return null;
    const acid = oxoacylAcid(element, groups.length + singleInfixes(infixes).length + 1),
      acyl = base + oxoacylName(acid.stem, infixes);
    return added + (added && base ? enclose(acyl) : acyl);
  },
  // P-29.3.1: dissilanil, 1-(sililsulfanil)dissiloxanil, trissilan-2-il; prefix locants are left out
  // when every hydrogen is replaced by the same group (P-14.3.4.5: pentametildissilanil).
  heteroChainyl: node => {
    const chain = heteroChainNamed(node.chain),
      ending = impliesAttachment(chain) ? 'il' : '-' + node.attachment + '-il';
    if (!node.prefixes.length) return chain.base + ending;
    const own = citePrefixGroups(
      groupPrefixLocants(node.prefixes),
      // With the locants of the λ-convention, all are cited.
      !chain.doubles.length && impliesAttachment(chain) && heteroChainylLocantsImplied(node)
    );
    return own === null
      ? null
      : citeStereodescriptors(node.stereo ?? NO_STEREO) +
          own +
          (own && beginsWithLocant(chain.base) ? '-' : '') +
          chain.base +
          ending;
  },
  hydrazinyl: node => {
    const ending = node.bond === 2 ? 'ilideno' : 'il';
    if (!node.prefixes.length) return node.unit + ending;
    const implied = hydrazinylLocantsImplied(node),
      own = citePrefixGroups(groupPrefixLocants(node.prefixes), implied);
    return own === null
      ? null
      : citeStereodescriptors(node.stereo ?? NO_STEREO, { unlocated: implied }) +
          own +
          node.unit +
          (implied ? '' : '-1-') +
          ending;
  }
};
/* The bonds a prefix makes to the atom that bears it: two for an "-ilideno" group. */
const DOUBLY_BONDED = new Set(['oxo', 'imino', 'sulfanilideno', 'selanilideno', 'telanilideno']);
export function prefixBondOrder(prefix) {
  if (prefix.bond > 1) return prefix.bond;
  const isDouble =
    prefix.kind === 'alkylidene' || DOUBLY_BONDED.has(prefix.kind === 'simple' ? prefix.name : prefix.ending);
  return isDouble ? 2 : 1;
}
/* The bonds left on each atom of a chain group for its prefixes. */
export const heteroChainylRoom = ({ chain, attachment }) =>
  heteroChainNamed(chain).room.map((room, k) => room - (k + 1 === attachment ? 1 : 0));
// P-14.3.4.4: pentametildissiloxanil, dibenzilidenodissilanil.
const heteroChainylLocantsImplied = node =>
  placementIsImplied(
    heteroChainylRoom(node),
    node.prefixes.map(entry => entry.prefix),
    false
  );
/* The ways of placing prefixes on the atoms of a chain with `room` bonds left on each: lists of locants, one per
   prefix; an "-ilideno" prefix takes two bonds. Equal prefixes are interchangeable: each has a locant not
   lower than the one before. */
export function prefixPlacements(room, prefixes) {
  const placements = [],
    left = room.slice(),
    place = at => {
      const k = at.length;
      if (k === prefixes.length) {
        placements.push(at);
        return;
      }
      const order = prefixBondOrder(prefixes[k]),
        alike = prefixes.lastIndexOf(prefixes[k], k - 1);
      for (let loc = k && alike >= 0 ? at[alike] : 1; loc <= room.length; loc++)
        if (left[loc - 1] >= order) {
          left[loc - 1] -= order;
          place([...at, loc]);
          left[loc - 1] += order;
        }
    };
  place([]);
  return placements;
}
/* P-14.3.4.4: whether the prefixes on a chain make one isomer only, wherever they are placed
   (`symmetric`: its two directions are equivalent, as in hydrazine, so that a placement and its mirror
   image are the same compound). */
export function placementIsImplied(room, prefixes, symmetric) {
  const key = at =>
    at
      .map((loc, k) => loc + ':' + prefixes[k].text)
      .sort()
      .join('|');
  const isomers = new Set(
    prefixPlacements(room, prefixes).map(at => {
      const own = key(at);
      if (!symmetric) return own;
      const mirror = key(at.map(loc => room.length + 1 - loc));
      return own < mirror ? own : mirror;
    })
  );
  return isomers.size === 1;
}
/* The bonds left on the two nitrogen atoms of a hydrazine or diazene group for its prefixes:
   nitrogen 1 bears the free valence, and has one bond left in a hydrazinyl group and none in
   hydrazinylidene and diazenyl; nitrogen 2 has two in hydrazine, one in diazene. */
const hydrazinylRoom = (unit, bond) => (unit === 'diazen' ? [0, 1] : [bond === 2 ? 0 : 1, 2]);
export function hydrazinylPlacements(unit, bond, prefixes) {
  return prefixPlacements(hydrazinylRoom(unit, bond), prefixes);
}
function hydrazinylLocantsImplied(node) {
  return placementIsImplied(
    hydrazinylRoom(node.unit, node.bond),
    node.prefixes.map(entry => entry.prefix),
    false
  );
}
/* P-16.9.1: a simple prefix has no substituent prefix of its own; compound prefixes do. */
/* The groups -C(=N…)-X of imidic and hydrazonic acids and of their derivatives without substituents, by the
   elements of X and of the nitrogen group: "O=N" is -C(=NH)-OH. */
export const IMIDIC_PREFIXES = Object.freeze({
  'O=N': 'C-hidroxicarbonimidoil',
  'O=NO': 'C,N-dihidroxicarbonimidoil',
  'O=NN': 'C-hidroxicarbonohidrazonoil',
  'N=NN': 'carbamohidrazonoil',
  'NN=N': 'hidrazinacarboximidoil',
  'NN=NN': 'hidrazinacarbohidrazonoil'
});
/* Simple prefixes made of a parent hydride and an acyl ending, or by functional replacement, are
   cited like compound ones (P-16.5.1.2: 2-(hidrazinacarbonil)…, bis(hidrazinacarbonil);
   P-65.1.5.2: 2-(thiocarboxy)…). */
const COMPOUND_SIMPLE_PREFIXES = new Set([
  ...Object.keys(REPLACED_ACID_PREFIXES),
  'hidrazinacarbonil',
  'ditiocarboxi',
  ...Object.values(IMIDIC_PREFIXES).filter(name => name !== 'carbamohidrazonoil')
]);
const COMPOUND = {
  simple: node => COMPOUND_SIMPLE_PREFIXES.has(node.name),
  alkyl: node => !retainedGroupName(node) && (node.prefixes.length > 0 || node.stereo.length > 0),
  alkylidene: node => !retainedGroupName(node) && (node.prefixes.length > 0 || node.stereo.length > 0),
  ring: node => node.prefixes.length > 0 || node.stereo.length > 0,
  heteroRing: node => node.prefixes.length > 0 || node.stereo.length > 0,
  fusedRing: node => node.prefixes.length > 0 || node.stereo.length > 0,
  ringSystem: node => node.prefixes.length > 0 || node.stereo.length > 0,
  ringAssembly: () => true,
  phane: () => true,
  chalcogenyl: node =>
    isPhenoxy(node)
      ? node.group.prefixes.length > 0
      : !isTertButoxy(node) &&
        !(isContractedAlkoxy(node) && node.group.prefixes.length === 0 && node.group.stereo.length === 0),
  amino: node => !['anilino', 'nitramido'].includes(SPELL.amino(node)),
  acyl: node => node.substituted,
  acyloxy: () => true,
  oxycarbonyl: () => true,
  carbamoyl: () => true,
  sulfamoyl: () => true,
  carbamimidoyl: () => true,
  acylamino: node => node.substituted,
  cationyl: node => node.substituted,
  hydrazinyl: node => node.prefixes.length > 0,
  // P-14.1.3: "bis(λ⁴-sulfanil)", "2-(λ⁵-fosfanil)".
  mononuclearyl: node => node.substituents.length > 0 || lambdaOf(node.element) !== null,
  heteroChainyl: node => node.prefixes.length > 0,
  phosphoryl: node => node.organyls.length + node.groups.length > 0
};

/* ---------------------------------------------------------------- constructors */

/* Nodes are interned by structure: kind and fields, with child prefixes standing for themselves
   (they are interned first, so each has a unique identity number). */
const internedPrefixes = new Map(),
  prefixIdentity = new WeakMap();
function structuralKey(node) {
  return JSON.stringify(node, (key, value) =>
    value && typeof value === 'object' && prefixIdentity.has(value) ? '#' + prefixIdentity.get(value) : value
  );
}
function intern(node) {
  const key = structuralKey(node),
    existing = internedPrefixes.get(key);
  if (existing) return existing;
  const own = SPELL[node.kind](node);
  if (!own) return null;
  const spelled = node.isotopes ? citeIsotopes(node, own) : own;
  if (!spelled) return null;
  const text = node.centerStereo ? `(${node.centerStereo})-${spelled}` : spelled;
  const prefix = Object.freeze({
    ...node,
    text,
    compound: Boolean(node.centerStereo) || COMPOUND[node.kind](node)
  });
  internedPrefixes.set(key, prefix);
  prefixIdentity.set(prefix, internedPrefixes.size);
  return prefix;
}
/* The prefixes of a node in one order, whatever that of the atoms: equal groups are the same node. */
const located = prefixes =>
  Object.freeze(
    prefixes
      .map(({ loc, prefix }) => Object.freeze({ loc, prefix }))
      .sort(
        (a, b) =>
          comparePrefixLocants(a.loc, b.loc) ||
          (a.prefix.text < b.prefix.text ? -1 : Number(a.prefix.text > b.prefix.text))
      )
  );
/* A copy of a description that does not change; the prefixes in it stand for themselves. */
function frozen(value) {
  if (!value || typeof value !== 'object' || prefixIdentity.has(value)) return value;
  return Object.freeze(
    Array.isArray(value)
      ? value.map(frozen)
      : Object.fromEntries(Object.entries(value).map(([key, item]) => [key, frozen(item)]))
  );
}
/* P-93.5: the stereodescriptors of a prefix, [{loc, kind}] in locant order. */
const stereodescriptors = stereo =>
  Object.freeze(
    stereo
      .map(({ loc, to, kind }) => Object.freeze(to === undefined ? { loc, kind } : { loc, to, kind }))
      .sort((a, b) => a.loc - b.loc || a.kind.localeCompare(b.kind))
  );
const NO_STEREO = stereodescriptors([]);

export function simplePrefix(name) {
  return intern({ kind: 'simple', name });
}
export function alkylPrefix(length, attachment, prefixes = [], doubles = [], triples = [], stereo = []) {
  return intern({
    kind: 'alkyl',
    length,
    attachment,
    prefixes: located(prefixes),
    doubles: Object.freeze(doubles.slice().sort((a, b) => a - b)),
    triples: Object.freeze(triples.slice().sort((a, b) => a - b)),
    stereo: stereodescriptors(stereo)
  });
}
/* P-82.2.1: the isotope descriptor of a prefix, before its own part of the name, after its prefixes and its
   hydro prefixes: (2-¹³C)etil, amino(¹⁴C)metil. */
function citeIsotopes(node, spelled) {
  const bare = isotopicPart(node);
  return bare && spelled.endsWith(bare)
    ? spelled.slice(0, spelled.length - bare.length).replace(/-$/, '') +
        `(${node.isotopes})` +
        (/^\d/.test(bare) ? '-' : '') +
        bare
    : null;
}
/* The part of the name of a prefix that its isotope descriptor precedes. */
export function isotopicPart(node) {
  const plain = SPELL[node.kind]({
    ...node,
    ...(node.prefixes ? { prefixes: [] } : {}),
    ...(node.stereo ? { stereo: [] } : {})
  });
  return plain && (node.fused || node.hetero ? plain.replace(/^(?:\d[^-]*-)?[a-z]+hidro-?/, '') : plain);
}
/* The same prefix with an isotope descriptor; on a contracted alkoxy prefix it is that of its alkyl group. */
export function withIsotopes(prefix, isotopes) {
  const node = { ...prefix };
  delete node.text;
  delete node.compound;
  if (isotopes) {
    if (
      !['simple', 'acyl', 'alkyl', 'alkylidene', 'ring', 'heteroRing', 'fusedRing', 'ringSystem'].includes(
        node.kind
      )
    )
      return null;
    node.isotopes = isotopes;
  }
  return intern(node);
}
/* The same prefix with stereodescriptors (P-93.5). They belong to an alkyl chain or a ring group
   ([(2S)-1-methylpyrrolidin-2-yl]); one cited before a contracted alkoxy prefix
   ((1S)-1-chloroethoxy) belongs to its alkyl group. */
// The groups with nitrogen, whose double bonds may have a descriptor: (E)-fenildiazenil.
const NITROGEN_GROUP_KINDS = new Set(['amino', 'hydrazinyl', 'heteroChainyl', 'carbamimidoyl']);
// Those whose double bonds may have a compound locant (P-93.5.2.3).
const COMPOUND_LOCANT_KINDS = new Set(['ringSystem', 'ringAssembly', 'fusedRing']);
export function withStereodescriptors(prefix, stereo) {
  if (!stereo.length) return prefix;
  if (prefix?.kind === 'chalcogenyl' && isContractedAlkoxy(prefix))
    return chalcogenylPrefix(withStereodescriptors(prefix.group, stereo), prefix.ending);
  if (!(prefix?.stereo ?? NITROGEN_GROUP_KINDS.has(prefix?.kind)) || prefix.stereo?.length) return null;
  if (stereo.some(({ to }) => to !== undefined) && !COMPOUND_LOCANT_KINDS.has(prefix.kind)) return null;
  // The node without the fields that intern() derives from it.
  const node = { ...prefix, stereo: stereodescriptors(stereo) };
  delete node.text;
  delete node.compound;
  return intern(node);
}
/* The same "-ilideno" group with the descriptor of the double bond that joins it, at its free valence
   (N-[(E)-fenilmetilideno]), beside those it has. */
export function withYlideneDescriptor(prefix, kind) {
  if (!prefix?.stereo || prefixBondOrder(prefix) !== 2 || !Number.isInteger(prefix.attachment)) return null;
  const node = { ...prefix, stereo: stereodescriptors([...prefix.stereo, { loc: prefix.attachment, kind }]) };
  delete node.text;
  delete node.compound;
  return intern(node);
}
/* P-93.2, P-93.3.4.1: a group whose free valence is on a stereogenic atom of sulfur, phosphorus or
   silicon, whose descriptor has no locant: (S)-metanossulfinil, (R)-etil(metil)fosfanil. */
const CENTERED_KINDS = new Set(['acyl', 'mononuclearyl', 'phosphoryl']);
export function withCenterDescriptor(prefix, kind) {
  if (!kind || !prefix) return prefix;
  if (!CENTERED_KINDS.has(prefix.kind) || prefix.centerStereo) return null;
  const node = { ...prefix, centerStereo: kind };
  delete node.text;
  delete node.compound;
  return intern(node);
}
export function alkylidenePrefix(length, attachment, prefixes = [], doubles = [], triples = [], stereo = []) {
  return intern({
    kind: 'alkylidene',
    length,
    attachment,
    prefixes: located(prefixes),
    doubles: Object.freeze(doubles.slice().sort((a, b) => a - b)),
    triples: Object.freeze(triples.slice().sort((a, b) => a - b)),
    stereo: stereodescriptors(stereo)
  });
}
/* `dehydro`, here and in the two below: the locants of the prefixes "desidro" (P-31.2.4). */
export function ringPrefix(size, aromatic, prefixes = [], doubles = [], triples = [], dehydro = []) {
  return intern({
    kind: 'ring',
    size,
    aromatic,
    dehydro: Object.freeze(dehydro.slice()),
    prefixes: located(prefixes),
    doubles: Object.freeze(doubles.slice().sort((a, b) => a - b)),
    triples: Object.freeze(triples.slice().sort((a, b) => a - b)),
    stereo: NO_STEREO
  });
}
/* hetero: {elements (by locant), indicated (locants), mancude}. */
/* hetero: {elements, indicated, mancude, hydro, added}, the last two as in fusedRingPrefix. */
export function heteroRingPrefix(
  { elements, indicated, mancude, hydro = [], added = [] },
  attachment,
  prefixes = [],
  dehydro = []
) {
  const hetero = { elements, indicated, mancude, hydro, added };
  return intern({
    kind: 'heteroRing',
    hetero,
    dehydro: Object.freeze(dehydro.slice()),
    attachment,
    prefixes: located(prefixes),
    stereo: NO_STEREO
  });
}
/* P-68.3.1.2.1, P-68.3.1.3.1: a hydrazine ("hidrazin") or diazene ("diazen") group; bond is the
   order of the free valence at nitrogen 1, prefixes [{loc (1 or 2), prefix}]. */
export function hydrazinylPrefix(unit, bond, prefixes = []) {
  if (prefixes.some(entry => !entry.prefix)) return null;
  // Each nitrogen holds no more groups than its bonds allow.
  const room = hydrazinylRoom(unit, bond);
  for (const loc of [1, 2]) {
    const used = prefixes
      .filter(entry => entry.loc === loc)
      .reduce((sum, entry) => sum + prefixBondOrder(entry.prefix), 0);
    if (used > room[loc - 1]) return null;
  }
  const sorted = prefixes
    .slice()
    .sort((a, b) => a.loc - b.loc || (a.prefix.text < b.prefix.text ? -1 : a.prefix.text > b.prefix.text));
  return intern({ kind: 'hydrazinyl', unit, bond, prefixes: located(sorted) });
}
/* P-29.2, P-31.1.4.2.4: a ring group whose free valence is a double bond (ciclo-hexilideno,
   piperidin-4-ilideno, 9H-fluoren-9-ilideno); null for a group that cannot have one. */
const YLIDENE_KINDS = new Set(['ring', 'heteroRing', 'fusedRing', 'ringSystem']);
export function ylidenePrefix(prefix) {
  if (!prefix || !YLIDENE_KINDS.has(prefix.kind) || prefix.bond === 2) return null;
  // The node without the fields that intern() derives from it.
  const node = { ...prefix, bond: 2 };
  delete node.text;
  delete node.compound;
  return intern(node);
}
/* The kinds of prefix that name a ring group: its free valence is on a ring atom. */
export const RING_PREFIX_KINDS = Object.freeze(
  new Set(['ring', 'heteroRing', 'fusedRing', 'ringSystem', 'ringAssembly', 'phane'])
);
/* fused: {name, indicated, hydro, added (locants), saturated}; doubles, triples: the bond locants of its endings
   (P-31.1.5.2.1). */
export function fusedRingPrefix(
  { name, indicated, hydro, added, saturated },
  attachment,
  prefixes = [],
  { doubles = [], triples = [], dehydro = [] } = {}
) {
  return intern({
    kind: 'fusedRing',
    dehydro: Object.freeze(dehydro.slice()),
    fused: { name, indicated, hydro, added, saturated: Boolean(saturated) },
    attachment,
    doubles: doubles.slice().sort((a, b) => a - b),
    triples: triples.slice().sort((a, b) => a - b),
    prefixes: located(prefixes),
    stereo: NO_STEREO
  });
}
/* system: {size, stem, replacement} (ring-system-hydrides.js); doubles, triples: bond locants. */
export function ringSystemPrefix({ size, stem, replacement }, attachment, doubles, triples, prefixes = []) {
  return intern({
    kind: 'ringSystem',
    system: { size, stem, replacement },
    attachment,
    doubles: doubles.slice().sort((a, b) => a - b),
    triples: triples.slice().sort((a, b) => a - b),
    prefixes: located(prefixes),
    stereo: NO_STEREO
  });
}
/* assembly: {count, unit, junctions, indicated, hydro, replaced}, as in the description of a ring
   assembly parent (substitutive.js, ring-assemblies.js). */
/* P-26: a phane as described for its name (phaneName), with its multiple bonds and free valence. */
export function phanePrefix(phane, doubles, triples, attachment, prefixes = []) {
  const { skeleton, amplificants, indicated, hydro = [], replaced = [] } = phane;
  return intern({
    kind: 'phane',
    phane: { skeleton, amplificants, indicated, hydro, added: [], replaced },
    doubles,
    triples,
    attachment,
    prefixes: located(prefixes),
    stereo: NO_STEREO
  });
}
export function ringAssemblyPrefix(assembly, attachment, prefixes = []) {
  const { count, unit, junctions, indicated, hydro = [], replaced = [] } = assembly;
  return intern({
    kind: 'ringAssembly',
    assembly: { count, unit, junctions, indicated, hydro, replaced },
    attachment,
    prefixes: located(prefixes),
    stereo: NO_STEREO
  });
}
/* ending: oxi, sulfanil, selanil, telanil, sulfinil, sulfonil, peroxi, disulfanil, diselanil,
   ditelanil, imino. */
const CYANATE_PREFIXES = Object.freeze({
  oxi: 'cianato',
  sulfanil: 'tiocianato',
  selanil: 'selenocianato',
  telanil: 'telurocianato'
});
export function chalcogenylPrefix(group, ending) {
  // P-65.2.2: tiocianato, not cianosulfanil.
  if (group && CYANATE_PREFIXES[ending] && isPrefix(group, 'ciano'))
    return simplePrefix(CYANATE_PREFIXES[ending]);
  return group ? intern({ kind: 'chalcogenyl', group, ending }) : null;
}
/* P-29.3, P-68.1.2, P-68.2.2, P-68.3.2: the substituent groups of the mononuclear hydrides
   (boranil, silil, fosfanil, λ⁶-sulfanil), with the groups on that atom (trimetilsilil,
   dimetilfosfanil, pentafluoro-λ⁶-sulfanil), and a free valence of order `bond` (P-29.2:
   dimetil(oxo)-λ⁶-sulfanilideno, oxo-λ⁵-azanilidino). `element` may have a nonstandard bonding number. */
export function mononuclearylPrefix(element, substituents = [], bond = 1) {
  if (!mononuclearGroupStem(element) || substituents.some(prefix => !prefix)) return null;
  const used = substituents.reduce((sum, prefix) => sum + prefixBondOrder(prefix), bond);
  if (used > bondingNumberOf(element)) return null;
  return intern({
    kind: 'mononuclearyl',
    element,
    ...(bond > 1 ? { bond } : {}),
    substituents: Object.freeze(substituents.slice().sort(comparePrefixes))
  });
}
/* A group of a chain of silicon or phosphorus (hetero-chains.js), by the name of the chain, the
   position of its free valence and its prefixes [{loc, prefix}]; null when they do not fit. */
export function heteroChainylPrefix(chain, attachment, prefixes = []) {
  const named = heteroChainNamed(chain);
  if (!named || prefixes.some(entry => !entry.prefix)) return null;
  const free = named.room.flatMap((room, k) => (room ? [k + 1] : []));
  if (!free.includes(attachment) || (chainEndPair(named) && attachment !== free[0])) return null;
  const room = heteroChainylRoom({ chain, attachment });
  for (const { loc, prefix } of prefixes) if ((room[loc - 1] -= prefixBondOrder(prefix)) < 0) return null;
  const sorted = prefixes.slice().sort((a, b) => a.loc - b.loc || comparePrefixes(a.prefix, b.prefix));
  return intern({ kind: 'heteroChainyl', chain, attachment, prefixes: located(sorted) });
}
/* P-61.3.2.3, P-67.1.4.5: the groups of the halogen acids, by the halogen and its =O groups (iodosil, iodil,
   percloril). */
const HALOGENYL_NAMES = Object.freeze({
  F: ['fluorosil', 'fluoril', 'perfluoril'],
  Cl: ['clorosil', 'cloril', 'percloril'],
  Br: ['bromosil', 'bromil', 'perbromil'],
  I: ['iodosil', 'iodil', 'periodil']
});
export const halogenylPrefix = (halogen, oxygens) =>
  HALOGENYL_NAMES[halogen]?.[oxygens - 1] ? simplePrefix(HALOGENYL_NAMES[halogen][oxygens - 1]) : null;
/* {name: [halogen, number of =O groups]}. */
export const HALOGENYL_GROUPS = Object.freeze(
  Object.fromEntries(
    Object.entries(HALOGENYL_NAMES).flatMap(([halogen, names]) =>
      names.map((name, k) => [name, [halogen, k + 1]])
    )
  )
);
/* P-67.1.4.1.1: the acyl groups of the acids of phosphorus, arsenic and antimony, by the groups of the acid
   besides the free valence: >P(O)- from phosphoric acid, >PH(O) from phosphonic acid, -PH2(O) from
   phosphinic acid, >P(S)- and -P(O)Cl2 with their infixes (fosforotioil, fosforodicloridoil). The organyl
   groups replace hydrogen; `groups` are those on the chalcogen atoms in place of -OH, added to the acyl
   group (hidroxi, sulfanil, metoxi). -P(O)(OH)2, -As(O)(OH)2 and -Sb(O)(OH)2 have retained prefixes
   (P-67.1.4.1.1.1). */
const RETAINED_OXOACYLS = Object.freeze({ P: 'fosfono', As: 'arsono', Sb: 'estibono' });
const RETAINED_OXOACYL_NAMES = Object.freeze(Object.values(RETAINED_OXOACYLS));
export function phosphorylPrefix(organyls, groups, { element = 'P', infixes = [] } = {}) {
  if ([...organyls, ...groups].some(prefix => !prefix)) return null;
  const acid = oxoacylAcid(element, groups.length + singleInfixes(infixes).length + 1);
  if (!acid || organyls.length > acid.hydrogens) return null;
  if (groups.length === 2 && !infixes.length && groups.every(prefix => isPrefix(prefix, 'hidroxi')))
    return simplePrefix(RETAINED_OXOACYLS[element]);
  return intern({
    kind: 'phosphoryl',
    element,
    infixes: Object.freeze(infixes.slice().sort()),
    organyls: Object.freeze(organyls.slice().sort(comparePrefixes)),
    groups: Object.freeze(groups.slice().sort(comparePrefixes))
  });
}
export function aminoPrefix(substituents) {
  if (!substituents.length) return simplePrefix('amino');
  // A group with a double free valence takes both places (P-62.3.1.1: [(4-clorofenil)metilideno]amino).
  return substituents.every(Boolean) &&
    substituents.reduce((sum, prefix) => sum + prefixBondOrder(prefix), 0) <= 2
    ? intern({ kind: 'amino', substituents: Object.freeze(substituents.slice().sort(comparePrefixes)) })
    : null;
}
/* P-66.1.4.4: with =S, =Se or =Te, carbamothioyl… */
export const CARBAMOYL_NAMES = Object.freeze({
  O: 'carbamoil',
  S: 'carbamotioil',
  Se: 'carbamoselenoil',
  Te: 'carbamoteluroil'
});
/* P-66.1.1.4.3: -CO-NH2 is carbamoyl; the substituents of its nitrogen are cited before it. */
export function carbamoylPrefix(substituents, chalcogen = 'O') {
  if (!substituents.length) return simplePrefix(CARBAMOYL_NAMES[chalcogen]);
  return substituents.length <= 2 && substituents.every(Boolean)
    ? intern({
        kind: 'carbamoyl',
        chalcogen,
        substituents: Object.freeze(substituents.slice().sort(comparePrefixes))
      })
    : null;
}
/* P-66.1.1.4.2: -SO2-NH2 is sulfamoyl, substituted like carbamoyl. */
export function sulfamoylPrefix(substituents) {
  if (!substituents.length) return simplePrefix('sulfamoil');
  return substituents.length <= 2 && substituents.every(Boolean)
    ? intern({ kind: 'sulfamoyl', substituents: Object.freeze(substituents.slice().sort(comparePrefixes)) })
    : null;
}
/* P-66.4.1.3.1: -C(=NH)-NH2 is carbamimidoyl, with the groups on its amino nitrogen (N) and on its
   imino nitrogen (N′). */
export function carbamimidoylPrefix(amino, imino) {
  if (!amino.length && !imino.length) return simplePrefix('carbamimidoil');
  return amino.length <= 2 && imino.length <= 1 && [...amino, ...imino].every(Boolean)
    ? intern({
        kind: 'carbamimidoyl',
        amino: Object.freeze(amino.slice().sort(comparePrefixes)),
        imino: Object.freeze(imino.slice())
      })
    : null;
}
export function acylPrefix(name, substituted, source = null) {
  return name ? intern({ kind: 'acyl', name, substituted, ...(source && { source: frozen(source) }) }) : null;
}
export function acyloxyPrefix(acyl) {
  return acyl ? intern({ kind: 'acyloxy', acyl }) : null;
}
export function acylaminoPrefix(name, substituted, source = null) {
  return name
    ? intern({ kind: 'acylamino', name, substituted, ...(source && { source: frozen(source) }) })
    : null;
}
/* P-73.6: a cationic substituent group named from its cation (internal name, ending "-io") with
   the free valence at the cationic center; `substituted` when the cation has substituents. */
export function cationylPrefix(cation, substituted, bond = 1) {
  return cation ? intern({ kind: 'cationyl', cation, substituted, ...(bond === 2 && { bond }) }) : null;
}
/* P-73.6: a substituent group of a cationic ring, by its whole name (1-metilpiridin-1-io-4-il). */
export function ringCationylPrefix(name) {
  return name ? intern({ kind: 'cationyl', cation: name, substituted: true, ring: true }) : null;
}
/* "<group>oxy": acyloxy for an acyl group; alkoxy, aryloxy or heterocyclyloxy for a carbon group
   (P-63.2.2, P-65.6.3.3). */
const OXY_GROUP_KINDS = new Set([
  'alkyl',
  // P-68.3.1.1.1.5: aminooxi, (metilamino)oxi.
  'amino',
  'mononuclearyl',
  'heteroChainyl',
  ...RING_PREFIX_KINDS
]);
/* The prefixes of oxalic acid and its monoamide, -CO-COOH and -CO-CO-NH2. */
export const OXALIC_PREFIXES = Object.freeze(['oxalo', 'oxamoil']);
/* P-65.2.1.5: the groups -CO-X, -CS-X and -C(=NH)-X of the halogens and pseudohalogens. */
export const CARBONIC_ACYL_NAMES = Object.freeze(Object.keys(ACIDS_OF_CARBONIC_ACYLS));
/* P-65.2.1.6, P-65.6.3.2.3: the one-carbon groups -CO-X that an O, S, Se or Te atom may bear: carboxioxi,
   (metoxicarbonil)oxi, carbamoiloxi, carbonocloridoiloxi, (sulfanilcarbonil)oxi. */
const CARBONIC_GROUP_NAMES = Object.freeze(['carboxi', 'ditiocarboxi', ...CARBONIC_ACYL_NAMES]);
export const isCarbonicGroup = group =>
  ['oxycarbonyl', 'carbamoyl', 'carbamimidoyl'].includes(group?.kind) ||
  [...CARBONIC_GROUP_NAMES, ...Object.values(CARBAMOYL_NAMES), 'carbamimidoil'].some(name =>
    isPrefix(group, name)
  );
/* P-67.1.4: the acyl groups of the acids of phosphorus, arsenic, antimony, boron (borono) and sulfur, and those of
   nitric and nitrous acids, that an O, S, Se, Te or N atom may bear: (dimetoxifosforil)oxi, sulfooxi, (clorosulfonil)oxi,
   (metoxisulfonil)amino, nitrooxi; and those of their anions (P-72.6.1): fosfonatooxi, sulfonatooxi. */
export const isOxoacylGroup = group =>
  ['phosphoryl', 'sulfamoyl'].includes(group?.kind) ||
  (group?.kind === 'chalcogenyl' && Boolean(CHALCOGEN_ACYLS[group.ending])) ||
  [
    ...RETAINED_OXOACYL_NAMES,
    ...Object.values(CHALCOGEN_ACID_PREFIXES).flatMap(Object.values),
    ...Object.keys(REPLACED_ACID_PREFIXES),
    'sulfamoil',
    'borono',
    'sulfonato',
    'sulfinato',
    'fosfonato',
    'arsonato'
  ].some(name => isPrefix(group, name));
/* (fenilsulfanil), of a group on S, Se or Te. */
export const isChalcogenylGroup = group =>
  group?.kind === 'chalcogenyl' && ['sulfanil', 'selanil', 'telanil'].includes(group.ending);
/* The chalcogen atom that bears the free valence of a prefix: O of metoxi, hidroxi, metilperoxi; S of (metilsulfanil),
   metildissulfanil, trissulfanil; null for another prefix. */
const ENDING_ELEMENTS = Object.freeze({
  oxi: 'O',
  peroxi: 'O',
  hidroxi: 'O',
  hidroperoxi: 'O',
  sulfanil: 'S',
  disulfanil: 'S',
  selanil: 'Se',
  diselanil: 'Se',
  telanil: 'Te',
  ditelanil: 'Te'
});
export function chalcogenOfPrefix(prefix) {
  if (prefix?.kind === 'chalcogenyl') return ENDING_ELEMENTS[prefix.ending] ?? null;
  if (prefix?.kind === 'simple') return ENDING_ELEMENTS[prefix.name] ?? null;
  const element =
    prefix?.kind === 'heteroChainyl' && heteroChainNamed(prefix.chain).elements[prefix.attachment - 1];
  return CHALCOGENS.includes(element) ? element : null;
}
/* The number of chalcogen atoms in a line from the free valence of a prefix: 3 of (metilperoxi)sulfanil. */
export function chalcogenRunLength(prefix) {
  if (!chalcogenOfPrefix(prefix)) return 0;
  if (prefix.kind === 'heteroChainyl') {
    const { elements } = heteroChainNamed(prefix.chain),
      end = prefix.prefixes.find(entry => entry.loc === elements.length);
    return elements.length + chalcogenRunLength(end?.prefix);
  }
  const own = /^(?:di|peroxi|hidroperoxi)/.test(prefix.ending ?? prefix.name) ? 2 : 1;
  return own + chalcogenRunLength(prefix.group);
}
export const isNitroGroupPrefix = group => ['nitro', 'nitroso'].some(name => isPrefix(group, name));
export function oxyPrefix(group) {
  if (!group) return null;
  if (group.kind === 'acyl') return acyloxyPrefix(group);
  return OXY_GROUP_KINDS.has(group.kind) ||
    isOxoacylGroup(group) ||
    isNitroGroupPrefix(group) ||
    isCarbonicGroup(group) ||
    // P-63.3.2, P-68.4.2.4: (metilsulfanil)oxi, (metildissulfanil)oxi, not of two oxygen atoms (metilperoxi).
    !['O', null].includes(chalcogenOfPrefix(group)) ||
    ['ciano', 'amino', ...OXALIC_PREFIXES].some(name => isPrefix(group, name))
    ? chalcogenylPrefix(group, 'oxi')
    : null;
}
/* P-65.6.3.2.3: the ester group -CO-O-R as a prefix, from its oxy prefix (methoxy → methoxycarbonyl). */
export const CARBONYL_NAMES = Object.freeze({
  O: 'carbonil',
  S: 'carbonotioil',
  Se: 'carbonoselenoil',
  Te: 'carbonoteluroil'
});
const CHALCOGEN_ENDINGS = Object.freeze([
  ...['sulfanil', 'selanil', 'telanil'],
  ...['peroxi', 'disulfanil', 'diselanil', 'ditelanil']
]);
/* P-65.2.1.6: with =S, =Se or =Te, "carbonotioil"; the group before it may also be -SR, -SH, or -OH
   on a =S carbon ((metilsulfanil)carbonil, sulfanilcarbonil, hidroxicarbonotioil). */
export function oxycarbonylPrefix(oxy, chalcogen = 'O') {
  const bonded =
    oxy?.kind === 'acyloxy' ||
    (oxy?.kind === 'chalcogenyl'
      ? ['oxi', ...CHALCOGEN_ENDINGS].includes(oxy.ending)
      : [...CHALCOGEN_ENDINGS, ...(chalcogen === 'O' ? [] : ['hidroxi', 'hidroperoxi'])].some(name =>
          isPrefix(oxy, name)
        ));
  return bonded ? intern({ kind: 'oxycarbonyl', chalcogen, oxy }) : null;
}
/* Whether a prefix tree has a node of the given kind, at any depth. */
export function containsPrefixKind(node, kind) {
  if (!node || typeof node !== 'object') return false;
  if (Array.isArray(node)) return node.some(item => containsPrefixKind(item, kind));
  if (node.kind === kind) return true;
  return Object.values(node).some(
    value => value && typeof value === 'object' && containsPrefixKind(value, kind)
  );
}
export function isPrefix(prefix, name) {
  return prefix?.kind === 'simple' && prefix.name === name;
}
