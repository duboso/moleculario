import {
  citeLocant,
  IUPAC_COMPLEX_MULTIPLIERS,
  IUPAC_MULTIPLIERS,
  IUPAC_NUMERICAL_DESCRIPTOR,
  IUPAC_STEMS,
  LOCANT_PATTERN,
  parentBase,
  unsaturatedHydrideBase
} from './lexicon.js';
import { heteromonocycleHydrideName } from './heteromonocycles.js';
import { fusedHydrideSpelling } from './fused-rings.js';
import { ringAssemblyName } from './ring-assemblies.js';
import { comparePrefixLocants } from './numbering.js';
import { chainGroupPrefixLocantsImplied, samePrefix } from './locant-omission.js';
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
     alkylidene   {length, attachment}                 ethylidene, propan-2-ylidene (P-29.2)
     ring         {size, aromatic, prefixes}           phenyl, cyclohexyl, 4-chlorophenyl (P-29.2, P-32.1)
     (the ring kinds below and ring take `bond: 2` for a double free valence: cyclohexylidene,
      piperidin-4-ylidene, 9H-fluoren-9-ylidene, P-29.2, P-31.1.4.2.4)
     heteroRing   {hetero, attachment, prefixes}       piridin-2-il, 1H-pirrol-1-il, (5-metilfuran-2-il)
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
                                                       (P-29.3, P-68.1, P-68.2, P-68.3)
     acyl         {name, substituted}                  ethanoyl, benzoyl, methanesulfonyl (P-65.1.7)
     acyloxy      {acyl}                               ethanoyloxy (P-65.6.3.3)
     oxycarbonyl  {oxy}                                methoxycarbonyl, phenoxycarbonyl (P-65.6.3.2.3)
     carbamoyl    {substituents}                       methylcarbamoyl, ethyl(methyl)carbamoyl (P-66.1.1.4.3)
     acylamino    {name, substituted}                  acetamido, propanamido (P-66.1.1.4.4)
     cationyl     {cation, substituted}                azaniumyl, trimethylphosphaniumyl,
                                                       N,N-dimethylmethanaminiumyl (P-73.6)
     hydrazinyl   {unit, bond, prefixes}               hydrazinyl, 2-phenylhydrazin-1-yl,
                                                       (propan-2-ylidene)hydrazinyl, hydrazinylidene,
                                                       phenyldiazenyl (P-68.3.1.2.1, P-68.3.1.3.1);
                                                       unit "hidrazin" or "diazen", bond the order of
                                                       the free valence at nitrogen 1

   `prefixes` are lists of {loc, prefix}. Acyl and acylamino prefixes are still described by the
   name of the acid or amide they come from; they become trees with the description of acids.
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
/* P-16.5.2.1, P-16.5.4: so do the brackets of a spiro name made of component names
   (espiro[ciclo-hexano-1,1′-indeno], 1,1′-espirobi[indeno]): the text without them. */
function withoutSpiroBrackets(text) {
  let result = text;
  for (let at = result.search(/espiro(?:bi)?\[/); at >= 0; at = result.search(/espiro(?:bi)?\[/)) {
    const open = result.indexOf('[', at);
    let depth = 0,
      close = -1;
    for (let k = open; k < result.length && close < 0; k++)
      if ('([{'.includes(result[k])) depth++;
      else if (')]}'.includes(result[k]) && --depth === 0) close = k;
    if (close < 0) break;
    result = result.slice(0, at) + result.slice(open + 1, close) + result.slice(close + 1);
  }
  return result;
}
function enclosureDepth(text) {
  let depth = 0,
    deepest = 0;
  for (const ch of withoutAssemblyNames(withoutSpiroBrackets(String(text))).replace(
    IUPAC_NUMERICAL_DESCRIPTOR,
    ''
  )) {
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
function citeInComposite(prefix) {
  return prefix.compound || /\d/.test(prefix.text) ? enclose(prefix.text) : prefix.text;
}
/* P-16.3.6(a,b): mononuclear groups that also form chains (–S–S–, –O–O–…) take bis, tris…,
   since di/tri would name the polynuclear group (bis(sulfanyl), not disulfanyl). */
const IUPAC_MONONUCLEAR_CHAIN_PREFIXES = new Set([
  'sulfanil',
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
  return prefix.compound || IUPAC_MONONUCLEAR_CHAIN_PREFIXES.has(prefix.text) || prefix.text.startsWith('di');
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
   di(propan-2-ila) (P-65.6.3.2.1, P-16.3). */
export function citeOrganylGroup(prefix, locants, citeLocants = true) {
  const word = prefix.text + 'a',
    count = locants.length;
  let body;
  if (count === 1) body = word;
  else if (multiplicationNeedsComplexPrefix(prefix))
    body = IUPAC_COMPLEX_MULTIPLIERS[count] && IUPAC_COMPLEX_MULTIPLIERS[count] + enclose(word);
  else
    body =
      IUPAC_MULTIPLIERS[count] &&
      IUPAC_MULTIPLIERS[count] + (multipliedSimplePrefixNeedsEnclosure(prefix.text) ? enclose(word) : word);
  if (!body) return null;
  return (citeLocants ? locants.map(citeLocant).join(',') + '-' : '') + body;
}
/* P-16.5.1.3: without locants, prefixes after the first cited one are enclosed even when simple;
   a multiplying prefix stays outside (dichloro(fluoro)methyl, ethyldi(methyl)phosphane). */
export function citeUnlocatedLaterPrefix(prefix, count) {
  if (multiplicationNeedsComplexPrefix(prefix)) return multipliedPrefix(prefix, count);
  const basic = count > 1 ? IUPAC_MULTIPLIERS[count] : '';
  return basic === undefined ? null : basic + enclose(prefix.text);
}

/* ---------------------------------------------------------------- alphanumerical order (P-14.5) */

/* P-14.5.2: a prefix is alphabetized under its complete name, locants and enclosing marks aside. */
/* P-93.5: descriptors are cited before the prefix they belong to, in parentheses with locants:
   (1S)-1-chloroethyl, (1E)-prop-1-en-1-yl. */
function citeStereodescriptors(stereo) {
  return stereo.length ? '(' + stereo.map(({ loc, kind }) => citeLocant(loc) + kind).join(',') + ')-' : '';
}
/* Stereodescriptors do not take part in the alphanumerical order (P-14.5). */
const STEREODESCRIPTOR_LIST = new RegExp(
  `\\(${LOCANT_PATTERN}′*[RSEZrsez](?:,${LOCANT_PATTERN}′*[RSEZrsez])*\\)-`,
  'g'
);
export function prefixAlphaKey(name) {
  return (
    String(name)
      .replace(STEREODESCRIPTOR_LIST, '')
      // Italic element locants (N,N-dimetil…, N′-, O-) are locants, not letters (P-14.5.2).
      .replace(/(?<![A-Za-z])(?:N|O|S|P|As|Se|Te)[′\d⁰¹²³⁴⁵⁶⁷⁸⁹]*(?=[,:-])/g, '')
      .normalize('NFD')
      .replace(/[̀-ͯ]/g, '')
      .toLowerCase()
      .replace(/^\(?\d+(?:,\d+)*-/, '')
      .replace(/[()[\]{}]/g, '')
      .replace(/[\d⁰¹²³⁴⁵⁶⁷⁸⁹\s,:′-]/g, '')
  );
}
/* Compares two prefix spellings: letters first, then the locants inside them (P-14.5.4). */
export function comparePrefixNames(a, b) {
  const byLetters = prefixAlphaKey(a).localeCompare(prefixAlphaKey(b), 'pt');
  if (byLetters) return byLetters;
  const aLocants = (String(a).match(/\d+/g) || []).map(Number),
    bLocants = (String(b).match(/\d+/g) || []).map(Number);
  for (let i = 0; i < Math.max(aLocants.length, bLocants.length); i++) {
    const difference = (aLocants[i] ?? Infinity) - (bLocants[i] ?? Infinity);
    if (difference) return difference;
  }
  return String(a).localeCompare(String(b), 'pt');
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
export function alkylPrefixName(length, attachment, doubles = [], triples = [], substituted = false) {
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
export function alkylidenePrefixName(length, attachment) {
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
    group.length <= IUPAC_CONTRACTED_ALKOXY_MAX_LENGTH
  );
}
function isPhenoxy(node) {
  return node.ending === 'oxi' && node.group.kind === 'ring' && node.group.aromatic && node.group.size === 6;
}
/* Prefixes on a one-carbon group carry no locants (P-14.3.4). */
function citeOwnPrefixes(prefixes, length) {
  return prefixes.length ? citePrefixGroups(groupPrefixLocants(prefixes), length === 1) : '';
}
const IUPAC_RING_PREFIX_ENDINGS = Object.freeze({ aromatic6: 'fenil' });
/* The ending of a ring group named from its hydride: "-il", or "-ilideno" for a double free
   valence (P-29.2: piperidin-4-ilideno). */
const freeValenceEnding = node => (node.bond === 2 ? '-ilideno' : '-il');
function ringPrefixBase(size, aromatic) {
  if (aromatic) return size === 6 ? IUPAC_RING_PREFIX_ENDINGS.aromatic6 : null;
  return IUPAC_STEMS[size] && size >= 3 ? 'ciclo' + IUPAC_STEMS[size] + 'il' : null;
}
const SPELL = {
  simple: node => node.name,
  alkyl: node => {
    // P-14.3.4: no locants on a one-carbon group, nor where the substitution implies them
    // (pentafluoroetil, cloroetinil, tricloroetenil; locant-omission.js); a substituted ethenyl
    // or ethynyl group then needs no free-valence locant either (P-14.3.4.4).
    const ownUnlocated =
        node.length === 1 || (node.prefixes.length > 0 && chainGroupPrefixLocantsImplied(node, samePrefix)),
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
    return base && own !== null ? citeStereodescriptors(node.stereo) + own + base : null;
  },
  alkylidene: node => alkylidenePrefixName(node.length, node.attachment),
  ring: node => {
    const base = ringPrefixBase(node.size, node.aromatic),
      own = base && citeOwnPrefixes(node.prefixes, node.size);
    if (!base || own === null || (node.aromatic && node.bond === 2)) return null;
    return citeStereodescriptors(node.stereo) + own + base + (node.bond === 2 ? 'ideno' : '');
  },
  // P-29.3, P-32.2.1: the name of the heteromonocycle without its final vowel, the locant of the
  // free valence, "il": piridin-2-il, furan-2-il, 1H-pirrol-1-il, (5-metilfuran-2-il).
  heteroRing: node => {
    const name = heteromonocycleHydrideName(
        node.hetero.elements,
        node.hetero.elements.map((_, k) => node.hetero.indicated.includes(k + 1)),
        node.hetero.mancude
      ),
      own = name && citeOwnPrefixes(node.prefixes, node.hetero.elements.length);
    if (!name || own === null) return null;
    return (
      citeStereodescriptors(node.stereo) +
      own +
      (own && /^\d/.test(name.base) ? '-' : '') +
      name.base +
      '-' +
      citeLocant(node.attachment) +
      freeValenceEnding(node)
    );
  },
  // P-29.3, P-25: the name of the fused system (hydro prefixes, indicated hydrogen) without its
  // final vowel, the locant of the free valence with its added hydrogen, "il": naftalen-2-il,
  // 1H-indol-3-il, naftalen-4a(2H)-il (P-58.2.2).
  fusedRing: node => {
    const name = fusedHydrideSpelling(node.fused),
      own = name && citeOwnPrefixes(node.prefixes, 0);
    if (!name || own === null) return null;
    const added = node.fused.added.length
      ? '(' + node.fused.added.map(loc => citeLocant(loc) + 'H').join(',') + ')'
      : '';
    return (
      citeStereodescriptors(node.stereo) +
      own +
      (own && /^\d/.test(name.base) ? '-' : '') +
      name.base +
      (name.closing ?? '') +
      '-' +
      citeLocant(node.attachment) +
      added +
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
      (own && /^\d/.test(name) ? '-' : '') +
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
      (own && /^\d/.test(name.base) ? '-' : '') +
      name.base +
      name.closing +
      '-' +
      citeLocant(node.attachment) +
      '-il'
    );
  },
  chalcogenyl: node => {
    // P-63.2.2.2: phenoxy is contracted like the short alkoxy groups (4-chlorophenoxy).
    if (isPhenoxy(node)) {
      const own = citeOwnPrefixes(node.group.prefixes, node.group.size);
      return own === null ? null : own + 'fenoxi';
    }
    if (!isContractedAlkoxy(node)) return citeInComposite(node.group) + node.ending;
    const own = citeOwnPrefixes(node.group.prefixes, node.group.length);
    return own === null
      ? null
      : citeStereodescriptors(node.group.stereo) + own + IUPAC_STEMS[node.group.length] + 'oxi';
  },
  amino: node => {
    const own = citePrefixGroups(
      groupPrefixLocants(node.substituents.map(prefix => ({ prefix, loc: 'N' }))),
      true
    );
    return own === null ? null : own + 'amino';
  },
  carbamoyl: node => {
    const own = citePrefixGroups(
      groupPrefixLocants(node.substituents.map(prefix => ({ prefix, loc: 'N' }))),
      true
    );
    return own === null ? null : own + 'carbamoil';
  },
  acyl: node => node.name,
  acyloxy: node => citeInComposite(node.acyl) + 'oxi',
  // P-65.6.3.2.3: an ester group -CO-OR whose carbon is not in a chain, "<R-oxy>carbonyl".
  oxycarbonyl: node => citeInComposite(node.oxy) + 'carbonil',
  acylamino: node => node.name,
  // P-73.6 (1): the cation name with "il" added, "-io" becoming "-iumil" (azânio → azaniumil).
  cationyl: node => node.cation.slice(0, -'io'.length) + 'iumil',
  // P-68.3.1.2.1, P-29.2: the free valence takes locant 1 (2-fenilhidrazin-1-il); the locants are
  // left out when the prefixes can be on no other nitrogen (P-14.3.4: hidrazinil,
  // (propan-2-ilideno)hidrazinil, fenil-hidrazinilideno, fenildiazenil).
  mononuclearyl: node => {
    if (!node.substituents.length) return MONONUCLEARYL_STEMS[node.element];
    const own = citePrefixGroups(
      groupPrefixLocants(node.substituents.map(prefix => ({ prefix, loc: 1 }))),
      true
    );
    return own === null ? null : own + MONONUCLEARYL_STEMS[node.element];
  },
  hydrazinyl: node => {
    const ending = node.bond === 2 ? 'ilideno' : 'il';
    if (!node.prefixes.length) return node.unit + ending;
    const implied = hydrazinylLocantsImplied(node),
      own = citePrefixGroups(groupPrefixLocants(node.prefixes), implied);
    return own === null ? null : own + node.unit + (implied ? '' : '-1-') + ending;
  }
};
/* The bonds a prefix makes to the atom that bears it: two for an "-ilideno" group. */
const prefixBondOrder = prefix => (prefix.kind === 'alkylidene' || prefix.bond === 2 ? 2 : 1);
/* The ways of placing prefixes on two atoms with `room` bonds left on each: lists of locants (1 or
   2), one per prefix; an "-ilideno" prefix takes two bonds. */
export function twoAtomPlacements(room, prefixes) {
  const placements = [];
  const place = (k, used, at) => {
    if (k === prefixes.length) {
      placements.push(at);
      return;
    }
    const order = prefixBondOrder(prefixes[k]);
    for (const loc of [1, 2])
      if (used[loc - 1] + order <= room[loc - 1]) {
        used[loc - 1] += order;
        place(k + 1, used, [...at, loc]);
        used[loc - 1] -= order;
      }
  };
  place(0, [0, 0], []);
  return placements;
}
/* P-14.3.4.4: whether the prefixes on two atoms make one isomer only, wherever they are placed
   (`symmetric`: the two atoms are equivalent, as in hydrazine, so that a placement and its mirror
   image are the same compound). */
export function twoAtomLocantsImplied(room, prefixes, symmetric) {
  const key = at =>
    at
      .map((loc, k) => loc + ':' + prefixes[k].text)
      .sort()
      .join('|');
  const isomers = new Set(
    twoAtomPlacements(room, prefixes).map(at => {
      const own = key(at);
      if (!symmetric) return own;
      const mirror = key(at.map(loc => 3 - loc));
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
  return twoAtomPlacements(hydrazinylRoom(unit, bond), prefixes);
}
function hydrazinylLocantsImplied(node) {
  return twoAtomLocantsImplied(
    hydrazinylRoom(node.unit, node.bond),
    node.prefixes.map(entry => entry.prefix),
    false
  );
}
/* P-16.9.1: a simple prefix has no substituent prefix of its own; compound prefixes do. */
/* Simple prefixes made of a parent hydride and an acyl ending are cited like compound ones
   (P-16.5.1.2: 2-(hidrazinacarbonil)…, bis(hidrazinacarbonil)). */
const COMPOUND_SIMPLE_PREFIXES = new Set(['hidrazinacarbonil']);
const COMPOUND = {
  simple: node => COMPOUND_SIMPLE_PREFIXES.has(node.name),
  alkyl: node => node.prefixes.length > 0 || node.stereo.length > 0,
  alkylidene: () => false,
  ring: node => node.prefixes.length > 0 || node.stereo.length > 0,
  heteroRing: node => node.prefixes.length > 0 || node.stereo.length > 0,
  fusedRing: node => node.prefixes.length > 0 || node.stereo.length > 0,
  ringSystem: node => node.prefixes.length > 0 || node.stereo.length > 0,
  ringAssembly: () => true,
  chalcogenyl: node =>
    isPhenoxy(node)
      ? node.group.prefixes.length > 0
      : !(isContractedAlkoxy(node) && node.group.prefixes.length === 0 && node.group.stereo.length === 0),
  amino: () => true,
  acyl: node => node.substituted,
  acyloxy: () => true,
  oxycarbonyl: () => true,
  carbamoyl: () => true,
  acylamino: node => node.substituted,
  cationyl: node => node.substituted,
  hydrazinyl: node => node.prefixes.length > 0,
  mononuclearyl: node => node.substituents.length > 0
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
  const text = SPELL[node.kind](node);
  if (!text) return null;
  const prefix = Object.freeze({ ...node, text, compound: COMPOUND[node.kind](node) });
  internedPrefixes.set(key, prefix);
  prefixIdentity.set(prefix, internedPrefixes.size);
  return prefix;
}
const located = prefixes => Object.freeze(prefixes.map(({ loc, prefix }) => Object.freeze({ loc, prefix })));
/* P-93.5: the stereodescriptors of a prefix, [{loc, kind}] in locant order. */
const stereodescriptors = stereo =>
  Object.freeze(
    stereo
      .map(({ loc, kind }) => Object.freeze({ loc, kind }))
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
/* The same prefix with stereodescriptors (P-93.5). They belong to an alkyl chain or a ring group
   ([(2S)-1-methylpyrrolidin-2-yl]); one cited before a contracted alkoxy prefix
   ((1S)-1-chloroethoxy) belongs to its alkyl group. */
export function withStereodescriptors(prefix, stereo) {
  if (!stereo.length) return prefix;
  if (prefix?.kind === 'chalcogenyl' && isContractedAlkoxy(prefix))
    return chalcogenylPrefix(withStereodescriptors(prefix.group, stereo), prefix.ending);
  if (!prefix?.stereo || prefix.stereo.length) return null;
  // The node without the fields that intern() derives from it.
  const node = { ...prefix, stereo: stereodescriptors(stereo) };
  delete node.text;
  delete node.compound;
  return intern(node);
}
export function alkylidenePrefix(length, attachment) {
  return intern({ kind: 'alkylidene', length, attachment });
}
export function ringPrefix(size, aromatic, prefixes = []) {
  return intern({ kind: 'ring', size, aromatic, prefixes: located(prefixes), stereo: NO_STEREO });
}
/* hetero: {elements (by locant), indicated (locants), mancude}. */
export function heteroRingPrefix(hetero, attachment, prefixes = []) {
  return intern({ kind: 'heteroRing', hetero, attachment, prefixes: located(prefixes), stereo: NO_STEREO });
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
  new Set(['ring', 'heteroRing', 'fusedRing', 'ringSystem', 'ringAssembly'])
);
/* fused: {name, indicated, hydro, added (locants), saturated}. */
export function fusedRingPrefix({ name, indicated, hydro, added, saturated }, attachment, prefixes = []) {
  const fused = { name, indicated, hydro, added, saturated: Boolean(saturated) };
  return intern({ kind: 'fusedRing', fused, attachment, prefixes: located(prefixes), stereo: NO_STEREO });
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
/* ending: oxi, sulfanil, sulfinil, sulfonil, peroxi, azanililideno. */
export function chalcogenylPrefix(group, ending) {
  return group ? intern({ kind: 'chalcogenyl', group, ending }) : null;
}
/* P-29.3, P-68.1.2, P-68.2.2, P-68.3.2: the substituent groups of the mononuclear hydrides of
   boron, silicon and phosphorus (boranil, silil, fosfanil), with the groups on that atom
   (trimetilsilil, dimetilfosfanil); `room` bonds are left on the atom besides the free valence. */
export const MONONUCLEARYL_STEMS = Object.freeze({ B: 'boranil', Si: 'silil', P: 'fosfanil' });
const MONONUCLEARYL_ROOM = Object.freeze({ B: 2, Si: 3, P: 2 });
export function mononuclearylPrefix(element, substituents = []) {
  if (!MONONUCLEARYL_STEMS[element] || substituents.some(prefix => !prefix)) return null;
  if (substituents.reduce((sum, prefix) => sum + prefixBondOrder(prefix), 0) > MONONUCLEARYL_ROOM[element])
    return null;
  return intern({
    kind: 'mononuclearyl',
    element,
    substituents: Object.freeze(substituents.slice().sort(comparePrefixes))
  });
}
export function aminoPrefix(substituents) {
  if (!substituents.length) return simplePrefix('amino');
  return substituents.length <= 2 && substituents.every(Boolean)
    ? intern({ kind: 'amino', substituents: Object.freeze(substituents.slice().sort(comparePrefixes)) })
    : null;
}
/* P-66.1.1.4.3: -CO-NH2 is carbamoyl; the substituents of its nitrogen are cited before it. */
export function carbamoylPrefix(substituents) {
  if (!substituents.length) return simplePrefix('carbamoil');
  return substituents.length <= 2 && substituents.every(Boolean)
    ? intern({ kind: 'carbamoyl', substituents: Object.freeze(substituents.slice().sort(comparePrefixes)) })
    : null;
}
export function acylPrefix(name, substituted) {
  return name ? intern({ kind: 'acyl', name, substituted }) : null;
}
export function acyloxyPrefix(acyl) {
  return acyl ? intern({ kind: 'acyloxy', acyl }) : null;
}
export function acylaminoPrefix(name, substituted) {
  return name ? intern({ kind: 'acylamino', name, substituted }) : null;
}
/* P-73.6: a cationic substituent group named from its cation (internal name, ending "-io") with
   the free valence at the cationic center; `substituted` when the cation has substituents. */
export function cationylPrefix(cation, substituted) {
  return cation ? intern({ kind: 'cationyl', cation, substituted }) : null;
}
/* "<group>oxy": acyloxy for an acyl group; alkoxy, aryloxy or heterocyclyloxy for a carbon group
   (P-63.2.2, P-65.6.3.3). */
const OXY_GROUP_KINDS = new Set(['alkyl', 'mononuclearyl', ...RING_PREFIX_KINDS]);
export function oxyPrefix(group) {
  if (!group) return null;
  if (group.kind === 'acyl') return acyloxyPrefix(group);
  return OXY_GROUP_KINDS.has(group.kind) ? chalcogenylPrefix(group, 'oxi') : null;
}
/* P-65.6.3.2.3: the ester group -CO-O-R as a prefix, from its oxy prefix (methoxy → methoxycarbonyl). */
export function oxycarbonylPrefix(oxy) {
  return oxy?.kind === 'chalcogenyl' && oxy.ending === 'oxi' ? intern({ kind: 'oxycarbonyl', oxy }) : null;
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
