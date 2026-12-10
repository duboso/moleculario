import { IUPAC_COMPLEX_MULTIPLIERS, IUPAC_MULTIPLIERS, IUPAC_STEMS } from './lexicon.js';
import { comparePrefixLocants } from './numbering.js';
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
     alkyl        {length, attachment, prefixes}       methyl, propan-2-yl, 2-chloroethyl (P-29.2)
     alkylidene   {length, attachment}                 ethylidene, propan-2-ylidene (P-29.2)
     ring         {size, aromatic, prefixes}           phenyl, cyclohexyl, 4-chlorophenyl (P-29.2, P-32.1)
     chalcogenyl  {group, ending}                      ethoxy, (propan-2-yl)oxy, methylsulfanyl,
                                                       ethylperoxy, methylazanylylidene (P-63.2.2, P-68)
     amino        {substituents}                       dimethylamino, ethyl(methyl)amino (P-62.2.1.1.1)
     acyl         {name, substituted}                  ethanoyl, benzoyl, methanesulfonyl (P-65.1.7)
     acyloxy      {acyl}                               ethanoyloxy (P-65.6.3.3)
     acylamino    {name, substituted}                  acetamido, propanamido (P-66.1.1.4.4)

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
function enclosureDepth(text) {
  let depth = 0,
    deepest = 0;
  for (const ch of String(text)) {
    if ('([{'.includes(ch)) deepest = Math.max(deepest, ++depth);
    else if (')]}'.includes(ch)) depth--;
  }
  return deepest;
}
function enclose(text) {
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
  return (omitLocants || !locants.length ? '' : locants.join(',') + '-') + body;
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
export function prefixAlphaKey(name) {
  return String(name)
    .normalize('NFD')
    .replace(/[̀-ͯ]/g, '')
    .toLowerCase()
    .replace(/^\(?\d+(?:,\d+)*-/, '')
    .replace(/[()[\]{}]/g, '')
    .replace(/[\d\s-]/g, '');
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
   suffix follows the alkane name with its locant (propan-2-yl). */
export function alkylPrefixName(length, attachment) {
  const stem = IUPAC_STEMS[length];
  if (!stem || !Number.isInteger(attachment) || attachment < 1 || attachment > length) return null;
  return attachment === 1 ? stem + 'il' : stem + 'an-' + attachment + '-il';
}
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
    group.length <= IUPAC_CONTRACTED_ALKOXY_MAX_LENGTH
  );
}
/* Prefixes on a one-carbon group carry no locants (P-14.3.4). */
function citeOwnPrefixes(prefixes, length) {
  return prefixes.length ? citePrefixGroups(groupPrefixLocants(prefixes), length === 1) : '';
}
const IUPAC_RING_PREFIX_ENDINGS = Object.freeze({ aromatic6: 'fenil' });
function ringPrefixBase(size, aromatic) {
  if (aromatic) return size === 6 ? IUPAC_RING_PREFIX_ENDINGS.aromatic6 : null;
  return IUPAC_STEMS[size] && size >= 3 ? 'ciclo' + IUPAC_STEMS[size] + 'il' : null;
}
const SPELL = {
  simple: node => node.name,
  alkyl: node => {
    const base = alkylPrefixName(node.length, node.attachment),
      own = base && citeOwnPrefixes(node.prefixes, node.length);
    return base && own !== null ? own + base : null;
  },
  alkylidene: node => alkylidenePrefixName(node.length, node.attachment),
  ring: node => {
    const base = ringPrefixBase(node.size, node.aromatic),
      own = base && citeOwnPrefixes(node.prefixes, node.size);
    return base && own !== null ? own + base : null;
  },
  chalcogenyl: node => {
    if (!isContractedAlkoxy(node)) return citeInComposite(node.group) + node.ending;
    const own = citeOwnPrefixes(node.group.prefixes, node.group.length);
    return own === null ? null : own + IUPAC_STEMS[node.group.length] + 'oxi';
  },
  amino: node => {
    const own = citePrefixGroups(
      groupPrefixLocants(node.substituents.map(prefix => ({ prefix, loc: 'N' }))),
      true
    );
    return own === null ? null : own + 'amino';
  },
  acyl: node => node.name,
  acyloxy: node => node.acyl.text + 'oxi',
  acylamino: node => node.name
};
/* P-16.9.1: a simple prefix has no substituent prefix of its own; compound prefixes do. */
const COMPOUND = {
  simple: () => false,
  alkyl: node => node.prefixes.length > 0,
  alkylidene: () => false,
  ring: node => node.prefixes.length > 0,
  chalcogenyl: node => !(isContractedAlkoxy(node) && node.group.prefixes.length === 0),
  amino: () => true,
  acyl: node => node.substituted,
  acyloxy: () => true,
  acylamino: node => node.substituted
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

export function simplePrefix(name) {
  return intern({ kind: 'simple', name });
}
export function alkylPrefix(length, attachment, prefixes = []) {
  return intern({ kind: 'alkyl', length, attachment, prefixes: located(prefixes) });
}
export function alkylidenePrefix(length, attachment) {
  return intern({ kind: 'alkylidene', length, attachment });
}
export function ringPrefix(size, aromatic, prefixes = []) {
  return intern({ kind: 'ring', size, aromatic, prefixes: located(prefixes) });
}
/* ending: oxi, sulfanil, sulfinil, sulfonil, peroxi, azanililideno. */
export function chalcogenylPrefix(group, ending) {
  return group ? intern({ kind: 'chalcogenyl', group, ending }) : null;
}
export function aminoPrefix(substituents) {
  if (!substituents.length) return simplePrefix('amino');
  return substituents.length <= 2 && substituents.every(Boolean)
    ? intern({ kind: 'amino', substituents: Object.freeze(substituents.slice().sort(comparePrefixes)) })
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
/* "<group>oxy": acyloxy for an acyl group, alkoxy for an alkyl group (P-63.2.2, P-65.6.3.3). */
export function oxyPrefix(group) {
  if (!group) return null;
  if (group.kind === 'acyl') return acyloxyPrefix(group);
  return group.kind === 'alkyl' ? chalcogenylPrefix(group, 'oxi') : null;
}
export function isPrefix(prefix, name) {
  return prefix?.kind === 'simple' && prefix.name === name;
}
