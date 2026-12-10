import { norm } from '../constants.js';
import { IUPAC_BASE_PREFIX_SPELLINGS, IUPAC_BASE_SIMPLE_PREFIXES, IUPAC_STEMS } from './lexicon.js';
import {
  IUPAC_CONTRACTED_ALKOXY_MAX_LENGTH,
  acylPrefix,
  acylaminoPrefix,
  acyloxyPrefix,
  alkylPrefix,
  alkylidenePrefix,
  aminoPrefix,
  chalcogenylPrefix,
  comparePrefixNames,
  ringPrefix,
  simplePrefix
} from './name-tree.js';
import { parseIUPACName, parsePrefixNames } from './parser.js';
/* Spellings of substituent prefixes accepted on input, mapped to their internal names, and the
   simple prefixes (P-16.9.1). They start from the lexicon's base tables and are completed with the
   generated prefixes by registerGeneratedPrefixes, at the end of this module. */
export const IUPAC_PREFIXES = { ...IUPAC_BASE_PREFIX_SPELLINGS };
/* Spellings of the simple prefixes, read on input as prefixes with no substituent of their own. */
const IUPAC_SIMPLE_PREFIX_NAMES = new Set(IUPAC_BASE_SIMPLE_PREFIXES);
/* Brackets that hold only a numerical descriptor (von Baeyer, spiro: [2.2.1], [3.3.1.1^{3,7}])
   are part of the parent name (P-23.2.2, P-24.2.1), not enclosing marks. */
const IUPAC_NUMERICAL_DESCRIPTOR = /\[[\d.,^{}]+\]/g;
export function normalizeEnclosingMarks(text) {
  const descriptors = [];
  const masked = String(text).replace(
    IUPAC_NUMERICAL_DESCRIPTOR,
    descriptor => '\uE000' + (descriptors.push(descriptor) - 1) + '\uE000'
  );
  return masked
    .replace(/[[{]/g, '(')
    .replace(/[\]}]/g, ')')
    .replace(/\uE000(\d+)\uE000/g, (_, index) => descriptors[+index]);
}
function unenclose(text) {
  const t = normalizeEnclosingMarks(text);
  if (t[0] !== '(' || t.at(-1) !== ')') return t;
  let depth = 0;
  for (let i = 0; i < t.length; i++) {
    if (t[i] === '(') depth++;
    else if (t[i] === ')' && !--depth && i < t.length - 1) return t;
  }
  return t.slice(1, -1);
}
function splitEnclosedComponents(text) {
  const t = normalizeEnclosingMarks(text),
    parts = [];
  for (let cursor = 0; cursor < t.length;) {
    if (t[cursor] === '(') {
      let depth = 0,
        end = cursor;
      for (; end < t.length; end++) {
        if (t[end] === '(') depth++;
        else if (t[end] === ')' && !--depth) break;
      }
      if (end >= t.length) return null;
      parts.push(t.slice(cursor + 1, end));
      cursor = end + 1;
    } else {
      const end = t.indexOf('(', cursor) < 0 ? t.length : t.indexOf('(', cursor);
      parts.push(t.slice(cursor, end));
      cursor = end;
    }
  }
  return parts;
}
function parseAlkylComponent(text) {
  const inner = unenclose(text);
  return parseAlkylPrefixName(inner) ? inner : null;
}
export function parseAlkylSuffixedPrefixName(name, ending) {
  const text = normalizeEnclosingMarks(name);
  return text.length > ending.length && text.endsWith(ending)
    ? parseAlkylComponent(text.slice(0, -ending.length))
    : null;
}
export function parseAminoPrefixName(name) {
  const text = normalizeEnclosingMarks(name);
  if (text === 'amino' || !text.endsWith('amino')) return null;
  const body = text.slice(0, -'amino'.length);
  for (const multiplier of ['bis', 'di'])
    if (body.startsWith(multiplier)) {
      const group = parseAlkylComponent(body.slice(multiplier.length));
      if (group) return [group, group];
    }
  const parts = splitEnclosedComponents(body);
  if (parts && parts.length <= 2 && parts.every(part => parseAlkylPrefixName(part)))
    return parts.slice().sort(comparePrefixNames);
  // Unenclosed spellings such as "etilmetilamino" are still read.
  if (!/[()]/.test(body))
    for (let cut = 1; cut < body.length; cut++) {
      const left = body.slice(0, cut),
        right = body.slice(cut);
      if (parseAlkylPrefixName(left) && parseAlkylPrefixName(right))
        return [left, right].sort(comparePrefixNames);
    }
  return null;
}
export function parseAlkoxyPrefixName(name) {
  const text = normalizeEnclosingMarks(name);
  if (!text.endsWith('oxi') || text.endsWith('hidroxi') || text.endsWith('peroxi')) return null;
  const stems = Object.entries(IUPAC_STEMS)
    .map(([length, stem]) => ({ length: +length, stem }))
    .sort((a, b) => b.stem.length - a.stem.length);
  for (const { length, stem } of stems) {
    // Contracted forms; longer chains are also read in this form (pentoxi) though not generated.
    if (!text.endsWith(stem + 'oxi')) continue;
    const rawPrefixes = text.slice(0, -(stem.length + 3)),
      prefixes = rawPrefixes ? parsePrefixNames(rawPrefixes, length === 1) : [];
    if (prefixes && prefixes.every(prefix => prefix.loc <= length))
      return { length, attachment: 1, prefixes };
  }
  const alkyl = parseAlkylComponent(text.slice(0, -3));
  return alkyl ? parseAlkylPrefixName(alkyl) : null;
}
/* Monocyclic carbocyclic substituent prefixes (P-29.2, P-32.1): phenyl, or cycloalkyl with the free
   valence at locant 1, which is not cited; the other positions carry the prefixes. */
export function parseRingPrefixName(name) {
  const text = normalizeEnclosingMarks(name);
  let size = 0,
    aromatic = false,
    raw = null;
  if (text.endsWith('fenil')) {
    size = 6;
    aromatic = true;
    raw = text.slice(0, -'fenil'.length);
  } else
    for (const [length, stem] of Object.entries(IUPAC_STEMS).sort((a, b) => b[1].length - a[1].length)) {
      const ending = 'ciclo' + stem + 'il';
      if (+length < 3 || !text.endsWith(ending)) continue;
      size = +length;
      raw = text.slice(0, -ending.length);
      break;
    }
  if (raw === null) return null;
  const prefixes = raw ? parsePrefixNames(raw, false) : [];
  return prefixes && prefixes.every(prefix => prefix.loc >= 2 && prefix.loc <= size)
    ? { size, aromatic, prefixes }
    : null;
}
function acidNameFromAcylPrefix(acyl) {
  if (acyl.endsWith('carbonil')) return 'ácido ' + acyl.slice(0, -'carbonil'.length) + 'carboxilico';
  if (acyl.endsWith('oil')) return 'ácido ' + acyl.slice(0, -'il'.length) + 'ico';
  return null;
}
/* An acyl prefix read through its acid: the acid graph without the hydroxy oxygen, with the free
   valence on the carbonyl carbon. */
export function parseAcylPrefixName(name) {
  const text = normalizeEnclosingMarks(name),
    acyl = IUPAC_PREFIXES[text] || text;
  const acidName = acidNameFromAcylPrefix(acyl);
  if (!acidName) return null;
  let graph = null;
  try {
    graph = parseIUPACName(acidName);
  } catch (_) {
    return null;
  }
  if (!graph) return null;
  const adj = graph.atoms.map(() => []);
  for (const b of graph.bonds) {
    adj[b.a].push({ i: b.b, o: b.o });
    adj[b.b].push({ i: b.a, o: b.o });
  }
  const hydroxyls = graph.atoms.flatMap((atom, i) =>
    atom.el === 'O' &&
    adj[i].length === 1 &&
    adj[i][0].o === 1 &&
    graph.atoms[adj[i][0].i].el === 'C' &&
    adj[adj[i][0].i].some(e => graph.atoms[e.i].el === 'O' && e.o >= 1.75)
      ? [i]
      : []
  );
  if (hydroxyls.length !== 1) return null;
  const hydroxyl = hydroxyls[0],
    carbonyl = adj[hydroxyl][0].i,
    map = new Map(),
    sub = { atoms: [], bonds: [] };
  graph.atoms.forEach((atom, i) => {
    if (i !== hydroxyl) {
      map.set(i, sub.atoms.length);
      sub.atoms.push(atom);
    }
  });
  for (const b of graph.bonds)
    if (b.a !== hydroxyl && b.b !== hydroxyl) sub.bonds.push({ ...b, a: map.get(b.a), b: map.get(b.b) });
  for (const atom of sub.atoms)
    if (atom.stereo)
      atom.stereo = {
        ...atom.stereo,
        refs: atom.stereo.refs.map(ref => (ref === null ? null : ref === hydroxyl ? null : map.get(ref)))
      };
  return { graph: sub, nitrogen: map.get(carbonyl) };
}
/* "<acyl>oxi" (P-65.6.3.3): the acyl group on an oxygen. */
export function parseAcyloxyPrefixName(name) {
  const text = normalizeEnclosingMarks(name);
  if (!text.endsWith('oxi')) return null;
  const acyl = parseAcylPrefixName(text.slice(0, -'oxi'.length));
  if (!acyl) return null;
  const oxygen = acyl.graph.atoms.length;
  return {
    graph: {
      atoms: [...acyl.graph.atoms, { el: 'O', q: 0, x: 0, y: 0 }],
      bonds: [...acyl.graph.bonds, { a: acyl.nitrogen, b: oxygen, o: 1 }]
    },
    nitrogen: oxygen
  };
}
/* P-66.1.1.4.4: "<amide name minus a>o" (propanamido) read through the amide it comes from. */
export function parseAcylaminoPrefixName(name) {
  const text = normalizeEnclosingMarks(name);
  if (!text.endsWith('amido') || text === 'amido') return null;
  const retained = Object.entries(IUPAC_RETAINED_ACYLAMINO).find(([, prefix]) => prefix === text);
  let graph = null;
  try {
    graph = parseIUPACName(retained ? retained[0] : text.slice(0, -1) + 'a');
  } catch (_) {
    return null;
  }
  if (!graph) return null;
  const adj = graph.atoms.map(() => []);
  for (const b of graph.bonds) {
    adj[b.a].push({ i: b.b, o: b.o });
    adj[b.b].push({ i: b.a, o: b.o });
  }
  const nitrogens = graph.atoms.flatMap((atom, i) =>
    atom.el === 'N' &&
    adj[i].length === 1 &&
    graph.atoms[adj[i][0].i].el === 'C' &&
    adj[adj[i][0].i].some(e => graph.atoms[e.i].el === 'O' && e.o >= 1.75)
      ? [i]
      : []
  );
  return nitrogens.length === 1 ? { graph, nitrogen: nitrogens[0] } : null;
}
/* Returns the internal name of a substituent prefix, simple or compound, or null if it is not one. */
export function recognizedPrefixName(text) {
  const t = normalizeEnclosingMarks(text);
  if (!/[()]/.test(t)) {
    const simple = IUPAC_PREFIXES[t.replace(/[^a-z0-9′]/g, '')];
    if (simple) return simple;
  }
  if (
    parseAlkylPrefixName(t) ||
    parseAlkoxyPrefixName(t) ||
    parseAminoPrefixName(t) ||
    parseRingPrefixName(t) ||
    parseAcylaminoPrefixName(t) ||
    parseAcyloxyPrefixName(t) ||
    parseAcylPrefixName(t) ||
    ['peroxi', 'sulfanil', 'azanililideno'].some(ending => parseAlkylSuffixedPrefixName(t, ending))
  )
    return t;
  return null;
}
const IUPAC_ALKYL_PREFIXES = Object.create(null);
export const IUPAC_SULFUR_ACYL_SUBSTITUENTS = Object.create(null);
export const IUPAC_ALKYLIDENE_PREFIXES = Object.create(null);
function registerPrefixSpelling(spelling, name) {
  IUPAC_PREFIXES[spelling.replace(/[^a-z0-9′]/g, '')] = name;
}
function registerSimplePrefix(name) {
  registerPrefixSpelling(name, name);
  IUPAC_SIMPLE_PREFIX_NAMES.add(name);
}
function registerPrefix(prefix) {
  registerPrefixSpelling(prefix.text, prefix.text);
  if (!prefix.compound) IUPAC_SIMPLE_PREFIX_NAMES.add(prefix.text);
}
/* Completes the prefix tables with the prefixes generated from the stems: alkyl, alkoxy, alkylidene,
   cycloalkyl, acyl, alkanamido and alkyl-chalcogenyl groups (P-29, P-63.2.2, P-65.1.7, P-66.1.1.4.4).
   Runs once when the module loads; the tables are then frozen. */
function registerGeneratedPrefixes() {
  // P-65.1.7.1: benzoyl comes from the retained benzoic acid; acetyl and formyl are accepted on input.
  registerSimplePrefix('benzoil');
  for (const [spelling, name] of [
    ['acetil', 'etanoil'],
    ['acetyl', 'etanoil'],
    ['formil', 'metanoil'],
    ['formyl', 'metanoil'],
    ['benzoyl', 'benzoil']
  ])
    registerPrefixSpelling(spelling, name);
  for (const [lengthText, stem] of Object.entries(IUPAC_STEMS)) {
    const length = +lengthText;
    // P-32.1: unsubstituted cycloalkyl prefixes are simple prefixes.
    if (length >= 3) registerPrefixSpelling('ciclo' + stem + 'il', 'ciclo' + stem + 'il');
    // P-66.1.1.4.4: unsubstituted alkanamido prefixes are simple prefixes.
    if (length >= 3) registerPrefixSpelling(stem + 'anamido', stem + 'anamido');
    // P-65.1.7: unsubstituted acyl prefixes (alkanoyl, cycloalkanecarbonyl) are simple prefixes.
    registerSimplePrefix(stem + 'anoil');
    if (length >= 3) registerSimplePrefix('ciclo' + stem + 'anocarbonil');
    for (let attachment = 1; attachment <= length; attachment++) {
      const alkyl = alkylPrefix(length, attachment);
      IUPAC_ALKYL_PREFIXES[alkyl.text] = { length, attachment };
      registerPrefix(alkyl);
      if (attachment === 1) registerPrefixSpelling(stem + 'an-1-il', alkyl.text);
      const alkoxy = chalcogenylPrefix(alkyl, 'oxi');
      registerPrefix(alkoxy);
      // Uncontracted alkoxy names are also read in contracted form (pentoxy for pentyloxy).
      if (attachment === 1 && length > IUPAC_CONTRACTED_ALKOXY_MAX_LENGTH)
        registerPrefixSpelling(stem + 'oxi', alkoxy.text);
      for (const ending of ['peroxi', 'sulfanil', 'sulfinil', 'sulfonil'])
        registerPrefix(chalcogenylPrefix(alkyl, ending));
      if (attachment === 1) registerPrefix(aminoPrefix([alkyl]));
      // P-65.3.2.3: alkanesulfinyl and alkanesulfonyl acyl groups, from the sulfinic and sulfonic acids.
      if (attachment <= Math.ceil(length / 2))
        for (const [oxoCount, ending] of [
          [1, 'sulfinil'],
          [2, 'sulfonil']
        ]) {
          const sulfurAcyl = stem + 'ano' + (attachment === 1 ? '' : '-' + attachment) + ending;
          registerPrefixSpelling(sulfurAcyl, sulfurAcyl);
          IUPAC_SULFUR_ACYL_SUBSTITUENTS[sulfurAcyl] = { length, attachment, oxoCount };
        }
    }
  }
  for (const [lengthText] of Object.entries(IUPAC_STEMS)) {
    const length = +lengthText;
    for (let attachment = 1; attachment <= length; attachment++) {
      const preferredAttachment = Math.min(attachment, length + 1 - attachment),
        alkylidene = alkylidenePrefix(length, preferredAttachment);
      IUPAC_ALKYLIDENE_PREFIXES[alkylidene.text] = { length, attachment: preferredAttachment };
      registerPrefix(alkylidene);
      if (length === 1) registerPrefixSpelling('metanilideno', alkylidene.text);
    }
  }
}
registerGeneratedPrefixes();
for (const table of [
  IUPAC_PREFIXES,
  IUPAC_ALKYL_PREFIXES,
  IUPAC_SULFUR_ACYL_SUBSTITUENTS,
  IUPAC_ALKYLIDENE_PREFIXES
])
  Object.freeze(table);
export function parseAlkylPrefixName(name) {
  if (typeof name !== 'string' || !name) return null;
  const canonical = normalizeEnclosingMarks(norm(name).replace(/\s+/g, ''));
  const direct = IUPAC_ALKYL_PREFIXES[canonical];
  if (direct) return { length: direct.length, attachment: direct.attachment, prefixes: [] };
  const roots = Object.entries(IUPAC_STEMS)
    .map(([length, stem]) => ({ length: +length, stem }))
    .sort((a, b) => b.stem.length - a.stem.length || b.length - a.length);
  for (const { length, stem } of roots) {
    let rawPrefixes = '',
      attachment = 1,
      matched = false;
    const explicitSuffix = new RegExp(stem + 'an-(\\d+)-il$').exec(canonical);
    if (explicitSuffix) {
      rawPrefixes = canonical.slice(0, explicitSuffix.index);
      attachment = +explicitSuffix[1];
      matched = true;
    } else if (canonical.endsWith(stem + 'il')) {
      rawPrefixes = canonical.slice(0, -(stem.length + 2));
      matched = true;
    }
    if (!matched || attachment < 1 || attachment > length) continue;
    const prefixes = rawPrefixes ? parsePrefixNames(rawPrefixes, length === 1) : [];
    if (!prefixes || prefixes.some(prefix => prefix.loc > length)) continue;
    // P-29.2: the alkyl chain takes in every contiguous carbon from the free valence, so a
    // one-carbon group never carries an alkyl prefix ("ethylmethyl" is not a substituent name).
    if (length === 1 && prefixes.some(entry => entry.prefix.kind === 'alkyl')) continue;
    return { length, attachment, prefixes };
  }
  return null;
}
/* P-65.1.7: the acyl prefix of an acid, from the acid name: -oic acid → -oyl,
   -carboxylic acid → -carbonyl. It is simple when the acid is unsubstituted. */
export function acylPrefixFromAcidName(acidName) {
  if (!acidName?.startsWith('ácido ')) return null;
  const body = acidName.slice('ácido '.length);
  let name = null;
  if (body.endsWith('carboxilico')) name = body.slice(0, -'carboxilico'.length) + 'carbonil';
  else if (body.endsWith('oico') && !body.endsWith('peroxoico') && !/dioico$/.test(body))
    name = body.slice(0, -'ico'.length) + 'il';
  return name && acylPrefix(name, !IUPAC_SIMPLE_PREFIX_NAMES.has(name));
}
/* The acyl prefix of a sulfinic or sulfonic acid (alkanesulfonyl), from the acid's name. */
export function sulfurAcylPrefixFromAcidName(acidName, oxoCount) {
  if (!acidName?.startsWith('ácido ')) return null;
  const suffix = oxoCount === 1 ? 'sulfinico' : 'sulfonico',
    ending = oxoCount === 1 ? 'sulfinil' : 'sulfonil',
    body = acidName.slice('ácido '.length);
  if (!body.endsWith(suffix)) return null;
  const name = (body.slice(0, -suffix.length) + ending).replace(/-1-(sulfinil|sulfonil)$/, '$1');
  return IUPAC_SULFUR_ACYL_SUBSTITUENTS[name] ? acylPrefix(name, true) : null;
}
/* P-66.1.1.4.4: the acylamido prefix of an amide: -amide → -amido (propanamido); acetamido is
   retained. It is simple when the amide is unsubstituted (no locant or enclosing mark). */
export function acylaminoPrefixFromAmideName(amideName) {
  if (!amideName?.endsWith('amida')) return null;
  const name = IUPAC_RETAINED_ACYLAMINO[amideName] || amideName.slice(0, -1) + 'o';
  return acylaminoPrefix(name, !/^[a-z]+amido$/.test(name));
}
/* The acylamido prefix of an acyl prefix, through its amide (-oyl → -amide, -carbonyl → -carboxamide). */
export function acylaminoPrefixFromAcyl(acyl) {
  if (acyl?.kind !== 'acyl') return null;
  const { name } = acyl;
  return acylaminoPrefixFromAmideName(
    name.endsWith('carbonil')
      ? name.slice(0, -'carbonil'.length) + 'carboxamida'
      : name.endsWith('oil')
        ? name.slice(0, -'oil'.length) + 'amida'
        : null
  );
}
/* P-66.1.1.4.4: retained acylamino prefix. */
export const IUPAC_RETAINED_ACYLAMINO = Object.freeze({ etanamida: 'acetamido' });

/* The atoms each simple prefix stands for, attached at the parent atom, in the format of
   IUPAC_SUFFIX_STRUCTURES ([element, attached to, bond order, charge]). */
export const IUPAC_SIMPLE_PREFIX_STRUCTURES = Object.freeze({
  fluoro: [['F', -1, 1]],
  cloro: [['Cl', -1, 1]],
  bromo: [['Br', -1, 1]],
  iodo: [['I', -1, 1]],
  hidroxi: [['O', -1, 1]],
  oxo: [['O', -1, 2]],
  hidroperoxi: [
    ['O', -1, 1],
    ['O', 0, 1]
  ],
  amino: [['N', -1, 1]],
  imino: [['N', -1, 2]],
  ciano: [
    ['C', -1, 1],
    ['N', 0, 3]
  ],
  nitro: [
    ['N', -1, 1, 1],
    ['O', 0, 2],
    ['O', 0, 1, -1]
  ],
  sulfanil: [['S', -1, 1]],
  sulfo: [
    ['S', -1, 1],
    ['O', 0, 2],
    ['O', 0, 2],
    ['O', 0, 1]
  ],
  sulfino: [
    ['S', -1, 1],
    ['O', 0, 2],
    ['O', 0, 1]
  ],
  sulfamoil: [
    ['S', -1, 1],
    ['N', 0, 1],
    ['O', 0, 2],
    ['O', 0, 2]
  ],
  fosfono: [
    ['P', -1, 1],
    ['O', 0, 2],
    ['O', 0, 1],
    ['O', 0, 1]
  ],
  carbonoperoxoil: [
    ['C', -1, 1],
    ['O', 0, 2],
    ['O', 0, 1],
    ['O', 2, 1]
  ]
});
/* The linking atoms of a chalcogenyl prefix (P-63.2.2, P-63.4.2.2, P-63.6, P-68.3): the group is
   attached to the entry `groupAt`; the bond from the parent has order `order`. */
export const IUPAC_CHALCOGENYL_LINKS = Object.freeze({
  oxi: { atoms: [['O', -1, 1]], groupAt: 0 },
  peroxi: {
    atoms: [
      ['O', -1, 1],
      ['O', 0, 1]
    ],
    groupAt: 1
  },
  sulfanil: { atoms: [['S', -1, 1]], groupAt: 0 },
  sulfinil: {
    atoms: [
      ['S', -1, 1],
      ['O', 0, 2]
    ],
    groupAt: 0
  },
  sulfonil: {
    atoms: [
      ['S', -1, 1],
      ['O', 0, 2],
      ['O', 0, 2]
    ],
    groupAt: 0
  },
  azanililideno: { atoms: [['N', -1, 2]], groupAt: 0 }
});
function acylPrefixNamed(name) {
  return acylPrefix(name, !IUPAC_SIMPLE_PREFIX_NAMES.has(name));
}
function alkylTree(parsed) {
  return alkylPrefix(parsed.length, parsed.attachment, parsed.prefixes);
}
/* Reads a substituent prefix, given by its internal spelling (see recognizedPrefixName), as a
   prefix tree (name-tree.js); null if it is not a prefix this grammar knows. */
export function readPrefixTree(name) {
  const text = normalizeEnclosingMarks(name);
  if (IUPAC_SIMPLE_PREFIX_STRUCTURES[text]) return simplePrefix(text);
  const ring = parseRingPrefixName(text);
  if (ring) return ringPrefix(ring.size, ring.aromatic, ring.prefixes);
  if (parseAcylaminoPrefixName(text)) return acylaminoPrefix(text, !/^[a-z]+amido$/.test(text));
  if (parseAcyloxyPrefixName(text)) return acyloxyPrefix(acylPrefixNamed(text.slice(0, -'oxi'.length)));
  if (parseAcylPrefixName(text) || IUPAC_SULFUR_ACYL_SUBSTITUENTS[text]) return acylPrefixNamed(text);
  const amino = parseAminoPrefixName(text);
  if (amino) return aminoPrefix(amino.map(readPrefixTree));
  const alkyl = parseAlkylPrefixName(text);
  if (alkyl) return alkylTree(alkyl);
  const alkylidene = IUPAC_ALKYLIDENE_PREFIXES[text];
  if (alkylidene) return alkylidenePrefix(alkylidene.length, alkylidene.attachment);
  const alkoxy = parseAlkoxyPrefixName(text);
  if (alkoxy) return chalcogenylPrefix(alkylTree(alkoxy), 'oxi');
  for (const ending of Object.keys(IUPAC_CHALCOGENYL_LINKS)) {
    const group = parseAlkylSuffixedPrefixName(text, ending);
    if (group) return chalcogenylPrefix(readPrefixTree(group), ending);
  }
  return null;
}
export function requirePrefixTree(name) {
  const prefix = readPrefixTree(name);
  if (!prefix) throw new Error('O prefixo ' + name + ' ainda não é suportado.');
  return prefix;
}
