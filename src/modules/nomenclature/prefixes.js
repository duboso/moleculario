import { norm } from '../constants.js';
import { NomenclatureError, rethrowUnlessRefusal } from './errors.js';
import {
  bondLocantPositions,
  internalSpelling,
  IUPAC_BASE_PREFIX_SPELLINGS,
  IUPAC_BASE_SIMPLE_PREFIXES,
  IUPAC_MULTIPLIERS,
  IUPAC_STEMS,
  LOCANT_PATTERN,
  MONONUCLEAR_CATION_STEMS,
  normalizeEnclosingMarks,
  PRIMED_LOCANT_OFFSET,
  readLocant,
  readStereodescriptorList,
  ringSystemBondLocant
} from './lexicon.js';
import {
  IUPAC_CONTRACTED_ALKOXY_MAX_LENGTH,
  RING_PREFIX_KINDS,
  acylPrefix,
  acylaminoPrefix,
  acyloxyPrefix,
  alkylPrefix,
  alkylidenePrefix,
  aminoPrefix,
  carbamoylPrefix,
  cationylPrefix,
  chalcogenylPrefix,
  comparePrefixNames,
  heteroRingPrefix,
  fusedRingPrefix,
  ringSystemPrefix,
  oxycarbonylPrefix,
  ringAssemblyPrefix,
  ringPrefix,
  simplePrefix,
  withStereodescriptors,
  ylidenePrefix,
  hydrazinylPlacements,
  hydrazinylPrefix,
  MONONUCLEARYL_STEMS,
  mononuclearylPrefix
} from './name-tree.js';
import { HYDRO_PREFIXES, readHeteromonocycleHydrides } from './heteromonocycles.js';
import { fusedTemplateNamed, readFusedHydrides, readFusedHydrogenation } from './fused-rings.js';
import { parseIUPACName, parsePrefixNames } from './parser.js';
import { retainedAcylName, retainedChainParent } from './suffixes.js';
import {
  assemblyReadLocant,
  readChainSubstituents,
  readRingAssemblyGroups,
  readRingSystemFreeValenceEnding
} from './substitutive-grammar.js';
import { assemblyHasLocants } from './graph-builder.js';
import { readNamedRingSystems } from './ring-system-hydrides.js';
import { impliedChainGroupPrefixLocants, samePrefix } from './locant-omission.js';
/* Spellings of substituent prefixes accepted on input, mapped to their internal names, and the
   simple prefixes (P-16.9.1). They start from the lexicon's base tables and are completed with the
   generated prefixes by registerGeneratedPrefixes, at the end of this module. */
export const IUPAC_PREFIXES = { ...IUPAC_BASE_PREFIX_SPELLINGS };
/* Spellings of the simple prefixes, read on input as prefixes with no substituent of their own. */
const IUPAC_SIMPLE_PREFIX_NAMES = new Set(IUPAC_BASE_SIMPLE_PREFIXES);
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
  const inner = unenclose(text),
    body = readStereodescriptorList(inner)?.rest ?? inner;
  return parseAlkylPrefixName(body) ? inner : null;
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
// The free valence of a fused prefix with its indicated hydrogen: -2(1h)-il.
const FUSED_PREFIX_TAIL = new RegExp(
  `^-(${LOCANT_PATTERN})(?:\\((${LOCANT_PATTERN}h(?:,${LOCANT_PATTERN}h)*)\\))?-il$`
);
/* P-29.3, P-25: a fused ring substituent, "<prefixes><hydro prefixes><fused name>-<locant>
   [(<added hydrogen>)]-il": {fused: {name, indicated, hydro, added, saturated}, attachment,
   prefixes}, or null; with `double`, the atom of the free valence has no ring double bond. */
function parseFusedRingPrefixName(text, double = false) {
  for (const { at, end, hydride } of readFusedHydrides(text)) {
    // A name that ends in a bracket closes it before the free valence (espiro(…-inden)-3′-il).
    if (hydride.closing && text[end] !== ')') continue;
    const tail = FUSED_PREFIX_TAIL.exec(text.slice(end + (hydride.closing ? 1 : 0)));
    if (!tail) continue;
    const template = fusedTemplateNamed(hydride.fused.name),
      attachment = readLocant(tail[1]),
      added = tail[2] ? tail[2].split(',').map(item => readLocant(item.slice(0, -1))) : [],
      before = text.slice(0, at),
      hydro = HYDRO_PREFIXES.exec(before);
    if (!template.locants.includes(attachment)) continue;
    const read = readFusedHydrogenation(hydride, [attachment], double, hydro, added);
    if (!read) continue;
    const raw = (hydro ? before.slice(0, before.length - hydro[0].length) : before).replace(/-$/, ''),
      prefixes = raw ? parsePrefixNames(raw, false, Boolean(hydride.closing)) : [];
    if (
      !prefixes ||
      prefixes.some(prefix => !template.locants.includes(prefix.loc) || prefix.loc === attachment)
    )
      continue;
    return { fused: read.fused, attachment, prefixes };
  }
  return null;
}
/* P-23, P-24, P-29.3: a von Baeyer or spiro substituent, "<prefixes><replacement prefixes><descriptor><stem>
   <unsaturation>-<locant>-il": {system, attachment, doubles, triples, prefixes}, or null. A
   multiple bond's locant is that of its first atom, which the next position follows. */
function parseRingSystemPrefixName(text) {
  for (const { at, end, system } of readNamedRingSystems(text)) {
    const ending = readRingSystemFreeValenceEnding(text.slice(end), { length: system.size, cyclic: true });
    if (!ending) continue;
    // The bond locants must name bonds of the skeleton, compound ones included (P-31.1.4.2.4).
    const bonds = new Set(system.bonds.map(([a, b]) => ringSystemBondLocant(a + 1, b + 1)));
    if ([...ending.doubles, ...ending.triples].some(loc => !bonds.has(loc))) continue;
    const raw = text.slice(0, at).replace(/-$/, ''),
      prefixes = raw ? parsePrefixNames(raw, false) : [];
    if (!prefixes || prefixes.some(prefix => !Number.isInteger(prefix.loc) || prefix.loc > system.size))
      continue;
    return { system, ...ending, prefixes };
  }
  return null;
}
/* P-29.3: a heteromonocycle substituent, "<prefixes><heteromonocycle>-<locant>-il":
   {hetero, attachment, prefixes}, or null. */
function parseHeteroRingPrefixName(text) {
  for (const { at, end, hydride } of readHeteromonocycleHydrides(text)) {
    const tail = /^-(\d+)-il$/.exec(text.slice(end)),
      size = hydride.length,
      attachment = tail ? +tail[1] : 0;
    if (attachment < 1 || attachment > size) continue;
    const raw = text.slice(0, at).replace(/-$/, ''),
      prefixes = raw ? parsePrefixNames(raw, false) : [];
    if (
      !prefixes ||
      prefixes.some(prefix => prefix.loc < 1 || prefix.loc > size || prefix.loc === attachment)
    )
      continue;
    const { elements, indicated, mancude } = hydride.hetero;
    return { hetero: { elements, indicated, mancude }, attachment, prefixes };
  }
  return null;
}
/* The acid an acyl group comes from: propanoil ← ácido propanoico, acetil ← ácido acético. */
export function acidNameFromAcylPrefix(acyl) {
  if (acyl.endsWith('carbonil')) return 'ácido ' + acyl.slice(0, -'carbonil'.length) + 'carboxilico';
  // P-65.1.7.2.1: the acyl groups of retained acids end in "-il" (acetil ← ácido acético).
  for (const retained of RETAINED_ACYL_NAMES)
    if (acyl.endsWith(retained)) return 'ácido ' + acyl.slice(0, -'il'.length) + 'ico';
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
  } catch (error) {
    rethrowUnlessRefusal(error);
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
/* P-73.6 (1): a cationic substituent group, "<cation>il" with the cation's "-io" becoming
   "-iumil": a mononuclear cation (azaniumil, trimetilfosfaniumil, dimetilsulfaniumil, P-73.1.1.1)
   or an aminium (N,N-dimetilmetanaminiumil, P-73.1.2), the free valence at the cationic center.
   The internal name of the cation, or null. */
const MONONUCLEAR_CATION_NAMES = Object.values(MONONUCLEAR_CATION_STEMS).map(stem => stem + 'io');
export function cationNameOfCationylPrefix(name) {
  const text = normalizeEnclosingMarks(name);
  if (!text.endsWith('iumil')) return null;
  const cation = text.slice(0, -'iumil'.length) + 'io';
  return cation.endsWith('aminio') || MONONUCLEAR_CATION_NAMES.some(parent => cation.endsWith(parent))
    ? cation
    : null;
}
/* The cation of a cationyl prefix read as a fragment: its graph with the free valence (`nitrogen`,
   as in the other fragments) at its single cationic atom, which must have a hydrogen atom to give
   up; null otherwise. */
const CATION_BONDING = Object.freeze({ N: 4, P: 4, As: 4, Sb: 4, O: 3, S: 3, Se: 3, Te: 3 });
export function parseCationylFragment(name) {
  const cation = cationNameOfCationylPrefix(name);
  if (!cation) return null;
  let graph = null;
  try {
    graph = parseIUPACName(cation);
  } catch (error) {
    rethrowUnlessRefusal(error);
    return null;
  }
  if (!graph) return null;
  const charged = graph.atoms.flatMap((atom, i) => ((atom.q || 0) !== 0 ? [i] : []));
  if (charged.length !== 1) return null;
  const [center] = charged,
    atom = graph.atoms[center],
    bonds = graph.bonds.reduce((sum, b) => sum + (b.a === center || b.b === center ? b.o : 0), 0);
  if (atom.q !== 1 || !CATION_BONDING[atom.el] || bonds >= CATION_BONDING[atom.el]) return null;
  return { graph, nitrogen: center };
}
/* "<acyl>oxi" (P-65.6.3.3): the acyl group on an oxygen; a substituted acyl group is enclosed,
   "(hidroxiacetil)oxi" (P-16.5.1). */
export function parseAcyloxyPrefixName(name) {
  const text = normalizeEnclosingMarks(name);
  if (!text.endsWith('oxi')) return null;
  const acyl = parseAcylPrefixName(unenclose(text.slice(0, -'oxi'.length)));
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
  if (text.endsWith('hidrazido')) return parseAcylhydrazidoPrefixName(text);
  if (!text.endsWith('amido') || text === 'amido') return null;
  let graph = null;
  try {
    graph = parseIUPACName(text.slice(0, -1) + 'a');
  } catch (error) {
    rethrowUnlessRefusal(error);
    return null;
  }
  if (!graph) return null;
  const adj = graph.atoms.map(() => []);
  for (const b of graph.bonds) {
    adj[b.a].push({ i: b.b, o: b.o });
    adj[b.b].push({ i: b.a, o: b.o });
  }
  // The amide nitrogen keeps one hydrogen for the free valence: it has at most one N-substituent
  // (N-metilacetamido).
  const nitrogens = graph.atoms.flatMap((atom, i) =>
    atom.el === 'N' &&
    (atom.q || 0) === 0 &&
    adj[i].length <= 2 &&
    adj[i].every(e => e.o === 1 && graph.atoms[e.i].el === 'C') &&
    adj[i].filter(e => adj[e.i].some(x => graph.atoms[x.i].el === 'O' && x.o >= 1.75)).length === 1
      ? [i]
      : []
  );
  return nitrogens.length === 1 ? { graph, nitrogen: nitrogens[0] } : null;
}
/* P-66.3.2.3: an acylhydrazido prefix, its hydrazide with the free valence on N′, which has no
   other substituent (acetohidrazido, N-etilacetohidrazido): {graph, nitrogen} or null. */
function parseAcylhydrazidoPrefixName(text) {
  if (text === 'hidrazido' || /n′/i.test(text)) return null;
  let graph = null;
  try {
    graph = parseIUPACName(text.slice(0, -1) + 'a');
  } catch (error) {
    rethrowUnlessRefusal(error);
    return null;
  }
  if (!graph) return null;
  const adj = graph.atoms.map(() => []);
  for (const b of graph.bonds) {
    adj[b.a].push({ i: b.b, o: b.o });
    adj[b.b].push({ i: b.a, o: b.o });
  }
  const isCarbonyl = i =>
    graph.atoms[i].el === 'C' && adj[i].some(x => graph.atoms[x.i].el === 'O' && x.o >= 1.75);
  // N′: a neutral nitrogen bonded only to the N of a hydrazide (one bearing an acyl carbon).
  const nitrogens = graph.atoms.flatMap((atom, i) =>
    atom.el === 'N' &&
    (atom.q || 0) === 0 &&
    adj[i].length === 1 &&
    adj[i][0].o === 1 &&
    graph.atoms[adj[i][0].i].el === 'N' &&
    adj[adj[i][0].i].some(x => isCarbonyl(x.i))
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
  return readPrefixTree(t) ? t : null;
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
    ['benzoyl', 'benzoil'],
    // P-29.6.2.3: benzyl is retained for general nomenclature only; the PIN is fenilmetil.
    ['benzil', 'fenilmetil'],
    ['benzyl', 'fenilmetil']
  ])
    registerPrefixSpelling(spelling, name);
  for (const [lengthText, stem] of Object.entries(IUPAC_STEMS)) {
    const length = +lengthText;
    // P-32.1: unsubstituted cycloalkyl prefixes are simple prefixes.
    if (length >= 3) registerPrefixSpelling('ciclo' + stem + 'il', 'ciclo' + stem + 'il');
    // P-66.1.1.4.4: unsubstituted alkanamido prefixes are simple prefixes; those of the retained
    // amides are formed from them (acetamido, formamido).
    const retainedAmide = retainedChainParent('amide', length, 1)?.name,
      amido = retainedAmide ? retainedAmide.slice(0, -1) + 'o' : stem + 'anamido';
    registerPrefixSpelling(amido, amido);
    if (retainedAmide) registerPrefixSpelling(stem + 'anamido', amido);
    // P-65.1.7: unsubstituted acyl prefixes (alkanoyl, cycloalkanecarbonyl) are simple prefixes;
    // a retained acid gives its own (acetil, formil), the systematic spelling being read as it.
    const retainedAcyl = retainedAcylName(length);
    registerSimplePrefix(retainedAcyl ?? stem + 'anoil');
    if (retainedAcyl) registerPrefixSpelling(stem + 'anoil', retainedAcyl);
    // A cycloalkanecarbonyl prefix is enclosed, like every acyl prefix of a "-carboxylic acid"
    // (P-16.5.1: 4-(ciclo-hexanocarbonil)benzoico, N,N-di(ciclo-hexanocarbonil)).
    if (length >= 3) registerPrefixSpelling('ciclo' + stem + 'anocarbonil', 'ciclo' + stem + 'anocarbonil');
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
  const canonical = normalizeEnclosingMarks(internalSpelling(norm(name).replace(/\s+/g, '')));
  const direct = IUPAC_ALKYL_PREFIXES[canonical];
  if (direct)
    return { length: direct.length, attachment: direct.attachment, prefixes: [], doubles: [], triples: [] };
  for (const { prefixText, length, attachment, doubles, triples } of readChainSubstituents(canonical)) {
    let prefixes = prefixText ? parsePrefixNames(prefixText, true) : [];
    if (!prefixes) continue;
    // P-14.3.4: own prefixes without locants on a one-carbon group, or where the substitution of
    // the group implies them (pentafluoroetil; locant-omission.js).
    if (prefixes.hasUnlocated && length > 1) {
      const group = { length, attachment, doubles, triples, prefixes },
        implied =
          prefixes.every(entry => entry.unlocated) && impliedChainGroupPrefixLocants(group, samePrefix);
      if (!implied) continue;
      prefixes = prefixes.map((entry, k) => ({ prefix: entry.prefix, loc: implied[k] }));
    }
    if (prefixes.some(prefix => prefix.loc > length)) continue;
    // P-29.2: the alkyl chain takes in every contiguous carbon from the free valence, so a
    // one-carbon group never carries an alkyl prefix ("ethylmethyl" is not a substituent name).
    if (length === 1 && prefixes.some(entry => entry.prefix.kind === 'alkyl')) continue;
    return { length, attachment, prefixes, doubles, triples };
  }
  return null;
}
/* P-65.1.7: the acyl group of a carboxylic acid, and the number of acid groups it has lost:
   -oic acid → -oyl, -carboxylic acid → -carbonyl, a retained -ic acid → -yl (acetyl, oxalyl);
   butanedioic acid → butanedioyl (2). Null for other acids (peroxy acids, sulfonic acids…). */
export function acylGroupFromAcidName(acidName) {
  if (!acidName?.startsWith('ácido ')) return null;
  const body = acidName.slice('ácido '.length);
  const multiplied = ending => {
    for (const [count, multiplier] of Object.entries(IUPAC_MULTIPLIERS))
      if (body.endsWith(multiplier + ending)) return +count;
    return 1;
  };
  if (body.endsWith('carboxilico'))
    return { name: body.slice(0, -'carboxilico'.length) + 'carbonil', count: multiplied('carboxilico') };
  const retained = [1, 2].flatMap(length => [1, 2].map(count => retainedChainParent('acid', length, count)));
  const retainedAcid = retained.find(entry => entry && body.endsWith(entry.name));
  if (retainedAcid) return { name: body.slice(0, -'ico'.length) + 'il', count: retainedAcid.count };
  if (body.endsWith('oico') && !body.endsWith('peroxoico'))
    return { name: body.slice(0, -'ico'.length) + 'il', count: multiplied('oico') };
  return null;
}
/* The substituent prefix of a monocarboxylic acid's acyl group (acetil, 3-cloropropanoil); it is
   simple when the acid is unsubstituted. */
export function acylPrefixFromAcidName(acidName) {
  const acyl = acylGroupFromAcidName(acidName);
  return acyl?.count === 1 ? acylPrefix(acyl.name, !IUPAC_SIMPLE_PREFIX_NAMES.has(acyl.name)) : null;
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
  const name = amideName.slice(0, -1) + 'o';
  return acylaminoPrefix(name, !/^[a-z]+amido$/.test(name));
}
/* P-66.3.2.3: the acylhydrazido prefix of a hydrazide: -hidrazida → -hidrazido (acetohidrazido,
   N-etilacetohidrazido), simple when the hydrazide is unsubstituted. */
export function acylhydrazidoPrefixFromHydrazideName(hydrazideName) {
  if (!hydrazideName?.endsWith('hidrazida') || hydrazideName.includes('N′')) return null;
  const name = hydrazideName.slice(0, -1) + 'o';
  return acylaminoPrefix(name, !/^[a-z]+hidrazido$/.test(name));
}
/* The acylamido prefix of an acyl prefix, through its amide (-oyl → -amide, -carbonyl → -carboxamide). */
/* P-66.1.1.4.4: retained acylamino prefix. */
/* Acyl groups of the retained acids (formil, acetil, oxalil; P-65.1.7.2.1). */
const RETAINED_ACYL_NAMES = Object.freeze(
  [1, 2]
    .flatMap(length => [1, 2].map(count => retainedChainParent('acid', length, count)))
    .filter(Boolean)
    .map(acid => acid.name.replace(/ico$/, 'il'))
);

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
  // P-61.4, P-61.5: -N=N⁺=N⁻ and -N=O.
  azido: [
    ['N', -1, 1],
    ['N', 0, 2, 1],
    ['N', 1, 2, -1]
  ],
  nitroso: [
    ['N', -1, 1],
    ['O', 0, 2]
  ],
  // P-61.9: -N⁺≡C⁻.
  isociano: [
    ['N', -1, 1, 1],
    ['C', 0, 3, -1]
  ],
  // P-61.8: -N=C=O, -N=C=S, -N=C=Se.
  ...Object.fromEntries(
    [
      ['isocianato', 'O'],
      ['isotiocianato', 'S'],
      ['isosselenocianato', 'Se']
    ].map(([name, element]) => [
      name,
      [
        ['N', -1, 1],
        ['C', 0, 2],
        [element, 1, 2]
      ]
    ])
  ),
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
  // P-65.1.2.3, P-66.1.1.4.3, P-65.5.3: -COOH, -CO-NH2 and -CO-X on a parent they cannot
  // be the suffix of.
  carboxi: [
    ['C', -1, 1],
    ['O', 0, 2],
    ['O', 0, 1]
  ],
  carbamoil: [
    ['C', -1, 1],
    ['O', 0, 2],
    ['N', 0, 1]
  ],
  // P-66.3.2.1: -CO-NH-NH2, from hydrazinecarboxylic acid.
  hidrazinacarbonil: [
    ['C', -1, 1],
    ['O', 0, 2],
    ['N', 0, 1],
    ['N', 2, 1]
  ],
  ...Object.fromEntries(
    [
      ['fluor', 'F'],
      ['clor', 'Cl'],
      ['brom', 'Br'],
      ['iod', 'I']
    ].map(([stem, element]) => [
      'carbono' + stem + 'idoil',
      [
        ['C', -1, 1],
        ['O', 0, 2],
        [element, 0, 1]
      ]
    ])
  ),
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
  return alkylPrefix(parsed.length, parsed.attachment, parsed.prefixes, parsed.doubles, parsed.triples);
}
/* A ring group named from its hydride, "…il" (`double`: its free valence a double bond, the name
   read without "ideno"): a cycloalkyl or phenyl, heteromonocyclic, fused, von Baeyer or spiro
   group; null when the text is none of these. */
function readRingGroupPrefix(text, double) {
  const ring = parseRingPrefixName(text);
  if (ring) {
    const prefix = ringPrefix(ring.size, ring.aromatic, ring.prefixes);
    return double ? ylidenePrefix(prefix) : prefix;
  }
  const heteroRing = parseHeteroRingPrefixName(text);
  // A double free valence on a mancude ring takes indicated hydrogen (4H-piran-4-ilideno).
  if (
    heteroRing &&
    (!double || !heteroRing.hetero.mancude || heteroRing.hetero.indicated.includes(heteroRing.attachment))
  ) {
    const prefix = heteroRingPrefix(heteroRing.hetero, heteroRing.attachment, heteroRing.prefixes);
    return double ? ylidenePrefix(prefix) : prefix;
  }
  const fusedRing = parseFusedRingPrefixName(text, double);
  if (fusedRing) {
    const prefix = fusedRingPrefix(fusedRing.fused, fusedRing.attachment, fusedRing.prefixes);
    return double ? ylidenePrefix(prefix) : prefix;
  }
  const ringSystem = parseRingSystemPrefixName(text);
  if (ringSystem) {
    // A double free valence on an atom with a ring multiple bond would make cumulated bonds.
    const bonds = [...ringSystem.doubles, ...ringSystem.triples];
    if (double && bonds.some(loc => bondLocantPositions(loc).includes(ringSystem.attachment))) return null;
    const prefix = ringSystemPrefix(
      ringSystem.system,
      ringSystem.attachment,
      ringSystem.doubles,
      ringSystem.triples,
      ringSystem.prefixes
    );
    return double ? ylidenePrefix(prefix) : prefix;
  }
  return null;
}
/* Reads a substituent prefix, given by its internal spelling (see recognizedPrefixName), as a
   prefix tree (name-tree.js); null if it is not a prefix this grammar knows. */
export function readPrefixTree(name) {
  const text = normalizeEnclosingMarks(name);
  // P-93.5: stereodescriptors cited before a substituent prefix, "(1S)-1-cloroetil".
  const described = readStereodescriptorList(text);
  if (described) {
    const prefix = readPrefixTree(described.rest);
    return prefix && withStereodescriptors(prefix, described.stereo);
  }
  if (IUPAC_SIMPLE_PREFIX_STRUCTURES[text]) return simplePrefix(text);
  const assembly = readRingAssemblyGroupPrefix(text);
  if (assembly) return assembly;
  const ringGroup = readRingGroupPrefix(text, false);
  if (ringGroup) return ringGroup;
  // P-29.2: a ring group with a double free valence, "-ilideno" for "-il".
  if (text.endsWith('ilideno')) {
    const ylidene = readRingGroupPrefix(text.slice(0, -'ilideno'.length) + 'il', true);
    if (ylidene) return ylidene;
  }
  // P-65.6.3.2.3: "<oxy>carbonil" (metoxicarbonil, fenoxicarbonil).
  if (text.endsWith('oxicarbonil')) {
    const oxy = readPrefixTree(unenclose(text.slice(0, -'carbonil'.length)));
    if (oxy?.kind === 'chalcogenyl') return oxycarbonylPrefix(oxy);
  }
  // P-66.1.1.4.3: N-substituted carbamoyl, "dimetilcarbamoil", "etil(metil)carbamoil".
  if (text.endsWith('carbamoil') && text !== 'carbamoil') {
    const substituents = parseAminoPrefixName(text.slice(0, -'carbamoil'.length) + 'amino');
    if (substituents) return carbamoylPrefix(substituents.map(readPrefixTree));
  }
  if (parseAcylaminoPrefixName(text)) return acylaminoPrefix(text, !/^[a-z]+(amido|hidrazido)$/.test(text));
  if (parseAcyloxyPrefixName(text))
    return acyloxyPrefix(acylPrefixNamed(unenclose(text.slice(0, -'oxi'.length))));
  if (parseAcylPrefixName(text) || IUPAC_SULFUR_ACYL_SUBSTITUENTS[text]) return acylPrefixNamed(text);
  const amino = parseAminoPrefixName(text);
  if (amino) return aminoPrefix(amino.map(readPrefixTree));
  const hydrazinyl = readHydrazinylPrefix(text);
  if (hydrazinyl) return hydrazinyl;
  const mononuclearyl = readMononuclearylPrefix(text);
  if (mononuclearyl) return mononuclearyl;
  // P-73.6: "azaniumil", "(N,N-dimetilmetanaminiumil)".
  if (parseCationylFragment(text)) {
    const cation = cationNameOfCationylPrefix(text);
    return cationylPrefix(cation, !MONONUCLEAR_CATION_NAMES.includes(cation));
  }
  const alkyl = parseAlkylPrefixName(text);
  if (alkyl) return alkylTree(alkyl);
  const alkylidene = IUPAC_ALKYLIDENE_PREFIXES[text];
  if (alkylidene) return alkylidenePrefix(alkylidene.length, alkylidene.attachment);
  const alkoxy = parseAlkoxyPrefixName(text);
  if (alkoxy) return chalcogenylPrefix(alkylTree(alkoxy), 'oxi');
  for (const ending of Object.keys(IUPAC_CHALCOGENYL_LINKS)) {
    const group = parseAlkylSuffixedPrefixName(text, ending);
    if (group) return chalcogenylPrefix(readPrefixTree(group), ending);
    const ring = readRingSuffixedPrefix(text, ending);
    if (ring) return chalcogenylPrefix(ring, ending);
    // "(trimetilsilil)oxi".
    if (text.endsWith(ending)) {
      const group = readMononuclearylPrefix(unenclose(text.slice(0, -ending.length)));
      if (group) return chalcogenylPrefix(group, ending);
    }
  }
  return null;
}
/* P-68.3.1.2.1, P-68.3.1.3.1: a hydrazine or diazene group, "hidrazinil", "2-fenilhidrazin-1-il",
   "(propan-2-ilideno)hidrazinil", "fenilhidrazinilideno", "fenildiazenil". Without locants, the
   prefixes must have only one placement (P-14.3.4). */
function readHydrazinylPrefix(text) {
  const match = /^(.*?)(hidrazin|diazen)(-1-)?(ilideno|il)$/.exec(text);
  if (!match) return null;
  const [, raw, unit, cited, ending] = match,
    bond = ending === 'ilideno' ? 2 : 1,
    body = raw.replace(/-$/, ''),
    read = body ? parsePrefixNames(body, !cited) : [];
  if (!read || (cited && read.hasUnlocated) || (!cited && body && !read.hasUnlocated)) return null;
  if (cited) {
    if (read.some(entry => entry.loc !== 1 && entry.loc !== 2)) return null;
    return hydrazinylPrefix(
      unit,
      bond,
      read.map(({ loc, prefix }) => ({ loc, prefix }))
    );
  }
  const prefixes = read.map(entry => entry.prefix),
    nodes = new Set(
      hydrazinylPlacements(unit, bond, prefixes).map(at =>
        hydrazinylPrefix(
          unit,
          bond,
          prefixes.map((prefix, k) => ({ loc: at[k], prefix }))
        )
      )
    );
  return nodes.size === 1 ? [...nodes][0] : null;
}
/* P-29.3, P-68: "silil", "trimetilsilil", "dimetilfosfanil", "(clorometil)dimetilsilil": the
   groups on the atom, without locants. */
function readMononuclearylPrefix(text) {
  for (const [element, stem] of Object.entries(MONONUCLEARYL_STEMS)) {
    if (!text.endsWith(stem)) continue;
    const body = text.slice(0, -stem.length);
    if (!body) return mononuclearylPrefix(element);
    const read = parsePrefixNames(body, true);
    if (!read || read.some(entry => !entry.unlocated)) continue;
    const prefix = mononuclearylPrefix(
      element,
      read.map(entry => entry.prefix)
    );
    if (prefix) return prefix;
  }
  return null;
}
/* A ring group before a chalcogenyl ending: "(4-clorofenil)sulfanil", "ciclohexiloxi", and the
   contracted phenoxy (P-63.2.2.2: "4-clorofenoxi"). */
function readRingSuffixedPrefix(text, ending) {
  if (text.length <= ending.length || !text.endsWith(ending)) return null;
  const body = unenclose(text.slice(0, -ending.length)),
    group = ending === 'oxi' && body.endsWith('fen') ? body + 'il' : body,
    tree = readPrefixTree(group);
  return tree && RING_PREFIX_KINDS.has(tree.kind) ? tree : null;
}
export function requirePrefixTree(name) {
  const prefix = readPrefixTree(name);
  if (!prefix) throw new NomenclatureError('O prefixo ' + name + ' ainda não é suportado.');
  return prefix;
}
/* P-28, P-29.3: a ring assembly group, "[1,1′-bifenil]-4-il", "[2,2′-bipiridin]-5-il",
   "[1¹,2¹:2⁴,3¹-terfenil]-1⁴-il" (brackets read as parentheses), with its own prefixes; also
   biphenylyl without the junction locants, as in general use ("bifenil-4-il", English
   biphenyl-4-yl), whose junction can only be 1,1′. */
function readRingAssemblyGroupPrefix(name) {
  const text = normalizeEnclosingMarks(name),
    general = /^(.*?)bifenil-(\d+′?)-il$/.exec(text),
    readings = readRingAssemblyGroups(text);
  if (general && !/\)$|\d′?-$/.test(general[1]))
    readings.push({
      prefixText: general[1],
      assembly: {
        count: 2,
        unit: { type: 'benzene', size: 6 },
        junctions: [[1, 1 + PRIMED_LOCANT_OFFSET]],
        indicated: [],
        replaced: []
      },
      attachment: readLocant(general[2])
    });
  for (const { prefixText, assembly, attachment } of readings) {
    let prefixes = prefixText ? parsePrefixNames(prefixText.replace(/-$/, ''), false, true) : [];
    if (!prefixes) continue;
    if (assembly.count > 2) {
      prefixes = prefixes.map(entry => ({ ...entry, loc: assemblyReadLocant(assembly.count, entry.loc) }));
      if (prefixes.some(entry => Number.isNaN(entry.loc))) continue;
    }
    const locants = [attachment, ...prefixes.map(entry => entry.loc)],
      junctionLocants = assembly.junctions.flat();
    if (
      !assemblyHasLocants(assembly, [
        ...locants,
        ...junctionLocants,
        ...assembly.indicated,
        ...(assembly.hydro ?? [])
      ])
    )
      continue;
    const prefix = ringAssemblyPrefix(assembly, attachment, prefixes);
    if (prefix) return prefix;
  }
  return null;
}
