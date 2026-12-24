import { readOxoacylName, singleInfixes } from './oxoacid-names.js';
import { composedOf, copyAt, readAs } from './name-composition.js';
import { chainEndPair, heteroChainsEnding } from './hetero-chains.js';
import { norm } from '../constants.js';
import { locatedStereodescriptors } from './cip.js';
import { NomenclatureError, rethrowUnlessRefusal } from './errors.js';
import {
  bondLocantPositions,
  internalSpelling,
  restoreStereodescriptors,
  IUPAC_BASE_PREFIX_SPELLINGS,
  IUPAC_BASE_SIMPLE_PREFIXES,
  IUPAC_MULTIPLIERS,
  IUPAC_STEMS,
  LOCANT_PATTERN,
  MONONUCLEAR_CATION_STEMS,
  MONONUCLEAR_STEMS,
  readStemMark,
  normalizeEnclosingMarks,
  PRIMED_LOCANT_OFFSET,
  readLocant,
  readStereodescriptorList,
  ringSystemBondLocant
} from './lexicon.js';
import {
  IUPAC_CONTRACTED_ALKOXY_MAX_LENGTH,
  IMIDIC_PREFIXES,
  OXALIC_PREFIXES,
  RING_PREFIX_KINDS,
  isPrefix,
  acylPrefix,
  acylaminoPrefix,
  acyloxyPrefix,
  alkylPrefix,
  alkylidenePrefix,
  aminoPrefix,
  carbamimidoylPrefix,
  carbamoylPrefix,
  sulfamoylPrefix,
  cationylPrefix,
  ringCationylPrefix,
  chalcogenylPrefix,
  comparePrefixNames,
  heteroRingPrefix,
  fusedRingPrefix,
  ringSystemPrefix,
  CARBAMOYL_NAMES,
  CARBONYL_NAMES,
  oxycarbonylPrefix,
  phanePrefix,
  ringAssemblyPrefix,
  ringPrefix,
  simplePrefix,
  withStereodescriptors,
  ylidenePrefix,
  heteroChainylPrefix,
  heteroChainylRoom,
  hydrazinylPlacements,
  hydrazinylPrefix,
  mononuclearylPrefix,
  HALOGENYL_GROUPS,
  isNitroGroupPrefix,
  isOxoacylGroup,
  phosphorylPrefix,
  isCarbonicGroup,
  oxyPrefix,
  withCenterDescriptor,
  isotopicPart,
  withIsotopes
} from './name-tree.js';
import { hasIsotopeToken, isotopesInPrefix } from './isotopes.js';
import { HYDRO_PREFIXES, readHeteromonocycleHydrides, readHydroLocants } from './heteromonocycles.js';
import { fusedTemplateNamed, readFusedHydrides, readFusedHydrogenation } from './fused-rings.js';
import { parseIUPACName, parsePrefixNames } from './parser.js';
import { REPLACEMENT_CHALCOGENS, retainedAcylName, retainedChainParent } from './suffixes.js';
/* The atoms double-bonded to the carbon or sulfur atom of an acyl group. */
const ACYL_HETEROATOMS = new Set(['O', 'N', 'S', 'Se', 'Te']);
import {
  assemblyReadLocant,
  readChainSubstituents,
  readPhaneGroups,
  readRingAssemblyGroups,
  readRingSystemFreeValenceEnding
} from './substitutive-grammar.js';
import { assemblyHasLocants, suffixAtoms, suffixNitrogens } from './graph-builder.js';
import { phaneReadLocant } from './phanes.js';
import { readNamedRingSystems } from './ring-system-hydrides.js';
import { rememberByText } from './remember.js';
import { impliedChainGroupPrefixLocants, samePrefix } from './locant-omission.js';
const LONGEST_CHAIN_WITH_ANY_ATTACHMENT = 40;
/* Spellings of substituent prefixes accepted on input, mapped to their internal names, and the
   simple prefixes (P-16.9.1). They start from the lexicon's base tables and are completed with the
   generated prefixes by registerGeneratedPrefixes, at the end of this module. */
export const IUPAC_PREFIXES = { ...IUPAC_BASE_PREFIX_SPELLINGS };
/* Spellings of the simple prefixes, read on input as prefixes with no substituent of their own. */
const IUPAC_SIMPLE_PREFIX_NAMES = new Set(IUPAC_BASE_SIMPLE_PREFIXES);
export function unenclose(text) {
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
function parseAlkylSuffixedPrefixName(name, ending) {
  const text = normalizeEnclosingMarks(name);
  return text.length > ending.length && text.endsWith(ending)
    ? parseAlkylComponent(text.slice(0, -ending.length))
    : null;
}
function parseAminoPrefixName(name) {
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
/* The stems of the chains, longest first. */
const CHAIN_STEMS = Object.entries(IUPAC_STEMS)
  .map(([length, stem]) => ({ length: +length, stem }))
  .sort((a, b) => b.stem.length - a.stem.length);
function parseAlkoxyPrefixName(name) {
  const text = normalizeEnclosingMarks(name);
  if (!text.endsWith('oxi') || text.endsWith('hidroxi') || text.endsWith('peroxi')) return null;
  for (const { length, stem } of CHAIN_STEMS) {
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
/* The names of the cycloalkanes without their ending, longest first: [{length, stem}]. */
const CYCLE_STEMS = Object.entries(IUPAC_STEMS)
  .filter(([length]) => +length >= 3)
  .sort((a, b) => b[1].length - a[1].length)
  .map(([length, stem]) => ({ length: +length, stem: 'ciclo' + stem }));
/* Monocyclic carbocyclic substituent prefixes (P-29.2, P-32.1): phenyl, or cycloalkyl with the free
   valence at locant 1, which is only cited with a multiple bond (ciclo-hex-2-en-1-il); the prefixes are on any position, that of the free valence
   of a cycloalkyl group included (1-metilciclo-hexil), whose atom has room for one. The valences
   are checked when the structure is built. */
function parseRingPrefixName(name) {
  const text = normalizeEnclosingMarks(name);
  let size = 0,
    aromatic = false,
    raw = null,
    doubles = [],
    triples = [];
  if (text.endsWith('fenil')) {
    size = 6;
    aromatic = true;
    raw = text.slice(0, -'fenil'.length);
  } else if (text.includes('ciclo'))
    for (const { length, stem } of CYCLE_STEMS) {
      const at = text.lastIndexOf(stem);
      if (at < 0) continue;
      const ending = text.slice(at + stem.length);
      if (ending === 'il') {
        size = length;
        raw = text.slice(0, at);
        break;
      }
      const unsaturated = readRingSystemFreeValenceEnding(ending, { length, cyclic: true });
      if (!unsaturated || unsaturated.attachment !== 1) continue;
      ({ doubles, triples } = unsaturated);
      // A simple locant names the bond to the position that follows.
      if (![...doubles, ...triples].length || [...doubles, ...triples].some(loc => loc >= length)) continue;
      size = length;
      raw = text.slice(0, at).replace(/-$/, '');
      break;
    }
  if (raw === null) return null;
  const prefixes = raw ? parsePrefixNames(raw, false) : [];
  return prefixes && prefixes.every(prefix => prefix.loc >= (aromatic ? 2 : 1) && prefix.loc <= size)
    ? { size, aromatic, prefixes, doubles, triples }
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
    // A nitrogen atom with the free valence has no ring double bond (P-31.1.4.3.4), but it may be
    // cited among the hydro prefixes too (1,2,3,4-tetra-hidroquinolin-1-il).
    const onNitrogen = template.elements[template.locants.indexOf(attachment)] === 'N',
      read =
        (onNitrogen && readFusedHydrogenation(hydride, [attachment], true, hydro, added)) ||
        readFusedHydrogenation(hydride, [attachment], double, hydro, added);
    if (!read) continue;
    const raw = (hydro ? before.slice(0, before.length - hydro[0].length) : before).replace(/-$/, ''),
      prefixes = raw ? parsePrefixNames(raw, false, Boolean(hydride.closing)) : [];
    if (!prefixes || prefixes.some(prefix => !template.locants.includes(prefix.loc))) continue;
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
    const tail = /^-(\d+)(?:\((\d+h(?:,\d+h)*)\))?-il$/.exec(text.slice(end)),
      size = hydride.length,
      attachment = tail ? +tail[1] : 0;
    if (attachment < 1 || attachment > size) continue;
    const { elements, indicated, mancude } = hydride.hetero,
      // P-31.1.4.2.4, P-31.1.4.3.4: hydro prefixes and added hydrogen on a mancude ring.
      before = text.slice(0, at),
      match = mancude ? HYDRO_PREFIXES.exec(before) : null,
      hydro = match ? readHydroLocants(match) : [],
      added = tail[2] ? tail[2].split(',').map(item => parseInt(item, 10)) : [],
      cited = hydro && [...indicated, ...hydro, ...added];
    if (!cited || (added.length && !mancude)) continue;
    if (new Set(cited).size !== cited.length || cited.some(loc => loc < 1 || loc > size)) continue;
    const raw = (match ? before.slice(0, before.length - match[0].length) : before).replace(/-$/, ''),
      prefixes = raw ? parsePrefixNames(raw, false) : [];
    if (!prefixes || prefixes.some(prefix => prefix.loc < 1 || prefix.loc > size)) continue;
    return { hetero: { elements, indicated, mancude, hydro, added }, attachment, prefixes };
  }
  return null;
}
/* The acid an acyl group comes from: propanoil ← ácido propanoico, acetil ← ácido acético. */
export function acidNameFromAcylPrefix(acyl) {
  if (/^[\d,]*['′].*\)$/.test(acyl)) {
    const unit = acidNameFromAcylPrefix(acyl.slice(0, -1));
    return unit && unit + ')';
  }
  // P-65.2.1.5: the acyl groups of carbonic acid and its analogues.
  if (acyl === 'carbonil') return 'ácido carbonico';
  if (/^carbono(?:tio|seleno|teluro)il$/.test(acyl))
    return 'O,O-ácido ' + acyl.slice(0, -'il'.length) + 'ico';
  if (/carbamoil$/.test(acyl)) return 'ácido ' + acyl.slice(0, -'oil'.length) + 'ico';
  if (/carbono(?:fluor|clor|brom|iod|az|cian)idoil$/.test(acyl))
    return 'ácido ' + acyl.slice(0, -'oil'.length) + 'ico';
  // P-65.2.1.4: carbonocianidotioil.
  if (/carbono(?:fluor|clor|brom|iod|az|cian)ido(?:tio|seleno|teluro)il$/.test(acyl))
    return 'O-ácido ' + acyl.slice(0, -'il'.length) + 'ico';
  // P-65.1.7.2.2: etanimidoil, benzenocarboximidoil, etanohidrazonoil.
  if (/(?:imid|hidrazon)oil$/.test(acyl)) return 'ácido ' + acyl.slice(0, -'oil'.length) + 'ico';
  // P-65.3.2.2.2: metanossulfonil, 4-metilbenzeno-1-sulfonil, ciclo-hexanossulfinil, seleninil.
  if (/(?:sulf|selen|telur)[io]nil$/.test(acyl)) return 'ácido ' + acyl.slice(0, -'il'.length) + 'ico';
  if (acyl.endsWith('carbonil')) return 'ácido ' + acyl.slice(0, -'carbonil'.length) + 'carboxilico';
  // P-65.1.7.2.1: the acyl groups of retained acids end in "-il" (acetil ← ácido acético).
  for (const retained of RETAINED_ACYL_NAMES)
    if (acyl.endsWith(retained)) return 'ácido ' + acyl.slice(0, -'il'.length) + 'ico';
  // P-65.1.7.2.3: a thioacyl group comes from the O-acid, -CS-OH.
  if (/(?:tio|seleno|teluro)il$/.test(acyl)) return 'O-ácido ' + acyl.slice(0, -'il'.length) + 'ico';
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
  const center = acidCenterElement(acidName);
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
    graph.atoms[adj[i][0].i].el === center &&
    adj[adj[i][0].i].some(e => ACYL_HETEROATOMS.has(graph.atoms[e.i].el) && e.o >= 1.75)
      ? [i]
      : []
  );
  // With a carboxy prefix beside it (3-carboxipropanoil), that of the suffix.
  const [hydroxyl, other] =
    hydroxyls.length > 1 ? hydroxyls.filter(atom => suffixAtoms(graph, 'O').includes(atom)) : hydroxyls;
  if (hydroxyl === undefined || other !== undefined) return null;
  const carbonyl = adj[hydroxyl][0].i,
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
  composedOf(sub, [{ text: acyl, copies: [{ graph, atomOf: i => map.get(i) }] }]);
  // The descriptors of the acid, whose CIP ranking the acyl group alone would not have.
  const stereo = locatedStereodescriptors(graph).map(({ kind, center, bond }) =>
    bond ? { kind, bond: bond.map(atom => map.get(atom)) } : { kind, center: map.get(center) }
  );
  return { graph: sub, nitrogen: map.get(carbonyl), stereo };
}
/* P-73.6 (1): a cationic substituent group, "<cation>il": a mononuclear cation (azanioil, trimetilfosfanioil,
   dimetilsulfanioil, P-73.1.1.1), an aminium (N,N-dimetilmetanaminioil, P-73.1.2) or a guanidinium
   (guanidinioil, P-73.1.2.1), the free valence at the cationic center, the nitrogen atom N of a guanidinium.
   The other Portuguese spelling, "-iumil", is read as this one (lexicon.js), and "guanidinio" too, the
   name of the cation as a prefix. The internal name of the cation, or null. */
const MONONUCLEAR_CATION_NAMES = Object.values(MONONUCLEAR_CATION_STEMS).map(stem => stem + 'io');
function cationNameOfCationylPrefix(name) {
  const text = normalizeEnclosingMarks(name);
  if (/guanidinio(?:il)?$/.test(text)) return text.replace(/il$/, '');
  if (!/ioil(?:ideno)?$/.test(text)) return null;
  const cation = text.replace(/il(?:ideno)?$/, '');
  return /[ai]minio$/.test(cation) || MONONUCLEAR_CATION_NAMES.some(parent => cation.endsWith(parent))
    ? cation
    : null;
}
/* P-73.6: a group of a cationic ring is named and read as the carboxylate of the ring, whose suffix takes the
   locant of the free valence: 1-metilpiridin-1-io-4-carboxilato, 1-metilpiridin-1-io-4-il. */
const RING_CATIONYL = /(?:-io|-1-ilio)-[^-()]+(?:\([^()]*\))?-il$/;
export const ringCationylName = carboxylate => {
  const name = carboxylate?.replace(/carboxilato$/, 'il');
  return name && name !== carboxylate && RING_CATIONYL.test(name) ? name : null;
};
function parseRingCationylFragment(name) {
  let graph = null;
  try {
    graph = parseIUPACName(normalizeEnclosingMarks(name).replace(/il$/, 'carboxilato'));
  } catch (error) {
    rethrowUnlessRefusal(error);
  }
  if (!graph) return null;
  const edges = graph.atoms.map(() => []);
  for (const { a, b } of graph.bonds) {
    edges[a].push(b);
    edges[b].push(a);
  }
  const ion = graph.atoms.findIndex(({ el, q }) => el === 'O' && q === -1);
  if (ion < 0 || graph.atoms.some(({ q }, i) => q < 0 && i !== ion)) return null;
  const [carbon] = edges[ion],
    removed = new Set([carbon, ...edges[carbon].filter(i => graph.atoms[i].el === 'O')]),
    nitrogen = edges[carbon].find(i => !removed.has(i)),
    kept = graph.atoms.flatMap((_, i) => (removed.has(i) ? [] : [i])),
    at = new Map(kept.map((i, k) => [i, k]));
  return {
    graph: {
      atoms: kept.map((i, k) => ({ ...graph.atoms[i], id: k })),
      bonds: graph.bonds
        .filter(({ a, b }) => at.has(a) && at.has(b))
        .map(bond => ({ ...bond, a: at.get(bond.a), b: at.get(bond.b) }))
    },
    nitrogen: at.get(nitrogen)
  };
}
/* A guanidinium cation with the free valence at its nitrogen atom N, and the charge there: the atoms of
   guanidine are read as C, N, N′, N″. */
function guanidiniumFragment(graph, charged, name) {
  const [carbon, center] = [0, 1],
    joins = (bond, atom) => [bond.a, bond.b].includes(carbon) && [bond.a, bond.b].includes(atom),
    moved = {
      ...graph,
      atoms: graph.atoms.map((atom, i) =>
        i === center || i === charged ? { ...atom, q: Number(i === center) } : atom
      ),
      bonds: graph.bonds.map(bond =>
        joins(bond, center) ? { ...bond, o: 2 } : joins(bond, charged) ? { ...bond, o: 1 } : bond
      )
    },
    onCenter = moved.bonds.filter(({ a, b }) => a === center || b === center);
  if (onCenter.length > 2) return null;
  return { graph: readAs(moved, normalizeEnclosingMarks(name)), nitrogen: center, order: 1 };
}
/* The cation of a cationyl prefix read as a fragment: its graph with the free valence (`nitrogen`,
   as in the other fragments) at its single cationic atom, which must have a hydrogen atom to give
   up; null otherwise. */
const CATION_BONDING = Object.freeze({ N: 4, P: 4, As: 4, Sb: 4, O: 3, S: 3, Se: 3, Te: 3 });
export function parseCationylFragment(name) {
  if (RING_CATIONYL.test(normalizeEnclosingMarks(name))) return parseRingCationylFragment(name);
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
  if (cation.endsWith('guanidinio')) return guanidiniumFragment(graph, charged[0], name);
  const [center] = charged,
    atom = graph.atoms[center],
    // P-73.6: "-ioilideno", a double free valence (azanioilideno, N-metilmetanaminioilideno).
    order = normalizeEnclosingMarks(name).endsWith('ilideno') ? 2 : 1,
    bonds = graph.bonds.reduce((sum, b) => sum + (b.a === center || b.b === center ? b.o : 0), 0);
  if (atom.q !== 1 || !CATION_BONDING[atom.el] || bonds + order > CATION_BONDING[atom.el]) return null;
  return { graph: readAs(graph, normalizeEnclosingMarks(name)), nitrogen: center, order };
}
/* "<acyl>oxi" (P-65.6.3.3): the acyl group on an oxygen; a substituted acyl group is enclosed,
   "(hidroxiacetil)oxi" (P-16.5.1). */
export function parseAcyloxyPrefixName(name) {
  const text = normalizeEnclosingMarks(name);
  if (!text.endsWith('oxi')) return null;
  const acylText = unenclose(text.slice(0, -'oxi'.length)),
    acyl = parseAcylPrefixName(acylText);
  if (!acyl) return null;
  const oxygen = acyl.graph.atoms.length;
  return {
    graph: composedOf(
      {
        atoms: [...acyl.graph.atoms, { el: 'O', q: 0, x: 0, y: 0 }],
        bonds: [...acyl.graph.bonds, { a: acyl.nitrogen, b: oxygen, o: 1 }]
      },
      [
        { text: acylText, copies: [copyAt(acyl.graph, 0)] },
        { text: 'oxi', atoms: [oxygen] }
      ]
    ),
    nitrogen: oxygen,
    stereo: acyl.stereo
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
  const isAcylAtom = atom =>
    ['C', 'S'].includes(graph.atoms[atom].el) &&
    adj[atom].some(x => x.o >= 1.75 && ACYL_HETEROATOMS.has(graph.atoms[x.i].el));
  // The amide nitrogen keeps one hydrogen for the free valence: it has at most one N-substituent
  // (N-metilacetamido, N-acetilacetamido, P-66.1.2).
  const nitrogens = graph.atoms.flatMap((atom, i) =>
    atom.el === 'N' &&
    (atom.q || 0) === 0 &&
    adj[i].length <= 2 &&
    adj[i].every(e => e.o === 1 && ['C', 'S'].includes(graph.atoms[e.i].el)) &&
    adj[i].some(e => isAcylAtom(e.i))
      ? [i]
      : []
  );
  // With another amide group in a prefix ("2-acetamidoacetamido"), that of the suffix.
  const [nitrogen, other] =
    nitrogens.length > 1 ? nitrogens.filter(atom => suffixNitrogens(graph).includes(atom)) : nitrogens;
  return nitrogen !== undefined && other === undefined ? { graph: readAs(graph, text), nitrogen } : null;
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
    graph.atoms[i].el === 'C' &&
    adj[i].some(x => graph.atoms[x.i].el !== 'N' && ACYL_HETEROATOMS.has(graph.atoms[x.i].el) && x.o >= 1.75);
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
  return nitrogens.length === 1 ? { graph: readAs(graph, text), nitrogen: nitrogens[0] } : null;
}
/* Returns the internal name of a substituent prefix, simple or compound, or null if it is not one. */
export function recognizedPrefixName(text) {
  const t = normalizeEnclosingMarks(text);
  if (!/[()λ\uF000-\uF7FF]/.test(t)) {
    const simple = IUPAC_PREFIXES[t.replace(/[^a-z0-9′]/g, '')];
    if (simple) return simple;
  }
  return readPrefixTree(t) ? t : null;
}
const IUPAC_ALKYL_PREFIXES = Object.create(null);
export const IUPAC_SULFUR_ACYL_SUBSTITUENTS = Object.create(null);
const IUPAC_ALKYLIDENE_PREFIXES = Object.create(null);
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
/* The spellings of the traditional groups, read only (isopropil, isopropoxi). */
export const TRADITIONAL_GROUPS = [];
/* The retained groups by name, as the trees of their systematic names. */
const RETAINED_GROUPS = new Map();
/* Completes the prefix tables with the prefixes generated from the stems: alkyl, alkoxy, alkylidene,
   cycloalkyl, acyl, alkanamido and alkyl-chalcogenyl groups (P-29, P-63.2.2, P-65.1.7, P-66.1.1.4.4).
   Runs once when the module loads; the tables are then frozen. */
function registerGeneratedPrefixes() {
  for (const { group, needsMark } of MONONUCLEAR_STEMS) if (!needsMark) registerPrefixSpelling(group, group);
  // P-31.1.4.2.4, P-32.1: the unsaturated groups without locants, not enclosed (N-etenilpropan-1-amina).
  registerPrefix(alkylPrefix(2, 1, [], [1]));
  registerPrefix(alkylPrefix(2, 1, [], [], [1]));
  // P-62.2.1.1.1: anilino.
  registerPrefix(aminoPrefix([ringPrefix(6, true, [])]));
  // P-63.2.2.2: fenoxi (N-fenoximetanamina).
  registerPrefix(oxyPrefix(ringPrefix(6, true, [])));
  // P-29.6.1, P-57.1.2: benzil, benzilideno, terc-butil and the groups made of them.
  const benzyl = alkylPrefix(1, 1, [{ loc: 1, prefix: ringPrefix(6, true, []) }]),
    tertButyl = alkylPrefix(3, 2, [{ loc: 2, prefix: alkylPrefix(1, 1) }]);
  for (const prefix of [
    alkylidenePrefix(1, 1, [{ loc: 1, prefix: ringPrefix(6, true, []) }]),
    ...[benzyl, tertButyl].flatMap(group => [
      group,
      ...[
        'oxi',
        'peroxi',
        'sulfanil',
        'selanil',
        'telanil',
        'disulfanil',
        'diselanil',
        'ditelanil',
        'sulfinil',
        'sulfonil'
      ].map(ending => chalcogenylPrefix(group, ending))
    ])
  ]) {
    RETAINED_GROUPS.set(prefix.text, prefix);
    registerPrefix(prefix);
  }
  // P-68.4.1.1: trissulfanil is -S-S-SH; three -SH groups are tris(sulfanil).
  for (const element of ['oxidan', 'sulfan', 'selan', 'telan'])
    for (let count = 3; count <= 10; count++) {
      const prefix = heteroChainylPrefix(IUPAC_MULTIPLIERS[count] + element + 'o', 1);
      RETAINED_GROUPS.set(prefix.text, prefix);
      registerPrefix(prefix);
    }
  // Traditional names of groups in general use, read only: the names given have the systematic ones.
  const methyl = loc => ({ loc, prefix: alkylPrefix(1, 1) }),
    phenyl = { loc: 1, prefix: ringPrefix(6, true, []) };
  for (const [name, group] of [
    ['isopropil', alkylPrefix(3, 2)],
    ['isobutil', alkylPrefix(3, 1, [methyl(2)])],
    ['secbutil', alkylPrefix(4, 2)],
    ['isopentil', alkylPrefix(4, 1, [methyl(3)])],
    ['neopentil', alkylPrefix(3, 1, [methyl(2), methyl(2)])],
    ['vinil', alkylPrefix(2, 1, [], [1])],
    ['alil', alkylPrefix(3, 1, [], [2])],
    ['propargil', alkylPrefix(3, 1, [], [], [2])],
    ['isopropenil', alkylPrefix(3, 2, [], [1])],
    ['fenetil', alkylPrefix(2, 1, [{ ...phenyl, loc: 2 }])],
    ['tritil', alkylPrefix(1, 1, [phenyl, phenyl, phenyl])]
  ]) {
    const oxy = chalcogenylPrefix(group, 'oxi');
    for (const [spelling, prefix] of [
      [name, group],
      [name + 'oxi', oxy],
      [name.replace(/il$/, 'oxi'), oxy],
      [name + 'sulfanil', chalcogenylPrefix(group, 'sulfanil')],
      [name + 'amino', aminoPrefix([group])]
    ]) {
      RETAINED_GROUPS.set(spelling, prefix);
      registerPrefixSpelling(spelling, spelling);
      TRADITIONAL_GROUPS.push(spelling);
      IUPAC_SIMPLE_PREFIX_NAMES.add(spelling);
    }
  }
  registerPrefixSpelling('acetoxi', 'acetiloxi');
  registerPrefix(aminoPrefix([benzyl]));
  registerPrefix(aminoPrefix([tertButyl]));
  // P-65.1.7.1: benzoyl comes from the retained benzoic acid; acetyl and formyl are accepted on input.
  registerSimplePrefix('benzoil');
  for (const [spelling, name] of [
    ['acetil', 'etanoil'],
    ['acetyl', 'etanoil'],
    ['formil', 'metanoil'],
    ['formyl', 'metanoil'],
    ['benzoyl', 'benzoil'],
    ['benzyl', 'benzil']
  ])
    registerPrefixSpelling(spelling, name);
  for (const [lengthText, stem] of Object.entries(IUPAC_STEMS)) {
    const length = +lengthText;
    // P-32.1: unsubstituted cycloalkyl prefixes are simple prefixes.
    if (length >= 3)
      for (const ending of ['il', 'ilideno'])
        registerPrefixSpelling('ciclo' + stem + ending, 'ciclo' + stem + ending);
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
    // P-65.1.7.2.2: metanimidoil, etanimidoil.
    registerSimplePrefix(stem + 'animidoil');
    if (retainedAcyl) registerPrefixSpelling(stem + 'anoil', retainedAcyl);
    // A cycloalkanecarbonyl prefix is enclosed, like every acyl prefix of a "-carboxylic acid"
    // (P-16.5.1: 4-(ciclo-hexanocarbonil)benzoico, N,N-di(ciclo-hexanocarbonil)).
    if (length >= 3) registerPrefixSpelling('ciclo' + stem + 'anocarbonil', 'ciclo' + stem + 'anocarbonil');
    // A longer chain is provided with its free valence on an end only: the table grows with the square.
    const attachments = length > LONGEST_CHAIN_WITH_ANY_ATTACHMENT ? 1 : length;
    for (let attachment = 1; attachment <= attachments; attachment++) {
      const alkyl = alkylPrefix(length, attachment);
      IUPAC_ALKYL_PREFIXES[alkyl.text] = { length, attachment };
      registerPrefix(alkyl);
      if (attachment === 1) registerPrefixSpelling(stem + 'an-1-il', alkyl.text);
      const alkoxy = chalcogenylPrefix(alkyl, 'oxi');
      registerPrefix(alkoxy);
      // Uncontracted alkoxy names are also read in contracted form (pentoxy for pentyloxy).
      if (attachment === 1 && length > IUPAC_CONTRACTED_ALKOXY_MAX_LENGTH)
        registerPrefixSpelling(stem + 'oxi', alkoxy.text);
      for (const ending of ['peroxi', 'sulfanil', 'selanil', 'telanil', 'sulfinil', 'sulfonil'])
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
/* `bond`: the order of the free valence, 2 for the group of an "-ilideno" prefix. */
function parseAlkylPrefixName(name, bond = 1) {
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
      const group = { length, attachment, doubles, triples, prefixes, bond },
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
const CHALCOGEN_ACID_ENDING =
  /(?:sulf|selen|telur)[io]n(?:ico|o?(?:(?:di)?(?:imid|hidrazon|tio|seleno|teluro)o?)+ico)$/;
export function acylGroupFromAcidName(acidName) {
  if (!/^(?:O(?:,O)*-)?ácido /.test(acidName ?? '')) return null;
  const body = acidName.slice(acidName.indexOf(' ') + 1);
  // P-15.3: the acid multiplied by a central group, 5,5′-oxidi(benzeno-1,3-dicarbonil).
  if (/^[\d,]*′.*\)$/.test(body)) {
    const unit = acylGroupFromAcidName('ácido ' + body.slice(0, -1));
    return unit && { ...unit, name: unit.name + ')' };
  }
  // P-65.2.1.5: carbonil, carbonotioil, dimetilcarbamoil, carbonocloridoil.
  if (body === 'carbonico') return { name: 'carbonil', count: 2 };
  if (/^carbono(?:tio|seleno|teluro)ico$/.test(body))
    return { name: body.slice(0, -'ico'.length) + 'il', count: 2 };
  if (/carbamico$|carbono(?:fluor|clor|brom|iod|az|cian)idico$/.test(body))
    return { name: body.slice(0, -'ico'.length) + 'oil', count: 1 };
  const multiplied = ending => {
    for (const [count, multiplier] of Object.entries(IUPAC_MULTIPLIERS))
      if (body.endsWith(multiplier + ending)) return +count;
    return 1;
  };
  // P-65.2.1.5: carbonimidoil, carbonohidrazonoil.
  if (/(?:^|[a-z)\]}])carbon(?:imid|ohidrazon)ico$/.test(body))
    return { name: body.slice(0, -'ico'.length) + 'oil', count: 2 };
  // P-65.3.2.2.2, P-65.3.2.3: of the acids of sulfur, selenium and tellurium and their analogues
  // (metanossulfonimidoil, benzenosseleninil).
  const [chalcogenSuffix] = CHALCOGEN_ACID_ENDING.exec(body) ?? [];
  if (chalcogenSuffix)
    return {
      name: body.slice(0, -'ico'.length) + (/(?:imid|hidrazon)ico$/.test(body) ? 'oil' : 'il'),
      count: multiplied(chalcogenSuffix)
    };
  // P-65.1.7.2.2: the acyl groups of imidic and hydrazonic acids.
  const [nitrogenSuffix] = /(?:carbox|carbo)?(?:imid|hidrazon)ico$/.exec(body) ?? [];
  if (nitrogenSuffix)
    return { name: body.slice(0, -'ico'.length) + 'oil', count: multiplied(nitrogenSuffix) };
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
/* P-65.3.2.2.2: the element of the central atom of an acid named by a suffix, by its ending. */
const ACID_CENTER_ENDINGS = [
  [/sulf[io]nico$/, 'S'],
  [/selen[io]nico$/, 'Se'],
  [/telur[io]nico$/, 'Te']
];
export const acidCenterElement = acidName =>
  ACID_CENTER_ENDINGS.find(([ending]) => ending.test(acidName))?.[1] ?? 'C';
export function acylPrefixFromAcidName(acidName) {
  const acyl = acylGroupFromAcidName(acidName);
  return acyl?.count === 1 ? acylPrefix(acyl.name, !IUPAC_SIMPLE_PREFIX_NAMES.has(acyl.name)) : null;
}
/* An acylamido or acylhydrazido prefix; it is compound when its amide is substituted, and enclosed
   too on a sulfonamide, whose name has two parts ((metanosulfonamido), P-66.1.1.4.4). */
function acylaminoPrefixNamed(name) {
  // So it is with "tio" (P-66.1.4.4: 4-(ethanethioamido)benzamide).
  return acylaminoPrefix(
    name,
    !/^[a-z]+(amido|hidrazido)$/.test(name) || /(?:sulf[io]n|tio|seleno|teluro)amido$/.test(name)
  );
}
/* P-66.1.1.4.4: the acylamido prefix of an amide: -amide → -amido (propanamido); acetamido is
   retained. It is simple when the amide is unsubstituted (no locant or enclosing mark). */
export function acylaminoPrefixFromAmideName(amideName) {
  if (!amideName?.endsWith('amida')) return null;
  const name = amideName.slice(0, -1) + 'o';
  return acylaminoPrefixNamed(name);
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
/* P-65.1.3.1.2, P-65.1.3.2.2, P-65.1.3.3.2, P-66.4.2.3, P-66.4.3.4: the groups -C(=N…)-X of imidic and
   hydrazonic acids and of their amides and hydrazides, X and the nitrogen group: */
const IMIDIC_PREFIX_STRUCTURES = Object.freeze(
  Object.fromEntries(
    Object.entries(IMIDIC_PREFIXES).map(([key, name]) => {
      const [single, double] = key.split('=');
      return [
        name,
        [
          ['C', -1, 1],
          [single[0], 0, 1],
          ...(single.length > 1 ? [[single[1], 1, 1]] : []),
          ['N', 0, 2],
          ...(double.length > 1 ? [[double[1], single.length + 1, 1]] : [])
        ]
      ];
    })
  )
);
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
  // P-72.6.1, P-72.6.2: anionic groups.
  oxido: [['O', -1, 1, -1]],
  sulfido: [['S', -1, 1, -1]],
  carboxilato: [
    ['C', -1, 1],
    ['O', 0, 2],
    ['O', 0, 1, -1]
  ],
  sulfonato: [
    ['S', -1, 1],
    ['O', 0, 2],
    ['O', 0, 2],
    ['O', 0, 1, -1]
  ],
  sulfinato: [
    ['S', -1, 1],
    ['O', 0, 2],
    ['O', 0, 1, -1]
  ],
  fosfonato: [
    ['P', -1, 1],
    ['O', 0, 2],
    ['O', 0, 1, -1],
    ['O', 0, 1, -1]
  ],
  arsonato: [
    ['As', -1, 1],
    ['O', 0, 2],
    ['O', 0, 1, -1],
    ['O', 0, 1, -1]
  ],
  sulfanil: [['S', -1, 1]],
  // P-63.1.5, P-63.2.5: -SeH and -TeH.
  selanil: [['Se', -1, 1]],
  telanil: [['Te', -1, 1]],
  // P-63.3.1: -SSH, -SeSeH, -TeTeH.
  ...Object.fromEntries(
    [
      ['S', 'disulfanil'],
      ['Se', 'diselanil'],
      ['Te', 'ditelanil']
    ].map(([element, name]) => [
      name,
      [
        [element, -1, 1],
        [element, 0, 1]
      ]
    ])
  ),
  // P-61.4, P-61.5: -N=N⁺=N⁻ and -N=O.
  azido: [
    ['N', -1, 1],
    ['N', 0, 2, 1],
    ['N', 1, 2, -1]
  ],
  // P-61.4: diazometano, H2C=N⁺=N⁻.
  diazo: [
    ['N', -1, 2, 1],
    ['N', 0, 2, -1]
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
      ['isoselenocianato', 'Se']
    ].map(([name, element]) => [
      name,
      [
        ['N', -1, 1],
        ['C', 0, 2],
        [element, 1, 2]
      ]
    ])
  ),
  // P-65.2.2: -O-C≡N, -S-C≡N, -Se-C≡N.
  ...Object.fromEntries(
    [
      ['cianato', 'O'],
      ['tiocianato', 'S'],
      ['selenocianato', 'Se'],
      ['telurocianato', 'Te']
    ].map(([name, element]) => [
      name,
      [
        [element, -1, 1],
        ['C', 0, 1],
        ['N', 1, 3]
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
  carbamimidoil: [
    ['C', -1, 1],
    ['N', 0, 1],
    ['N', 0, 2]
  ],
  ...IMIDIC_PREFIX_STRUCTURES,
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
  ...Object.fromEntries(
    Object.entries(HALOGENYL_GROUPS).map(([name, [halogen, oxygens]]) => [
      name,
      [[halogen, -1, 1], ...Array.from({ length: oxygens }, () => ['O', 0, 2])]
    ])
  ),
  arsono: [
    ['As', -1, 1],
    ['O', 0, 2],
    ['O', 0, 1],
    ['O', 0, 1]
  ],
  estibono: [
    ['Sb', -1, 1],
    ['O', 0, 2],
    ['O', 0, 1],
    ['O', 0, 1]
  ],
  // P-67.1.4.2, P-68.1.4.2: -B(OH)2.
  borono: [
    ['B', -1, 1],
    ['O', 0, 1],
    ['O', 0, 1]
  ],
  // P-65.1.7.2, P-66.1.1.4.1.2: -CO-COOH and -CO-CO-NH2.
  oxalo: [
    ['C', -1, 1],
    ['O', 0, 2],
    ['C', 0, 1],
    ['O', 2, 2],
    ['O', 2, 1]
  ],
  oxamoil: [
    ['C', -1, 1],
    ['O', 0, 2],
    ['C', 0, 1],
    ['O', 2, 2],
    ['N', 2, 1]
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
  // P-66.1.4.4, P-64.6.1: carbamothioyl; sulfanylidene, =S.
  ...Object.fromEntries(
    Object.entries(REPLACEMENT_CHALCOGENS).flatMap(([element, { ylidene }]) => [
      [ylidene, [[element, -1, 2]]],
      [
        CARBAMOYL_NAMES[element],
        [
          ['C', -1, 1],
          [element, 0, 2],
          ['N', 0, 1]
        ]
      ]
    ])
  ),
  // P-65.2.1.6: -CS-SH.
  ditiocarboxi: [
    ['C', -1, 1],
    ['S', 0, 2],
    ['S', 0, 1]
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
  // P-63.3.1: metildissulfanil.
  ...Object.fromEntries(
    [
      ['S', 'disulfanil'],
      ['Se', 'diselanil'],
      ['Te', 'ditelanil']
    ].map(([element, name]) => [
      name,
      {
        atoms: [
          [element, -1, 1],
          [element, 0, 1]
        ],
        groupAt: 1
      }
    ])
  ),
  sulfanil: { atoms: [['S', -1, 1]], groupAt: 0 },
  selanil: { atoms: [['Se', -1, 1]], groupAt: 0 },
  telanil: { atoms: [['Te', -1, 1]], groupAt: 0 },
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
  imino: { atoms: [['N', -1, 2]], groupAt: 0 }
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
    // A double free valence on an atom with a ring multiple bond would make cumulated bonds.
    if (double && [...ring.doubles, ...ring.triples].includes(1)) return null;
    const prefix = ringPrefix(ring.size, ring.aromatic, ring.prefixes, ring.doubles, ring.triples);
    return double ? ylidenePrefix(prefix) : prefix;
  }
  const heteroRing = parseHeteroRingPrefixName(text);
  // A double free valence on a mancude ring takes indicated hydrogen (4H-piran-4-ilideno).
  if (
    heteroRing &&
    (!double ||
      !heteroRing.hetero.mancude ||
      heteroRing.hetero.hydro.length + heteroRing.hetero.added.length > 0 ||
      heteroRing.hetero.indicated.includes(heteroRing.attachment))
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
/* Whether the free valence of a group is on an atom other than carbon, named by the group. */
const isCentered = prefix =>
  ['mononuclearyl', 'phosphoryl'].includes(prefix.kind) ||
  (prefix.kind === 'acyl' && /(?:sulf|selen|telur)in[^ ]*il$/.test(prefix.name));
/* Reads a substituent prefix, given by its internal spelling (see recognizedPrefixName), as a
   prefix tree (name-tree.js); null if it is not a prefix this grammar knows. */
export function readPrefixTree(name) {
  return prefixTreeOf(normalizeEnclosingMarks(name));
}
const prefixTreeOf = rememberByText(text => {
  // P-93.5: stereodescriptors cited before a substituent prefix, "(1S)-1-cloroetil".
  const described = readStereodescriptorList(text);
  if (described) {
    const prefix = readPrefixTree(described.rest);
    if (!prefix) return null;
    const [first, ...others] = described.stereo;
    if (!others.length && first.loc === null && 'RSrs'.includes(first.kind)) {
      const centered = isCentered(prefix) && withCenterDescriptor(prefix, first.kind);
      if (centered) return centered;
    }
    // An acyl or acylamino group is read by the name of its acid or amide, descriptors included.
    if (prefix.kind === 'acyl' || prefix.kind === 'acylamino') {
      const name = restoreStereodescriptors(text);
      if (prefix.kind === 'acyl') return parseAcylPrefixName(name) && acylPrefix(name, true);
      return parseAcylaminoPrefixName(name) && acylaminoPrefix(name, true);
    }
    const single =
      (['alkyl', 'alkylidene'].includes(prefix.kind) && prefix.length === 1) ||
      ['amino', 'hydrazinyl'].includes(prefix.kind);
    if (described.stereo.some(({ loc }) => loc === null) && !(single && described.stereo.length === 1))
      return null;
    return withStereodescriptors(
      prefix,
      described.stereo.map(item => ({ ...item, loc: item.loc ?? (prefix.unit === 'hidrazin' ? 2 : 1) }))
    );
  }
  // P-82.2.1: (2-¹³C)etil; one before a prefix of its own is read with that prefix.
  const isotopic = isotopesInPrefix(text);
  if (isotopic) {
    const plain = readPrefixTree(
        isotopic.before +
          (/^-?\d/.test(isotopic.after) && isotopic.before ? '-' : '') +
          isotopic.after.replace(/^-/, '')
      ),
      part = plain?.kind === 'chalcogenyl' ? isotopic.after : plain && isotopicPart(plain);
    if (plain && internalSpelling(part) === internalSpelling(isotopic.after.replace(/^-/, ''))) {
      const node =
        plain.kind === 'chalcogenyl'
          ? chalcogenylPrefix(withIsotopes(plain.group, isotopic.text), plain.ending)
          : withIsotopes(plain, isotopic.text);
      if (node && (plain.kind !== 'chalcogenyl' || node.text.endsWith(`(${isotopic.text})${isotopic.after}`)))
        return node;
    }
  }
  if (IUPAC_SIMPLE_PREFIX_STRUCTURES[text]) return simplePrefix(text);
  // The name is read in lower case: c-hidroxicarbonimidoil.
  const lettered = /^c(?:,n)?-/.test(text) && text.replace(/^c(,n)?/, letters => letters.toUpperCase());
  if (IUPAC_SIMPLE_PREFIX_STRUCTURES[lettered]) return simplePrefix(lettered);
  const retained = RETAINED_GROUPS.get(text);
  if (retained) return retained;
  const phane = readPhaneGroupPrefix(text);
  if (phane) return phane;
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
  // P-65.2.1.6: "sulfanilcarbonil", "hidroxicarbonotioil", "(metilsulfanil)carbonotioil".
  for (const [chalcogen, carbonyl] of Object.entries(CARBONYL_NAMES)) {
    if (!text.endsWith(carbonyl) || !/(?:oxi|anil)\)?$/.test(text.slice(0, -carbonyl.length))) continue;
    const oxy = oxycarbonylPrefix(readPrefixTree(unenclose(text.slice(0, -carbonyl.length))), chalcogen);
    if (oxy) return oxy;
  }
  // P-66.1.1.4.3: N-substituted carbamoyl, "dimetilcarbamoil", "etil(metil)carbamoil".
  for (const [chalcogen, carbamoyl] of Object.entries(CARBAMOYL_NAMES)) {
    if (!text.endsWith(carbamoyl) || text === carbamoyl) continue;
    const substituents = parseAminoPrefixName(text.slice(0, -carbamoyl.length) + 'amino');
    if (substituents) return carbamoylPrefix(substituents.map(readPrefixTree), chalcogen);
    const groups = readNitrogenGroups(text.slice(0, -carbamoyl.length));
    if (groups) return carbamoylPrefix(groups, chalcogen);
  }
  // P-66.1.1.4.2: N-substituted sulfamoyl.
  if (text.endsWith('sulfamoil') && text !== 'sulfamoil') {
    const substituents = parseAminoPrefixName(text.slice(0, -'sulfamoil'.length) + 'amino');
    if (substituents) return sulfamoylPrefix(substituents.map(readPrefixTree));
    const groups = readNitrogenGroups(text.slice(0, -'sulfamoil'.length));
    if (groups) return sulfamoylPrefix(groups);
  }
  // P-65.5.4, P-65.6.3.2.3: "clorossulfonil", "metoxissulfonil", "(2-cloroetoxi)sulfinil".
  for (const ending of ['sulfonil', 'sulfinil']) {
    if (!text.endsWith(ending) || !/(?:oxi|fluoro|cloro|bromo|iodo)\)?$/.test(text.slice(0, -ending.length)))
      continue;
    const group = readPrefixTree(unenclose(text.slice(0, -ending.length)));
    if (
      group?.ending === 'oxi' ||
      group?.kind === 'acyloxy' ||
      ['fluoro', 'cloro', 'bromo', 'iodo'].some(name => isPrefix(group, name))
    )
      return chalcogenylPrefix(group, ending);
  }
  if (text.endsWith('carbamimidoil')) return readCarbamimidoylPrefix(text);
  // P-66.1.1.4.2: "aminosulfinil", "(metilamino)sulfinil".
  if (text.endsWith('sulfinil')) {
    const amino = readPrefixTree(unenclose(text.slice(0, -'sulfinil'.length)) || '-');
    if (amino && (amino.kind === 'amino' || isPrefix(amino, 'amino')))
      return chalcogenylPrefix(amino, 'sulfinil');
  }
  // P-62.3.1.2, P-68.3.1.1.2: "metilimino", "hidroxiimino", "(4-clorofenil)imino"; also the ending
  // "azanililideno" of multiplicative names.
  for (const ending of ['azanililideno', 'imino'])
    if (text.endsWith(ending) && text.length > ending.length) {
      const group = readPrefixTree(unenclose(text.slice(0, -ending.length)));
      if (group && (IMINO_GROUP_KINDS.has(group.kind) || isPrefix(group, 'hidroxi')))
        return chalcogenylPrefix(group, 'imino');
    }
  if (parseAcylaminoPrefixName(text)) return acylaminoPrefixNamed(text);
  if (parseAcyloxyPrefixName(text))
    return acyloxyPrefix(acylPrefixNamed(unenclose(text.slice(0, -'oxi'.length))));
  if (parseAcylPrefixName(text) || IUPAC_SULFUR_ACYL_SUBSTITUENTS[text]) return acylPrefixNamed(text);
  const amino = parseAminoPrefixName(text);
  if (amino) return aminoPrefix(amino.map(readPrefixTree));
  const anilino = readAnilinoPrefix(text);
  if (anilino) return anilino;
  const composite = readCompositeAminoPrefix(text);
  if (composite) return composite;
  const hydrazinyl = readHydrazinylPrefix(text);
  if (hydrazinyl) return hydrazinyl;
  const chainyl = readHeteroChainylPrefix(text);
  if (chainyl) return chainyl;
  const mononuclearyl = readMononuclearylPrefix(text);
  if (mononuclearyl) return mononuclearyl;
  const phosphoryl = readPhosphorylPrefix(text);
  if (phosphoryl) return phosphoryl;
  // P-73.6: "azanioil", "(N,N-dimetilmetanaminioil)", "guanidinioil".
  if (parseCationylFragment(text)) {
    const cation = cationNameOfCationylPrefix(text);
    if (!cation) return ringCationylPrefix(text);
    return cationylPrefix(
      cation,
      !MONONUCLEAR_CATION_NAMES.includes(cation),
      text.endsWith('ilideno') ? 2 : 1
    );
  }
  const alkyl = parseAlkylPrefixName(text);
  if (alkyl) return alkylTree(alkyl);
  const alkylidene = IUPAC_ALKYLIDENE_PREFIXES[text];
  if (alkylidene) return alkylidenePrefix(alkylidene.length, alkylidene.attachment);
  if (text.endsWith('ilideno')) {
    const group = parseAlkylPrefixName(text.slice(0, -'ideno'.length), 2);
    if (group)
      return alkylidenePrefix(group.length, group.attachment, group.prefixes, group.doubles, group.triples);
  }
  const alkoxy = parseAlkoxyPrefixName(text);
  if (alkoxy) return chalcogenylPrefix(alkylTree(alkoxy), 'oxi');
  for (const ending of Object.keys(IUPAC_CHALCOGENYL_LINKS)) {
    const group = parseAlkylSuffixedPrefixName(text, ending);
    if (group) return chalcogenylPrefix(readPrefixTree(group), ending);
    const ring = readRingSuffixedPrefix(text, ending);
    if (ring) return chalcogenylPrefix(ring, ending);
    // P-65.6.3.3.4.2: "acetilsulfanil", "(etanotioil)sulfanil", of an ester cited as a prefix.
    if (['sulfanil', 'selanil', 'telanil'].includes(ending) && text.endsWith(ending)) {
      const body = unenclose(text.slice(0, -ending.length));
      if (parseAcylPrefixName(body)) return chalcogenylPrefix(acylPrefixNamed(body), ending);
      if (OXALIC_PREFIXES.includes(body)) return chalcogenylPrefix(simplePrefix(body), ending);
    }
    // P-65.2.1.6: "(metoxicarbonil)oxi", "carbamoiloxi", "(etoxicarbonotioil)sulfanil".
    if (CHALCOGEN_ENDINGS.includes(ending) && text.endsWith(ending)) {
      const group = readPrefixTree(unenclose(text.slice(0, -ending.length)) || '-');
      if (isCarbonicGroup(group)) return chalcogenylPrefix(group, ending);
      // P-67.1.4: "fosfonooxi", "(dimetoxifosforil)sulfanil", "sulfooxi", "nitrooxi".
      if (isOxoacylGroup(group) || isNitroGroupPrefix(group)) return chalcogenylPrefix(group, ending);
    }
    // "(trimetilsilil)oxi".
    if (text.endsWith(ending)) {
      const body = unenclose(text.slice(0, -ending.length)),
        group = readHeteroChainylPrefix(body) ?? readMononuclearylPrefix(body);
      if (group) return chalcogenylPrefix(group, ending);
    }
    // "[(²H₃)metil]sulfanil".
    if (hasIsotopeToken(text) && text.endsWith(ending)) {
      const group = readPrefixTree(unenclose(text.slice(0, -ending.length)) || '-');
      if (group?.attachment || group?.kind === 'ring') return chalcogenylPrefix(group, ending);
    }
    // "clorosulfanil".
    if (
      ending === 'sulfanil' &&
      text.endsWith(ending) &&
      HALOGEN_PREFIXES.includes(text.slice(0, -ending.length))
    )
      return chalcogenylPrefix(simplePrefix(text.slice(0, -ending.length)), ending);
    // P-68.3.1.1.1.5: "aminooxi", "(metilamino)oxi", "aminosulfanil".
    if (['oxi', 'sulfanil'].includes(ending) && text.endsWith(ending)) {
      const amino = readPrefixTree(unenclose(text.slice(0, -ending.length)) || '-');
      if (amino?.kind === 'amino' || isPrefix(amino, 'amino')) return chalcogenylPrefix(amino, ending);
    }
    // P-63.3.2, P-63.4.2: "(metilsulfanil)oxi", "metoxisulfanil", "hidroxisulfanil"; two atoms of
    // one element are "peroxi", "disulfanil".
    if (CHALCOGEN_ENDINGS.includes(ending) && text.endsWith(ending)) {
      const group = readPrefixTree(unenclose(text.slice(0, -ending.length)) || '-'),
        inner =
          group?.kind === 'chalcogenyl' ? group.ending : isPrefix(group, 'hidroxi') ? 'oxi' : group?.name;
      if (CHALCOGEN_ENDINGS.includes(inner) && inner !== ending) return chalcogenylPrefix(group, ending);
    }
    // "oxalooxi".
    if (ending === 'oxi' && text.endsWith(ending)) {
      const body = unenclose(text.slice(0, -ending.length));
      if (OXALIC_PREFIXES.includes(body)) return oxyPrefix(simplePrefix(body));
    }
  }
  return null;
});
const CHALCOGEN_ENDINGS = Object.freeze(['oxi', 'sulfanil', 'selanil', 'telanil']);
/* The groups before "imino" on its nitrogen. */
const IMINO_GROUP_KINDS = new Set(['alkyl', 'acyl', 'chalcogenyl', ...RING_PREFIX_KINDS]);
/* The carbon groups cited without locants on the nitrogen of a carbamoyl or sulfamoyl group:
   "ciclo-hexil", "etil(fenil)". */
function readNitrogenGroups(text) {
  const read = parsePrefixNames(text, true);
  return read?.every(
    ({ unlocated, prefix }) =>
      unlocated &&
      (prefix.kind === 'alkyl' ||
        prefix.kind === 'acyl' ||
        isCarbonicGroup(prefix) ||
        RING_PREFIX_KINDS.has(prefix.kind))
  )
    ? read.map(entry => entry.prefix)
    : null;
}
/* P-62.2.1.1.1: "anilino", "4-cloroanilino", "N-metilanilino", "4-cloro-N-metilanilino". The
   nitrogen takes the place of locant 1, which the ring keeps for its free valence. */
function readAnilinoPrefix(text) {
  if (!text.endsWith('anilino')) return null;
  let raw = '';
  for (let i = 0, depth = 0; i < text.length - 'anilino'.length; i++) {
    if (text[i] === '(') depth++;
    else if (text[i] === ')') depth--;
    const locant = !depth && (i === 0 || /[-,]/.test(text[i - 1])) && /^(?:n|1)(?=[-,])/i.exec(text.slice(i));
    if (locant?.[0] === '1') return null;
    raw += locant ? '1' : text[i];
  }
  const prefixes = raw ? parsePrefixNames(raw, false) : [];
  if (!prefixes || prefixes.some(({ loc }) => !Number.isInteger(loc) || loc > 6)) return null;
  const others = prefixes.filter(({ loc }) => loc === 1).map(entry => entry.prefix);
  return others.every(isAminoGroup)
    ? aminoPrefix([
        ringPrefix(
          6,
          true,
          prefixes.filter(({ loc }) => loc !== 1)
        ),
        ...others
      ])
    : null;
}
/* P-62.2.3, P-62.3.1.1, P-66.4.1.2.1.3: an amino group with carbon groups, rings included, or with
   an alkylidene, carbamoyl or carbamimidoyl group: "ciclo-hexilamino", "metil(piridin-2-il)amino",
   "(diaminometilideno)amino", "carbamimidoilamino". */
const COMPOSITE_AMINO_KINDS = new Set([
  'alkylidene',
  'carbamoyl',
  'carbamimidoyl',
  'oxycarbonyl',
  'mononuclearyl',
  'heteroChainyl'
]);
function readCompositeAminoPrefix(text) {
  if (!text.endsWith('amino') || text === 'amino') return null;
  const read = parsePrefixNames(text.slice(0, -'amino'.length), true);
  if (!read || read.some(entry => !entry.unlocated)) return null;
  const trees = read.map(entry => entry.prefix);
  return trees.every(isAminoGroup) ? aminoPrefix(trees) : null;
}
const HALOGEN_PREFIXES = ['fluoro', 'cloro', 'bromo', 'iodo'];
const isAminoGroup = prefix =>
  prefix.kind === 'alkyl' ||
  RING_PREFIX_KINDS.has(prefix.kind) ||
  COMPOSITE_AMINO_KINDS.has(prefix.kind) ||
  isOxoacylGroup(prefix) ||
  isNitroGroupPrefix(prefix) ||
  // P-68.3.1.1.1.5: hidroxiamino, metoxi(metil)amino.
  (prefix.kind === 'chalcogenyl' && ['oxi', 'sulfanil', 'peroxi', 'disulfanil'].includes(prefix.ending)) ||
  [
    'hidroxi',
    'sulfanil',
    'ciano',
    ...HALOGEN_PREFIXES,
    ...Object.values(CARBAMOYL_NAMES),
    'carbamimidoil',
    'carboxi',
    ...OXALIC_PREFIXES,
    ...Object.values(IMIDIC_PREFIXES)
  ].some(name => isPrefix(prefix, name));
/* P-66.4.1.3.1: "carbamimidoil", "N′-etil-N,N-dimetilcarbamimidoil": each prefix with its
   nitrogen locants. */
function readCarbamimidoylPrefix(text) {
  const groups = [[], []];
  let rest = text.slice(0, -'carbamimidoil'.length);
  while (rest) {
    const match = /^-?(n′?(?:,n′?)*)-/i.exec(rest);
    if (!match) return null;
    const locants = match[1].split(',').map(locant => (locant.endsWith('′') ? 1 : 0)),
      after = rest.slice(match[0].length),
      next = nextNitrogenLocant(after),
      read = parsePrefixNames(next < 0 ? after : after.slice(0, next), true);
    if (!read || read.length !== locants.length || read.some(entry => !entry.unlocated)) return null;
    read.forEach((entry, k) => groups[locants[k]].push(entry.prefix));
    rest = next < 0 ? '' : after.slice(next);
  }
  return carbamimidoylPrefix(...groups);
}
/* Where the next prefix with nitrogen locants begins, outside enclosing marks; −1 for none. */
function nextNitrogenLocant(text) {
  for (let i = 0, depth = 0; i < text.length; i++) {
    if (text[i] === '(') depth++;
    else if (text[i] === ')') depth--;
    else if (!depth && /^-n′?(?:,n′?)*-/i.test(text.slice(i))) return i;
  }
  return -1;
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
/* P-29.3.1: "dissilanil", "pentametildissiloxanil", "2,2,2-trimetildissilanil", "trissilan-2-il". */
function readHeteroChainylPrefix(text) {
  const ending = /(?:-(\d+)-)?il$/.exec(text);
  if (!ending) return null;
  for (const chain of heteroChainsEnding(text.slice(0, ending.index) + 'o')) {
    const pair = chainEndPair(chain);
    if (chain.elements.length < 3 && chain.elements.includes('N')) continue;
    if (Boolean(pair) === Boolean(ending[1])) continue;
    const attachment = pair ? pair[0] + 1 : +ending[1],
      body = text.slice(0, ending.index - chain.base.length).replace(/-$/, ''),
      read = body ? parsePrefixNames(body, true) : [];
    if (!read) continue;
    let entries = read;
    if (read.some(entry => entry.unlocated)) {
      const room = heteroChainylRoom({ chain: chain.name, attachment }),
        places = room.flatMap((count, k) => Array(Math.max(0, count)).fill(k + 1));
      if (
        places.length !== read.length ||
        read.some(entry => !entry.unlocated || entry.prefix !== read[0].prefix)
      )
        continue;
      entries = read.map((entry, k) => ({ loc: places[k], prefix: entry.prefix }));
    }
    const prefix = heteroChainylPrefix(
      chain.name,
      attachment,
      entries.map(({ loc, prefix }) => ({ loc, prefix }))
    );
    if (prefix) return prefix;
  }
  return null;
}
/* P-29.3, P-68: "silil", "trimetilsilil", "dimetilfosfanil", "(clorometil)dimetilsilil": the
   groups on the atom, without locants. */
function readMononuclearylPrefix(text) {
  const bond = text.endsWith('ilideno') ? 2 : 1,
    whole = bond === 2 ? text.slice(0, -'ideno'.length) : text;
  for (const entry of MONONUCLEAR_STEMS) {
    if (!whole.endsWith(entry.group)) continue;
    const marked = readStemMark(whole.slice(0, -entry.group.length), entry);
    if (!marked) continue;
    const { before: body, symbol } = marked;
    if (!body) return mononuclearylPrefix(symbol, [], bond);
    const read = parsePrefixNames(body, true);
    if (!read || read.some(item => !item.unlocated)) continue;
    const prefix = mononuclearylPrefix(
      symbol,
      read.map(item => item.prefix),
      bond
    );
    if (prefix) return prefix;
  }
  return null;
}
/* The enclosure that ends a text: [text, what is before it, its content], or null. */
function lastEnclosure(text) {
  if (!text.endsWith(')')) return null;
  for (let at = text.length - 1, depth = 0; at >= 0; at--) {
    if (text[at] === ')') depth++;
    else if (text[at] === '(' && --depth === 0) return [text, text.slice(0, at), text.slice(at + 1, -1)];
  }
  return null;
}
/* P-67.1.4.1.1: "dimetoxifosforil", "hidroxi(metoxi)fosforil", "dimetilfosfinoil",
   "metoxi(metilfosfonoil)": hydroxy and alkoxy groups before the acyl group, which is enclosed when
   it has organyl groups of its own as well. */
function readPhosphorylPrefix(text) {
  const enclosed = lastEnclosure(text),
    acyl = readOxoacylName(enclosed ? enclosed[2] : text);
  if (!acyl) return null;
  const read = body => {
      const entries = body ? parsePrefixNames(body, true) : [];
      return entries?.every(entry => entry.unlocated) ? entries.map(entry => entry.prefix) : null;
    },
    isAdded = prefix =>
      ['hidroxi', 'sulfanil', 'selanil', 'telanil'].some(name => isPrefix(prefix, name)) ||
      prefix.kind === 'chalcogenyl',
    cited = read(enclosed ? enclosed[1] : text.slice(0, acyl.start)),
    own = enclosed ? read(enclosed[2].slice(0, acyl.start)) : [];
  if (!cited || !own || (enclosed && (!own.length || !cited.every(isAdded)))) return null;
  const groups = cited.filter(isAdded),
    organyls = [...own, ...cited.filter(prefix => !isAdded(prefix))],
    { acid, infixes } = acyl;
  if (groups.length + singleInfixes(infixes).length + 1 !== acid.groups) return null;
  // P-67.1.4.1.1.5: outside the enclosing marks only groups on chalcogen atoms are cited.
  if (organyls.some(isAdded) || (!enclosed && groups.length && organyls.length)) return null;
  return phosphorylPrefix(organyls, groups, { element: acid.element, infixes });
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
/* P-26, P-29.3: a phane group, "2,4,6-trioxa-1,7(1),3,5(1,4)-tetrabenzena-heptafan-1⁴-il". */
function readPhaneGroupPrefix(name) {
  if (!name.includes('fan')) return null;
  for (const { prefixText, phane, doubles, triples, attachment } of readPhaneGroups(
    normalizeEnclosingMarks(name)
  )) {
    const prefixes = prefixText ? parsePrefixNames(prefixText.replace(/-$/, ''), false, true) : [];
    if (!prefixes) continue;
    const prefix = phanePrefix(
      phane,
      doubles,
      triples,
      attachment,
      prefixes.map(entry => ({ ...entry, loc: phaneReadLocant(entry.loc) }))
    );
    if (prefix) return prefix;
  }
  return null;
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
