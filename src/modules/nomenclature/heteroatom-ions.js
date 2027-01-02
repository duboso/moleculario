/* P-72 to P-74: the acyclic ions whose charges are all on one unbranched run of like heteroatoms, the parent hydride
   of the name: 1,2,3-trimetiltrissulfan-2-io, tetrametildiazeno-1,2-di-io, etilazanobis(ílio), and the zwitterions
   with both centers there (P-74.1.1), 1,2,2-trimetil-hidrazin-2-io-1-eto. The groups around it are neutral prefixes.
   The ions with a suffix of their own (aminium, amidium, olate, peroxolate…) have none of these names. */
import { norm } from '../constants.js';
import { CHALCOGENS, HALOGENS } from '../elements.js';
import { STANDARD_BONDING_NUMBERS } from './bonding-numbers.js';
import {
  addNameAtom,
  addNameBond,
  addPrefix,
  completePrefixStereodescriptors,
  setBondingNumber,
  validateNamedGraph
} from './graph-builder.js';
import { heteroChainNamed, isAcylAtom, nitrogenChain } from './hetero-chains.js';
import {
  IUPAC_MULTIPLIERS,
  MONONUCLEAR_CATION_STEMS,
  MONONUCLEAR_PARENT_STEMS,
  internalSpelling,
  normalizeEnclosingMarks
} from './lexicon.js';
import { protectStereodescriptors } from './stereodescriptors.js';
import { compareNumberingKeys } from './locants.js';
import { functionalName } from './name-composition.js';
import { citePrefixGroups, comparePrefixes, groupPrefixLocants } from './name-tree.js';
import { createMoleculeView } from './molecule-view.js';
import { chargeSeparatedPrefixAtoms, heavyEdges } from './perception.js';
import { parsePrefixNames } from './prefixes.js';
import { isRingAtom } from './ring-perception.js';
import { describeAlkylidene, describeGroup } from './substituents.js';
import {
  IUPAC_SUFFIX_BY_KIND,
  IUPAC_SUFFIX_FORMS,
  SKELETAL_ION_KINDS,
  suffixNeedsLinkingVowel
} from './suffixes.js';

// P-74.1.1: the order in which the suffixes are cited.
const KINDS = SKELETAL_ION_KINDS,
  LONGEST_RUN = 6;
/* The stems of the hydride of one atom, before its final vowel, and of the runs of two atoms or more. */
const ATOM_STEMS = { ...MONONUCLEAR_PARENT_STEMS, ...MONONUCLEAR_CATION_STEMS };
const NITROGEN_RUNS = [
  'hidrazina',
  'diazeno',
  'triazano',
  'triaz-1-eno',
  'triaz-2-eno',
  'tetraazano',
  'tetraaz-1-eno',
  'tetraaz-2-eno',
  'tetraaz-3-eno'
].map(heteroChainNamed);
const HALOGEN_SET = new Set(HALOGENS),
  isCation = kind => IUPAC_SUFFIX_FORMS[kind].charge > 0;

/* The suffix of a charged atom and how many times it takes it: 2 for two charges on it; null for another state. */
function ionOf({ el, q }, bonds) {
  const count = Math.abs(q),
    change = bonds - STANDARD_BONDING_NUMBERS[el],
    kind = KINDS.find(own => {
      const { charge, bondChange } = IUPAC_SUFFIX_FORMS[own];
      return charge * count === q && bondChange * count === change;
    });
  return kind && count <= 2 ? { kind, count } : null;
}
/* The name; undefined for another structure. */
export function nameHeteroatomIon(input, namer) {
  const view = createMoleculeView(input);
  if (!view) return undefined;
  const { atoms, adj, heavy, hydrogenCount } = view,
    separated = chargeSeparatedPrefixAtoms(view),
    charged = heavy.filter(atom => atoms[atom].q && !separated.has(atom));
  if (!charged.length) return undefined;
  const { el } = atoms[charged[0]],
    run = runOf(charged[0]);
  if (!ATOM_STEMS[el] || !run || !charged.every(atom => run.includes(atom))) return undefined;
  if (run.some(atom => separated.has(atom) || isRingAtom(atom, adj, atoms))) return undefined;
  const outer = atom => heavyEdges(atom, adj, atoms).filter(edge => !run.includes(edge.i)),
    bondsOf = atom => adj[atom].reduce((sum, edge) => sum + edge.o, 0) + hydrogenCount(atom),
    orders = run.slice(1).map((atom, k) => adj[atom].find(edge => edge.i === run[k]).o);
  if (run.some(atom => outer(atom).some(edge => !isPlainNeighbor(atom, edge)))) return undefined;
  const ions = run.map(atom => (atoms[atom].q ? ionOf(atoms[atom], bondsOf(atom)) : undefined));
  if (ions.includes(null)) return undefined;
  if (run.some((atom, k) => !ions[k] && bondsOf(atom) !== STANDARD_BONDING_NUMBERS[el])) return undefined;
  if (hasSuffixOfItsOwn()) return undefined;
  const readings = [false, true].map(reversed => describe(reversed)).filter(Boolean);
  if (!readings.length) return undefined;
  const { text } = readings.reduce((low, item) => (compareNumberingKeys(item.key, low.key) < 0 ? item : low));
  return text ?? undefined;

  /* The run of like atoms through `start`, from one end to the other; null when it is branched. */
  function runOf(start) {
    const links = atom => adj[atom].filter(edge => atoms[edge.i].el === el).map(edge => edge.i),
      members = [start];
    for (const atom of members)
      for (const next of links(atom)) if (!members.includes(next)) members.push(next);
    if (members.length > LONGEST_RUN || members.some(atom => links(atom).length > 2)) return null;
    const end = members.find(atom => links(atom).length < 2);
    if (end === undefined) return null;
    const path = [end];
    for (const atom of path) for (const next of links(atom)) if (!path.includes(next)) path.push(next);
    return path;
  }
  /* A group that a prefix cites: a carbon group, a halogen, or one on O, S or N that makes no longer parent. */
  function isPlainNeighbor(atom, { i, o }) {
    if (atoms[i].el === 'C') return o <= 3;
    if (o !== 1) return false;
    if (HALOGEN_SET.has(atoms[i].el) || separated.has(i)) return true;
    return (
      [...CHALCOGENS, 'N'].includes(atoms[i].el) &&
      heavyEdges(i, adj, atoms).every(edge => edge.i === atom || (edge.o === 1 && atoms[edge.i].el === 'C'))
    );
  }
  function hasSuffixOfItsOwn() {
    const kinds = new Set(ions.filter(Boolean).map(({ kind }) => kind)),
      cationic = [...kinds].every(isCation),
      anionic = ![...kinds].some(isCation);
    // P-73.1.2.1: the cation of a hydrazide or hydrazonamide (benzo-hidrazid-N′-io).
    if (el === 'N' && kinds.has('ium') && cationic)
      if (run.some(atom => outer(atom).some(({ i }) => isAcylAtom(i, view) || hasNitrogen(i, atom))))
        return true;
    if (run.length === 1) {
      const [{ i: carbon, o } = {}] = outer(run[0]).filter(edge => edge.o > 1);
      if (kinds.has('ylium')) return ions[0].count === 1;
      if (el !== 'N') return o !== 3;
      // P-73.1.2.1: (1-hidroxietilideno)di(metil)azânio, whose neutral form is an imidic acid.
      return !(
        kinds.has('ium') &&
        o === 2 &&
        heavyEdges(carbon, adj, atoms).some(edge => edge.o === 1 && CHALCOGENS.includes(atoms[edge.i].el))
      );
    }
    // P-63.4, P-72.2.2.2.2: peroxolates and their analogues, and the cations of peroxols.
    return run.length === 2 && CHALCOGENS.includes(el) && (anionic || kinds.has('ylium'));
  }
  function hasNitrogen(carbon, from) {
    return adj[carbon].some(edge => edge.i !== from && atoms[edge.i].el === 'N');
  }
  function describe(reversed) {
    const path = reversed ? run.slice().reverse() : run,
      own = reversed ? ions.slice().reverse() : ions,
      base = runBase(el, reversed ? orders.slice().reverse() : orders);
    if (!base) return null;
    const entries = path.flatMap((atom, k) =>
      outer(atom).map(edge => ({ prefix: describeEdge(atom, edge), loc: k + 1 }))
    );
    if (!entries.every(({ prefix }) => prefix?.text)) return null;
    const locantsOf = kinds =>
        own.flatMap((ion, k) => (kinds.includes(ion?.kind) ? Array(ion.count).fill(k + 1) : [])),
      parts = KINDS.map(kind => ({ kind, locants: locantsOf([kind]) })).filter(
        ({ locants }) => locants.length
      ),
      zwitterion = new Set(parts.map(({ kind }) => isCation(kind))).size > 1,
      triple = path.flatMap((atom, k) =>
        outer(atom)
          .filter(edge => edge.o === 3)
          .map(() => k + 1)
      ),
      hydrogens = path.reduce((sum, atom) => sum + hydrogenCount(atom), 0),
      // P-14.3.4.5: all the places have the same group; a zwitterion cites its locants all the same.
      unlocated =
        path.length === 1 ||
        (!zwitterion && !hydrogens && new Set(entries.map(({ prefix }) => prefix)).size === 1);
    if (
      triple.length > 1 ||
      (triple.length && entries.filter(({ prefix }) => /ilideno$/.test(prefix.text)).length > 1)
    )
      return null;
    const sorted = entries.slice().sort((a, b) => comparePrefixes(a.prefix, b.prefix) || a.loc - b.loc),
      cited = citePrefixGroups(groupPrefixLocants(entries), unlocated),
      ending = suffixesText(base, parts, path.length > 1);
    if (cited === null || ending === null) return null;
    return {
      // P-73.5.2, P-72.5.2, P-74.1.1: the lowest locants to the anionic centers of a zwitterion, else to all; then to
      // those cited last; then to the prefixes.
      key: [
        zwitterion ? locantsOf(['ide', 'uide']) : locantsOf(KINDS),
        locantsOf([parts.at(-1).kind]),
        locantsOf(KINDS),
        base.doubles,
        entries.map(({ loc }) => loc).sort((a, b) => a - b),
        sorted.map(({ loc }) => loc)
      ],
      text:
        (triple.length ? cited.replace('ilideno', 'ilidino') : cited) +
        (cited && !unlocated && /^\d/.test(ending) ? '-' : '') +
        ending
    };
  }
  // A group with a triple bond is described as one with a double bond, "-ilideno" for "-ilidino" (P-29.2).
  function describeEdge(atom, { i, o }) {
    const from = new Set([atom]);
    if (o === 1) return describeGroup(i, atom, from, adj, atoms, namer);
    if (o === 2) return describeAlkylidene(i, atom, from, adj, atoms, namer);
    const doubled = adj.slice();
    doubled[i] = adj[i].map(edge => (edge.i === atom ? { ...edge, o: 2 } : edge));
    return describeAlkylidene(i, atom, from, doubled, atoms, namer);
  }
}
/* The hydride of a run of atoms joined by bonds of these orders: {base, vowel, doubles}, or null. */
function runBase(el, orders) {
  if (el === 'N' && orders.length) {
    const chain = nitrogenChain(orders, { group: true });
    return NITROGEN_RUNS.includes(chain) ? chain : null;
  }
  const stem = ATOM_STEMS[el];
  if (!stem || orders.some(order => order !== 1)) return null;
  return {
    base: (orders.length ? IUPAC_MULTIPLIERS[orders.length + 1] : '') + stem,
    vowel: 'o',
    doubles: []
  };
}
/* P-74.1.1: "hidrazin-2-io-1-eto", "hidrazina-1,1-bis(ilio)", "azanobis(ilio)". */
function suffixesText({ base, vowel }, parts, located) {
  let text = base;
  for (const [k, { kind, locants }] of parts.entries()) {
    const spelling = IUPAC_SUFFIX_BY_KIND[kind][locants.length];
    if (!spelling) return null;
    if (!k && suffixNeedsLinkingVowel(spelling)) text += vowel;
    text += located ? `-${locants.join(',')}-${spelling}` : spelling;
  }
  return text;
}

/* ---------------------------------------------------------------- reading */

const RUNS = [
    ...Object.keys(ATOM_STEMS).flatMap(el =>
      Array.from({ length: LONGEST_RUN }, (_, k) => ({
        el,
        orders: Array(k).fill(1),
        ...runBase(el, Array(k).fill(1))
      }))
    ),
    ...NITROGEN_RUNS.map(chain => ({
      el: 'N',
      orders: chain.elements.slice(1).map((_, k) => (chain.doubles.includes(k + 1) ? 2 : 1)),
      base: chain.base,
      vowel: chain.vowel
    }))
  ].filter(({ base }) => base),
  SPELLINGS = new Map(
    KINDS.flatMap(kind =>
      [1, 2, 3, 4].map(count => [IUPAC_SUFFIX_BY_KIND[kind][count], { kind, count }]).filter(([word]) => word)
    )
  );
const escaped = word => word.replace(/[()]/g, '\\$&'),
  anyOf = words =>
    [...new Set(words)]
      .sort((a, b) => b.length - a.length)
      .map(escaped)
      .join('|'),
  SPELLING = `(${anyOf(SPELLINGS.keys())})`,
  NAME = new RegExp(
    `^(|.*?[a-z)\\]}-])(${anyOf(RUNS.map(({ base }) => base))})([ao]?)(?:-([\\d,]+)-)?${SPELLING}(?:-([\\d,]+)-${SPELLING})?$`
  );
/* Name reader; undefined for another name. */
export function readHeteroatomIon(source, parseName) {
  const text = normalizeEnclosingMarks(internalSpelling(norm(protectStereodescriptors(source.trim())))),
    [, groups, base, vowel, firstLocants, first, secondLocants, second] = NAME.exec(text) ?? [];
  if (!first) return undefined;
  const run = RUNS.find(item => item.base === base),
    size = run.orders.length + 1,
    parts = [[first, firstLocants], ...(second ? [[second, secondLocants]] : [])].map(([word, locants]) => ({
      ...SPELLINGS.get(word),
      locants: locants
        ? locants.split(',').map(Number)
        : size === 1
          ? Array(SPELLINGS.get(word).count).fill(1)
          : []
    }));
  // The other names of one ion are read by the substitutive grammar.
  if (vowel !== (suffixNeedsLinkingVowel(first) ? run.vowel : '') || Boolean(firstLocants) !== size > 1)
    return undefined;
  if (
    parts.some(({ count, locants }) => locants.length !== count || locants.some(loc => loc < 1 || loc > size))
  )
    return undefined;
  const triple = groups.includes('ilidino'),
    prefixes = groups
      ? parsePrefixNames(groups.replace('ilidino', 'ilideno').replace(/-$/, ''), parseName, true)
      : [];
  if (!prefixes) return undefined;
  const graph = { atoms: [], bonds: [] },
    bonds = run.orders.map((order, k) => order + (run.orders[k - 1] ?? 0)),
    rooms = Array.from(
      { length: size },
      (_, k) => STANDARD_BONDING_NUMBERS[run.el] - (bonds[k] ?? run.orders[k - 1] ?? 0)
    );
  for (let k = 0; k < size; k++) addNameAtom(graph, run.el);
  run.orders.forEach((order, k) => addNameBond(graph, k, k + 1, order));
  for (const { kind, locants } of parts)
    for (const loc of locants) {
      const { charge, bondChange } = IUPAC_SUFFIX_FORMS[kind],
        atom = graph.atoms[loc - 1];
      if (atom.q * charge < 0) return undefined;
      atom.q += charge;
      rooms[loc - 1] += bondChange;
    }
  if (rooms.some(room => room < 0)) return undefined;
  const places = locatedPrefixes(prefixes, rooms);
  if (!places) return undefined;
  for (const { prefix, loc } of places) addPrefix(graph, loc - 1, prefix, parseName);
  if (triple) {
    const bond = graph.bonds.find(({ a, b, o }) => o === 2 && a < size !== b < size);
    if (!bond) return undefined;
    bond.o = 3;
  }
  rooms.forEach((room, k) => {
    if (graph.atoms[k].q) setBondingNumber(graph, k, room + (bonds[k] ?? run.orders[k - 1] ?? 0));
  });
  return functionalName(completePrefixStereodescriptors(validateNamedGraph(graph)));
}
/* The prefixes with their locants; those cited without them are one group that fills every place (P-14.3.4.5). */
function locatedPrefixes(prefixes, rooms) {
  if (!prefixes.hasUnlocated || rooms.length === 1) return prefixes;
  const places = rooms.flatMap((room, k) => Array(room).fill(k + 1));
  if (new Set(prefixes.map(({ prefix }) => prefix)).size !== 1 || prefixes.length !== places.length)
    return null;
  return prefixes.map(({ prefix }, k) => ({ prefix, loc: places[k] }));
}
