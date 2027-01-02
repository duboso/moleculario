import { norm } from '../constants.js';
import { addNameAtom, addNameBond, addPrefix, validateNamedGraph } from './graph-builder.js';
import { internalSpelling } from './lexicon.js';
import { composedOf, copyAt } from './name-composition.js';
import {
  isAminoNitrogen,
  isSulfurAcyl,
  hydrazineParentAtoms,
  skeletalRingHeteroatoms,
  hasHeteroMultipleBond,
  heavyEdges
} from './perception.js';
import { analyzeCharacteristicGroups } from './substitutive.js';
import { describeAlkyl, describeGroup } from './substituents.js';
import { enclose } from './name-tree.js';
import { parsePrefixNames } from './prefixes.js';
import { appendGraph, namePolyvalentGroup, readPolyvalentGroup } from './multiplicative.js';
/* P-68.3.1.1.1: hydroxylamine, H2N-OH, a functional parent compound that is substituted on its
   oxygen, exceptionally, with the locant O (O-metilhidroxilamina), and thiohydroxylamine, H2N-SH, with
   S (S-metil(tio-hidroxilamina), P-68.3.1.1.1.6). With a carbon group on the nitrogen the compound is
   an amine (N-metoximetanamina), and beside a senior class or parent the group is a prefix
   (amino-oxi). P-41: it ranks with the nitrogen compounds, after the nitrogen heterocycles,
   the polyazanes, hydrazines and diazenes, and before every other parent hydride. */
const PARENTS = Object.freeze({ O: 'hidroxilamina', S: 'tiohidroxilamina' });

/* P-68.3.1.1.1.4: the suffixes that hydroxylamine takes, exceptionally, on its oxygen atom, by the
   atoms of the group: [element, attached to, bond order], the first on the oxygen atom. */
const O_SUFFIXES = Object.freeze({
  'ácido hidroxilamina-O-carboxilico': [
    ['C', -1, 1],
    ['O', 0, 2],
    ['O', 0, 1]
  ],
  'hidroxilamina-O-carboxamida': [
    ['C', -1, 1],
    ['O', 0, 2],
    ['N', 0, 1]
  ],
  'ácido hidroxilamina-O-sulfonico': [
    ['S', -1, 1],
    ['O', 0, 2],
    ['O', 0, 2],
    ['O', 0, 1]
  ]
});
/* The name with one of those suffixes of a compound without other groups, or null. */
function suffixedName({ atoms, adj, heavy }, { chalcogen, nitrogen }) {
  if (atoms[chalcogen].el !== 'O' || heavy.some(atom => atoms[atom].q)) return null;
  const root = heavyEdges(chalcogen, adj, atoms).find(edge => edge.i !== nitrogen).i,
    textOf = edges =>
      edges
        .map(({ el, o }) => el + o)
        .sort()
        .join(),
    own = heavyEdges(root, adj, atoms).filter(edge => edge.i !== chalcogen),
    found = textOf(own.map(({ i, o }) => ({ el: atoms[i].el, o })));
  return (
    Object.entries(O_SUFFIXES).find(
      ([, [[element], ...others]]) =>
        atoms[root].el === element &&
        heavy.length === others.length + 3 &&
        found === textOf(others.map(([el, , o]) => ({ el, o })))
    )?.[0] ?? null
  );
}
/* Name reader of those names; undefined for another. */
export function readSuffixedHydroxylamine(source) {
  const text = internalSpelling(norm(source.trim())),
    [, structure] = Object.entries(O_SUFFIXES).find(([name]) => norm(name) === text) ?? [];
  if (!structure) return undefined;
  const graph = { atoms: [], bonds: [] },
    oxygen = addNameAtom(graph, 'O'),
    own = [];
  addNameBond(graph, addNameAtom(graph, 'N'), oxygen);
  for (const [element, at, order] of structure) {
    const atom = addNameAtom(graph, element);
    addNameBond(graph, at < 0 ? oxygen : own[at], atom, order);
    own.push(atom);
  }
  return composedOf(validateNamedGraph(graph), [
    { text: PARENTS.O, atoms: [1, oxygen] },
    { text: text.slice(text.indexOf(PARENTS.O) + PARENTS.O.length + 1), atoms: own }
  ]);
}
/* The name of the compound as a derivative of hydroxylamine; null when it is one that has no name
   here (with two of these groups: O,O′-(etano-1,2-di-il)bis(hidroxilamina)); undefined when it is
   not one. */
export function nameHydroxylamine(view, namer) {
  const { atoms, adj, heavy } = view,
    neighbors = atom => heavyEdges(atom, adj, atoms),
    groups = heavy.flatMap(chalcogen => {
      if (!PARENTS[atoms[chalcogen].el] || atoms[chalcogen].q) return [];
      const nitrogen = neighbors(chalcogen).find(
        edge => isAminoNitrogen(edge.i, chalcogen, adj, atoms) && neighbors(edge.i).length === 1
      )?.i;
      return nitrogen === undefined ? [] : [{ chalcogen, nitrogen }];
    });
  if (!groups.length) return undefined;
  const [{ chalcogen, nitrogen }] = groups,
    others = neighbors(chalcogen).filter(edge => edge.i !== nitrogen);
  if (!others.length) return PARENTS[atoms[chalcogen].el];
  const suffixed = suffixedName(view, { chalcogen, nitrogen });
  if (suffixed) return suffixed;
  // P-68.3.1.1.1.4: with groups on its nitrogen atoms the carboxamide of hydroxylamine is not provided, nor
  // is it an amine.
  if (
    others.length === 1 &&
    atoms[others[0].i].el === 'C' &&
    neighbors(others[0].i).some(edge => edge.o === 2 && atoms[edge.i].el !== 'C') &&
    neighbors(others[0].i).some(edge => edge.o === 1 && atoms[edge.i].el === 'N')
  )
    return null;
  const principal = analyzeCharacteristicGroups(view)?.principal;
  if (!principal || principal.kind) return undefined;
  if (
    skeletalRingHeteroatoms(view).some(atom => atoms[atom].el === 'N') ||
    hydrazineParentAtoms(view) ||
    heavy.some(atom => atoms[atom].el === 'N' && adj[atom].some(edge => atoms[edge.i].el === 'N'))
  )
    return undefined;
  const joined = nameJoinedHydroxylamines(view, groups, namer);
  if (joined) return joined;
  // P-68.3.1.1.1.2: O-(metanossulfonil)hidroxilamina.
  const sulfonyl = others.length === 1 && isSulfurAcyl(others[0].i, chalcogen, adj, atoms);
  if (
    groups.length > 1 ||
    others.length > 1 ||
    others[0].o !== 1 ||
    (atoms[others[0].i].el !== 'C' && !(sulfonyl && atoms[chalcogen].el === 'O'))
  )
    return null;
  // An acyl group makes a pseudoketone: (amino-oxi)(fenil)metanona, not O-benzoilhidroxilamina.
  if (!sulfonyl && adj[others[0].i].some(edge => edge.o > 1 && atoms[edge.i].el !== 'C')) return null;
  const blocked = new Set([chalcogen, nitrogen]),
    group = sulfonyl
      ? describeGroup(others[0].i, chalcogen, blocked, adj, atoms, namer)
      : describeAlkyl(others[0].i, blocked, adj, atoms, namer);
  if (!group) return null;
  const cited = group.compound || /\d/.test(group.text) ? enclose(group.text) : group.text;
  return atoms[chalcogen].el === 'O' ? `O-${cited}${PARENTS.O}` : `S-${cited}(${PARENTS.S})`;
}
/* P-68.3.1.1.1.2, P-15.3: two hydroxylamines joined by one group, O,O′-(etano-1,2-di-il)bis(hidroxilamina); null for
   any other structure. */
function nameJoinedHydroxylamines(view, groups, namer) {
  const { atoms, adj, heavy } = view;
  if (groups.length !== 2 || groups.some(({ chalcogen }) => atoms[chalcogen].el !== 'O')) return null;
  const roots = groups.map(
      ({ chalcogen, nitrogen }) => heavyEdges(chalcogen, adj, atoms).find(edge => edge.i !== nitrogen)?.i
    ),
    own = new Set(groups.flatMap(({ chalcogen, nitrogen }) => [chalcogen, nitrogen]));
  if (roots.some(root => atoms[root]?.el !== 'C' || hasHeteroMultipleBond(root, adj, atoms))) return null;
  const group = namePolyvalentGroup(
    heavy.filter(atom => !own.has(atom)),
    roots,
    view,
    namer
  )?.name;
  return group ? `O,O′-${/\d/.test(group) ? enclose(group) : group}bis(${PARENTS.O})` : null;
}
/* Name reader of nameJoinedHydroxylamines; undefined for another name. */
function readJoinedHydroxylamines(s, parseName) {
  const [, text] = /^o,o′-(.+)bis\(hidroxilamina\)$/.exec(s) ?? [];
  if (!text) return undefined;
  const group = readPolyvalentGroup(text, parseName);
  if (group?.valences.length !== 2) return null;
  const { graph, valences } = group,
    unit = parseName(PARENTS.O),
    oxygen = unit.atoms.findIndex(({ el }) => el === 'O'),
    centralGroup = { ...graph, atoms: [...graph.atoms], bonds: [...graph.bonds] },
    copies = valences.map(valence => {
      const offset = appendGraph(graph, unit);
      addNameBond(graph, valence, offset + oxygen);
      return copyAt(unit, offset);
    });
  return composedOf(validateNamedGraph(graph), [
    {
      text: 'o,o′-' + text,
      atoms: centralGroup.atoms.map((_, i) => i),
      inside: { text, copies: [copyAt(centralGroup, 0)] }
    },
    { text: PARENTS.O, copies }
  ]);
}
/* Name reader: hydroxylamine or thiohydroxylamine, with prefixes on its nitrogen, N, and on its
   chalcogen, O or S (O-etil-N-fenilhidroxilamina, a name of general nomenclature). */
export function readHydroxylamineName({ s, stereo, nitrogenPrefixes, esterOrganyls, oxide }, parseName) {
  const joined = readJoinedHydroxylamines(s, parseName);
  if (joined !== undefined) return stereo.length || nitrogenPrefixes.length ? null : joined;
  const match = /^(.*?)-?(\()?(tio)?hidroxilamina(\))?$/.exec(s);
  if (!match || Boolean(match[2]) !== Boolean(match[4])) return undefined;
  if (stereo.length || esterOrganyls.length || oxide) return null;
  const element = match[3] ? 'S' : 'O',
    graph = { atoms: [], bonds: [] },
    nitrogen = addNameAtom(graph, 'N'),
    chalcogen = addNameAtom(graph, element);
  addNameBond(graph, nitrogen, chalcogen);
  for (const { loc, prefix } of nitrogenPrefixes) {
    if (loc !== 'N') return null;
    addPrefix(graph, nitrogen, prefix, parseName);
  }
  const parent = [nitrogen, chalcogen],
    word = PARENTS[element];
  if (!match[1]) return composedOf(graph, nitrogenPrefixes.length ? null : [{ text: word, atoms: parent }]);
  const located = /^([os])-(.+)$/.exec(match[1]);
  if (located?.[1].toUpperCase() !== element) return null;
  const read = parsePrefixNames(located[2], parseName, true);
  if (read?.length !== 1) return null;
  const first = graph.atoms.length;
  addPrefix(graph, chalcogen, read[0].prefix, parseName);
  if (nitrogenPrefixes.length) return graph;
  return composedOf(graph, [
    { text: match[1], atoms: graph.atoms.map((_, i) => i).slice(first) },
    { text: word, atoms: parent }
  ]);
}
