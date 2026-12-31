/* The substituted toluenes (P-22.1.3) and anisoles (P-34.1.1.4) of general nomenclature: 2-nitrotolueno, for
   1-metil-2-nitrobenzeno; 4-cloroanisol, for 1-cloro-4-metoxibenzeno. Both parents take only the prefixes of the groups
   that are never suffixes (P-15.1.8.2.2), on the ring and on the methyl group, whose position is α (α-clorotolueno).
   Both ways go through the description of the substituted benzene. */
import { substitutiveOrigin } from './graph-builder.js';
import { IUPAC_STEMS, localizePortugueseSpelling } from './lexicon.js';
import {
  alkylPrefix,
  chalcogenylPrefix,
  citePrefixGroups,
  comparePrefixes,
  groupPrefixLocants,
  HALOGENYL_GROUPS
} from './name-tree.js';
import { parsePrefixNames } from './prefixes.js';
import { namedGraphsEquivalent } from './verification.js';

const SIMPLE_GROUPS = new Set([
    ...['fluoro', 'cloro', 'bromo', 'iodo', 'azido', 'nitro', 'nitroso', 'isociano'],
    ...['isocianato', 'isotiocianato', 'isoselenocianato', 'isotelurocianato'],
    ...Object.keys(HALOGENYL_GROUPS)
  ]),
  CHALCOGEN_ENDINGS = new Set(['oxi', 'sulfanil', 'selanil', 'telanil']),
  // Metanossulfinil, propano-2-sulfonil, etanosselenonil.
  ALKANESULFONYL = new RegExp(
    `^(?:${Object.values(IUPAC_STEMS).join('|')})ano(?:-\\d+-)?(?:sulf|selen|telur)[io]nil$`
  ),
  RING_SIZE = 6,
  ALPHA = 'α',
  WRITTEN_ALPHA = /(?<=^|[-,])(?:α|alfa)(?=[-,])/g;

const isAlkyl = group =>
  group.kind === 'alkyl' &&
  !group.isotopes &&
  !group.stereo.length &&
  !group.doubles.length &&
  !group.triples.length &&
  group.prefixes.every(({ prefix }) => isAlkyl(prefix));
function isAllowed(prefix) {
  if (prefix.isotopes) return false;
  if (prefix.kind === 'simple') return SIMPLE_GROUPS.has(prefix.name);
  if (prefix.kind === 'chalcogenyl') return CHALCOGEN_ENDINGS.has(prefix.ending) && isAlkyl(prefix.group);
  return prefix.kind === 'acyl' && ALKANESULFONYL.test(prefix.name);
}
/* CH₃–, with or without groups on it. */
const isMethyl = group =>
  group.kind === 'alkyl' && group.length === 1 && !group.isotopes && !group.stereo.length;
/* The group on benzene that makes each parent: `methylOf`, the methyl group in a prefix that is such a group, or null;
   `groupWith`, the prefix with this methyl group. */
const PARENTS = {
  tolueno: { methylOf: prefix => (isMethyl(prefix) ? prefix : null), groupWith: methyl => methyl },
  anisol: {
    methylOf: prefix =>
      prefix.kind === 'chalcogenyl' && prefix.ending === 'oxi' && !prefix.isotopes && isMethyl(prefix.group)
        ? prefix.group
        : null,
    groupWith: methyl => chalcogenylPrefix(methyl, 'oxi')
  }
};
const NAME = new RegExp(`^(.+)(${Object.keys(PARENTS).join('|')})$`);
/* The ways to see a substituted benzene as a parent, one for each group that can make it, with the prefixes on the
   methyl group and those on the ring, all of groups the parent takes: [{at, side: [prefix], ring: [{loc, prefix}]}]. */
function divisions(graph, parentName) {
  const { description } = substitutiveOrigin(graph) ?? {};
  if (!description) return [];
  const { parent, suffix, prefixes } = description,
    isBenzene =
      parent.aromatic &&
      parent.length === RING_SIZE &&
      !parent.hetero &&
      !parent.fused &&
      !parent.system &&
      !parent.phane &&
      !parent.assembly;
  if (!isBenzene || suffix.kind || suffix.skeletalIons.length) return [];
  return prefixes.flatMap((entry, k) => {
    const methyl = PARENTS[parentName].methylOf(entry.prefix);
    if (!methyl) return [];
    const side = methyl.prefixes.map(({ prefix }) => prefix),
      ring = prefixes.filter((_, other) => other !== k),
      groups = [...side, ...ring.map(({ prefix }) => prefix)];
    return groups.length && groups.every(isAllowed) ? [{ at: entry.loc, side, ring }] : [];
  });
}
/* The structure of 2-nitrotolueno or α-cloroanisol; null when the name is not of a structure, or has a group that the
   parent does not take; undefined for another name. */
export function readTolueneOrAnisole(text, parseName) {
  const [, cited, parentName] = NAME.exec(text) ?? [];
  if (!cited) return undefined;
  // The group of the parent is on the atom 1 of the ring, whose number stands for α in the reading of the prefixes.
  if (/(?:^|[-,])1[-,]/.test(cited)) return null;
  const prefixes = parsePrefixNames(cited.replace(WRITTEN_ALPHA, '1'), parseName);
  if (!prefixes) return null;
  const side = prefixes.filter(({ loc }) => loc === 1),
    ring = prefixes.filter(({ loc }) => loc !== 1),
    methyl = alkylPrefix(1, 1, side),
    group = methyl && PARENTS[parentName].groupWith(methyl),
    benzene = group && citePrefixGroups(groupPrefixLocants([{ loc: 1, prefix: group }, ...ring])),
    graph = benzene && parseName(benzene + 'benzeno');
  return graph && divisions(graph, parentName).some(({ at }) => at === 1) ? graph : null;
}
function compareLocants(left, right) {
  for (let k = 0; k < left.length; k++) if (left[k] !== right[k]) return left[k] - right[k];
  return 0;
}
/* The prefixes of a division, with the locants counted from its group in one direction, and these locants. */
function numbered({ at, side, ring }, direction) {
  const located = [...ring]
      .sort((a, b) => comparePrefixes(a.prefix, b.prefix))
      .map(({ loc, prefix }) => ({
        prefix,
        loc: ((RING_SIZE + direction * (loc - at)) % RING_SIZE) + 1
      })),
    // The locants of equal prefixes are cited in ascending order.
    inOrder = [...groupPrefixLocants(located).values()].flatMap(list => list.sort((a, b) => a - b));
  return {
    entries: [...side.map(prefix => ({ prefix, loc: ALPHA })), ...located],
    inOrder,
    together: [...inOrder].sort((a, b) => a - b)
  };
}
/* The name as a toluene or an anisole of the compound with this preferred name, or null. The group of the parent is on
   the atom 1; the other prefixes take the lowest locants together, then in the order of citation (P-31.1.4). */
export function tolueneOrAnisoleName(name, parseName) {
  if (!name.endsWith('benzeno')) return null;
  const graph = parseName(name);
  if (!graph) return null;
  for (const parentName of Object.keys(PARENTS)) {
    const [chosen] = divisions(graph, parentName)
      .flatMap(division => [1, -1].map(direction => numbered(division, direction)))
      .sort((a, b) => compareLocants(a.together, b.together) || compareLocants(a.inOrder, b.inOrder));
    if (!chosen) continue;
    const prefixes = citePrefixGroups(groupPrefixLocants(chosen.entries)),
      read = prefixes && readTolueneOrAnisole(prefixes + parentName, parseName);
    if (read && namedGraphsEquivalent(graph, read)) return localizePortugueseSpelling(prefixes + parentName);
  }
  return null;
}
