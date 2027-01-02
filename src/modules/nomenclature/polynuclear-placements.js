import { CHALCOGENS } from '../elements.js';
import { HALIDE_WORDS } from './acyl-halide-groups.js';
import { CYANATES, isHydroxyl } from './oxoacid-centers.js';
import { isPeroxyPair, peroxyInfix } from './peroxy-groups.js';
import { centerLocant, groupPlaces, linkLocant } from './polynuclear-centers.js';
/* P-67.2.2: where the atoms and groups that the name of a polynuclear acid cites can be. A name is good when they can be
   in one way only, so that the name tells the structure: its locants are those without which there would be more.

   A structure is {centers: [{doubles: [key], groups: [{key, on}]}], links: [key]}, the keys of oxoacid-centers.js, and
   `on` what an -OH group or an analogue bears: 'H', '-' (its charge) or the text of an organyl group. */

const GROUPS = [...Object.keys(HALIDE_WORDS), ...Object.values(CYANATES), 'amide', 'hydrazide'];
/* What a replacement prefix can be in place of: =O (double), -OH (group), -O- (link). */
function placesOf(key) {
  if (CHALCOGENS.includes(key)) return ['double', 'group', 'link'];
  if (isPeroxyPair(key)) return ['group', 'link'];
  if (key === 'imide') return ['double', 'link'];
  return GROUPS.includes(key) ? ['group'] : key === 'hydrazone' ? ['double'] : [];
}
/* The keys that an infix or prefix means: that of a pair tells its two atoms, and not their order. */
const keysMeant = key => {
  const reverse = isPeroxyPair(key) && key.split('-').reverse().join('-');
  return reverse && reverse !== key && peroxyInfix(reverse) === peroxyInfix(key) ? [key, reverse] : [key];
};
/* The text of a structure, the same from both ends. In an ion without hydrogen atoms the chalcogen atoms of a center
   share its charges and double bonds (P-72.2.2.2.1.1). */
function textOf({ centers, links }) {
  const texts = centers.map(({ doubles, groups }) => {
      const isIon = groups.some(({ on }) => on === '-') && !groups.some(({ on }) => on === 'H'),
        shared = isIon ? groups.filter(({ on }) => on === '-').map(({ key }) => key) : [];
      return [
        [...doubles, ...shared].sort().join(),
        groups
          .filter(({ on }) => !isIon || on !== '-')
          .map(({ key, on = '' }) => key + ':' + on)
          .sort()
          .join()
      ].join('/');
    }),
    turned = key => (isPeroxyPair(key) ? key.split('-').reverse().join('-') : key),
    textFrom = (list, joined) => list.map((text, k) => text + '|' + (joined[k] ?? '')).join('|');
  return [
    textFrom(texts, links),
    textFrom(texts.slice().reverse(), links.slice().reverse().map(turned))
  ].sort()[0];
}
/* The different structures of a name, by the parts it cites, each with the locant `loc` or null:
     polyacid, count   the acid and how many central atoms it has
     replaced          [{key, loc}] of the replacement prefixes, and of the class words of a halide, amide or hydrazide
     derivative        whether the class words take every place of an -OH group
     letters           [{key, loc}] of the acid groups of an acid, by its class word; null when it has
                       none and its prefixes have no locants, so that they would not tell either
     organyls          [{on, key (null without a letter), loc}] of an ester
     hydrogens         [{loc}] of a partial ester or an anion, and charged, whether the groups left are ions. */
export function placements(cited) {
  const { polyacid, count, replaced, derivative = false, charged = false } = cited,
    { letters = [], organyls = [], hydrogens = [] } = cited;
  const { acid, hypo } = polyacid,
    each = Array.from({ length: count }, (_, k) => k),
    locantOf = k => centerLocant(hypo, k);
  let found = [
    { centers: each.map(() => ({ doubles: [], groups: [] })), links: Array(hypo ? 0 : count - 1).fill(null) }
  ];
  /* Every structure with one more change made in each of the ways that `ways` gives. */
  const advance = ways => {
    const byPlace = new Map();
    for (const structure of found)
      for (const next of ways(structure)) byPlace.set(JSON.stringify(next), next);
    found = [...byPlace.values()];
  };
  const withCenter = ({ centers, links }, k, change) => ({
    centers: centers.map((center, n) => (n === k ? { ...center, ...change(center) } : center)),
    links
  });
  for (const { key: told, loc } of replaced)
    advance(structure =>
      keysMeant(told).flatMap(key =>
        placesOf(key).flatMap(place =>
          place === 'link'
            ? structure.links.flatMap((link, k) =>
                link === null && (loc === null || loc === linkLocant(k))
                  ? [{ ...structure, links: structure.links.map((own, n) => (n === k ? key : own)) }]
                  : []
              )
            : each
                .filter(k => loc === null || loc === locantOf(k))
                .flatMap(k => {
                  const { doubles, groups } = structure.centers[k];
                  if (place === 'double')
                    return doubles.length < acid.doubles
                      ? [withCenter(structure, k, () => ({ doubles: [...doubles, key].sort() }))]
                      : [];
                  return groups.length < groupPlaces(polyacid, count, k)
                    ? [withCenter(structure, k, () => ({ groups: [...groups, { key }].sort(byKey) }))]
                    : [];
                })
        )
      )
    );
  if (derivative)
    found = found.filter(({ centers }) =>
      centers.every(
        ({ groups }, k) =>
          groups.length === groupPlaces(polyacid, count, k) && !groups.some(group => isHydroxyl(group))
      )
    );
  // The places that no word of the name takes have oxygen atoms.
  found = found.map(({ centers, links }) => ({
    centers: centers.map(({ doubles, groups }, k) => ({
      doubles: [...doubles, ...Array(acid.doubles - doubles.length).fill('O')],
      groups: [
        ...groups,
        ...Array.from({ length: groupPlaces(polyacid, count, k) - groups.length }, () => ({ key: 'O' }))
      ]
    })),
    links: links.map(key => key ?? 'O')
  }));
  for (const { on, key = null, loc } of [...organyls, ...hydrogens.map(({ loc }) => ({ on: 'H', loc }))])
    advance(structure =>
      each
        .filter(k => loc === null || loc === locantOf(k))
        .flatMap(k =>
          structure.centers[k].groups.flatMap((group, n, groups) =>
            isHydroxyl(group) && !group.on && (key === null || key === group.key)
              ? [
                  withCenter(structure, k, () => ({
                    groups: groups.map((own, m) => (m === n ? { ...own, on } : own)).sort(byKey)
                  }))
                ]
              : []
          )
        )
    );
  const rest = charged ? '-' : 'H';
  let isWhole = true;
  for (const structure of found)
    for (const { groups } of structure.centers)
      for (const [n, group] of groups.entries())
        if (isHydroxyl(group) && !group.on) {
          if (organyls.length && !charged) isWhole = false;
          groups[n] = { ...group, on: rest };
        }
  if (!isWhole) return [];
  // Before the structures alike from the two ends are taken as one, because the letters have locants.
  if (letters && !organyls.length && !charged && !derivative)
    found = found.filter(structure => hasLetters(structure, letters));
  const structures = [...new Map(found.map(structure => [textOf(structure), structure])).values()];
  // One organyl group without a locant is on an end, where it can be (trifosfato de metila).
  if (organyls.length === 1 && organyls[0].loc === null && structures.length > 1) {
    const ends = structures.filter(({ centers }) =>
      [centers[0], centers.at(-1)].some(({ groups }) => groups.some(({ on }) => on === organyls[0].on))
    );
    if (ends.length) return ends;
  }
  return structures;

  function hasLetters(structure, told) {
    const own = lettersOfPolyacid(structure, hypo),
      written = list =>
        list
          .map(({ key, loc }) => key + loc)
          .sort()
          .join();
    return written(own) === written(told);
  }
}
const byKey = (a, b) => {
  const [left, right] = [a, b].map(({ key, on = '' }) => key + ':' + on);
  return left < right ? -1 : left > right ? 1 : 0;
};
/* P-67.2.2.2: the letters of the acid groups, with the locants of their central atoms, [{key, loc}]: of those in
   which a chalcogen atom is replaced (ácido 1-tiodifosfórico S¹), and of the others of a central atom with another in
   place of =O (1,3-ditiodifosfônico O¹,S³). */
export const lettersOfPolyacid = ({ centers }, hypo) =>
  centers.flatMap(({ doubles, groups }, k) =>
    groups
      .filter(group => group.on === 'H' && isHydroxyl(group))
      .filter(({ key }) => key !== 'O' || doubles.some(own => CHALCOGENS.includes(own) && own !== 'O'))
      .map(({ key }) => ({ key, loc: centerLocant(hypo, k) }))
  );
/* Whether two structures are the same. */
export const areSamePlacement = (a, b) => textOf(a) === textOf(b);
/* The one structure of a name, or null. The hydrogen atoms of an anion without organyl groups can be on any of its
   acid groups: the name does not tell where (hidrogenodifosfato), nor does it need to. */
export function placementOf(cited) {
  const isFree =
      cited.charged && !cited.organyls?.length && (cited.hydrogens ?? []).every(({ loc }) => loc === null),
    found = placements(isFree ? { ...cited, hydrogens: [] } : cited);
  if (found.length !== 1) return null;
  return isFree ? (placements(cited)[0] ?? null) : found[0];
}
