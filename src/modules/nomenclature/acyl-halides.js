import { HALOGENS } from '../elements.js';
import { HALIDE_STRUCTURES, HALIDE_WORDS } from './acyl-halide-groups.js';
import { acidHydroxyls, addNameAtom, addNameBond, validateNamedGraph } from './graph-builder.js';
import { reapplyStereodescriptors } from './cip.js';
import { extractSubstructure } from './functional-class.js';
import { IUPAC_MULTIPLIERS } from './lexicon.js';
import { compareSeniority } from './component-seniority.js';
import { composedOf } from './name-composition.js';
import { selectPrincipalCharacteristicGroup } from './principal-group.js';
import { perceiveCharacteristicGroups } from './characteristic-groups.js';
import { acidNameFromAcylPrefix, acylGroupFromAcidName } from './acyl-names.js';
/* P-66.1.1.1.2.2: ClC(=O)NH₂ by itself is the amide of carbonochloridic acid, against P-65.5.3.1, which gives the name
   of its derivatives and of the other halides (cloreto de dimetilcarbamoíla, fluoreto de carbamoíla). */
const CARBAMOYL_CHLORIDE = 'cloreto de carbamoila',
  CARBONOCHLORIDIC_AMIDE = 'amida carbonocloridica';
/* P-65.5: an acyl halide or pseudohalide is named by functional class nomenclature, the class words
   followed by "de" and the acyl group of its acid (cloreto de acetila, dicloreto de butanodioíla,
   cloreto de metanossulfonila, dicloreto de carbonila, azida de benzoíla). The acid is the structure
   with OH in place of each such group, named by the general rules, but with the stereodescriptors of the
   halide (the halogen, not the oxygen, is ranked); the groups must account for every acid group of
   that name (otherwise a more senior acid group remains, and the name is not given here). */
export function nameAcylHalide(view, namer) {
  const perceived = perceiveCharacteristicGroups(view);
  if (!perceived.acylHalides.length) return null;
  // P-41: acids, anhydrides and esters are senior to acid halides; beside one of them the halide is
  // a prefix (4-cloro-4-oxobutanoato de metila).
  const kind = selectPrincipalCharacteristicGroup(view, perceived)?.kind;
  const ofClass = perceived.acylHalides.filter(item => item.class === kind),
    // P-65.5.2.1: halogen atoms are senior to pseudohalogen groups, which are then prefixes (cloreto de
    // 2-carbonocianidoil-5-metilbenzoíla).
    halogens = ofClass.filter(item => HALOGENS.includes(item.group)),
    halides = halogens.length ? halogens : ofClass;
  // P-65.5.1, P-65.5.4: as many of them as the acyl group of one acid has; the others are prefixes. Of several acids, the
  // senior one: isocianato de (4-carbonocianidotioilfenil)acetila.
  for (let count = Math.min(halides.length, MOST_HALIDES); count; count--) {
    const named = subsetsOf(halides, count)
      .map(own => nameHalidesOf(own, view, namer))
      .filter(Boolean);
    if (named.length)
      return named.reduce((best, next) => (compareSeniority(next.acid, best.acid, namer) < 0 ? next : best))
        .name;
  }
  return null;
}
const MOST_HALIDES = 6;
const subsetsOf = (items, size) =>
  size
    ? items.flatMap((item, k) => subsetsOf(items.slice(k + 1), size - 1).map(rest => [item, ...rest]))
    : [[]];
/* The name with these halides in the class words: {name, acid: {graph, name}}, or null. */
function nameHalidesOf(halides, { input, atoms, idx, heavy }, namer) {
  const first = new Map(halides.map(item => [item.atoms[0], item])),
    removed = new Set(halides.flatMap(item => item.atoms.slice(1))),
    kept = heavy.filter(atom => !removed.has(atom)),
    acid = extractSubstructure(input, idx, new Set(kept));
  if (!acid) return null;
  kept.forEach((atom, i) => {
    if (first.has(atom))
      acid.atoms[i] = { ...acid.atoms[i], el: 'O', q: 0, hx: null, rankedAs: atoms[atom].el };
  });
  const acidName = namer.nameStructure(acid),
    acyl = acylGroupFromAcidName(acidName);
  // P-15.3, P-65.5.1: of two or more acids multiplied by a central group (dicloreto de 3,3′-oxidipropanoíla), the
  // ending tells the groups of one.
  const units = halides.length / (acyl?.count ?? 0);
  if (!acyl || !(units === 1 || (Number.isInteger(units) && /^[\d,]*′/.test(acyl.name)))) return null;
  const counts = new Map();
  for (const { group } of halides)
    counts.set(HALIDE_WORDS[group], (counts.get(HALIDE_WORDS[group]) ?? 0) + 1);
  // P-65.5.1: different classes in alphabetical order.
  const name =
    [...counts]
      .sort(([a], [b]) => (a < b ? -1 : 1))
      .map(([word, count]) => (count > 1 ? IUPAC_MULTIPLIERS[count] : '') + word)
      .join(' e ') +
    ' de ' +
    acyl.name.replace(/\)?$/, end => 'a' + end);
  return {
    name: name === CARBAMOYL_CHLORIDE ? CARBONOCHLORIDIC_AMIDE : name,
    acid: { graph: acid, name: acidName }
  };
}
/* A count and a class word: "dicloreto". */
const HALIDE =
  '(' + Object.values(IUPAC_MULTIPLIERS).join('|') + ')?(' + Object.values(HALIDE_WORDS).join('|') + ')';
const HALIDE_NAME = new RegExp(`^(${HALIDE}(?:e${HALIDE})*)de(.+)$`);
/* Whether a name is that of the halides or pseudohalides of an acyl group. */
export const isAcylHalideName = s => /a\)?$/.test(HALIDE_NAME.exec(s)?.at(-1) ?? '');
/* Name reader: the acyl group gives the acid, whose OH groups become the halide. */
export function readAcylHalideName({ s, stereo }, parseName) {
  if (s === CARBONOCHLORIDIC_AMIDE.replace(' ', '')) {
    const graph = readAcylHalideName({ s: CARBAMOYL_CHLORIDE.replaceAll(' ', ''), stereo }, parseName),
      isNitrogen = ({ el }) => el === 'N',
      atomsWhere = test => graph.atoms.flatMap((atom, i) => (test(atom) ? [i] : []));
    return (
      graph &&
      composedOf(graph, [
        { text: 'amida', atoms: atomsWhere(isNitrogen) },
        { text: 'carbonocloridica', atoms: atomsWhere(atom => !isNitrogen(atom)) }
      ])
    );
  }
  if (!isAcylHalideName(s)) return undefined;
  const match = HALIDE_NAME.exec(s);
  if (stereo.length) return null;
  const words = [...match[1].matchAll(new RegExp('(?:^|e)' + HALIDE + '(?=e|$)', 'g'))].map(
      ([, multiplier, word]) => ({
        count: multiplier
          ? +Object.keys(IUPAC_MULTIPLIERS).find(n => IUPAC_MULTIPLIERS[n] === multiplier)
          : 1,
        group: Object.keys(HALIDE_WORDS).find(key => HALIDE_WORDS[key] === word)
      })
    ),
    groups = words.flatMap(({ count, group }) => Array(count).fill(group)),
    acylName = match.at(-1).replace(/a(\)?)$/, '$1'),
    acidName = acidNameFromAcylPrefix(acylName),
    acid = acidName && parseName(acidName);
  if (!acid) return null;
  const hydroxyls = acidHydroxyls(acid);
  if (hydroxyls.length !== groups.length) return null;
  const graph = {
      ...acid,
      atoms: acid.atoms.map(atom => ({ ...atom })),
      bonds: acid.bonds.map(bond => ({ ...bond }))
    },
    added = [];
  hydroxyls.forEach((hydroxyl, k) => {
    const [[el, , , charge = 0], ...others] = HALIDE_STRUCTURES[groups[k]],
      own = [hydroxyl];
    Object.assign(graph.atoms[hydroxyl], { el, q: charge });
    for (const [element, at, order, q = 0] of others) {
      const atom = addNameAtom(graph, element);
      graph.atoms[atom].q = q;
      addNameBond(graph, own[at], atom, order);
      own.push(atom);
    }
    added.push(...own);
  });
  reapplyStereodescriptors(graph, [{ graph: acid, atomOf: i => i }]);
  return composedOf(validateNamedGraph(graph), [
    { text: match[1], atoms: added },
    { text: match.at(-1), copies: [{ graph: acid, atomOf: i => (hydroxyls.includes(i) ? undefined : i) }] }
  ]);
}
