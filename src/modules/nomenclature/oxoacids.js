import { CHALCOGENS, HALOGENS } from '../elements.js';
import { HALIDE_WORDS } from './acyl-halide-groups.js';
import { perceiveCharacteristicGroups } from './characteristic-groups.js';
import { hydrogenPrefix, nitrogenLocant } from './lexicon.js';
import { citeOrganylGroup, comparePrefixes, enclose, groupPrefixLocants } from './name-tree.js';
import { IUPAC_MULTIPLIERS } from './lexicon.js';
import {
  isPlainPhosphoric,
  RANKED_AFTER,
  classOf,
  hasAnhydrideLink,
  isAnionic,
  isHydroxyl,
  isIonic,
  isOlateOxygen,
  oxoacidCenter,
  oxoacidEsters,
  seniorOxoacid
} from './oxoacid-centers.js';
import {
  ACYL_STEMS,
  CENTERS,
  SULFAMIC,
  acidAdjective,
  hydrazideLocant,
  isPeroxy,
  oxoacidAnion
} from './oxoacid-names.js';
import { collectSubstituentAtoms } from './perception.js';
import { compareGroupLetters, estersTakeLetters, lettersOfAcid, peroxyLetters } from './peroxy-groups.js';
import { seniorSuffixClass } from './principal-group.js';
import { citeNamePrefixes } from './render.js';
import { classRank } from './suffixes.js';
import { describeGroup, describeNitrogenSubstituent } from './substituents.js';
/* P-67.1: the mononuclear acids of the elements other than carbon, functional parent compounds, with
   their esters, halides, amides and hydrazides (sulfato de dimetila, ácido fenilborônico, dicloreto
   fenilfosfônico, triamida hexametilfosfórica). An acid has one central atom, its =O groups and its
   -OH groups; the atoms and groups in place of them are infixes in alphabetical order (P-67.1.2.3:
   fosforocloridotioico, sulfurisocianatídico). The hydrogen atoms on the central atom of the
   -onic, -inic, -onous and -inous acids are substituted by organyl groups (P-67.1.1.2).
   The unmodified acids of phosphorus(V) and their esters are functional parents of the substitutive
   rules (phosphorus-acids.js), named there. */

/* The name of a compound whose senior class is one of these: undefined when it has none, more than
   one, or a senior group of another kind; null when it cannot be named here. */
export function nameOxoacid(view, namer) {
  const { atoms, heavy } = view,
    candidates = heavy.filter(atom => CENTERS.has(atoms[atom].el));
  if (!candidates.length) return undefined;
  const all = candidates.map(atom => oxoacidCenter(atom, view)).filter(Boolean),
    // Beside other centers, a thionitrite or the like is a prefix (1,2-bis(nitrosossulfanil)etano).
    isThio = ({ acid, groups }) =>
      ['nitr', 'silic'].includes(acid.stem) &&
      groups.some(({ key }) => CHALCOGENS.includes(key) && key !== 'O'),
    centers = all.length > 1 ? all.filter(center => !isThio(center)) : all;
  if (!centers.length) return undefined;
  // P-67.1.2.6.3: two nitro groups, or a nitro and a nitroso group, on one nitrogen atom make one amide,
  // metil(nitro)nitramida; two halogen atoms too, amida cloro(metil)-hipoclorosa.
  const nitric = centers.find(({ acid }) => acid.stem === 'nitr' && acid.ending === 'ico'),
    bearer = ({ groups }) => (groups[0]?.key === 'amide' ? groups[0].atoms[0] : null),
    areOf = test =>
      bearer(centers[0]) !== null &&
      centers.every(center => test(center.acid.element) && bearer(center) === bearer(centers[0]));
  if (nitric && centers.length === 2 && areOf(element => element === 'N')) centers.splice(0, 2, nitric);
  else if (centers.length > 1 && areOf(element => HALOGENS.includes(element)))
    // Of two atoms of one element, either.
    centers.splice(0, centers.length, seniorOxoacid(centers) ?? centers[0]);
  // Several centers alike make multiplicative names (multiplied-oxoacids.js, esters.js). Otherwise the senior one is the
  // parent, unless a senior class makes them prefixes or all are plain acids of phosphorus (phosphorus-acids.js). An
  // ion is not looked at.
  if (centers.length > 1) {
    const senior = seniorSuffixClass(view, perceiveCharacteristicGroups(view)),
      best = Math.min(...centers.map(center => classRank(RANKED_AFTER[classOf(center)])));
    // P-41: the acids of boron follow those of phosphorus, and are prefixes beside them (borono).
    const isAnhydride = centers.some(({ acyloxy }) => acyloxy);
    if (
      (!isAnhydride &&
        centers.every(
          center =>
            isPlainPhosphoric(center) || (center.acid.element === 'B' && centers.some(isPlainPhosphoric))
        )) ||
      heavy.some(atom => isIonic(atom, view))
    )
      return undefined;
    if ((senior && classRank(senior) <= best) || (!isAnhydride && oxoacidEsters(view).length))
      return undefined;
  }
  const found = seniorOxoacid(centers);
  return found && nameOnOxoacid(found, view, namer);
}
/* The name whose parent is the acid of one center; undefined when it is of other rules. */
function nameOnOxoacid(found, view, namer) {
  const { heavy } = view,
    { groups } = found,
    kind = classOf(found),
    charged = groups.some(({ charge }) => charge),
    partial = kind === 'ester' && groups.some(({ root }) => root === null);
  if (groups.some(isPeroxy) && charged) return null;
  if (
    !charged &&
    !(partial && found.organyls.length) &&
    !found.acyloxy &&
    ['acid', 'ester'].includes(kind) &&
    isPlainPhosphoric(found)
  )
    return undefined;
  if (charged) {
    // P-41: an anion is senior to every neutral class, and that of an acid to those of hydroxy compounds,
    // which are prefixes (fosfato de (3-oxidofenil)metila); one of another kind is not provided.
    if (
      heavy.some(
        atom =>
          !groups.some(group => group.atoms[0] === atom) &&
          isAnionic(atom, view) &&
          !isOlateOxygen(atom, view)
      )
    )
      return undefined;
  } else {
    if (heavy.some(atom => isIonic(atom, view))) return undefined;
    const senior = seniorSuffixClass(view, perceiveCharacteristicGroups(view));
    if (senior === null || (senior && classRank(senior) <= classRank(RANKED_AFTER[kind]))) return undefined;
  }
  if (!found.acyloxy && hasAnhydrideLink(view)) return undefined;
  const covered = new Set(oxoacidAtoms(found)),
    described = describeOxoacid(found, view, namer, covered);
  if (!described || heavy.some(atom => !covered.has(atom))) return null;
  return writeName(found, kind, described);
}
/* The atoms of an acid: its central atom and the groups on it. */
export const oxoacidAtoms = ({ center, doubles, groups }) => [
  center,
  ...[...doubles, ...groups].flatMap(group => group.atoms)
];
/* The prefixes of an acid: {center (on its central atom), organyls [{prefix, letter}] (of its ester groups), nitrogens
   (a list for each nitrogen atom with an N locant), hydrazides [[proximal, terminal]] (two lists for each), places (how
   many groups the nitrogen atoms can bear)}, or null. The atoms of the groups are added to `covered`. */
export function describeOxoacid(found, view, namer, covered) {
  const { atoms, adj } = view,
    { doubles, groups } = found;
  const collect = ([root, from]) => {
    const side = collectSubstituentAtoms(root, new Set([from]), adj, atoms);
    if (side.some(atom => covered.has(atom))) return false;
    for (const atom of side) covered.add(atom);
    return true;
  };
  const describeCentral = root =>
    adj[found.center].find(edge => edge.i === root).o === 2
      ? describeNitrogenSubstituent(found.center, root, adj, atoms, namer)
      : describeGroup(root, found.center, new Set([found.center]), adj, atoms, namer);
  const onNitrogen = ({ atoms: [nitrogen], roots }) =>
      roots.map(root =>
        collect([root, nitrogen]) ? describeNitrogenSubstituent(nitrogen, root, adj, atoms, namer) : null
      ),
    center = found.organyls.map(root => (collect([root, found.center]) ? describeCentral(root) : null)),
    organyls = groups
      .filter(({ root }) => root !== null && root !== undefined)
      .map(({ key, root, atoms: own }) => ({
        prefix: collect([root, own.at(-1)])
          ? describeGroup(root, own.at(-1), new Set([own.at(-1)]), adj, atoms, namer)
          : null,
        letter: key
      })),
    // The nitrogen atoms in the order of their locants: amides, then the imide (P-67.1.2.6.1).
    byCount = (a, b) => b.length - a.length,
    amides = groups
      .filter(({ key }) => key === 'amide')
      .map(onNitrogen)
      .sort(byCount),
    imides = doubles.filter(({ key }) => key === 'imide').map(onNitrogen),
    // P-67.1.2.6.1: the nitrogen atoms of each hydrazide are 1 and 2, 1′ and 2′…
    hydrazides = groups
      .filter(({ key }) => key === 'hydrazide')
      .map(({ atoms: [proximal, terminal], roots, terminalRoots }) => [
        onNitrogen({ atoms: [proximal], roots }),
        onNitrogen({ atoms: [terminal], roots: terminalRoots })
      ])
      .sort((a, b) => byCount(a[0], b[0]) || byCount(a[1], b[1]) || compareFirst(a.flat(), b.flat()));
  const described = [
    ...center,
    ...[...amides, ...imides, ...hydrazides.flat()].flat(),
    ...organyls.map(item => item.prefix)
  ];
  if (!described.every(Boolean)) return null;
  // P-31.1.4.3.4: among nitrogen atoms with as many groups, the first cited ones take N.
  amides.sort((a, b) => byCount(a, b) || compareFirst(a, b));
  return {
    ...{ center, organyls, hydrazides },
    nitrogens: [...amides, ...imides],
    places: 2 * amides.length + imides.length
  };
}
const compareFirst = (a, b) => {
  const first = list => list.slice().sort(comparePrefixes)[0];
  return a.length && b.length ? comparePrefixes(first(a), first(b)) : 0;
};
/* The words of an acid: {prefixes, named (the groups of the class word of a halide), infixes, contracted, adjective (a
   function of whether it is feminine)}; null when its prefixes have no name. */
export function wordOxoacid(found, kind, described) {
  const { acid, doubles, groups } = found,
    prefixes = citePrefixes(acid, described);
  if (prefixes === null) return null;
  const halides = groups.map(({ key }) => key).filter(key => HALIDE_WORDS[key]),
    // P-67.1.2.6.1: a halide with halogen atoms and pseudohalogen groups is that of the halogens.
    named = kind !== 'halide' ? [] : halides.some(isHalogen) ? halides.filter(isHalogen) : halides,
    cited = new Set(named),
    infixes = [
      ...doubles.map(({ key }) => key),
      ...groups.map(({ key }) => key).filter(key => !cited.has(key) && key !== kind)
    ].filter(key => key !== 'O'),
    contracted =
      acid.stem === SULFAMIC.stem.replace('am', 'ur') &&
      acid.ending === 'ico' &&
      infixes.includes('amide') &&
      !infixes.includes('imide'),
    base = contracted ? SULFAMIC : acid;
  if (contracted) infixes.splice(infixes.indexOf('amide'), 1);
  const adjective = (feminine = false) =>
    prefixes + acidAdjective(base.stem, infixes, feminine ? base.ending.slice(0, -1) + 'a' : base.ending);
  return { prefixes, named, infixes, contracted, adjective };
}
/* The groups of an acid with a hydrogen atom or an organyl group and the chalcogen atoms of its double bonds: {keys,
   atDoubles}, as lettersOfAcid and estersTakeLetters take them. */
export const acidGroups = ({ doubles, groups }) => ({
  keys: groups.filter(isHydroxyl).map(({ key }) => key),
  atDoubles: doubles.map(({ key }) => key).filter(key => CHALCOGENS.includes(key))
});
/* The class words of a halide, an amide or a hydrazide of `times` acids alike and the adjective that agrees with them:
   {classWords, adjective}: tetracloreto, fosfônico; brometo e cloreto, fenilfosfonosos. */
export function wordDerivative({ groups }, kind, { named, adjective }, times = 1) {
  const counts = new Map(),
    words = { amide: 'amida', hydrazide: 'hidrazida', ...HALIDE_WORDS };
  for (const key of named.length ? named : groups.map(group => group.key).filter(key => key === kind))
    counts.set(words[key], (counts.get(words[key]) ?? 0) + times);
  return {
    classWords: [...counts]
      .sort(([a], [b]) => (a < b ? -1 : 1))
      .map(([word, count]) => (count > 1 ? IUPAC_MULTIPLIERS[count] : '') + word)
      .join(' e '),
    // The adjective of two class words is plural.
    adjective:
      adjective(counts.size === 1 && ['amida', 'hidrazida', 'azida'].some(word => counts.has(word))) +
      (counts.size > 1 ? 's' : '')
  };
}
/* Whether the same organyl group is on each of the `count` groups of an acid. */
export const areAlike = (organyls, count) =>
  organyls.length === count && new Set(organyls.map(({ prefix }) => prefix)).size === 1;
function writeName(found, kind, described) {
  const { acid, groups } = found,
    { organyls } = described,
    words = wordOxoacid(found, kind, described);
  if (!words) return null;
  const { prefixes, named, infixes, contracted, adjective } = words;
  // P-67.1.2.6.3: nitramida, (clorometil)(metil)nitramida; amida dipropilnitrosa.
  if (acid.stem === 'nitr' && acid.ending === 'ico' && kind === 'amide') return prefixes + 'nitramida';
  if (!['acid', 'ester'].includes(kind)) {
    const derivative = wordDerivative(found, kind, words);
    if (named.length && !infixes.length && new Set(named).size === 1 && acid.ending === 'ico') {
      if (contracted) return derivative.classWords + ' de ' + prefixes + 'sulfamoila';
      if (ACYL_STEMS[acid.stem] && !prefixes)
        return derivative.classWords + ' de ' + ACYL_STEMS[acid.stem] + 'a';
    }
    return derivative.classWords + ' ' + derivative.adjective;
  }
  const { keys, atDoubles } = acidGroups(found),
    mixed = estersTakeLetters(keys, atDoubles, areAlike(organyls, keys.length)),
    single = groups.filter(isHydroxyl),
    charged = single.filter(({ charge }) => charge).length,
    free = single.filter(({ root, charge }) => root === null && !charge).length;
  if (kind === 'acid' && !charged) {
    const letters = lettersOfAcid(keys, atDoubles);
    return (letters.length ? letters.map(peroxyLetters).join(',') + '-' : '') + 'ácido ' + adjective();
  }
  // P-67.1.3.2: which atoms keep the hydrogen atoms is told when those of every infix are cited or cannot be on a double
  // bond (hidrogenoborotioato de S-etila e O-metila); otherwise it would need letters: not provided. The charge of
  // an anion without any is on every atom left (fosforotioato de O,O-dimetila), as in resonance-forms.js.
  const untold = [...atDoubles, ...single.filter(({ root }) => root === null).map(({ key }) => key)].some(
    key => key !== 'O'
  );
  if (free && mixed && untold && atDoubles.length) return null;
  // An anion name with prefixes is enclosed after "hidrogeno": hidrogeno(metilfosfonato).
  const own = oxoacidAnion(adjective()),
    anion = hydrogenPrefix(free) + (free && prefixes ? enclose(own) : own);
  if (!organyls.length) return anion;
  const cited = [...groupPrefixLocants(organyls.map(({ prefix, letter }) => ({ prefix, loc: letter })))]
    .sort(([left], [right]) => comparePrefixes(left, right))
    .map(([prefix, letters]) => {
      const word = citeOrganylGroup(
        prefix,
        letters.map(() => 1),
        false
      );
      if (!word || !mixed) return word;
      const enclosed = letters.length === 1 && (prefix.compound || /\d/.test(word));
      return (
        letters.sort(compareGroupLetters).map(peroxyLetters).join(',') +
        '-' +
        (enclosed ? enclose(word) : word)
      );
    });
  return cited.every(Boolean) ? anion + ' de ' + cited.join(', ').replace(/, (?=[^ ]+$)/, ' e ') : null;
}
/* The groups on the nitrogen atoms with N, N′…, and those on the central atom with its symbol beside
   them, without locants otherwise (P-67.1.2.4.1); without any when every place on the nitrogen
   atoms of more than one has the same group (triamida hexametilfosfórica). */
function citePrefixes(acid, { center, nitrogens, hydrazides, places }) {
  const groupsOf = list => new Map([...groupPrefixLocants(list.map(prefix => ({ prefix, loc: 1 })))]),
    onNitrogen = nitrogens.flat();
  // P-67.1.2.4.1: the symbol of the central atom tells it from a nitrogen atom that can be substituted too
  // (ácido P-metilfosfonamídico).
  // P-51.2: not in a hydrazide without groups on its nitrogen atoms (hidrazida dimetilfosfinosa).
  if (!nitrogens.length && !hydrazides.flat(2).length) return citeNamePrefixes(groupsOf(center), [], true);
  // P-67.1.2.6.3: the amides of these acids have one nitrogen atom that can be substituted; the hydrazides have two.
  if ((acid.element === 'N' || HALOGENS.includes(acid.element)) && !hydrazides.length)
    return citeNamePrefixes(groupsOf(onNitrogen), [], true);
  if (
    !center.length &&
    !hydrazides.length &&
    nitrogens.length > 1 &&
    onNitrogen.length === places &&
    onNitrogen.every(prefix => prefix.text === onNitrogen[0].text)
  )
    return citeNamePrefixes(groupsOf(onNitrogen), [], true);
  return citeNamePrefixes(
    new Map(),
    [
      ...nitrogens.flatMap((list, k) => list.map(prefix => ({ loc: nitrogenLocant(null, k), prefix }))),
      ...hydrazides.flatMap((ends, k) =>
        ends.flatMap((list, end) => list.map(prefix => ({ loc: hydrazideLocant(acid, k, end), prefix })))
      ),
      ...center.map(prefix => ({ loc: acid.element, prefix }))
    ],
    false
  );
}
const isHalogen = key => HALOGENS.includes(key);
