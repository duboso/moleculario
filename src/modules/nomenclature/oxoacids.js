import { CHALCOGENS, HALOGENS } from '../elements.js';
import { hydrogensOf } from '../chemistry.js';
import { HALIDE_STRUCTURES, HALIDE_WORDS, halideGroup } from './acyl-halide-groups.js';
import {
  addNameAtom,
  addNameBond,
  addPrefix,
  beginOrganyls,
  setBondingNumber,
  completePrefixStereodescriptors,
  validateNamedGraph
} from './graph-builder.js';
import {
  IUPAC_MULTIPLIERS,
  hydrogenPrefix,
  internalSpelling,
  nitrogenLocant,
  normalizeEnclosingMarks,
  protectStereodescriptors,
  unenclose
} from './lexicon.js';
import { functionalName } from './name-composition.js';
import { citeOrganylGroup, comparePrefixes, enclose, groupPrefixLocants } from './name-tree.js';
import {
  ACIDS,
  ACYL_STEMS,
  CENTERS,
  SULFAMIC,
  acidAdjective,
  isPeroxy,
  readAdjective,
  takesPrefixes
} from './oxoacid-names.js';
import { collectSubstituentAtoms, isDoubleChalcogen, isNitroOrNitroso, heavyEdges } from './perception.js';
import { parsePrefixNames } from './prefixes.js';
import { seniorSuffixClass } from './principal-group.js';
import { citeNamePrefixes } from './render.js';
import { describeGroup, describeNitrogenSubstituent } from './substituents.js';
import { isRingAtom } from './ring-perception.js';
import { IUPAC_FUNCTIONAL_GROUP_SENIORITY } from './suffixes.js';
import { norm } from '../constants.js';
import { perceiveCharacteristicGroups } from './characteristic-groups.js';
import { readEsterWords, readNitrogenPrefixes } from './located-prefixes.js';
/* P-67.1: the mononuclear acids of the elements other than carbon, functional parent compounds, with
   their esters, halides, amides and hydrazides (sulfato de dimetila, ácido fenilborônico, dicloreto
   fenilfosfônico, triamida hexametilfosfórica). An acid has one central atom, its =O groups and its
   -OH groups; the atoms and groups in place of them are infixes in alphabetical order (P-67.1.2.3:
   fosforocloridotioico, sulfurisocianatídico). The hydrogen atoms on the central atom of the
   -onic, -inic, -onous and -inous acids are substituted by organyl groups (P-67.1.1.2).
   The unmodified acids of phosphorus(V) and their esters are functional parents of the substitutive
   rules (phosphorus-acids.js), named there. */
/* The atoms of -O-C≡N, as in HALIDE_STRUCTURES. */
const CYANATE = Object.freeze([
  ['O', -1, 1],
  ['C', 0, 1],
  ['N', 1, 3]
]);
const PSEUDOHALIDES = Object.keys(HALIDE_WORDS).filter(key => !HALOGENS.includes(key));

/* ---------------------------------------------------------------- the groups of a structure */

/* The groups on a central atom: {center, acid, doubles, groups, organyls (atoms bonded to it in place
   of its hydrogen atoms)}, where a group is {key ('O' to 'Te' for -OH and its analogues, or an infix),
   atoms, root (of an ester), charge, roots (on a nitrogen atom)}; null for another atom. */
function oxoacidCenter(center, { atoms, adj }) {
  const { el, q = 0 } = atoms[center],
    heavy = atom => heavyEdges(atom, adj, atoms);
  if (!CENTERS.has(el) || isRingAtom(center, adj, atoms)) return null;
  const found = { center, doubles: [], groups: [], organyls: [] };
  // P-67.1.1.1: nitric acid is drawn with N⁺ and O⁻.
  const nitro = el === 'N' && q === 1,
    // P-67.1.6: that of an aci-nitro compound is bonded to a carbon atom by a double bond.
    ylidene = nitro
      ? heavy(center).find(({ i, o }) => o === 2 && atoms[i].el === 'C' && !atoms[i].q)?.i
      : undefined;
  if (q && !nitro) return null;
  for (const { i, o } of heavy(center)) {
    const { el: element, q: charge = 0 } = atoms[i],
      beyond = heavy(i).filter(edge => edge.i !== center);
    if (i === ylidene) found.organyls.push(i);
    else if (
      nitro &&
      element === 'O' &&
      charge === -1 &&
      o === 1 &&
      !beyond.length &&
      !(ylidene !== undefined && found.doubles.length)
    )
      found.doubles.push({ key: 'O', atoms: [i], roots: [] });
    else if (o === 2 && CHALCOGENS.includes(element) && !charge && !beyond.length)
      found.doubles.push({ key: element, atoms: [i], roots: [] });
    else if (o === 2 && element === 'N' && !charge && beyond.every(edge => edge.o === 1)) {
      if (beyond.length === 1 && atoms[beyond[0].i].el === 'N') {
        if (heavy(beyond[0].i).length > 1 || atoms[beyond[0].i].q) return null;
        found.doubles.push({ key: 'hydrazone', atoms: [i, beyond[0].i], roots: [] });
      } else found.doubles.push({ key: 'imide', atoms: [i], roots: beyond.map(edge => edge.i) });
    } else if (o !== 1) return null;
    else {
      const halide = halideGroup(i, center, adj, atoms),
        cyanate = ['P', 'As', 'Sb', 'S', 'Se', 'Te', 'B'].includes(el) && cyanateAt(i, beyond);
      if (cyanate) found.groups.push({ key: 'cyanate', atoms: cyanate, roots: [] });
      else if (halide) found.groups.push({ key: halide.group, atoms: halide.atoms, roots: [] });
      else if (CHALCOGENS.includes(element)) {
        const [end] = beyond;
        if (element === 'O' && !charge && beyond.length === 1 && atoms[end.i].el === 'O') {
          // Esters and salts of peroxy acids, and peroxides, are not provided.
          if (atoms[end.i].q || heavy(end.i).length > 1) return null;
          found.groups.push({ key: 'peroxy', atoms: [i, end.i], roots: [] });
          continue;
        }
        if (isRingAtom(i, adj, atoms) || beyond.length > 1 || (charge && (charge !== -1 || beyond.length)))
          return null;
        const root = beyond[0]?.i ?? null;
        if (root !== null && !isOrganylRoot(root, beyond[0].o, adj, atoms)) {
          // P-67.3.1: the acyl group of an anhydride that is an acid too: ácido (acetiloxi)fosfônico.
          if (element !== 'O' || !['P', 'As', 'Sb', 'B'].includes(el)) return null;
          found.organyls.push(i);
          found.acyloxy = true;
        } else found.groups.push({ key: element, atoms: [i], root, charge, roots: [] });
      } else if (charge) return null;
      else if (element === 'N' && !isRingAtom(i, adj, atoms)) {
        const [second] = beyond.filter(
          edge => atoms[edge.i].el === 'N' && !(nitro && isNitroOrNitroso(edge.i, i, adj, atoms))
        );
        if (second) {
          // Hydrazides with groups on the nitrogen atoms are not provided.
          if (beyond.length > 1 || heavy(second.i).length > 1 || second.o !== 1 || atoms[second.i].q)
            return null;
          found.groups.push({ key: 'hydrazide', atoms: [i, second.i], roots: [] });
        } else found.groups.push({ key: 'amide', atoms: [i], roots: beyond.map(edge => edge.i) });
      } else if (element === 'C' || isRingAtom(i, adj, atoms)) found.organyls.push(i);
      else return null;
    }
  }
  const bondSum = adj[center].reduce((sum, edge) => sum + edge.o, 0),
    hydrogens =
      found.organyls.length +
      (ylidene === undefined ? 0 : 1) +
      hydrogensOf(atoms[center], bondSum) +
      explicitHydrogens(center),
    acid = ACIDS.find(
      entry =>
        entry.element === el &&
        entry.doubles === found.doubles.length &&
        entry.groups === found.groups.length &&
        entry.hydrogens === hydrogens
    );
  // P-67.1.2.6.3: the amides of nitric and nitrous acids.
  // P-68.5.3, P-67.1.2.2: those of the halogen acids, and the hypohalous acids of the other chalcogens.
  const isPlain = ({ key }) =>
    key === 'O' ||
    (key === 'amide' && (el === 'N' || HALOGENS.includes(el))) ||
    (takesPrefixes(acid.stem) && CHALCOGENS.includes(key) && found.groups.some(group => group.key === key));
  if (!acid || (acid.plain && ![...found.doubles, ...found.groups].every(isPlain))) return null;
  if (acid.stem === 'azin' && (ylidene === undefined || found.groups[0].key !== 'O')) return null;
  if (takesPrefixes(acid.stem) && found.doubles.some(({ key }) => key !== 'O')) return null;
  // P-67.1.2.4.1.3: a cyanato group replaces an -OH group of an acid; without one the compound is an anhydride.
  if (
    found.groups.some(({ key }) => key === 'cyanate') &&
    !found.groups.some(({ key, root }) => (CHALCOGENS.includes(key) && root === null) || key === 'peroxy')
  )
    return null;
  // The amide of an acyl group is senior (N-metil-N-nitrosoureia).
  if (
    (el === 'N' || HALOGENS.includes(el)) &&
    found.groups.some(({ atoms: [bearer], roots }) =>
      roots.some(
        root =>
          !isNitroOrNitroso(root, bearer, adj, atoms) &&
          adj[root].some(edge => edge.o >= 2 && atoms[edge.i].el !== 'C' && atoms[edge.i].el !== 'H')
      )
    )
  )
    return null;
  // An anhydride without a free -OH is not an acid.
  if (found.acyloxy && !found.groups.some(({ key, root, charge }) => key === 'O' && root === null && !charge))
    return null;
  // P-67.1.2.5.2, P-67.1.2.6.2: the halides and amides of boron are substituted boranes.
  if (el === 'B' && !found.groups.some(({ key }) => CHALCOGENS.includes(key))) return null;
  return { ...found, acid };
  /* The atoms of -O-C≡N, or null. */
  function cyanateAt(oxygen, beyond) {
    const [link, ...more] = beyond;
    if (atoms[oxygen].el !== 'O' || more.length || link?.o !== 1 || atoms[link.i].el !== 'C') return null;
    const [end, ...others] = heavy(link.i).filter(edge => edge.i !== oxygen);
    return end?.o === 3 && atoms[end.i].el === 'N' && !others.length ? [oxygen, link.i, end.i] : null;
  }
  function explicitHydrogens(atom) {
    return adj[atom].filter(edge => atoms[edge.i].el === 'H').length;
  }
}
/* A carbon atom with no double-bonded heteroatom, or a ring atom, bears an ester group. */
const isOrganylRoot = (root, order, adj, atoms) =>
  order === 1 &&
  (atoms[root].el === 'C'
    ? !adj[root].some(edge => edge.o >= 2 && atoms[edge.i].el !== 'C')
    : ['N', 'P', 'B', 'Si'].includes(atoms[root].el) && !atoms[root].q && isRingAtom(root, adj, atoms));
/* P-41: the class of the compound by the groups of its center, the senior one it has. */
function classOf({ groups }) {
  const oxy = groups.filter(({ key }) => CHALCOGENS.includes(key));
  if (oxy.some(({ root }) => root !== null)) return 'ester';
  if (oxy.length || groups.some(isPeroxy)) return 'acid';
  if (groups.some(({ key }) => HALIDE_WORDS[key])) return 'halide';
  return groups.some(({ key }) => key === 'amide') ? 'amide' : 'hydrazide';
}
/* The class of the suffixes that is the last one senior to each of these. */
const RANKED_AFTER = Object.freeze({
  acid: 'carbonicAcid',
  ester: 'carbonicEster',
  halide: 'carbonicHalide',
  amide: 'guanidine',
  hydrazide: 'hydrazide'
});
const rankOf = group => IUPAC_FUNCTIONAL_GROUP_SENIORITY.indexOf(group);

/* ---------------------------------------------------------------- structure → name */

/* A negative atom whose charge no neighbour cancels (the nitro group). */
const isAnionic = (atom, { atoms, adj }) => atoms[atom].q < 0 && !adj[atom].some(edge => atoms[edge.i].q > 0);
/* P-72.6.2: the oxygen atom of an alcoholate or a phenolate, not of the anion of an acid. */
const isOlateOxygen = (atom, { atoms, adj }) => {
  const [bearer, ...others] = adj[atom];
  return (
    atoms[atom].el === 'O' &&
    bearer?.o === 1 &&
    !others.length &&
    atoms[bearer.i].el === 'C' &&
    !adj[bearer.i].some(edge => edge.o >= 2 && atoms[edge.i].el !== 'C')
  );
};
const isIonic = (atom, view) =>
  isAnionic(atom, view) || (view.atoms[atom].q > 0 && !view.adj[atom].some(edge => view.atoms[edge.i].q < 0));
/* The name of a compound whose senior class is one of these: undefined when it has none, more than
   one, or a senior group of another kind; null when it cannot be named here. */
export function nameOxoacid(view, namer) {
  const { atoms, adj, heavy } = view,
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
  // metil(nitro)nitramida.
  const nitric = centers.find(({ acid }) => acid.stem === 'nitr' && acid.ending === 'ico');
  if (
    nitric &&
    centers.length === 2 &&
    centers.every(
      ({ acid, groups }) =>
        acid.element === 'N' && groups[0]?.key === 'amide' && groups[0].atoms[0] === nitric.groups[0].atoms[0]
    )
  )
    centers.splice(0, 2, nitric);
  // Several centers make multiplicative names, not provided but for esters.js, unless a senior class makes them prefixes
  // or all are plain acids of phosphorus (phosphorus-acids.js). An ion is not looked at.
  if (centers.length > 1) {
    const plain = ({ acid, doubles, groups }) =>
        acid.element === 'P' && [...doubles, ...groups].every(({ key }) => key === 'O'),
      senior = seniorSuffixClass(view, perceiveCharacteristicGroups(view)),
      best = Math.min(...centers.map(center => rankOf(RANKED_AFTER[classOf(center)])));
    // P-41: the acids of boron follow those of phosphorus, and are prefixes beside them (borono).
    if (
      centers.every(center => plain(center) || (center.acid.element === 'B' && centers.some(plain))) ||
      heavy.some(atom => isIonic(atom, view))
    )
      return undefined;
    return (senior && rankOf(senior) <= best) || oxoacidEsters(view).length ? undefined : null;
  }
  const [found] = centers,
    { acid, doubles, groups } = found,
    kind = classOf(found),
    charged = groups.some(({ charge }) => charge),
    partial = kind === 'ester' && groups.some(({ root }) => root === null);
  if (groups.some(isPeroxy) && (kind !== 'acid' || charged)) return null;
  if (
    !charged &&
    !(partial && found.organyls.length) &&
    !found.acyloxy &&
    acid.element === 'P' &&
    acid.doubles &&
    ['acid', 'ester'].includes(kind) &&
    [...doubles, ...groups].every(({ key }) => key === 'O')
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
    if (senior === null || (senior && rankOf(senior) <= rankOf(RANKED_AFTER[kind]))) return undefined;
  }
  if (!found.acyloxy && hasAnhydrideLink(view)) return undefined;
  const covered = new Set([found.center, ...[...doubles, ...groups].flatMap(group => group.atoms)]);
  const described = describe(root => collectSide(root), covered);
  if (!described || heavy.some(atom => !covered.has(atom))) return null;
  return writeName(found, kind, described);

  function describeCentral(root) {
    return adj[found.center].find(edge => edge.i === root).o === 2
      ? describeNitrogenSubstituent(found.center, root, adj, atoms, namer)
      : describeGroup(root, found.center, new Set([found.center]), adj, atoms, namer);
  }
  function collectSide([root, from]) {
    const side = collectSubstituentAtoms(root, new Set([from]), adj, atoms);
    if (side.some(atom => covered.has(atom))) return false;
    for (const atom of side) covered.add(atom);
    return true;
  }
  function describe(collect) {
    const onNitrogen = ({ atoms: [nitrogen], roots }) =>
        roots.map(root =>
          collect([root, nitrogen]) ? describeNitrogenSubstituent(nitrogen, root, adj, atoms, namer) : null
        ),
      center = found.organyls.map(root => (collect([root, found.center]) ? describeCentral(root) : null)),
      organyls = groups
        .filter(({ root }) => root !== null && root !== undefined)
        .map(({ key, root, atoms: [bearer] }) => ({
          prefix: collect([root, bearer])
            ? describeGroup(root, bearer, new Set([bearer]), adj, atoms, namer)
            : null,
          letter: key
        })),
      // The nitrogen atoms in the order of their locants: amides, then the imide (P-67.1.2.6.1).
      byCount = (a, b) => b.length - a.length,
      amides = groups
        .filter(({ key }) => key === 'amide')
        .map(onNitrogen)
        .sort(byCount),
      imides = doubles.filter(({ key }) => key === 'imide').map(onNitrogen);
    if (![...center, ...amides.flat(), ...imides.flat(), ...organyls.map(item => item.prefix)].every(Boolean))
      return null;
    // P-31.1.4.3.4: among nitrogen atoms with as many groups, the first cited ones take N.
    amides.sort((a, b) => byCount(a, b) || compareFirst(a, b));
    return { center, organyls, nitrogens: [...amides, ...imides], places: 2 * amides.length + imides.length };
  }
}
/* P-65.6.3.3.3.1: the esters of a structure whose senior class are esters of these acids with one -OH
   group each (nitrates, sulfamates, phosphinates), or with one ester group and the others left as -OH, their
   number in `hydrogens` (di-hidrogenofosfatos), or all as -O(-) (P-102.5.6.1.2: bis(fosfato)), when `charged`:
   [{carbonyl (the central atom), oxygen, root, hydrogens, charged}]. */
export function oxoacidEsters(view) {
  const centers = view.heavy.map(atom => oxoacidCenter(atom, view)).filter(Boolean),
    links = centers.map(({ center, groups }) => {
      const [group, ...others] = groups
        .filter(({ key }) => CHALCOGENS.includes(key))
        .sort((a, b) => (a.root === null) - (b.root === null));
      return group &&
        group.key === 'O' &&
        group.root !== null &&
        others.every(
          ({ key, root, charge }) =>
            key === 'O' && root === null && Boolean(charge) === Boolean(others[0].charge)
        )
        ? {
            carbonyl: center,
            oxygen: group.atoms[0],
            root: group.root,
            hydrogens: others[0]?.charge ? 0 : others.length,
            charged: Boolean(others[0]?.charge)
          }
        : null;
    });
  if (links.length < 2 || !links.every(Boolean)) return [];
  // P-41: anions are senior to every neutral class; beside one of another kind, or with some of the
  // hydrons, the name is another.
  if (links.some(({ charged }) => charged)) {
    const own = new Set(centers.flatMap(({ groups }) => groups.map(({ atoms: [atom] }) => atom)));
    return links.every(({ charged }) => charged) &&
      !view.heavy.some(atom => !own.has(atom) && isAnionic(atom, view))
      ? links
      : [];
  }
  const senior = seniorSuffixClass(view, perceiveCharacteristicGroups(view));
  return senior === null || (senior && rankOf(senior) <= rankOf(RANKED_AFTER.ester)) ? [] : links;
}
/* P-67.1.3.2: the ester groups, as above, of a structure whose senior class are two or more oxygen acids with
   every -OH group esterified (metilenobis(fosfonato) de tetrametila). */
export function fullOxoacidEsters(view) {
  const centers = view.heavy.map(atom => oxoacidCenter(atom, view)).filter(Boolean);
  if (centers.length < 2) return [];
  const links = centers.flatMap(({ center, doubles, groups }) =>
    [...doubles, ...groups].every(({ key }) => key === 'O') && groups.every(({ root }) => root !== null)
      ? groups.map(({ atoms: [oxygen], root }) => ({ carbonyl: center, oxygen, root }))
      : [null]
  );
  if (!links.every(Boolean)) return [];
  const senior = seniorSuffixClass(view, perceiveCharacteristicGroups(view));
  return senior === null || (senior && rankOf(senior) <= rankOf(RANKED_AFTER.ester)) ? [] : links;
}
const compareFirst = (a, b) => {
  const first = list => list.slice().sort(comparePrefixes)[0];
  return a.length && b.length ? comparePrefixes(first(a), first(b)) : 0;
};
/* P-65.7, P-67.1.3.3: an acyl group on a chalcogen atom between two acids makes an anhydride. */
const hasAnhydrideLink = ({ atoms, adj, heavy }) =>
  heavy.some(
    atom =>
      CHALCOGENS.includes(atoms[atom].el) &&
      adj[atom].filter(
        edge =>
          edge.o === 1 && adj[edge.i].some(other => other.i !== atom && isDoubleChalcogen(other, adj, atoms))
      ).length > 1
  );
function writeName(found, kind, { center, organyls, nitrogens, places }) {
  const { acid, doubles, groups } = found,
    prefixes = citePrefixes();
  if (prefixes === null) return null;
  const halides = groups.map(({ key }) => key).filter(key => HALIDE_WORDS[key]),
    // P-67.1.2.6.1: a halide with halogen atoms and pseudohalogen groups is that of the halogens.
    named = kind !== 'halide' ? [] : halides.some(isHalogen) ? halides.filter(isHalogen) : halides,
    single = groups.filter(({ key }) => CHALCOGENS.includes(key)),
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
  if (kind === 'halide') return halideName();
  // P-67.1.2.6.3: nitramida, (clorometil)(metil)nitramida; amida dipropilnitrosa.
  if (acid.stem === 'nitr' && acid.ending === 'ico' && kind === 'amide') return prefixes + 'nitramida';
  if (kind === 'amide' || kind === 'hydrazide') {
    const count = groups.filter(({ key }) => key === kind).length,
      word = kind === 'amide' ? 'amida' : 'hidrazida';
    return (count > 1 ? IUPAC_MULTIPLIERS[count] : '') + word + ' ' + adjective(true);
  }
  const replaced = [...doubles, ...single].map(({ key }) => key).filter(key => CHALCOGENS.includes(key)),
    mixed = new Set(replaced).size > 1,
    charged = single.filter(({ charge }) => charge).length,
    free = single.filter(({ root, charge }) => root === null && !charge).length;
  if (kind === 'acid' && !charged) {
    // Without a double bond the infixes tell the elements (ácido fenilfosfonotioso).
    const lettered = mixed && acid.doubles > 0;
    return (
      (lettered
        ? single
            .map(({ key }) => key)
            .sort(byLetter)
            .join(',') + '-'
        : '') +
      'ácido ' +
      adjective()
    );
  }
  // Which atoms keep the hydrogen atoms would need letters: not provided. The charge of an anion without
  // any is on every atom left (fosforotioato de O,O-dimetila), as in resonance-forms.js.
  if (free && mixed) return null;
  // An anion name with prefixes is enclosed after "hidrogeno": hidrogeno(metilfosfonato).
  const own = oxoacidAnion(adjective()),
    anion = hydrogenPrefix(free) + (free && prefixes ? enclose(own) : own);
  if (!organyls.length) return anion;
  const words = [...groupPrefixLocants(organyls.map(({ prefix, letter }) => ({ prefix, loc: letter })))]
    .sort(([left], [right]) => comparePrefixes(left, right))
    .map(([prefix, letters]) => {
      const word = citeOrganylGroup(
        prefix,
        letters.map(() => 1),
        false
      );
      if (!word || !mixed) return word;
      const enclosed = letters.length === 1 && (prefix.compound || /\d/.test(word));
      return letters.sort(byLetter).join(',') + '-' + (enclosed ? enclose(word) : word);
    });
  return words.every(Boolean) ? anion + ' de ' + words.join(', ').replace(/, (?=[^ ]+$)/, ' e ') : null;

  function halideName() {
    const counts = new Map();
    for (const key of named) counts.set(HALIDE_WORDS[key], (counts.get(HALIDE_WORDS[key]) ?? 0) + 1);
    const words = [...counts]
        .sort(([a], [b]) => (a < b ? -1 : 1))
        .map(([word, count]) => (count > 1 ? IUPAC_MULTIPLIERS[count] : '') + word)
        .join(' e '),
      feminine = counts.size === 1 && counts.has('azida');
    if (counts.size === 1 && !infixes.length && acid.ending === 'ico') {
      if (contracted) return words + ' de ' + prefixes + 'sulfamoila';
      if (ACYL_STEMS[acid.stem] && !prefixes) return words + ' de ' + ACYL_STEMS[acid.stem] + 'a';
    }
    // The adjective of two class words is plural: brometo e cloreto fenilfosfonosos.
    return words + ' ' + adjective(feminine) + (counts.size > 1 ? 's' : '');
  }
  /* The groups on the nitrogen atoms with N, N′…, and those on the central atom with its symbol beside
     them, without locants otherwise (P-67.1.2.4.1); without any when every place on the nitrogen
     atoms of more than one has the same group (triamida hexametilfosfórica). */
  function citePrefixes() {
    const groupsOf = list => new Map([...groupPrefixLocants(list.map(prefix => ({ prefix, loc: 1 })))]),
      onNitrogen = nitrogens.flat();
    // P-67.1.2.4.1: the symbol of the central atom tells it from a nitrogen atom that can be substituted too
    // (ácido P-metilfosfonamídico).
    if (!onNitrogen.length && !nitrogens.length) return citeNamePrefixes(groupsOf(center), [], true);
    if (acid.element === 'N' || HALOGENS.includes(acid.element))
      return citeNamePrefixes(groupsOf(onNitrogen), [], true);
    if (
      !center.length &&
      nitrogens.length > 1 &&
      onNitrogen.length === places &&
      onNitrogen.every(prefix => prefix.text === onNitrogen[0].text)
    )
      return citeNamePrefixes(groupsOf(onNitrogen), [], true);
    return citeNamePrefixes(
      new Map(),
      [
        ...nitrogens.flatMap((list, k) => list.map(prefix => ({ loc: nitrogenLocant(null, k), prefix }))),
        ...center.map(prefix => ({ loc: acid.element, prefix }))
      ],
      false
    );
  }
}
const isHalogen = key => HALOGENS.includes(key);
const byLetter = (a, b) => CHALCOGENS.indexOf(a) - CHALCOGENS.indexOf(b);
/* P-67.1.3.2: -ico → -ato, -oso → -ito; phosphoric, sulfuric and their -ous acids contract (fosfato,
   sulfito). */
const CONTRACTED = Object.freeze([
  ['fosforico', 'fosfato'],
  ['fosforoso', 'fosfito'],
  ['sulfurico', 'sulfato'],
  ['sulfuroso', 'sulfito']
]);
export function oxoacidAnion(adjective) {
  for (const [acid, anion] of CONTRACTED)
    if (adjective.endsWith(acid)) return adjective.slice(0, -acid.length) + anion;
  // The "o" of an infix comes back before "-ito": fosfinotioso, fosfinotioito.
  return adjective
    .replace(/ico$/, 'ato')
    .replace(/(?<=[oi])(ti|selen|telur|perox)oso$/, '$1oito')
    .replace(/oso$/, 'ito');
}
export function oxoacidOfAnion(anion) {
  for (const [acid, own] of CONTRACTED) if (anion.endsWith(own)) return anion.slice(0, -own.length) + acid;
  return anion.replace(/ato$/, 'ico').replace(/o?ito$/, 'oso');
}

/* ---------------------------------------------------------------- name → structure */

const CLASS_WORD =
  '(?:' +
  Object.values(IUPAC_MULTIPLIERS).join('|') +
  ')?(?:amida|hidrazida|' +
  Object.values(HALIDE_WORDS).join('|') +
  ')';
const DERIVATIVE = new RegExp(`^(${CLASS_WORD}(?: e ${CLASS_WORD})?) (?:de )?(\\S+)$`);
/* Reads a name of this family; undefined for another name. */
export function readOxoacidName(source, parseName) {
  const text = source.trim();
  const acid = /^(?:((?:O|S|Se|Te)(?:,(?:O|S|Se|Te))*)-)?[áa]cido\s+(\S+)$/i.exec(text);
  if (acid)
    return build(
      normalized(acid[2]),
      {
        kind: 'acid',
        letters: acid[1]?.split(',').map(letter => letter[0].toUpperCase() + letter.slice(1).toLowerCase())
      },
      parseName
    );
  const nitramide = /^(\S*)nitramida$/.exec(normalized(text));
  if (nitramide)
    return build(nitramide[1] + 'nitrico', { kind: 'derivative', replaced: ['amide'] }, parseName);
  const derivative = DERIVATIVE.exec(normalized(text));
  if (derivative) return readDerivative(derivative[1], derivative[2], parseName);
  const [, anion, others] = /^(\S+[ai]to[)\]}]*)(\s+de\s+\S.*)?$/i.exec(text) ?? [],
    { acidText, hydrogens } = anion ? acidOfHydrogenAnion(normalized(anion)) : {};
  if (!anion || !readAdjective(acidText)) return undefined;
  if (!others) return build(acidText, { kind: 'anion', hydrogens }, parseName);
  const ester = readEsterWords(text, parseName);
  return ester && build(acidText, { kind: 'ester', hydrogens, organyls: ester.organyls }, parseName);
}
const normalized = text => normalizeEnclosingMarks(internalSpelling(norm(protectStereodescriptors(text))));
function readDerivative(classWords, body, parseName) {
  const words = classWords.split(' e ').map(word => {
    for (const [count, multiplier] of [[1, ''], ...Object.entries(IUPAC_MULTIPLIERS)])
      for (const key of ['amide', 'hydrazide', ...HALOGENS, ...PSEUDOHALIDES]) {
        const own = key === 'amide' ? 'amida' : key === 'hydrazide' ? 'hidrazida' : HALIDE_WORDS[key];
        if (word === multiplier + own) return Array(+count).fill(key);
      }
    return null;
  });
  if (!words.every(Boolean)) return undefined;
  const acyl = /^(.*?)(fosforil|sulfuril|selenonil|teluronil|sulfamoil)a$/.exec(body);
  if (acyl) {
    const stem = Object.keys(ACYL_STEMS).find(key => ACYL_STEMS[key] === acyl[2]) ?? SULFAMIC.stem;
    return build(acyl[1] + stem + 'ico', { kind: 'derivative', replaced: words.flat(), words }, parseName);
  }
  return build(
    body.replace(/(?:as?|(?<=[cs]o)s)$/, end => (end[0] === 'a' ? 'o' : '')),
    { kind: 'derivative', replaced: words.flat(), words },
    parseName
  );
}
/* The acid of an anion name and the hydrogen atoms cited before it (di-hidrogenofosfato). */
function acidOfHydrogenAnion(text) {
  const [, multiplier, rest] = /^(di|tri)?-?hidrogeno(.+)$/.exec(text) ?? [];
  return {
    acidText: oxoacidOfAnion(rest ? unenclose(rest) : text),
    hydrogens: rest ? ({ di: 2, tri: 3 }[multiplier] ?? 1) : 0
  };
}
/* The structure of an adjective: its acid with the infixes, the groups `replaced` of a class word, the
   organyl groups of an ester or the letters of its -OH groups; `words`, the groups of each class word. */
function build(
  text,
  { kind, letters = null, replaced = [], words = [], organyls = [], hydrogens = 0 },
  parseName
) {
  const parts = readAdjective(text);
  if (!parts) return undefined;
  // Read by the substitutive rules, as they are named (phosphorus-acids.js).
  const isIon = kind === 'anion' || (kind === 'ester' && organyls.length + hydrogens < parts.acid.groups);
  if (
    parts.acid.element === 'P' &&
    parts.acid.doubles &&
    !parts.infixes.length &&
    kind !== 'derivative' &&
    !isIon &&
    !(kind === 'ester' && hydrogens && parts.prefixText)
  )
    return undefined;
  const { acid } = parts,
    keys = parts.infixes.slice(),
    doubles = [],
    groups = [...replaced];
  for (const key of keys.filter(key => !CHALCOGENS.includes(key)))
    (key === 'imide' || key === 'hydrazone' ? doubles : groups).push(key);
  const chalcogens = keys.filter(key => CHALCOGENS.includes(key)),
    left = acid.groups - groups.length,
    doublesLeft = acid.doubles - doubles.length;
  if (
    left < 0 ||
    doublesLeft < 0 ||
    (kind === 'derivative' ? left > 0 : left < 1 && !groups.includes('peroxy'))
  )
    return null;
  const bearers = singleElements();
  if (!bearers) return null;
  for (const element of bearers) if (element !== 'O') chalcogens.splice(chalcogens.indexOf(element), 1);
  if (chalcogens.length > doublesLeft || (chalcogens.length && takesPrefixes(acid.stem))) return null;
  for (let k = 0; k < doublesLeft; k++) doubles.push(chalcogens[k] ?? 'O');
  const graph = { atoms: [], bonds: [] },
    center = addNameAtom(graph, acid.element),
    amides = [],
    imides = [],
    groupAtoms = [],
    free = [];
  // The amides of the class word take the first locants, with those of the infixes.
  for (const key of groups) {
    const first = graph.atoms.length;
    if (key === 'amide' || key === 'hydrazide') {
      const nitrogen = addNameAtom(graph, 'N');
      addNameBond(graph, center, nitrogen);
      if (key === 'amide') amides.push(nitrogen);
      else addNameBond(graph, nitrogen, addNameAtom(graph, 'N'));
    } else if (key === 'peroxy') {
      if (kind !== 'acid') return null;
      const oxygen = addNameAtom(graph, 'O');
      addNameBond(graph, center, oxygen);
      addNameBond(graph, oxygen, addNameAtom(graph, 'O'));
    } else addHalide(key);
    groupAtoms.push(graph.atoms.slice(first).map((_, k) => first + k));
  }
  for (const key of doubles) {
    const nitrogenous = key === 'imide' || key === 'hydrazone';
    // Nitric acid has its N⁺ and O⁻ form, and the aci-nitro compounds.
    if (
      acid.element === 'N' &&
      (acid.doubles === 2 || acid.stem === 'azin') &&
      doubles.indexOf(key) >= 0 &&
      graph.atoms[center].q !== 1
    ) {
      graph.atoms[center].q = 1;
      const oxide = addNameAtom(graph, 'O');
      graph.atoms[oxide].q = -1;
      addNameBond(graph, center, oxide);
      continue;
    }
    const atom = addNameAtom(graph, nitrogenous ? 'N' : key);
    addNameBond(graph, center, atom, 2);
    if (key === 'imide') imides.push(atom);
    if (key === 'hydrazone') addNameBond(graph, atom, addNameAtom(graph, 'N'));
  }
  for (const element of bearers) {
    const atom = addNameAtom(graph, element);
    addNameBond(graph, center, atom);
    free.push(atom);
  }
  // P-67.1.1.1: the =O groups of the halogen acids are beyond the usual bonds of the halogen atom.
  if (HALOGENS.includes(acid.element) && acid.doubles) setBondingNumber(graph, center, 2 * acid.doubles + 1);
  if (!attachPrefixes()) return null;
  if (kind === 'ester' && organyls.length + hydrogens > free.length) return null;
  beginOrganyls(graph);
  for (const { prefix, atom } of organyls) {
    const at = free.findIndex(i => !atom || graph.atoms[i].el === atom);
    if (at < 0) return null;
    addPrefix(graph, free[at], prefix, parseName);
    free.splice(at, 1);
  }
  if (kind === 'ester' || kind === 'anion')
    for (const atom of free.slice(hydrogens)) graph.atoms[atom].q = -1;
  if (kind === 'anion' && free.length <= hydrogens) return null;
  return functionalName(
    completePrefixStereodescriptors(validateNamedGraph(graph)),
    words.map(word => groupAtoms.splice(0, word.length).flat())
  );

  /* The elements of the -OH groups, by the letters of the name where the infixes do not tell. */
  function singleElements() {
    if (!chalcogens.length) return Array(left).fill('O');
    if (chalcogens.length === left + doublesLeft && new Set(chalcogens).size === 1)
      return Array(left).fill(chalcogens[0]);
    if (kind === 'derivative') return [];
    const cited = letters ?? organyls.map(({ atom }) => atom);
    if (cited.length === left && cited.every(Boolean))
      return cited.every(own => own === 'O' || count(chalcogens, own) >= count(cited, own))
        ? cited.slice()
        : null;
    // An anion: the atoms without a group are equivalent, and the double bonds take the infixes first.
    if (['anion', 'ester'].includes(kind) && !hydrogens && doublesLeft && cited.length < left) {
      const others = chalcogens.slice();
      for (const own of cited) {
        if (!own) return null;
        if (own !== 'O' && !others.includes(own)) return null;
        if (own !== 'O') others.splice(others.indexOf(own), 1);
      }
      const single = others.slice(doublesLeft);
      while (cited.length + single.length < left) single.push('O');
      return [...cited, ...single];
    }
    // Without a double bond every infix is of an -OH group.
    return kind === 'acid' && !doublesLeft
      ? [...chalcogens, ...Array(Math.max(0, left - chalcogens.length)).fill('O')]
      : null;
  }
  function addHalide(key) {
    const own = [];
    for (const [element, at, order, q = 0] of key === 'cyanate' ? CYANATE : HALIDE_STRUCTURES[key]) {
      const atom = addNameAtom(graph, element);
      graph.atoms[atom].q = q;
      addNameBond(graph, at < 0 ? center : own[at], atom, order);
      own.push(atom);
    }
  }
  function attachPrefixes() {
    if (!parts.prefixText) return true;
    const symbol = acid.element.toLowerCase(),
      // The locant of the central atom is read as 1.
      located = parts.prefixText.replace(
        new RegExp(`(^|[-,])${symbol}(?=[-,])`, 'g'),
        (match, before, at, whole) => (depthAt(whole, at) ? match : before + '1')
      ),
      extracted = readNitrogenPrefixes(located, parseName);
    if (!extracted) return false;
    const read = extracted.rest ? parsePrefixNames(extracted.rest, parseName, true) : [],
      nitrogens = [...amides, ...imides];
    if (!read) return false;
    for (const { loc, prefix } of extracted.nitrogen) {
      const k = nitrogens.findIndex((_, place) => nitrogenLocant(null, place) === loc);
      if (k < 0) return false;
      addPrefix(graph, nitrogens[k], prefix, parseName);
    }
    if (acid.hydrogens) {
      for (const { prefix } of read) addPrefix(graph, center, prefix, parseName);
      return read.length <= acid.hydrogens;
    }
    if (!read.length) return true;
    if (acid.element === 'N' || HALOGENS.includes(acid.element)) {
      for (const { prefix } of read) addPrefix(graph, amides[0], prefix, parseName);
      return amides.length === 1 && read.length <= 2 && !extracted.nitrogen.length;
    }
    // Every place on the nitrogen atoms has the same group, cited without locants.
    const places = [...amides, ...amides, ...imides];
    if (read.length !== places.length || nitrogens.length < 2 || extracted.nitrogen.length) return false;
    read.forEach(({ prefix }, k) => addPrefix(graph, places[k], prefix, parseName));
    return true;
  }
}
const count = (list, item) => list.filter(own => own === item).length;
const depthAt = (text, at) =>
  (text.slice(0, at).match(/[([{]/g) ?? []).length - (text.slice(0, at).match(/[)\]}]/g) ?? []).length;
