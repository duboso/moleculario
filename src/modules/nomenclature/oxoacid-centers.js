import { hydrogensOf } from '../chemistry.js';
import { CHALCOGENS, HALOGENS } from '../elements.js';
import { HALIDE_WORDS, halideGroup } from './acyl-halide-groups.js';
import { perceiveCharacteristicGroups } from './characteristic-groups.js';
import { ACIDS, CENTERS, takesPrefixes } from './oxoacid-names.js';
import {
  heavyEdges,
  isDoubleChalcogen,
  isHydrideGroup,
  isNitroOrNitroso,
  TETRAVALENT
} from './perception.js';
import { isPeroxyPair } from './peroxy-groups.js';
import { seniorSuffixClass } from './principal-group.js';
import { isRingAtom } from './ring-perception.js';
import { classRank } from './suffixes.js';
/* P-67.1: the central atoms of the mononuclear acids of the elements other than carbon and the groups on them, as
   perceived in a structure. Depends on no naming operation. */
/* P-67.1.2.3.2: -O-C≡N, -S-C≡N…, by element, and their atoms, as in HALIDE_STRUCTURES. */
export const CYANATES = Object.freeze({
  O: 'cyanate',
  S: 'thiocyanate',
  Se: 'selenocyanate',
  Te: 'tellurocyanate'
});
export const isCyanate = ({ key }) => Object.values(CYANATES).includes(key);
export const CYANATE_STRUCTURES = Object.fromEntries(
  Object.entries(CYANATES).map(([element, key]) => [
    key,
    [
      [element, -1, 1],
      ['C', 0, 1],
      ['N', 1, 3]
    ]
  ])
);
const PHOSPHORUS_GROUP = ['P', 'As', 'Sb'];
/* A group that is an -OH group, an analogue or an ester of it. */
export const isHydroxyl = ({ key }) => CHALCOGENS.includes(key) || isPeroxyPair(key);

/* Whether `atom`, bonded to `from`, is a skeletal atom of a phosphane, an arsane or a stibane, of no acid. */
const isChainHydride = (atom, from, adj, atoms) =>
  PHOSPHORUS_GROUP.includes(atoms[atom].el) &&
  heavyEdges(atom, adj, atoms).every(
    edge => edge.i === from || ['C', 'Si', 'Ge', 'Sn', 'Pb', ...PHOSPHORUS_GROUP].includes(atoms[edge.i].el)
  );
/* The groups on a central atom: {center, acid, doubles, groups, organyls (atoms bonded to it in place
   of its hydrogen atoms)}, where a group is {key ('O' to 'Te' for -OH and its analogues, 'O-O' to 'Te-Te' for
   -OOH and its analogues, or an infix), atoms, root (of an ester), charge, roots (on a nitrogen atom), terminalRoots
   (on the second nitrogen atom of a hydrazide)}; null for another atom. `hasHydrideEster`: an ester of a silane or the
   like is among them. `links`: the atoms on it that join it to another
   acid, each in place of an -OH group (polynuclear-centers.js). */
export function oxoacidCenter(center, { atoms, adj }, links = []) {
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
    if (links.includes(i)) continue;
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
    else if (o === 3 && element === 'N' && !charge)
      found.doubles.push({ key: 'nitride', atoms: [i], roots: [] });
    else if (o === 2 && element === 'N' && !charge && beyond.every(edge => edge.o === 1)) {
      if (beyond.length === 1 && atoms[beyond[0].i].el === 'N') {
        if (heavy(beyond[0].i).length > 1 || atoms[beyond[0].i].q) return null;
        found.doubles.push({ key: 'hydrazone', atoms: [i, beyond[0].i], roots: [] });
      } else found.doubles.push({ key: 'imide', atoms: [i], roots: beyond.map(edge => edge.i) });
    } else if (o !== 1) return null;
    else {
      const halide = halideGroup(i, center, adj, atoms),
        cyanate = ['P', 'As', 'Sb', 'S', 'Se', 'Te', 'B', 'Si'].includes(el) && cyanateAt(i, beyond);
      if (cyanate) found.groups.push({ key: CYANATES[element], atoms: cyanate, roots: [] });
      else if (halide) found.groups.push({ key: halide.group, atoms: halide.atoms, roots: [] });
      else if (CHALCOGENS.includes(element)) {
        if (isRingAtom(i, adj, atoms) || beyond.length > 1 || (charge && (charge !== -1 || beyond.length)))
          return null;
        if (
          beyond.length &&
          CHALCOGENS.includes(atoms[beyond[0].i].el) &&
          !isRingAtom(beyond[0].i, adj, atoms) &&
          // The central atom of a sulfur acid is beyond an anhydride link: ácido (sulfo-oxi)fosfônico.
          !heavy(beyond[0].i).some(edge => edge.o !== 1)
        ) {
          const [{ i: end }] = beyond,
            [link, ...others] = heavy(end).filter(edge => edge.i !== i);
          // The salts of the peroxy acids, and the chains of chalcogen atoms, are not provided.
          if (atoms[end].q || others.length || (link && !isOrganylRoot(link, end, adj, atoms))) return null;
          found.groups.push({
            key: element + '-' + atoms[end].el,
            atoms: [i, end],
            root: link?.i ?? null,
            roots: []
          });
          continue;
        }
        const root = beyond[0]?.i ?? null;
        if (root !== null && !isOrganylRoot(beyond[0], i, adj, atoms)) {
          // P-67.3.1: the acyl group, or the other acid, of an anhydride that is an acid too: ácido (acetiloxi)fosfônico,
          // ácido (arsonossulfanil)fosfônico.
          if (!['P', 'As', 'Sb', 'B'].includes(el)) return null;
          found.organyls.push(i);
          found.acyloxy = true;
        } else {
          found.groups.push({ key: element, atoms: [i], root, charge, roots: [] });
          found.hasHydrideEster ||= root !== null && TETRAVALENT.includes(atoms[root].el);
        }
      }
      // P-61.5: nitro and nitroso groups are prefixes, no amides (1-metil-2-nitrosodifosfano).
      else if (charge || (!nitro && isNitroOrNitroso(i, center, adj, atoms))) return null;
      else if (element === 'N' && !isRingAtom(i, adj, atoms)) {
        const [second] = beyond.filter(
          edge =>
            atoms[edge.i].el === 'N' &&
            !(nitro && isNitroOrNitroso(edge.i, i, adj, atoms)) &&
            !halideGroup(edge.i, i, adj, atoms)
        );
        if (second) {
          const terminal = heavy(second.i).filter(edge => edge.i !== i),
            onNitrogen = [...beyond.filter(edge => edge !== second), ...terminal];
          // Chains of three nitrogen atoms, and acyl groups, which are of the senior hydrazide, are not provided.
          if (second.o !== 1 || atoms[second.i].q || isRingAtom(second.i, adj, atoms)) return null;
          if (onNitrogen.some(edge => !isPlainCarbon(edge.i))) return null;
          found.groups.push({
            key: 'hydrazide',
            atoms: [i, second.i],
            roots: beyond.filter(edge => edge !== second).map(edge => edge.i),
            terminalRoots: terminal.map(edge => edge.i)
          });
        } else found.groups.push({ key: 'amide', atoms: [i], roots: beyond.map(edge => edge.i) });
      } else if (element === 'C' || isRingAtom(i, adj, atoms)) found.organyls.push(i);
      // P-67.3.1: ácido bis(dimetilfosfanil)fosfinoso.
      else if (PHOSPHORUS_GROUP.includes(el) && PHOSPHORUS_GROUP.includes(element)) found.organyls.push(i);
      else return null;
    }
  }
  const bondSum = adj[center].reduce((sum, edge) => sum + edge.o, 0),
    // P-67.1.2.3.2: ≡N is in place of both =O and -OH.
    nitrides = found.doubles.filter(({ key }) => key === 'nitride').length,
    hydrogens =
      found.organyls.length +
      (ylidene === undefined ? 0 : 1) +
      hydrogensOf(atoms[center], bondSum) +
      explicitHydrogens(center),
    acid = ACIDS.find(
      entry =>
        entry.element === el &&
        entry.doubles === found.doubles.length &&
        entry.groups === found.groups.length + nitrides + links.length &&
        entry.hydrogens === hydrogens
    );
  // P-67.1.2.6.3: the amides of nitric and nitrous acids.
  // P-68.5.3, P-67.1.2.2: those of the halogen acids, and the hypohalous acids of the other chalcogens.
  const isPlain = ({ key }) =>
    key === 'O' ||
    (key === 'amide' && (el === 'N' || HALOGENS.includes(el))) ||
    (key === 'hydrazide' && el === 'N') ||
    (acid.stem === 'silic' && key === 'cyanate') ||
    (takesPrefixes(acid.stem) && CHALCOGENS.includes(key) && found.groups.some(group => group.key === key));
  if (!acid || (acid.plain && ![...found.doubles, ...found.groups].every(isPlain))) return null;
  if (acid.stem === 'azin' && ylidene !== undefined && found.groups[0].key !== 'O') return null;
  // P-67.1.2.6.1: the amides and hydrazides of azinic, azonic and azonous acids are polyazanes, and the halides of the
  // last one are amines.
  if (
    (acid.stem === 'azin' || acid.stem === 'azon') &&
    ![...found.doubles, ...found.groups].every(
      group => isHydroxyl(group) || (acid.ending === 'ico' && HALOGENS.includes(group.key))
    )
  )
    return null;
  if (takesPrefixes(acid.stem) && found.doubles.some(({ key }) => key !== 'O')) return null;
  // P-67.1.2.4.1.3: a cyanato group replaces an -OH group of an acid; without one the compound is an anhydride.
  if (found.groups.some(isCyanate) && !found.groups.some(group => isHydroxyl(group) && group.root === null))
    return null;
  // P-61.3.2.1: halogen atoms are prefixes of a chain of phosphorus, arsenic or antimony atoms, clorodifosfano.
  if (
    !found.doubles.length &&
    found.groups.every(({ key }) => HALOGENS.includes(key)) &&
    found.organyls.some(atom => isChainHydride(atom, center, adj, atoms))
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
  // P-67.3.1: an anhydride without an -OH group or an ester group is not an acid.
  if (!links.length && found.acyloxy && !found.groups.some(({ key, charge }) => key === 'O' && !charge))
    return null;
  // P-67.1.2.5.2, P-67.1.2.6.2: the halides and amides of boron are substituted boranes.
  if (el === 'B' && !found.groups.some(({ key }) => CHALCOGENS.includes(key))) return null;
  return { ...found, acid };
  /* The atoms of -O-C≡N or an analogue, or null. */
  function cyanateAt(chalcogen, beyond) {
    const [link, ...more] = beyond;
    if (!CYANATES[atoms[chalcogen].el] || more.length || link?.o !== 1 || atoms[link.i].el !== 'C')
      return null;
    const [end, ...others] = heavy(link.i).filter(edge => edge.i !== chalcogen);
    return end?.o === 3 && atoms[end.i].el === 'N' && !others.length ? [chalcogen, link.i, end.i] : null;
  }
  /* A carbon atom with no multiple bond to a heteroatom. */
  function isPlainCarbon(atom) {
    return (
      atoms[atom].el === 'C' &&
      !atoms[atom].q &&
      !adj[atom].some(edge => edge.o >= 2 && atoms[edge.i].el !== 'C' && !['N'].includes(atoms[edge.i].el))
    );
  }
  function explicitHydrogens(atom) {
    return adj[atom].filter(edge => atoms[edge.i].el === 'H').length;
  }
}
/* Whether the group at the end of a bond from an atom of an acid group is that of an ester: on a carbon atom with no
   double-bonded heteroatom, on a ring atom, or that of a silane (fosfonito de etila e metilsilila). */
const isOrganylRoot = ({ i: root, o: order }, bearer, adj, atoms) => {
  const { el, q } = atoms[root];
  if (order !== 1) return false;
  if (el === 'C') return !adj[root].some(edge => edge.o >= 2 && atoms[edge.i].el !== 'C');
  if (q) return false;
  return isRingAtom(root, adj, atoms)
    ? ['N', 'P', 'B', 'Si'].includes(el)
    : el !== 'B' && isHydrideGroup(root, bearer, adj, atoms);
};
/* P-41: the class of the compound by the groups of its center, the senior one it has. */
export function classOf({ groups }) {
  const oxy = groups.filter(isHydroxyl);
  if (oxy.some(({ root }) => root !== null)) return 'ester';
  if (oxy.length) return 'acid';
  if (groups.some(({ key }) => HALIDE_WORDS[key])) return 'halide';
  return groups.some(({ key }) => key === 'amide') ? 'amide' : 'hydrazide';
}
/* The class of the suffixes that is the last one senior to each of these. */
export const RANKED_AFTER = Object.freeze({
  acid: 'carbonicAcid',
  ester: 'carbonicEster',
  halide: 'carbonicHalide',
  amide: 'guanidine',
  hydrazide: 'hydrazide'
});
/* P-42.3, P-42.4, P-42.5: the elements of the acids that have substitutable hydrogen atoms on the central atom, of those
   that have none, and of the monobasic ones, in the order of seniority. */
const ACID_ORDER = Object.freeze([
  ['N', 'P', 'As', 'Sb', 'B'],
  ['P', 'As', 'Sb', 'Si', 'B', 'S', 'Se', 'Te'],
  ['N', ...HALOGENS]
]);
const subclassOf = ({ hydrogens, element }) => (hydrogens ? 0 : ACID_ORDER[1].includes(element) ? 1 : 2);
/* P-67.1.5.2: the atoms and groups on the central atom, in the order of seniority. */
const GROUP_ORDER = Object.freeze([
  ...['O', 'O-O', 'S', 'Se', 'Te'],
  ...HALOGENS,
  ...[
    'azide',
    'cyanide',
    'isocyanide',
    'isocyanate',
    'isothiocyanate',
    'isoselenocyanate',
    'isotellurocyanate'
  ],
  ...['amide', 'hydrazide', 'nitride', 'imide', 'hydrazone']
]);
/* P-41, P-42, P-67.1.5.2: what ranks an acid among others, the lower the senior: its class, its subclass, its element,
   its acidic groups, its oxidation number and then the groups on the central atom. */
function oxoacidRank(found) {
  const { acid, doubles, groups } = found,
    subclass = subclassOf(acid);
  return [
    classRank(RANKED_AFTER[classOf(found)]),
    subclass,
    ACID_ORDER[subclass].indexOf(acid.element),
    -acid.groups,
    -acid.doubles,
    ...[...doubles, ...groups]
      .map(({ key }) => GROUP_ORDER.indexOf(key))
      .map(place => (place < 0 ? GROUP_ORDER.length : place))
      .sort((a, b) => a - b)
  ];
}
/* The senior one of several acids, or null when two have the same rank. */
export function seniorOxoacid(centers) {
  const compare = (a, b) => a.reduce((found, value, k) => found || value - (b[k] ?? 0), 0),
    ranked = centers
      .map(found => ({ found, rank: oxoacidRank(found) }))
      .sort((a, b) => compare(a.rank, b.rank));
  return ranked.length > 1 && !compare(ranked[0].rank, ranked[1].rank) ? null : ranked[0].found;
}

/* A negative atom whose charge no neighbour cancels (the nitro group). */
export const isAnionic = (atom, { atoms, adj }) =>
  atoms[atom].q < 0 && !adj[atom].some(edge => atoms[edge.i].q > 0);
/* P-72.6.2: the oxygen atom of an alcoholate or a phenolate, not of the anion of an acid. */
export const isOlateOxygen = (atom, { atoms, adj }) => {
  const [bearer, ...others] = adj[atom];
  return (
    atoms[atom].el === 'O' &&
    bearer?.o === 1 &&
    !others.length &&
    atoms[bearer.i].el === 'C' &&
    !adj[bearer.i].some(edge => edge.o >= 2 && atoms[edge.i].el !== 'C')
  );
};
export const isIonic = (atom, view) =>
  isAnionic(atom, view) || (view.atoms[atom].q > 0 && !view.adj[atom].some(edge => view.atoms[edge.i].q < 0));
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
  return senior === null || (senior && classRank(senior) <= classRank(RANKED_AFTER.ester)) ? [] : links;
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
  return senior === null || (senior && classRank(senior) <= classRank(RANKED_AFTER.ester)) ? [] : links;
}
/* P-65.7, P-67.1.3.3: an acyl group on a chalcogen atom between two acids makes an anhydride. */
export const hasAnhydrideLink = ({ atoms, adj, heavy }) =>
  heavy.some(
    atom =>
      CHALCOGENS.includes(atoms[atom].el) &&
      adj[atom].filter(
        edge =>
          edge.o === 1 && adj[edge.i].some(other => other.i !== atom && isDoubleChalcogen(other, adj, atoms))
      ).length > 1
  );
/* An acid of phosphorus(V) without infixes, its esters of carbon groups only (phosphorus-acids.js). */
export const isPlainPhosphoric = ({ acid, doubles, groups, hasHydrideEster }) =>
  !hasHydrideEster &&
  acid.element === 'P' &&
  acid.doubles > 0 &&
  [...doubles, ...groups].every(({ key }) => key === 'O');
