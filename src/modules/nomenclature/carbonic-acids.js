import {
  compareGroupLetters,
  estersTakeLetters,
  isPeroxyPair,
  lettersOfAcid,
  peroxyLetters
} from './peroxy-groups.js';
import { assignChalcogens, infixedAdjective, readInfixes } from './replacement-infixes.js';
import { CHALCOGENS } from '../elements.js';
import {
  addNameAtom,
  addNameBond,
  addPrefix,
  beginOrganyls,
  completePrefixStereodescriptors,
  validateNamedGraph
} from './graph-builder.js';
import { anionName, hydrogenPrefix } from './lexicon.js';
import { functionalName } from './name-composition.js';
import {
  citeOrganylGroup,
  compareNamesAlphanumerically,
  comparePrefixes,
  enclose,
  groupPrefixLocants
} from './name-tree.js';
import { isSulfuricEster } from './functional-class.js';
import { HALIDE_STRUCTURES } from './acyl-halide-groups.js';
import { CARBONIC_CLASSES, HALIDE_KEYS } from './carbonic-centers.js';
import { collectSubstituentAtoms, isDoubleChalcogen, isEsterRoot } from './perception.js';
import { namePolycarbonicChain } from './polycarbonic-acids.js';
import { selectPrincipalCharacteristicGroup } from './principal-group.js';
import { citeNamePrefixes } from './render.js';
import { describeGroup, describeNitrogenSubstituent } from './substituents.js';
import { isRingAtom } from './ring-perception.js';
import { REPLACEMENT_CHALCOGENS } from './replacement-chalcogens.js';
import { classRank } from './suffixes.js';
import { perceiveCharacteristicGroups } from './characteristic-groups.js';
import { parsePrefixNames } from './prefixes.js';
/* P-65.2.1, P-65.2.3, P-65.6.3: carbonic acid, carbamic acid and their analogues, functional parent
   compounds of one carbon atom with no carbon group on it (those of several carbon atoms:
   polycarbonic-acids.js). The atoms in place of those of HO-CO-OH are infixes in alphabetical order (P-65.2.1.2 –
   P-65.2.1.4): carbonocloridotioico, carbonimidotioico, carbamimidotioico; the elements that keep the
   hydrogen, or the organyl groups of the esters, are cited as letters where the infixes do not tell
   them (O-ácido carbamotioico, carbonoditioato de O,S-dimetila). */
/* P-65.2.1.4: the only infixes in parentheses are those of the peroxy groups. */
const carbonicAdjective = (stem, keys) => infixedAdjective(stem, keys, 'ico', isMarked),
  isMarked = key => isPeroxyPair(key) && key !== 'O-O';

/* ---------------------------------------------------------------- structure → name */

/* The acid of a center: {adjective ("carbamico", "carbonoditioico"), keys (of its -OH groups and their analogues),
   atDoubles (the chalcogen atom of its double bond, if any)}. */
function acidOf({ double, hydroxyls, amino, halogen }) {
  const keys = hydroxyls.map(({ key }) => key),
    atDoubles = double.imino ? [] : [double.element];
  return {
    adjective: carbonicAdjective(
      amino ? 'carbam' : 'carbon',
      [
        ...(halogen ? [halogen.el] : []),
        ...(double.imino ? [double.hydrazono === undefined ? 'imide' : 'hydrazone'] : []),
        ...keys,
        ...atDoubles
      ].filter(key => key !== 'O')
    ),
    keys,
    atDoubles
  };
}
/* P-41: the classes senior to these esters that no other name provides, so that the principal group is
   not theirs: another ester of a sulfonic or sulfinic acid (P-65.6.3.2) and an anhydride (P-65.7). */
function hasUnnamedSeniorClass({ atoms, adj, heavy }) {
  const isAcyl = atom =>
    ['C', 'S', 'P', 'Se', 'Te'].includes(atoms[atom].el) &&
    adj[atom].some(edge => isDoubleChalcogen(edge, adj, atoms));
  return heavy.some(atom => {
    if (!CHALCOGENS.includes(atoms[atom].el)) return false;
    const acyl = adj[atom].filter(edge => edge.o === 1 && isAcyl(edge.i));
    return (
      acyl.length > 1 ||
      acyl.some(edge => ['S', 'Se', 'Te'].includes(atoms[edge.i].el) && !isSulfuricEster(edge.i, adj, atoms))
    );
  });
}
/* The name of a compound whose senior class is such an acid or its ester: null when it cannot be named
   here (two of them: multiplicative names), undefined when it is not one. */
export function nameCarbonicAcid(view, namer, ions = 0) {
  const { atoms } = view,
    groups = perceiveCharacteristicGroups(view),
    acids = groups.carbonicAcids;
  if (!acids.length) return undefined;
  const kind = selectPrincipalCharacteristicGroup(view, groups)?.kind;
  if (!CARBONIC_CLASSES.includes(kind))
    // P-68.3.1.1.1: hydroxylamine-O-carboxamide with groups on its nitrogen atoms and the like, not provided: nothing
    // below an amide is their principal group. The carbamates of oximes are formamides (carbonyl-groups.js).
    return acids.some(
      ({ center, hydroxyls }) =>
        hydroxyls.some(({ root }) => root !== null && atoms[root].el === 'N') &&
        !groups.carbonyls.some(group => group.c === center && group.isAmide)
    ) && !(classRank(kind) < classRank('amide') && kind)
      ? null
      : undefined;
  const chains = groups.polycarbonic;
  if (chains.length) return chains.length === 1 ? namePolycarbonicChain(chains[0], view, namer) : null;
  if (acids.length > 1 || (kind !== 'carbonicAcid' && hasUnnamedSeniorClass(view))) return null;
  return nameByCarbonicCenter(acids[0], view, namer, ions)?.name ?? null;
}
/* P-45.2.1, P-45.5, P-65.6.3.3.4.2: the name of a compound with several acids of this kind, or their esters, that no
   polyvalent group joins: the parent is the acid with the most prefixes and, among equals, the first in alphanumerical
   order; the others are prefixes ({1-[(benziloxicarbonil)amino]propan-2-il}carbamato de terc-butila). null when their
   classes differ. */
export function nameSeniorCarbonicAcid(view, namer) {
  const groups = perceiveCharacteristicGroups(view),
    kind = selectPrincipalCharacteristicGroup(view, groups)?.kind,
    freeHydroxyls = ({ hydroxyls }) => hydroxyls.filter(item => item.root === null).length,
    ofClass = groups.carbonicAcids.filter(acid => kind !== 'carbonicAcid' || freeHydroxyls(acid)),
    // P-43, P-65.6.3.3.4.2: an acid is senior to those modified from it, a carbonate to a carbamate.
    carbonic = ofClass.filter(acid => acidOf(acid).adjective === 'carbonico'),
    acids = carbonic.length ? carbonic : ofClass;
  if (groups.carbonicAcids.length < 2 || !CARBONIC_CLASSES.includes(kind)) return null;
  if (groups.polycarbonic.length || (kind !== 'carbonicAcid' && hasUnnamedSeniorClass(view))) return null;
  if (new Set(acids.map(acid => acidOf(acid).adjective + freeHydroxyls(acid))).size > 1) return null;
  const names = acids.map(acid => nameByCarbonicCenter(acid, view, namer));
  if (!names.every(Boolean)) return null;
  const [first] = names.sort(
    (a, b) =>
      b.count - a.count ||
      compareNamesAlphanumerically(a.acid, b.acid) ||
      compareNamesAlphanumerically(a.name, b.name)
  );
  return first.name;
}
/* The name on the acid of one center: {name, acid (its adjective with the prefixes), count (of prefixes)}, or null. */
function nameByCarbonicCenter(acid, view, namer, ions = 0) {
  const { atoms, adj, heavy } = view;
  if (acid.hydroxyls.some(({ root }) => root !== null && !isOrganylRoot(root, adj, atoms))) return null;
  const covered = new Set([acid.center, acid.double.atom, ...acid.hydroxyls.flatMap(item => item.atoms)]);
  if (acid.amino) covered.add(acid.amino.atom);
  for (const atom of acid.halogen?.atoms ?? []) covered.add(atom);
  if (acid.double.hydrazono !== undefined) covered.add(acid.double.hydrazono);
  const onNitrogen = (nitrogen, roots) =>
    roots.map(root => {
      for (const atom of collectSubstituentAtoms(root, new Set([nitrogen]), adj, atoms)) covered.add(atom);
      return describeNitrogenSubstituent(nitrogen, root, adj, atoms, namer);
    });
  const amino = acid.amino ? onNitrogen(acid.amino.atom, acid.amino.roots) : [],
    imino = onNitrogen(acid.double.hydrazono ?? acid.double.atom, acid.double.roots);
  if (![...amino, ...imino].every(Boolean)) return null;
  // P-65.2.1.1: one nitrogen atom takes no locant (dimetilcarbâmico); beside an imino group, N and N′.
  const located = acid.double.imino,
    prefixes = citeNamePrefixes(
      located ? new Map() : new Map([...groupPrefixLocants(amino.map(prefix => ({ prefix, loc: 1 })))]),
      located
        ? [
            ...amino.map(prefix => ({ loc: 'N', prefix })),
            ...imino.map(prefix => ({ loc: acid.amino ? 'N′' : 'N', prefix }))
          ]
        : [],
      true
    );
  if (prefixes === null) return null;
  const { adjective, keys, atDoubles } = acidOf(acid),
    organyls = organylsOf(acid.hydroxyls, view, covered, namer);
  if (!organyls || heavy.some(atom => !covered.has(atom))) return null;
  if (ions) {
    // Every group is an ester or an anion.
    if (acid.hydroxyls.filter(item => item.root === null).length !== ions || keys.some(isPeroxyPair))
      return null;
    if (!organyls.length) return { name: anionName(prefixes + adjective) };
  }
  const name = esterOrAcidName(prefixes + adjective, { keys, atDoubles }, organyls, ions);
  return name && { name, acid: prefixes + adjective, count: amino.length + imino.length };
}
/* P-65.6.3.3.5, P-72.2.2.2.1.1: the anions of the partial esters of these acids, carbonato de metila,
   carbonoditioato de O-etila (xanthate), and those without esters, carbonotritioato; null for another
   structure. `viewOf` gives the view of a structure. */
export function nameCarbonateAnion(structure, viewOf, namer) {
  const charged = structure.atoms.filter(atom => atom.q);
  if (!charged.length || charged.length > 2) return null;
  if (charged.some(atom => atom.q !== -1 || (atom.el !== 'O' && !REPLACEMENT_CHALCOGENS[atom.el])))
    return null;
  const view = viewOf({
    atoms: structure.atoms.map(atom =>
      atom.q ? { ...atom, q: 0, ...(Number.isInteger(atom.hx) ? { hx: atom.hx + 1 } : {}) } : atom
    ),
    bonds: structure.bonds
  });
  if (!view) return null;
  const [center, ...others] = perceiveCharacteristicGroups(view).carbonicAcids,
    onAcid = i => center.hydroxyls.some(item => item.root === null && item.atoms.at(-1) === i);
  if (!center || others.length || !structure.atoms.every((atom, i) => !atom.q || onAcid(i))) return null;
  return nameCarbonicAcid(view, namer, charged.length) ?? null;
}
const isOrganylRoot = (root, adj, atoms) =>
  isEsterRoot(root, atoms, atom => isRingAtom(atom, adj, atoms)) &&
  (atoms[root].el === 'Bi' || !adj[root].some(edge => edge.o >= 2 && atoms[edge.i].el !== 'C'));
/* The organyl groups of the esters: [{prefix, key}], or null. */
function organylsOf(hydroxyls, { adj, atoms }, covered, namer) {
  const organyls = [];
  for (const { atoms: own, key, root } of hydroxyls) {
    if (root === null) continue;
    const from = new Set([own.at(-1)]),
      prefix = describeGroup(root, own.at(-1), from, adj, atoms, namer);
    if (!prefix) return null;
    for (const atom of collectSubstituentAtoms(root, from, adj, atoms)) covered.add(atom);
    organyls.push({ prefix, key });
  }
  return organyls;
}
/* P-65.6.3.2.1: "ácido …ico", or "…ato de " with the organyl groups in alphanumerical order. */
function esterOrAcidName(acid, { keys, atDoubles }, organyls, ions) {
  if (!organyls.length) {
    const letters = lettersOfAcid(keys, atDoubles);
    return (letters.length ? letters.map(peroxyLetters).join(',') + '-' : '') + 'ácido ' + acid;
  }
  const free = keys.length - organyls.length - ions,
    alike = new Set(organyls.map(({ prefix }) => prefix)).size === 1 && organyls.length === keys.length,
    lettered = estersTakeLetters(keys, atDoubles, alike);
  // Which atom keeps the hydrogen of a partial ester would need a letter: not provided.
  if (free && (lettered || !acid.startsWith('carbon'))) return null;
  const groups = [
      ...groupPrefixLocants(organyls.map(({ prefix, key }) => ({ prefix, loc: lettered ? key : null })))
    ].sort(([left], [right]) => comparePrefixes(left, right)),
    words = groups.map(([prefix, own]) => {
      const word = citeOrganylGroup(
        prefix,
        own.map(() => 1),
        false
      );
      if (!word || !lettered) return word;
      const enclosed = own.length === 1 && (prefix.compound || /\d/.test(word));
      return (
        own.sort(compareGroupLetters).map(peroxyLetters).join(',') + '-' + (enclosed ? enclose(word) : word)
      );
    });
  if (!words.every(Boolean)) return null;
  return hydrogenPrefix(free) + anionName(acid) + ' de ' + words.join(', ').replace(/, (?=[^ ]+$)/, ' e ');
}
/* ---------------------------------------------------------------- name → structure */

/* The parts of an adjective: {prefixText, hydrogen, stem, infixes}, or null. */
function readAdjective(text) {
  const [, before, stem, tail] =
    /^(.*)(?<!di|tri|tetra)(carbon|carbam)((?:(?!carbon|carbam).)*?)ico\)?$/.exec(text) ?? [];
  if (!stem) return null;
  const infixes = readInfixes(tail, isMarked);
  // The name is written back so that only one spelling is read.
  if (!infixes || !text.endsWith(carbonicAdjective(stem, infixes))) return null;
  const [, prefixText, hydrogen] = /^(.*?)-?(hidrogeno)?$/.exec(before);
  return { prefixText, hydrogen, stem, infixes };
}
/* Name reader: the acids and esters of this family (dimetilcarbâmico, N-metilcarbamimidotioato de
   etila, dicarbonato de di-terc-butila). */
export function readCarbonicAcid(
  { s, stereo, nitrogenPrefixes, esterOrganyls, acidLetters, oxides },
  parseName
) {
  const parts = readAdjective(s);
  if (!parts || stereo.length || oxides.length) return undefined;
  const { prefixText, hydrogen, stem, infixes } = parts;
  const graph = { atoms: [], bonds: [] },
    free = [];
  if (!buildCenter()) return null;
  return attachOrganyls();

  function buildCenter() {
    const take = key => {
        const at = infixes.indexOf(key);
        if (at >= 0) infixes.splice(at, 1);
        return at >= 0;
      },
      center = addNameAtom(graph, 'C'),
      halogen = HALIDE_KEYS.find(take),
      hydrazono = take('hydrazone'),
      imino = hydrazono || take('imide'),
      nitrogens = [];
    if (halogen) {
      const own = [];
      for (const [element, at, order, q = 0] of HALIDE_STRUCTURES[halogen]) {
        const atom = addNameAtom(graph, element);
        graph.atoms[atom].q = q;
        addNameBond(graph, at < 0 ? center : own[at], atom, order);
        own.push(atom);
      }
    }
    if (stem === 'carbam') {
      if (halogen) return false;
      nitrogens.push(addNameAtom(graph, 'N'));
      addNameBond(graph, center, nitrogens[0]);
    }
    const organyls = esterOrganyls.length,
      places = halogen || stem === 'carbam' ? 1 : 2,
      told = infixes.every(key => CHALCOGENS.includes(key) || isPeroxyPair(key))
        ? assignChalcogens(infixes, {
            ...{ places, doubles: imino ? 0 : 1 },
            cited: (organyls ? esterOrganyls.map(({ atom }) => atom) : (acidLetters ?? [])).filter(Boolean),
            ...{ isIon: organyls > 0 && organyls < places && !hydrogen, chargeFirst: true }
          })
        : null;
    if (!told) return false;
    const double = addNameAtom(graph, imino ? 'N' : told.atDoubles[0]);
    addNameBond(graph, center, double, 2);
    if (hydrazono) {
      nitrogens.push(addNameAtom(graph, 'N'));
      addNameBond(graph, double, nitrogens.at(-1));
    } else if (imino) nitrogens.push(double);
    for (const key of told.bearers) {
      let bearer = center;
      for (const element of key.split('-')) {
        const atom = addNameAtom(graph, element);
        addNameBond(graph, bearer, atom);
        bearer = atom;
      }
      free.push({ atom: bearer, key });
    }
    return attachPrefixes(nitrogens, imino);
  }
  function attachPrefixes(nitrogens, imino) {
    const read = prefixText ? parsePrefixNames(prefixText, parseName, true) : [];
    if (!read || (read.length && imino) || read.some(entry => !entry.unlocated)) return false;
    if (read.length && !nitrogens.length) return false;
    for (const { prefix } of read) addPrefix(graph, nitrogens[0], prefix, parseName);
    for (const { loc, prefix } of nitrogenPrefixes) {
      const nitrogen = { N: nitrogens[0], 'N′': nitrogens[1] }[loc];
      if (nitrogen === undefined) return false;
      addPrefix(graph, nitrogen, prefix, parseName);
    }
    return true;
  }
  function attachOrganyls() {
    const left = esterOrganyls.length ? free.length - esterOrganyls.length - (hydrogen ? 1 : 0) : 0;
    if (left < 0 || (hydrogen && !esterOrganyls.length)) return null;
    beginOrganyls(graph);
    for (const { prefix, atom } of esterOrganyls) {
      const at = free.findIndex(({ key }) => !atom || key === atom);
      if (at < 0) return null;
      addPrefix(graph, free[at].atom, prefix, parseName);
      free.splice(at, 1);
    }
    // carbonato de metila: the anion of the partial ester.
    if (left) graph.atoms[free[0].atom].q = -1;
    return functionalName(completePrefixStereodescriptors(validateNamedGraph(graph)));
  }
}
