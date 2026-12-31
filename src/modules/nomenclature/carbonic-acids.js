import { CHALCOGENS } from '../elements.js';
import {
  addNameAtom,
  addNameBond,
  addPrefix,
  beginOrganyls,
  completePrefixStereodescriptors,
  validateNamedGraph
} from './graph-builder.js';
import { IUPAC_MULTIPLIERS, anionName, hydrogenPrefix } from './lexicon.js';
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
import { IUPAC_FUNCTIONAL_GROUP_SENIORITY, REPLACEMENT_CHALCOGENS } from './suffixes.js';
import { perceiveCharacteristicGroups } from './characteristic-groups.js';
import { parsePrefixNames } from './prefixes.js';
/* P-65.2.1, P-65.2.3, P-65.6.3: carbonic acid, carbamic acid and their analogues, functional parent
   compounds of one carbon atom with no carbon group on it (those of several carbon atoms:
   polycarbonic-acids.js). The atoms in place of those of HO-CO-OH are infixes in alphabetical order (P-65.2.1.2 –
   P-65.2.1.4): carbonocloridotioico, carbonimidotioico, carbamimidotioico; the elements that keep the
   hydrogen, or the organyl groups of the esters, are cited as letters where the infixes do not tell
   them (O-ácido carbamotioico, carbonoditioato de O,S-dimetila). */
const INFIXES = Object.freeze({
  F: 'fluorido',
  Cl: 'clorido',
  Br: 'bromido',
  I: 'iodido',
  azide: 'azido',
  cyanide: 'cianido',
  isocyanide: 'isocianido',
  isocyanate: 'isocianatido',
  isothiocyanate: 'isotiocianatido',
  isoselenocyanate: 'isoselenocianatido',
  isotellurocyanate: 'isotelurocianatido',
  imino: 'imido',
  hydrazono: 'hidrazono',
  peroxy: 'peroxo',
  ...Object.fromEntries(Object.entries(REPLACEMENT_CHALCOGENS).map(([el, { infix }]) => [el, infix]))
});
/* The adjective of an acid from its infixes: the last one takes the ending "-ico". */
const LAST_INFIX = Object.freeze({
  peroxo: 'peroxoico',
  tio: 'tioico',
  seleno: 'selenoico',
  teluro: 'teluroico'
});
function acidAdjective(stem, infixes) {
  if (!infixes.length) return stem.slice(0, -1) + 'ico';
  const counts = new Map();
  for (const infix of infixes.slice().sort()) counts.set(infix, (counts.get(infix) ?? 0) + 1);
  const words = [...counts].map(([infix, count]) => (count > 1 ? IUPAC_MULTIPLIERS[count] : '') + infix),
    last = words.pop(),
    [lastInfix] = [...counts.keys()].slice(-1);
  return [
    ...words,
    last.slice(0, -lastInfix.length) + (LAST_INFIX[lastInfix] ?? lastInfix.slice(0, -1) + 'ico')
  ].reduce((name, word) => (/^[aeiou]/.test(word) ? name.slice(0, -1) : name) + word, stem);
}

/* ---------------------------------------------------------------- structure → name */

/* The adjective of the acid of a center ("carbamico", "carbonoditioico") and whether its letters are
   cited: when some of its chalcogen atoms are replaced and others not. */
function acidOf({ double, hydroxyls, amino, halogen }) {
  const chalcogens = [...(double.imino ? [] : [double.element]), ...hydroxyls.map(item => item.element)],
    replaced = chalcogens.filter(element => element !== 'O');
  return {
    adjective: acidAdjective(amino ? 'carbamo' : 'carbono', [
      ...(halogen ? [INFIXES[halogen.el]] : []),
      ...(double.imino ? [double.hydrazono === undefined ? INFIXES.imino : INFIXES.hydrazono] : []),
      ...hydroxyls.filter(item => item.peroxy).map(() => INFIXES.peroxy),
      ...replaced.map(element => INFIXES[element])
    ]),
    lettered: new Set(chalcogens).size > 1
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
    ) &&
      !(
        IUPAC_FUNCTIONAL_GROUP_SENIORITY.indexOf(kind) < IUPAC_FUNCTIONAL_GROUP_SENIORITY.indexOf('amide') &&
        kind
      )
      ? null
      : undefined;
  const chains = groups.polycarbonic;
  if (chains.length) return chains.length === 1 ? namePolycarbonicChain(chains[0], view, namer) : null;
  if (acids.length > 1 || hasUnnamedSeniorClass(view)) return null;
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
  if (groups.polycarbonic.length || hasUnnamedSeniorClass(view)) return null;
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
  const { adjective, lettered } = acidOf(acid),
    organyls = organylsOf(acid.hydroxyls, lettered, view, covered, namer);
  if (!organyls || heavy.some(atom => !covered.has(atom))) return null;
  if (ions) {
    // Every group is an ester or an anion.
    if (
      acid.hydroxyls.filter(item => item.root === null).length !== ions ||
      acid.hydroxyls.some(item => item.peroxy)
    )
      return null;
    if (!organyls.length) return { name: anionName(prefixes + adjective) };
  }
  const name = esterOrAcidName(prefixes + adjective, acid.hydroxyls, organyls, lettered, ions);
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
  !adj[root].some(edge => edge.o >= 2 && atoms[edge.i].el !== 'C');
/* The organyl groups of the esters: [{prefix, letter}], or null. */
function organylsOf(hydroxyls, lettered, { adj, atoms }, covered, namer) {
  const organyls = [];
  for (const { atoms: own, element, root } of hydroxyls) {
    if (root === null) continue;
    const from = new Set([own.at(-1)]),
      prefix = describeGroup(root, own.at(-1), from, adj, atoms, namer);
    if (!prefix) return null;
    for (const atom of collectSubstituentAtoms(root, from, adj, atoms)) covered.add(atom);
    organyls.push({ prefix, letter: lettered ? element : null });
  }
  return organyls;
}
const byLetter = (a, b) => CHALCOGENS.indexOf(a) - CHALCOGENS.indexOf(b);
/* P-65.6.3.2.1: "ácido …ico", or "…ato de " with the organyl groups in alphanumerical order. */
function esterOrAcidName(acid, hydroxyls, organyls, lettered, ions) {
  if (!organyls.length) {
    const letters = hydroxyls.map(item => item.element).sort(byLetter);
    return (lettered ? letters.join(',') + '-' : '') + 'ácido ' + acid;
  }
  const free = hydroxyls.filter(item => item.root === null).length - ions;
  // Which atom keeps the hydrogen of a partial ester would need a letter: not provided.
  if (free && (lettered || !acid.startsWith('carbon'))) return null;
  const groups = [
      ...groupPrefixLocants(organyls.map(({ prefix, letter }) => ({ prefix, loc: letter })))
    ].sort(([left], [right]) => comparePrefixes(left, right)),
    words = groups.map(([prefix, letters]) => {
      const word = citeOrganylGroup(
        prefix,
        letters.map(() => 1),
        false
      );
      if (!word || !lettered) return word;
      const enclosed = letters.length === 1 && (prefix.compound || /\d/.test(word));
      return letters.sort(byLetter).join(',') + '-' + (enclosed ? enclose(word) : word);
    });
  if (!words.every(Boolean)) return null;
  return hydrogenPrefix(free) + anionName(acid) + ' de ' + words.join(', ').replace(/, (?=[^ ]+$)/, ' e ');
}
/* ---------------------------------------------------------------- name → structure */

const infixPattern = Object.values(INFIXES)
  .map(infix => infix.slice(0, -1))
  .join('|');
const ACID_NAME = new RegExp(
  `^(.*?)-?(hidrogeno)?(?<!di|tri|tetra)(carbon|carbam)(o?(?:(?:di|tri)?(?:${infixPattern})o?i?)*)(?:ico|co)$`
);
/* The infixes of an adjective: elements and groups; null when the text is not made of them. */
function readInfixes(text) {
  const found = [];
  let rest = text.replace(/^o/, '');
  while (rest) {
    const match = new RegExp(`^(di|tri)?(${infixPattern})(?:oi|o(?!i)|$|(?=i))`).exec(rest);
    if (!match) return null;
    const [key] = Object.entries(INFIXES).find(([, infix]) => infix.slice(0, -1) === match[2]);
    found.push(...Array(match[1] === 'di' ? 2 : match[1] === 'tri' ? 3 : 1).fill(key));
    rest = rest.slice(match[0].length).replace(/^i$/, '');
  }
  return found;
}
/* Name reader: the acids and esters of this family (dimetilcarbâmico, N-metilcarbamimidotioato de
   etila, dicarbonato de di-terc-butila). */
export function readCarbonicAcid(
  { s, stereo, nitrogenPrefixes, esterOrganyls, acidLetters, oxide },
  parseName
) {
  const match = ACID_NAME.exec(s);
  if (!match || stereo.length || oxide) return undefined;
  const [, prefixText, hydrogen, stem, tail] = match,
    infixes = readInfixes(tail);
  if (!infixes) return undefined;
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
      hydrazono = take('hydrazono'),
      imino = hydrazono || take('imino'),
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
    const count = halogen || stem === 'carbam' ? 1 : 2,
      peroxides = Array.from({ length: count }, () => take('peroxy')).filter(Boolean).length,
      replaced = infixes.filter(key => REPLACEMENT_CHALCOGENS[key]),
      places = count + (imino ? 0 : 1);
    if (replaced.length !== infixes.length || replaced.length > places) return false;
    const singles = singleElements(replaced, count, places);
    if (!singles) return false;
    const left = replaced.slice();
    for (const element of singles)
      if (element !== 'O') {
        const at = left.indexOf(element);
        if (at < 0) return false;
        left.splice(at, 1);
      }
    if (left.length > (imino ? 0 : 1)) return false;
    const double = addNameAtom(graph, imino ? 'N' : (left[0] ?? 'O'));
    addNameBond(graph, center, double, 2);
    if (hydrazono) {
      nitrogens.push(addNameAtom(graph, 'N'));
      addNameBond(graph, double, nitrogens.at(-1));
    } else if (imino) nitrogens.push(double);
    singles.forEach((element, k) => {
      let atom = addNameAtom(graph, element);
      addNameBond(graph, center, atom);
      if (k >= count - peroxides) {
        const terminal = addNameAtom(graph, 'O');
        addNameBond(graph, atom, terminal);
        atom = terminal;
      }
      free.push(atom);
    });
    return attachPrefixes(nitrogens, imino);
  }
  /* The elements of the hydroxy groups, by the letters of the name where the infixes do not tell. */
  function singleElements(replaced, count, places) {
    if (!replaced.length) return Array(count).fill('O');
    if (replaced.length === places && new Set(replaced).size === 1) return Array(count).fill(replaced[0]);
    const letters = esterOrganyls.length ? esterOrganyls.map(({ atom }) => atom) : (acidLetters ?? []);
    if (!letters.every(Boolean)) return null;
    // The anion of a partial ester: the group left has a replaced atom, if there is one.
    if (letters.length === 1 && count === 2 && esterOrganyls.length) {
      const left = replaced.slice();
      if (letters[0] !== 'O') left.splice(left.indexOf(letters[0]), 1);
      return [letters[0], left[0] ?? 'O'];
    }
    return letters.length === count ? letters.slice() : null;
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
      const at = free.findIndex(i => !atom || graph.atoms[i].el === atom);
      if (at < 0) return null;
      addPrefix(graph, free[at], prefix, parseName);
      free.splice(at, 1);
    }
    // carbonato de metila: the anion of the partial ester.
    if (left) graph.atoms[free[0]].q = -1;
    return functionalName(completePrefixStereodescriptors(validateNamedGraph(graph)));
  }
}
