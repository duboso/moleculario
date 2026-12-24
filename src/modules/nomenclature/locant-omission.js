/* Omission of prefix locants that the substitution of the parent implies (P-14.3.4):
     P-14.3.4.5  every substitutable hydrogen of the parent is replaced by the same prefix:
                 heptafluorobutanoic acid, hexachlorobenzene, decachlorobutane;
     P-14.3.4.6  every substitutable hydrogen of the parent is at the same locant:
                 chlorotrioxetane, chloro(fluoro)trioxetane, hydroxybut-2-ynoic acid.
   Substitutable hydrogens are those of the parent hydride with its suffix (the structure the name
   describes without its prefixes), at the parent's positions, except those of chalcogen atoms and
   of formyl carbons. Both rules leave the suffix and unsaturation locants as they are.
   P-14.3.4.5 also applies to the own prefixes of a substituent group (pentafluoroethyl).
   The writers (render.js, name-tree.js) and the readers (parser.js, prefixes.js) share these
   functions, so a name written without locants is read back to the same structure. */
import { implicitH } from '../chemistry.js';
import { bondingNumberOf } from './bonding-numbers.js';
import { rethrowUnlessRefusal } from './errors.js';
import { fusedHydrideSpelling, fusedTemplateNamed, readFusedHydrogenation } from './fused-rings.js';
import { heteromonocycleHydrideName, ringDoubleLocants } from './heteromonocycles.js';
import { namedGraphsEquivalent } from './verification.js';
import { ringSystemNamed } from './ring-system-hydrides.js';
import { addNameAtom, addNameBond, buildSubstitutiveStructure, parentAtomAt } from './graph-builder.js';
import {
  IUPAC_N_SUBSTITUTABLE_SUFFIX_KINDS,
  IUPAC_SUFFIX_FORMS,
  oxygenKind,
  suffixDoubleBonded
} from './suffixes.js';

const CHALCOGENS = new Set(['O', 'S', 'Se', 'Te']);

/* The substitutable hydrogens of the parent of a description, [{loc, count}] in locant order for
   the positions that have any, or null when the rules are not applied to this parent: a ring
   assembly, a structure with free valences, a suffix with a substitutable nitrogen, or a parent
   with hydro prefixes or added hydrogen. An ester has those of its anion (P-65.6.3.2.1: O-methyl
   (ethylsulfanyl)(imino)ethanethioate). */
function substitutableParentHydrogens(description) {
  const { parent, suffix, attachmentLocants } = description;
  if (parent.assembly || parent.phane || attachmentLocants?.length) return null;
  if (suffix.nitrogenPrefixes?.length) return null;
  // The hydrogens of a suffix nitrogen (amide, amine…) are substitutable too, at locant N.
  if (IUPAC_N_SUBSTITUTABLE_SUFFIX_KINDS.includes(suffix.kind)) return null;
  const hydrogenation = parent.hetero ?? parent.fused;
  if (hydrogenation?.hydro?.length || hydrogenation?.added?.length) return null;
  const g = parentGraph(description);
  if (!g) return null;
  const sums = new Array(g.atoms.length).fill(0);
  for (const bond of g.bonds) {
    sums[bond.a] += bond.o;
    sums[bond.b] += bond.o;
  }
  // The chain-end carbon of an aldehyde suffix is a formyl carbon (P-14.3.4.5).
  const formyl = new Set(
    oxygenKind(suffix.kind) === 'aldehyde' ? (suffix.locants?.length ? suffix.locants : [1]) : []
  );
  const positions = [];
  for (const loc of parentLocants(parent)) {
    const at = parentAtomAt(g, loc);
    if (at < 0) return null;
    const atom = g.atoms[at];
    if (CHALCOGENS.has(atom.el) || formyl.has(loc)) continue;
    const count = implicitH(atom.el, atom.q || 0, sums[at]);
    if (count > 0) positions.push({ loc, count });
  }
  return positions;
}
/* The structure a description names without its prefixes, or null. */
function parentGraph(description) {
  const { parent, suffix } = description,
    withBonds = withRingDoubleBonds(parent, suffix);
  if (!withBonds) return null;
  try {
    return buildSubstitutiveStructure({
      ...description,
      parent: withBonds,
      prefixes: [],
      stereo: [],
      suffix: { ...suffix, nitrogenPrefixes: [], esterOrganyls: [] }
    });
  } catch (error) {
    rethrowUnlessRefusal(error);
    return null;
  }
}
/* A description written from a structure gives a mancude heteromonocycle or a fused parent by
   its hydrogenation only, and a von Baeyer or spiro system by its name; the reader adds the
   double bonds and the skeleton (substitutive-grammar.js). The same are added here, so that the
   parent can be built: null when they cannot be. */
function withRingDoubleBonds(parent, suffix) {
  // A von Baeyer or spiro system is given by its stem and replacement prefixes; its skeleton is
  // read from them.
  if (parent.system && !parent.system.elements) {
    const system = ringSystemNamed(parent.system.replacement, parent.system.stem);
    return system && { ...parent, system };
  }
  const doubleBonded = suffixDoubleBonded(suffix.kind),
    suffixLocants = suffix.locants?.length ? suffix.locants : [];
  if (parent.fused && !parent.fused.doubles) {
    const hydride = readFusedHydrogenation({ fused: parent.fused }, suffixLocants, doubleBonded, null, []);
    return hydride && { ...parent, fused: hydride.fused };
  }
  if (parent.hetero?.mancude && !parent.hetero.doubles) {
    const saturated = [...parent.hetero.indicated, ...(doubleBonded ? suffixLocants : [])],
      doubles = ringDoubleLocants(parent.hetero.elements, saturated);
    return doubles && { ...parent, hetero: { ...parent.hetero, doubles } };
  }
  return parent;
}
function parentLocants(parent) {
  if (parent.fused) return fusedTemplateNamed(parent.fused.name).locants;
  const size = parent.system ? parent.system.size : parent.length;
  return Array.from({ length: size }, (_, k) => k + 1);
}
/* Whether the prefix locants of a description are implied by P-14.3.4.5 or P-14.3.4.6.
   `sameGroup(a, b)` tells whether two prefixes are cited as the same prefix. */
export function prefixLocantsImplied(description, sameGroup) {
  return (
    dionePrefixesImplied(description) ||
    locatedAsImplied(substitutableParentHydrogens(description), description.prefixes, sameGroup) ||
    Boolean(lonePrefixPositions(description))
  );
}
/* P-64.2.1.3: the two groups of ethanedione have one place each (difeniletanodiona). */
function dionePrefixesImplied({ parent, suffix, prefixes, attachmentLocants }) {
  return (
    !attachmentLocants?.length &&
    suffixFillsPair(suffix.kind, suffix.locants, parent) &&
    prefixes.length === 2 &&
    prefixes[0].loc !== prefixes[1].loc
  );
}
/* Whether two ketone suffixes are on the two atoms of a chain. */
export const suffixFillsPair = (kind, locants, { length, cyclic, doubles = [] }) =>
  oxygenKind(kind) === 'ketone' && !cyclic && length === 2 && locants?.length === 2 && !doubles.length;
/* P-14.3.4.3: a lone prefix takes no locant on a parent compound whose substitutable positions are all
   equivalent (ácido clorobutanodioico, feniloxirano, clorocoroneno); the first of them, or null. The book
   cites it beside other locants of the name (2-(hydroxymethyl)benzene-1,4-diol) and with those of a
   stereodescriptor. */
function lonePrefixPositions(description) {
  const { parent, suffix, prefixes, stereo = [] } = description,
    organyls = new Set((suffix.esterOrganyls ?? []).map(({ prefix }) => prefix.text));
  if (
    prefixes.length !== 1 ||
    stereo.length ||
    suffix.cations?.length ||
    suffix.acidHydrogens ||
    organyls.size > 1 ||
    (organyls.size && suffix.esterOrganyls.length !== suffix.locants.length) ||
    (suffix.kind && (parent.cyclic || IUPAC_SUFFIX_FORMS[suffix.kind]?.form !== 'chainEnd')) ||
    nameHasLocants(parent)
  )
    return null;
  return equivalentPositions(description);
}
/* The substitutable positions of a parent when they are all equivalent, or null: a mark on any of them
   gives the same structure. */
function equivalentPositions(description) {
  const positions = substitutableParentHydrogens(description);
  if (!positions?.length) return null;
  const marked = positions.map(({ loc }) => {
      const graph = parentGraph(description);
      addNameBond(graph, parentAtomAt(graph, loc), addNameAtom(graph, 'F'));
      return graph;
    }),
    [first, ...others] = marked.map(({ atoms, bonds }) => ({
      atoms: atoms.map((atom, id) => ({ ...atom, id })),
      bonds
    }));
  return others.every(other => namedGraphsEquivalent(first, other)) ? positions.map(({ loc }) => loc) : null;
}
/* Whether the name of a parent hydride has locants. */
function nameHasLocants({ hetero, fused, system, doubles, triples, length }) {
  if (system) return true;
  if (fused) return /\d/.test(fusedHydrideSpelling({ hydro: [], ...fused })?.base ?? '1');
  if (hetero)
    return /\d/.test(
      heteromonocycleHydrideName(
        hetero.elements,
        hetero.elements.map((_, k) => hetero.indicated.includes(k + 1)),
        hetero.mancude
      )?.base ?? '1'
    );
  return length > 2 && doubles.length + triples.length > 0;
}
/* P-14.3.4.3: the locant of the only suffix of a heterocycle or fused parent with equivalent positions
   (ácido pirazinacarboxílico, coronenol), the first of them; or null. */
export function loneSuffixLocant(parent) {
  if ((!parent.hetero && !parent.fused) || nameHasLocants(parent)) return null;
  return equivalentPositions({ parent, suffix: { kind: null, locants: [] }, prefixes: [] })?.[0] ?? null;
}
/* P-14.3.4.5: whether the suffixes take every position of a monocycle with one hydrogen on each atom
   (benzeno-hexol, ácido benzeno-hexacarboxílico). */
export const suffixFillsRing = (count, { length, aromatic }) => Boolean(aromatic) && count === length;
/* The locants of prefixes read without locants, as P-14.3.4.5 or P-14.3.4.6 implies them, in the
   order of `prefixes`; or null when neither rule gives them. */
export function impliedPrefixLocants(description, sameGroup) {
  const { suffix, parent, prefixes } = description,
    lone = lonePrefixPositions(description);
  const locants =
    suffixFillsPair(suffix.kind, suffix.locants, parent) && prefixes.length === 2
      ? [1, 2]
      : (impliedLocants(substitutableParentHydrogens(description), prefixes, sameGroup) ??
        (lone && [lone[0]]));
  if (!locants) return null;
  // The prefixes must fit there: a prefix with a double bond, or more prefixes than hydrogens at
  // one position, give no structure.
  const located = description.prefixes.map((entry, k) => ({ ...entry, loc: locants[k] }));
  try {
    if (!buildSubstitutiveStructure({ ...description, prefixes: located })) return null;
  } catch (error) {
    rethrowUnlessRefusal(error);
    return null;
  }
  return prefixLocantsImplied({ ...description, prefixes: located }, sameGroup) ? locants : null;
}
/* P-14.3.4.5 for the own prefixes of an alkyl group (pentafluoroethyl, but 2,2,2-trifluoroethyl):
   its chain of `length` carbons with the free valence at `attachment`. P-14.3.4.6 is stated for
   parent compounds only (3-chloroprop-1-yn-1-yl). */
export function chainGroupPrefixLocantsImplied(group, sameGroup) {
  return locatedAsImplied(chainGroupHydrogens(group), group.prefixes, sameGroup, false);
}
export function impliedChainGroupPrefixLocants(group, sameGroup) {
  const positions = chainGroupHydrogens(group),
    locants = impliedLocants(positions, group.prefixes, sameGroup, false);
  if (!locants) return null;
  const located = group.prefixes.map((entry, k) => ({ ...entry, loc: locants[k] }));
  return chainGroupPrefixLocantsImplied({ ...group, prefixes: located }, sameGroup) ? locants : null;
}
/* The hydrogens of a carbon chain group with one free valence, a single bond or a double one
   (`bond`), [{loc, count}]. */
function chainGroupHydrogens({ length, attachment, doubles = [], triples = [], bond = 1 }) {
  const order = loc => (doubles.includes(loc) ? 2 : triples.includes(loc) ? 3 : 1),
    positions = [];
  for (let loc = 1; loc <= length; loc++) {
    const bonded =
      (loc > 1 ? order(loc - 1) : 0) + (loc < length ? order(loc) : 0) + (loc === attachment ? bond : 0);
    if (bonded < 4) positions.push({ loc, count: 4 - bonded });
  }
  return positions;
}
/* P-14.3.4.6 (with `onePosition`): every prefix at the one position with hydrogen; P-14.3.4.5:
   one prefix, as many at each position as it has hydrogens. */
function locatedAsImplied(positions, prefixes, sameGroup, onePosition = true) {
  if (!positions?.length || !prefixes.length) return false;
  if (onePosition && positions.length === 1) return prefixes.every(({ loc }) => loc === positions[0].loc);
  if (!prefixes.every(({ prefix }) => sameGroup(prefix, prefixes[0].prefix))) return false;
  return (
    positions.every(({ loc, count }) => prefixes.filter(entry => entry.loc === loc).length === count) &&
    prefixes.every(({ loc }) => positions.some(position => position.loc === loc))
  );
}
function impliedLocants(positions, prefixes, sameGroup, onePosition = true) {
  if (!positions?.length || !prefixes.length) return null;
  if (onePosition && positions.length === 1) return prefixes.map(() => positions[0].loc);
  if (!prefixes.every(({ prefix }) => sameGroup(prefix, prefixes[0].prefix))) return null;
  const locants = positions.flatMap(({ loc, count }) => Array(count).fill(loc));
  return locants.length === prefixes.length ? locants : null;
}
/* P-62.3.1.4, P-68.4.3.7: whether the imine groups of a parent of one atom take all of its bonds, so that
   its prefixes can only be on their nitrogen atoms, one on each, and take no locants
   (diciclo-hexilmetanodiimina, etil(metil)-λ⁴-sulfanodiimina). */
export function iminesFillParent({ length, cyclic, mononuclear }, { kind, locants }) {
  return (
    kind === 'imine' && length === 1 && !cyclic && 2 * locants.length === bondingNumberOf(mononuclear ?? 'C')
  );
}
/* P-14.3.4.3, P-14.3.4.5: the N locants of a urea with one group, or with the same group in its four places,
   which are not cited (metilureia, tetrametilureia); or null. */
export function ureaPrefixLocants(kind, prefixes, sameGroup) {
  if (oxygenKind(kind) !== 'urea') return null;
  if (prefixes.length === 1) return ['N'];
  return prefixes.length === 4 && prefixes.every(({ prefix }) => sameGroup(prefix, prefixes[0].prefix))
    ? ['N', 'N', 'N′', 'N′']
    : null;
}
/* Whether two prefix trees are cited as the same prefix. */
export function samePrefix(a, b) {
  return a === b || a.text === b.text;
}
