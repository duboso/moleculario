/* The prefixes of the groups formed from an acid, an amide or a hydrazide, as trees (name-tree.js): an acyl group
   (acetil ← ácido acético, P-65.1.7), an acylamino group (acetamido ← acetamida, P-66.1.1.4.4) and an acylhydrazido
   one (aceto-hidrazido ← aceto-hidrazida, P-66.3.2.3). Each has in `source` the substitutive description of the
   compound it is formed from, {parent, suffix, prefixes, stereo}, and its spelling comes from it, with the ending of
   the group in place of that of the suffix (groupEnding, suffixes.js). The groups of the acids that are functional
   parents (carbonocianidoil) have only their names. */
import { acylPrefixNamed, acylaminoPrefixNamed } from './acyl-names.js';
import { nitrogenLocant, readNitrogenLocant } from './lexicon.js';
import { acylPrefix, isPrefix, simplePrefix } from './name-tree.js';
import { renderSubstitutiveName } from './render.js';
import { amideOfAcid, suffixForm, suffixRole } from './suffixes.js';

/* ---------------------------------------------------------------- the compounds */

const picked = (source, fields) =>
  source ? Object.fromEntries(fields.map(field => [field, source[field] ?? []])) : null;
/* What the name of a compound says of it, in one form for the description made from a structure and for that read
   from a name: equal compounds give equal trees. */
export function compoundOf({ parent, suffix, prefixes, stereo }) {
  const located = list => list.map(({ loc, prefix }) => ({ loc, prefix }));
  return {
    parent: {
      length: parent.length,
      cyclic: parent.cyclic,
      aromatic: parent.aromatic,
      mononuclear: parent.mononuclear ?? null,
      heteroChain: parent.heteroChain ?? null,
      // Those of benzene are in its name.
      doubles: parent.aromatic ? [] : parent.doubles,
      triples: parent.triples,
      dehydro: parent.dehydro ?? [],
      hetero: picked(parent.hetero, ['elements', 'indicated', 'mancude', 'hydro', 'added']),
      fused: picked(parent.fused, ['name', 'indicated', 'hydro', 'added', 'saturated']),
      assembly: picked(parent.assembly, [
        'count',
        'unit',
        'junctions',
        'indicated',
        'hydro',
        'added',
        'replaced'
      ]),
      phane: picked(parent.phane, ['skeleton', 'amplificants', 'indicated', 'hydro', 'added', 'replaced']),
      system: picked(parent.system, ['stem', 'replacement'])
    },
    suffix: {
      kind: suffix.kind,
      locants: suffix.locants,
      skeletalIons: suffix.skeletalIons ?? [],
      nitrogenPrefixes: located(suffix.nitrogenPrefixes ?? [])
    },
    prefixes: located(prefixes).sort((a, b) => a.loc - b.loc || (a.prefix.text < b.prefix.text ? -1 : 1)),
    stereo: stereo.map(({ loc, kind }) => ({ loc, kind }))
  };
}
/* The compound of a description whose only suffix has the role `role` (suffixRole); null for another. */
const compoundWith = (description, role) =>
  description?.suffix.locants.length === 1 &&
  !description.suffix.oxides?.length &&
  !description.suffix.esterOrganyls?.length &&
  suffixRole(description.suffix.kind) === role
    ? compoundOf(description)
    : null;

/* ---------------------------------------------------------------- their groups */

const spelled = (compound, forms) =>
  renderSubstitutiveName({ ...compound, suffix: { ...compound.suffix, forms } });
function acylOfCompound(compound) {
  const name = compound && amideOfAcid(compound.suffix.kind) && spelled(compound, 'acyl');
  return name ? acylPrefixNamed(name, compound) : null;
}
function amidoOfCompound(compound) {
  const name = compound && spelled(compound, 'amido');
  return name ? acylaminoPrefixNamed(name, compound) : null;
}
/* The acyl group of the acid that is described. */
export const acylPrefixOf = description => acylOfCompound(compoundWith(description, 'acid'));
/* The acylamino group of the amide that is described. */
export const acylaminoPrefixOf = description => amidoOfCompound(compoundWith(description, 'amide'));
/* The acylhydrazido group of the hydrazide that is described, whose free valence takes the atom N′. */
export function acylhydrazidoPrefixOf(description) {
  const compound = compoundWith(description, 'hydrazide');
  return compound?.suffix.nitrogenPrefixes.some(({ loc }) => readNitrogenLocant(loc).primes === 1)
    ? null
    : amidoOfCompound(compound);
}
/* The acylamino group with this acyl group: the amide of its acid. An imino nitrogen atom, N in the acid, is N′ there:
   N-hidroxietanimidoil, N′-hidroxietanimidamido. */
export function acylaminoPrefixOfAcyl(acyl) {
  const acid = acyl?.kind === 'acyl' ? acyl.source : null,
    kind = acid && amideOfAcid(acid.suffix.kind);
  if (!kind) return null;
  const nitrogenPrefixes = acid.suffix.nitrogenPrefixes.map(({ loc, prefix }) => {
    const { primes, at } = readNitrogenLocant(loc);
    return { loc: nitrogenLocant(at, primes + 1), prefix };
  });
  return amidoOfCompound({ ...acid, suffix: { ...acid.suffix, kind, nitrogenPrefixes } });
}

/* ---------------------------------------------------------------- hydrazine */

const HYDRAZINE = Object.freeze({
    length: 2,
    cyclic: false,
    aromatic: false,
    heteroChain: 'hidrazina',
    doubles: [],
    triples: []
  }),
  HYDRAZINECARBONYL = 'hidrazinacarbonil',
  hydrazineAcid = (kind, prefixes, stereo) =>
    compoundOf({ parent: HYDRAZINE, suffix: { kind, locants: [1] }, prefixes, stereo });
/* P-66.3.2.1: the acyl group of the acid of suffix `kind` on a hydrazine, from the hydrazinyl group: fenil-hidrazinil,
   2-fenil-hidrazina-1-carbonil. */
export function hydrazineAcylPrefixOf(hydrazinyl, kind) {
  if (hydrazinyl?.kind === 'simple' ? hydrazinyl.name !== 'hidrazinil' : hydrazinyl?.unit !== 'hidrazin')
    return null;
  const { prefixes = [], stereo = [] } = hydrazinyl;
  if (!prefixes.length && suffixForm(kind).class === 'acid') return simplePrefix(HYDRAZINECARBONYL);
  // The others are compound, also without prefixes: 2-(hidrazinacarbotioil)hidrazin-1-il.
  const acid = hydrazineAcid(kind, prefixes, stereo);
  return acylPrefix(spelled(acid, 'acyl'), true, acid);
}
/* P-66.1.1.4.4, P-68.3.1.2.4: the acylamino group with such an acyl group of carbon (hidrazinacarboxamido,
   2-fenil-hidrazina-1-carboxamido); null for another group. */
export function hydrazineAmidoPrefix(acyl) {
  if (isPrefix(acyl, HYDRAZINECARBONYL))
    return amidoOfCompound(hydrazineAcid(amideOfAcid('carboxylicAcid'), [], []));
  return acyl?.kind === 'acyl' &&
    acyl.source?.parent.heteroChain === HYDRAZINE.heteroChain &&
    suffixForm(acyl.source.suffix.kind).form === 'attached'
    ? acylaminoPrefixOfAcyl(acyl)
    : null;
}

/* ---------------------------------------------------------------- analogues */

const replacedBy = (group, item, end) => {
  const pattern = suffixForm(group?.source?.suffix.kind)?.pattern;
  return Boolean(pattern?.doubles.includes(item)) && pattern.end === end;
};
/* Whether an acylamino prefix is of a hydrazonamide. */
export const isHydrazonamido = prefix => replacedBy(prefix, 'NN', 'N');
/* Whether an acylhydrazido prefix is of an imidohydrazide or of the hydrazide of hydrazine or diazene. */
export const isImidohydrazido = prefix =>
  replacedBy(prefix, 'N', 'NN') ||
  (prefix?.kind === 'acylamino' &&
    ['hidrazina', 'diazeno'].includes(prefix.source?.parent.heteroChain) &&
    prefix.source.suffix.kind === 'carbohydrazide');
