import { refinedLabels } from '../graph.js';
import { normalizeSpellings } from '../spellings.js';
import { rethrowUnlessRefusal } from './errors.js';
import { nameAcidAnhydride } from './anhydrides.js';
import { nameCyanamide, nameCyanate, nameCyanicAcid } from './cyanates.js';
import { nameAcylHalide } from './acyl-halides.js';
import { localizePortugueseSpelling } from './lexicon.js';
import { parseIUPACName } from './parser.js';
import { nameMultipliedCarbamicAcid } from './carbamic-units.js';
import { nameMultiplicativeEster, namePolyolEster } from './esters.js';
import { nameMultiplicative } from './multiplicative.js';
import { createMoleculeView, stereodescriptorsOf } from './perception.js';
import { nameHeteroatomCenter } from './heteroatom-centers.js';
import { enclose } from './name-tree.js';
import { nameIsotopic } from './isotopes.js';
import { nameOrganometallic } from './organometallics.js';
import { nameRadical, nameYlium } from './radicals.js';
import { nameOxoacid } from './oxoacids.js';
import { namePolynuclearOxoacid } from './polynuclear-oxoacids.js';
import { nameSimpleCyclicReplacement } from './replacement.js';
import { nameCarbonateAnion, nameCarbonicAcid } from './carbonic-acids.js';
import { namePolycarbonicDerivative } from './polycarbonic-acids.js';
import { nameAdduct } from './adducts.js';
import { nameHydroxylamine } from './hydroxylamine.js';
import { nameMononuclearHydride } from './mononuclear.js';
import { nameAcylium } from './acylium.js';
import { nameAmidinium } from './amidinium.js';
import { nameImineOxide } from './imine-oxides.js';
import { resonanceForms, withJoiningCations } from './resonance-forms.js';
import { nameChalcogenChain } from './chalcogen-chains.js';
import { nameMultipliedIon } from './multiplied-ions.js';
import { nameUronium } from './uronium.js';
import { nameLambdaIon } from './lambda-ions.js';
import { nameThioateAnion } from './thioate-anions.js';
import { countsPhosphates, withPhosphatePrefixes } from './replacement-chains.js';
import { nameInorganicIon, nameSalt } from './salts.js';
import {
  nameSuffixedAt,
  nameSuffixedAtNitrogen,
  nameReplacementChain,
  nameSubstitutive,
  omitsReplacementChain
} from './substitutive.js';
import { preferredWholeName } from './retained-names.js';
import { namedGraphsEquivalent } from './verification.js';
/* Secondary guard for wrong locants or grammar-to-graph mappings after rule-level atom/bond coverage
   succeeds. Works on the internal spelling, which other naming rules also consume. A refusal
   (NomenclatureError) while naming or reading back gives no name; any other exception is a defect
   and is not caught. */
export function nameStructureIUPACInternal(input) {
  return (
    readBack(input, () => nameStructureIUPACCandidate(input)) ||
    readBack(input, () => nameHeteroatomCenter(input, nameStructureIUPACInternal, enclose)) ||
    null
  );
}
/* The name `makeName` gives, if it reads back to the structure; undefined when it makes none. */
function readBack(input, makeName) {
  try {
    const name = makeName();
    if (!name) return name;
    const reconstructed = parseIUPACName(name);
    if (!reconstructed) return null;
    // An amidinium ion or a thioate is the same whichever of its forms was drawn.
    return resonanceForms(input).some(form => namedGraphsEquivalent(form, reconstructed)) ? name : null;
  } catch (error) {
    rethrowUnlessRefusal(error);
    return null;
  }
}
export function nameStructureIUPAC(input) {
  return localizePortugueseSpelling(preferredWholeName(nameStructureIUPACInternal(input)));
}
/* Names of substructures (amide fragments of acylamino prefixes, P-66.1.1.4.4), memoized by
   structure: the tied parents of P-45 each name the fragments on their side, and nested fragments
   (a peptide's residues) would otherwise be named again at every level. A cached name is reused
   only for a structure equivalent to the one it was made for (namedGraphsEquivalent), so a
   collision of the grouping key never yields a wrong name. */
const FRAGMENT_NAME_CACHE_LIMIT = 512;
const fragmentNames = new Map();
export function nameFragmentIUPAC(input) {
  return nameOnce(input, () => nameStructureIUPACInternal(input));
}
/* The acid or amide an acyl or acylamino prefix is formed from, by the suffix of its group at the
   atom `carbon` (nameSuffixedAt). */
export function nameSuffixedFragmentIUPAC(input, carbon) {
  // The marked atom tells apart the names of one structure by different groups.
  const marked = {
    atoms: input.atoms.map((atom, i) => (i === carbon ? { ...atom, el: atom.el + '*' } : atom)),
    bonds: input.bonds
  };
  return nameOnce(marked, () => {
    const view = createMoleculeView(input);
    if (!view) return null;
    const name = readBack(input, () => nameSuffixedAt(view, carbon));
    return name === undefined ? nameFragmentIUPAC(input) : name;
  });
}
function nameOnce(input, makeName) {
  const key = (countsPhosphates() ? '' : 'prefixes;') + structureKey(input),
    entries = fragmentNames.get(key) ?? [];
  const known = entries.find(entry => namedGraphsEquivalent(input, entry.graph));
  if (known) return known.name;
  const name = makeName();
  if (fragmentNames.size >= FRAGMENT_NAME_CACHE_LIMIT && !fragmentNames.has(key))
    fragmentNames.delete(fragmentNames.keys().next().value);
  fragmentNames.set(key, [...entries, { graph: input, name }]);
  return name;
}
/* A key equal for equivalent structures: the multiset of atom labels (element, charge, stereo
   mark) refined by their neighbourhoods and bond orders (three rounds of Weisfeiler–Lehman,
   1968, cited in the credits). */
function structureKey({ atoms, bonds }) {
  const index = new Map(atoms.map((atom, i) => [atom.id ?? i, i])),
    neighbours = atoms.map(() => []);
  for (const bond of bonds) {
    const a = index.get(bond.a),
      b = index.get(bond.b);
    if (a === undefined || b === undefined) continue;
    neighbours[a].push([b, bond.o + (bond.dir ? 'd' : '')]);
    neighbours[b].push([a, bond.o + (bond.dir ? 'd' : '')]);
  }
  return refinedLabels(
    atoms.map(atom => `${atom.el}${atom.q || 0}${atom.stereo ? '@' : ''}`),
    neighbours
  )
    .sort()
    .join(';');
}

export function nameMoleculeIUPAC(input) {
  return nameStructureIUPAC(normalizeSpellings(input));
}
/* The name of general nomenclature with the phosphates as prefixes (ácido 2,3-bis(fosfono-oxi)propanoico) of a
   structure whose preferred name has them in a chain named by skeletal replacement (P-51.4.1.1); null when
   there is no other name. */
export function nameWithPhosphatePrefixes(input) {
  const preferred = nameMoleculeIUPAC(input);
  if (!preferred || !/fosfa/.test(preferred)) return null;
  const name = withPhosphatePrefixes(() => nameMoleculeIUPAC(input));
  return name === preferred ? null : name;
}

/* The structure is named by the first nomenclature operation that applies: mononuclear parent
   hydrides, functional class names (anhydrides, esters), skeletal replacement,
   mancude heteromonocycles, then multiplicative and substitutive
   nomenclature. A candidate is only accepted after it reads back to the same
   structure (nameStructureIUPACInternal). */
export function nameStructureIUPACCandidate(input) {
  // P-73.2: etanaminílio, not one of the ammonium ions; metoxílio, when no other rule names the cation.
  return nameYlium(input, nameRadicalOf, ['N']) || nameByOperations(input) || nameYlium(input, nameRadicalOf);
}
const nameRadicalOf = input =>
  nameRadical(input, (neutral, nitrogen) => {
    const neutralView = createMoleculeView(neutral);
    return neutralView && nameSuffixedAtNitrogen(neutralView, nitrogen);
  });
function nameByOperations(input) {
  // P-14.8: sulfato de cobre(2+)—água (1/5).
  const adduct = nameAdduct(input, nameFragmentIUPAC);
  if (adduct !== undefined) return adduct;
  // P-82: (2-²H₁)etan-1-ol.
  const isotopicName = nameIsotopic(input, nameStructureIUPACInternal, parseIUPACName);
  if (isotopicName !== undefined) return isotopicName;
  // P-69: metil-lítio, brometo de metilmagnésio, ferroceno.
  const organometallicName = nameOrganometallic(input, nameStructureIUPACInternal);
  if (organometallicName !== undefined) return organometallicName;
  // P-72.3: hexafluoro-λ⁵-fosfanueto.
  const lambdaIonName = nameLambdaIon(input);
  if (lambdaIonName !== undefined) return lambdaIonName;
  // P-72.2.2.3, P-77.1: a structure of several ions is a salt, named by its ions.
  const saltName = nameSalt(input, nameStructureIUPACInternal, parseIUPACName);
  if (saltName !== undefined) return saltName;
  // Hidrogenocarbonato, amônio.
  const inorganicIon = input.atoms.some(atom => atom.q) && nameInorganicIon(input);
  if (inorganicIon) return inorganicIon;
  // P-71: a radical, senior to every class.
  const radicalName = nameRadicalOf(input);
  if (radicalName !== undefined) return radicalName;
  const joined = withJoiningCations(input);
  if (joined !== input) input = joined;
  const view = createMoleculeView(input);
  if (!view) return null;
  const { atoms, adj, heavy } = view;
  const mononuclearName = nameMononuclearHydride(view);
  if (mononuclearName) return mononuclearName;
  // P-73.1.2.2: N,N′-dimetil-O-feniluronio.
  const uroniumName = nameUronium(input);
  if (uroniumName !== undefined) return uroniumName;
  // P-73.1.2.1: the cation of an amidine or guanidine, from the neutral compound (guanidínio).
  const nameNeutralAt = (neutral, carbon) => {
    const neutralView = createMoleculeView(neutral);
    return neutralView && nameSuffixedAt(neutralView, carbon);
  };
  const amidiniumName = nameAmidinium(input, nameStructureIUPACInternal, nameNeutralAt);
  if (amidiniumName !== undefined) return amidiniumName;
  // P-62.5: the oxide of an imine (N-metilpropan-2-imina N-óxido).
  const imineOxideName = nameImineOxide(
    input,
    nameStructureIUPACInternal,
    (neutral, nitrogen) => {
      const neutralView = createMoleculeView(neutral);
      return neutralView && nameSuffixedAtNitrogen(neutralView, nitrogen);
    },
    parseIUPACName
  );
  if (imineOxideName) return imineOxideName;
  // P-72.2.2.2.1.1: the anion of a thioic or peroxy acid (etanotioato).
  const thioateName = nameThioateAnion(input, nameStructureIUPACInternal);
  if (thioateName) return thioateName;
  // P-65.6.3.3.5: carbonato de metila, carbonoditioato de O-etila.
  const carbonateName = nameCarbonateAnion(input, createMoleculeView);
  if (carbonateName) return carbonateName;
  // P-73.2.3.1: an acylium cation, from its acyl group (acetílio).
  const acyliumName = nameAcylium(view, nameStructureIUPACInternal);
  if (acyliumName) return acyliumName;
  // P-65.5.3.2, P-66.1.6.1.4: the halides, amides and hydrazides of polycarbonic acids.
  const polycarbonicName = namePolycarbonicDerivative(view);
  if (polycarbonicName !== undefined) return polycarbonicName;
  // P-67.2.1: diphosphoric acid and the like, their esters and anions.
  const polynuclearName = namePolynuclearOxoacid(view);
  if (polynuclearName !== undefined) return polynuclearName;
  const anhydrideName = nameAcidAnhydride(input);
  if (anhydrideName !== undefined) return anhydrideName;
  // P-67.1: the acids of the elements other than carbon, their esters, halides and amides.
  const oxoacidName = nameOxoacid(view);
  if (oxoacidName !== undefined) return oxoacidName;
  // P-73.5.1.1: (1,4-fenileno)bis(fosfânio).
  const cationsName = nameMultipliedIon(view, nameStructureIUPACInternal);
  if (cationsName !== undefined) return cationsName;
  // P-68.4.2: metildissulfanol, dimetilditioxano.
  const chalcogenName = nameChalcogenChain(view);
  if (chalcogenName !== undefined) return chalcogenName;
  // P-65.2.2: tiocianato de benzila.
  const cyanateName = nameCyanicAcid(view) ?? nameCyanate(view) ?? nameCyanamide(view);
  if (cyanateName) return cyanateName;
  const acylHalideName = nameAcylHalide(view);
  if (acylHalideName) return acylHalideName;
  const cyclicReplacementName = nameSimpleCyclicReplacement(
    input,
    atoms,
    adj,
    heavy,
    stereodescriptorsOf(atoms).double
  );
  if (cyclicReplacementName) return cyclicReplacementName;
  // P-68.3.1.1.1: hydroxylamine and its O-substituted derivatives.
  const hydroxylamineName = nameHydroxylamine(view);
  if (hydroxylamineName !== undefined) return hydroxylamineName;
  // P-65.2.1: carbonic and carbamic acids, their analogues and esters.
  const carbonicName = nameCarbonicAcid(view);
  if (carbonicName !== undefined)
    return (
      carbonicName ||
      nameMultipliedCarbamicAcid(view) ||
      namePolyolEster(view) ||
      nameMultiplicativeEster(view)
    );
  // P-51.1.3, P-51.1.4: skeletal replacement in a chain is preferred to both.
  const replacementName = nameReplacementChain(view);
  if (replacementName !== undefined) return replacementName;
  // P-51.3: a multiplicative name is preferred to a substitutive one when its criteria are met.
  const name =
    namePolyolEster(view) ||
    nameMultiplicativeEster(view) ||
    nameMultiplicative(view) ||
    nameSubstitutive(view);
  return name && !omitsReplacementChain(view, name) ? name : null;
}
