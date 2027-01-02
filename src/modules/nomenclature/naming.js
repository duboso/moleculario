import { hydrogensOf } from '../chemistry.js';
import { refinedLabels } from '../graph.js';
import { normalizeSpellings } from '../spellings.js';
import { rethrowUnlessRefusal } from './errors.js';
import { nameAcidAnhydride } from './anhydrides.js';
import { nameCyanamide, nameCyanate, nameCyanicAcid, nameCyanicDerivative } from './cyanates.js';
import { nameAcylHalide } from './acyl-halides.js';
import { localizePortugueseSpelling } from './lexicon.js';
import { parseIUPACName } from './parser.js';
import { nameMultipliedCarbamicAcid } from './carbamic-units.js';
import { nameBridgedEster, nameMultiplicativeEster, namePolyolEster } from './esters.js';
import { nameMultiplicative } from './multiplicative.js';
import { createMoleculeView } from './molecule-view.js';
import { stereodescriptorsOf, tiedHydrazinePairs } from './perception.js';
import { lowestName } from './equal-names.js';
import { nameHeteroatomCenter } from './heteroatom-centers.js';
import { enclose } from './name-tree.js';
import { nameIsotopic } from './isotopes.js';
import { nameOrganometallic } from './organometallics.js';
import { nameRadical, nameYlium } from './radicals.js';
import { nameMultipliedOxoacids } from './multiplied-oxoacids.js';
import { nameOxoacid } from './oxoacids.js';
import { namePolynuclearOxoacid } from './polynuclear-oxoacids.js';
import { nameSimpleCyclicReplacement } from './replacement.js';
import { nameCarbonateAnion, nameCarbonicAcid, nameSeniorCarbonicAcid } from './carbonic-acids.js';
import { nameCarbonohydrazonicAmide } from './carbonohydrazonic-amides.js';
import { namePolycarbonicDerivative } from './polycarbonic-acids.js';
import { nameAdduct } from './adducts.js';
import { nameHydroxylamine } from './hydroxylamine.js';
import { nameMononuclearHydride } from './mononuclear.js';
import { nameAcylium } from './acylium.js';
import { nameAmidinium } from './amidinium.js';
import { nameAmineSulfide } from './amine-sulfides.js';
import { nameImineOxide } from './imine-oxides.js';
import { resonanceForms, ringCationForms, withJoiningCations } from './resonance-forms.js';
import { nameChalcogenChain } from './chalcogen-chains.js';
import { nameMultipliedIon } from './multiplied-ions.js';
import { nameUronium } from './uronium.js';
import { nameLambdaIon } from './lambda-ions.js';
import { nameHeteroatomIon } from './heteroatom-ions.js';
import { nameAcidAnion } from './acid-anions.js';
import { countsAcidCenters, withAcidPrefixes } from './replacement-chains.js';
import { nameInorganicIon, nameSalt } from './salts.js';
import {
  describeFragment,
  describeCompoundOfGroup,
  nameSuffixedAt,
  nameSuffixedAtNitrogen,
  nameReplacementChain,
  nameSubstitutive,
  omitsReplacementChain
} from './substitutive.js';
import { preferredWholeName } from './retained-names.js';
import { tolueneOrAnisoleName } from './toluene-anisole.js';
import { mayHaveGeneralName } from './usual-names.js';
import { namedGraphsEquivalent } from './verification.js';
/* What the rules that name a part of a structure need of the whole nomenclature, since a part may be named from a
   compound (acetamido ← acetamida) or have a parent hydride of its own. The naming functions take it as `namer`:
     nameStructure          the name of a structure
     nameFragment           the same, kept for the next time the structure appears
     describeCompound       the description of the acid, amide or hydrazide of an acyl or acylamino group
     describeFragment       the substitutive description of a fragment with free valences
     parseName              reads a name back */
export const NAMER = Object.freeze({
  nameStructure: nameStructureIUPACInternal,
  nameFragment: nameFragmentIUPAC,
  describeCompound: describeCompoundIUPAC,
  describeFragment: (atomIndices, valences, view, options) =>
    describeFragment(atomIndices, valences, view, NAMER, options),
  parseName: parseIUPACName
});
/* Secondary guard for wrong locants or grammar-to-graph mappings after rule-level atom/bond coverage
   succeeds. Works on the internal spelling, which other naming rules also consume. A refusal
   (NomenclatureError) while naming or reading back gives no name; any other exception is a defect
   and is not caught. */
export function nameStructureIUPACInternal(input) {
  return (
    readBack(input, () => nameStructureIUPACCandidate(input)) ||
    readBack(input, () => nameHeteroatomCenter(input, nameStructureIUPACInternal, enclose)) ||
    // P-74.1.1, P-73.1.1.2: 1,2,2-trimetil-hidrazin-2-io-1-eto, 1,2,3-trimetiltrissulfan-2-io.
    readBack(input, () => nameHeteroatomIon(input, NAMER)) ||
    null
  );
}
// The name without units multiplied by a central group or a polyol, of substitutive nomenclature or functional class.
const nameWithoutMultiplying = input => readBack(input, () => nameByOperations(input, { multiplied: false }));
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
  return localizePortugueseSpelling(preferredWholeName(nameConnectedStructure(input)));
}
/* P-31.1.4: an ion of a ring system whose charge may be on several atoms is named by the drawing with the lowest locants,
   1-etil-3-metil-1H-imidazol-3-io. */
const nameConnectedStructure = input => {
  const forms = ringCationForms(input);
  return forms.length > 1
    ? lowestName(forms.map(nameStructureIUPACInternal))
    : nameStructureIUPACInternal(input);
};
/* Names of substructures (amide fragments of acylamino prefixes, P-66.1.1.4.4), memoized by
   structure: the tied parents of P-45 each name the fragments on their side, and nested fragments
   (a peptide's residues) would otherwise be named again at every level. A cached name is reused
   only for a structure equivalent to the one it was made for (namedGraphsEquivalent), so a
   collision of the grouping key never yields a wrong name. */
const FRAGMENT_NAME_CACHE_LIMIT = 512;
const fragmentNames = new Map();
export function nameFragmentIUPAC(input) {
  return onceFor('name;', input, () => nameStructureIUPACInternal(input));
}
/* The description of the compound an acyl, acylamino or acylhydrazido prefix is formed from, by the suffix of its group
   at the atom `center` (describeCompoundOfGroup), kept in the same way. */
function describeCompoundIUPAC(input, center) {
  // The marked atom tells apart the descriptions of one structure by different groups.
  const marked = {
    atoms: input.atoms.map((atom, i) => (i === center ? { ...atom, el: atom.el + '*' } : atom)),
    bonds: input.bonds
  };
  return onceFor('compound;', marked, () => {
    const view = createMoleculeView(input);
    return view && describeCompoundOfGroup(view, center, NAMER);
  });
}
function onceFor(what, input, make) {
  const key = what + (countsAcidCenters() ? '' : 'prefixes;') + structureKey(input),
    entries = fragmentNames.get(key) ?? [];
  const known = entries.find(entry => namedGraphsEquivalent(input, entry.graph));
  if (known) return known.result;
  const result = make();
  if (fragmentNames.size >= FRAGMENT_NAME_CACHE_LIMIT && !fragmentNames.has(key))
    fragmentNames.delete(fragmentNames.keys().next().value);
  fragmentNames.set(key, [...entries, { graph: input, result }]);
  return result;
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
/* The name of general nomenclature shown below the preferred one, or null: that of a substituted toluene
   or anisole (P-22.1.3, P-34.1.1.4); that with the phosphates as prefixes (ácido 2,3-bis(fosfono-oxi)propanoico) of a structure whose
   preferred name has them in a chain named by skeletal replacement (P-51.4.1.1). */
export function nameInGeneralNomenclature(input) {
  const preferred = nameMoleculeIUPAC(input);
  if (!preferred || !mayHaveGeneralName(preferred)) return null;
  const benzene = tolueneOrAnisoleName(preferred, parseIUPACName);
  if (benzene || !/fosfa/.test(preferred)) return benzene;
  const name = withAcidPrefixes(() => nameMoleculeIUPAC(input));
  return name === preferred ? null : name;
}

/* Red Book, IR-3.4.3: a neutral molecule of a single element is not a derivative of a hydride (ciclo-octaenxofre, not
   octatiocano). One of carbon is a hydrocarbon without hydrogen atoms. */
const isAllotrope = ({ atoms, adj }) =>
  atoms.length > 1 &&
  atoms[0].el !== 'C' &&
  atoms.every(
    (atom, i) =>
      atom.el === atoms[0].el &&
      !atom.q &&
      !hydrogensOf(
        atom,
        adj[i].reduce((sum, edge) => sum + edge.o, 0)
      )
  );
/* The structure is named by the first nomenclature operation that applies: mononuclear parent
   hydrides, functional class names (anhydrides, esters), skeletal replacement,
   mancude heteromonocycles, then multiplicative and substitutive
   nomenclature. A candidate is only accepted after it reads back to the same
   structure (nameStructureIUPACInternal). */
export function nameStructureIUPACCandidate(input) {
  // P-73.2: etanaminílio, not one of the ammonium ions; metoxílio, when no other rule names the cation.
  return nameYlium(input, nameRadicalOf, ['N']) || nameByOperations(input) || nameYlium(input, nameRadicalOf);
}
/* P-45.2: two hydrazines with different groups joined to one carbon atom: the parent that gives the lowest locants. */
function nameWithChosenHydrazine(input, view) {
  const pairs = tiedHydrazinePairs(view);
  return pairs.length > 1
    ? lowestName(
        pairs.map(hydrazinePair => nameSubstitutive({ ...createMoleculeView(input), hydrazinePair }, NAMER))
      )
    : nameSubstitutive(view, NAMER);
}
const nameRadicalOf = input =>
  nameRadical(
    input,
    (neutral, nitrogen) => {
      const neutralView = createMoleculeView(neutral);
      return neutralView && nameSuffixedAtNitrogen(neutralView, nitrogen, NAMER);
    },
    NAMER
  );
function nameByOperations(input, { multiplied = true } = {}) {
  // P-14.8: sulfato de cobre(2+)—água (1/5).
  const adduct = nameAdduct(input, NAMER);
  if (adduct !== undefined) return adduct;
  // P-82: (2-²H₁)etan-1-ol.
  const isotopicName = nameIsotopic(
    input,
    [nameStructureIUPACInternal, nameWithoutMultiplying],
    parseIUPACName
  );
  if (isotopicName !== undefined) return isotopicName;
  // P-69: metil-lítio, brometo de metilmagnésio, ferroceno.
  const organometallicName = nameOrganometallic(input, NAMER);
  if (organometallicName !== undefined) return organometallicName;
  // P-72.3: hexafluoro-λ⁵-fosfanueto.
  const lambdaIonName = nameLambdaIon(input, NAMER);
  if (lambdaIonName !== undefined) return lambdaIonName;
  // P-72.2.2.3, P-77.1: a structure of several ions is a salt, named by its ions.
  const saltName = nameSalt(input, nameConnectedStructure, parseIUPACName);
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
  if (!view || isAllotrope(view)) return null;
  const { atoms, adj, heavy } = view;
  const mononuclearName = nameMononuclearHydride(view);
  if (mononuclearName) return mononuclearName;
  // P-73.1.2.2: N,N′-dimetil-O-feniluronio.
  const uroniumName = nameUronium(input, NAMER);
  if (uroniumName !== undefined) return uroniumName;
  // P-73.1.2.1: the cation of an amidine or guanidine, from the neutral compound (guanidínio).
  const nameNeutralAt = (neutral, carbon) => {
    const neutralView = createMoleculeView(neutral);
    return neutralView && nameSuffixedAt(neutralView, carbon, NAMER);
  };
  const amidiniumName = nameAmidinium(input, nameStructureIUPACInternal, nameNeutralAt);
  if (amidiniumName !== undefined) return amidiniumName;
  // P-62.5: N,N-dietiletanamina N-sulfeto.
  const sulfideName = nameAmineSulfide(input, nameStructureIUPACInternal);
  if (sulfideName !== undefined) return sulfideName;
  // P-62.5: the oxide of an imine (N-metilpropan-2-imina N-óxido).
  const imineOxideName = nameImineOxide(
    input,
    nameStructureIUPACInternal,
    (neutral, nitrogen) => {
      const neutralView = createMoleculeView(neutral);
      return neutralView && nameSuffixedAtNitrogen(neutralView, nitrogen, NAMER);
    },
    parseIUPACName
  );
  if (imineOxideName) return imineOxideName;
  // P-72.2.2.2.1.1: the anion of a thioic, peroxy or imidic acid (etanotioato).
  const acidAnionName = nameAcidAnion(input, nameStructureIUPACInternal);
  if (acidAnionName) return acidAnionName;
  // P-65.6.3.3.5: carbonato de metila, carbonoditioato de O-etila.
  const carbonateName = nameCarbonateAnion(input, createMoleculeView, NAMER);
  if (carbonateName) return carbonateName;
  // P-73.2.3.1: an acylium cation, from its acyl group (acetílio).
  const acyliumName = nameAcylium(view, nameStructureIUPACInternal);
  if (acyliumName) return acyliumName;
  // P-65.5.3.2, P-66.1.6.1.4: the halides, amides and hydrazides of polycarbonic acids.
  const polycarbonicName = namePolycarbonicDerivative(view, NAMER);
  if (polycarbonicName !== undefined) return polycarbonicName;
  // P-66.4.2.2: diamida carbono-hidrazônica.
  const hydrazonicName = nameCarbonohydrazonicAmide(view, NAMER);
  if (hydrazonicName !== undefined) return hydrazonicName;
  // P-67.2.1: diphosphoric acid and the like, their esters and anions.
  const polynuclearName = namePolynuclearOxoacid(view, NAMER);
  if (polynuclearName !== undefined) return polynuclearName;
  const anhydrideName = nameAcidAnhydride(input, NAMER);
  if (anhydrideName !== undefined) return anhydrideName;
  // P-51.3.1, P-67.1: ácido (naftaleno-2,6-di-il)bis(fosfonoso).
  const multipliedOxoacidName = multiplied ? nameMultipliedOxoacids(view, NAMER) : undefined;
  if (multipliedOxoacidName) return multipliedOxoacidName;
  // P-67.1: the acids of the elements other than carbon, their esters, halides and amides.
  const oxoacidName = nameOxoacid(view, NAMER);
  if (oxoacidName !== undefined) return oxoacidName;
  // P-73.5.1.1: (1,4-fenileno)bis(fosfânio).
  const cationsName = nameMultipliedIon(view, NAMER);
  if (cationsName !== undefined) {
    // P-51.1.3, P-73.4: the cations of a chain named by skeletal replacement.
    const chainName = nameReplacementChain(view, NAMER);
    return chainName === undefined ? cationsName : chainName;
  }
  // P-68.4.2: metildissulfanol, dimetilditioxano.
  const chalcogenName = nameChalcogenChain(view, NAMER);
  if (chalcogenName !== undefined) return chalcogenName;
  // P-65.2.2: tiocianato de benzila.
  const cyanateName =
    nameCyanicAcid(view) ??
    nameCyanicDerivative(input, view) ??
    nameCyanate(view, NAMER) ??
    nameCyanamide(view, NAMER);
  if (cyanateName) return cyanateName;
  const acylHalideName = nameAcylHalide(view, NAMER);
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
  const hydroxylamineName = nameHydroxylamine(view, NAMER);
  if (hydroxylamineName !== undefined) return hydroxylamineName;
  // P-65.2.1: carbonic and carbamic acids, their analogues and esters.
  const carbonicName = nameCarbonicAcid(view, NAMER);
  if (carbonicName !== undefined)
    return (
      carbonicName ||
      (multiplied &&
        (nameMultipliedCarbamicAcid(view, NAMER) ||
          namePolyolEster(view, NAMER) ||
          nameMultiplicativeEster(view, NAMER))) ||
      nameSeniorCarbonicAcid(view, NAMER)
    );
  // P-51.1.3, P-51.1.4: skeletal replacement in a chain is preferred to both.
  const replacementName = nameReplacementChain(view, NAMER);
  if (replacementName !== undefined) return replacementName;
  // P-51.3: a multiplicative name is preferred to a substitutive one when its criteria are met.
  const name =
    (multiplied &&
      (namePolyolEster(view, NAMER) ||
        nameBridgedEster(view, NAMER) ||
        nameMultiplicativeEster(view, NAMER) ||
        nameMultiplicative(view, NAMER))) ||
    nameWithChosenHydrazine(input, view);
  return name && !omitsReplacementChain(view, name) ? name : null;
}
