import { rethrowUnlessRefusal } from './errors.js';
import {
  nameSimpleAcidAnhydride,
  nameSimpleAcyclicImide,
  nameAcylHalide,
  nameSimpleRetainedHydrazide
} from './functional-class.js';
import { localizePortugueseSpelling } from './lexicon.js';
import { parseIUPACName } from './parser.js';
import { namePolyolEster } from './esters.js';
import { nameMultiplicative } from './multiplicative.js';
import { createMoleculeView } from './perception.js';
import { nameSimpleAcyclicReplacement, nameSimpleCyclicReplacement } from './replacement.js';
import { nameMononuclearHydride } from './mononuclear.js';
import { nameMancudeHeteromonocycle } from './heteromonocycles.js';
import { nameSubstitutive } from './substitutive.js';
import { namedGraphsEquivalent } from './verification.js';
/* Secondary guard for wrong locants or grammar-to-graph mappings after rule-level atom/bond coverage
   succeeds. Works on the internal spelling, which other naming rules also consume. A refusal
   (NomenclatureError) while naming or reading back gives no name; any other exception is a defect
   and is not caught. */
export function nameStructureIUPACInternal(input) {
  try {
    const name = nameStructureIUPACCandidate(input);
    if (!name) return null;
    const reconstructed = parseIUPACName(name);
    return reconstructed && namedGraphsEquivalent(input, reconstructed) ? name : null;
  } catch (error) {
    rethrowUnlessRefusal(error);
    return null;
  }
}
export function nameStructureIUPAC(input) {
  return localizePortugueseSpelling(nameStructureIUPACInternal(input));
}
/* Names of substructures (amide fragments of acylamino prefixes, P-66.1.1.4.4), memoized by
   structure: the tied parents of P-45 each name the fragments on their side, and nested fragments
   (a peptide's residues) would otherwise be named again at every level. A cached name is reused
   only for a structure equivalent to the one it was made for (namedGraphsEquivalent), so a
   collision of the grouping key never yields a wrong name. */
const FRAGMENT_NAME_CACHE_LIMIT = 512;
const fragmentNames = new Map();
export function nameFragmentIUPAC(input) {
  const key = structureKey(input),
    entries = fragmentNames.get(key) ?? [];
  const known = entries.find(entry => namedGraphsEquivalent(input, entry.graph));
  if (known) return known.name;
  const name = nameStructureIUPACInternal(input);
  if (fragmentNames.size >= FRAGMENT_NAME_CACHE_LIMIT && !fragmentNames.has(key))
    fragmentNames.delete(fragmentNames.keys().next().value);
  fragmentNames.set(key, [...entries, { graph: input, name }]);
  return name;
}
/* A key equal for equivalent structures: the multiset of atom labels (element, charge, stereo
   mark) refined by their neighbourhoods and bond orders (three rounds of Weisfeiler–Lehman). */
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
  let labels = atoms.map(atom => `${atom.el}${atom.q || 0}${atom.stereo ? '@' : ''}`);
  for (let round = 0; round < 3; round++)
    labels = labels.map(
      (label, i) =>
        label +
        '(' +
        neighbours[i]
          .map(([j, order]) => order + labels[j])
          .sort()
          .join(',') +
        ')'
    );
  return labels.sort().join(';');
}

export function nameMoleculeIUPAC(input) {
  return nameStructureIUPAC(input);
}

/* The structure is named by the first nomenclature operation that applies: mononuclear parent
   hydrides, functional class names (anhydrides, esters, imides), skeletal replacement,
   mancude heteromonocycles, retained hydrazides, then multiplicative and substitutive
   nomenclature. A candidate is only accepted after it reads back to the same
   structure (nameStructureIUPACInternal). */
export function nameStructureIUPACCandidate(input) {
  const view = createMoleculeView(input);
  if (!view) return null;
  const { atoms, adj, heavy } = view;
  const mononuclearName = nameMononuclearHydride(view);
  if (mononuclearName) return mononuclearName;
  const anhydrideName = nameSimpleAcidAnhydride(input);
  if (anhydrideName) return anhydrideName;
  const acylHalideName = nameAcylHalide(view);
  if (acylHalideName) return acylHalideName;
  const acyclicImideName = nameSimpleAcyclicImide(input);
  if (acyclicImideName) return acyclicImideName;
  const skeletalReplacementName = nameSimpleAcyclicReplacement(input, atoms, adj, heavy);
  if (skeletalReplacementName) return skeletalReplacementName;
  const mancudeName = nameMancudeHeteromonocycle(view);
  if (mancudeName) return mancudeName;
  const cyclicReplacementName = nameSimpleCyclicReplacement(input, atoms, adj, heavy);
  if (cyclicReplacementName) return cyclicReplacementName;
  const retainedHydrazideName = nameSimpleRetainedHydrazide(input);
  if (retainedHydrazideName) return retainedHydrazideName;
  // P-51.3: a multiplicative name is preferred to a substitutive one when its criteria are met.
  return namePolyolEster(view) || nameMultiplicative(view) || nameSubstitutive(view);
}
