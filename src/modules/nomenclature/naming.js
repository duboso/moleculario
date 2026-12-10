import { rethrowUnlessRefusal } from './errors.js';
import {
  nameSimpleAcidAnhydride,
  nameSimpleAcyclicImide,
  nameSimpleEster,
  nameAcylHalide,
  nameSimpleRetainedHydrazide
} from './functional-class.js';
import { localizePortugueseSpelling } from './lexicon.js';
import { parseIUPACName } from './parser.js';
import { createMoleculeView, hasCyclicAmideOrLactone } from './perception.js';
import { nameSimpleAcyclicReplacement, nameSimpleCyclicReplacement } from './replacement.js';
import { nameSimpleHeterocycle } from './ring-systems.js';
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
export function nameMoleculeIUPAC(input) {
  return nameStructureIUPAC(input);
}

/* The structure is named by the first nomenclature operation that applies: functional class
   names (anhydrides, esters, imides), skeletal replacement, heterocycles, retained hydrazides,
   then substitutive nomenclature. A candidate is only accepted after it reads back to the same
   structure (nameStructureIUPACInternal). */
export function nameStructureIUPACCandidate(input) {
  const view = createMoleculeView(input);
  if (!view) return null;
  const { atoms, adj, edges, heavy } = view;
  const anhydrideName = nameSimpleAcidAnhydride(input);
  if (anhydrideName) return anhydrideName;
  const esterName = nameSimpleEster(view);
  if (esterName) return esterName;
  const acylHalideName = nameAcylHalide(view);
  if (acylHalideName) return acylHalideName;
  const acyclicImideName = nameSimpleAcyclicImide(input);
  if (acyclicImideName) return acyclicImideName;
  const skeletalReplacementName = nameSimpleAcyclicReplacement(input, atoms, adj, heavy);
  if (skeletalReplacementName) return skeletalReplacementName;
  const heterocycleName = nameSimpleHeterocycle(atoms, adj, heavy, edges);
  if (heterocycleName) return heterocycleName;
  const cyclicReplacementName = nameSimpleCyclicReplacement(input, atoms, adj, heavy);
  if (cyclicReplacementName) return cyclicReplacementName;
  // Lactams and lactones (P-66.1.4.1, P-65.6.5) are not provided.
  if (hasCyclicAmideOrLactone(atoms, adj)) return null;
  const retainedHydrazideName = nameSimpleRetainedHydrazide(input);
  if (retainedHydrazideName) return retainedHydrazideName;
  return nameSubstitutive(view);
}
