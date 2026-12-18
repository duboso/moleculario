/* IUPAC nomenclature (Blue Book 2013): public entry point.
   The implementation lives in ./nomenclature/, organized in layers:
     lexicon        stems, multipliers, prefix spellings, English input, Portuguese spelling
     prefixes       prefix grammar: enclosing marks, multiplication, alphanumerical order (P-14, P-16)
     suffixes       suffixes and the seniority order of classes (P-41)
     numbering      numbering rules and their comparisons (P-31)
     perception     structural perception: components, rings, characteristic groups
     substituents   substituent prefixes described from the structure (P-29, P-6x)
     principal-group   choice and expression of the principal characteristic group (P-41)
     parent-hydride    choice of the parent hydride (P-44)
     substitutive   substitutive names: the stages above, then the name's description
     ring parents   heteromonocycles (P-22), von Baeyer (P-23) and fused systems (P-25)
     functional-class, replacement   other nomenclature operations
     render         assembly of the name from parent, suffixes and prefixes
     parser, graph-builder   reading a name back into a structure
     cip            CIP stereodescriptors (P-92, P-93)
     verification   coverage ledger and graph equivalence of generated names
     naming         entry points: a name is returned only if it reads back to the same structure */
import { parseIUPACName } from './nomenclature/parser.js';
import { nameMoleculeIUPAC, nameStructureIUPAC, nameStructureIUPACCandidate } from './nomenclature/naming.js';
import { localizePortugueseSpelling } from './nomenclature/lexicon.js';
import { normalizeNonStereogenicTetrahedralMarks } from './nomenclature/cip.js';

export function createNomenclature() {
  return Object.freeze({
    parseIUPACName,
    nameStructureIUPAC,
    nameStructureIUPACCandidate: input => localizePortugueseSpelling(nameStructureIUPACCandidate(input)),
    nameMoleculeIUPAC,
    normalizeNonStereogenicTetrahedralMarks
  });
}
