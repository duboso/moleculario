/* IUPAC nomenclature (Blue Book 2013): public entry point.
   The implementation lives in ./nomenclature/, organized in layers:
     lexicon        stems, multipliers, prefix spellings, English input, Portuguese spelling
     name-tree      substituent prefixes as trees: enclosing marks, multiplication, alphanumerical order (P-14, P-16)
     prefix-spellings, prefix-structures, acyl-names   tables of the prefixes, and the groups named from an acid
     prefixes, located-prefixes, compound-groups   reading prefixes: the run before the parent, those on nitrogen,
                    organyl words, the groups named from a compound
     locant-omission, implied-locants   the locants a name leaves out (P-14.3.4)
     suffixes       suffixes and the seniority order of classes (P-41)
     numbering      numbering rules and their comparisons (P-31)
     perception     structural perception: the view of the molecule, tests of single atoms and groups
     characteristic-groups, carbonyl-groups, nitrogen-analogues   the characteristic groups of the structure (P-33)
     substituents, prefix-labeler   substituent prefixes described from the structure (P-29, P-6x), and those on a parent
     principal-group   choice and expression of the principal characteristic group (P-41)
     parent-hydride    choice of the parent hydride (P-44)
     substitutive   substitutive names: the stages above, then the name's description, with its parent
                    (parent-description) and its suffix (suffix-description)
     ring parents   heteromonocycles (P-22), von Baeyer (P-23) and fused systems (P-25)
     functional-class, replacement, hydroxylamine   other nomenclature operations
     heteroatom-ions   ions of an acyclic heteroatom or of a chain of them (P-72 to P-74)
     render         assembly of the name from parent, suffixes and prefixes
     parser, graph-builder   reading a name back into a structure
     english-names, english-spellings   English names put in the Portuguese form for the reader
     usual-names    names in general use, shown below the systematic one
     toluene-anisole  substituted toluenes and anisoles of general nomenclature (P-22.1.3, P-34.1.1.4)
     name-help      what is wrong with a name that is not read, and the nearest names that are
     missing-locants  the locants a name lacks, tried one set at a time
     cip, cip-digraph   CIP stereodescriptors (P-92, P-93)
     verification   coverage ledger and graph equivalence of generated names
     name-parts     the atoms each part of a name names
     naming         entry points: a name is returned only if it reads back to the same structure
   The modules import one another in one direction. A rule that needs the whole nomenclature for a part of a
   structure or of a name takes it as a parameter: `parseName` when reading, `namer` (naming.js) when naming. */
import { readIUPACName } from './nomenclature/parser.js';
import {
  nameMoleculeIUPAC,
  nameStructureIUPAC,
  nameStructureIUPACCandidate,
  nameInGeneralNomenclature
} from './nomenclature/naming.js';
import { explainUnreadName } from './nomenclature/name-help.js';
import { namePartsIUPAC } from './nomenclature/name-parts.js';
import { localizePortugueseSpelling } from './nomenclature/lexicon.js';
import { normalizeNonStereogenicTetrahedralMarks } from './nomenclature/cip.js';

export function createNomenclature() {
  return Object.freeze({
    parseIUPACName: readIUPACName,
    explainUnreadName: name =>
      explainUnreadName(name, { readName: readIUPACName, nameOf: nameMoleculeIUPAC }),
    nameStructureIUPAC,
    nameStructureIUPACCandidate: input => localizePortugueseSpelling(nameStructureIUPACCandidate(input)),
    nameMoleculeIUPAC,
    nameInGeneralNomenclature,
    namePartsIUPAC,
    normalizeNonStereogenicTetrahedralMarks
  });
}
