import { NomenclatureError } from './errors.js';
import { extractAcidFragment } from './functional-class.js';
import { IUPAC_COMPLEX_MULTIPLIERS, IUPAC_MULTIPLIERS } from './lexicon.js';
import { namePolyvalentGroup } from './multiplicative.js';
import { enclose } from './name-tree.js';
import { nameStructureIUPACInternal } from './naming.js';
import { collectSubstituentAtoms, createMoleculeView } from './perception.js';
import { analyzeCharacteristicGroups, describeSubstitutiveStructure } from './substitutive.js';
/* P-65.6.3.3.3.1: the esters of one polyhydroxy compound with identical acids are named by
   citing the polyvalent organyl group after the multiplied anion name: diacetato de
   etano-1,2-di-ila, bis(cloroacetato) de propano-1,3-di-ila, triacetato de propano-1,2,3-tri-ila.
   Applies when each acid carries one ester group and the organyl group has a name as a
   polyvalent group; otherwise (P-65.6.3.3.4.2) the ester is named with acyloxy prefixes
   (acetato de 2-[2-(acetiloxi)etil]fenila), by substitutive nomenclature. Polyols with a composite
   polyvalent group (oxidi(etano-2,1-di-il)) and different anions on
   one polyol (P-65.6.3.3.3.2, "methylene acetate formate") are not provided: the name is refused,
   since the substitutive alternative is not the preferred one. Returns the name or null. */
export function namePolyolEster(view) {
  const { atoms, adj, input, idx: index, heavy } = view;
  if (atoms.some(atom => atom.stereo) || view.edges.some(edge => edge.dir)) return null;
  const analysis = analyzeCharacteristicGroups(view),
    esters = analysis?.principal.esters ?? [];
  if (esters.length < 2) return null;
  const oxygens = new Set(esters.map(link => link.oxygen)),
    alcohol = collectSubstituentAtoms(esters[0].root, oxygens, adj, atoms);
  if (!esters.every(link => alcohol.includes(link.root))) return null;
  const acids = esters.map(link =>
    collectSubstituentAtoms(link.carbonyl, new Set([link.oxygen]), adj, atoms)
  );
  const covered = new Set([...alcohol, ...oxygens]);
  for (const side of acids)
    for (const atom of side) {
      if (covered.has(atom)) return null;
      covered.add(atom);
    }
  if (heavy.some(atom => !covered.has(atom))) return null;
  const anions = esters.map((link, k) =>
    anionOf(extractAcidFragment(input, index, new Set(acids[k]), link.carbonyl, link.oxygen))
  );
  if (anions.some(anion => !anion)) return null;
  if (anions.some(anion => anion.name !== anions[0].name))
    throw new NomenclatureError('Ésteres de um poliol com ácidos diferentes ainda não são suportados.');
  const organyl = namePolyvalentGroup(
    alcohol,
    esters.map(link => link.root),
    view
  );
  if (!organyl) return null;
  // The spelling of composite polyvalent organyl groups (1,2-phenylenedi(propan-3,1-yl)) is not
  // provided; the substitutive alternative is not the preferred name.
  if (organyl.composite)
    throw new NomenclatureError(
      'Ésteres de polióis com grupo polivalente composto ainda não são suportados.'
    );
  const anion = multipliedAnion(anions[0], esters.length),
    name = organyl.name;
  return anion && anion + ' de ' + (name.endsWith('il') ? name + 'a' : name);
}
/* The anion of an acid with one acid group: {name, substituted}, or null. */
function anionOf(fragment) {
  const acidName = fragment && nameStructureIUPACInternal(fragment);
  if (!acidName?.startsWith('ácido ') || !acidName.endsWith('ico')) return null;
  const fragmentView = createMoleculeView(fragment),
    analysis = analyzeCharacteristicGroups(fragmentView),
    description = analysis && describeSubstitutiveStructure(fragmentView, analysis);
  if (description?.suffix.locants.length !== 1) return null;
  return {
    name: acidName.slice('ácido '.length, -'ico'.length) + 'ato',
    substituted: description.prefixes.length > 0
  };
}
/* P-16.3: di, tri… before an unsubstituted anion, enclosed when it has locants (di(but-2-enoato));
   bis, tris… before a substituted one (bis(cloroacetato)). */
function multipliedAnion({ name, substituted }, count) {
  const multiplier = (substituted ? IUPAC_COMPLEX_MULTIPLIERS : IUPAC_MULTIPLIERS)[count];
  if (!multiplier) return null;
  return multiplier + (substituted || /[\d()[\]{}]/.test(name) ? enclose(name) : name);
}
