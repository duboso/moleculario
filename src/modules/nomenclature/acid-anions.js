import { CHALCOGENS } from '../elements.js';
import { composedOf, piecesOf } from './name-composition.js';
import { validateNamedGraph } from './graph-builder.js';
import { IUPAC_COMPLEX_MULTIPLIERS, IUPAC_MULTIPLIERS } from './lexicon.js';
import { bondsAround } from './resonance-forms.js';
/* P-72.2.2.2.1.1: the anions of thioic, dithioic and peroxy acids and of their selenium and tellurium
   analogues, named from the acid with "-ato" for "-ico": etanotioato, dimetilcarbamoditioato,
   etanoperoxoato; those of imidic and hydrazonic acids, 1H-pirrol-2-carboximidato, and of the acids of selenium and
   tellurium, metanosseleninato; and those of carbamic acids, dimetilcarbamato, etano-1,2-di-ilbis(carbamoditioato). The charge of a thioate is on either chalcogen atom: the forms drawn are of one
   anion. Provided for structures without other charges, each of whose groups of this kind is an ion. */
const ACID =
  /^(?:(?:O|S|Se|Te)-)?ácido (.*(?:tioic|ditioic|selenoic|teluroic|peroxoic|\(ditioic|\(disselenoic|carbamic|imidic|hidrazonic|selen[io]nic|telur[io]nic).*)$/;
/* What is double-bonded to the center of the acid group an adjective names: a chalcogen atom, or the nitrogen of an
   imidic or hydrazonic acid. */
const acidLigands = adjective => (/imid|hidraz[oô]n/i.test(adjective) ? [...CHALCOGENS, 'N'] : CHALCOGENS);
/* The centers of the acids named by a suffix; those of phosphorus and the like are in oxoacids.js. */
const ACID_CENTERS = Object.freeze(['C', 'S', 'Se', 'Te']);
const hydronated = atom => ({ ...atom, q: 0, ...(Number.isInteger(atom.hx) ? { hx: atom.hx + 1 } : {}) });
/* The center of the acid group whose -OH, -SH or -O-OH ends at the atom `end` of a structure, or undefined. `bondsOf(i)`
   gives the bonds of an atom as {i, o}; `ligands`, the elements double-bonded to the center. */
function acidCenter(atoms, end, bondsOf, ligands) {
  const isCenter = i =>
      ACID_CENTERS.includes(atoms[i].el) &&
      bondsOf(i).some(edge => edge.o === 2 && ligands.includes(atoms[edge.i].el)),
    [first, ...rest] = bondsOf(end);
  if (!CHALCOGENS.includes(atoms[end].el) || rest.length || first?.o !== 1) return undefined;
  if (isCenter(first.i) || !CHALCOGENS.includes(atoms[first.i].el))
    return isCenter(first.i) ? first.i : undefined;
  // A peroxy acid.
  const next = bondsOf(first.i).find(edge => edge.i !== end)?.i;
  return next !== undefined && isCenter(next) ? next : undefined;
}
/* The atoms of a structure that end the acid groups of the kind an adjective names. */
function acidEnds(structure, adjective) {
  const around = bondsAround(structure),
    ligands = acidLigands(adjective);
  return structure.atoms.flatMap((_, i) =>
    acidCenter(structure.atoms, i, k => around[k], ligands) === undefined ? [] : [i]
  );
}
/* How many of these groups an adjective has: butanodi-imidico and etanobis(tioico) two, etanoditioico one. */
function groupsIn(adjective) {
  const [, ...found] = MULTIPLIED_UNIT.exec(adjective) ?? [],
    multiplier = found.find(Boolean),
    count = Object.keys(IUPAC_MULTIPLIERS).find(n =>
      [IUPAC_MULTIPLIERS[n], IUPAC_COMPLEX_MULTIPLIERS[n]].includes(multiplier)
    );
  return Number(count ?? 1);
}
// The stems of the suffixes that take a multiplier; s is double after a vowel in the written name.
const SUFFIX_STEMS = '(?:carbox)?imid|(?:carbo)?hidrazon|s?sulf[io]n|s?selen[io]n|telur[io]n',
  MULTIPLIED_UNIT = new RegExp(
    `(?:(di|tri|tetra)-?(?:${SUFFIX_STEMS})|(di|tri|tetra|bis|tris|tetraquis)\\(?carbam|(bis|tris|tetraquis)\\()[a-z]*\\)?$`
  );
/* The name of such an anion, or null. `nameNeutral` names its acid. */
export function nameAcidAnion(structure, nameNeutral) {
  const ions = structure.atoms.flatMap((atom, i) => (atom.q ? [i] : []));
  if (
    !ions.length ||
    ions.some(i => structure.atoms[i].q !== -1 || !CHALCOGENS.includes(structure.atoms[i].el))
  )
    return null;
  const acid = nameNeutral({
      atoms: structure.atoms.map(atom => (atom.q ? hydronated(atom) : atom)),
      bonds: structure.bonds
    }),
    [, adjective] = ACID.exec(acid ?? '') ?? [];
  if (!adjective || ions.length !== groupsIn(adjective)) return null;
  // Not a charge on another group (4-carbonoperoxoilfenolato), nor one beside an acid group that keeps its hydron.
  const ends = acidEnds(structure, adjective);
  if (ends.length !== ions.length || !ions.every(i => ends.includes(i))) return null;
  return adjective.match(/ico\)?$/) ? adjective.replace(/ico(\)?)$/, 'ato$1') : null;
}
/* Name reader: the acid, without the hydron of its group. Undefined when the name is not one of these. */
export function readAcidAnion(source, parseName) {
  const [, stem, closing] =
    /^(\S*(?:tio|seleno|teluro|peroxo|carbam|im[ií]d|hidraz[oô]n|selen[iíoô]n|telur[iíoô]n))ato(\)?)$/i.exec(
      source.normalize('NFC')
    ) ?? [];
  if (stem === undefined) return undefined;
  const acid = parseName('ácido ' + stem + 'ico' + closing);
  if (!acid || acid.atoms.some(atom => atom.q)) return undefined;
  const acidAtoms = acidEnds(acid, stem);
  // carbonotritioato: both groups of a carbonic acid.
  if (acidAtoms.length !== (/carbono[a-z]*$/i.test(stem) ? 2 : groupsIn(stem + closing))) return null;
  const graph = {
    ...acid,
    atoms: acid.atoms.map((atom, i) => (acidAtoms.includes(i) ? { ...atom, q: -1 } : atom))
  };
  // The acid of several units (etano-1,2-di-ildicarbâmico) is divided in the form it was read in.
  const form = piecesOf(acid) ? 'ácido ' + stem + 'ico' + closing : undefined;
  return composedOf(validateNamedGraph(graph), [
    { text: source, form, copies: [{ graph: acid, atomOf: i => i }] }
  ]);
}
