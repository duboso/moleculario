import { CHALCOGENS } from '../elements.js';
import { composedOf, piecesOf } from './name-composition.js';
import { validateNamedGraph } from './graph-builder.js';
import { IUPAC_COMPLEX_MULTIPLIERS, IUPAC_MULTIPLIERS } from './lexicon.js';
import { bondsAround } from './resonance-forms.js';
/* P-72.2.2.2.1.1: the anions of thioic, dithioic and peroxy acids and of their selenium and tellurium
   analogues, named from the acid with "-ato" for "-ico": etanotioato, dimetilcarbamoditioato,
   etanoperoxoato; and those of carbamic acids, dimetilcarbamato, etano-1,2-di-ilbis(carbamoditioato). The charge of a thioate is on either chalcogen atom: the forms drawn are of one
   anion. Provided for structures without other charges, each of whose groups of this kind is an ion. */
const ACID =
  /^(?:(?:O|S|Se|Te)-)?ácido (.*(?:tioic|ditioic|selenoic|teluroic|peroxoic|\(ditioic|\(disselenoic|carbamic).*)$/;
const hydronated = atom => ({ ...atom, q: 0, ...(Number.isInteger(atom.hx) ? { hx: atom.hx + 1 } : {}) });
/* Whether the charge is on the acid group, and not on another one (4-carbonoperoxoilfenolato). */
function isAcidIon(structure, ion) {
  const around = bondsAround(structure),
    isChalcogen = i => CHALCOGENS.includes(structure.atoms[i].el);
  let center = around[ion][0]?.i;
  if (center !== undefined && isChalcogen(center)) center = around[center].find(edge => edge.i !== ion)?.i;
  return center !== undefined && around[center].some(edge => edge.o === 2 && isChalcogen(edge.i));
}
/* How many of these groups an adjective has: carbonoditioico and etanobis(tioico) two. */
function groupsIn(adjective) {
  const [, multiplier] = MULTIPLIED_UNIT.exec(adjective) ?? [],
    count = Object.keys(IUPAC_MULTIPLIERS).find(n =>
      [IUPAC_MULTIPLIERS[n], IUPAC_COMPLEX_MULTIPLIERS[n]].includes(multiplier)
    );
  return Number(count ?? 1);
}
const MULTIPLIED_UNIT = /(di|tri|tetra|bis|tris|tetraquis)\(?carbam[a-z]*\)?$/;
/* The name of such an anion, or null. `nameNeutral` names its acid. */
export function nameThioateAnion(structure, nameNeutral) {
  const ions = structure.atoms.flatMap((atom, i) => (atom.q ? [i] : []));
  if (
    !ions.length ||
    ions.some(i => structure.atoms[i].q !== -1 || !CHALCOGENS.includes(structure.atoms[i].el))
  )
    return null;
  if (!ions.every(i => isAcidIon(structure, i))) return null;
  const acid = nameNeutral({
      atoms: structure.atoms.map(atom => (atom.q ? hydronated(atom) : atom)),
      bonds: structure.bonds
    }),
    [, adjective] = ACID.exec(acid ?? '') ?? [],
    count = adjective ? groupsIn(adjective) : 0;
  if (ions.length !== count) return null;
  return adjective?.match(/ico\)?$/) ? adjective.replace(/ico(\)?)$/, 'ato$1') : null;
}
/* Name reader: the acid, without the hydron of its group. Undefined when the name is not one of these. */
export function readThioateAnion(source, parseName) {
  const [, stem, closing] =
    /^(\S*(?:tio|seleno|teluro|peroxo|carbam))ato(\)?)$/i.exec(source.normalize('NFC')) ?? [];
  if (stem === undefined) return undefined;
  const acid = parseName('ácido ' + stem + 'ico' + closing);
  if (!acid || acid.atoms.some(atom => atom.q)) return undefined;
  const bondsOf = i => acid.bonds.filter(bond => bond.a === i || bond.b === i),
    other = (bond, i) => (bond.a === i ? bond.b : bond.a),
    // The -SH or -OH of a carbon atom with a double-bonded chalcogen, or the -OOH of a peroxy acid.
    isAcidAtom = i => {
      const [bond, ...rest] = bondsOf(i);
      if (!CHALCOGENS.includes(acid.atoms[i].el) || rest.length || bond?.o !== 1) return false;
      let center = other(bond, i);
      if (CHALCOGENS.includes(acid.atoms[center].el))
        center = other(
          bondsOf(center).find(item => item !== bond),
          center
        );
      return bondsOf(center).some(
        item => item.o === 2 && CHALCOGENS.includes(acid.atoms[other(item, center)].el)
      );
    },
    acidAtoms = acid.atoms.flatMap((_, i) => (isAcidAtom(i) ? [i] : []));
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
