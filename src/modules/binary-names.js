// O nome de composição dos compostos binários moleculares (Red Book, IR-5.2): pentafluoreto de iodo, tricloreto de
// fósforo. Só os de um átomo central, sem carbono nem hidrogênio, entre eles os radicais NO, NO₂ e ClO₂. É o que o app destaca neles, com o nome sistemático do
// Blue Book (pentafluoro-λ⁵-iodano) embaixo; a leitura deles na busca é de nomenclature/binary-compounds.js.
import { hydrogensOf } from './chemistry.js';
import { EL } from './elements.js';

export const BINARY_MULTIPLIERS = Object.freeze({
  mono: 1,
  di: 2,
  tri: 3,
  tetra: 4,
  penta: 5,
  hexa: 6,
  hepta: 7
});
export const BINARY_HALIDES = Object.freeze({ fluoreto: 'F', cloreto: 'Cl', brometo: 'Br', iodeto: 'I' });
/* Quantos halogênios cada átomo central pode ter, e quantos oxigênios em ligações duplas. */
export const HALIDE_COUNTS = Object.freeze({
    ...{ Be: [2], B: [3], Al: [3], C: [4], Si: [4], Ge: [4], Sn: [2, 4], N: [3], O: [2] },
    ...{ P: [3, 5], As: [3, 5], Sb: [3, 5], S: [2, 4, 6], Se: [2, 4, 6], Te: [2, 4, 6] },
    ...{ Cl: [1, 3, 5], Br: [1, 3, 5], I: [1, 3, 5, 7], Kr: [2], Xe: [2, 4, 6] },
    ...{ Mo: [5, 6], W: [5, 6], U: [4, 6] }
  }),
  OXIDE_COUNTS = Object.freeze({
    ...{ C: [2], S: [2, 3], Se: [2, 3], Te: [2, 3], Xe: [3, 4] },
    // Os metais em cargas que não são de íons: trióxido de crômio, tetraóxido de ósmio.
    ...{ Cr: [3], Mo: [3], W: [3], Ru: [4], Os: [4] }
  });
/* Os óxidos que são radicais, pelo átomo central e pelo número de oxigênios. No Red Book (tabela IX), o cloro vem depois do
   oxigênio: dioxygen chloride. */
const RADICAL_OXIDES = Object.freeze({
  N1: ['monóxido', 'nitrogênio'],
  N2: ['dióxido', 'nitrogênio'],
  Cl2: ['cloreto', 'dioxigênio']
});

const MULTIPLIER_OF = Object.fromEntries(Object.entries(BINARY_MULTIPLIERS).map(([word, n]) => [n, word])),
  HALIDE_OF = Object.fromEntries(Object.entries(BINARY_HALIDES).map(([word, el]) => [el, word])),
  // Do menos ao mais eletronegativo: entre dois halogênios, o central é o primeiro (monocloreto de iodo).
  HALOGENS = ['I', 'Br', 'Cl', 'F'],
  MAX_LIGANDS = 7;

function multiplied(count, word) {
  const multiplier = MULTIPLIER_OF[count];
  // A vogal do prefixo não cai (tetraóxido), exceto em monóxido (IR-5.2); e hífen entre vogais iguais (Acordo, Base XVI):
  // tri-iodeto.
  if (count === 1 && word === 'óxido') return 'monóxido';
  return multiplier + (multiplier.at(-1) === word[0] ? '-' : '') + word;
}
/* O nome e os trechos dele: o ânion, `de` e o outro elemento, com os ids dos átomos de cada um. */
function compositionName(anion, anionAtoms, cation, cationAtoms) {
  const name = `${anion} de ${cation}`;
  return {
    name,
    parts: [
      { spans: [[0, anion.length]], atoms: anionAtoms, within: [] },
      { spans: [[anion.length + ' de '.length, name.length]], atoms: cationAtoms, within: [] }
    ]
  };
}
const hydrogensIn = (atoms, ends) =>
  atoms.some((atom, i) =>
    hydrogensOf(
      atom,
      ends[i].reduce((sum, { o }) => sum + o, 0)
    )
  );
/* O nome de um óxido que é radical (NO, NO₂, ClO₂), o mesmo em todas as formas de ressonância: o elétron sozinho e as cargas
   podem estar em qualquer átomo. */
function radicalOxideOf({ atoms, bonds }) {
  const center = atoms.findIndex(({ el }) => el !== 'O'),
    words = RADICAL_OXIDES[atoms[center]?.el + bonds.length];
  if (!words || atoms.length !== bonds.length + 1) return null;
  const idOf = i => atoms[i].id ?? i,
    ends = atoms.map((_, i) => bonds.filter(({ a, b }) => a === idOf(i) || b === idOf(i))),
    oxygens = atoms.flatMap((_, i) => (i === center ? [] : [i]));
  if (
    ends[center].length !== bonds.length ||
    oxygens.some(i => atoms[i].el !== 'O') ||
    atoms.some(({ isotope }) => isotope) ||
    atoms.reduce((sum, { q }) => sum + (q || 0), 0) ||
    hydrogensIn(atoms, ends)
  )
    return null;
  const [anion, cation] = words,
    groups = [oxygens.map(idOf), [idOf(center)]];
  // No cloreto de dioxigênio, o ânion é o átomo central.
  if (cation === 'dioxigênio') groups.reverse();
  return { ...compositionName(anion, groups[0], cation, groups[1]), isRadical: true };
}
/* O nome de composição de uma estrutura e os seus trechos, com os ids dos átomos de cada um, no formato de namePartsIUPAC:
   { name, parts: [{ spans, atoms, within }] }, com `isRadical` se ela é um radical; null se ela não é um desses compostos. */
export function binaryCompoundOf({ atoms, bonds }) {
  const radical = radicalOxideOf({ atoms, bonds });
  if (radical) return radical;
  const ligandCount = atoms.length - 1;
  if (ligandCount < 1 || ligandCount > MAX_LIGANDS || bonds.length !== ligandCount) return null;
  if (atoms.some(atom => atom.q || atom.isotope || atom.el === 'C' || atom.el === 'H')) return null;
  const idOf = i => atoms[i].id ?? i,
    ends = atoms.map((_, i) => bonds.filter(({ a, b }) => a === idOf(i) || b === idOf(i))),
    center =
      ligandCount > 1
        ? ends.findIndex(own => own.length === ligandCount)
        : HALOGENS.indexOf(atoms[0].el) <= HALOGENS.indexOf(atoms[1].el)
          ? 0
          : 1;
  if (center < 0) return null;
  const ligands = atoms.flatMap((_, i) => (i === center ? [] : [i])),
    { el } = atoms[center],
    ligand = atoms[ligands[0]].el,
    isOxide = ligand === 'O',
    counts = (isOxide ? OXIDE_COUNTS : HALIDE_COUNTS)[el],
    word = isOxide ? 'óxido' : HALIDE_OF[ligand];
  if (!word || ligand === el || !counts?.includes(ligandCount)) return null;
  if (ligands.some(i => atoms[i].el !== ligand) || bonds.some(({ o }) => o !== (isOxide ? 2 : 1)))
    return null;
  // Um hidrogênio não desenhado (PF₂H) faz dele outro composto.
  if (hydrogensIn(atoms, ends)) return null;
  return compositionName(multiplied(ligandCount, word), ligands.map(idOf), EL[el].name.toLowerCase(), [
    idOf(center)
  ]);
}
