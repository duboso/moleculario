// O nome comum de uma estrutura desenhada que está na biblioteca mas a nomenclatura não nomeia.
import { hasUnusualHydrogens } from './chemistry.js';
import { refinedLabels } from './graph.js';
import { LIB } from './library.js';
import { normalizeNonStereogenicTetrahedralMarks } from './nomenclature/cip.js';
import { parseSMILES } from './smiles.js';

const MAX_ATOMS = 40;

/* Chave de comparação de estruturas pequenas, pelos átomos pesados: elemento e carga, vizinhos e ordens de ligação. Não
   distingue estereoquímica, isótopos nem radicais; serve só para as poucas estruturas de LIB. */
function structureKey({ atoms, bonds }) {
  const heavy = atoms.map((atom, i) => ({ atom, id: atom.id ?? i })).filter(({ atom }) => atom.el !== 'H'),
    index = new Map(heavy.map(({ id }, i) => [id, i])),
    neighbours = heavy.map(() => []);
  for (const bond of bonds) {
    const a = index.get(bond.a),
      b = index.get(bond.b);
    if (a === undefined || b === undefined) continue;
    neighbours[a].push([b, bond.o]);
    neighbours[b].push([a, bond.o]);
  }
  // Sem átomos pesados, os hidrogênios: H₂.
  if (!heavy.length) return 'H' + atoms.length + ':' + atoms.reduce((sum, atom) => sum + (atom.q || 0), 0);
  return refinedLabels(
    heavy.map(({ atom }) => atom.el + (atom.q || 0)),
    neighbours
  )
    .sort()
    .join('|');
}

let namesByKey = null;
export function libraryNameOf({ atoms, bonds }) {
  if (!atoms.length || atoms.length > MAX_ATOMS) return '';
  const bondSums = new Map();
  for (const { a, b, o } of bonds) for (const id of [a, b]) bondSums.set(id, (bondSums.get(id) || 0) + o);
  // Isótopos e radicais não são a molécula da biblioteca.
  if (atoms.some(atom => atom.isotope || hasUnusualHydrogens(atom, bondSums.get(atom.id) || 0))) return '';
  if (!namesByKey) {
    namesByKey = new Map();
    for (const [names, smiles] of LIB)
      try {
        const key = structureKey(parseSMILES(smiles, normalizeNonStereogenicTetrahedralMarks));
        if (!namesByKey.has(key)) namesByKey.set(key, names[0]);
      } catch {
        // Uma entrada que não se lê não impede as outras.
      }
  }
  return namesByKey.get(structureKey({ atoms, bonds })) || '';
}
