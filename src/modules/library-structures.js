// Os nomes de uma estrutura desenhada que está na biblioteca mas a nomenclatura não nomeia.
import { hasUnusualHydrogens } from './chemistry.js';
import { refinedLabels } from './graph.js';
import { LIB } from './library.js';
import {
  cipGraphContext,
  cipTetraDescriptor,
  normalizeNonStereogenicTetrahedralMarks
} from './nomenclature/cip.js';
import { parseSMILES } from './smiles.js';

/* A maior é a α-ciclodextrina: 126 átomos, com os hidrogênios. */
const MAX_ATOMS = 126;

/* Chave de comparação de estruturas pequenas, pelos átomos pesados: elemento e carga, vizinhos e ordens de ligação. Não
   distingue isótopos nem radicais; serve só para as poucas estruturas de LIB. `descriptors`: os descritores R e S, por id, se
   a configuração conta. */
function structureKey({ atoms, bonds }, descriptors = null) {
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
    heavy.map(({ atom, id }) => atom.el + (atom.q || 0) + (descriptors?.get(id) ?? '')),
    neighbours
  )
    .sort()
    .join('|');
}

/* Os descritores R e S dos centros marcados, por id. */
function descriptorsOf({ atoms, bonds }) {
  const index = new Map(atoms.map((atom, i) => [atom.id ?? i, i])),
    context = cipGraphContext({
      atoms: atoms.map(({ id, ...atom }) => ({
        ...atom,
        stereo: atom.stereo && {
          ...atom.stereo,
          refs: atom.stereo.refs.map(ref => (ref === null ? null : index.get(ref)))
        }
      })),
      bonds: bonds.map(bond => ({ a: index.get(bond.a), b: index.get(bond.b), o: bond.o }))
    });
  return new Map([...index].map(([id, i]) => [id, cipTetraDescriptor(context, i)]));
}

/* Se algum átomo tem hidrogênios a menos ou a mais. Os radicais da biblioteca (NO) têm o nome de composição (binary-names.js). */
function hasRadical({ atoms, bonds }) {
  const bondSums = new Map();
  for (const { a, b, o } of bonds) for (const id of [a, b]) bondSums.set(id, (bondSums.get(id) || 0) + o);
  return atoms.some((atom, i) => hasUnusualHydrogens(atom, bondSums.get(atom.id ?? i) || 0));
}
/* Por chave: o nome comum, o nome IUPAC e, se a entrada tem centros marcados, a chave com a configuração (`configured`). */
let entriesByKey = null;
/* { name, iupac }, ou null se a estrutura não está na biblioteca. */
export function libraryEntryOf({ atoms, bonds }) {
  if (!atoms.length || atoms.length > MAX_ATOMS) return null;
  // Isótopos e radicais não são a molécula da biblioteca.
  if (atoms.some(atom => atom.isotope) || hasRadical({ atoms, bonds })) return null;
  if (!entriesByKey) {
    entriesByKey = new Map();
    for (const [names, smiles, iupac] of LIB)
      try {
        const graph = parseSMILES(smiles, normalizeNonStereogenicTetrahedralMarks);
        if (hasRadical(graph)) continue;
        const key = structureKey(graph),
          configured = graph.atoms.some(atom => atom.stereo) && structureKey(graph, descriptorsOf(graph));
        if (!entriesByKey.has(key)) entriesByKey.set(key, { name: names[0], iupac, configured });
      } catch {
        // Uma entrada que não se lê não impede as outras.
      }
  }
  const entry = entriesByKey.get(structureKey({ atoms, bonds }));
  if (!entry) return null;
  const { name, iupac, configured } = entry;
  return !configured || structureKey({ atoms, bonds }, descriptorsOf({ atoms, bonds })) === configured
    ? { name, iupac }
    : null;
}
