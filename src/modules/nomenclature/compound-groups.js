/* The groups named from a compound: acyl (acetil ← ácido acético), acylamino and acylhydrazido (acetamido ←
   acetamida) and cationic groups (azanioil ← azânio), P-65.1.7, P-66.1.1.4.4, P-66.3.2.3, P-73.6. Each is read
   through the name of its compound, by `parseName` (parseIUPACName). */
import { normalizeEnclosingMarks, unenclose } from './lexicon.js';
import { IUPAC_PREFIXES } from './prefix-spellings.js';
import {
  acidNameFromAcylPrefix,
  acidCenterElement,
  RING_CATIONYL,
  cationNameOfCationylPrefix
} from './acyl-names.js';
import { rethrowUnlessRefusal } from './errors.js';
import { suffixAtoms, composedOf, readAs, copyAt } from './name-composition.js';
import { locatedStereodescriptors } from './cip.js';
/* The atoms double-bonded to the carbon or sulfur atom of an acyl group. */
const ACYL_HETEROATOMS = new Set(['O', 'N', 'S', 'Se', 'Te']);
/* An acyl prefix read through its acid: the acid graph without the hydroxy oxygen, with the free
   valence on the carbonyl carbon. */
export function parseAcylPrefixName(name, parseName) {
  const text = normalizeEnclosingMarks(name),
    acyl = IUPAC_PREFIXES[text] || text;
  const acidName = acidNameFromAcylPrefix(acyl);
  if (!acidName) return null;
  const center = acidCenterElement(acidName);
  let graph = null;
  try {
    graph = parseName(acidName);
  } catch (error) {
    rethrowUnlessRefusal(error);
    return null;
  }
  if (!graph) return null;
  const adj = graph.atoms.map(() => []);
  for (const b of graph.bonds) {
    adj[b.a].push({ i: b.b, o: b.o });
    adj[b.b].push({ i: b.a, o: b.o });
  }
  const hydroxyls = graph.atoms.flatMap((atom, i) =>
    atom.el === 'O' &&
    adj[i].length === 1 &&
    adj[i][0].o === 1 &&
    graph.atoms[adj[i][0].i].el === center &&
    adj[adj[i][0].i].some(e => ACYL_HETEROATOMS.has(graph.atoms[e.i].el) && e.o >= 1.75)
      ? [i]
      : []
  );
  // With a carboxy prefix beside it (3-carboxipropanoil), that of the suffix.
  const [hydroxyl, other] =
    hydroxyls.length > 1 ? hydroxyls.filter(atom => suffixAtoms(graph, 'O').includes(atom)) : hydroxyls;
  if (hydroxyl === undefined || other !== undefined) return null;
  const carbonyl = adj[hydroxyl][0].i,
    map = new Map(),
    sub = { atoms: [], bonds: [] };
  graph.atoms.forEach((atom, i) => {
    if (i !== hydroxyl) {
      map.set(i, sub.atoms.length);
      sub.atoms.push(atom);
    }
  });
  for (const b of graph.bonds)
    if (b.a !== hydroxyl && b.b !== hydroxyl) sub.bonds.push({ ...b, a: map.get(b.a), b: map.get(b.b) });
  for (const atom of sub.atoms)
    if (atom.stereo)
      atom.stereo = {
        ...atom.stereo,
        refs: atom.stereo.refs.map(ref => (ref === null ? null : ref === hydroxyl ? null : map.get(ref)))
      };
  composedOf(sub, [{ text: acyl, copies: [{ graph, atomOf: i => map.get(i) }] }]);
  // The descriptors of the acid, whose CIP ranking the acyl group alone would not have.
  const stereo = locatedStereodescriptors(graph).map(({ kind, center, bond }) =>
    bond ? { kind, bond: bond.map(atom => map.get(atom)) } : { kind, center: map.get(center) }
  );
  return { graph: sub, nitrogen: map.get(carbonyl), stereo, compound: graph };
}
function parseRingCationylFragment(name, parseName) {
  let graph = null;
  try {
    graph = parseName(normalizeEnclosingMarks(name).replace(/il$/, 'carboxilato'));
  } catch (error) {
    rethrowUnlessRefusal(error);
  }
  if (!graph) return null;
  const edges = graph.atoms.map(() => []);
  for (const { a, b } of graph.bonds) {
    edges[a].push(b);
    edges[b].push(a);
  }
  const ion = graph.atoms.findIndex(({ el, q }) => el === 'O' && q === -1);
  if (ion < 0 || graph.atoms.some(({ q }, i) => q < 0 && i !== ion)) return null;
  const [carbon] = edges[ion],
    removed = new Set([carbon, ...edges[carbon].filter(i => graph.atoms[i].el === 'O')]),
    nitrogen = edges[carbon].find(i => !removed.has(i)),
    kept = graph.atoms.flatMap((_, i) => (removed.has(i) ? [] : [i])),
    at = new Map(kept.map((i, k) => [i, k]));
  return {
    graph: {
      atoms: kept.map((i, k) => ({ ...graph.atoms[i], id: k })),
      bonds: graph.bonds
        .filter(({ a, b }) => at.has(a) && at.has(b))
        .map(bond => ({ ...bond, a: at.get(bond.a), b: at.get(bond.b) }))
    },
    nitrogen: at.get(nitrogen)
  };
}
/* A guanidinium cation with the free valence at its nitrogen atom N, and the charge there: the atoms of
   guanidine are read as C, N, N′, N″. */
function guanidiniumFragment(graph, charged, name) {
  const [carbon, center] = [0, 1],
    joins = (bond, atom) => [bond.a, bond.b].includes(carbon) && [bond.a, bond.b].includes(atom),
    moved = {
      ...graph,
      atoms: graph.atoms.map((atom, i) =>
        i === center || i === charged ? { ...atom, q: Number(i === center) } : atom
      ),
      bonds: graph.bonds.map(bond =>
        joins(bond, center) ? { ...bond, o: 2 } : joins(bond, charged) ? { ...bond, o: 1 } : bond
      )
    },
    onCenter = moved.bonds.filter(({ a, b }) => a === center || b === center);
  if (onCenter.length > 2) return null;
  return { graph: readAs(moved, normalizeEnclosingMarks(name)), nitrogen: center, order: 1 };
}
/* The cation of a cationyl prefix read as a fragment: its graph with the free valence (`nitrogen`,
   as in the other fragments) at its single cationic atom, which must have a hydrogen atom to give
   up; null otherwise. */
const CATION_BONDING = Object.freeze({ N: 4, P: 4, As: 4, Sb: 4, O: 3, S: 3, Se: 3, Te: 3 });
export function parseCationylFragment(name, parseName) {
  if (RING_CATIONYL.test(normalizeEnclosingMarks(name))) return parseRingCationylFragment(name, parseName);
  const cation = cationNameOfCationylPrefix(name);
  if (!cation) return null;
  let graph = null;
  try {
    graph = parseName(cation);
  } catch (error) {
    rethrowUnlessRefusal(error);
    return null;
  }
  if (!graph) return null;
  const charged = graph.atoms.flatMap((atom, i) => ((atom.q || 0) !== 0 ? [i] : []));
  if (charged.length !== 1) return null;
  if (cation.endsWith('guanidinio')) return guanidiniumFragment(graph, charged[0], name);
  const [center] = charged,
    atom = graph.atoms[center],
    // P-73.6: "-ioilideno", a double free valence (azanioilideno, N-metilmetanaminioilideno).
    order = normalizeEnclosingMarks(name).endsWith('ilideno') ? 2 : 1,
    bonds = graph.bonds.reduce((sum, b) => sum + (b.a === center || b.b === center ? b.o : 0), 0);
  if (atom.q !== 1 || !CATION_BONDING[atom.el] || bonds + order > CATION_BONDING[atom.el]) return null;
  return { graph: readAs(graph, normalizeEnclosingMarks(name)), nitrogen: center, order };
}
/* "<acyl>oxi" (P-65.6.3.3): the acyl group on an oxygen; a substituted acyl group is enclosed,
   "(hidroxiacetil)oxi" (P-16.5.1). */
export function parseAcyloxyPrefixName(name, parseName) {
  const text = normalizeEnclosingMarks(name);
  if (!text.endsWith('oxi')) return null;
  const acylText = unenclose(text.slice(0, -'oxi'.length)),
    acyl = parseAcylPrefixName(acylText, parseName);
  if (!acyl) return null;
  const oxygen = acyl.graph.atoms.length;
  return {
    graph: composedOf(
      {
        atoms: [...acyl.graph.atoms, { el: 'O', q: 0, x: 0, y: 0 }],
        bonds: [...acyl.graph.bonds, { a: acyl.nitrogen, b: oxygen, o: 1 }]
      },
      [
        { text: acylText, copies: [copyAt(acyl.graph, 0)] },
        { text: 'oxi', atoms: [oxygen] }
      ]
    ),
    nitrogen: oxygen,
    stereo: acyl.stereo,
    acyl
  };
}
/* P-66.1.1.4.4: "<amide name minus a>o" (propanamido) read through the amide it comes from. */
export function parseAcylaminoPrefixName(name, parseName) {
  const text = normalizeEnclosingMarks(name);
  if (text.endsWith('hidrazido')) return parseAcylhydrazidoPrefixName(text, parseName);
  // Nitramido is an amino group (P-67.1.4.3.2).
  if (!text.endsWith('amido') || text === 'amido' || text.endsWith('nitramido')) return null;
  let graph = null;
  try {
    graph = parseName(text.slice(0, -1) + 'a');
  } catch (error) {
    rethrowUnlessRefusal(error);
    return null;
  }
  if (!graph) return null;
  const adj = graph.atoms.map(() => []);
  for (const b of graph.bonds) {
    adj[b.a].push({ i: b.b, o: b.o });
    adj[b.b].push({ i: b.a, o: b.o });
  }
  const isAcylAtom = atom =>
    ['C', 'S'].includes(graph.atoms[atom].el) &&
    adj[atom].some(x => x.o >= 1.75 && ACYL_HETEROATOMS.has(graph.atoms[x.i].el));
  // The nitrogen atom of a ring, N-(morfolin-4-il)acetamido, or an oxygen atom, N-hidroxiacetamido.
  const isHeteroGroup = atom =>
    (graph.atoms[atom].el === 'N' && adj[atom].length === 3) || graph.atoms[atom].el === 'O';
  // The amide nitrogen keeps one hydrogen for the free valence: it has at most one N-substituent
  // (N-metilacetamido, N-acetilacetamido, P-66.1.2).
  const nitrogens = graph.atoms.flatMap((atom, i) =>
    atom.el === 'N' &&
    (atom.q || 0) === 0 &&
    adj[i].length <= 2 &&
    adj[i].every(e => e.o === 1 && (['C', 'S'].includes(graph.atoms[e.i].el) || isHeteroGroup(e.i))) &&
    adj[i].some(e => isAcylAtom(e.i))
      ? [i]
      : []
  );
  // With another amide group in a prefix ("2-acetamidoacetamido"), that of the suffix.
  const [nitrogen, other] =
    nitrogens.length > 1 ? nitrogens.filter(atom => suffixAtoms(graph, 'N').includes(atom)) : nitrogens;
  return nitrogen !== undefined && other === undefined
    ? { graph: readAs(graph, text), nitrogen, compound: graph }
    : null;
}
/* P-66.3.2.3: an acylhydrazido prefix, its hydrazide with the free valence on N′, which has no
   other substituent (acetohidrazido, N-etilacetohidrazido): {graph, nitrogen} or null. */
function parseAcylhydrazidoPrefixName(text, parseName) {
  if (text === 'hidrazido' || /n′/i.test(text)) return null;
  let graph = null;
  try {
    graph = parseName(text.slice(0, -1) + 'a');
  } catch (error) {
    rethrowUnlessRefusal(error);
    return null;
  }
  if (!graph) return null;
  const adj = graph.atoms.map(() => []);
  for (const b of graph.bonds) {
    adj[b.a].push({ i: b.b, o: b.o });
    adj[b.b].push({ i: b.a, o: b.o });
  }
  const isCarbonyl = i =>
    graph.atoms[i].el === 'C' && adj[i].some(x => ACYL_HETEROATOMS.has(graph.atoms[x.i].el) && x.o >= 1.75);
  // N′: a neutral nitrogen bonded only to the N of a hydrazide (one bearing an acyl carbon).
  const nitrogens = graph.atoms.flatMap((atom, i) =>
    atom.el === 'N' &&
    (atom.q || 0) === 0 &&
    adj[i].length === 1 &&
    adj[i][0].o === 1 &&
    graph.atoms[adj[i][0].i].el === 'N' &&
    adj[adj[i][0].i].some(x => x.o === 1 && isCarbonyl(x.i))
      ? [i]
      : []
  );
  // The two of hydrazinecarbohydrazide are equivalent.
  return nitrogens.length === 1 || text === 'hidrazinacarbohidrazido'
    ? { graph: readAs(graph, text), nitrogen: nitrogens[0], compound: graph }
    : null;
}
