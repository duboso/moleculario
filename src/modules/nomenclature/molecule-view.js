import { hydrogensOf } from '../chemistry.js';
import { STANDARD_BONDING_NUMBERS, lambdaElement } from './bonding-numbers.js';
import { normalizeNonStereogenicTetrahedralMarks } from './cip.js';
import { dehydrogenatedBonds } from './dehydrogenation.js';
import { neededLocalizedBonds } from './localized-bonds.js';
import { isPrefixOnlyCarbon, markedAtoms, recordView } from './perception.js';
import { perceiveRings } from './ring-perception.js';
import { workingAtom } from './working-atom.js';
/* The working view of a structure shared by the naming stages: a copy of the atoms (stereo
   references kept), adjacency lists, the bond list, the heavy atoms and a CIP graph whose
   non-stereogenic tetrahedral marks are cleared. Returns null for an empty, disconnected or
   valence-flagged structure, which is not named. */
/* `stereo`: the stereodescriptors of a fragment, inherited from the molecule it was cut from
   (fragmentStereodescriptors), and `localization` the marks of its localized double bonds (fragmentLocalization); by
   default they are computed in the view's own structure. */
export function createMoleculeView(input, { stereo = null, localization = null } = {}) {
  if (!input.atoms.length) return null;
  let atoms = input.atoms.map(atom => workingAtom(atom));
  const idx = new Map(atoms.map((a, i) => [a.id === undefined ? i : a.id, i])),
    adj = atoms.map(() => []),
    edges = [];
  for (const b of input.bonds) {
    const a = idx.get(b.a),
      c = idx.get(b.b);
    if (a === undefined || c === undefined) continue;
    adj[a].push({ i: c, o: b.o });
    adj[c].push({ i: a, o: b.o });
    edges.push({
      a,
      c,
      o: b.o,
      dir: b.dir,
      dirFrom: b.dirFrom === b.a ? a : b.dirFrom === b.b ? c : undefined
    });
  }
  const cipGraph = {
    atoms,
    bonds: edges.map(edge => ({ a: edge.a, b: edge.c, o: edge.o, dir: edge.dir, dirFrom: edge.dirFrom }))
  };
  normalizeNonStereogenicTetrahedralMarks(cipGraph);
  recordView(atoms, { cipGraph, stereo, input, idx });
  const heavy = atoms.map((a, i) => (a.el === 'H' ? -1 : i)).filter(i => i >= 0);
  if (!heavy.length) return null;
  if (heavy.some(i => atoms[i]._valenceWarning)) return null;
  const seen = new Set([heavy[0]]),
    queue = [heavy[0]];
  for (let h = 0; h < queue.length; h++)
    for (const e of adj[queue[h]])
      if (atoms[e.i].el !== 'H' && !seen.has(e.i)) {
        seen.add(e.i);
        queue.push(e.i);
      }
  if (seen.size !== heavy.length) return null;
  const marks = ringBondingNumbers({ atoms, adj, heavy });
  atoms = markedAtoms(atoms, marks);
  // P-31.2.4: a ring triple bond named by "desidro" is a double one of the parent hydride, its atoms without hydrogen.
  const dehydrogenated = dehydrogenatedBonds({ atoms, adj, heavy }),
    dehydroMarks = new Map(dehydrogenated.flat().map(atom => [atom, { dehydro: true, hx: 0 }]));
  for (const [a, c] of dehydrogenated)
    for (const bond of [
      adj[a].find(edge => edge.i === c),
      adj[c].find(edge => edge.i === a),
      edges.find(edge => (edge.a === a && edge.c === c) || (edge.a === c && edge.c === a))
    ])
      bond.o = 2;
  atoms = markedAtoms(atoms, dehydroMarks);
  atoms = markedAtoms(atoms, localization ?? localizationMarks({ adj, heavy, cipGraph }));
  const hydrogenCount = atom =>
    adj[atom].filter(edge => atoms[edge.i].el === 'H').length +
    ((dehydroMarks.get(atom) ?? marks.get(atom))?.hx ??
      hydrogensOf(
        atoms[atom],
        adj[atom].reduce((sum, edge) => sum + edge.o, 0)
      ));
  return {
    input,
    atoms,
    idx,
    adj,
    edges,
    heavy,
    cipGraph,
    hydrogenCount,
    carbons: heavy.filter(i => atoms[i].el === 'C' && !isPrefixOnlyCarbon(i, adj, atoms))
  };
}
/* P-25.7.1.2: the ring atoms whose double bonds are localized, when the structure has bond-shift isomers: Map atom →
   {localized}, what tells it from them. A parent hydride that bears nothing has no symbol for it. */
function localizationMarks({ adj, heavy, cipGraph }) {
  const { systems, isRingBond } = perceiveRings(new Set(heavy), adj),
    ringBonds = systems
      .filter(({ atoms: members }) => members.size < heavy.length)
      .map(({ atoms: members }) =>
        cipGraph.bonds.filter(({ a, b }) => members.has(a) && members.has(b) && isRingBond(a, b))
      );
  return new Map(
    neededLocalizedBonds(cipGraph, ringBonds).flatMap(localized =>
      [...localized.atoms].map(atom => [atom, { localized }])
    )
  );
}
/* The same marks for a fragment of the molecule of `atoms`, `map` giving its index of each atom: its ring systems keep
   the localization they have in the whole. */
export function fragmentLocalization(atoms, map) {
  const marks = new Map();
  for (const localized of new Set([...map.keys()].flatMap(atom => atoms[atom].localized ?? []))) {
    if ([...localized.atoms].some(atom => !map.has(atom))) continue;
    const own = {
      atoms: new Set([...localized.atoms].map(atom => map.get(atom))),
      choices: localized.choices.map(bonds => bonds.map(pair => pair.map(atom => map.get(atom))))
    };
    for (const atom of own.atoms) marks.set(atom, { localized: own });
  }
  return marks;
}
/* P-14.1.3: the ring heteroatoms with a nonstandard bonding number: Map atom → {el, hx}, the symbol of
   the element with its number and the hydrogen atoms that are not drawn. The bonding number counts
   every bond of a neutral atom; a cation that has gained a hydron (-io) has one bond more, and one whose
   ring bonds alone exceed the standard number has lost a hydride from the next one (P-73.3.1:
   5λ⁵-quinolizin-5-ílio). */
function ringBondingNumbers({ atoms, adj, heavy }) {
  const marks = new Map(),
    odd = heavy.filter(i => {
      const { el, q = 0 } = atoms[i];
      if (el === 'C' || !(el in STANDARD_BONDING_NUMBERS) || (q && q !== 1)) return false;
      return bondCount(i) !== STANDARD_BONDING_NUMBERS[el] + q || q === 1;
    });
  if (!odd.length) return marks;
  const { ringAtoms, isRingBond } = perceiveRings(new Set(heavy), adj);
  for (const i of odd) {
    if (!ringAtoms.has(i)) continue;
    const { el, q = 0 } = atoms[i],
      standard = STANDARD_BONDING_NUMBERS[el],
      total = bondCount(i),
      inRing = adj[i].reduce((sum, edge) => sum + (isRingBond(i, edge.i) ? edge.o : 0), 0);
    // One bond less than the standard number: a hydride lost from it, without λ (P-73.2.2.1:
    // 2,5-dioxopirrolidin-1-ílio).
    const number =
      q === 1 && inRing === standard + 1 ? standard + 2 : q === 1 && total < standard ? standard : total - q;
    if (Number.isInteger(number) && number !== standard && number >= 0 && number <= 7)
      marks.set(i, { el: lambdaElement(el, number), hx: hydrogensOf(atoms[i], drawnBonds(i)) });
  }
  return marks;
  function drawnBonds(i) {
    return adj[i].reduce((sum, edge) => sum + edge.o, 0);
  }
  function bondCount(i) {
    return drawnBonds(i) + hydrogensOf(atoms[i], drawnBonds(i));
  }
}
