import { implicitH } from '../chemistry.js';
import {
  cipDoubleDescriptor,
  cipGraphContext,
  cipTetraDescriptor,
  hasEquivalentTetrahedralLigands,
  normalizeNonStereogenicTetrahedralMarks
} from './cip.js';
import { isMancudeRing, perceiveRings } from './ring-perception.js';
export function collectAlkylAtoms(start, blocked, adj, atoms) {
  const group = [],
    seen = new Set([start]),
    todo = [start];
  while (todo.length) {
    const u = todo.pop();
    group.push(u);
    for (const e of adj[u])
      if (atoms[e.i].el === 'C' && !blocked.has(e.i) && !seen.has(e.i)) {
        seen.add(e.i);
        todo.push(e.i);
      }
  }
  return group;
}
export function collectConnectedAtoms(start, blocked, adj, atoms) {
  if (start < 0 || blocked.has(start)) return [];
  const group = [],
    seen = new Set([start]),
    todo = [start];
  while (todo.length) {
    const u = todo.pop();
    group.push(u);
    for (const e of adj[u])
      if (atoms[e.i].el !== 'H' && !blocked.has(e.i) && !seen.has(e.i)) {
        seen.add(e.i);
        todo.push(e.i);
      }
  }
  return group;
}
/* Atoms of the substituent reached from start (blocked excluded) that lie on a ring: an atom is
   cyclic when one of its bonds is not a bridge of the substituent graph. */
export function substituentRingAtoms(start, blocked, adj, atoms) {
  return substituentRingBonds(start, blocked, adj, atoms).atoms;
}
/* Ring atoms and ring bonds ("a,b" with a<b): a bond is cyclic when it is not a bridge. */
/* Ring bonds of the part of the structure reached from `start` without crossing `blocked`. */
export function substituentRingBonds(start, blocked, adj, atoms) {
  const { ringAtoms, isRingBond } = perceiveRings(
    new Set(collectConnectedAtoms(start, blocked, adj, atoms)),
    adj
  );
  return { atoms: ringAtoms, has: isRingBond };
}
/* A phenyl-like ring: mancude, carbon only (see isMancudeRing). */
export function isAromaticCarbocycle(ring, adj, atoms) {
  return ring.every(i => atoms[i].el === 'C') && isMancudeRing(ring, adj);
}
function monocycleOf(atom, blocked, adj, atoms) {
  const cyclic = substituentRingBonds(atom, blocked, adj, atoms);
  if (!cyclic.atoms.has(atom)) return null;
  const ring = [atom];
  for (let p = 0; p < ring.length; p++)
    for (const edge of adj[ring[p]])
      if (cyclic.has(ring[p], edge.i) && !ring.includes(edge.i)) ring.push(edge.i);
  return ring;
}
function monocycleSignature(ring, adj, atoms) {
  const ringSet = new Set(ring),
    bonds = ring
      .flatMap(i => adj[i].filter(edge => ringSet.has(edge.i) && i < edge.i).map(edge => edge.o))
      .sort();
  return (
    ring.length +
    '|' +
    ring
      .map(i => atoms[i].el)
      .sort()
      .join('') +
    '|' +
    (isAromaticCarbocycle(ring, adj, atoms) ? 'ar' : bonds.join(','))
  );
}
/* P-28, P-44.1.2.2: two identical rings joined by a single bond form a ring assembly (biphenyl),
   which is then the parent or substituent, never one ring substituting the other. */
export function joinsIdenticalRing(ringAtom, otherAtom, adj, atoms) {
  const ring = monocycleOf(ringAtom, new Set([otherAtom]), adj, atoms),
    other = monocycleOf(otherAtom, new Set([ringAtom]), adj, atoms);
  return (
    Boolean(ring && other) && monocycleSignature(ring, adj, atoms) === monocycleSignature(other, adj, atoms)
  );
}
/* P-66.5.1.2: a –C≡N group that is not the principal group is the prefix "cyano"; its carbon is
   then not part of the parent chain. */
export function isCyanoCarbon(i, adj, atoms) {
  if (atoms[i].el !== 'C' || (atoms[i].q || 0) !== 0) return false;
  const heavy = adj[i].filter(edge => atoms[edge.i].el !== 'H'),
    nitrogen = heavy.find(edge => atoms[edge.i].el === 'N' && edge.o === 3);
  return (
    Boolean(nitrogen) &&
    heavy.length === 2 &&
    (atoms[nitrogen.i].q || 0) === 0 &&
    adj[nitrogen.i].filter(edge => atoms[edge.i].el !== 'H').length === 1
  );
}
export function isAcylCarbon(i, blocked, adj, atoms) {
  if (atoms[i].el !== 'C') return false;
  const others = adj[i].filter(edge => atoms[edge.i].el !== 'H' && !blocked.has(edge.i));
  return (
    others.some(
      edge =>
        atoms[edge.i].el === 'O' &&
        edge.o >= 1.75 &&
        adj[edge.i].filter(x => atoms[x.i].el !== 'H').length === 1
    ) && others.every(edge => atoms[edge.i].el === 'C' || (atoms[edge.i].el === 'O' && edge.o >= 1.75))
  );
}
/* Every atom of a substituent hanging from blocked atoms through one bond. */
export function collectSubstituentAtoms(start, blocked, adj, atoms) {
  return collectConnectedAtoms(start, blocked, adj, atoms);
}
/* The working view of a structure shared by the naming stages: a copy of the atoms (stereo
   references kept), adjacency lists, the bond list, the heavy atoms and a CIP graph whose
   non-stereogenic tetrahedral marks are cleared. Returns null for an empty, disconnected or
   valence-flagged structure, which is not named. */
/* `stereo`: the stereodescriptors of a fragment, inherited from the molecule it was cut from
   (fragmentStereodescriptors); by default they are computed in the view's own structure. */
export function createMoleculeView(input, { stereo = null } = {}) {
  if (!input.atoms.length) return null;
  const atoms = input.atoms.map(atom => ({
    ...atom,
    stereo: atom.stereo ? { ...atom.stereo, refs: atom.stereo.refs.slice() } : null
  }));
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
  STEREODESCRIPTORS.set(atoms, stereo ?? ownStereodescriptors(cipGraph));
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
  const hydrogenCount = atom =>
    adj[atom].filter(edge => atoms[edge.i].el === 'H').length +
    implicitH(
      atoms[atom].el,
      atoms[atom].q || 0,
      adj[atom].reduce((sum, edge) => sum + edge.o, 0)
    );
  return {
    input,
    atoms,
    idx,
    adj,
    edges,
    heavy,
    cipGraph,
    hydrogenCount,
    carbons: heavy.filter(i => atoms[i].el === 'C')
  };
}
const RING_HETEROATOMS = new Set(['O', 'S', 'N']);
/* Heteroatoms that belong to the skeleton of a ring parent or ring substituent (P-22.2): the
   uncharged O, S and N atoms of ring systems made of C, O, S and N with at least one carbon. Other
   heteroatoms stay out of the skeleton. */
export function skeletalRingHeteroatoms(view) {
  const { atoms, adj, heavy } = view,
    { systems } = perceiveRings(new Set(heavy), adj),
    found = [];
  for (const system of systems) {
    const members = [...system.atoms];
    if (
      members.every(i => atoms[i].el === 'C' || (RING_HETEROATOMS.has(atoms[i].el) && !(atoms[i].q || 0))) &&
      members.some(i => atoms[i].el === 'C')
    )
      found.push(...members.filter(i => atoms[i].el !== 'C'));
  }
  return found;
}
/* Characteristic groups found in the structure, each with the atoms it consists of and the
   carbon atom ("center") that carries it on a parent hydride (P-33, P-41):
     carbonyls      C=O carbons classified as acid, peroxy acid, ester, amide, hydrazide,
                    aldehyde, ketone or acyl halide
     nitriles, imines, thiols, sulfurAcids, sulfurAmides, phosphonicAcids, peroxols
     hydroxyCarbons carbons bearing –OH
     amineGroups    acyclic amine nitrogens with their carbon roots
     cyclicAtoms    atoms that belong to a ring */
export function perceiveCharacteristicGroups(view) {
  const { atoms, adj, heavy, carbons, hydrogenCount } = view;
  const carbonyls = [],
    nitriles = [],
    thiols = [],
    sulfurAcids = [],
    sulfurAmides = [],
    phosphonicAcids = [],
    imines = [],
    peroxols = [],
    hydrazides = [];
  for (const carbon of carbons)
    for (const firstEdge of adj[carbon].filter(edge => atoms[edge.i].el === 'O' && edge.o === 1)) {
      const first = firstEdge.i;
      if ((atoms[first].q || 0) !== 0) continue;
      const firstNeighbors = adj[first].filter(edge => atoms[edge.i].el !== 'H');
      if (
        firstNeighbors.length !== 2 ||
        firstNeighbors.some(edge => (edge.i !== carbon && atoms[edge.i].el !== 'O') || edge.o !== 1) ||
        hydrogenCount(first) !== 0
      )
        continue;
      const terminalEdge = firstNeighbors.find(edge => edge.i !== carbon);
      if (!terminalEdge) continue;
      const terminal = terminalEdge.i,
        terminalNeighbors = adj[terminal].filter(edge => atoms[edge.i].el !== 'H');
      if (
        (atoms[terminal].q || 0) === 0 &&
        terminalNeighbors.length === 1 &&
        terminalNeighbors[0].i === first &&
        terminalNeighbors[0].o === 1 &&
        hydrogenCount(terminal) === 1
      )
        peroxols.push({ center: carbon, oxygens: [first, terminal] });
    }
  // A ring heteroatom bonded to a carbonyl carbon is an atom of a parent hydride or of a ring
  // substituent, so it counts as a skeletal neighbour of that carbon, like a carbon: next to a
  // ring carbonyl it makes a lactone, lactam or cyclic imide a ketone of the heterocycle
  // (P-65.6.5.1, P-66.1.4.1: oxan-2-ona, pirrolidina-2,5-diona); outside the ring it carries the
  // group as any parent atom does (P-65.1.2.2: pyrrolidine-1-carboxylic acid; P-66.1.1.1.1.3:
  // piperidine-1-carboxamide; P-66.1.3: an N-acyl group is a pseudoketone,
  // 1-(piperidin-1-yl)ethan-1-one).
  const skeletalHetero = new Set(skeletalRingHeteroatoms(view)),
    { isRingBond } = perceiveRings(new Set(heavy), adj);
  for (const c of carbons) {
    const skeletal = e =>
        atoms[e.i].el === 'C' || (skeletalHetero.has(e.i) && (isRingBond(c, e.i) || e.o === 1)),
      ns = adj[c].filter(e => atoms[e.i].el === 'C' || !skeletal(e)),
      heavyNs = adj[c].filter(e => atoms[e.i].el !== 'H');
    const dbO = ns.filter(e => atoms[e.i].el === 'O' && e.o >= 1.75),
      allSingleO = ns.filter(e => atoms[e.i].el === 'O' && e.o < 1.75);
    const singleO = allSingleO.filter(e => adj[e.i].filter(x => atoms[x.i].el !== 'H').length === 1),
      nSingle = ns.filter(e => atoms[e.i].el === 'N' && e.o < 1.75),
      nTriple = ns.filter(e => atoms[e.i].el === 'N' && e.o >= 2.75),
      halides = heavyNs.filter(e => ['F', 'Cl', 'Br', 'I'].includes(atoms[e.i].el) && e.o === 1);
    if (dbO.length) {
      const carbonCount = heavyNs.filter(skeletal).length;
      const esterO = allSingleO.filter(e => {
        const bonded = adj[e.i].filter(x => atoms[x.i].el !== 'H');
        return (
          bonded.length === 2 &&
          bonded.some(x => x.i === c) &&
          bonded.some(x => atoms[x.i].el === 'C' && x.i !== c)
        );
      });
      const peroxyOxygens = allSingleO.flatMap(edge => {
        const proximal = edge.i,
          neighbors = adj[proximal].filter(x => atoms[x.i].el !== 'H');
        if (edge.o !== 1 || neighbors.length !== 2 || !neighbors.some(x => x.i === c && x.o === 1)) return [];
        const terminalEdge = neighbors.find(x => x.i !== c && atoms[x.i].el === 'O' && x.o === 1);
        if (!terminalEdge) return [];
        const terminalNeighbors = adj[terminalEdge.i].filter(x => atoms[x.i].el !== 'H');
        if (
          (atoms[proximal].q || 0) !== 0 ||
          (atoms[terminalEdge.i].q || 0) !== 0 ||
          terminalNeighbors.length !== 1 ||
          terminalNeighbors[0].i !== proximal ||
          terminalNeighbors[0].o !== 1 ||
          hydrogenCount(terminalEdge.i) !== 1
        )
          return [];
        return [proximal, terminalEdge.i];
      });
      const isAcid =
        dbO.length === 1 &&
        allSingleO.length === 1 &&
        singleO.length === 1 &&
        !nSingle.length &&
        heavyNs.length === carbonCount + 2;
      const isPeroxyAcid =
        dbO.length === 1 &&
        allSingleO.length === 1 &&
        peroxyOxygens.length === 2 &&
        !nSingle.length &&
        heavyNs.length === carbonCount + 2;
      const isEster =
        dbO.length === 1 && esterO.length === 1 && !nSingle.length && heavyNs.length === carbonCount + 2;
      const hydrazideNitrogen = nSingle.length === 1 && nSingle[0].o === 1 ? nSingle[0].i : null;
      const attachedCarbon = heavyNs.find(edge => atoms[edge.i].el === 'C');
      const nitrogenNeighbors =
        hydrazideNitrogen === null ? [] : adj[hydrazideNitrogen].filter(edge => atoms[edge.i].el !== 'H');
      const terminalNitrogenEdge = nitrogenNeighbors.find(edge => atoms[edge.i].el === 'N' && edge.o === 1);
      const terminalNitrogen = terminalNitrogenEdge?.i;
      const terminalNitrogenNeighbors =
        terminalNitrogen === undefined ? [] : adj[terminalNitrogen].filter(edge => atoms[edge.i].el !== 'H');
      const proximalNSubRoots = nitrogenNeighbors
        .filter(edge => edge.i !== c && atoms[edge.i].el === 'C' && edge.o === 1)
        .map(edge => edge.i);
      const terminalNSubRoots = terminalNitrogenNeighbors
        .filter(edge => edge.i !== hydrazideNitrogen && atoms[edge.i].el === 'C' && edge.o === 1)
        .map(edge => edge.i);
      const proximalHydrazideBonds = nitrogenNeighbors.filter(
        edge => edge.i === c || edge.i === terminalNitrogen
      );
      const terminalHydrazideBonds = terminalNitrogenNeighbors.filter(edge => edge.i === hydrazideNitrogen);
      const isHydrazide =
        dbO.length === 1 &&
        !allSingleO.length &&
        nSingle.length === 1 &&
        carbonCount === 1 &&
        heavyNs.length === 3 &&
        attachedCarbon &&
        (atoms[hydrazideNitrogen].q || 0) === 0 &&
        proximalNSubRoots.length <= 1 &&
        nitrogenNeighbors.length === 2 + proximalNSubRoots.length &&
        proximalHydrazideBonds.length === 2 &&
        nitrogenNeighbors.every(
          edge => proximalHydrazideBonds.includes(edge) || proximalNSubRoots.includes(edge.i)
        ) &&
        terminalNitrogenEdge &&
        (atoms[terminalNitrogen].q || 0) === 0 &&
        terminalNSubRoots.length <= 2 &&
        terminalNitrogenNeighbors.length === 1 + terminalNSubRoots.length &&
        terminalHydrazideBonds.length === 1 &&
        terminalNitrogenNeighbors.every(
          edge => terminalHydrazideBonds.includes(edge) || terminalNSubRoots.includes(edge.i)
        ) &&
        hydrogenCount(hydrazideNitrogen) === 1 - proximalNSubRoots.length &&
        hydrogenCount(terminalNitrogen) === 2 - terminalNSubRoots.length;
      if (isHydrazide)
        hydrazides.push({
          attachment: attachedCarbon.i,
          carbonyl: c,
          ox: dbO[0].i,
          nitrogen: hydrazideNitrogen,
          terminalNitrogen,
          proximalNSubRoots,
          terminalNSubRoots
        });
      const isAmide =
        dbO.length === 1 &&
        !allSingleO.length &&
        nSingle.length === 1 &&
        heavyNs.length === carbonCount + 2 &&
        !isHydrazide;
      const isAldehyde =
        dbO.length === 1 &&
        !allSingleO.length &&
        !nSingle.length &&
        carbonCount <= 1 &&
        heavyNs.length === carbonCount + 1;
      const isKetone =
        dbO.length === 1 &&
        !allSingleO.length &&
        !nSingle.length &&
        carbonCount >= 2 &&
        heavyNs.length === carbonCount + 1;
      const isAcidHalide =
        dbO.length === 1 &&
        !allSingleO.length &&
        !nSingle.length &&
        halides.length === 1 &&
        carbonCount <= 1 &&
        heavyNs.length === carbonCount + 2;
      carbonyls.push({
        c,
        ox: dbO.map(e => e.i),
        singleO: singleO.map(e => e.i),
        allSingleO: allSingleO.map(e => e.i),
        peroxyOxygens,
        esterO: esterO.map(e => e.i),
        nSingle: nSingle.map(e => e.i),
        halides: halides.map(e => e.i),
        carbonCount,
        isAcid,
        isPeroxyAcid,
        isEster,
        isAmide,
        isHydrazide,
        isAldehyde,
        isKetone,
        isAcidHalide
      });
    }
    if (nTriple.length) nitriles.push({ c, ns: nTriple.map(e => e.i) });
    for (const edge of ns.filter(e => atoms[e.i].el === 'N' && e.o >= 1.75)) {
      const nitrogenNeighbors = adj[edge.i].filter(x => atoms[x.i].el !== 'H');
      if (
        nitrogenNeighbors.every(x => atoms[x.i].el === 'C') &&
        nitrogenNeighbors.filter(x => x.o >= 1.75).length === 1 &&
        nitrogenNeighbors.filter(x => x.o === 1 && atoms[x.i].el === 'C').length <= 1
      )
        imines.push({
          c,
          n: edge.i,
          nSubRoots: nitrogenNeighbors.filter(x => x.o === 1 && atoms[x.i].el === 'C').map(x => x.i)
        });
    }
  }
  for (const sulfur of heavy.filter(i => atoms[i].el === 'S' && (atoms[i].q || 0) === 0)) {
    const neighbors = adj[sulfur].filter(e => atoms[e.i].el !== 'H'),
      carbons = neighbors.filter(e => atoms[e.i].el === 'C' && e.o === 1),
      oxo = neighbors.filter(e => atoms[e.i].el === 'O' && e.o >= 1.75),
      hydroxy = neighbors.filter(
        e => atoms[e.i].el === 'O' && e.o === 1 && adj[e.i].filter(x => atoms[x.i].el !== 'H').length === 1
      );
    if (
      carbons.length === 1 &&
      hydroxy.length === 1 &&
      neighbors.length === carbons.length + oxo.length + hydroxy.length &&
      (oxo.length === 1 || oxo.length === 2)
    )
      sulfurAcids.push({
        sulfur,
        center: carbons[0].i,
        kind: oxo.length === 2 ? 'sulfonicAcid' : 'sulfinicAcid',
        oxygens: [...oxo.map(e => e.i), ...hydroxy.map(e => e.i)]
      });
    const nitrogens = neighbors.filter(e => atoms[e.i].el === 'N' && e.o === 1);
    if (
      carbons.length === 1 &&
      nitrogens.length === 1 &&
      (oxo.length === 1 || oxo.length === 2) &&
      neighbors.length === carbons.length + nitrogens.length + oxo.length
    ) {
      const nitrogen = nitrogens[0].i,
        nitrogenNeighbors = adj[nitrogen].filter(e => atoms[e.i].el !== 'H');
      if (
        (atoms[nitrogen].q || 0) === 0 &&
        nitrogenNeighbors.length === 1 &&
        nitrogenNeighbors[0].i === sulfur &&
        hydrogenCount(nitrogen) === 2
      )
        sulfurAmides.push({
          sulfur,
          center: carbons[0].i,
          nitrogen,
          oxygens: oxo.map(e => e.i),
          kind: oxo.length === 2 ? 'sulfonamide' : 'sulfinamide'
        });
    }
    if (carbons.length === 1 && neighbors.length === 1) thiols.push({ sulfur, center: carbons[0].i });
  }
  for (const phosphorus of heavy.filter(i => atoms[i].el === 'P' && (atoms[i].q || 0) === 0)) {
    const neighbors = adj[phosphorus].filter(e => atoms[e.i].el !== 'H'),
      carbons = neighbors.filter(e => atoms[e.i].el === 'C' && e.o === 1),
      oxo = neighbors.filter(e => atoms[e.i].el === 'O' && e.o >= 1.75),
      hydroxy = neighbors.filter(
        e => atoms[e.i].el === 'O' && e.o === 1 && adj[e.i].filter(x => atoms[x.i].el !== 'H').length === 1
      );
    if (carbons.length === 1 && oxo.length === 1 && hydroxy.length === 2 && neighbors.length === 4)
      phosphonicAcids.push({
        phosphorus,
        center: carbons[0].i,
        oxygens: [...oxo.map(e => e.i), ...hydroxy.map(e => e.i)]
      });
  }
  const hydroxyCarbons = [];
  for (const i of heavy)
    if (
      atoms[i].el === 'O' &&
      adj[i].some(e => atoms[e.i].el === 'C' && e.o === 1) &&
      adj[i].filter(e => atoms[e.i].el !== 'H').length === 1
    )
      hydroxyCarbons.push(adj[i].find(e => atoms[e.i].el === 'C').i);
  const cyclicAtoms = perceiveRings(new Set(heavy), adj).ringAtoms;
  // A ring nitrogen double-bonded to a ring carbon belongs to a heterocycle (P-22.2), not to an
  // imine group.
  for (let k = imines.length - 1; k >= 0; k--) if (cyclicAtoms.has(imines[k].n)) imines.splice(k, 1);
  const amideNitrogens = new Set([
    ...carbonyls.filter(group => group.isAmide).flatMap(group => group.nSingle),
    ...hydrazides.map(group => group.nitrogen)
  ]);
  const amineGroups = [];
  for (const nitrogen of heavy)
    if (atoms[nitrogen].el === 'N' && (atoms[nitrogen].q || 0) === 0) {
      if (cyclicAtoms.has(nitrogen)) continue;
      const neighbors = adj[nitrogen].filter(e => atoms[e.i].el !== 'H');
      if (
        neighbors.length < 1 ||
        neighbors.length > 3 ||
        neighbors.some(e => atoms[e.i].el !== 'C' || e.o !== 1) ||
        amideNitrogens.has(nitrogen) ||
        nitriles.some(x => x.ns.includes(nitrogen))
      )
        continue;
      amineGroups.push({ nitrogen, roots: neighbors.map(e => e.i) });
    }
  return {
    carbonyls,
    nitriles,
    thiols,
    sulfurAcids,
    sulfurAmides,
    phosphonicAcids,
    imines,
    peroxols,
    hydrazides,
    hydroxyCarbons,
    cyclicAtoms,
    amineGroups
  };
}
/* ================= Stereodescriptors of a view (P-93) =================
   Substituent groups are described from (adj, atoms), but their CIP descriptors depend on the
   whole molecule. Each view has a descriptor source, by atom index:
     tetra(atom)    the R/S (r/s) descriptor of a marked atom; null when the atom is unmarked or not
                    stereogenic (equivalent ligands); undefined when it cannot be described
     double(a, b)   the E/Z descriptor of the double bond a=b, or null
   A fragment cut from a molecule (a unit of a multiplicative name) inherits the source of the
   molecule, so its groups keep the descriptors they have there. */
const STEREODESCRIPTORS = new WeakMap();
function ownStereodescriptors(cipGraph) {
  const context = () => cipGraphContext(cipGraph);
  return Object.freeze({
    tetra(atom) {
      if (!cipGraph.atoms[atom].stereo) return null;
      const kind = cipTetraDescriptor(context(), atom);
      return kind || (hasEquivalentTetrahedralLigands(cipGraph, atom) ? null : undefined);
    },
    double(a, b) {
      const bond = cipGraph.bonds.find(
        edge => edge.o === 2 && ((edge.a === a && edge.b === b) || (edge.a === b && edge.b === a))
      );
      return (bond && cipDoubleDescriptor(context(), bond)) || null;
    }
  });
}
/* The descriptor source of the view that owns `atoms`. Atoms that belong to no view (a structure
   built here) have no source: their marked atoms cannot be described. */
export function stereodescriptorsOf(atoms) {
  return (
    STEREODESCRIPTORS.get(atoms) ??
    Object.freeze({
      tetra: atom => (atoms[atom].stereo ? undefined : null),
      double: () => null
    })
  );
}
/* The descriptor source of a fragment of the view owning `atoms`; `original(index)` is the
   molecule index of a fragment atom. */
export function fragmentStereodescriptors(atoms, original) {
  const source = stereodescriptorsOf(atoms);
  return Object.freeze({
    tetra: atom => source.tetra(original(atom)),
    double: (a, b) => source.double(original(a), original(b))
  });
}
