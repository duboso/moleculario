import { implicitH } from '../chemistry.js';
import { nameStructureIUPACInternal } from './naming.js';
import { collectConnectedAtoms, collectSubstituentAtoms, createMoleculeView } from './perception.js';
import { IUPAC_MULTIPLIERS } from './lexicon.js';
import { acylGroupFromAcidName } from './prefixes.js';
import { citeNamePrefixes } from './render.js';
import { describeAlkyl } from './substituents.js';
import { createIUPACCoverageLedger } from './verification.js';
export function nameSimpleAcidAnhydride(input) {
  const atoms = input.atoms,
    index = new Map(atoms.map((atom, i) => [atom.id === undefined ? i : atom.id, i])),
    adj = atoms.map(() => []),
    edges = [];
  for (const bond of input.bonds) {
    const a = index.get(bond.a),
      b = index.get(bond.b);
    if (a === undefined || b === undefined) continue;
    adj[a].push({ i: b, o: bond.o });
    adj[b].push({ i: a, o: bond.o });
    edges.push({ a, c: b, o: bond.o });
  }
  const carbonyls = atoms
    .map((atom, i) =>
      atom.el === 'C' && adj[i].filter(edge => atoms[edge.i].el === 'O' && edge.o >= 1.75).length === 1
        ? i
        : -1
    )
    .filter(i => i >= 0);
  for (let oxygen = 0; oxygen < atoms.length; oxygen++)
    if (atoms[oxygen].el === 'O' && (atoms[oxygen].q || 0) === 0) {
      const neighbors = adj[oxygen].filter(edge => atoms[edge.i].el !== 'H');
      if (neighbors.length !== 2 || neighbors.some(edge => edge.o !== 1 || !carbonyls.includes(edge.i)))
        continue;
      const sides = neighbors.map(({ i: start }) => {
        const side = new Set([start]),
          todo = [start];
        for (let p = 0; p < todo.length; p++)
          for (const edge of adj[todo[p]])
            if (edge.i !== oxygen && atoms[edge.i].el !== 'H' && !side.has(edge.i)) {
              side.add(edge.i);
              todo.push(edge.i);
            }
        return side;
      });
      if ([...sides[0]].some(i => sides[1].has(i))) continue;
      const covered = new Set([...sides[0], ...sides[1], oxygen]);
      if (atoms.some((atom, i) => atom.el !== 'H' && !covered.has(i))) continue;
      const coverage = createIUPACCoverageLedger(atoms, edges, adj);
      if (!coverage.markGroup(sides[0]) || !coverage.markGroup(sides[1]) || !coverage.markAtom(oxygen))
        continue;
      if (neighbors.some(edge => !coverage.markBond(oxygen, edge.i)) || !coverage.complete()) continue;
      const acidNames = [];
      for (let k = 0; k < 2; k++) {
        const fragment = extractAcidFragment(input, index, sides[k], neighbors[k].i, oxygen);
        const acidName = fragment ? nameStructureIUPACInternal(fragment) : null;
        if (!acidName || !acidName.startsWith('ácido ')) {
          acidNames.length = 0;
          break;
        }
        acidNames.push(acidName.slice('ácido '.length));
      }
      if (acidNames.length !== 2) return null;
      acidNames.sort((a, b) => a.localeCompare(b, 'pt'));
      return 'anidrido ' + (acidNames[0] === acidNames[1] ? acidNames[0] : acidNames.join(' '));
    }
  return null;
}
/* The parent compound R-CO-XH of an ester, anhydride or acylamino side: the side's atoms,
   renumbered, with the linking atom (O or N) kept as the terminal heteroatom. Stereo references
   and bond directions follow the renumbering. */
export function extractAcidFragment(input, index, side, carbonyl, linkOxygen, linkElement = 'O') {
  const map = new Map(),
    fragment = { atoms: [], bonds: [] };
  for (const old of side) (map.set(old, fragment.atoms.length), fragment.atoms.push(null));
  const hydroxyl = fragment.atoms.length;
  map.set(linkOxygen, hydroxyl);
  const newId = ref => {
    if (ref === null) return null;
    const old = index.get(ref);
    return map.has(old) ? map.get(old) : undefined;
  };
  for (const old of side) {
    const atom = input.atoms[old];
    let stereo = null;
    if (atom.stereo) {
      const refs = atom.stereo.refs.map(newId);
      if (refs.some(ref => ref === undefined)) return null;
      stereo = { ...atom.stereo, refs };
    }
    fragment.atoms[map.get(old)] = { ...atom, id: map.get(old), stereo };
  }
  fragment.atoms.push({ el: linkElement, q: 0, id: hydroxyl, x: 0, y: 0, stereo: null });
  for (const bond of input.bonds) {
    const a = index.get(bond.a),
      b = index.get(bond.b);
    if (!side.has(a) || !side.has(b)) continue;
    fragment.bonds.push({
      a: map.get(a),
      b: map.get(b),
      o: bond.o,
      dir: bond.dir,
      dirFrom: bond.dirFrom === bond.a ? map.get(a) : bond.dirFrom === bond.b ? map.get(b) : undefined
    });
  }
  fragment.bonds.push({ a: map.get(carbonyl), b: hydroxyl, o: 1 });
  return fragment;
}
/* P-41: classes senior to esters that this module perceives: acids whose characteristic group
   keeps an OH on C, S or P (carboxylic, peroxy, sulfonic, sulfinic, phosphonic) and anhydrides. */
export function hasClassSeniorToEster(atoms, adj) {
  const heavyNeighbors = i => adj[i].filter(edge => atoms[edge.i].el !== 'H');
  for (let center = 0; center < atoms.length; center++) {
    if (!['C', 'S', 'P'].includes(atoms[center].el)) continue;
    const oxo = adj[center].some(edge => atoms[edge.i].el === 'O' && edge.o >= 1.75);
    if (!oxo) continue;
    for (const edge of adj[center]) {
      if (atoms[edge.i].el !== 'O' || edge.o !== 1 || (atoms[edge.i].q || 0) !== 0) continue;
      const others = heavyNeighbors(edge.i).filter(item => item.i !== center);
      if (!others.length) return true;
      if (others.length === 1 && atoms[others[0].i].el === 'O' && heavyNeighbors(others[0].i).length === 1)
        return true;
      if (
        others.length === 1 &&
        atoms[center].el === 'C' &&
        atoms[others[0].i].el === 'C' &&
        adj[others[0].i].some(item => atoms[item.i].el === 'O' && item.o >= 1.75)
      )
        return true;
    }
  }
  return false;
}
/* P-65.6.3.2.1: an ester is named by functional class nomenclature, the anion name of the acid
   (ácido X-ico → X-ato) followed by "de" and the organyl group name. */
export function nameSimpleEster(input) {
  const view = createMoleculeView(input);
  if (!view) return null;
  const { atoms, idx: index, adj, edges } = view;
  if (hasClassSeniorToEster(atoms, adj)) return null;
  const links = [];
  for (let carbonyl = 0; carbonyl < atoms.length; carbonyl++) {
    if (atoms[carbonyl].el !== 'C' || !adj[carbonyl].some(edge => atoms[edge.i].el === 'O' && edge.o >= 1.75))
      continue;
    for (const edge of adj[carbonyl]) {
      if (atoms[edge.i].el !== 'O' || edge.o !== 1 || (atoms[edge.i].q || 0) !== 0) continue;
      const organyl = adj[edge.i].find(item => item.i !== carbonyl && atoms[item.i].el !== 'H');
      if (organyl && atoms[organyl.i].el === 'C' && organyl.o === 1)
        links.push({ carbonyl, oxygen: edge.i, organylRoot: organyl.i });
    }
  }
  if (links.length !== 1) return null;
  const { carbonyl, oxygen, organylRoot } = links[0];
  const acidSide = new Set(collectConnectedAtoms(carbonyl, new Set([oxygen]), adj, atoms)),
    organylSide = new Set(collectConnectedAtoms(organylRoot, new Set([oxygen]), adj, atoms));
  if ([...acidSide].some(i => organylSide.has(i))) return null;
  const organylName = describeAlkyl(organylRoot, new Set([oxygen]), adj, atoms);
  if (!organylName) return null;
  const coverage = createIUPACCoverageLedger(atoms, edges, adj);
  if (
    !coverage.markGroup(acidSide) ||
    !coverage.markGroup(organylSide) ||
    !coverage.markAtom(oxygen) ||
    !coverage.markBond(carbonyl, oxygen) ||
    !coverage.markBond(oxygen, organylRoot) ||
    !coverage.complete()
  )
    return null;
  const fragment = extractAcidFragment(input, index, acidSide, carbonyl, oxygen);
  if (!fragment) return null;
  const acidName = nameStructureIUPACInternal(fragment);
  if (!acidName || !acidName.startsWith('ácido ') || !acidName.endsWith('ico')) return null;
  return acidName.slice('ácido '.length, -'ico'.length) + 'ato de ' + organylName.text + 'a';
}
/* Conservative P-66.1.2 subset: neutral secondary imides with two linear, saturated alkanoyl groups. */
export function nameSimpleAcyclicImide(input) {
  const atoms = input.atoms || [],
    index = new Map(atoms.map((atom, i) => [atom.id === undefined ? i : atom.id, i])),
    adj = atoms.map(() => []),
    heavy = atoms.map((atom, i) => (atom.el === 'H' ? -1 : i)).filter(i => i >= 0);
  if (heavy.some(i => atoms[i].stereo) || (input.bonds || []).some(bond => bond.dir)) return null;
  for (const bond of input.bonds || []) {
    const a = index.get(bond.a),
      b = index.get(bond.b);
    if (a === undefined || b === undefined) return null;
    adj[a].push({ i: b, o: bond.o });
    adj[b].push({ i: a, o: bond.o });
  }
  const nitrogens = heavy.filter(atom => atoms[atom].el === 'N' && (atoms[atom].q || 0) === 0);
  if (nitrogens.length !== 1) return null;
  const nitrogen = nitrogens[0],
    neighbors = adj[nitrogen].filter(edge => atoms[edge.i].el !== 'H');
  if (neighbors.length !== 2 || neighbors.some(edge => edge.o !== 1 || atoms[edge.i].el !== 'C')) return null;
  const carbonyls = neighbors.map(edge => edge.i);
  if (
    carbonyls.some(
      carbon => adj[carbon].filter(edge => atoms[edge.i].el === 'O' && edge.o >= 1.75).length !== 1
    )
  )
    return null;
  const sides = carbonyls.map(start => {
    const side = new Set([start]),
      todo = [start];
    for (let cursor = 0; cursor < todo.length; cursor++)
      for (const edge of adj[todo[cursor]]) {
        if (edge.i === nitrogen || atoms[edge.i].el === 'H' || side.has(edge.i)) continue;
        side.add(edge.i);
        todo.push(edge.i);
      }
    return side;
  });
  if ([...sides[0]].some(atom => sides[1].has(atom))) return null;
  const covered = new Set([...sides[0], ...sides[1], nitrogen]);
  if (heavy.some(atom => !covered.has(atom))) return null;
  const describeSide = (side, carbonyl, addition) => {
    const carbons = [...side].filter(atom => atoms[atom].el === 'C'),
      oxygens = [...side].filter(atom => atoms[atom].el === 'O');
    if (!carbons.includes(carbonyl) || oxygens.length !== 1 || side.size !== carbons.length + 1) return null;
    const oxo = adj[carbonyl].filter(edge => side.has(edge.i) && atoms[edge.i].el === 'O' && edge.o >= 1.75);
    if (oxo.length !== 1 || oxo[0].i !== oxygens[0]) return null;
    const carbonAdj = new Map(carbons.map(atom => [atom, []]));
    let carbonEdges = 0;
    for (const atom of carbons)
      for (const edge of adj[atom])
        if (side.has(edge.i) && atoms[edge.i].el === 'C') {
          if (edge.o !== 1) return null;
          carbonAdj.get(atom).push(edge.i);
          carbonEdges++;
        }
    if (
      carbonEdges !== 2 * (carbons.length - 1) ||
      [...carbonAdj.values()].some(list => list.length > 2) ||
      carbonAdj.get(carbonyl).length !== (carbons.length > 1 ? 1 : 0)
    )
      return null;
    const graph = { atoms: [], bonds: [] },
      map = new Map();
    for (const atom of side) {
      map.set(atom, graph.atoms.length);
      graph.atoms.push({ ...atoms[atom], id: graph.atoms.length, stereo: null });
    }
    for (const atom of side)
      for (const edge of adj[atom])
        if (side.has(edge.i) && atom < edge.i)
          graph.bonds.push({ a: map.get(atom), b: map.get(edge.i), o: edge.o });
    const added = graph.atoms.length;
    graph.atoms.push({ el: addition === 'amide' ? 'N' : 'O', q: 0, id: added, x: 0, y: 0 });
    graph.bonds.push({ a: map.get(carbonyl), b: added, o: 1 });
    const name = nameStructureIUPACInternal(graph);
    if (!name) return null;
    if (addition === 'amide') return name.endsWith('amida') ? { name, carbons: carbons.length } : null;
    if (!name.startsWith('ácido ')) return null;
    const acidBody = name.slice('ácido '.length);
    if (!acidBody.endsWith('oico')) return null;
    return { name: acidBody.slice(0, -4) + 'oil', carbons: carbons.length };
  };
  const sidesNamed = sides.map((side, index) => ({ side, carbonyl: carbonyls[index] }));
  const names = sidesNamed.map(({ side, carbonyl }) => ({
    acid: describeSide(side, carbonyl, 'acid'),
    amide: describeSide(side, carbonyl, 'amide')
  }));
  if (names.some(entry => !entry.acid || !entry.amide)) return null;
  let parent = 0,
    acyl = 1;
  if (names[1].amide.carbons > names[0].amide.carbons) {
    parent = 1;
    acyl = 0;
  } else if (names[0].amide.carbons === names[1].amide.carbons) {
    if (names[0].amide.name !== names[1].amide.name || names[0].acid.name !== names[1].acid.name) return null;
    parent = 0;
    acyl = 1;
  }
  return 'N-' + names[acyl].acid.name + names[parent].amide.name;
}
export function nameSimpleRetainedHydrazide(input) {
  const atoms = input.atoms || [],
    bonds = input.bonds || [],
    index = new Map(atoms.map((atom, i) => [atom.id === undefined ? i : atom.id, i])),
    heavy = atoms.map((atom, i) => (atom.el === 'H' ? -1 : i)).filter(i => i >= 0);
  if (
    heavy.length < 4 ||
    heavy.some(
      i =>
        !['C', 'O', 'N'].includes(atoms[i].el) ||
        (atoms[i].q || 0) !== 0 ||
        atoms[i].stereo ||
        atoms[i]._valenceWarning
    )
  )
    return null;
  if (
    heavy.filter(i => atoms[i].el === 'O').length !== 1 ||
    heavy.filter(i => atoms[i].el === 'N').length !== 2
  )
    return null;
  const adj = atoms.map(() => []);
  for (const bond of bonds) {
    const a = index.has(bond.a) ? index.get(bond.a) : bond.a,
      b = index.has(bond.b) ? index.get(bond.b) : bond.b;
    if (
      !Number.isInteger(a) ||
      !Number.isInteger(b) ||
      a < 0 ||
      b < 0 ||
      a >= atoms.length ||
      b >= atoms.length
    )
      return null;
    adj[a].push({ i: b, o: bond.o });
    adj[b].push({ i: a, o: bond.o });
  }
  const hydrogenCount = atom =>
    adj[atom].filter(edge => atoms[edge.i].el === 'H').length +
    implicitH(
      atoms[atom].el,
      atoms[atom].q || 0,
      adj[atom].reduce((sum, edge) => sum + edge.o, 0)
    );
  for (const carbonyl of heavy.filter(i => atoms[i].el === 'C')) {
    const neighbors = adj[carbonyl].filter(edge => atoms[edge.i].el !== 'H'),
      oxo = neighbors.filter(edge => atoms[edge.i].el === 'O' && edge.o === 2),
      nitrogenEdge = neighbors.find(edge => atoms[edge.i].el === 'N' && edge.o === 1);
    if (neighbors.length !== 2 || oxo.length !== 1 || !nitrogenEdge || hydrogenCount(carbonyl) !== 1)
      continue;
    const nitrogen = nitrogenEdge.i,
      nitrogenNeighbors = adj[nitrogen].filter(edge => atoms[edge.i].el !== 'H'),
      terminalEdge = nitrogenNeighbors.find(edge => atoms[edge.i].el === 'N' && edge.o === 1);
    const terminalNitrogen = terminalEdge?.i,
      terminalNeighbors =
        terminalNitrogen === undefined ? [] : adj[terminalNitrogen].filter(edge => atoms[edge.i].el !== 'H');
    const proximalNSubRoots = nitrogenNeighbors
      .filter(
        edge => edge.i !== carbonyl && edge.i !== terminalNitrogen && atoms[edge.i].el === 'C' && edge.o === 1
      )
      .map(edge => edge.i);
    const terminalNSubRoots = terminalNeighbors
      .filter(edge => edge.i !== nitrogen && atoms[edge.i].el === 'C' && edge.o === 1)
      .map(edge => edge.i);
    if (
      !terminalEdge ||
      proximalNSubRoots.length > 1 ||
      nitrogenNeighbors.length !== 2 + proximalNSubRoots.length ||
      !nitrogenNeighbors.some(edge => edge.i === carbonyl && edge.o === 1) ||
      !nitrogenNeighbors.some(edge => edge.i === terminalNitrogen && edge.o === 1) ||
      nitrogenNeighbors.some(
        edge => edge.i !== carbonyl && edge.i !== terminalNitrogen && !proximalNSubRoots.includes(edge.i)
      ) ||
      hydrogenCount(nitrogen) !== 1 - proximalNSubRoots.length ||
      terminalNSubRoots.length > 2 ||
      terminalNeighbors.length !== 1 + terminalNSubRoots.length ||
      !terminalNeighbors.some(edge => edge.i === nitrogen && edge.o === 1) ||
      terminalNeighbors.some(edge => edge.i !== nitrogen && !terminalNSubRoots.includes(edge.i)) ||
      hydrogenCount(terminalNitrogen) !== 2 - terminalNSubRoots.length
    )
      continue;
    const nSubstituents = [],
      nPrimeSubstituents = [],
      represented = new Set([carbonyl, oxo[0].i, nitrogen, terminalNitrogen]);
    let valid = true;
    for (const [root, blocked, names] of [
      ...proximalNSubRoots.map(root => [root, new Set([nitrogen]), nSubstituents]),
      ...terminalNSubRoots.map(root => [root, new Set([terminalNitrogen]), nPrimeSubstituents])
    ]) {
      const name = describeAlkyl(root, blocked, adj, atoms),
        group = collectSubstituentAtoms(root, blocked, adj, atoms);
      if (!name || !group.length) {
        valid = false;
        break;
      }
      names.push(name);
      for (const atom of group) represented.add(atom);
    }
    if (!valid || represented.size !== heavy.length) continue;
    const prefix = citeNamePrefixes(new Map(), nSubstituents, nPrimeSubstituents, false);
    if (prefix === null) continue;
    return prefix + 'formohidrazida';
  }
  return null;
}
/* P-65.5.1: an acyl halide is named by functional class nomenclature, the halide name followed by
   "de" and the acyl group of its acid (cloreto de acetila, cloreto de benzoíla, cloreto de
   3-cloropropanoíla, dicloreto de butanodioíla). The acid is the structure with each halogen
   replaced by OH, named by the general rules; the halides must be alike and account for every
   acid group of that name (otherwise a more senior acid group remains, and the name is not
   given here). */
const ACYL_HALIDE_NAMES = Object.freeze({ F: 'fluoreto', Cl: 'cloreto', Br: 'brometo', I: 'iodeto' });
export function nameAcylHalide(input) {
  const view = createMoleculeView(input);
  if (!view) return null;
  const { atoms, adj } = view;
  const groups = [];
  for (let carbon = 0; carbon < atoms.length; carbon++) {
    if (atoms[carbon].el !== 'C' || !adj[carbon].some(edge => atoms[edge.i].el === 'O' && edge.o === 2))
      continue;
    for (const edge of adj[carbon])
      if (ACYL_HALIDE_NAMES[atoms[edge.i].el] && edge.o === 1 && adj[edge.i].length === 1 && !atoms[edge.i].q)
        groups.push({ carbon, halogen: edge.i });
  }
  if (!groups.length || new Set(groups.map(group => atoms[group.halogen].el)).size !== 1) return null;
  // The view keeps the atom order of the input, so a halogen's index is its index in the input.
  const halogens = new Set(groups.map(group => group.halogen)),
    acid = {
      atoms: input.atoms.map((atom, i) => (halogens.has(i) ? { ...atom, el: 'O', q: 0 } : atom)),
      bonds: input.bonds
    };
  const acyl = acylGroupFromAcidName(nameStructureIUPACInternal(acid));
  if (!acyl || acyl.count !== groups.length) return null;
  const halide = ACYL_HALIDE_NAMES[atoms[groups[0].halogen].el];
  return (groups.length > 1 ? IUPAC_MULTIPLIERS[groups.length] : '') + halide + ' de ' + acyl.name + 'a';
}
