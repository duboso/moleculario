import { implicitH } from '../chemistry.js';
import { NomenclatureError, rethrowUnlessRefusal } from './errors.js';
/* Digrafo CIP com duplicatas de ligações múltiplas/fechamentos de ciclo e comparação por regras de sequência. */
const CIP_ATOMIC_NUMBER = {
  H: 1,
  Li: 3,
  B: 5,
  C: 6,
  N: 7,
  O: 8,
  F: 9,
  Na: 11,
  Mg: 12,
  Si: 14,
  P: 15,
  S: 16,
  Cl: 17,
  K: 19,
  Ca: 20,
  Fe: 26,
  Cu: 29,
  Zn: 30,
  Se: 34,
  Br: 35,
  I: 53
};
const CIP_STANDARD_MASS = {
  H: 1,
  Li: 7,
  B: 11,
  C: 12,
  N: 14,
  O: 16,
  F: 19,
  Na: 23,
  Mg: 24,
  Si: 28,
  P: 31,
  S: 32,
  Cl: 35,
  K: 39,
  Ca: 40,
  Fe: 56,
  Cu: 63,
  Zn: 64,
  Se: 80,
  Br: 79,
  I: 127
};
const CIP_DOUBLE_SEQUENCE_RANK = { Z: 3, E: 2 };
const CIP_MAX_GRAPH_NODES = 16000,
  CIP_GRAPH_CONTEXTS = new WeakMap();
const CIP_TREE_COMPARISONS = new WeakMap();
export function cipGraphContext(g) {
  let context = CIP_GRAPH_CONTEXTS.get(g);
  if (context) return context;
  const adj = g.atoms.map(() => []);
  for (const b of g.bonds) {
    adj[b.a].push({ i: b.b, o: b.o, bond: b });
    adj[b.b].push({ i: b.a, o: b.o, bond: b });
  }
  context = {
    g,
    adj,
    ligands: new Map(),
    stereoDescriptors: new Map(),
    doubleDescriptors: new Map(),
    resolvingDoubleBonds: new Set(),
    resolvingTetraCenters: new Set(),
    unresolvedComparisons: 0,
    ligandComparisons: new WeakMap(),
    idToIndex: new Map(g.atoms.map((a, i) => [a.id === undefined ? i : a.id, i]))
  };
  CIP_GRAPH_CONTEXTS.set(g, context);
  return context;
}
function clearCipPriorityCaches(g) {
  const context = CIP_GRAPH_CONTEXTS.get(g);
  if (!context) return;
  context.ligands.clear();
  context.stereoDescriptors.clear();
  context.doubleDescriptors.clear();
  context.ligandComparisons = new WeakMap();
  context.unresolvedComparisons = 0;
}
function cipMultiplicity(order) {
  return order === 1.5 ? 2 : Math.max(1, Math.round(order));
}
function cipHydrogenCount(atom, bondSum) {
  if (Number.isInteger(atom.hx)) return atom.hx;
  if (Number.isInteger(atom.hExplicit)) return atom.hExplicit;
  return implicitH(atom.el, atom.q || 0, bondSum);
}
function cipNode(context, atomIndex, depth, duplicate = false) {
  const atom = atomIndex === null ? null : context.g.atoms[atomIndex],
    el = atom ? atom.el : 'H',
    z = CIP_ATOMIC_NUMBER[el];
  if (!z)
    throw new NomenclatureError(
      'O elemento ' + el + ' ainda não é suportado nas prioridades estereoquímicas.'
    );
  const mass =
    atom && Number.isInteger(atom.isotope) && atom.isotope > 0 ? atom.isotope : CIP_STANDARD_MASS[el] || 0;
  return {
    z,
    mass,
    duplicateDepth: duplicate ? depth : null,
    atom: atomIndex,
    children: [],
    doubleBonds: []
  };
}
function compareCipTrees(a, b) {
  if (a === b) return 0;
  const cached = CIP_TREE_COMPARISONS.get(a)?.get(b);
  if (cached !== undefined) return cached;
  let left = [a],
    right = [b];
  const layers = [];
  let result = 0;
  while (left.length || right.length) {
    const width = Math.max(left.length, right.length);
    for (let i = 0; i < width; i++) {
      const d = (left[i]?.z || 0) - (right[i]?.z || 0);
      if (d) {
        result = d;
        break;
      }
    }
    if (result) break;
    layers.push([left, right]);
    const nextLeft = [],
      nextRight = [];
    for (const node of left) nextLeft.push(...node.children);
    for (const node of right) nextRight.push(...node.children);
    left = nextLeft;
    right = nextRight;
  }
  if (!result)
    for (const [l, r] of layers) {
      for (let i = 0; i < Math.min(l.length, r.length); i++)
        if (l[i].duplicateDepth !== null && r[i].duplicateDepth !== null) {
          const d = r[i].duplicateDepth - l[i].duplicateDepth;
          if (d) {
            result = d;
            break;
          }
        }
      if (result) break;
    }
  if (!result)
    for (const [l, r] of layers) {
      for (let i = 0; i < Math.min(l.length, r.length); i++) {
        const d = l[i].mass - r[i].mass;
        if (d) {
          result = d;
          break;
        }
      }
      if (result) break;
    }
  if (!CIP_TREE_COMPARISONS.has(a)) CIP_TREE_COMPARISONS.set(a, new WeakMap());
  if (!CIP_TREE_COMPARISONS.has(b)) CIP_TREE_COMPARISONS.set(b, new WeakMap());
  CIP_TREE_COMPARISONS.get(a).set(b, result);
  CIP_TREE_COMPARISONS.get(b).set(a, -result);
  return result;
}
export function cipTetraDescriptor(context, atomIndex) {
  if (context.stereoDescriptors.has(atomIndex)) return context.stereoDescriptors.get(atomIndex);
  if (context.resolvingTetraCenters.has(atomIndex)) {
    context.unresolvedComparisons++;
    return null;
  }
  const atom = context.g.atoms[atomIndex];
  if (!atom.stereo) return null;
  const unresolvedAtStart = context.unresolvedComparisons;
  context.resolvingTetraCenters.add(atomIndex);
  try {
    const ranked = namedLigands(context.g, atomIndex, null, true);
    if (
      ranked.length !== 4 ||
      ranked.some((item, i) => i && compareCipLigandTrees(context, item.tree, ranked[i - 1].tree) === 0)
    )
      return null;
    const refs = atom.stereo.refs.map(ref => (ref === null ? null : context.idToIndex.get(ref)));
    if (refs.some(ref => ref === undefined)) return null;
    const permutation = refs.map(ref => ranked.findIndex(item => item.ref === ref));
    if (permutation.some(rank => rank < 0) || new Set(permutation).size !== 4) return null;
    let inversions = 0;
    for (let i = 0; i < permutation.length; i++)
      for (let j = i + 1; j < permutation.length; j++) if (permutation[i] > permutation[j]) inversions++;
    const parity = atom.stereo.parity * (inversions % 2 ? -1 : 1);
    let descriptor = parity > 0 ? 'S' : 'R';
    for (let i = 0; i < ranked.length; i++)
      for (let j = i + 1; j < ranked.length; j++) {
        if (
          compareCipTrees(ranked[i].tree, ranked[j].tree) === 0 &&
          compareCipLigandTrees(context, ranked[i].tree, ranked[j].tree) !== 0 &&
          cipLigandsEnantiomorphic(context, ranked[i].tree, ranked[j].tree)
        )
          descriptor = descriptor === 'R' ? 'r' : 's';
      }
    if (context.unresolvedComparisons !== unresolvedAtStart) return null;
    context.stereoDescriptors.set(atomIndex, descriptor);
    return descriptor;
  } finally {
    context.resolvingTetraCenters.delete(atomIndex);
  }
}
export function hasEquivalentTetrahedralLigands(g, atomIndex) {
  const context = cipGraphContext(g),
    unresolvedAtStart = context.unresolvedComparisons,
    ranked = namedLigands(g, atomIndex, null, true);
  if (ranked.length !== 4) return false;
  let equivalent = false;
  for (let i = 1; i < ranked.length; i++)
    if (compareCipLigandTrees(context, ranked[i - 1].tree, ranked[i].tree) === 0) equivalent = true;
  return equivalent && context.unresolvedComparisons === unresolvedAtStart;
}
export function normalizeNonStereogenicTetrahedralMarks(g) {
  let removed = false,
    changed = true;
  while (changed) {
    changed = false;
    for (let i = 0; i < g.atoms.length; i++)
      if (g.atoms[i].stereo) {
        let descriptor = null;
        try {
          descriptor = cipTetraDescriptor(cipGraphContext(g), i);
        } catch (error) {
          rethrowUnlessRefusal(error);
          continue;
        }
        let nonStereogenic = false;
        try {
          nonStereogenic = hasEquivalentTetrahedralLigands(g, i);
        } catch (error) {
          rethrowUnlessRefusal(error);
          continue;
        }
        if (descriptor || !nonStereogenic) continue;
        g.atoms[i].stereo = null;
        clearCipPriorityCaches(g);
        changed = true;
        removed = true;
        break;
      }
  }
  return removed;
}
function cipLigandsEnantiomorphic(context, a, b) {
  if (compareCipTrees(a, b) !== 0) return false;
  let left = [a],
    right = [b],
    different = 0;
  while (left.length || right.length) {
    const width = Math.max(left.length, right.length);
    for (let i = 0; i < width; i++) {
      const l = left[i],
        r = right[i];
      if (!l || !r) continue;
      if (l.duplicateDepth !== null || r.duplicateDepth !== null) continue;
      const leftBonds = l.doubleBonds || [],
        rightBonds = r.doubleBonds || [];
      for (let j = 0; j < Math.max(leftBonds.length, rightBonds.length); j++) {
        const ld = leftBonds[j] ? cipDoubleDescriptor(context, leftBonds[j]) : null,
          rd = rightBonds[j] ? cipDoubleDescriptor(context, rightBonds[j]) : null;
        if (ld !== rd) return false;
      }
      const ld = l.atom === null ? null : cipTetraDescriptor(context, l.atom),
        rd = r.atom === null ? null : cipTetraDescriptor(context, r.atom);
      if (ld || rd) {
        if (!['R', 'S'].includes(ld) || !['R', 'S'].includes(rd) || ld === rd) return false;
        different++;
      }
    }
    const nextLeft = [],
      nextRight = [];
    for (const node of left) nextLeft.push(...node.children);
    for (const node of right) nextRight.push(...node.children);
    left = nextLeft;
    right = nextRight;
  }
  return different > 0;
}
export function cipDoubleDescriptor(context, bond) {
  if (context.doubleDescriptors.has(bond)) return context.doubleDescriptors.get(bond);
  if (context.resolvingDoubleBonds.has(bond)) {
    context.unresolvedComparisons++;
    return null;
  }
  // The configuration is given by a directional single bond (/ or \\) at each end; without one
  // there is no descriptor, and the digraphs need not be built.
  const marked = center =>
    context.adj[center].some(edge => edge.bond !== bond && edge.bond.dir && edge.o === 1);
  if (!marked(bond.a) || !marked(bond.b)) return null;
  const unresolvedAtStart = context.unresolvedComparisons;
  context.resolvingDoubleBonds.add(bond);
  let descriptor = null;
  try {
    const high = namedDoublePriorities(context.g, bond, true);
    if (high) {
      const left = Math.min(bond.a, bond.b),
        right = Math.max(bond.a, bond.b);
      const highSide = item => {
        const opposite = item.center === bond.a ? bond.b : bond.a;
        const marked = context.adj[item.center].find(edge => edge.i !== opposite && edge.bond.dir);
        if (!marked) return null;
        const bond0 = marked.bond,
          fromCenter = bond0.a === item.center;
        const followsPath = item.center === left ? !fromCenter : fromCenter;
        const scalar =
          (bond0.dir === '/' ? 1 : -1) * (bond0.dirFrom === bond0.a ? 1 : -1) * (followsPath ? 1 : -1);
        return marked.i === item.ref ? scalar : -scalar;
      };
      const leftItem = high.find(item => item.center === left),
        rightItem = high.find(item => item.center === right);
      if (leftItem && rightItem) {
        const a = highSide(leftItem),
          b = highSide(rightItem);
        if (a !== null && b !== null) descriptor = a * b > 0 ? 'E' : 'Z';
      }
    }
  } finally {
    context.resolvingDoubleBonds.delete(bond);
  }
  if (context.unresolvedComparisons === unresolvedAtStart) context.doubleDescriptors.set(bond, descriptor);
  else descriptor = null;
  return descriptor;
}
function compareCipStereoTrees(context, a, b) {
  let left = [a],
    right = [b];
  const stereocenters = [];
  while (left.length || right.length) {
    const width = Math.max(left.length, right.length);
    for (let i = 0; i < width; i++) {
      const l = left[i],
        r = right[i];
      if (!l || !r) continue;
      const leftBonds = l.doubleBonds || [],
        rightBonds = r.doubleBonds || [];
      for (let j = 0; j < Math.max(leftBonds.length, rightBonds.length); j++) {
        const ld = leftBonds[j] ? cipDoubleDescriptor(context, leftBonds[j]) : null,
          rd = rightBonds[j] ? cipDoubleDescriptor(context, rightBonds[j]) : null;
        const d = (CIP_DOUBLE_SEQUENCE_RANK[ld] || 1) - (CIP_DOUBLE_SEQUENCE_RANK[rd] || 1);
        if (d) return d;
      }
      if (l.duplicateDepth !== null || r.duplicateDepth !== null) continue;
      const ld = l.atom === null ? null : cipTetraDescriptor(context, l.atom),
        rd = r.atom === null ? null : cipTetraDescriptor(context, r.atom);
      const leftMarked = l.atom !== null && context.g.atoms[l.atom]?.stereo,
        rightMarked = r.atom !== null && context.g.atoms[r.atom]?.stereo;
      if ((leftMarked && !ld) || (rightMarked && !rd)) return 0;
      const leftType = ld ? (ld === 'R' || ld === 'S' ? 2 : 1) : 0,
        rightType = rd ? (rd === 'R' || rd === 'S' ? 2 : 1) : 0;
      if (leftType !== rightType) return leftType - rightType;
      if (ld && rd) stereocenters.push([ld, rd]);
    }
    const nextLeft = [],
      nextRight = [];
    for (const node of left) nextLeft.push(...node.children);
    for (const node of right) nextRight.push(...node.children);
    left = nextLeft;
    right = nextRight;
  }
  for (let i = 0; i < stereocenters.length; i++)
    for (let j = i + 1; j < stereocenters.length; j++) {
      const likeLeft = stereocenters[i][0] === stereocenters[j][0],
        likeRight = stereocenters[i][1] === stereocenters[j][1];
      if (likeLeft !== likeRight) return likeLeft ? 1 : -1;
    }
  for (const [l, r] of stereocenters)
    if ((l === 'r' || l === 's') && (r === 'r' || r === 's') && l !== r) return l === 'r' ? 1 : -1;
  for (const [l, r] of stereocenters) if (l !== r) return l === 'R' ? 1 : -1;
  return 0;
}
function compareCipLigandTrees(context, a, b) {
  if (a === b) return 0;
  const cacheable = context.resolvingDoubleBonds.size === 0 && context.resolvingTetraCenters.size === 0,
    cached = cacheable ? context.ligandComparisons.get(a)?.get(b) : undefined;
  if (cached !== undefined) return cached;
  const unresolvedAtStart = context.unresolvedComparisons;
  const constitutional = compareCipTrees(a, b);
  const stereo = constitutional ? 0 : compareCipStereoTrees(context, a, b);
  const result = context.unresolvedComparisons === unresolvedAtStart ? constitutional || stereo : 0;
  if (cacheable && context.unresolvedComparisons === unresolvedAtStart) {
    if (!context.ligandComparisons.has(a)) context.ligandComparisons.set(a, new WeakMap());
    if (!context.ligandComparisons.has(b)) context.ligandComparisons.set(b, new WeakMap());
    context.ligandComparisons.get(a).set(b, result);
    context.ligandComparisons.get(b).set(a, -result);
  }
  return result;
}
function cipPathFind(path, atomIndex) {
  for (let p = path; p; p = p.parent) if (p.atom === atomIndex) return p;
  return null;
}
function namedCipTree(context, root, center, budget, includeStereo = true) {
  const startPath = { atom: center, depth: 0, parent: null },
    rootPath = { atom: root, depth: 1, parent: startPath };
  const tree = cipNode(context, root, 1),
    nodes = [tree],
    queue = [{ node: tree, path: rootPath, previous: center }];
  const seenDoubleBonds = new Set();
  const addNode = (parent, atomIndex, depth, duplicate = false) => {
    if (--budget.left < 0)
      throw new NomenclatureError('A estrutura é complexa demais para ordenar prioridades estereoquímicas.');
    const child = cipNode(context, atomIndex, depth, duplicate);
    parent.children.push(child);
    nodes.push(child);
    return child;
  };
  if (--budget.left < 0)
    throw new NomenclatureError('A estrutura é complexa demais para ordenar prioridades estereoquímicas.');
  for (let p = 0; p < queue.length; p++) {
    const { node, path, previous } = queue[p];
    let bondSum = 0;
    for (const edge of context.adj[node.atom]) bondSum += edge.o;
    for (const edge of context.adj[node.atom]) {
      const other = edge.i,
        copies = cipMultiplicity(edge.o);
      if (edge.o === 2 && !seenDoubleBonds.has(edge.bond)) {
        node.doubleBonds.push(edge.bond);
        seenDoubleBonds.add(edge.bond);
      }
      if (other === previous) {
        for (let k = 1; k < copies; k++) addNode(node, other, path.parent.depth, true);
        continue;
      }
      const earlier = cipPathFind(path, other);
      if (earlier) addNode(node, other, earlier.depth, true);
      else {
        const child = addNode(node, other, path.depth + 1);
        queue.push({
          node: child,
          path: { atom: other, depth: path.depth + 1, parent: path },
          previous: node.atom
        });
      }
      for (let k = 1; k < copies; k++) addNode(node, other, earlier ? earlier.depth : path.depth + 1, true);
    }
    const atom = context.g.atoms[node.atom],
      h = cipHydrogenCount(atom, bondSum);
    for (let k = 0; k < h; k++) addNode(node, null, path.depth + 1);
  }
  const cmp = includeStereo ? (a, b) => compareCipLigandTrees(context, a, b) : compareCipTrees;
  for (let i = nodes.length - 1; i >= 0; i--) nodes[i].children.sort((a, b) => -cmp(a, b));
  return tree;
}
function namedLigands(g, center, blocked = null, includeStereo = true) {
  const context = cipGraphContext(g),
    cacheKey =
      center + ':' + (blocked === null ? '' : blocked) + ':' + (includeStereo ? 'stereo' : 'constitution');
  const cacheable =
    !includeStereo || (context.resolvingDoubleBonds.size === 0 && context.resolvingTetraCenters.size === 0);
  if (cacheable && context.ligands.has(cacheKey)) return context.ligands.get(cacheKey);
  const unresolvedAtStart = context.unresolvedComparisons;
  const atom = g.atoms[center],
    refs = [];
  let bondSum = 0;
  for (const edge of context.adj[center]) {
    bondSum += edge.o;
    if (edge.i !== blocked) refs.push(edge.i);
  }
  const h = cipHydrogenCount(atom, bondSum);
  for (let k = 0; k < h; k++) refs.push(null);
  const budget = { left: CIP_MAX_GRAPH_NODES };
  const ranked = refs.map(ref => ({
    ref,
    tree: ref === null ? cipNode(context, null, 1) : namedCipTree(context, ref, center, budget, includeStereo)
  }));
  const cmp = includeStereo ? (a, b) => compareCipLigandTrees(context, a, b) : compareCipTrees;
  ranked.sort((a, b) => -cmp(a.tree, b.tree));
  if (cacheable && context.unresolvedComparisons === unresolvedAtStart) context.ligands.set(cacheKey, ranked);
  return ranked;
}
function namedTetraPriorities(g, center) {
  const context = cipGraphContext(g),
    ranked = namedLigands(g, center)
      .slice()
      .sort((a, b) => -compareCipLigandTrees(context, a.tree, b.tree));
  if (
    ranked.length !== 4 ||
    ranked.some((x, i) => i && compareCipLigandTrees(context, x.tree, ranked[i - 1].tree) === 0)
  )
    return null;
  return ranked;
}
function namedDoublePriorities(g, bond, includeStereo = true) {
  if (bond.o !== 2) return null;
  const context = cipGraphContext(g);
  // Each end needs two ligands besides the other end (C=O has no E/Z): checked before the
  // digraphs are built.
  const ligandCount = center => {
    let bondSum = 0,
      others = 0;
    for (const edge of context.adj[center]) {
      bondSum += edge.o;
      if (edge.bond !== bond) others++;
    }
    return others + cipHydrogenCount(g.atoms[center], bondSum);
  };
  // P-92.1.4: a neutral nitrogen with one ligand besides the other end (N=N, C=N–R) has a lone
  // pair as its second ligand, a phantom atom of the lowest priority.
  const lonePair = center => g.atoms[center].el === 'N' && !g.atoms[center].q && ligandCount(center) === 1;
  if ([bond.a, bond.b].some(center => ligandCount(center) !== 2 && !lonePair(center))) return null;
  const ranked = [];
  for (const center of [bond.a, bond.b]) {
    const other = center === bond.a ? bond.b : bond.a,
      ligands = namedLigands(g, center, other, includeStereo);
    const cmp = includeStereo ? (a, b) => compareCipLigandTrees(context, a, b) : compareCipTrees;
    if (
      lonePair(center)
        ? ligands.length !== 1
        : ligands.length !== 2 || cmp(ligands[0].tree, ligands[1].tree) === 0
    )
      return null;
    if (ligands[0].ref === null) return null;
    const substituentBond = g.bonds.find(
      b => (b.a === center && b.b === ligands[0].ref) || (b.b === center && b.a === ligands[0].ref)
    );
    if (!substituentBond || substituentBond.o !== 1) return null;
    // The ligand of higher priority, which the directional bonds are compared with.
    ranked.push({ center, bond: substituentBond, ref: ligands[0].ref });
  }
  return ranked;
}
/* Applies the stereodescriptors of a name to the structure it built: `descriptors` are those of the
   parent, by locant ({loc, kind}; a lone one may omit its locant), `located` those already tied to
   atoms, such as the descriptors inside substituent prefixes (P-93.5): {kind, center} for R/S,
   {kind, bond: [a, b]} for E/Z. The configuration is set by every descriptor together, since
   E/Z marks on shared single bonds constrain each other. */
export function applyIUPACStereo(g, descriptors, n, cyclic, located = []) {
  if (!descriptors.length && !located.length) return g;
  const fromParent = descriptors.map(d => {
    if (Number.isInteger(d.loc)) return d;
    const candidates = [];
    if (['R', 'S', 'r', 's'].includes(d.kind)) {
      for (let i = 0; i < n; i++) if (namedTetraPriorities(g, i)) candidates.push(i + 1);
    } else {
      for (const b of g.bonds)
        if (namedDoublePriorities(g, b)) {
          const a = Math.min(b.a, b.b),
            c = Math.max(b.a, b.b),
            loc = a === 0 && c === n - 1 && cyclic ? n : c;
          if (loc >= 1 && loc <= n) candidates.push(loc);
        }
    }
    if (candidates.length !== 1)
      throw new NomenclatureError(
        'O descritor ' +
          d.kind +
          ' sem locante exige uma única posição estereoquímica possível; informe o locante.'
      );
    return { ...d, loc: candidates[0] };
  });
  const items = fromParent.map(d => {
    if (d.loc < 1 || d.loc > n)
      throw new NomenclatureError('Locante estereoquímico fora da cadeia: ' + d.loc + '.');
    const where = 'no locante ' + d.loc;
    if (['R', 'S', 'r', 's'].includes(d.kind)) return { kind: d.kind, center: d.loc - 1, where };
    return { kind: d.kind, bond: [d.loc - 1, d.loc === n && cyclic ? 0 : d.loc], where };
  });
  for (const item of located) items.push({ ...item, where: 'num substituinte' });
  return applyStereodescriptors(g, items);
}
function applyStereodescriptors(g, items) {
  const used = new Set(),
    directionConstraints = [];
  for (const item of items) {
    const isTetra = ['R', 'S', 'r', 's'].includes(item.kind),
      key = isTetra
        ? 'tetra:' + item.center
        : 'double:' + Math.min(...item.bond) + ',' + Math.max(...item.bond);
    if (used.has(key))
      throw new NomenclatureError(
        'Descritores estereoquímicos conflitantes ou repetidos ' + item.where + '.'
      );
    used.add(key);
    if (isTetra) {
      const center = item.center,
        ranked = namedTetraPriorities(g, center);
      if (!ranked)
        throw new NomenclatureError(
          'O descritor ' +
            item.where +
            ' não identifica um centro tetraédrico com quatro ligantes diferentes.'
        );
      const refs = ranked.map(x => x.ref);
      if (refs.filter(x => x === null).length > 1)
        throw new NomenclatureError('O descritor ' + item.where + ' não identifica um centro estereogênico.');
      // Com ligantes em ordem CIP, paridade positiva representa S/s e negativa R/r.
      g.atoms[center].stereo = { parity: item.kind.toUpperCase() === 'R' ? -1 : 1, refs };
      clearCipPriorityCaches(g);
      if (cipTetraDescriptor(cipGraphContext(g), center) !== item.kind)
        throw new NomenclatureError(
          'O descritor ' + item.kind + ' não corresponde à estereoquímica configurada ' + item.where + '.'
        );
      continue;
    }
    const [start, end] = item.bond;
    const db = g.bonds.find(
      b => b.o === 2 && ((b.a === start && b.b === end) || (b.a === end && b.b === start))
    );
    if (!db || start === end)
      throw new NomenclatureError('O descritor ' + item.where + ' não corresponde a uma ligação dupla.');
    const high = namedDoublePriorities(g, db);
    if (!high)
      throw new NomenclatureError(
        'A ligação dupla ' + item.where + ' não permite distinguir E/Z pelos ligantes.'
      );
    const left = Math.min(start, end),
      right = Math.max(start, end);
    const leftItem = high.find(entry => entry.center === left),
      rightItem = high.find(entry => entry.center === right);
    if (!leftItem || !rightItem)
      throw new NomenclatureError(
        'Não foi possível associar os ligantes prioritários à ligação dupla ' + item.where + '.'
      );
    const directionFactor = entry => {
      const fromCenter = entry.bond.a === entry.center;
      const followsPath = entry.center === left ? !fromCenter : fromCenter;
      return followsPath ? 1 : -1;
    };
    directionConstraints.push({
      a: leftItem.bond,
      b: rightItem.bond,
      relation: (item.kind === 'E' ? 1 : -1) * directionFactor(leftItem) * directionFactor(rightItem)
    });
  }
  const directionGraph = new Map();
  for (const constraint of directionConstraints) {
    if (constraint.a === constraint.b) {
      if (constraint.relation !== 1)
        throw new NomenclatureError('Os descritores E/Z são incompatíveis com a estrutura indicada.');
      continue;
    }
    if (!directionGraph.has(constraint.a)) directionGraph.set(constraint.a, []);
    if (!directionGraph.has(constraint.b)) directionGraph.set(constraint.b, []);
    directionGraph.get(constraint.a).push({ bond: constraint.b, relation: constraint.relation });
    directionGraph.get(constraint.b).push({ bond: constraint.a, relation: constraint.relation });
  }
  const directions = new Map();
  for (const bond of directionGraph.keys())
    if (!directions.has(bond)) {
      directions.set(bond, 1);
      const todo = [bond];
      for (let p = 0; p < todo.length; p++) {
        const current = todo[p],
          direction = directions.get(current);
        for (const edge of directionGraph.get(current)) {
          const expected = direction * edge.relation;
          if (directions.has(edge.bond)) {
            if (directions.get(edge.bond) !== expected)
              throw new NomenclatureError('Os descritores E/Z são incompatíveis com a estrutura indicada.');
          } else {
            directions.set(edge.bond, expected);
            todo.push(edge.bond);
          }
        }
      }
    }
  for (const [bond, direction] of directions) {
    bond.dirFrom = bond.a;
    bond.dir = direction === 1 ? '/' : '\\';
  }
  clearCipPriorityCaches(g);
  return g;
}
