// The hierarchical digraph of a stereogenic unit (P-92.1.4) and the ranking of its ligands by the
// sequence rules (P-92.1.3), with the auxiliary descriptors of its nodes (P-92.5.2.2, P-92.6).
import { hydrogensOf } from '../chemistry.js';
import { EL, atomicMass } from '../elements.js';
import { NomenclatureError } from './errors.js';
import { mancudeDuplicates } from './mancude-duplicates.js';
const MAX_NODES = 16000;
/* How far the sequence rules are applied: each level includes those before it. Sequence rule 5 has
   its mirror image, which tells the reflection-invariant descriptors (r, s) from the others. */
const RULE = { constitution: 0, three: 1, fourA: 2, fourB: 3, fourC: 4, five: 5, fiveMirrored: 6 };

export function cipHydrogenCount(atom, bondSum) {
  return hydrogensOf(atom, bondSum);
}
/* Whether an atom of a double bond with a single ligand has a lone pair as the other one, the lower of the
   two (P-93.4.2.1.3): N, and the elements below it (P=P, As=As, C=P). */
const PAIRED_DOUBLE_ENDS = new Set(['N', 'P', 'As', 'Sb', 'Bi']);
export const hasLonePairAtDouble = atom => PAIRED_DOUBLE_ENDS.has(atom.el) && !atom.q;

/* ---------------------------------------------------------------- the digraph */

/* A node: {z, mass, atom (index, null for an implicit hydrogen), depth, parent, children, edgeBond
   (the bond to the parent), duplicateOf ('bond' or 'ring', null for a real atom), duplicateDepth,
   label (its descriptor: R, S, r, s), edgeLabel (that of the double bond to its parent: E, Z)}.
   The duplicate of an atom of a mancude ring has no duplicateDepth (mancude-duplicates.js).
   A branch is a node seen from a neighbour: a ligand and everything beyond it. */
function createNode(context, atomIndex, depth, parent) {
  const atom = atomIndex === null ? null : context.g.atoms[atomIndex],
    // `rankedAs`: the element of the molecule, when the structure being named has another in its
    // place (the acid of an acyl halide, functional-class.js).
    el = atom ? (atom.rankedAs ?? atom.el) : 'H',
    z = EL[el]?.z;
  if (!z)
    throw new NomenclatureError(
      'O elemento ' + el + ' ainda não é suportado nas prioridades estereoquímicas.'
    );
  return {
    z,
    mass: atomicMass(el, atom?.isotope),
    atom: atomIndex,
    depth,
    parent,
    children: [],
    edgeBond: null,
    duplicateOf: null,
    duplicateDepth: null,
    label: null,
    edgeLabel: null,
    branches: new Map()
  };
}
/* P-93.2.3, P-93.2.4: the double bonds of phosphorus, sulfur and their analogues with oxygen,
   nitrogen or a chalcogen count as single (P⁺–O⁻): no duplicate atoms. */
const isDativeBond = ({ g }, atomIndex, edge) => {
  const [a, b] = [g.atoms[atomIndex].el, g.atoms[edge.i].el],
    expanded = (center, other) => ['P', 'S', 'Se'].includes(center) && ['O', 'N', 'S', 'Se'].includes(other);
  return edge.o === 2 && (expanded(a, b) || expanded(b, a));
};
/* The digraph rooted at an atom: every path from it, with duplicate atoms where a path closes a
   ring and for multiple bonds (P-92.1.4.2, P-92.1.4.3). */
export function buildDigraph(context, rootAtom) {
  context.mancude ??= mancudeDuplicates(context);
  const root = createNode(context, rootAtom, 0, null),
    nodes = [root];
  const add = (parent, atomIndex, depth) => {
    if (nodes.length >= MAX_NODES)
      throw new NomenclatureError('A estrutura é complexa demais para ordenar prioridades estereoquímicas.');
    const node = createNode(context, atomIndex, depth, parent);
    parent.children.push(node);
    nodes.push(node);
    return node;
  };
  const duplicate = (parent, atomIndex, originalDepth, duplicateOf) => {
    const node = add(parent, atomIndex, parent.depth + 1);
    node.duplicateOf = duplicateOf;
    node.duplicateDepth = originalDepth;
    return node;
  };
  const onPath = (node, atomIndex) => {
    for (let k = node; k; k = k.parent) if (k.atom === atomIndex) return k;
    return null;
  };
  for (let p = 0; p < nodes.length; p++) {
    const node = nodes[p];
    if (node.atom === null || node.duplicateOf) continue;
    let bondSum = 0;
    const mean = context.mancude.get(node.atom);
    if (mean) {
      const copy = duplicate(node, node.atom, null, 'bond');
      copy.z = mean.z;
      copy.mass = mean.mass;
    }
    for (const edge of context.adj[node.atom]) {
      bondSum += edge.o;
      const copies =
          isDativeBond(context, node.atom, edge) || (mean && context.mancude.has(edge.i))
            ? 1
            : edge.o === 1.5
              ? 2
              : Math.max(1, Math.round(edge.o)),
        earlier = onPath(node.parent, edge.i);
      if (!earlier) add(node, edge.i, node.depth + 1).edgeBond = edge.bond;
      else if (earlier !== node.parent) duplicate(node, edge.i, earlier.depth, 'ring').edgeBond = edge.bond;
      for (let k = 1; k < copies; k++)
        duplicate(node, edge.i, earlier ? earlier.depth : node.depth + 1, 'bond');
    }
    const atom = context.g.atoms[node.atom],
      hydrogens = atom.rankedAs ? 0 : cipHydrogenCount(atom, bondSum);
    for (let k = 0; k < hydrogens; k++) add(node, null, node.depth + 1);
  }
  return { context, root, nodes, labelled: false, frontier: -1, version: 0, resetAt: 0 };
}
/* Forgets the descriptors, after a change of configuration. */
export function resetLabels(digraph) {
  if (!digraph.labelled) return;
  for (const node of digraph.nodes) node.label = node.edgeLabel = null;
  digraph.labelled = false;
  digraph.resetAt = ++digraph.version;
}
function branchOf(node, from) {
  let branch = node.branches.get(from);
  if (!branch) {
    branch = { node, from, outward: from === node.parent, sorted: [], compared: [] };
    node.branches.set(from, branch);
  }
  return branch;
}
/* The ligands of a node, seen from `from`: its real neighbours and hydrogens, without the duplicates
   of multiple bonds. */
const ligandsOf = (node, except = null) =>
  [...node.children, ...(node.parent ? [node.parent] : [])]
    .filter(other => other !== except && other.duplicateOf !== 'bond')
    .map(other => branchOf(other, node));

/* ---------------------------------------------------------------- the sequence rules */

/* While the digraph is labelled, a result holds until the next sphere is done, unless all the
   descriptors it depends on were known: those of outward branches beyond the frontier. */
const isFinal = (digraph, branch) => branch.outward && branch.node.depth > digraph.frontier + 1;
const holds = (digraph, { stamp, final }) => (final ? stamp >= digraph.resetAt : stamp === digraph.version);

/* Sequence rules 1a, 1b and 2 (P-92.2, P-92.3), or those up to `rule`: positive when `a` precedes. */
function compareBranches(digraph, a, b, rule = RULE.five) {
  if (a === b) return 0;
  const cached = a.compared[rule]?.get(b);
  if (cached && (rule === RULE.constitution || holds(digraph, cached))) return cached.result;
  const result =
    rule === RULE.constitution
      ? compareConstitution(digraph, a, b)
      : compareBranches(digraph, a, b, rule === RULE.fiveMirrored ? RULE.fourC : rule - 1) ||
        compareByRule(digraph, a, b, rule);
  const stamp = digraph.version,
    final = isFinal(digraph, a) && isFinal(digraph, b);
  (a.compared[rule] ??= new Map()).set(b, { result, stamp, final });
  (b.compared[rule] ??= new Map()).set(a, { result: -result, stamp, final });
  return result;
}
/* The branches beyond a branch, in the order of the rules up to `rule`. */
function beyond(digraph, branch, rule) {
  const cached = branch.sorted[rule];
  if (cached && (rule === RULE.constitution || holds(digraph, cached))) return cached.list;
  const { node, from } = branch,
    list = [...node.children, ...(node.parent ? [node.parent] : [])]
      .filter(other => other !== from)
      .map(other => branchOf(other, node))
      .sort((a, b) => compareBranches(digraph, b, a, rule));
  branch.sorted[rule] = { list, stamp: digraph.version, final: isFinal(digraph, branch) };
  return list;
}
function compareConstitution(digraph, a, b) {
  const layers = [];
  let left = [a],
    right = [b];
  while (left.length || right.length) {
    for (let i = 0; i < Math.max(left.length, right.length); i++) {
      const difference = (left[i]?.node.z ?? 0) - (right[i]?.node.z ?? 0);
      if (difference) return difference;
    }
    layers.push([left, right]);
    left = left.flatMap(branch => beyond(digraph, branch, RULE.constitution));
    right = right.flatMap(branch => beyond(digraph, branch, RULE.constitution));
  }
  for (const [l, r] of layers)
    for (let i = 0; i < l.length; i++) {
      const [x, y] = [l[i].node.duplicateDepth, r[i].node.duplicateDepth];
      if (x !== null && y !== null && x !== y) return y - x;
    }
  for (const [l, r] of layers)
    for (let i = 0; i < l.length; i++)
      if (l[i].node.mass !== r[i].node.mass) return l[i].node.mass - r[i].node.mass;
  return 0;
}
/* The first difference of two branches in `value`, sphere by sphere, their members in the order
   `next` gives. The branches are equal in constitution, so the spheres have the same sizes. */
function compareSpheres(a, b, value, nextOfA, nextOfB = nextOfA, valueOfB = value) {
  let left = [a],
    right = [b];
  while (left.length) {
    for (let i = 0; i < left.length; i++) {
      const difference = value(left[i]) - valueOfB(right[i]);
      if (difference) return difference;
    }
    left = left.flatMap(nextOfA);
    right = right.flatMap(nextOfB);
  }
  return 0;
}
/* The label of the double bond by which a branch is reached. */
const edgeLabelOf = ({ node, from, outward }) => (outward ? node : from).edgeLabel;
const isChiral = ({ node }) => node.label === 'R' || node.label === 'S';
const RULE_VALUES = {
  // P-92.4: Z precedes E, which precedes a nonstereogenic double bond.
  [RULE.three]: branch => ({ Z: 2, E: 1 })[edgeLabelOf(branch)] ?? 0,
  // P-92.5.1: chiral units precede pseudoasymmetric ones, and these nonstereogenic ones.
  [RULE.fourA]: branch => (isChiral(branch) ? 2 : branch.node.label ? 1 : 0),
  // P-92.5.3.
  [RULE.fourC]: ({ node }) => (node.label === 'r' ? 1 : 0),
  // P-92.6.
  [RULE.five]: ({ node }) => (node.label === 'R' ? 1 : 0),
  [RULE.fiveMirrored]: ({ node }) => (node.label === 'S' ? 1 : 0)
};
function compareByRule(digraph, a, b, rule) {
  if (rule === RULE.fourB) return compareDescriptorPairs(digraph, a, b);
  return compareSpheres(a, b, RULE_VALUES[rule], branch => beyond(digraph, branch, rule));
}

/* P-92.5.2: sequence rule 4b, by the reference descriptors of each branch: the one of the highest
   ranked chiral unit; of several equivalent ones, the most frequent, or both. */
function referenceDescriptors(digraph, branch) {
  let classes = [[branch]];
  while (classes.length) {
    for (const members of classes) {
      const chiral = members.filter(isChiral);
      if (!chiral.length) continue;
      const count = chiral.filter(({ node }) => node.label === 'R').length * 2 - chiral.length;
      return count > 0 ? ['R'] : count < 0 ? ['S'] : ['R', 'S'];
    }
    classes = classes.flatMap(members => {
      const next = members
          .flatMap(member => beyond(digraph, member, RULE.fourA))
          .sort((a, b) => compareBranches(digraph, b, a, RULE.fourA)),
        groups = [];
      for (const item of next)
        if (groups.length && !compareBranches(digraph, groups.at(-1)[0], item, RULE.fourA))
          groups.at(-1).push(item);
        else groups.push([item]);
      return groups;
    });
  }
  return [];
}
const pairValue = reference => branch => (branch.node.label === reference ? 1 : 0);
/* The branches beyond a branch, those with like pairs first. */
function pairedOrder(digraph, reference) {
  const orders = new Map(),
    next = branch => {
      if (!orders.has(branch))
        orders.set(
          branch,
          beyond(digraph, branch, RULE.fourA)
            .slice()
            .sort(
              (a, b) =>
                compareBranches(digraph, b, a, RULE.fourA) || compareSpheres(b, a, pairValue(reference), next)
            )
        );
      return orders.get(branch);
    };
  return next;
}
function compareDescriptorPairs(digraph, a, b) {
  const [left, right] = [a, b].map(branch => referenceDescriptors(digraph, branch));
  if (left.length !== right.length) return right.length - left.length;
  const compare = (x, reference, y, other) =>
    compareSpheres(
      x,
      y,
      pairValue(reference),
      pairedOrder(digraph, reference),
      pairedOrder(digraph, other),
      pairValue(other)
    );
  // With both descriptors as references, the better set of pairs of each branch comes first.
  const ordered = (branch, references) => references.slice().sort((p, q) => compare(branch, q, branch, p));
  const [first, second] = [ordered(a, left), ordered(b, right)];
  for (let k = 0; k < first.length; k++) {
    const difference = compare(a, first[k], b, second[k]);
    if (difference) return difference;
  }
  return 0;
}

/* ---------------------------------------------------------------- descriptors */

/* The branches in the order of the sequence rules up to `rule`, or null when two of them tie. */
function rankBranches(digraph, branches, rule = RULE.five) {
  const ranked = branches.slice().sort((a, b) => compareBranches(digraph, b, a, rule));
  return ranked.some((branch, k) => k && !compareBranches(digraph, ranked[k - 1], branch, rule))
    ? null
    : ranked;
}
/* The ranking of the ligands, by constitution alone when it is enough: the descriptors of the other
   nodes are found only if they are needed. */
function rankWithLabels(digraph, branches, label) {
  const ranked = rankBranches(digraph, branches, RULE.constitution);
  if (ranked) return { ranked, invariant: false };
  if (label) labelNodes(digraph);
  const best = rankBranches(digraph, branches, RULE.five);
  if (!best) return null;
  // A descriptor is invariant on reflection (r, s) when exchanging R and S reverses the order of an
  // odd number of ligand pairs.
  const mirrored = rankBranches(digraph, branches, RULE.fiveMirrored),
    invariant = mirrored !== null && permutationIsOdd(best.map(branch => mirrored.indexOf(branch)));
  return { ranked: best, invariant };
}
function permutationIsOdd(order) {
  let inversions = 0;
  for (let i = 0; i < order.length; i++)
    for (let j = i + 1; j < order.length; j++) if (order[i] > order[j]) inversions++;
  return inversions % 2 === 1;
}
/* Whether the ligands of the root, but for the atom `across`, differ by constitution alone. */
export function differByConstitution(digraph, across = null) {
  const ligands = ligandsOf(digraph.root).filter(({ node }) => across === null || node.atom !== across);
  return Boolean(rankBranches(digraph, ligands, RULE.constitution));
}
/* P-93.5.3.2: the ligands of a spiro atom of the type Xabab, whose two rings have the same pair of
   ligands a > b: a > a′ > b > b′, a being either of the two and b the one in its ring
   ((5R)-1,6-dioxaspiro[4.4]nonane). Null for any other atom. */
function rankSpiroLigands(digraph, ligands) {
  if (ligands.length !== 4) return null;
  const [a, a2, b, b2] = ligands.slice().sort((x, y) => compareBranches(digraph, y, x)),
    tie = (x, y) => compareBranches(digraph, x, y) === 0;
  if (!tie(a, a2) || !tie(b, b2) || tie(a2, b)) return null;
  const { adj } = digraph.context,
    center = digraph.root.atom,
    ring = new Set([a.node.atom]);
  for (const atom of ring) for (const { i } of atom === null ? [] : adj[atom]) if (i !== center) ring.add(i);
  const inRing = branch => ring.has(branch.node.atom);
  if (a.node.atom === null || inRing(a2) || inRing(b) === inRing(b2)) return null;
  return { ranked: inRing(b) ? [a, a2, b, b2] : [a, a2, b2, b], invariant: false };
}
/* The descriptor of a tetrahedral node: R, S, r or s, or null when it is not stereogenic. */
export function tetrahedralLabel(digraph, node, label = false) {
  const { context } = digraph,
    { stereo } = context.g.atoms[node.atom];
  if (!stereo) return null;
  const ligands = ligandsOf(node),
    // P-93.3.3.2: the lone pair of a pyramidal center is its ligand of lowest priority.
    lonePair =
      ligands.length === 3 && stereo.refs.includes(null) && !ligands.some(({ node }) => node.atom === null);
  if (ligands.length !== 4 && !lonePair) return null;
  const ranking =
    rankWithLabels(digraph, ligands, label) ??
    (label && node === digraph.root ? rankSpiroLigands(digraph, ligands) : null);
  if (!ranking) return null;
  const ranked = lonePair ? [...ranking.ranked, { node: { atom: null } }] : ranking.ranked;
  const refs = stereo.refs.map(ref => (ref === null ? null : context.idToIndex.get(ref))),
    order = refs.map(ref => ranked.findIndex(branch => branch.node.atom === ref));
  if (order.some(rank => rank < 0) || new Set(order).size !== 4) return null;
  const parity = stereo.parity * (permutationIsOdd(order) ? -1 : 1),
    kind = parity > 0 ? 'S' : 'R';
  return ranking.invariant ? kind.toLowerCase() : kind;
}
/* The ligand of higher rank at one end of a double bond, {branch, enantiomorphic} (rule 5 was
   needed, P-92.6), or null when the two ligands do not differ. P-92.1.4: a neutral nitrogen with
   one ligand has a lone pair as the other, of the lowest priority. */
export function higherLigand(digraph, node, across, label = false) {
  const { context } = digraph,
    ligands = ligandsOf(node, across),
    atom = context.g.atoms[node.atom];
  if (ligands.length === 1 && hasLonePairAtDouble(atom)) return { branch: ligands[0], enantiomorphic: false };
  if (ligands.length !== 2) return null;
  const ranking = rankWithLabels(digraph, ligands, label);
  return ranking && { branch: ranking.ranked[0], enantiomorphic: ranking.invariant };
}
/* Which side of the double bond a ligand of the atom `center` lies on (1 or −1), from the
   directional bonds of the structure; null without them, or when they put both ligands on one side
   (C/C(/F)=C). */
function sideOf(context, center, opposite, ligand, isLeft) {
  const sides = context.adj[center]
    .filter(edge => edge.i !== opposite && edge.o === 1 && edge.bond.dir)
    .map(({ i, bond }) => {
      const followsPath = isLeft === (bond.a !== center),
        side = (bond.dir === '/' ? 1 : -1) * (bond.dirFrom === bond.a ? 1 : -1) * (followsPath ? 1 : -1);
      return i === ligand ? side : -side;
    });
  return sides.length && sides.every(side => side === sides[0]) ? sides[0] : null;
}
/* E or Z, from the ligands of higher rank at the two ends of a double bond. */
export function doubleBondKind(context, bond, highA, highB) {
  const [left, right] = bond.a < bond.b ? [highA, highB] : [highB, highA],
    [l, r] = [Math.min(bond.a, bond.b), Math.max(bond.a, bond.b)],
    a = sideOf(context, l, r, left, true),
    b = sideOf(context, r, l, right, false);
  return a === null || b === null ? null : a * b > 0 ? 'E' : 'Z';
}
export function hasDirections(context, bond) {
  const marked = center =>
    context.adj[center].some(edge => edge.bond !== bond && edge.bond.dir && edge.o === 1);
  return bond.o === 2 && marked(bond.a) && marked(bond.b);
}
/* The auxiliary descriptors of the nodes (R₀, S₀ in P-92.5.2.2), from the outermost sphere
   inwards: each is that of its atom with the ligands it has in this digraph. */
function labelNodes(digraph) {
  if (digraph.labelled) return;
  digraph.labelled = true;
  digraph.resetAt = ++digraph.version;
  const { context, nodes } = digraph,
    spheres = [];
  for (const node of nodes)
    if (node.depth && node.atom !== null && !node.duplicateOf) (spheres[node.depth] ??= []).push(node);
  for (let depth = spheres.length - 1; depth > 0; depth--) {
    const sphere = spheres[depth] ?? [],
      labels = [];
    digraph.frontier = depth;
    for (const node of sphere) {
      labels.push([node, 'label', tetrahedralLabel(digraph, node)]);
      for (const child of node.children)
        if (!child.duplicateOf && child.edgeBond && hasDirections(context, child.edgeBond)) {
          const near = higherLigand(digraph, node, child),
            far = near && higherLigand(digraph, child, node);
          if (!far || near.enantiomorphic || far.enantiomorphic) continue;
          const [highA, highB] = child.edgeBond.a === node.atom ? [near, far] : [far, near];
          labels.push([
            child,
            'edgeLabel',
            doubleBondKind(context, child.edgeBond, highA.branch.node.atom, highB.branch.node.atom)
          ]);
        }
    }
    let changed = false;
    for (const [node, key, value] of labels)
      if (value) {
        node[key] = value;
        changed = true;
      }
    if (changed) digraph.version++;
  }
  digraph.frontier = -1;
  digraph.version++;
}
