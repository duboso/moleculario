import { addNameAtom, addNameBond } from './graph-builder.js';
import { IUPAC_COMPLEX_MULTIPLIERS, IUPAC_MULTIPLIERS } from './lexicon.js';
import { enclose } from './name-tree.js';
import { createMoleculeView } from './perception.js';
import { renderSubstitutiveName } from './render.js';
import {
  analyzeCharacteristicGroups,
  describeSubstitutiveStructure,
  substitutiveParentAtoms
} from './substitutive.js';
import { IUPAC_N_SUBSTITUTABLE_SUFFIX_KINDS, suffixForm } from './suffixes.js';
/* Multiplicative nomenclature (P-15.3): identical parent structures joined by a central
   multiplying group, "4,4′-oxydiphenol", "1,1′-methylenedibenzene", "2,2′-oxydi(ethan-1-ol)".

   P-51.3: it gives the preferred name, rather than substitutive nomenclature, when
     (1) the bonds from the central group to all the units are identical;
     (2) the units are identically substituted, with the same locants, suffixes included;
     (3) the units are not alkanes (P-15.3.4.2): acyclic hydrocarbons are never multiplied.
   The principal characteristic groups are all on the units; the name multiplies the most units
   (P-51.3.2.1), and then has the smallest central group.

   Provided: a central group that is one of the groups of MULTIPLYING_GROUPS (oxy, methylene,
   carbonyl…), or a hydrocarbon chain or monocycle (ethene-1,2-diyl, propane-2,2-diyl,
   1,4-phenylene). Not provided yet: central groups with their own substituents or made of
   several parts (ethane-1,2-diylbis(oxy)), units with N-locants, and stereodescriptors. */

/* Mononuclear and small multiplying groups (P-15.3.1.2, P-29.6, P-63.6), by structure: atoms
   (element, exocyclic oxo count), bonds between them and the atom of each free valence. */
const MULTIPLYING_GROUPS = Object.freeze([
  { name: 'oxi', atoms: [['O', 0]], bonds: [], valences: [0, 0] },
  { name: 'sulfanodi-il', atoms: [['S', 0]], bonds: [], valences: [0, 0] },
  { name: 'sulfinil', atoms: [['S', 1]], bonds: [], valences: [0, 0] },
  { name: 'sulfonil', atoms: [['S', 2]], bonds: [], valences: [0, 0] },
  { name: 'azanodi-il', atoms: [['N', 0]], bonds: [], valences: [0, 0] },
  { name: 'nitrilo', atoms: [['N', 0]], bonds: [], valences: [0, 0, 0] },
  { name: 'metileno', atoms: [['C', 0]], bonds: [], valences: [0, 0] },
  { name: 'carbonil', atoms: [['C', 1]], bonds: [], valences: [0, 0] },
  { name: 'metanotri-il', atoms: [['C', 0]], bonds: [], valences: [0, 0, 0] },
  { name: 'metanotetra-il', atoms: [['C', 0]], bonds: [], valences: [0, 0, 0, 0] },
  {
    name: 'peroxi',
    atoms: [
      ['O', 0],
      ['O', 0]
    ],
    bonds: [[0, 1, 1]],
    valences: [0, 1]
  },
  {
    name: 'disulfanodi-il',
    atoms: [
      ['S', 0],
      ['S', 0]
    ],
    bonds: [[0, 1, 1]],
    valences: [0, 1]
  }
]);
const VALENCE_ENDINGS = Object.freeze({ 2: 'di-il', 3: 'tri-il', 4: 'tetra-il' });
const MAX_UNITS = 4;

/* ---------------------------------------------------------------- structure perception */

/* The atoms on the far side of the bond from → root, or null when the bond is in a ring. */
function sideOf(root, from, view) {
  const { atoms, adj } = view,
    side = new Set([root]),
    todo = [root];
  for (let p = 0; p < todo.length; p++)
    for (const edge of adj[todo[p]]) {
      if (atoms[edge.i].el === 'H' || side.has(edge.i)) continue;
      if (edge.i === from) {
        if (todo[p] !== root) return null;
        continue;
      }
      side.add(edge.i);
      todo.push(edge.i);
    }
  return side;
}
/* A rooted invariant of a side (Weisfeiler–Lehman refinement): equal sides have equal keys.
   Bond orders inside the side are left out, since two Kekulé forms of one ring differ in them;
   sides with equal keys are only candidates, and the units must also have the same name. */
function sideKey(side, root, order, view) {
  const { atoms, adj, hydrogenCount } = view;
  let labels = new Map(
    [...side].map(i => [
      i,
      [atoms[i].el, atoms[i].q || 0, hydrogenCount(i), i === root ? 'root' + order : ''].join(':')
    ])
  );
  for (let round = 0; round < 4; round++)
    labels = new Map(
      [...side].map(i => [
        i,
        labels.get(i) +
          '(' +
          adj[i]
            .filter(edge => side.has(edge.i))
            .map(edge => labels.get(edge.i))
            .sort()
            .join(',') +
          ')'
      ])
    );
  return side.size + '|' + [...labels.values()].sort().join(';');
}
/* Candidate partitions into identical units and a central group: sides hanging from the rest of
   the molecule by one bond each, with equal keys and no atom in common. Most units first, then the
   smallest central group. */
function multiplicativePartitions(view) {
  const { atoms, adj, heavy } = view,
    classes = new Map();
  for (const from of heavy)
    for (const edge of adj[from]) {
      if (atoms[edge.i].el === 'H') continue;
      const side = sideOf(edge.i, from, view);
      if (!side || side.size * 2 > heavy.length) continue;
      const key = sideKey(side, edge.i, edge.o, view);
      if (!classes.has(key)) classes.set(key, []);
      classes.get(key).push({ root: edge.i, from, order: edge.o, side });
    }
  const partitions = [];
  for (const sides of classes.values()) {
    if (sides.length < 2) continue;
    const units = [];
    for (const side of sides)
      if (units.every(unit => ![...side.side].some(i => unit.side.has(i)))) units.push(side);
    const central = heavy.filter(i => units.every(unit => !unit.side.has(i)));
    if (units.length >= 2 && units.length <= MAX_UNITS && central.length) partitions.push({ units, central });
  }
  return partitions.sort((a, b) => b.units.length - a.units.length || a.central.length - b.central.length);
}
/* A structure of some atoms of the molecule, with the bonds among them; the hydrogen of each
   cut bond is implied. map: molecule index → fragment index. */
function fragmentOf(atomIndices, view) {
  const { atoms, adj } = view,
    map = new Map(atomIndices.map((old, i) => [old, i])),
    fragment = {
      atoms: atomIndices.map((old, i) => ({
        el: atoms[old].el,
        q: atoms[old].q || 0,
        id: i,
        x: 0,
        y: 0,
        stereo: null
      })),
      bonds: []
    };
  for (const old of atomIndices)
    for (const edge of adj[old])
      if (map.has(edge.i) && old < edge.i)
        fragment.bonds.push({ a: map.get(old), b: map.get(edge.i), o: edge.o });
  return { fragment, map };
}
/* The substitutive description of a fragment with free valences at `valences` (molecule indices). */
function describeWithValences(atomIndices, valences, view) {
  const { fragment, map } = fragmentOf(atomIndices, view),
    fragmentView = createMoleculeView(fragment);
  if (!fragmentView) return null;
  const analysis = analyzeCharacteristicGroups(fragmentView);
  return analysis
    ? describeSubstitutiveStructure(
        fragmentView,
        analysis,
        valences.map(atom => map.get(atom))
      )
    : null;
}

/* ---------------------------------------------------------------- the central group */

/* The atoms of a small central group matched to an entry of MULTIPLYING_GROUPS: each central
   atom carries only its exocyclic oxo atoms and the bonds to the units. */
function matchMultiplyingGroup(central, units, view) {
  const { atoms, adj } = view,
    centralSet = new Set(central),
    oxo = new Map(),
    skeleton = [];
  for (const i of central) {
    const neighbors = adj[i].filter(edge => atoms[edge.i].el !== 'H' && centralSet.has(edge.i));
    const isOxo =
      atoms[i].el === 'O' &&
      neighbors.length === 1 &&
      neighbors[0].o === 2 &&
      ['C', 'S'].includes(atoms[neighbors[0].i].el) &&
      !units.some(unit => unit.from === i);
    if (isOxo) oxo.set(neighbors[0].i, (oxo.get(neighbors[0].i) || 0) + 1);
    else skeleton.push(i);
  }
  if (central.some(i => (atoms[i].q || 0) !== 0)) return null;
  const valenceCount = i => units.filter(unit => unit.from === i).length,
    skeletonSet = new Set(skeleton),
    skeletonBonds = skeleton.reduce(
      (sum, i) => sum + adj[i].filter(edge => skeletonSet.has(edge.i) && i < edge.i).length,
      0
    );
  for (const group of MULTIPLYING_GROUPS) {
    if (group.atoms.length !== skeleton.length || group.valences.length !== units.length) continue;
    const orders = skeleton.length === 1 ? [skeleton] : [skeleton, [...skeleton].reverse()];
    for (const order of orders) {
      const fits =
        group.atoms.every(
          ([el, oxoCount], k) => atoms[order[k]].el === el && (oxo.get(order[k]) || 0) === oxoCount
        ) &&
        group.atoms.every((_, k) => valenceCount(order[k]) === group.valences.filter(v => v === k).length) &&
        group.bonds.every(([a, b, o]) => adj[order[a]].some(edge => edge.i === order[b] && edge.o === o)) &&
        skeletonBonds === group.bonds.length;
      if (fits) return group.name;
    }
  }
  return null;
}
/* P-29.6, P-32.1: a central hydrocarbon chain or monocycle with free valences: the hydride name,
   the locants of the free valences and di-il, tri-il…; benzene-diyl is phenylene. */
function nameHydrocarbonCentral(central, units, view) {
  const { atoms } = view;
  if (central.some(i => atoms[i].el !== 'C' || (atoms[i].q || 0) !== 0)) return null;
  const description = describeWithValences(
    central,
    units.map(unit => unit.from),
    view
  );
  if (!description || description.prefixes.length || description.suffix.kind) return null;
  const locants = description.attachmentLocants.slice().sort((a, b) => a - b),
    hydride = renderSubstitutiveName(description);
  if (!hydride || locants.some(loc => !Number.isInteger(loc))) return null;
  if (description.parent.aromatic && description.parent.length === 6 && units.length === 2)
    return enclose(locants.join(',') + '-fenileno');
  const ending = VALENCE_ENDINGS[units.length];
  return ending ? enclose(hydride + '-' + locants.join(',') + '-' + ending) : null;
}
function nameCentralGroup(central, units, view) {
  return matchMultiplyingGroup(central, units, view) || nameHydrocarbonCentral(central, units, view);
}

/* ---------------------------------------------------------------- naming */

/* The name of one unit: its substitutive name with the free valence on its parent, or null. */
function describeUnit(unit, view) {
  const description = describeWithValences([...unit.side], [unit.root], view);
  if (!description) return null;
  const name = renderSubstitutiveName(description);
  // Units named by functional class (esters) or with N-locants are not provided.
  if (!name || /\s/.test(name.replace(/^ácido /, '')) || /N/.test(name)) return null;
  return { description, name, locant: description.attachmentLocants[0] };
}
/* The class of a principal characteristic group (P-41), whatever suffix expresses it: a ring
   carboxylic acid (-carboxylic acid) and a chain acid (-oic acid) are both acids. */
function suffixClass(kind) {
  return kind ? (suffixForm(kind)?.class ?? kind) : null;
}
function primed(locant, k) {
  return locant + '′'.repeat(k);
}
/* P-15.3.2.3: the units are cited with di, tri… or, when substituted, with bis, tris… and
   enclosed; a unit name with locants is enclosed too (di(ethan-1-ol)). */
function citeUnits(unitName, count, substituted) {
  if (substituted) return IUPAC_COMPLEX_MULTIPLIERS[count] + enclose(unitName);
  return IUPAC_MULTIPLIERS[count] + (/\d/.test(unitName) ? enclose(unitName) : unitName);
}
export function nameMultiplicative(view) {
  const { atoms, edges } = view;
  if (atoms.some(atom => atom.stereo) || edges.some(edge => edge.dir)) return null;
  const partitions = multiplicativePartitions(view);
  if (!partitions.length) return null;
  const analysis = analyzeCharacteristicGroups(view);
  if (!analysis) return null;
  const { kind, centers = [] } = analysis.principal;
  // P-15.3.0, P-44: the identical units are the parent hydride itself, the one substitutive
  // nomenclature would choose (4-oxoheptanedioic acid, not 3,3′-carbonyldipropanoic acid).
  const parentAtoms = substitutiveParentAtoms(view, analysis);
  if (!parentAtoms) return null;
  for (const { units, central } of partitions) {
    if (centers.some(center => central.includes(center))) continue;
    if (!units.some(unit => parentAtoms.every(atom => unit.side.has(atom)))) continue;
    const named = units.map(unit => describeUnit(unit, view));
    if (named.some(unit => !unit)) continue;
    const [first] = named;
    if (named.some(unit => unit.name !== first.name || unit.locant !== first.locant)) continue;
    // P-15.3.4.2: acyclic hydrocarbons are not multiplied; the units carry the principal group.
    if (suffixClass(first.description.suffix.kind) !== suffixClass(kind)) continue;
    if (!kind && !first.description.parent.cyclic) continue;
    const centralName = nameCentralGroup(central, units, view);
    if (!centralName) continue;
    const acid = first.name.startsWith('ácido '),
      unitName = acid ? first.name.slice('ácido '.length) : first.name,
      { parent, suffix } = first.description,
      // P-14.3.4.1: a mononuclear unit takes no locant, unless its suffix has a substitutable
      // nitrogen to tell the carbon from (oxydimethanol, 1,1′-oxydimethanamine).
      omitLocants =
        parent.length === 1 && !parent.cyclic && !IUPAC_N_SUBSTITUTABLE_SUFFIX_KINDS.includes(suffix.kind),
      locants = omitLocants ? '' : units.map((_, k) => primed(first.locant, k)).join(',') + '-';
    return (
      (acid ? 'ácido ' : '') +
      locants +
      centralName +
      citeUnits(unitName, units.length, first.description.prefixes.length > 0)
    );
  }
  return null;
}

/* ---------------------------------------------------------------- reading */

const MULTIPLIER_WORDS = Object.freeze(
  [2, 3, 4].flatMap(count => [
    { count, word: IUPAC_COMPLEX_MULTIPLIERS[count], enclosed: true },
    { count, word: IUPAC_MULTIPLIERS[count], enclosed: false }
  ])
);
/* The text inside the enclosing marks that open `text`, and what follows them. */
function readEnclosed(text) {
  if (!/^[([{]/.test(text)) return null;
  let depth = 0;
  for (let i = 0; i < text.length; i++) {
    if ('([{'.includes(text[i])) depth++;
    else if (')]}'.includes(text[i]) && --depth === 0)
      return { inner: text.slice(1, i), rest: text.slice(i + 1) };
  }
  return null;
}
/* The structure of a central group's name and its free valences (graph atom per valence). */
function buildCentralGroup(text, parseName) {
  const group = MULTIPLYING_GROUPS.find(entry => entry.name === text);
  if (group) {
    const g = { atoms: [], bonds: [] },
      skeleton = group.atoms.map(([el, oxo]) => {
        const atom = addNameAtom(g, el);
        for (let k = 0; k < oxo; k++) addNameBond(g, atom, addNameAtom(g, 'O'), 2);
        return atom;
      });
    for (const [a, b, o] of group.bonds) addNameBond(g, skeleton[a], skeleton[b], o);
    return { graph: g, valences: group.valences.map(k => skeleton[k]) };
  }
  const phenylene = /^(\d+),(\d+)-fenileno$/.exec(text);
  const hydride = phenylene
    ? { name: 'benzeno', locants: [+phenylene[1], +phenylene[2]] }
    : (() => {
        const match = /^(.+)-(\d+(?:,\d+)*)-(di|tri|tetra)-il$/.exec(text);
        if (!match) return null;
        const locants = match[2].split(',').map(Number),
          count = { di: 2, tri: 3, tetra: 4 }[match[3]];
        return locants.length === count ? { name: match[1], locants } : null;
      })();
  if (!hydride) return null;
  const graph = parseName(hydride.name);
  // The atoms of a parent hydride come first, in locant order (graph-builder.js).
  if (!graph || hydride.locants.some(loc => loc < 1 || loc > graph.atoms.length)) return null;
  return { graph, valences: hydride.locants.map(loc => loc - 1) };
}
/* "<locants>-<central group><di|bis…><unit>", the inverse of nameMultiplicative. parseName reads
   a complete name (parseIUPACName). Returns undefined when the name does not have this form. */
export function readMultiplicativeName({ s, stereo }, parseName) {
  if (stereo.length) return undefined;
  // The locants of the free valences, primed for the second unit onwards; none on mononuclear
  // units (oxydimethanol), which have one carbon.
  const head = /^(\d+)((?:,\d+′+)+)-/.exec(s);
  let locant = 1,
    count = null,
    rest = s;
  if (head) {
    locant = +head[1];
    const primes = head[2].split(',').slice(1);
    if (primes.some((text, k) => text !== locant + '′'.repeat(k + 1))) return undefined;
    count = primes.length + 1;
    rest = s.slice(head[0].length);
  }
  // The central group: enclosed (ethene-1,2-diyl) or a single word (oxy, methylene…).
  let centralText = null;
  const enclosedCentral = readEnclosed(rest);
  if (enclosedCentral) {
    centralText = enclosedCentral.inner;
    rest = enclosedCentral.rest;
  } else {
    const group = MULTIPLYING_GROUPS.filter(entry => rest.startsWith(entry.name)).sort(
      (a, b) => b.name.length - a.name.length
    )[0];
    if (!group) return undefined;
    centralText = group.name;
    rest = rest.slice(group.name.length);
  }
  const multiplier = MULTIPLIER_WORDS.filter(
    entry => (count === null || entry.count === count) && rest.startsWith(entry.word)
  ).sort((a, b) => b.word.length - a.word.length)[0];
  if (!multiplier) return undefined;
  count = multiplier.count;
  rest = rest.slice(multiplier.word.length);
  let unitText = rest;
  if (multiplier.enclosed || /^[([{]/.test(rest)) {
    const enclosedUnit = readEnclosed(rest);
    if (!enclosedUnit || enclosedUnit.rest) return null;
    unitText = enclosedUnit.inner;
  }
  const central = buildCentralGroup(centralText, parseName);
  if (!central || central.valences.length !== count) return null;
  const graph = { atoms: [...central.graph.atoms], bonds: [...central.graph.bonds] };
  for (let k = 0; k < count; k++) {
    const unit = parseName(unitText);
    if (!unit || locant > unit.atoms.length) return null;
    const offset = graph.atoms.length;
    graph.atoms.push(...unit.atoms);
    graph.bonds.push(...unit.bonds.map(bond => ({ ...bond, a: bond.a + offset, b: bond.b + offset })));
    // The atoms of a parent hydride come first, in locant order (graph-builder.js).
    graph.bonds.push({ a: central.valences[k], b: offset + locant - 1, o: 1 });
  }
  return graph;
}
