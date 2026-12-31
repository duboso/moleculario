import { CHALCOGENS, HALOGENS } from '../elements.js';
import { reapplyStereodescriptors } from './cip.js';
import { extractSubstructure } from './functional-class.js';
import { acidHydroxyls, addNameAtom, addNameBond, validateNamedGraph } from './graph-builder.js';
import { IUPAC_MULTIPLIERS, internalSpelling, unenclose } from './lexicon.js';
import { compareSeniority } from './component-seniority.js';
import { composedOf } from './name-composition.js';
import { comparePrefixNames, enclose } from './name-tree.js';
import { createMoleculeView, isDoubleChalcogen, heavyEdges } from './perception.js';
import { selectPrincipalCharacteristicGroup } from './principal-group.js';
import { recordedPrefixes } from './graph-builder.js';
import { perceiveRings } from './ring-perception.js';
import { namedGraphsEquivalent } from './verification.js';
import { perceiveCharacteristicGroups } from './characteristic-groups.js';
/* P-65.7: anhydrides, named by functional class nomenclature: the class word and the names of the acids
   (anidrido acético, anidrido acético propanoico, tioanidrido acético, dianidrido diacético
   butanodioico). The atoms that join the two acyl groups, in the order of seniority of the classes
   (P-65.7.6.4.2), with the class word of each: */
const BRIDGES = Object.freeze([
  { atoms: ['O'], word: 'anidrido' },
  { atoms: ['S'], word: 'tioanidrido' },
  { atoms: ['Se'], word: 'selenoanidrido' },
  { atoms: ['Te'], word: 'teluroanidrido' },
  { atoms: ['O', 'O'], word: 'peroxianidrido' },
  { atoms: ['S', 'S'], word: 'ditioperoxianidrido' },
  { atoms: ['Se', 'Se'], word: 'disselenoperoxianidrido' }
]);

/* P-67.1.3.3, P-65.6.3.4.1: the other elements whose acids make anhydrides with those of carbon and sulfur
   (trianidrido triacético bórico, anidrido acético dimetilfosfinoso). */
const OXOACID_ELEMENTS = Object.freeze(['B', 'P', 'As', 'Sb']);
/* Those of nitrogen, of the halogens and of cyanic acid are beside one acyl group (anidrido acético nítrico, anidrido
   acético ciânico). */
const SINGLE_ACYLS = Object.freeze(['N', ...HALOGENS]);

/* ---------------------------------------------------------------- structure → name */

/* The bridges of each kind between two acyl groups: [{kind, atoms, ends (the two acyl atoms)}]. */
function anhydrideBridges({ atoms, adj, heavy }) {
  const around = atom => heavyEdges(atom, adj, atoms),
    { ringAtoms } = perceiveRings(new Set(heavy), adj),
    isAcyl = atom =>
      !atoms[atom].q &&
      !ringAtoms.has(atom) &&
      (OXOACID_ELEMENTS.includes(atoms[atom].el) ||
        (['C', 'S', 'Se', 'Te'].includes(atoms[atom].el) &&
          adj[atom].some(edge => isDoubleChalcogen(edge, adj, atoms)))),
    isSingleAcyl = atom => {
      const { el, q = 0 } = atoms[atom],
        others = around(atom).filter(edge => !(edge.o === 1 && atoms[edge.i].el === 'O' && !atoms[edge.i].q));
      if (el === 'C') return !q && others.length === 1 && others[0].o === 3 && atoms[others[0].i].el === 'N';
      if (!SINGLE_ACYLS.includes(el) || ringAtoms.has(atom)) return false;
      return (
        others.length === around(atom).length - 1 &&
        others.every(edge => atoms[edge.i].el === 'O') &&
        (el !== 'N' || others.some(edge => edge.o === 2))
      );
    },
    // Two of them make a chain or a polynuclear acid (diboroxano, ácido difosfórico).
    areAcyl = (...ends) =>
      ends.every(isAcyl)
        ? ends.some(end => !OXOACID_ELEMENTS.includes(atoms[end].el))
        : ends.some(isAcyl) && ends.every(end => isAcyl(end) || isSingleAcyl(end)),
    isBridge = atom =>
      CHALCOGENS.includes(atoms[atom].el) &&
      !atoms[atom].q &&
      !ringAtoms.has(atom) &&
      around(atom).length === 2 &&
      around(atom).every(edge => edge.o === 1),
    found = [];
  for (const start of heavy.filter(isBridge)) {
    const [left, right] = around(start).map(edge => edge.i);
    if (areAcyl(left, right) && (atoms[start].el === 'O' || [left, right].every(isAcyl)))
      found.push({ atoms: [start], ends: [left, right] });
    for (const [from, next] of [
      [left, right],
      [right, left]
    ])
      if (isAcyl(from) && start < next && isBridge(next) && !isAcyl(next)) {
        const to = around(next).find(edge => edge.i !== start).i;
        if (isAcyl(to) && areAcyl(from, to)) found.push({ atoms: [start, next], ends: [from, to] });
      }
  }
  return found.flatMap(bridge => {
    const kind = BRIDGES.findIndex(
      ({ atoms: elements }) =>
        elements.length === bridge.atoms.length && elements.every((el, k) => atoms[bridge.atoms[k]].el === el)
    );
    return kind < 0 ? [] : [{ ...bridge, kind }];
  });
}
/* P-41, P-65.7.6.1: an acid group senior to the anhydride: an -OH on an acyl group, on P or on B
   (fosfono, borono, hidroxifosfanil). */
function hasFreeAcid({ atoms, adj }) {
  const acidic = atom =>
    ['P', 'B'].includes(atoms[atom].el) ||
    (['C', 'S', 'Se', 'Te'].includes(atoms[atom].el) &&
      adj[atom].some(edge => edge.o === 2 && atoms[edge.i].el === 'O'));
  return atoms.some((atom, i) => {
    if (atom.el !== 'O' || atom.q) return false;
    const [only, second] = heavyEdges(i, adj, atoms);
    if (!only || second || only.o !== 1) return false;
    return atoms[only.i].el === 'O'
      ? heavyEdges(only.i, adj, atoms).some(edge => edge.i !== i && acidic(edge.i))
      : acidic(only.i);
  });
}
/* P-41, P-62.5: beside an ion or an amine oxide, both senior, the anhydride is cited by prefixes
   (cloreto de 3-(acetiloxi)-N,N,N-trimetil-3-oxopropan-1-amínio). */
function hasSeniorIon(view) {
  if (!view.atoms.some(atom => atom.q)) return false;
  const principal = selectPrincipalCharacteristicGroup(view, perceiveCharacteristicGroups(view));
  return Boolean(principal?.charge || principal?.oxide);
}
/* The name of an anhydride; undefined when the structure is none or has a senior acid, null when its
   name is not provided. */
export function nameAcidAnhydride(input, namer) {
  const view = createMoleculeView(input),
    name = view && !hasSeniorIon(view) ? anhydrideName(input, view, namer) : undefined;
  // P-65.2.3: the bridges of a polycarbonic acid are not those of an anhydride.
  return name === null && perceiveCharacteristicGroups(view).polycarbonic.length ? undefined : name;
}
function anhydrideName(input, view, namer) {
  const { atoms, adj, heavy, idx } = view,
    all = anhydrideBridges(view);
  if (!all.length || hasFreeAcid(view)) return undefined;
  const kind = Math.min(...all.map(bridge => bridge.kind)),
    bridges = all.filter(bridge => bridge.kind === kind),
    bridgeAtoms = new Set(bridges.flatMap(bridge => bridge.atoms)),
    sideOf = new Map(),
    sides = [];
  for (const start of heavy) {
    if (bridgeAtoms.has(start) || sideOf.has(start)) continue;
    const side = [start];
    sideOf.set(start, sides.length);
    for (const atom of side)
      for (const edge of adj[atom])
        if (atoms[edge.i].el !== 'H' && !bridgeAtoms.has(edge.i) && !sideOf.has(edge.i)) {
          sideOf.set(edge.i, sides.length);
          side.push(edge.i);
        }
    sides.push({ atoms: side, ends: bridges.flatMap(({ ends }) => ends.filter(end => side.includes(end))) });
  }
  // Rings of anhydrides are not provided.
  if (sides.length !== bridges.length + 1) return null;
  const { word } = BRIDGES[kind];
  if (bridges.length === 1) {
    const names = sides.map(side => acidWord(side));
    if (names.some(name => !name)) return null;
    // P-65.7.1: the acid names in alphanumerical order (P-14.5): letters first, locants aside
    // (anidrido acético 4-clorobenzoico).
    names.sort(comparePrefixNames);
    return word + ' ' + (names[0] === names[1] ? names[0] : names.join(' '));
  }
  // P-65.7.6.2 (1), P-65.7.6.3: the acid with the most anhydride links on the groups of its suffix, and of those the
  // senior one, is the centre; the links of its other groups are prefixes, and the acids on it are substituted by the
  // rest: dianidrido acético butanodioico 4-oxo-4-(propanoiloxi)butanoico.
  const centres = sides
      .filter(({ ends }) => ends.length > 1)
      .flatMap(({ atoms: own, ends }) => centreOf(own, ends)),
    most = Math.max(...centres.map(({ ends }) => ends.length)),
    candidates = centres.filter(({ ends }) => ends.length === most);
  if (!candidates.length) return null;
  const asComponent = ({ graph, name }) => ({ graph, name: 'ácido ' + name }),
    senior = candidates.reduce((best, next) =>
      compareSeniority(asComponent(next), asComponent(best), namer) < 0 ? next : best
    ),
    names = candidates
      .filter(centre => !compareSeniority(asComponent(centre), asComponent(senior), namer))
      .map(({ name, ends }) => polyanhydrideName(input, name, ends.map(leafAt), word, namer));
  return names.includes(null) ? null : names.sort(comparePrefixNames)[0];

  /* The atoms on the other side of the bridge at an acyl atom, `k` of those it has, and that bridge's far atom. */
  function branchAt(end, k) {
    const bridge = bridges.filter(({ ends }) => ends.includes(end))[k],
      far = bridge.ends.find(atom => atom !== end),
      branch = [far];
    for (const atom of branch)
      for (const { i } of adj[atom])
        if (atoms[i].el !== 'H' && !bridge.atoms.includes(i) && !branch.includes(i)) branch.push(i);
    return { bridge, far, branch };
  }
  /* The name of the acid on a link of the centre, with the anhydride links it has further on. */
  function leafAt(end, at, ends) {
    const { far, branch } = branchAt(end, ends.slice(0, at).filter(other => other === end).length);
    return acidWord({ atoms: branch, ends: [far] });
  }
  /* A side as a centre: {graph, name, ends}, `ends` the acyl atoms of its suffix. When the acid of the side has other
     acid groups, their links stay in it: 8-[2-(acetiloxi)-2-oxoetil]naftaleno-2,3,6-tricarboxílico. */
  function centreOf(own, ends) {
    const name = acidWord({ atoms: own, ends }),
      count = name ? readAcid(name, namer.parseName)?.hydroxyls.length : 0;
    if (!count) return [];
    if (count === ends.length) return [{ graph: acidOf({ atoms: own, ends }), name, ends }];
    if (new Set(ends).size < ends.length) return [];
    return assignments([count], ends.length).flatMap(([places]) => {
      const suffix = places.map(k => ends[k]),
        kept = ends.filter(end => !suffix.includes(end)).map(end => branchAt(end, 0)),
        side = {
          atoms: [...own, ...kept.flatMap(({ bridge, branch }) => [...bridge.atoms, ...branch])],
          ends: suffix
        },
        word = acidWord(side);
      return word && readAcid(word, namer.parseName)?.hydroxyls.length === count
        ? [{ graph: acidOf(side), name: word, ends: suffix }]
        : [];
    });
  }
  /* The acid of a side, with -OH in place of each bridge. */
  function acidOf({ atoms: side, ends }) {
    const fragment = extractSubstructure(input, idx, new Set(side));
    if (!fragment) return null;
    for (const end of ends) {
      const hydroxyl = fragment.atoms.length;
      fragment.atoms.push({ el: 'O', q: 0, id: hydroxyl, x: 0, y: 0, stereo: null });
      fragment.bonds.push({ a: side.indexOf(end), b: hydroxyl, o: 1 });
    }
    // A stereocenter bonded to the bridge would lose a reference; none is (it is on the acyl atom).
    return fragment;
  }
  /* Its name, without the class word. */
  function acidWord(side) {
    const fragment = acidOf(side),
      name = fragment && namer.nameStructure(fragment);
    return /^(?:O(?:,O)*-)?ácido /.test(name ?? '') ? name.slice(name.indexOf(' ') + 1) : null;
  }
}
/* The name of an acid with an anhydride link on each of its groups. P-65.7.6.1: with two, the acids in their order of
   occurrence, from the end lower in alphabetical order; P-65.7.6.3: with more, the central one last. Locants tell the
   groups apart when they are not alike: 4-[4-(acetiloxi)-4-oxobutanoico] 2-metilbutanodioico 1-propanoico. */
function polyanhydrideName(input, central, leaves, word, namer) {
  const count = leaves.length;
  if (leaves.includes(null)) return null;
  if (count === 1) return word + ' ' + [central, ...leaves].sort(comparePrefixNames).join(' ');
  if (!IUPAC_MULTIPLIERS[count]) return null;
  central = withPrefixLocant(central, namer);
  const classWord =
      word === 'anidrido' ? IUPAC_MULTIPLIERS[count] + word : `${GROUP_MULTIPLIERS[count]}(${word})`,
    kinds = [...new Set(leaves)].sort(comparePrefixNames),
    timesOf = kind => leaves.filter(leaf => leaf === kind).length,
    write = cited => {
      const words = kinds.map((kind, k) => cited[k] + multipliedAcid(kind, timesOf(kind), cited[k], namer));
      return [
        classWord,
        ...(count === 2 && kinds.length === 2 ? [words[0], central, words[1]] : [...words, central])
      ].join(' ');
    },
    isThisStructure = name => {
      const graph = namer.parseName(name);
      return graph && namedGraphsEquivalent(graph, input);
    };
  const plain = write(kinds.map(() => ''));
  if (kinds.length === 1 || isThisStructure(plain)) return plain;
  const acid = readAcid(central, namer.parseName),
    labels = acid && groupLabels(central, acid);
  // The lowest locants go to the acids cited first.
  return (
    (labels ? assignments(kinds.map(timesOf), count) : [])
      .map(places => write(places.map(own => own.map(k => labels[k]).join(',') + '-')))
      .find(isThisStructure) ?? null
  );
}
/* The acid groups of the centre are told apart, and the locant of its lone prefix is cited: 2-metilbutanodioico, where
   the acid by itself is metilbutanodioico (P-65.7.6.1). */
function withPrefixLocant(name, namer) {
  const acid = /^[a-z(].*dioico$/.test(name) && readAcid(name, namer.parseName);
  if (!acid || recordedPrefixes(acid.graph)?.prefixes.size !== 1) return name;
  for (let locant = 2; locant < acid.graph.atoms.length; locant++) {
    const located = readAcid(`${locant}-${name}`, namer.parseName);
    if (located && namedGraphsEquivalent(located.graph, acid.graph)) return located.part;
  }
  return name;
}
const GROUP_MULTIPLIERS = Object.freeze({ 2: 'bis', 3: 'tris', 4: 'tetraquis' });
/* P-16.3.5: diacético, bis(cloroacético); after a locant, a name with its own locants is enclosed. */
function multipliedAcid(name, times, isLocated, namer) {
  const isPlain = !/^\d|[()]/.test(name);
  if (times === 1) return isLocated && !isPlain ? enclose(name) : name;
  return isPlain && isSimpleAcid(readAcid(name, namer.parseName))
    ? IUPAC_MULTIPLIERS[times] + name
    : GROUP_MULTIPLIERS[times] + enclose(name);
}
/* An acid without prefixes, which takes di and not bis. */
const isSimpleAcid = acid => Boolean(acid) && !recordedPrefixes(acid.graph)?.prefixes.size;
/* The ways to give `count` places to groups of the sizes `sizes`, the lowest places first. */
function assignments(sizes, count) {
  const choose = (from, size) =>
    size
      ? from.flatMap((place, k) => choose(from.slice(k + 1), size - 1).map(rest => [place, ...rest]))
      : [[]];
  const give = ([size, ...others], free) =>
    size === undefined
      ? [[]]
      : choose(free, size).flatMap(own =>
          give(
            others,
            free.filter(place => !own.includes(place))
          ).map(rest => [own, ...rest])
        );
  return give(
    sizes,
    Array.from({ length: count }, (_, k) => k)
  );
}
/* The locants of the acid groups of a name, in the order of acidHydroxyls: 1,4 in 2-metilbutanodioico, 2,3,6 in
   naftaleno-2,3,6-tricarboxílico, P,P,P′,P′ in (etano-1,2-di-il)bis(fosfônico); null when they have none here. */
function groupLabels(name, { graph, hydroxyls }) {
  const bearers = hydroxyls.map(hydroxyl => {
    const bond = graph.bonds.find(({ a, b }) => a === hydroxyl || b === hydroxyl);
    return bond.a === hydroxyl ? bond.b : bond.a;
  });
  if (bearers.every(atom => graph.atoms[atom].el === 'P')) {
    const units = [...new Set(bearers)];
    return units.length > 1 ? bearers.map(atom => 'P' + '′'.repeat(units.indexOf(atom))) : null;
  }
  const cited = /-(\d+(?:,\d+)+)-[a-z]+$/.exec(internalSpelling(name))?.[1].split(',');
  if (cited) return cited.length === bearers.length ? cited : null;
  // The chain atoms of a structure read from a name come first, in the order of their locants.
  return /[a-z]dioico$/.test(name) ? bearers.map(atom => String(atom + 1)) : null;
}
/* The letter of a thioic acid is told by the class word: the bridge takes the place of -OH. */
function readAcid(name, parseName) {
  const graph = parseName('O-ácido ' + name) ?? parseName('ácido ' + name);
  return graph && { part: name, graph, hydroxyls: acidHydroxyls(graph) };
}

/* ---------------------------------------------------------------- name → structure */

const CLASS_NAME = new RegExp(
  '^(?:(bis|tris|tetraquis)\\((' +
    BRIDGES.slice(1)
      .map(({ word }) => word)
      .join('|') +
    ')\\)|(di|tri|tetra)?(' +
    BRIDGES.map(({ word }) => word)
      .sort((a, b) => b.length - a.length)
      .join('|') +
    '))'
);
const COUNTS = Object.freeze({ di: 2, tri: 3, tetra: 4, bis: 2, tris: 3, tetraquis: 4 });
export function readAnhydrideName({ s, stereo }, parseName) {
  const match = CLASS_NAME.exec(s);
  if (!match) return undefined;
  if (stereo.length) return null;
  const count = COUNTS[match[1] ?? match[3]] ?? 1,
    bridge = BRIDGES.find(({ word }) => word === (match[2] ?? match[4])),
    text = s.slice(match[0].length),
    acids = new Map(),
    acidOf = part => {
      if (!acids.has(part)) acids.set(part, /(?:ico|oso)\)*$/.test(part) ? readAcid(part, parseName) : null);
      return acids.get(part);
    },
    graphs = divisionsOf(text, count, acidOf).flatMap(words =>
      structuresOf(words, count, match[0], bridge.atoms)
    );
  // Locants that are missing must make no difference.
  return graphs.length && graphs.every(graph => namedGraphsEquivalent(graph, graphs[0])) ? graphs[0] : null;
}
/* The ways to divide the text into acid words, [{acid, times, locants}]: "diaceticobutanodioico" is twice the acetic
   acid and the butanedioic one. */
function divisionsOf(text, count, acidOf) {
  const ends = [];
  let depth = 0;
  for (let at = 0; at < text.length; at++) {
    if (text[at] === '(') depth++;
    else if (text[at] === ')') depth--;
    if (!depth && /(?:ico|oso)\)?$/.test(text.slice(Math.max(0, at - 3), at + 1))) ends.push(at + 1);
  }
  const from = (start, left) =>
    start === text.length
      ? [[]]
      : left
        ? ends
            .filter(end => end > start)
            .flatMap(end => {
              const words = acidWordsOf(text.slice(start, end), acidOf);
              return words.length
                ? from(end, left - 1).flatMap(rest => words.map(word => [word, ...rest]))
                : [];
            })
        : [];
  return from(0, count + 1);
}
const LOCATED_ACID = /^((?:\d+|P′*)(?:,(?:\d+|P′*))*)-(.+)$/i,
  MULTIPLIED_ACID = /^(?:(di|tri|tetra)(?=[a-z])|(bis|tris|tetraquis)(?=\())(.+)$/;
function acidWordsOf(word, acidOf) {
  const read = (text, locants) => {
    const [, plain, grouped, rest] = MULTIPLIED_ACID.exec(text) ?? [],
      single = !locants || locants.length === 1 ? acidOf(unenclose(text)) : null,
      multiplied = rest ? acidOf(unenclose(rest)) : null,
      several = multiplied && (grouped || isSimpleAcid(multiplied)) ? multiplied : null,
      times = COUNTS[plain ?? grouped];
    return [
      ...(single ? [{ acid: single, times: 1, locants }] : []),
      ...(several && (!locants || locants.length === times) ? [{ acid: several, times, locants }] : [])
    ];
  };
  const [, locants, rest] = LOCATED_ACID.exec(word) ?? [];
  return [...read(word, null), ...(locants ? read(rest, locants.toUpperCase().split(',')) : [])];
}
/* The structures that the acids of a name may make: with a central acid in any place of the name, and without
   locants, in all the ways that the others can be put on it. */
function structuresOf(words, count, classWord, elements) {
  if (count === 1 && words.length === 1) {
    const [{ acid, times, locants }] = words;
    return acid.hydroxyls.length === 1 && !locants
      ? [join(acid, [acid], classWord, elements, times === 1 ? [[0, 1]] : [[0], [1]])]
      : [];
  }
  return words.flatMap((central, at) => {
    const others = words.filter((_, k) => k !== at),
      located = others.filter(({ locants }) => locants).length;
    if (
      central.times !== 1 ||
      central.locants ||
      central.acid.hydroxyls.length !== count ||
      others.some(({ acid }) => acid.hydroxyls.length !== 1) ||
      others.reduce((sum, { times }) => sum + times, 0) !== count ||
      (located && located < others.length) ||
      // The two acids of an anhydride are read once.
      (count === 1 && at)
    )
      return [];
    const labels = located ? groupLabels(central.acid.part, central.acid) : null,
      cited = others.flatMap(({ locants }) => locants ?? []);
    if (located && (!labels || [...labels].sort().join() !== [...cited].sort().join())) return [];
    const taken = new Set(),
      placesByLocants = () => [
        others.map(({ locants }) =>
          locants.map(locant => {
            const place = labels.findIndex((label, k) => label === locant && !taken.has(k));
            taken.add(place);
            return place;
          })
        )
      ];
    return (
      located
        ? placesByLocants()
        : assignments(
            others.map(({ times }) => times),
            count
          )
    ).map(places => {
      const leaves = [];
      places.forEach((own, k) => own.forEach(place => (leaves[place] = others[k].acid)));
      // The copies in the order of the name; that of the central acid is the first one.
      const groups = places.map(own => own.map(place => place + 1));
      groups.splice(at, 0, [0]);
      return join(central.acid, leaves, classWord, elements, groups);
    });
  });
}
/* The structure of acids joined by bridges: `central` with one of `leaves` in place of each -OH. `groups` are the
   words of the name, each with its copies: 0 the central acid, k + 1 the leaf k. */
function join(central, leaves, classWord, elements, groups) {
  const graph = {
      atoms: central.graph.atoms.map((atom, id) => ({ ...atom, id })),
      bonds: central.graph.bonds.map(bond => ({ ...bond }))
    },
    bridgeAtoms = [],
    copies = [
      {
        graph: central.graph,
        atomOf: i => (central.hydroxyls.includes(i) ? undefined : i),
        part: central.part
      }
    ];
  leaves.forEach((leaf, k) => {
    const first = central.hydroxyls[k],
      [hydroxyl] = leaf.hydroxyls,
      map = new Map(),
      own = [first];
    graph.atoms[first].el = elements[0];
    for (const element of elements.slice(1)) {
      const atom = addNameAtom(graph, element);
      graph.atoms[atom].id = atom;
      addNameBond(graph, own.at(-1), atom);
      own.push(atom);
    }
    bridgeAtoms.push(...own);
    leaf.graph.atoms.forEach((atom, i) => {
      if (i === hydroxyl) return;
      map.set(i, graph.atoms.length);
      graph.atoms.push({ ...atom, id: graph.atoms.length });
    });
    // The -OH of the leaf becomes the last atom of the bridge; the stereo references of its atoms
    // follow the renumbering.
    map.set(hydroxyl, own.at(-1));
    for (const [from, to] of map) {
      const { stereo } = leaf.graph.atoms[from];
      if (from !== hydroxyl && stereo?.refs)
        graph.atoms[to].stereo = {
          ...stereo,
          refs: stereo.refs.map(ref => (ref === null || ref === undefined ? ref : map.get(ref)))
        };
    }
    for (const bond of leaf.graph.bonds)
      graph.bonds.push({
        ...bond,
        a: map.get(bond.a),
        b: map.get(bond.b),
        dirFrom: bond.dirFrom === undefined ? undefined : map.get(bond.dirFrom)
      });
    copies.push({
      graph: leaf.graph,
      atomOf: i => (i === hydroxyl ? undefined : map.get(i)),
      part: leaf.part
    });
  });
  reapplyStereodescriptors(graph, copies);
  // The class word is the group -CO-O-CO-: the bridge with the two acyl atoms and their oxygen atoms.
  const classAtoms = new Set(bridgeAtoms),
    others = (atom, order) =>
      graph.bonds
        .filter(bond => bond.o === order && (bond.a === atom || bond.b === atom))
        .map(bond => (bond.a === atom ? bond.b : bond.a));
  for (const acyl of bridgeAtoms.flatMap(atom => others(atom, 1)).filter(atom => !bridgeAtoms.includes(atom)))
    for (const atom of [acyl, ...others(acyl, 2).filter(i => graph.atoms[i].el === 'O')])
      classAtoms.add(atom);
  return composedOf(validateNamedGraph(graph), [
    { text: classWord, atoms: [...classAtoms] },
    ...groups.map(group => ({
      text: copies[group[0]].part,
      copies: group.map(k => ({ graph: copies[k].graph, atomOf: copies[k].atomOf }))
    }))
  ]);
}
