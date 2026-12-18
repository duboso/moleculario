import { extractAcidFragment, extractSubstructure } from './functional-class.js';
import {
  IUPAC_MAX_STEM_LENGTH,
  IUPAC_STEMS,
  MONONUCLEAR_CATION_STEMS,
  ringSystemBondLocant
} from './lexicon.js';
import {
  alkylPrefix,
  alkylidenePrefix,
  aminoPrefix,
  chalcogenylPrefix,
  comparePrefixNames,
  comparePrefixes,
  isPrefix,
  fusedRingPrefix,
  ringSystemPrefix,
  heteroRingPrefix,
  oxyPrefix,
  oxycarbonylPrefix,
  carbamoylPrefix,
  cationylPrefix,
  ringAssemblyPrefix,
  ringPrefix,
  simplePrefix,
  withStereodescriptors,
  ylidenePrefix
} from './name-tree.js';
import {
  classifyHeteromonocycle,
  heteromonocycleNumberingKey,
  hydrogenationSplits
} from './heteromonocycles.js';
import { fusedDoubleBonds, perceiveFusedSystem } from './fused-rings.js';
import { perceiveNamedRingSystem } from './ring-system-hydrides.js';
import { nameFragmentIUPAC } from './naming.js';
import { describeFragment } from './substitutive.js';
import { carboxylicHydroxyls, parseIUPACName } from './parser.js';
import { compareLocantLists, compareNumberingKeys } from './locants.js';
import { stereochemicalDescriptorScore } from './numbering.js';
import {
  collectAlkylAtoms,
  collectConnectedAtoms,
  collectSubstituentAtoms,
  isAcylCarbon,
  isAromaticCarbocycle,
  isCyanoCarbon,
  joinsIdenticalRing,
  substituentRingAtoms,
  substituentRingBonds,
  stereodescriptorsOf,
  isAzidoGroup,
  isIsocyanoGroup,
  isNitroGroup,
  isNitrosoGroup,
  isocyanatePrefixName
} from './perception.js';
import { hydrazinylPrefix, mononuclearylPrefix } from './name-tree.js';
import {
  acylPrefixFromAcidName,
  acidNameFromAcylPrefix,
  acylaminoPrefixFromAmideName,
  acylhydrazidoPrefixFromHydrazideName,
  sulfurAcylPrefixFromAcidName
} from './prefixes.js';
/* P-73.6 (1): a cationic substituent group whose free valence is at its cationic center, a
   heteroatom with one bond more than its standard bonding number (P-73.1.1.1, P-73.1.2), joined by
   a single bond: the name of the cation the group makes with a hydrogen atom in place of the free
   valence, "-io" becoming "-iumil" (azaniumil, trimetilfosfaniumil, N,N-dimetilmetanaminiumil).
   The cation is named by the general rules (an aminium for a nitrogen bonded to carbon, a
   substituted mononuclear cation otherwise). Null when the group is not such a cation, has another
   charged atom, a stereocenter (not carried into the fragment) or a ring through its center (a
   ring cation, "piridin-1-io-1-il", not provided). */
export function cationicPrefix(center, edge, blocked, adj, atoms) {
  const atom = atoms[center],
    stem = MONONUCLEAR_CATION_STEMS[atom.el];
  if (atom.q !== 1 || !stem || edge.o !== 1) return null;
  // Bonded only to carbon atoms, none of them an acyl carbon: a cation bonded to nitrogen is a
  // hydrazinium (piperidin-1-amínio), one on an acyl group an amidium (propanamidium, P-73.1.2.2).
  if (
    adj[center].some(
      item =>
        atoms[item.i].el !== 'H' &&
        (atoms[item.i].el !== 'C' ||
          adj[item.i].some(
            other =>
              other.i !== center && other.o > 1 && ['N', 'O', 'S', 'Se', 'Te'].includes(atoms[other.i].el)
          ))
    )
  )
    return null;
  const side = collectSubstituentAtoms(center, blocked, adj, atoms);
  if (side.some(i => i !== center && (atoms[i].q || 0) !== 0) || side.some(i => atoms[i].stereo)) return null;
  const branches = adj[center].filter(item => !blocked.has(item.i) && atoms[item.i].el !== 'H');
  const reached = branches.map(
    item => new Set(collectConnectedAtoms(item.i, new Set([...blocked, center]), adj, atoms))
  );
  if (
    reached.some((set, i) =>
      reached.slice(0, i).some(previous => [...set].some(index => previous.has(index)))
    )
  )
    return null;
  const heavy = side.filter(i => atoms[i].el !== 'H');
  if (heavy.length === 1) return cationylPrefix(stem + 'io', false);
  const map = new Map(heavy.map((i, k) => [i, k])),
    fragment = {
      atoms: heavy.map((i, k) => ({ el: atoms[i].el, q: atoms[i].q || 0, id: k, x: 0, y: 0, stereo: null })),
      bonds: []
    };
  for (const i of heavy)
    for (const item of adj[i])
      if (map.has(item.i) && i < item.i)
        fragment.bonds.push({ a: map.get(i), b: map.get(item.i), o: item.o });
  const cation = nameFragmentIUPAC(fragment);
  if (!cation || !(cation.endsWith('aminio') || cation.endsWith(stem + 'io'))) return null;
  return cationylPrefix(cation, true);
}
/* Prefixes for heteroatom groups on a saturated acyclic substituent chain: groups that are only
   cited as prefixes (halogens, ethers, sulfides; P-61, P-63.2.2, P-63.2.5) or that rank below the
   principal group (hydroxy, amino and N-alkylamino, sulfanyl). The group must be a tree that
   joins the chain at a single bond and nowhere else (blocked holds the chain and the parent). */
/* P-29.3, P-68: a boron, silicon or phosphorus atom with its standard bonding number as a
   substituent group (silil, trimetilsilil, triclorossilil, dimetilfosfanil, trimetoxissilil): its
   other groups are carbon groups, halogens, hydroxy or alkoxy, cited without locants. */
const MONONUCLEARYL_VALENCE = Object.freeze({ B: 3, Si: 4, P: 3 });
export function describeMononuclearylGroup(center, from, blocked, adj, atoms) {
  const element = atoms[center].el;
  if (!MONONUCLEARYL_VALENCE[element] || atoms[center].q || atoms[center].stereo) return null;
  const bonds = adj[center].reduce((sum, edge) => sum + edge.o, 0),
    hydrogens = Math.max(0, MONONUCLEARYL_VALENCE[element] - bonds);
  if (bonds + hydrogens !== MONONUCLEARYL_VALENCE[element]) return null;
  if (!adj[center].some(edge => edge.i === from && edge.o === 1)) return null;
  const inner = new Set([...blocked, from, center]),
    others = adj[center].filter(edge => edge.i !== from && atoms[edge.i].el !== 'H'),
    prefixes = [],
    reached = [];
  for (const edge of others) {
    if (edge.o !== 1 || inner.has(edge.i)) return null;
    const atom = atoms[edge.i],
      beyond = adj[edge.i].filter(x => x.i !== center && atoms[x.i].el !== 'H');
    let prefix = null;
    if (atom.q) return null;
    if (atom.el === 'C') prefix = describeAlkyl(edge.i, inner, adj, atoms);
    else if (['F', 'Cl', 'Br', 'I'].includes(atom.el) && !beyond.length)
      prefix = simplePrefix({ F: 'fluoro', Cl: 'cloro', Br: 'bromo', I: 'iodo' }[atom.el]);
    // On boron, dihydroxyboranyl or borono (P-68.1): not decided here.
    else if (atom.el === 'O' && !beyond.length && element !== 'B') prefix = simplePrefix('hidroxi');
    // On phosphorus and boron, an alkoxy group makes an ester of their acids (P-67.1, P-68.1).
    else if (
      atom.el === 'O' &&
      element === 'Si' &&
      beyond.length === 1 &&
      beyond[0].o === 1 &&
      atoms[beyond[0].i].el === 'C'
    )
      prefix = oxyPrefix(describeAlkyl(beyond[0].i, new Set([...inner, edge.i]), adj, atoms));
    if (!prefix) return null;
    const side = new Set(collectConnectedAtoms(edge.i, inner, adj, atoms));
    if (reached.some(other => [...side].some(atomIndex => other.has(atomIndex)))) return null;
    reached.push(side);
    prefixes.push(prefix);
  }
  return mononuclearylPrefix(element, prefixes);
}
function heteroSubstituentPrefix(carbon, edge, blocked, adj, atoms) {
  const atom = atoms[edge.i];
  // =O on a substituent carbon is oxo (2-oxoethyl), unless the carbon also bears OH: that is a
  // carboxy group, cited differently.
  if (
    atom.el === 'O' &&
    edge.o === 2 &&
    (atom.q || 0) === 0 &&
    adj[edge.i].filter(item => atoms[item.i].el !== 'H').length === 1
  )
    return adj[carbon].some(
      item =>
        atoms[item.i].el === 'O' &&
        item.o === 1 &&
        adj[item.i].filter(x => atoms[x.i].el !== 'H').length === 1
    )
      ? null
      : simplePrefix('oxo');
  // P-61.3, P-61.4, P-61.5, P-61.9: nitro, azido, nitroso and isocyano.
  if (edge.o === 1 && isNitroGroup(edge.i, carbon, adj, atoms)) return simplePrefix('nitro');
  if (edge.o === 1 && isIsocyanoGroup(edge.i, carbon, adj, atoms)) return simplePrefix('isociano');
  if (atom.q === 1) return cationicPrefix(edge.i, edge, blocked, adj, atoms);
  const mononuclearyl =
    MONONUCLEARYL_VALENCE[atom.el] && describeMononuclearylGroup(edge.i, carbon, blocked, adj, atoms);
  if (mononuclearyl) return mononuclearyl;
  // "(trimetilsilil)oxi".
  if (atom.el === 'O' && edge.o === 1 && !atom.q) {
    const others = adj[edge.i].filter(item => item.i !== carbon && atoms[item.i].el !== 'H');
    if (others.length === 1 && MONONUCLEARYL_VALENCE[atoms[others[0].i].el])
      return oxyPrefix(
        describeMononuclearylGroup(others[0].i, edge.i, new Set([...blocked, carbon]), adj, atoms)
      );
  }
  if (edge.o === 1 && isAzidoGroup(edge.i, carbon, adj, atoms)) return simplePrefix('azido');
  if (edge.o === 1 && isNitrosoGroup(edge.i, carbon, adj, atoms)) return simplePrefix('nitroso');
  const isocyanate = edge.o === 1 && isocyanatePrefixName(edge.i, carbon, adj, atoms);
  if (isocyanate) return simplePrefix(isocyanate);
  if (edge.o !== 1 || (atom.q || 0) !== 0 || atom.stereo) return null;
  const others = adj[edge.i].filter(item => item.i !== carbon && atoms[item.i].el !== 'H');
  if (others.some(item => blocked.has(item.i) || item.o !== 1 || atoms[item.i].el !== 'C')) return null;
  const inner = new Set([...blocked, edge.i]),
    names = others.map(item => describeAlkyl(item.i, inner, adj, atoms));
  if (names.some(name => !name)) return null;
  // Distinct carbon branches of one heteroatom must not meet again (that would be a ring).
  const reached = others.map(item => new Set(collectConnectedAtoms(item.i, inner, adj, atoms)));
  if (
    reached.some((set, i) =>
      reached.slice(0, i).some(previous => [...set].some(index => previous.has(index)))
    )
  )
    return null;
  const halogen = { F: 'fluoro', Cl: 'cloro', Br: 'bromo', I: 'iodo' }[atom.el];
  if (halogen) return others.length ? null : simplePrefix(halogen);
  if (atom.el === 'O')
    return others.length === 0 ? simplePrefix('hidroxi') : others.length === 1 ? oxyPrefix(names[0]) : null;
  if (atom.el === 'S')
    return others.length === 0
      ? simplePrefix('sulfanil')
      : others.length === 1
        ? chalcogenylPrefix(names[0], 'sulfanil')
        : null;
  if (atom.el === 'N') {
    // P-66.1.1.4.4: an N-acyl amino group is an acylamido prefix (N-alkyl acylamido not provided yet).
    const acyl = others.filter(item => isAcylCarbon(item.i, inner, adj, atoms));
    if (acyl.length) return others.length === 1 ? acylaminoPrefixFromAcyl(names[0]) : null;
    return aminoPrefix(names);
  }
  return null;
}
/* P-29.2/P-32.1: a monocyclic carbocycle substituent, phenyl or cycloalkyl, numbered from its free
   valence (locant 1) to give lowest locants to its prefixes, then (P-31.1.4.3.4) the lowest locant
   to the prefix cited first. label(ringAtom,edge,ringSet) names each exocyclic group. `bond` is
   the order of the free valence: 2 for a ring "-ilideno" group (P-29.2: ciclo-hexilideno), whose
   atom has no ring double bond and may take indicated or added hydrogen (P-31.1.4.2.4). */
export function describeRingSubstituent(root, blocked, adj, atoms, label = null, bond = 1) {
  const group = describeRingGroupOf(root, blocked, adj, atoms, label, bond);
  return bond === 2 ? ylidenePrefix(group) : group;
}
function describeRingGroupOf(root, blocked, adj, atoms, label, bond) {
  if (!['C', 'N'].includes(atoms[root].el) || (atoms[root].q || 0) !== 0) return null;
  const cyclic = substituentRingBonds(root, blocked, adj, atoms);
  if (!cyclic.atoms.has(root)) return null;
  const ring = [root],
    ringSet = new Set([root]);
  for (let p = 0; p < ring.length; p++)
    for (const edge of adj[ring[p]])
      if (cyclic.has(ring[p], edge.i) && !ringSet.has(edge.i)) {
        ringSet.add(edge.i);
        ring.push(edge.i);
      }
  if (ring.some(i => !['C', 'O', 'S', 'N'].includes(atoms[i].el) || (atoms[i].q || 0) !== 0)) return null;
  // P-28, P-29.3: a ring system joined by a single bond to another ring forms a ring assembly group
  // with it when the two are identical (the group is then described as a fragment of its own).
  if (
    bond === 1 &&
    ring.some(atom =>
      adj[atom].some(edge => edge.o === 1 && !ringSet.has(edge.i) && cyclic.atoms.has(edge.i))
    )
  ) {
    const assembly = describeRingAssemblyGroup(root, blocked, adj, atoms);
    if (assembly !== undefined) return assembly;
  }
  // A polycyclic system: a fused one (P-25) when it has a fusion name, a von Baeyer one (P-23)
  // otherwise (P-52.2.4.3).
  if (ring.some(i => adj[i].filter(edge => ringSet.has(edge.i)).length !== 2)) {
    const fused = describeFusedRingSubstituent(root, ringSet, blocked, adj, atoms, label, bond);
    return fused === undefined
      ? describeRingSystemSubstituent(root, ringSet, blocked, adj, atoms, label, bond)
      : fused;
  }
  if (ring.some(i => atoms[i].el !== 'C'))
    return describeHeteroRingSubstituent(root, ringSet, blocked, adj, atoms, label, bond);
  const size = ring.length,
    aromatic = isAromaticCarbocycle(ring, adj, atoms),
    saturated = ring.every(i => adj[i].every(edge => !ringSet.has(edge.i) || edge.o === 1));
  // Phenyl, or a saturated cycloalkyl group; other rings are not provided yet.
  const phenyl = aromatic && size === 6;
  if (!phenyl && !(saturated && IUPAC_STEMS[size])) return null;
  const exclude = new Set([...blocked, ...ring]);
  // P-28.1: a benzene ring joined directly to another benzene ring forms a biphenylyl group with
  // it; assemblies of more rings (terphenylyl) are not provided.
  const partners = ring.flatMap(atom =>
    adj[atom]
      .filter(edge => !exclude.has(edge.i) && joinsIdenticalRing(atom, edge.i, adj, atoms))
      .map(edge => ({ junction: atom, other: edge.i }))
  );
  // Identical rings left here form an assembly not provided (not one named by
  // describeRingAssemblyGroup).
  if (partners.length) return null;
  const nameExocyclic =
    label ||
    ((ringAtom, edge) =>
      atoms[edge.i].el === 'C'
        ? edge.o === 1
          ? describeAlkyl(edge.i, exclude, adj, atoms)
          : null
        : heteroSubstituentPrefix(ringAtom, edge, exclude, adj, atoms));
  const centers = ringStereocenters(ring, atoms);
  if (!centers) return null;
  const choices = [];
  for (const first of adj[root].filter(edge => ringSet.has(edge.i))) {
    const order = [root];
    let prev = root,
      cur = first.i;
    while (cur !== root && order.length < size) {
      order.push(cur);
      const next = adj[cur].find(edge => ringSet.has(edge.i) && edge.i !== prev);
      if (!next) break;
      prev = cur;
      cur = next.i;
    }
    if (order.length !== size) continue;
    const entries = [];
    let valid = true;
    for (let k = 0; k < size && valid; k++)
      for (const edge of adj[order[k]])
        if (!exclude.has(edge.i) && atoms[edge.i].el !== 'H') {
          const name = joinsIdenticalRing(order[k], edge.i, adj, atoms)
            ? null
            : nameExocyclic(order[k], edge, ringSet);
          if (!name) {
            valid = false;
            break;
          }
          entries.push({ prefix: name, loc: k + 1 });
        }
    if (!valid) continue;
    const locants = entries.map(entry => entry.loc).sort((a, b) => a - b);
    const citationOrder = entries
      .slice()
      .sort((a, b) => comparePrefixes(a.prefix, b.prefix) || a.loc - b.loc)
      .map(entry => entry.loc);
    const stereo = locatedStereodescriptors(centers, atom => order.indexOf(atom) + 1);
    choices.push({ entries, stereo, score: [locants, citationOrder, stereochemicalDescriptorScore(stereo)] });
  }
  if (!choices.length) return null;
  choices.sort((a, b) => compareNumberingKeys(a.score, b.score));
  return withStereodescriptors(ringPrefix(size, phenyl, choices[0].entries), choices[0].stereo);
}
/* P-29.3, P-32.2.1, P-25: a fused ring system as a substituent (naftalen-2-il, 1H-indol-3-il,
   1,2,3,4-tetra-hidronaftalen-1-il), numbered by its template (fused-rings.js); among the
   numberings the template admits, indicated hydrogen goes to the free valence when it can, and the
   lowest locants go to indicated hydrogen, then to the free valence, added hydrogen, hydro prefixes, the prefixes together and the prefix cited first
   (P-31.1.4). A free valence on a fusion atom takes added hydrogen (naphthalen-4a(2H)-yl,
   P-58.2.2). Undefined when the system has no fusion name, null when it has one but the
   substituent cannot be named. */
function describeFusedRingSubstituent(root, ringSet, blocked, adj, atoms, label, bond) {
  const fused = perceiveFusedSystem(
    ringSet,
    atom => adj[atom].filter(edge => ringSet.has(edge.i)),
    atom => atoms[atom].el
  );
  if (!fused) return undefined;
  const { template, saturated } = fused,
    exocyclic = exocyclicRingPrefixes(ringSet, blocked, adj, atoms, label),
    centers = ringStereocenters(ringSet, atoms);
  if (!exocyclic || !centers) return null;
  let best = null;
  for (const path of fused.numberings) {
    const locant = atom => template.locants[path.indexOf(atom)],
      attachment = locant(root),
      exo = bond === 2 || template.neighbors[path.indexOf(root)].length > 2 ? [attachment] : [],
      splits = hydrogenationSplits(
        path.filter(atom => saturated.has(atom)).map(locant),
        exo,
        template.indicatedCount,
        locants => Boolean(fusedDoubleBonds(template, locants))
      ),
      // Indicated hydrogen at the free valence when it can be (P-66.2.2:
      // 1,3-dioxo-1,3-dihydro-2H-isoindol-2-yl).
      hydrogenation = splits.find(split => split.indicated.includes(attachment)) ?? splits[0];
    if (!hydrogenation) continue;
    const entries = exocyclic.map(item => ({ prefix: item.prefix, loc: locant(item.atom) })),
      stereo = locatedStereodescriptors(centers, locant),
      key = [
        hydrogenation.indicated,
        [attachment],
        hydrogenation.added,
        hydrogenation.hydro,
        entries.map(entry => entry.loc).sort((a, b) => a - b),
        entries
          .slice()
          .sort((a, b) => comparePrefixes(a.prefix, b.prefix) || a.loc - b.loc)
          .map(entry => entry.loc),
        stereochemicalDescriptorScore(stereo)
      ];
    if (!best || compareNumberingKeys(key, best.key) < 0)
      best = { key, attachment, hydrogenation, entries, stereo };
  }
  if (!best) return null;
  return withStereodescriptors(
    fusedRingPrefix(
      {
        name: template.name,
        ...best.hydrogenation,
        saturated: saturated.size === template.able.length
      },
      best.attachment,
      best.entries
    ),
    best.stereo
  );
}
/* The groups on the atoms of a ring system named as a substituent, [{atom, prefix}], or null
   when one has no prefix. `label` (ringAtom, edge, ringSet) names them when given. */
function exocyclicRingPrefixes(ringSet, blocked, adj, atoms, label) {
  const exclude = new Set([...blocked, ...ringSet]),
    nameExocyclic =
      label ||
      ((ringAtom, edge) =>
        atoms[edge.i].el === 'C'
          ? edge.o === 1
            ? describeAlkyl(edge.i, exclude, adj, atoms)
            : null
          : heteroSubstituentPrefix(ringAtom, edge, exclude, adj, atoms));
  const exocyclic = [];
  for (const atom of ringSet)
    for (const edge of adj[atom])
      if (!exclude.has(edge.i) && atoms[edge.i].el !== 'H') {
        const prefix = joinsIdenticalRing(atom, edge.i, adj, atoms)
          ? null
          : nameExocyclic(atom, edge, ringSet);
        if (!prefix) return null;
        exocyclic.push({ atom, prefix });
      }
  return exocyclic;
}
/* P-23, P-24, P-29.3, P-32.1.3: a von Baeyer or spiro system as a substituent
   (biciclo[2.2.1]heptan-2-il, biciclo[2.2.2]oct-5-en-2-il, espiro[4.5]decan-8-il), numbered by its
   descriptor and heteroatoms (ring-system-hydrides.js); among
   the numberings these admit, as few compound locants as possible go to the multiple bonds
   (P-31.1.4.2.4: biciclo[4.2.0]oct-1(8)-en-3-il), then the lowest locants to the free valence, the
   multiple bonds, the prefixes
   together and the prefix cited first (P-31.1.4). */
function describeRingSystemSubstituent(root, ringSet, blocked, adj, atoms, label, bond) {
  const system = perceiveNamedRingSystem(
    ringSet,
    atom => adj[atom].filter(edge => ringSet.has(edge.i)).map(edge => edge.i),
    atom => atoms[atom].el
  );
  if (!system) return null;
  const exocyclic = exocyclicRingPrefixes(ringSet, blocked, adj, atoms, label),
    centers = ringStereocenters(ringSet, atoms);
  if (!exocyclic || !centers) return null;
  let best = null;
  for (const path of system.numberings) {
    const locant = atom => path.indexOf(atom) + 1,
      doubles = [],
      triples = [];
    let compound = 0;
    for (const [a, b] of system.bonds) {
      const order = adj[path[a]].find(edge => edge.i === path[b]).o;
      if (order === 1) continue;
      if (order !== 2 && order !== 3) return null;
      if (b !== a + 1) compound++;
      (order === 2 ? doubles : triples).push(ringSystemBondLocant(a + 1, b + 1));
    }
    const entries = exocyclic.map(item => ({ prefix: item.prefix, loc: locant(item.atom) })),
      stereo = locatedStereodescriptors(centers, locant),
      key = [
        [compound],
        [locant(root)],
        [...doubles, ...triples].sort((x, y) => x - y),
        doubles,
        entries.map(entry => entry.loc).sort((x, y) => x - y),
        entries
          .slice()
          .sort((x, y) => comparePrefixes(x.prefix, y.prefix) || x.loc - y.loc)
          .map(entry => entry.loc),
        stereochemicalDescriptorScore(stereo)
      ];
    if (!best || compareNumberingKeys(key, best.key) < 0)
      best = { key, compound, attachment: locant(root), doubles, triples, entries, stereo };
  }
  if (!best) return null;
  return withStereodescriptors(
    ringSystemPrefix(system, best.attachment, best.doubles, best.triples, best.entries),
    best.stereo
  );
}
/* P-29.3, P-32.2.1: a heteromonocycle substituent (piridin-2-il, 1H-pirrol-1-il, oxolan-2-il),
   numbered by its heteroatoms (Hantzsch–Widman numbering), then with the lowest locants for
   indicated hydrogen, for the free valence, for its prefixes, and for the prefix cited first. */
function describeHeteroRingSubstituent(root, ringSet, blocked, adj, atoms, label, bond) {
  const ring = [root];
  for (let prev = -1, cur = root; ring.length < ringSet.size;) {
    const next = adj[cur].find(edge => ringSet.has(edge.i) && edge.i !== prev && edge.i !== root);
    if (!next) return null;
    prev = cur;
    cur = next.i;
    ring.push(cur);
  }
  const size = ring.length,
    kind = classifyHeteromonocycle(
      ring.map(i => atoms[i].el),
      ring.map((atom, k) => adj[atom].find(edge => edge.i === ring[(k + 1) % size])?.o ?? 0)
    );
  // A partially hydrogenated ring as a substituent (dihydropyridinyl) is not provided.
  if (!kind || kind.partial) return null;
  const indicated = new Set(ring.filter((_, k) => kind.indicated[k]));
  // A double free valence on a mancude ring takes the indicated hydrogen (4H-piran-4-ilideno).
  if (bond === 2 && kind.mancude && !indicated.has(root)) return null;
  const exclude = new Set([...blocked, ...ring]),
    nameExocyclic =
      label ||
      ((ringAtom, edge) =>
        atoms[edge.i].el === 'C'
          ? edge.o === 1
            ? describeAlkyl(edge.i, exclude, adj, atoms)
            : null
          : heteroSubstituentPrefix(ringAtom, edge, exclude, adj, atoms));
  const exocyclic = [];
  for (const atom of ring)
    for (const edge of adj[atom])
      if (!exclude.has(edge.i) && atoms[edge.i].el !== 'H') {
        const prefix = joinsIdenticalRing(atom, edge.i, adj, atoms)
          ? null
          : nameExocyclic(atom, edge, ringSet);
        if (!prefix) return null;
        exocyclic.push({ atom, prefix });
      }
  const centers = ringStereocenters(ring, atoms);
  if (!centers) return null;
  let best = null;
  for (let start = 0; start < size; start++)
    for (const direction of [1, -1]) {
      const path = Array.from({ length: size }, (_, j) => ring[(start + direction * j + 2 * size) % size]),
        locant = atom => path.indexOf(atom) + 1,
        entries = exocyclic.map(item => ({ prefix: item.prefix, loc: locant(item.atom) })),
        stereo = locatedStereodescriptors(centers, locant),
        key = [
          ...heteromonocycleNumberingKey(
            path.map(i => atoms[i].el),
            path.map(i => indicated.has(i))
          ),
          [locant(root)],
          entries.map(entry => entry.loc).sort((a, b) => a - b),
          entries
            .slice()
            .sort((a, b) => comparePrefixes(a.prefix, b.prefix) || a.loc - b.loc)
            .map(entry => entry.loc),
          stereochemicalDescriptorScore(stereo)
        ];
      if (!best || compareNumberingKeys(key, best.key) < 0) best = { key, path, entries, stereo };
    }
  return withStereodescriptors(
    heteroRingPrefix(
      {
        elements: best.path.map(i => atoms[i].el),
        indicated: best.path.flatMap((i, k) => (indicated.has(i) ? [k + 1] : [])),
        mancude: kind.mancude
      },
      best.path.indexOf(root) + 1,
      best.entries
    ),
    best.stereo
  );
}
/* P-65.1.7: a substituent attached through a carbonyl carbon (bearing no other heteroatom) is an acyl
   group, named from its acid: -oic acid → -oyl, -carboxylic acid → -carbonyl (benzoyl). */
function describeAcylSubstituent(start, blocked, adj, atoms) {
  const side = collectConnectedAtoms(start, blocked, adj, atoms),
    sideSet = new Set(side);
  if (side.some(i => atoms[i].stereo)) return null;
  const map = new Map(side.map((old, i) => [old, i])),
    fragment = {
      atoms: side.map((old, i) => ({
        el: atoms[old].el,
        q: atoms[old].q || 0,
        id: i,
        x: 0,
        y: 0,
        stereo: null
      })),
      bonds: []
    };
  for (const old of side)
    for (const edge of adj[old])
      if (sideSet.has(edge.i) && old < edge.i)
        fragment.bonds.push({ a: map.get(old), b: map.get(edge.i), o: edge.o });
  const hydroxyl = fragment.atoms.length;
  fragment.atoms.push({ el: 'O', q: 0, id: hydroxyl, x: 0, y: 0, stereo: null });
  fragment.bonds.push({ a: map.get(start), b: hydroxyl, o: 1 });
  const acidName = nameFragmentIUPAC(fragment);
  return acidName ? acylPrefixFromAcidName(acidName) : null;
}
/* A one-carbon group -CO-X, X a heteroatom, as the prefix of its class (the carbon cannot be part
   of a chain, P-65.1.2.3): carboxy, alkoxycarbonyl (P-65.6.3.2.3), carbamoyl and its N-substituted
   forms (P-66.1.1.4.3), carbonohalidoyl (P-65.5.3). Null when such a group has no prefix here;
   undefined when the carbon is not such a group. */
const CARBONOHALIDOYL = Object.freeze({
  F: 'carbonofluoridoil',
  Cl: 'carbonocloridoil',
  Br: 'carbonobromidoil',
  I: 'carbonoiodidoil'
});
function describeCarbonylGroup(start, blocked, adj, atoms) {
  if (atoms[start].el !== 'C' || (atoms[start].q || 0) !== 0) return undefined;
  const heavy = i => adj[i].filter(edge => atoms[edge.i].el !== 'H'),
    others = heavy(start).filter(edge => !blocked.has(edge.i)),
    oxo = others.filter(
      edge => atoms[edge.i].el === 'O' && edge.o === 2 && heavy(edge.i).length === 1 && !atoms[edge.i].q
    ),
    rest = others.filter(edge => !oxo.includes(edge));
  if (heavy(start).length - others.length !== 1 || oxo.length !== 1 || rest.length !== 1) return undefined;
  const [{ i: hetero, o: order }] = rest,
    element = atoms[hetero].el;
  if (element === 'C' || order !== 1) return undefined;
  if ((atoms[hetero].q || 0) !== 0) return null;
  const inner = new Set([...blocked, start, hetero]),
    beyond = heavy(hetero).filter(edge => edge.i !== start);
  // P-66.3.2.1: -CO-NH-NH2 is hydrazinecarbonyl (2-(hidrazinacarbonil)benzeno-1-sulfônico); with
  // substituents on its nitrogen atoms, not provided.
  if (element === 'N' && beyond.some(edge => atoms[edge.i].el === 'N'))
    return beyond.length === 1 &&
      beyond[0].o === 1 &&
      !atoms[beyond[0].i].q &&
      heavy(beyond[0].i).length === 1
      ? simplePrefix('hidrazinacarbonil')
      : null;
  if (
    beyond.some(edge => edge.o !== 1 || atoms[edge.i].el !== 'C' || isAcylCarbon(edge.i, inner, adj, atoms))
  )
    return null;
  const groups = beyond.map(edge => describeAlkyl(edge.i, inner, adj, atoms));
  if (groups.some(group => !group)) return null;
  if (element === 'O')
    return groups.length === 0
      ? simplePrefix('carboxi')
      : groups.length === 1
        ? oxycarbonylPrefix(oxyPrefix(groups[0]))
        : null;
  if (element === 'N') {
    // Branches of one nitrogen must not meet again (that would be a ring).
    const sides = beyond.map(edge => new Set(collectConnectedAtoms(edge.i, inner, adj, atoms)));
    if (sides.length === 2 && [...sides[0]].some(atom => sides[1].has(atom))) return null;
    return carbamoylPrefix(groups);
  }
  return CARBONOHALIDOYL[element] && !groups.length ? simplePrefix(CARBONOHALIDOYL[element]) : null;
}
/* A candidate chain of an alkyl group numbered by `order`: its unsaturation, the locant of the free
   valence and where its branches are. Null when a branch can never be named (a heteroatom that is
   not a recognized group). */
function alkylChainCandidate(order, start, blocked, adj, atoms, groupSet, heteroLabels) {
  const parentSet = new Set(order),
    sides = [];
  for (let loc = 0; loc < order.length; loc++)
    for (const edge of adj[order[loc]]) {
      if (parentSet.has(edge.i) || blocked.has(edge.i) || atoms[edge.i].el === 'H') continue;
      if (heteroLabels.has(edge.i)) sides.push({ loc: loc + 1, prefix: heteroLabels.get(edge.i) });
      else if (groupSet.has(edge.i) && atoms[edge.i].el === 'C') sides.push({ loc: loc + 1, root: edge.i });
      else return null;
    }
  const doubles = [],
    triples = [];
  for (let loc = 1; loc < order.length; loc++) {
    const bondOrder = adj[order[loc - 1]].find(edge => edge.i === order[loc]).o;
    if (bondOrder === 2) doubles.push(loc);
    else if (bondOrder === 3) triples.push(loc);
  }
  return {
    order,
    sides,
    locants: sides.map(side => side.loc).sort((a, b) => a - b),
    doubles,
    triples,
    multiple: [...doubles, ...triples].sort((a, b) => a - b),
    attachment: order.indexOf(start) + 1
  };
}
/* Names the branches of a candidate chain (each a substituent of the chain, named the same way).
   False when one of them cannot be named. */
function nameAlkylChainBranches(candidate, blocked, adj, atoms) {
  if (candidate.branches) return true;
  const inner = new Set([...blocked, ...candidate.order]),
    branches = [];
  for (const side of candidate.sides) {
    const prefix = side.prefix || describeAlkyl(side.root, inner, adj, atoms);
    if (!prefix) return false;
    branches.push({ loc: side.loc, prefix });
  }
  candidate.branches = branches;
  candidate.branchNames = branches.map(branch => branch.prefix.text).sort(comparePrefixNames);
  return true;
}
/* Chain selection and numbering criteria that need only the shape of the chain (see describeAlkyl). */
function compareAlkylChainsByStructure(left, right) {
  return (
    right.order.length - left.order.length ||
    right.multiple.length - left.multiple.length ||
    right.doubles.length - left.doubles.length ||
    right.sides.length - left.sides.length ||
    left.attachment - right.attachment ||
    compareLocantLists(left.multiple, right.multiple) ||
    compareLocantLists(left.doubles, right.doubles) ||
    compareLocantLists(left.locants, right.locants)
  );
}
/* The remaining criteria, between chains equal on the structural ones: the branch prefixes in
   alphanumerical order (P-31.1.4.3.4), then the atoms themselves, for a deterministic choice. */
function compareAlkylChainsByBranchNames(left, right) {
  return (
    left.branchNames
      .map((name, index) => comparePrefixNames(name, right.branchNames[index] || ''))
      .find(difference => difference) || compareLocantLists(left.order, right.order)
  );
}
/* Names a carbon substituent: an acyclic chain (P-29.2) whose branches may be rings or heteroatom
   groups, or a ring itself when the free valence is on a ring atom. `blocked` holds the atoms on the
   parent's side. The same group is described many times while parents and numberings are compared,
   so each description is kept for the structure (`adj`, `atoms`), which is never changed once built. */
const ALKYL_DESCRIPTIONS = new WeakMap();
export function describeAlkyl(start, blocked, adj, atoms) {
  let byAtoms = ALKYL_DESCRIPTIONS.get(adj);
  if (!byAtoms) ALKYL_DESCRIPTIONS.set(adj, (byAtoms = new WeakMap()));
  let descriptions = byAtoms.get(atoms);
  if (!descriptions) byAtoms.set(atoms, (descriptions = new Map()));
  const key = start + '|' + [...blocked].sort((a, b) => a - b).join(',');
  if (!descriptions.has(key)) descriptions.set(key, describeCarbonSubstituent(start, blocked, adj, atoms));
  return descriptions.get(key);
}
/* A carbon atom of a carboxy group, -COOH, its oxygen atoms terminal and uncharged, bonded to one
   other carbon atom. */
function isCarboxyCarbon(carbon, adj, atoms) {
  if (atoms[carbon].el !== 'C' || atoms[carbon].q) return false;
  const heavy = i => adj[i].filter(edge => atoms[edge.i].el !== 'H'),
    own = heavy(carbon),
    terminalO = order =>
      own.filter(
        edge => edge.o === order && atoms[edge.i].el === 'O' && !atoms[edge.i].q && heavy(edge.i).length === 1
      ).length;
  return (
    own.length === 3 &&
    terminalO(2) === 1 &&
    terminalO(1) === 1 &&
    own.filter(edge => atoms[edge.i].el === 'C' && edge.o === 1).length === 1
  );
}
function describeCarbonSubstituent(start, blocked, adj, atoms) {
  if (isCyanoCarbon(start, adj, atoms))
    return adj[start].filter(edge => blocked.has(edge.i) && atoms[edge.i].el !== 'H').length === 1
      ? simplePrefix('ciano')
      : null;
  const carbonyl = describeCarbonylGroup(start, blocked, adj, atoms);
  if (carbonyl !== undefined) return carbonyl;
  if (isAcylCarbon(start, blocked, adj, atoms)) return describeAcylSubstituent(start, blocked, adj, atoms);
  const cyclic = substituentRingAtoms(start, blocked, adj, atoms);
  if (cyclic.has(start)) return describeRingSubstituent(start, blocked, adj, atoms);
  // A cyano or carboxy carbon is not part of the chain: its group is a prefix (P-65.1.2.3,
  // P-66.5.1.1.4): (2-cianoetil), (carboximetil).
  const cyano = new Set(
    collectAlkylAtoms(start, new Set([...blocked, ...cyclic]), adj, atoms).filter(
      i => i !== start && (isCyanoCarbon(i, adj, atoms) || isCarboxyCarbon(i, adj, atoms))
    )
  );
  const group = collectAlkylAtoms(start, new Set([...blocked, ...cyclic, ...cyano]), adj, atoms);
  const parentAttachments = adj[start].filter(e => blocked.has(e.i) && atoms[e.i].el !== 'H');
  if (
    parentAttachments.length !== 1 ||
    group.some(u => u !== start && adj[u].some(e => blocked.has(e.i) && atoms[e.i].el !== 'H'))
  )
    return null;
  if (
    !group.length ||
    group.length > IUPAC_MAX_STEM_LENGTH ||
    group.some(atom => atoms[atom].el !== 'C' || (atoms[atom].q || 0) !== 0)
  )
    return null;
  const groupSet = new Set(group),
    groupAdj = new Map(group.map(atom => [atom, []])),
    heteroLabels = new Map();
  let edgeCount = 0;
  const heteroBlocked = new Set([...blocked, ...group]);
  for (const atom of group)
    for (const edge of adj[atom]) {
      if (atoms[edge.i].el === 'H' || blocked.has(edge.i)) continue;
      if (!groupSet.has(edge.i)) {
        const label = cyano.has(edge.i)
          ? edge.o === 1
            ? simplePrefix(isCarboxyCarbon(edge.i, adj, atoms) ? 'carboxi' : 'ciano')
            : null
          : cyclic.has(edge.i)
            ? edge.o === 1
              ? describeRingSubstituent(edge.i, heteroBlocked, adj, atoms)
              : null
            : heteroSubstituentPrefix(atom, edge, heteroBlocked, adj, atoms);
        if (!label) return null;
        heteroLabels.set(edge.i, label);
        continue;
      }
      if (edge.o !== 1 && edge.o !== 2 && edge.o !== 3) return null;
      if (atom < edge.i) {
        edgeCount++;
        groupAdj.get(atom).push(edge.i);
        groupAdj.get(edge.i).push(atom);
      }
    }
  if (edgeCount !== group.length - 1) return null;
  const leaves = group.filter(atom => groupAdj.get(atom).length <= 1),
    treePath = (from, to) => {
      const previous = new Map([[from, -1]]),
        todo = [from];
      for (let p = 0; p < todo.length; p++) {
        const atom = todo[p];
        if (atom === to) break;
        for (const next of groupAdj.get(atom))
          if (!previous.has(next)) {
            previous.set(next, atom);
            todo.push(next);
          }
      }
      if (!previous.has(to)) return null;
      const path = [];
      for (let atom = to; atom !== -1; atom = previous.get(atom)) path.push(atom);
      return path.reverse();
    };
  // Candidate chains: each path between two leaves of the group through the free valence, read in
  // both directions. Its branches are located without naming them.
  const candidates = [],
    seenPaths = new Set();
  for (let i = 0; i < leaves.length; i++)
    for (let j = i; j < leaves.length; j++) {
      const path = treePath(leaves[i], leaves[j]);
      if (!path || !path.includes(start)) continue;
      const pathKey = path.join(',');
      if (seenPaths.has(pathKey)) continue;
      seenPaths.add(pathKey);
      for (const order of path.length === 1 ? [path] : [path, path.slice().reverse()]) {
        const candidate = alkylChainCandidate(order, start, blocked, adj, atoms, groupSet, heteroLabels);
        if (candidate) candidates.push(candidate);
      }
    }
  // The chain of a substituent group is chosen and numbered like a parent chain: length, then
  // number of multiple bonds and of double bonds (P-44.3); the free valence takes the lowest
  // locant (P-29.2), then multiple bonds together and double bonds (P-31.1.4.2.4), then prefixes.
  // Every criterion but the last two needs only where the branches are, so the branches are named
  // only for the candidates that are best on those criteria: if none of them can be named, the
  // next best ones are tried.
  candidates.sort(compareAlkylChainsByStructure);
  let chosen = null;
  for (let first = 0; first < candidates.length && !chosen;) {
    let next = first + 1;
    while (next < candidates.length && !compareAlkylChainsByStructure(candidates[first], candidates[next]))
      next++;
    const named = candidates
      .slice(first, next)
      .filter(candidate => nameAlkylChainBranches(candidate, blocked, adj, atoms));
    chosen = named.sort(compareAlkylChainsByBranchNames)[0] || null;
    first = next;
  }
  if (!chosen) return null;
  const stereo = chainStereodescriptors(chosen.order, atoms);
  return (
    stereo &&
    alkylPrefix(
      chosen.order.length,
      chosen.attachment,
      chosen.branches,
      chosen.doubles,
      chosen.triples,
      stereo
    )
  );
}
/* The stereodescriptors of a substituent chain, numbered by `order` (P-93.5): R/S of its
   stereogenic centers and E/Z of its double bonds, computed in the whole molecule. Null when a
   marked center cannot be described. */
function chainStereodescriptors(order, atoms) {
  const source = stereodescriptorsOf(atoms),
    stereo = [];
  for (const [index, atom] of order.entries()) {
    const kind = source.tetra(atom);
    if (kind === undefined) return null;
    if (kind) stereo.push({ loc: index + 1, kind });
  }
  for (let loc = 1; loc < order.length; loc++) {
    const kind = source.double(order[loc - 1], order[loc]);
    if (kind) stereo.push({ loc, kind });
  }
  return stereo;
}
/* P-93.5: the R/S descriptors of the marked stereogenic atoms of a ring substituent, computed in
   the whole molecule: [{atom, kind}], or null when a marked center cannot be described. A marked
   center whose ligands are equivalent is not stereogenic and takes no descriptor. Ring double
   bonds take none in the rings provided (fewer than eight atoms, P-93.5.1.4.1); a larger ring with
   a described double bond fails the read-back check. */
function ringStereocenters(ringAtoms, atoms) {
  const source = stereodescriptorsOf(atoms),
    centers = [];
  for (const atom of ringAtoms) {
    const kind = source.tetra(atom);
    if (kind === undefined) return null;
    if (kind) centers.push({ atom, kind });
  }
  return centers;
}
/* The descriptors of `centers` at their locants in one numbering. */
const locatedStereodescriptors = (centers, locant) =>
  centers.map(({ atom, kind }) => ({ loc: locant(atom), kind }));
/* P-29.3.2: an exocyclic double bond is represented by a carbon-only alkylidene prefix. */
export function describeAlkylidene(start, parent, blocked, adj, atoms) {
  if (atoms[start]?.el !== 'C') return null;
  const parentEdges = adj[start].filter(edge => edge.i === parent);
  if (parentEdges.length !== 1 || parentEdges[0].o !== 2) return null;
  const group = collectAlkylAtoms(start, blocked, adj, atoms),
    groupSet = new Set(group);
  if (!group.length || group.length > IUPAC_MAX_STEM_LENGTH) return null;
  const groupAdj = new Map(group.map(atom => [atom, []]));
  let internalEdges = 0;
  for (const atom of group)
    for (const edge of adj[atom]) {
      if (atoms[edge.i].el === 'H') continue;
      if (groupSet.has(edge.i)) {
        if (edge.o !== 1) return null;
        if (atom < edge.i) {
          internalEdges++;
          groupAdj.get(atom).push(edge.i);
          groupAdj.get(edge.i).push(atom);
        }
      } else if (atom !== start || edge.i !== parent || edge.o !== 2) return null;
    }
  if (internalEdges !== group.length - 1 || group.some(atom => groupAdj.get(atom).length > 2)) return null;
  const ends = group.length === 1 ? [start] : group.filter(atom => groupAdj.get(atom).length === 1);
  if (group.length > 1 && ends.length !== 2) return null;
  const chain = [ends[0]];
  let previous = -1;
  while (chain.length < group.length) {
    const current = chain.at(-1),
      next = groupAdj.get(current).find(atom => atom !== previous);
    if (next === undefined) return null;
    previous = current;
    chain.push(next);
  }
  if (chain.at(-1) !== ends.at(-1)) return null;
  // The lower of the two locants of the free valence, counted from either end (butan-2-ilideno).
  const locant = Math.min(chain.indexOf(start) + 1, group.length - chain.indexOf(start));
  return alkylidenePrefix(group.length, locant);
}

/* Names the substituent prefixes attached to the parent of a substitutive name: for each bond from
   a parent atom to a non-parent atom, externalLabel gives the prefix that describes everything on
   that side (P-29, P-6x), or null when it cannot be named. isDetachablePrefix tells whether a
   group on a principal-group center is a prefix rather than part of the suffix. The labeler
   reads the principal group and parent as they stand when called. */
export function createPrefixLabeler(view, groups, principal, parent) {
  const { input, idx, atoms, adj, edges, hydrogenCount } = view,
    { carbonyls } = groups;
  const sulfurAcylPrefixCache = new Map(),
    acylaminoPrefixCache = new Map(),
    // Every principal group of the structure: the parent chosen later keeps only its own in
    // principal.centers.
    principalCenters = new Set(principal.allCenters ?? principal.centers ?? []);
  /* P-29.2/P-32.1: a monocyclic carbocycle attached to the parent is phenyl or cycloalkyl, numbered
     from the free valence (locant 1) to give the lowest locants to its prefixes. */
  function describeRingGroup(root, path, bond = 1) {
    if (!parent.sideRingCore || !parent.sideRingCore.includes(root)) return null;
    return describeRingSubstituent(
      root,
      new Set(path),
      adj,
      atoms,
      (ringAtom, edge, ringSet) => externalLabel(ringAtom, edge, [...path, ...ringSet]),
      bond
    );
  }
  function sulfurAcylPrefix(root, sulfur, oxoCount, path, alkylName) {
    const key = sulfur + ':' + root + ':' + oxoCount;
    if (sulfurAcylPrefixCache.has(key)) return sulfurAcylPrefixCache.get(key);
    const acylSuffix = oxoCount === 1 ? 'sulfinil' : 'sulfonil',
      side = new Set(collectSubstituentAtoms(root, new Set([...path, sulfur]), adj, atoms));
    const oxoAtoms = adj[sulfur]
      .filter(edge => atoms[edge.i].el === 'O' && edge.o >= 1.75)
      .map(edge => edge.i);
    side.add(sulfur);
    for (const oxygen of oxoAtoms) side.add(oxygen);
    const fragment = { atoms: [], bonds: [] },
      map = new Map();
    for (const source of side) {
      map.set(source, fragment.atoms.length);
      fragment.atoms.push({ ...atoms[source], id: fragment.atoms.length, stereo: null });
    }
    for (const edge of edges)
      if (side.has(edge.a) && side.has(edge.c))
        fragment.bonds.push({ a: map.get(edge.a), b: map.get(edge.c), o: edge.o });
    const hydroxy = fragment.atoms.length;
    fragment.atoms.push({ el: 'O', q: 0, id: hydroxy, x: 0, y: 0 });
    fragment.bonds.push({ a: map.get(sulfur), b: hydroxy, o: 1 });
    const result =
      sulfurAcylPrefixFromAcidName(nameFragmentIUPAC(fragment), oxoCount) ||
      chalcogenylPrefix(alkylName, acylSuffix);
    sulfurAcylPrefixCache.set(key, result);
    return result;
  }
  /* P-68.3.1.2.1, P-68.3.1.3.1: a hydrazine or diazene group, its free valence on nitrogen 1
     (hidrazinil, 2-fenilhidrazin-1-il, (propan-2-ilideno)hidrazinil, hidrazinilideno,
     fenildiazenil). Provided for two acyclic neutral nitrogen atoms with carbon groups that are
     not acyl groups (those make hydrazides and semicarbazides, P-66.3, P-68.3.1.2.4) and no
     stereodescriptor on its double bonds. */
  function hydrazinylLabel(c, e, path) {
    const first = e.i,
      links = adj[first].filter(x => x.i !== c && atoms[x.i].el === 'N');
    if (links.length !== 1) return null;
    const [link] = links,
      second = link.i,
      unit = link.o === 1 ? 'hidrazin' : link.o === 2 ? 'diazen' : null;
    if (!unit || e.o > (unit === 'diazen' ? 1 : 2)) return null;
    // P-44.1.2: without a principal characteristic group the parent has the senior atom, nitrogen:
    // a nitrogen ring (3-hidrazinilpiridina) or the hydrazine itself (fenil-hidrazina, not
    // provided yet), never a carbon parent.
    if (!principal.kind && !parent.parentPath.some(atom => atoms[atom].el === 'N')) return null;
    // A carbon with a multiple bond to a heteroatom bonded to the hydrazine (a carbonyl, nitrile or
    // imidoyl carbon) is a group of the hydrazine itself, expressed by a suffix (ácido
    // hidrazinacarboxílico, fenildiazenocarbonitrila, P-68.3.1.2.1, P-68.3.1.3.1) or a hydrazide
    // (P-66.3): not provided here.
    // A chain carbon with an oxo group whose hydrazide is not the principal group is cited as
    // hydrazinyl and oxo, as an amide is as amino and oxo (P-66.3.2.2: ácido
    // 3-hidrazinil-3-oxopropanoico).
    const multiple = adj[c].filter(
      x => x.i !== first && x.o >= 2 && atoms[x.i].el !== 'C' && atoms[x.i].el !== 'H'
    );
    if (
      atoms[c].el === 'C' &&
      multiple.length &&
      (principalCenters.has(c) ||
        e.o !== 1 ||
        multiple.some(x => x.o !== 2 || atoms[x.i].el !== 'O' || adj[x.i].length !== 1))
    )
      return null;
    // P-65.1.3.1, P-66.4.2: a carbon double-bonded to a hydrazine nitrogen that also bears a
    // hydroxy, ether or amino group is a hydrazonic acid or an amidrazone (butanoidrazonic acid,
    // benzenocarboidrazonamida), not provided: never "hidrazinilideno" with "-ol" or "-amina".
    if (
      e.o === 2 &&
      adj[c].some(x => x.i !== first && x.o === 1 && ['N', 'O', 'S', 'Se', 'Te'].includes(atoms[x.i].el))
    )
      return null;
    if (
      [first, second].some(
        atom => (atoms[atom].q || 0) !== 0 || atoms[atom].stereo || groups.cyclicAtoms.has(atom)
      )
    )
      return null;
    // P-66.3.2.3: R-CO-NH-NH- is an acylhydrazido prefix, its hydrazide's name with -hidrazida
    // changed to -hidrazido (ácido 4-acetohidrazidobenzoico); the free valence is on N′, which
    // has no other substituent.
    const acylated = adj[second].filter(
      x => x.i !== first && isAcylCarbon(x.i, new Set([second]), adj, atoms)
    );
    if (acylated.length) {
      if (
        unit !== 'hidrazin' ||
        e.o !== 1 ||
        acylated.length !== 1 ||
        adj[first].some(x => x.i !== c && x.i !== second && atoms[x.i].el !== 'H')
      )
        return null;
      const side = collectConnectedAtoms(first, new Set([c]), adj, atoms);
      if (side.includes(c) || side.some(atom => path.includes(atom) || principalCenters.has(atom)))
        return null;
      const key = first + '>' + c;
      if (!acylaminoPrefixCache.has(key)) {
        const fragment = extractSubstructure(input, idx, new Set(side)),
          hydrazideName = fragment ? nameFragmentIUPAC(fragment) : null;
        acylaminoPrefixCache.set(key, acylhydrazidoPrefixFromHydrazideName(hydrazideName) || null);
      }
      return acylaminoPrefixCache.get(key);
    }
    const descriptors = stereodescriptorsOf(atoms);
    if (unit === 'diazen' && descriptors.double(first, second)) return null;
    if (e.o === 2 && descriptors.double(c, first)) return null;
    const blocked = new Set([...path, c, first, second]),
      prefixes = [],
      reached = [];
    for (const [nitrogen, loc] of [
      [first, 1],
      [second, 2]
    ])
      for (const x of adj[nitrogen]) {
        if (blocked.has(x.i) || atoms[x.i].el === 'H') continue;
        // P-66.3.2.3: an acyl group on nitrogen 1 is a prefix of the hydrazinyl group
        // (4-(1-acetil-2-etil-hidrazin-1-il)benzoico); one on nitrogen 2 makes an acylhydrazido
        // prefix (above).
        if (atoms[x.i].el !== 'C' || (loc === 2 && isAcylCarbon(x.i, new Set([nitrogen]), adj, atoms)))
          return null;
        if (x.o === 2 && descriptors.double(nitrogen, x.i)) return null;
        const side = collectConnectedAtoms(x.i, blocked, adj, atoms);
        if (reached.some(other => side.some(atom => other.has(atom)))) return null;
        // A principal group beyond the hydrazine joins two parents: a multiplicative name with
        // hidrazina-1,2-diil (P-15.3: 3,3′-(hidrazina-1,2-diil)dipropanamida), not provided.
        if (side.some(atom => principalCenters.has(atom))) return null;
        reached.push(new Set(side));
        const ring = parent.sideRingCore?.includes(x.i),
          prefix =
            x.o === 1
              ? ring
                ? describeRingGroup(x.i, [...blocked])
                : describeAlkyl(x.i, blocked, adj, atoms)
              : x.o === 2
                ? ring
                  ? describeRingGroup(x.i, [...blocked], 2)
                  : describeAlkylidene(x.i, nitrogen, blocked, adj, atoms)
                : null;
        if (!prefix) return null;
        prefixes.push({ loc, prefix });
      }
    return hydrazinylPrefix(unit, e.o, prefixes);
  }
  function externalLabel(c, e, path) {
    const atom = atoms[e.i],
      el = atom.el;
    // P-61.9: isocyano, -N⁺≡C⁻.
    if (e.o === 1 && isIsocyanoGroup(e.i, c, adj, atoms)) return simplePrefix('isociano');
    // P-73.6: a cationic group (azaniumil, trimetilfosfaniumil), named from its cation.
    if (atom.q === 1 && !parent.sideRingCore?.includes(e.i)) {
      const cation = cationicPrefix(e.i, e, new Set(path), adj, atoms);
      if (cation) return cation;
    }
    // A ring heteroatom with the free valence: a heteromonocycle substituent (1H-pirrol-1-il).
    if (el !== 'C' && e.o === 1 && parent.sideRingCore?.includes(e.i)) return describeRingGroup(e.i, path);
    // P-29.3, P-68: silil, trimetilsilil, dimetilfosfanil, boranil.
    const mononuclearyl =
      MONONUCLEARYL_VALENCE[el] && e.o === 1 && describeMononuclearylGroup(e.i, c, new Set(path), adj, atoms);
    if (mononuclearyl) return mononuclearyl;
    if (el === 'C') {
      if (e.o === 1) {
        const peroxyAcid = carbonyls.find(group => group.c === e.i && group.isPeroxyAcid);
        const otherCarbonNeighbors = adj[c].filter(
          edge => edge.i !== e.i && atoms[edge.i].el === 'C' && edge.o === 1
        ).length;
        // P-65.1.4.2(1): use this compound prefix for a branch, not to turn
        // an end-of-chain group into a longer parent (method (2)).
        if (
          peroxyAcid &&
          peroxyAcid.peroxyOxygens.length === 2 &&
          (parent.isCycle || otherCarbonNeighbors >= 2)
        )
          return simplePrefix('carbonoperoxoil');
        return parent.sideRingCore && parent.sideRingCore.includes(e.i)
          ? describeRingGroup(e.i, path)
          : describeAlkyl(e.i, new Set(path), adj, atoms);
      }
      if (e.o !== 2) return null;
      // P-29.2: a ring atom with the double free valence makes a ring "-ilideno" group.
      return parent.sideRingCore?.includes(e.i)
        ? describeRingGroup(e.i, path, 2)
        : describeAlkylidene(e.i, c, new Set(path), adj, atoms);
    }
    if (el === 'O') {
      if (e.o === 2) return simplePrefix('oxo');
      if (e.o !== 1) return null;
      const other = adj[e.i].filter(x => x.i !== c && atoms[x.i].el !== 'H');
      if (!other.length) return simplePrefix('hidroxi');
      if (other.length === 1 && atoms[other[0].i].el === 'O' && other[0].o === 1) {
        const terminal = other[0].i,
          terminalNeighbors = adj[terminal].filter(x => atoms[x.i].el !== 'H');
        if (
          (atom.q || 0) === 0 &&
          (atoms[terminal].q || 0) === 0 &&
          terminalNeighbors.length === 1 &&
          terminalNeighbors[0].i === e.i &&
          terminalNeighbors[0].o === 1 &&
          hydrogenCount(e.i) === 0 &&
          hydrogenCount(terminal) === 1
        )
          return simplePrefix('hidroperoxi');
        if (
          (atom.q || 0) === 0 &&
          (atoms[terminal].q || 0) === 0 &&
          terminalNeighbors.length === 2 &&
          terminalNeighbors.some(x => x.i === e.i && x.o === 1)
        ) {
          const root = terminalNeighbors.find(x => x.i !== e.i && atoms[x.i].el === 'C' && x.o === 1)?.i;
          if (root !== undefined) {
            const alkyl = describeAlkyl(root, new Set([...path, e.i, terminal]), adj, atoms);
            if (alkyl) return chalcogenylPrefix(alkyl, 'peroxi');
          }
        }
      }
      // "(trimetilsilil)oxi".
      if (other.length === 1 && other[0].o === 1 && MONONUCLEARYL_VALENCE[atoms[other[0].i].el])
        return oxyPrefix(describeMononuclearylGroup(other[0].i, e.i, new Set([...path, c]), adj, atoms));
      if (other.length !== 1 || atoms[other[0].i].el !== 'C' || other[0].o !== 1) return null;
      // P-63.2.2.2: alkoxy, or aryloxy and cycloalkyloxy for a ring (phenoxy, cyclohexyloxy).
      const group = parent.sideRingCore?.includes(other[0].i)
        ? describeRingGroup(other[0].i, [...path, e.i])
        : describeAlkyl(other[0].i, new Set([...path, e.i]), adj, atoms);
      return oxyPrefix(group);
    }
    if (el === 'N') {
      // P-61.4, P-61.7: azido, -N=N⁺=N⁻ (or -N⁻-N⁺≡N), and nitroso, -N=O.
      if (e.o === 1 && isAzidoGroup(e.i, c, adj, atoms)) return simplePrefix('azido');
      if (e.o === 1 && isNitrosoGroup(e.i, c, adj, atoms)) return simplePrefix('nitroso');
      // P-61.8: isocianato, isotiocianato, isosselenocianato.
      const isocyanate = e.o === 1 && isocyanatePrefixName(e.i, c, adj, atoms);
      if (isocyanate) return simplePrefix(isocyanate);
      if (adj[e.i].some(x => x.i !== c && atoms[x.i].el === 'N')) return hydrazinylLabel(c, e, path);
      const ns = adj[e.i].filter(x => atoms[x.i].el !== 'H'),
        os = ns.filter(x => atoms[x.i].el === 'O'),
        carbon = ns.filter(x => atoms[x.i].el === 'C');
      if ((atom.q || 0) === 0 && e.o === 2 && ns.length === 1 && ns[0].i === c) return simplePrefix('imino');
      if (
        (atom.q || 0) === 0 &&
        e.o === 2 &&
        carbon.length === ns.length &&
        ns.filter(x => x.o === 2 && x.i === c).length === 1
      ) {
        const nSubRoots = carbon.filter(x => x.i !== c && x.o === 1);
        if (nSubRoots.length === 1) {
          const alkylName = describeAlkyl(nSubRoots[0].i, new Set([e.i]), adj, atoms);
          if (alkylName) return chalcogenylPrefix(alkylName, 'azanililideno');
        }
      }
      const nitroDoubleO = os.filter(x => x.o === 2),
        nitroSingleO = os.filter(x => x.o === 1);
      if (
        atom.q === 1 &&
        e.o === 1 &&
        ns.length === 3 &&
        carbon.length === 1 &&
        carbon[0].o === 1 &&
        nitroDoubleO.length === 1 &&
        (atoms[nitroDoubleO[0].i].q || 0) === 0 &&
        nitroSingleO.length === 1 &&
        atoms[nitroSingleO[0].i].q === -1
      )
        return simplePrefix('nitro');
      // P-66.1.1.4.4: an N-acyl amino group is cited as the amide name with -amide changed to
      // -amido (propanamido, benzamido, 2-methoxypropanamido); acetamido is retained.
      const parentN = ns.find(x => x.i === c),
        acylN = ns.find(
          x => x.i !== c && atoms[x.i].el === 'C' && adj[x.i].some(y => atoms[y.i].el === 'O' && y.o >= 1.75)
        );
      if (atom.q === 0 && e.o === 1 && ns.length === 2 && parentN?.o === 1 && acylN?.o === 1) {
        const side = new Set(collectConnectedAtoms(acylN.i, new Set([e.i]), adj, atoms));
        if (side.has(c) || path.some(i => side.has(i))) return null;
        // The acyl side is fixed by the nitrogen and its acyl carbon, so its amide is named once.
        const key = e.i + '>' + acylN.i;
        if (!acylaminoPrefixCache.has(key)) {
          const fragment = extractAcidFragment(input, idx, side, acylN.i, e.i, 'N'),
            amideName = fragment ? nameFragmentIUPAC(fragment) : null;
          acylaminoPrefixCache.set(key, acylaminoPrefixFromAmideName(amideName) || null);
        }
        return acylaminoPrefixCache.get(key);
      }
      // P-66.1.1.4.4: with another substituent on its nitrogen, the N-substituted amide's name
      // (N-metilacetamido).
      const otherN = ns.filter(x => x !== parentN && x !== acylN);
      if (
        atom.q === 0 &&
        e.o === 1 &&
        ns.length === 3 &&
        parentN?.o === 1 &&
        acylN?.o === 1 &&
        otherN.every(x => x.o === 1 && atoms[x.i].el === 'C')
      ) {
        const side = new Set(collectConnectedAtoms(e.i, new Set([c]), adj, atoms));
        if (side.has(c) || path.some(i => side.has(i))) return null;
        const key = e.i + '>' + [...side].sort((a, b) => a - b).join(',');
        if (!acylaminoPrefixCache.has(key)) {
          const fragment = extractSubstructure(input, idx, side),
            amideName = fragment ? nameFragmentIUPAC(fragment) : null;
          acylaminoPrefixCache.set(key, acylaminoPrefixFromAmideName(amideName) || null);
        }
        return acylaminoPrefixCache.get(key);
      }
      if (
        atom.q === 0 &&
        e.o === 1 &&
        carbon.length === ns.length &&
        ns.every(x => x.o === 1) &&
        carbon.filter(x => x.i === c).length === 1
      ) {
        // An acyl group on this nitrogen makes it an acylamido prefix (above).
        if (carbon.some(x => x.i !== c && isAcylCarbon(x.i, new Set([e.i]), adj, atoms))) return null;
        const otherGroups = carbon
          .filter(x => x.i !== c)
          .map(x => describeAlkyl(x.i, new Set([e.i]), adj, atoms));
        if (otherGroups.every(Boolean)) return aminoPrefix(otherGroups);
      }
      return null;
    }
    if (el === 'S') {
      if ((atom.q || 0) !== 0) return null;
      const ns = adj[e.i].filter(x => atoms[x.i].el !== 'H'),
        carbons = ns.filter(x => atoms[x.i].el === 'C' && x.o === 1),
        oxoCount = ns.filter(x => atoms[x.i].el === 'O' && x.o >= 1.75).length;
      const hydroxyCount = ns.filter(
        x => atoms[x.i].el === 'O' && x.o === 1 && adj[x.i].filter(y => atoms[y.i].el !== 'H').length === 1
      ).length;
      const nitrogens = ns.filter(x => atoms[x.i].el === 'N' && x.o === 1);
      if (
        carbons.length === 1 &&
        nitrogens.length === 1 &&
        oxoCount === 2 &&
        hydroxyCount === 0 &&
        ns.length === carbons.length + nitrogens.length + oxoCount
      ) {
        const nitrogen = nitrogens[0].i,
          nitrogenNeighbors = adj[nitrogen].filter(x => atoms[x.i].el !== 'H');
        if (
          (atoms[nitrogen].q || 0) === 0 &&
          nitrogenNeighbors.length === 1 &&
          nitrogenNeighbors[0].i === e.i &&
          hydrogenCount(nitrogen) === 2
        )
          return principal.kind === 'sulfonamide' && principal.centers.includes(c)
            ? null
            : simplePrefix('sulfamoil');
      }
      if (
        carbons.length === 1 &&
        carbons[0].i === c &&
        hydroxyCount === 1 &&
        (oxoCount === 1 || oxoCount === 2) &&
        ns.length === carbons.length + hydroxyCount + oxoCount
      )
        return simplePrefix(oxoCount === 2 ? 'sulfo' : 'sulfino');
      if (carbons.length === 1 && carbons[0].i === c && oxoCount === 0 && ns.length === 1)
        return simplePrefix('sulfanil');
      if (
        carbons.length === 2 &&
        carbons.some(x => x.i === c) &&
        oxoCount <= 2 &&
        ns.length === carbons.length + oxoCount
      ) {
        const other = carbons.find(x => x.i !== c),
          alkyl = describeAlkyl(other.i, new Set([...path, e.i]), adj, atoms);
        if (!alkyl) return null;
        if (oxoCount === 0) return chalcogenylPrefix(alkyl, 'sulfanil');
        return sulfurAcylPrefix(other.i, e.i, oxoCount, path, alkyl);
      }
      return null;
    }
    if (el === 'P') {
      if ((atom.q || 0) !== 0) return null;
      const ns = adj[e.i].filter(x => atoms[x.i].el !== 'H'),
        carbons = ns.filter(x => atoms[x.i].el === 'C' && x.o === 1),
        oxo = ns.filter(x => atoms[x.i].el === 'O' && x.o >= 1.75),
        hydroxy = ns.filter(
          x => atoms[x.i].el === 'O' && x.o === 1 && adj[x.i].filter(y => atoms[y.i].el !== 'H').length === 1
        );
      return carbons.length === 1 &&
        carbons[0].i === c &&
        oxo.length === 1 &&
        hydroxy.length === 2 &&
        ns.length === 4
        ? simplePrefix('fosfono')
        : null;
    }
    const halogen = { F: 'fluoro', Cl: 'cloro', Br: 'bromo', I: 'iodo' }[el];
    return halogen && e.o === 1 && adj[e.i].filter(x => atoms[x.i].el !== 'H').length === 1
      ? simplePrefix(halogen)
      : null;
  }
  /* The prefixes on the nitrogen of a suffix group that parent atom c reaches through edge e
     (P-62.2.4.1.2, P-66.1.1.3.1): an amine nitrogen bonded to c, or the nitrogen of an amide whose
     carbonyl carbon is c. [prefix] (empty for an unsubstituted group) or null when e does not
     lead to such a nitrogen; a substituent that cannot be named is left out. */
  const amineNitrogens = new Map((principal.amineGroups ?? []).map(group => [group.nitrogen, group]));
  function suffixNitrogenPrefixes(c, e) {
    let others = null;
    if (principal.kind === 'amine' && amineNitrogens.has(e.i))
      others = amineNitrogens.get(e.i).roots.filter(root => root !== c);
    else if (
      principal.kind === 'amide' &&
      principal.centers.includes(c) &&
      carbonyls.some(group => group.c === c && group.isAmide && group.nSingle.includes(e.i))
    )
      others = adj[e.i].filter(edge => edge.i !== c && atoms[edge.i].el === 'C').map(edge => edge.i);
    return others && others.map(root => describeAlkyl(root, new Set([e.i]), adj, atoms)).filter(Boolean);
  }
  function isDetachablePrefix(c, label) {
    if (!principal.centers.includes(c)) return true;
    if (isPrefix(label, 'oxo') && ['acid', 'amide', 'aldehyde', 'ketone'].includes(principal.kind))
      return false;
    if (isPrefix(label, 'hidroxi') && ['acid', 'alcohol'].includes(principal.kind)) return false;
    if (isPrefix(label, 'amino') && ['amide', 'amine'].includes(principal.kind)) return false;
    return true;
  }
  return { externalLabel, isDetachablePrefix, suffixNitrogenPrefixes };
}
/* P-66.1.1.4.4: the acylamino prefix of an acyl group is the name of its amide with -amide changed
   to -amido. The amide is the acid with its OH replaced by NH2, named by the general rules, so its
   own conventions apply (2-hydroxyacetamide, but hydroxyacetic acid). */
const ACYLAMINO_PREFIXES = new Map();
function acylaminoPrefixFromAcyl(acyl) {
  if (acyl?.kind !== 'acyl') return null;
  if (!ACYLAMINO_PREFIXES.has(acyl.text)) {
    const acidName = acidNameFromAcylPrefix(acyl.text),
      amide = acidName && parseIUPACName(acidName),
      hydroxyls = amide ? carboxylicHydroxyls(amide) : [];
    if (hydroxyls.length === 1) amide.atoms[hydroxyls[0]] = { ...amide.atoms[hydroxyls[0]], el: 'N' };
    ACYLAMINO_PREFIXES.set(
      acyl.text,
      hydroxyls.length === 1 ? acylaminoPrefixFromAmideName(nameFragmentIUPAC(amide)) : null
    );
  }
  return ACYLAMINO_PREFIXES.get(acyl.text);
}
/* P-28, P-29.3: the ring assembly group that bears the free valence at `root`, described like an
   assembly parent of the substituent's atoms with that free valence (describeFragment): the
   junctions lowest, then indicated hydrogen, then the free valence, then the prefixes
   ([1,1′-bifenil]-4-il, [2,2′-bipiridin]-5-il, [1¹,2¹:2⁴,3¹-terfenil]-1⁴-il). Undefined when the
   parent hydride that bears the free valence is not an assembly; null when the group cannot be
   named. */
function describeRingAssemblyGroup(root, blocked, adj, atoms) {
  const members = collectSubstituentAtoms(root, blocked, adj, atoms),
    description = describeFragment(
      members,
      [root],
      { atoms, adj },
      { asSubstituent: true, containing: root }
    );
  // A refusal (an assembly not provided, as one hydrogenated, P-31.2.3.3.5) is not named otherwise.
  if (!description) return null;
  if (!description.parent.assembly) return undefined;
  if (description.suffix.nitrogenPrefixes.length || description.parent.assembly.added.length) return null;
  return withStereodescriptors(
    ringAssemblyPrefix(description.parent.assembly, description.attachmentLocants[0], description.prefixes),
    description.stereo
  );
}
