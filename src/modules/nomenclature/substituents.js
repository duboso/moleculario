import { mayHoldPhane } from './phane-parents.js';
import { acidHydroxyls } from './graph-builder.js';
import { extractAcidFragment, extractSubstructure } from './functional-class.js';
import {
  IUPAC_MAX_STEM_LENGTH,
  IUPAC_STEMS,
  MONONUCLEAR_CATION_STEMS,
  mononuclearGroupStem,
  ringSystemBondLocant
} from './lexicon.js';
import { baseElement, bondingSymbol } from './bonding-numbers.js';
import {
  alkylPrefix,
  citePrefixGroups,
  groupPrefixLocants,
  alkylidenePrefix,
  carbamimidoylPrefix,
  sulfamoylPrefix,
  aminoPrefix,
  chalcogenylPrefix,
  comparePrefixNames,
  comparePrefixNameLists,
  comparePrefixes,
  isPrefix,
  fusedRingPrefix,
  ringSystemPrefix,
  heteroRingPrefix,
  oxyPrefix,
  oxycarbonylPrefix,
  carbamoylPrefix,
  cationylPrefix,
  ringCationylPrefix,
  phanePrefix,
  ringAssemblyPrefix,
  ringPrefix,
  simplePrefix,
  withStereodescriptors,
  ylidenePrefix,
  acylPrefix,
  withCenterDescriptor
} from './name-tree.js';
import {
  HANTZSCH_ELEMENTS,
  classifyHeteromonocycle,
  heteromonocycleNumberingKey,
  freeValenceHydrogenation,
  hydroDescriptions,
  hydrogenationSplits
} from './heteromonocycles.js';
import { fusedDoubleBonds, perceiveFusedSystem } from './fused-rings.js';
import {
  isMacrocycle,
  perceiveNamedRingSystem,
  replacementChainSystem,
  replacementKey
} from './ring-system-hydrides.js';
import { chainSymbol, replacementChainKey, replacementChainPaths } from './replacement-chains.js';
import { nameFragmentIUPAC, nameStructureIUPACInternal, nameSuffixedFragmentIUPAC } from './naming.js';
import { REPLACEMENT_CHALCOGENS, chalcogenOfKind, oxygenKind, suffixForm } from './suffixes.js';
import { describeFragment } from './substitutive.js';
import { parseIUPACName } from './parser.js';
import { compareLocantLists, compareNumberingKeys } from './locants.js';
import { stereochemicalDescriptorScore } from './numbering.js';
import {
  collectAlkylAtoms,
  collectConnectedAtoms,
  collectSubstituentAtoms,
  isAcylCarbon,
  isDoubleChalcogen,
  hasHeteroMultipleBond,
  isAminoNitrogen,
  isOxyNitrogen,
  isNitroOrNitroso,
  isNitrogenChalcogenGroup,
  isOxyNeighbor,
  isSulfamoylGroup,
  isSulfurAcyl,
  isAromaticCarbocycle,
  isCarboxyCarbon,
  isCyanoCarbon,
  joinsIdenticalRing,
  joinsRingOfSameAtoms,
  substituentRingAtoms,
  substituentRingBonds,
  createMoleculeView,
  stereodescriptorsOf,
  structureOf,
  isAzidoGroup,
  isDiazoGroup,
  isIsocyanoGroup,
  isNitroGroup,
  isNitrosoGroup,
  isocyanatePrefixName
} from './perception.js';
import {
  IMIDIC_PREFIXES,
  OXALIC_PREFIXES,
  heteroChainylPrefix,
  hydrazinylPrefix,
  mononuclearylPrefix,
  phosphorylPrefix,
  halogenylPrefix
} from './name-tree.js';
import {
  chainAtomSymbol,
  heteroChainKey,
  heteroChainOf,
  heteroChainPaths,
  nitrogenChain
} from './hetero-chains.js';
import { isRingAtom } from './ring-perception.js';
import { CHALCOGENS } from './oxoacid-names.js';
import { halideGroup } from './acyl-halide-groups.js';
import { hydrogensOf } from '../chemistry.js';
import {
  acidCenterElement,
  acylPrefixFromAcidName,
  acidNameFromAcylPrefix,
  ringCationylName,
  acylaminoPrefixFromAmideName,
  acylhydrazidoPrefixFromHydrazideName
} from './prefixes.js';
/* P-73.6, P-73.1.2.1: a guanidinium group joined by its nitrogen atom `center`, which takes the locant N:
   guanidinioil, N′,N′-dimetilguanidinioil. The groups on the other two take the lowest locants. Undefined
   when `carbon` does not bear three acyclic nitrogen atoms. */
function describeGuanidiniumGroup(center, carbon, blocked, adj, atoms) {
  const around = adj[carbon].filter(edge => atoms[edge.i].el !== 'H'),
    others = around.filter(edge => edge.i !== center).map(edge => edge.i);
  if (
    atoms[carbon].el !== 'C' ||
    around.length !== 3 ||
    others.some(i => atoms[i].el !== 'N' || atoms[i].q) ||
    [carbon, center, ...others].some(i => isRingAtom(i, adj, atoms))
  )
    return undefined;
  const groupsOf = nitrogen =>
      adj[nitrogen]
        .filter(edge => edge.i !== carbon && !blocked.has(edge.i) && atoms[edge.i].el !== 'H')
        .map(edge =>
          edge.o === 1
            ? describeNitrogenSubstituent(nitrogen, edge.i, adj, atoms, new Set([...blocked, carbon]))
            : null
        ),
    own = groupsOf(center),
    rest = others.map(groupsOf);
  if (![own, ...rest].flat().every(Boolean)) return null;
  const names = [rest, [...rest].reverse()].map(([second, third]) => {
    const located = [own, second, third].flatMap((list, k) =>
      list.map(prefix => ({ prefix, loc: 'N' + ['', '′', '′′'][k] }))
    );
    return {
      text: citePrefixGroups(groupPrefixLocants(located)),
      primes: located.map(({ loc }) => loc.length - 1)
    };
  });
  if (names.some(({ text }) => text === null)) return null;
  names.sort((a, b) => compareNumberingKeys([a.primes], [b.primes]) || (a.text < b.text ? -1 : 1));
  return cationylPrefix(names[0].text + 'guanidinio', true);
}
/* P-73.6 (1): a cationic substituent group whose free valence is at its cationic center, a
   heteroatom with one bond more than its standard bonding number (P-73.1.1.1, P-73.1.2), joined by
   a single or double bond: the name of the cation the group makes with hydrogen in place of the free
   valence, with "il" (azanioil, trimetilfosfanioil, N,N-dimetilmetanaminioil) or "ilideno"
   (azanioilideno). A guanidinium group is guanidinioil; an amidinium one, an azane cation,
   (1-aminoetilideno)azanioil.
   The cation is named by the general rules (an aminium for a nitrogen bonded to carbon, a
   substituted mononuclear cation otherwise). Null when the group is not such a cation, has another
   charged atom, a stereocenter (not carried into the fragment) or a ring through its center (a
   ring cation, "piridin-1-io-1-il", not provided). */
function cationicPrefix(center, edge, blocked, adj, atoms) {
  const atom = atoms[center],
    stem = MONONUCLEAR_CATION_STEMS[atom.el];
  if (atom.q !== 1 || !stem || edge.o > 2) return null;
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
    ) &&
    edge.o === 1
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
  if (heavy.length === 1) return cationylPrefix(stem + 'io', false, edge.o);
  const [onlyDouble] = branches.filter(item => item.o === 2),
    guanidinium =
      atom.el === 'N' && onlyDouble && describeGuanidiniumGroup(center, onlyDouble.i, blocked, adj, atoms);
  if (guanidinium !== undefined && guanidinium !== false) return guanidinium;
  if (
    onlyDouble &&
    atom.el === 'N' &&
    adj[onlyDouble.i].some(
      other => other.i !== center && ['N', 'O', 'S', 'Se', 'Te'].includes(atoms[other.i].el)
    )
  ) {
    const groups = branches.map(item => describeNitrogenSubstituent(center, item.i, adj, atoms, blocked)),
      cited =
        groups.every(Boolean) &&
        citePrefixGroups(groupPrefixLocants(groups.map(prefix => ({ prefix, loc: 1 }))), true);
    return cited ? cationylPrefix(cited + stem + 'io', true) : null;
  }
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
  if (!cation || !(/[ai]minio$/.test(cation) || cation.endsWith(stem + 'io'))) return null;
  return cationylPrefix(cation, true, edge.o);
}
/* Prefixes for heteroatom groups on a saturated acyclic substituent chain: groups that are only
   cited as prefixes (halogens, ethers, sulfides; P-61, P-63.2.2, P-63.2.5) or that rank below the
   principal group (hydroxy, amino and N-alkylamino, sulfanyl). The group must be a tree that
   joins the chain at a single bond and nowhere else (blocked holds the chain and the parent). */
/* P-29.3, P-68: an atom of phosphorus, silicon, boron and their groups, or a chalcogen or halogen
   with a nonstandard bonding number, as a substituent group (silil, trimetilsilil, triclorossilil,
   dimetilfosfanil, trimetoxissilil, pentafluoro-λ⁶-sulfanil, dimetil(oxo)-λ⁶-sulfanilideno): its
   other groups are cited without locants. */
const isMononuclearyl = (center, adj, atoms) =>
  !atoms[center].q && mononuclearGroupStem(bondingSymbol(center, adj, atoms)) !== null;
const isPlainOxo = (atom, adj, atoms) => atoms[atom].el === 'O' && !atoms[atom].q && adj[atom].length === 1;
const isDoubleToHeteroatom = (edge, atoms) => edge.o === 2 && atoms[edge.i].el !== 'C';
function describeMononuclearylGroup(center, from, blocked, adj, atoms) {
  return withDescriptorOf(center, atoms, unmarkedMononuclearylGroup(center, from, blocked, adj, atoms));
}
/* The prefix of a group with the descriptor of its center `center`, or null. */
function withDescriptorOf(center, atoms, prefix) {
  if (!prefix || !atoms[center].stereo) return prefix;
  const kind = stereodescriptorsOf(atoms).tetra(center);
  return kind === undefined ? null : withCenterDescriptor(prefix, kind);
}
function unmarkedMononuclearylGroup(center, from, blocked, adj, atoms) {
  if (atoms[center].q) return null;
  const element = bondingSymbol(center, adj, atoms),
    base = baseElement(element),
    link = adj[center].find(edge => edge.i === from);
  if (!mononuclearGroupStem(element) || !(link?.o === 1 || link?.o === 2)) return null;
  const double = adj[center].filter(edge => edge.i !== from && isDoubleToHeteroatom(edge, atoms));
  const outer = adj[center].filter(edge => edge.i !== from && atoms[edge.i].el !== 'H');
  // P-67.1.4.5: iodosil, iodil, percloril.
  if (link.o === 1 && outer.length === double.length && outer.every(edge => isPlainOxo(edge.i, adj, atoms))) {
    const halogenyl = halogenylPrefix(base, outer.length);
    if (halogenyl) return halogenyl;
  }
  if (link.o === 1 && double.length) {
    const phosphoryl =
      ['P', 'As', 'Sb'].includes(base) && describeOxoacylGroup(center, from, blocked, adj, atoms);
    if (phosphoryl) return phosphoryl;
    // P-67.1.4, P-65.3.2.2: with other groups these are acyl groups of the acids of these elements and of
    // sulfur, selenium and tellurium, not provided; -PO2 is dioxo-λ⁵-fosfanil
    // and -PO oxofosfanil, as their heavy atom bears nothing else.
    const alone = adj[center].filter(edge => atoms[edge.i].el !== 'H').length === double.length + 1;
    if (!['P', 'As', 'Sb'].includes(base) || !alone || !double.every(edge => atoms[edge.i].el === 'O'))
      return null;
  }
  const replacementChain = describeReplacementChainGroup(center, new Set([...blocked, from]), adj, atoms);
  if (replacementChain !== undefined) return replacementChain;
  const chain = describeHeteroChainGroup(center, from, blocked, adj, atoms);
  if (chain !== undefined) return chain;
  const groups = heteroatomGroups(center, new Set([...blocked, from]), new Set(), adj, atoms);
  if (!groups) return null;
  const prefixes = groups;
  // P-67.1.4.2, P-68.1.4.2: -B(OH)2 is the retained prefix borono (ácido 4-borono-2-nitrobenzoico);
  // with one hydroxy group, hidroxi(metil)boranil.
  if (
    element === 'B' &&
    prefixes.length === 2 &&
    prefixes.every(prefix => prefix === simplePrefix('hidroxi'))
  )
    return simplePrefix('borono');
  return mononuclearylPrefix(element, prefixes, link.o);
}
/* The groups on a silicon, phosphorus or boron atom of a substituent, as prefixes, or null; `skip`
   holds the atoms of its own chain, and `reached` collects the atoms of the groups, which must not
   meet (that would be a ring). */
function heteroatomGroups(center, blocked, skip, adj, atoms, reached = new Set()) {
  const element = atoms[center].el,
    standard = bondingSymbol(center, adj, atoms) === element;
  // Only a mononuclear group cites the descriptor of its atom (describeMononuclearylGroup).
  if (atoms[center].q || (atoms[center].stereo && skip.size)) return null;
  const inner = new Set([...blocked, ...skip, center]),
    prefixes = [];
  for (const edge of adj[center]) {
    if (atoms[edge.i].el === 'H' || blocked.has(edge.i) || skip.has(edge.i)) continue;
    const atom = atoms[edge.i],
      beyond = adj[edge.i].filter(x => x.i !== center && atoms[x.i].el !== 'H');
    if (edge.o > 2 || atom.q) return null;
    let prefix = null;
    if (edge.o === 2) prefix = describeDoubleGroup(edge.i, center, inner, adj, atoms);
    else if (atom.el === 'O' && !beyond.length) prefix = simplePrefix('hidroxi');
    // On phosphorus, arsenic, antimony and boron, an alkoxy group makes an ester of their acids
    // (P-67.1, P-68.1), and an amino group on the first three an amide.
    else if (atom.el === 'O' && standard && ACID_FORMERS.includes(element)) return null;
    else if (atom.el === 'N' && standard && element !== 'B' && ACID_FORMERS.includes(element)) return null;
    else prefix = describeGroup(edge.i, center, inner, adj, atoms);
    if (!prefix) return null;
    const side = collectConnectedAtoms(edge.i, inner, adj, atoms);
    if (side.some(atomIndex => reached.has(atomIndex))) return null;
    for (const atomIndex of side) reached.add(atomIndex);
    prefixes.push(prefix);
  }
  return prefixes;
}
const ACID_FORMERS = ['P', 'As', 'Sb', 'B'];
/* The group double-bonded to `from` through `root`: metilideno, oxo, fenilimino. */
function describeDoubleGroup(root, from, blocked, adj, atoms) {
  if (atoms[root].el === 'C') return describeYlidene(root, from, blocked, adj, atoms);
  if (atoms[root].el === 'N') return iminoPrefix(root, from, blocked, adj, atoms);
  if (atoms[root].el === 'O') return simplePrefix('oxo');
  const edge = adj[from].find(item => item.i === root);
  return REPLACEMENT_CHALCOGENS[atoms[root].el] && isDoubleChalcogen(edge, adj, atoms)
    ? simplePrefix(REPLACEMENT_CHALCOGENS[atoms[root].el].ylidene)
    : null;
}
/* The group whose free valence is at `root`, bonded to `from`: a carbon group, or one of a
   heteroatom (trimetilsilil, metoxi, dimetilamino). */
export function describeGroup(root, from, blocked, adj, atoms) {
  if (atoms[root].el === 'C') return describeAlkyl(root, blocked, adj, atoms);
  const edge = adj[root].find(item => item.i === from);
  // A group whose free valence is on a ring heteroatom (piperidin-1-il).
  if (edge?.o === 1 && isRingAtom(root, adj, atoms))
    return describeRingSubstituent(root, blocked, adj, atoms);
  return edge && heteroSubstituentPrefix(from, { i: root, o: edge.o }, blocked, adj, atoms);
}
/* P-29.3.1, P-21.2: the free valence on a silicon or phosphorus atom of a chain of heteroatoms:
   dissilanil, pentametildissiloxanil, 1-(sililsulfanil)dissiloxanil, trissilan-2-il. The longest
   chain through the atom (P-46), with the lowest locant for the free valence, then for the groups.
   Undefined when the atom is in no such chain. */
function describeHeteroChainGroup(center, from, blocked, adj, atoms) {
  const outside = new Set([...blocked, from]),
    chains = heteroChainPaths(atoms, adj, atom => !outside.has(atom)).filter(({ path }) =>
      path.includes(center)
    );
  if (!chains.length) return undefined;
  // Only the senior chains are tried: their groups hold what is left of the others.
  const ranked = chains
      .map(item => ({ ...item, rank: heteroChainKey(item.chain.elements) }))
      .sort((a, b) => compareNumberingKeys(a.rank, b.rank)),
    senior = ranked.filter(item => !compareNumberingKeys(item.rank, ranked[0].rank)),
    candidates = [];
  // The marks of the λ-convention follow the direction of numbering.
  const chainOf = order => heteroChainOf(order.map(atom => chainAtomSymbol(atom, adj, atoms))).name;
  for (const { path } of senior)
    for (const order of [path, path.slice().reverse()]) {
      const reached = new Set(),
        chainAtoms = new Set(order),
        prefixes = [];
      for (const [k, atom] of order.entries()) {
        const groups = heteroatomGroups(atom, outside, chainAtoms, adj, atoms, reached);
        if (!groups) return null;
        for (const prefix of groups) prefixes.push({ loc: k + 1, prefix });
      }
      const attachment = order.indexOf(center) + 1,
        node = heteroChainylPrefix(chainOf(order), attachment, prefixes);
      // The two ends of a pair are numbered from the free valence.
      if (!node) continue;
      candidates.push({
        node,
        key: [[attachment], [-prefixes.length], prefixes.map(entry => entry.loc)]
      });
    }
  if (!candidates.length) return null;
  candidates.sort(
    (a, b) => compareNumberingKeys(a.key, b.key) || comparePrefixNames(a.node.text, b.node.text)
  );
  return candidates[0].node;
}
/* P-51.4.1, P-46.1, P-32.1.3: the free valence at `root` on a chain named by skeletal replacement
   (2,5,8,11-tetraoxatridecan-1-il): the senior chain through the atom, numbered by its heteroatoms,
   then with the lowest locants for the free valence, the multiple bonds and the prefixes. Undefined
   when the atom is in no such chain. */
function describeReplacementChainGroup(root, blocked, adj, atoms) {
  const chains = replacementChainPaths(
    atoms,
    adj,
    atom =>
      !blocked.has(atom) &&
      !isRingAtom(atom, adj, atoms) &&
      !(atoms[atom].el === 'C' && (isCyanoCarbon(atom, adj, atoms) || isCarboxyCarbon(atom, adj, atoms)))
  )
    .filter(({ path }) => path.includes(root))
    .map(chain => ({ ...chain, rank: replacementChainKey(chain, adj) }))
    .sort((a, b) => compareNumberingKeys(a.rank, b.rank));
  if (!chains.length) return undefined;
  let best = null;
  for (const { path } of chains.filter(chain => !compareNumberingKeys(chain.rank, chains[0].rank))) {
    const system = replacementChainSystem(path, atom => chainSymbol(atom, atoms, adj)),
      side = new Set(path),
      inner = new Set([...blocked, ...path]),
      groups = [];
    if (!system) return null;
    for (const atom of path)
      for (const edge of adj[atom]) {
        if (atoms[edge.i].el === 'H' || inner.has(edge.i)) continue;
        const prefix = isRingAtom(edge.i, adj, atoms)
          ? edge.o === 1
            ? describeRingSubstituent(edge.i, inner, adj, atoms)
            : null
          : atoms[edge.i].el !== 'C'
            ? heteroSubstituentPrefix(atom, edge, inner, adj, atoms)
            : edge.o === 1
              ? describeAlkyl(edge.i, inner, adj, atoms)
              : null;
        // Each group is a branch of its own: another way, the chain would be in a ring.
        const reached = prefix && collectConnectedAtoms(edge.i, inner, adj, atoms);
        if (!prefix || reached.some(other => side.has(other))) return null;
        for (const other of reached) side.add(other);
        groups.push({ atom, prefix });
      }
    for (const order of system.numberings) {
      const locant = atom => order.indexOf(atom) + 1,
        doubles = [],
        triples = [];
      for (let k = 1; k < order.length; k++) {
        const bond = adj[order[k]].find(edge => edge.i === order[k - 1]).o;
        if (bond === 2) doubles.push(k);
        else if (bond === 3) triples.push(k);
      }
      const prefixes = groups.map(({ atom, prefix }) => ({ loc: locant(atom), prefix })),
        stereo = chainStereodescriptors(order, atoms, blocked);
      if (!stereo) return null;
      const node = withStereodescriptors(
        ringSystemPrefix(system, locant(root), doubles, triples, prefixes),
        stereo
      );
      if (!node) return null;
      const key = [
        ...replacementKey(system.elements),
        [locant(root)],
        [...doubles, ...triples].sort((a, b) => a - b),
        doubles,
        [-prefixes.length],
        prefixes.map(entry => entry.loc).sort((a, b) => a - b),
        prefixes
          .slice()
          .sort((a, b) => comparePrefixes(a.prefix, b.prefix) || a.loc - b.loc)
          .map(entry => entry.loc),
        stereochemicalDescriptorScore(stereo)
      ];
      const difference = best ? compareNumberingKeys(key, best.key) : -1;
      if (difference < 0 || (!difference && comparePrefixNames(node.text, best.node.text) < 0))
        best = { key, node };
    }
  }
  return best.node;
}
/* P-67.1.4.1.1: the acyl group of an acid of phosphorus, arsenic or antimony as a substituent, its hydroxy
   and alkoxy groups and their analogues added to it: fosfono, dimetoxifosforil,
   hidroxi(metilfosfonoil), dimetilfosfinotioil, fosforodicloridoil. Null for another group, and for
   amides with groups on their nitrogen atoms (N,N-dimetilfosforamidoil), not provided. */
function describeOxoacylGroup(center, from, blocked, adj, atoms) {
  const heavy = atom => adj[atom].filter(edge => atoms[edge.i].el !== 'H'),
    bondSum = adj[center].reduce((sum, edge) => sum + edge.o, 0),
    inner = new Set([...blocked, from, center]),
    reached = new Set(),
    infixes = [],
    organyls = [],
    groups = [];
  if (!adj[center].some(edge => edge.i === from && edge.o === 1)) return null;
  if (atoms[center].q || bondSum + hydrogensOf(atoms[center], bondSum) !== 5) return null;
  let doubles = 0;
  for (const edge of heavy(center)) {
    if (edge.i === from) continue;
    const { el, q } = atoms[edge.i],
      beyond = heavy(edge.i).filter(item => item.i !== center),
      // -NH2, -NH-NH2 and =NH, =N-NH2.
      hydrazine =
        el === 'N' && beyond.length === 1 && atoms[beyond[0].i].el === 'N' && heavy(beyond[0].i).length === 1,
      halide = edge.o === 1 && halideGroup(edge.i, center, adj, atoms);
    // The groups on the central atom are separate branches (otherwise it would be in a ring).
    const side = inner.has(edge.i) ? null : collectConnectedAtoms(edge.i, inner, adj, atoms);
    if (!side || side.some(atom => reached.has(atom))) return null;
    for (const atom of side) reached.add(atom);
    if (halide) infixes.push(halide.group);
    else if (q) return null;
    else if (edge.o === 2) {
      doubles++;
      if (el === 'N' && (!beyond.length || (hydrazine && beyond[0].o === 1)))
        infixes.push(beyond.length ? 'hydrazone' : 'imide');
      else if (!CHALCOGENS.includes(el) || beyond.length) return null;
      else if (el !== 'O') infixes.push(el);
    } else if (edge.o !== 1) return null;
    else if (el === 'C') organyls.push(describeAlkyl(edge.i, inner, adj, atoms));
    else if (el === 'N' && (!beyond.length || (hydrazine && beyond[0].o === 1)))
      infixes.push(beyond.length ? 'hydrazide' : 'amide');
    else if (CHALCOGENS.includes(el) && !isRingAtom(edge.i, adj, atoms)) {
      // An acyl group beyond the chalcogen atom makes an anhydride (P-67.1.3.3).
      if (beyond.length > 1 || beyond.some(item => atoms[item.i].el !== 'C')) return null;
      if (beyond.some(({ i }) => hasHeteroMultipleBond(i, adj, atoms))) return null;
      groups.push(heteroSubstituentPrefix(center, edge, inner, adj, atoms));
    } else return null;
  }
  return doubles === 1 ? phosphorylPrefix(organyls, groups, { element: atoms[center].el, infixes }) : null;
}
/* P-63.2.2, P-63.2.5: the prefix of -SH, -SeH, -TeH and the ending of R-S-, R-Se-, R-Te-
   (metilsulfanil, metilselanil, metiltelanil). */
const CHALCOGENYL_ENDINGS = Object.freeze({ S: 'sulfanil', Se: 'selanil', Te: 'telanil' });
/* P-63.3, P-63.4.2: the group -X-Y-R or -X-Y-H of two oxygen, sulfur, selenium or tellurium atoms:
   metilperoxi, metildissulfanil, (metilsulfanil)oxi, metoxissulfanil; hidroperoxi, dissulfanil,
   sulfaniloxi, hidroxissulfanil. Undefined when `start` begins none; null when the group on it
   cannot be named, or when a carbon beside it has a double bond to a heteroatom (a thioperoxy acid
   and its esters). */
function describeChalcogenPair(start, from, blocked, adj, atoms) {
  const heavy = atom => adj[atom].filter(edge => atoms[edge.i].el !== 'H'),
    ending = atom => (atoms[atom].el === 'O' ? 'oxi' : CHALCOGENYL_ENDINGS[atoms[atom].el]),
    others = heavy(start).filter(edge => edge.i !== from),
    [{ i: next, o: order } = {}] = others;
  if (others.length !== 1 || order !== 1 || !ending(start) || !ending(next)) return undefined;
  const beyond = heavy(next).filter(edge => edge.i !== start);
  if (atoms[start].q || atoms[next].q || blocked.has(next) || beyond.length > 1) return undefined;
  // P-68.4.1.1: three or more identical atoms are a chain (metiltrissulfanil).
  if (
    beyond.length &&
    atoms[beyond[0].i].el === atoms[start].el &&
    atoms[next].el === atoms[start].el &&
    !atoms[beyond[0].i].q
  )
    return describeHeteroChainGroup(start, from, blocked, adj, atoms) ?? null;
  const doubled = { oxi: 'peroxi', sulfanil: 'disulfanil', selanil: 'diselanil', telanil: 'ditelanil' },
    same = ending(start) === ending(next);
  // Not of a disulfide on an acyl group, a pseudoketone (1-(metildissulfanil)etan-1-ona).
  if (
    atoms[from].el === 'C' &&
    hasHeteroMultipleBond(from, adj, atoms) &&
    !(same && beyond.length && atoms[start].el !== 'O')
  )
    return null;
  if (!beyond.length) {
    if (same) return simplePrefix(ending(start) === 'oxi' ? 'hidroperoxi' : doubled[ending(start)]);
    return chalcogenylPrefix(simplePrefix(ending(next) === 'oxi' ? 'hidroxi' : ending(next)), ending(start));
  }
  const [{ i: root, o: bond }] = beyond;
  if (bond !== 1 || atoms[root].el !== 'C') return undefined;
  if (blocked.has(root) || hasHeteroMultipleBond(root, adj, atoms)) return null;
  const group = describeAlkyl(root, new Set([...blocked, from, start, next]), adj, atoms);
  return same
    ? chalcogenylPrefix(group, doubled[ending(start)])
    : chalcogenylPrefix(
        ending(next) === 'oxi' ? oxyPrefix(group) : chalcogenylPrefix(group, ending(next)),
        ending(start)
      );
}
/* P-62.3.1.1: an "-ilideno" group on an amino group, with the descriptor of the double bond between them
   ([(E)-benzilidenoamino]). */
function ylideneaminoPrefix(ylidene, nitrogen, root, atoms) {
  const kind = stereodescriptorsOf(atoms).double(nitrogen, root);
  return withStereodescriptors(aminoPrefix([ylidene]), kind ? [{ loc: 1, kind }] : []);
}
/* P-68.3.1.2.1, P-68.3.1.3.1, P-68.3.1.4.1: the group of a chain of two to four nitrogen atoms, its free
   valence, of `order`, on the first: {4-[(E)-fenildiazenil]fenil}, 2-hidraziniletil, 3,3-dimetiltriaz-1-en-1-il.
   Undefined when `first` begins none; null when it cannot be named. */
function describeNitrogenChainGroup(first, from, order, blocked, adj, atoms) {
  if (atoms[first].el !== 'N' || atoms[first].q || isRingAtom(first, adj, atoms)) return undefined;
  const chain = [first],
    orders = [],
    beyond = () =>
      adj[chain.at(-1)].filter(
        edge =>
          edge.i !== from &&
          !chain.includes(edge.i) &&
          atoms[edge.i].el === 'N' &&
          !isNitroOrNitroso(edge.i, chain.at(-1), adj, atoms)
      );
  for (let links = beyond(); links.length; links = beyond()) {
    const [{ i, o }] = links;
    // The amino group of a ring nitrogen is no hydrazine: (morfolin-4-il)amino.
    if (chain.length === 1 && links.length === 1 && isRingAtom(i, adj, atoms)) return undefined;
    // An ion of a hydrazide or hydrazine is named from its own parent.
    if (atoms[i].q) return undefined;
    if (links.length > 1 || blocked.has(i) || isRingAtom(i, adj, atoms)) return null;
    chain.push(i);
    orders.push(o);
  }
  if (chain.length === 1) return undefined;
  if (atoms[from].el === 'N') return null;
  const named = nitrogenChain(orders, { group: true });
  if (!named || order > (chain.length > 2 || orders[0] === 2 ? 1 : 2)) return null;
  const inner = new Set([...blocked, from, ...chain]),
    source = stereodescriptorsOf(atoms),
    prefixes = [],
    stereo = [],
    reached = [];
  for (const [k, atom] of chain.entries()) {
    const own = orders[k] === 2 && source.double(atom, chain[k + 1]);
    if (own) stereo.push({ loc: k + 1, kind: own });
    for (const edge of adj[atom]) {
      if (edge.i === from || chain.includes(edge.i) || atoms[edge.i].el === 'H') continue;
      if (blocked.has(edge.i)) return null;
      // P-66.3.2.3: an acyl group on nitrogen 2 of a hydrazine makes an acylhydrazido prefix (acetohidrazido).
      if (
        k === chain.length - 1 &&
        order === 1 &&
        orders[k - 1] === 1 &&
        isAcylCarbon(edge.i, new Set([atom]), adj, atoms)
      )
        return chain.length === 2 && orders[0] === 1 && !prefixes.length
          ? describeAcylhydrazidoGroup(first, from, atoms, adj)
          : null;
      const side = collectConnectedAtoms(edge.i, inner, adj, atoms),
        prefix = describeNitrogenSubstituent(atom, edge.i, adj, atoms, inner);
      if (!prefix || reached.some(other => side.some(i => other.has(i)))) return null;
      reached.push(new Set(side));
      prefixes.push({ loc: k + 1, prefix });
      const leaving = edge.o === 2 && source.double(atom, edge.i);
      if (leaving) stereo.push({ loc: k + 1, kind: leaving });
    }
  }
  const group =
    chain.length === 2
      ? hydrazinylPrefix(named.base, order, prefixes)
      : heteroChainylPrefix(named.name, 1, prefixes);
  return group && withStereodescriptors(group, stereo);
}
/* P-66.3.2.3: acetohidrazido, from the name of its hydrazide. */
function describeAcylhydrazidoGroup(first, from, atoms, adj) {
  const structure = structureOf(atoms),
    side = new Set(collectConnectedAtoms(first, new Set([from]), adj, atoms)),
    fragment = structure && !side.has(from) && extractSubstructure(structure.input, structure.idx, side);
  return fragment
    ? acylhydrazidoPrefixFromHydrazideName(nameFragmentOf(fragment, [...side], atoms)) || null
    : null;
}
/* P-62.3.1.2, P-68.3.1.1.2: a nitrogen double-bonded to `carbon`: imino, with the group on it
   (metilimino, hidroxiimino, etoxiimino); null for another nitrogen. */
function iminoPrefix(nitrogen, carbon, blocked, adj, atoms) {
  if (atoms[nitrogen].q) return null;
  const others = adj[nitrogen].filter(edge => edge.i !== carbon && atoms[edge.i].el !== 'H');
  if (!others.length) return simplePrefix('imino');
  if (others.length !== 1 || others[0].o !== 1 || blocked.has(others[0].i)) return null;
  const group = describeNitrogenSubstituent(nitrogen, others[0].i, adj, atoms, new Set([...blocked, carbon]));
  return group && chalcogenylPrefix(group, 'imino');
}
/* A group on the nitrogen of a suffix or of an imino prefix: a carbon group, "-ilideno" when it is
   double-bonded, or a hydroxy or alkoxy group or its analogues (P-66.1.1.3.2, P-68.3.1.1). */
export function describeNitrogenSubstituent(nitrogen, root, adj, atoms, blocked = new Set()) {
  const edge = adj[nitrogen].find(item => item.i === root),
    inner = new Set([...blocked, nitrogen]);
  if (atoms[root].el === 'C')
    return edge.o === 1
      ? describeAlkyl(root, inner, adj, atoms)
      : edge.o === 2
        ? describeYlidene(root, nitrogen, inner, adj, atoms)
        : null;
  // P-62.2.4, P-68.2: N-sililsilanamina.
  if (edge.o <= 2 && isMononuclearyl(root, adj, atoms) && !(edge.o === 1 && atoms[root].el === 'S'))
    return describeMononuclearylGroup(root, nitrogen, inner, adj, atoms);
  if (edge.o === 1 && HALOGENS.has(atoms[root].el))
    return heteroSubstituentPrefix(nitrogen, edge, inner, adj, atoms);
  // N-(morfolin-4-il)acetamida.
  if (edge.o === 1 && atoms[root].el === 'N' && isRingAtom(root, adj, atoms))
    return describeRingSubstituent(root, inner, adj, atoms);
  // P-66.1.1.3.2: N-(benzenosulfonil)acetamida.
  return edge.o === 1 &&
    (isNitrogenChalcogenGroup(root, nitrogen, adj, atoms) ||
      isSulfurAcyl(root, nitrogen, adj, atoms) ||
      isSulfamoylGroup(root, nitrogen, adj, atoms) ||
      isNitroOrNitroso(root, nitrogen, adj, atoms))
    ? heteroSubstituentPrefix(nitrogen, edge, inner, adj, atoms)
    : null;
}
/* A carbon group with a double free valence: a ring one, or a chain. */
function describeYlidene(root, from, blocked, adj, atoms) {
  return substituentRingAtoms(root, blocked, adj, atoms).has(root)
    ? describeRingSubstituent(root, blocked, adj, atoms, null, 2)
    : describeAlkylidene(root, from, blocked, adj, atoms);
}
const HALOGENS = new Set(['F', 'Cl', 'Br', 'I']);
/* P-67.1.4: whether an atom bonded to a chalcogen or nitrogen atom is the center of an acid of phosphorus,
   arsenic, antimony or sulfur with =O or its analogues, which gives an acyl group. */
function isOxoacidAcyl(center, from, adj, atoms) {
  const { el, q } = atoms[center],
    double = adj[center].filter(edge => edge.i !== from && isDoubleToHeteroatom(edge, atoms));
  if (q || !double.length || isRingAtom(center, adj, atoms)) return false;
  return ['P', 'As', 'Sb'].includes(el)
    ? double.length === 1
    : el === 'S' &&
        double.length <= 2 &&
        adj[center].filter(edge => atoms[edge.i].el !== 'H').length === double.length + 2;
}
/* The same on a chalcogen atom, where nitro and nitroso groups are acyl groups too (P-67.1.4.3.1); two sulfur,
   selenium or tellurium atoms belong to a chain instead. */
const isInorganicAcyl = (center, from, adj, atoms) =>
  isNitroOrNitroso(center, from, adj, atoms) ||
  ((atoms[from].el === 'O' || atoms[center].el !== 'S') && isOxoacidAcyl(center, from, adj, atoms));
/* P-65.3.2, P-66.1.1.4.2: a sulfonic or sulfinic acid group, its amide or its acyl group as a
   prefix: sulfo, sulfino, dimetilsulfamoil, aminosulfinil, (metilamino)sulfinil, metanosulfonil,
   4-metilbenzeno-1-sulfonil. Undefined when the sulfur is
   none of these; null when its group cannot be named. */
function describeSulfurGroup(sulfur, from, blocked, adj, atoms) {
  const heavy = i => adj[i].filter(edge => atoms[edge.i].el !== 'H'),
    others = heavy(sulfur).filter(edge => edge.i !== from),
    oxo = others.filter(edge => atoms[edge.i].el === 'O' && edge.o === 2 && !atoms[edge.i].q),
    rest = others.filter(edge => !oxo.includes(edge));
  if (atoms[sulfur].q || (oxo.length !== 1 && oxo.length !== 2) || rest.length !== 1) return undefined;
  const [{ i: hetero, o: order }] = rest,
    beyond = heavy(hetero).filter(edge => edge.i !== sulfur);
  if (order !== 1 || atoms[hetero].q) return undefined;
  // P-65.3.2.2.2: of selenium and tellurium, the acyl groups only: (etanosseleninil)benzeno.
  if (atoms[sulfur].el !== 'S' && atoms[hetero].el !== 'C') return undefined;
  if (atoms[hetero].el === 'O' && !beyond.length) return simplePrefix(oxo.length === 2 ? 'sulfo' : 'sulfino');
  // P-65.3.2.2.2: on a ring nitrogen atom it is the acyl group too, piperazina-1-sulfonil.
  if (atoms[hetero].el === 'C' || (atoms[hetero].el === 'N' && isRingAtom(hetero, adj, atoms)))
    return blocked.has(hetero)
      ? null
      : withDescriptorOf(
          sulfur,
          atoms,
          describeAcylSubstituent(sulfur, new Set([...blocked, from]), adj, atoms)
        );
  // P-65.5.4, P-65.6.3.2.3: clorossulfonil, metoxissulfonil, fenoxissulfinil.
  if (['F', 'Cl', 'Br', 'I', 'O'].includes(atoms[hetero].el)) {
    if (beyond.length > 1 || beyond.some(edge => atoms[edge.i].el !== 'C')) return undefined;
    // P-65.7.6.2: an anhydride, [(acetiloxi)sulfonil]metanossulfônico.
    const inner = new Set([...blocked, from, sulfur, hetero]);
    if (beyond.length && isAcylCarbon(beyond[0].i, inner, adj, atoms)) {
      const acyl = describeAlkyl(beyond[0].i, inner, adj, atoms);
      return acyl && chalcogenylPrefix(oxyPrefix(acyl), oxo.length === 2 ? 'sulfonil' : 'sulfinil');
    }
    return chalcogenylPrefix(
      heteroSubstituentPrefix(sulfur, rest[0], new Set([...blocked, from]), adj, atoms),
      oxo.length === 2 ? 'sulfonil' : 'sulfinil'
    );
  }
  if (atoms[hetero].el !== 'N') return undefined;
  // P-66.3.2.1: hidrazinassulfonil, 2-fenil-hidrazina-1-sulfonil.
  if (
    beyond.some(
      edge => edge.o === 1 && atoms[edge.i].el === 'N' && !isNitroOrNitroso(edge.i, hetero, adj, atoms)
    )
  ) {
    const hydrazinyl = heteroSubstituentPrefix(
        sulfur,
        rest[0],
        new Set([...blocked, from]),
        adj,
        atoms
      )?.text,
      acyl = oxo.length === 2 ? 'sulfonil' : 'sulfinil';
    if (hydrazinyl === 'hidrazinil') return acylPrefix('hidrazina' + acyl, true);
    return hydrazinyl?.endsWith('hidrazin-1-il')
      ? acylPrefix(hydrazinyl.slice(0, -'-1-il'.length) + 'a-1-' + acyl, true)
      : null;
  }
  const inner = new Set([...blocked, from, sulfur, hetero]);
  if (beyond.some(edge => edge.o !== 1 || atoms[edge.i].el !== 'C' || inner.has(edge.i))) return null;
  const sides = beyond.map(edge => new Set(collectConnectedAtoms(edge.i, inner, adj, atoms)));
  if (sides.length === 2 && [...sides[0]].some(atom => sides[1].has(atom))) return null;
  const groups = beyond.map(edge => describeAlkyl(edge.i, inner, adj, atoms));
  if (groups.some(group => !group)) return null;
  return oxo.length === 2 ? sulfamoylPrefix(groups) : chalcogenylPrefix(aminoPrefix(groups), 'sulfinil');
}
/* P-72.6.1, P-72.6.2: an anionic characteristic group on `from`, a prefix beside the senior anion:
   oxido, sulfido, carboxilato, sulfonato, sulfinato, fosfonato, arsonato. Null when `start` is none of these. */
function anionicGroup(start, from, adj, atoms) {
  const heavy = i => adj[i].filter(edge => atoms[edge.i].el !== 'H'),
    terminal = edge => heavy(edge.i).length === 1,
    link = heavy(start).find(edge => edge.i === from),
    others = heavy(start).filter(edge => edge.i !== from),
    { el, q } = atoms[start];
  if (link?.o !== 1) return null;
  if (q === -1 && !others.length)
    return el === 'O' || el === 'S' ? { name: el === 'O' ? 'oxido' : 'sulfido', atoms: [start] } : null;
  if (
    q ||
    !['C', 'S', 'P', 'As'].includes(el) ||
    !others.every(edge => atoms[edge.i].el === 'O' && terminal(edge))
  )
    return null;
  const oxo = others.filter(edge => edge.o === 2 && !atoms[edge.i].q),
    oxide = others.filter(edge => edge.o === 1 && atoms[edge.i].q === -1);
  if (oxo.length + oxide.length !== others.length) return null;
  // Every hydroxy group without its hydron: with one left, the prefix is another.
  if (el === 'P' || el === 'As')
    return oxo.length === 1 && oxide.length === 2
      ? { name: el === 'P' ? 'fosfonato' : 'arsonato', atoms: [start, ...others.map(edge => edge.i)] }
      : null;
  if (oxide.length !== 1) return null;
  const name = el === 'C' ? [null, 'carboxilato'][oxo.length] : [null, 'sulfinato', 'sulfonato'][oxo.length];
  return name ? { name, atoms: [start, ...others.map(edge => edge.i)] } : null;
}
/* P-72.6.1: the group of an oxoanion on an oxygen, sulfur or nitrogen atom: fosfonatooxi, (fosfonato)amino. */
const isOxoanionAcyl = (atom, from, adj, atoms) =>
  ['S', 'P', 'As'].includes(atoms[atom].el) &&
  !atoms[atom].q &&
  Boolean(anionicGroup(atom, from, adj, atoms));
/* The atoms of the anionic groups of a set of atoms. */
export function anionicGroupAtoms(members, adj, atoms) {
  const found = new Set();
  for (const start of members)
    for (const edge of adj[start])
      for (const atom of anionicGroup(start, edge.i, adj, atoms)?.atoms ?? []) found.add(atom);
  return found;
}
function heteroSubstituentPrefix(carbon, edge, blocked, adj, atoms) {
  // A ring with its free valence on a heteroatom (morfolin-4-il).
  if (edge.o === 1 && !atoms[edge.i].q && isRingAtom(edge.i, adj, atoms))
    return describeRingSubstituent(edge.i, blocked, adj, atoms);
  const atom = atoms[edge.i],
    anionic = anionicGroup(edge.i, carbon, adj, atoms);
  if (anionic) return simplePrefix(anionic.name);
  // =O on a substituent carbon is oxo (2-oxoethyl), unless the carbon also bears OH: that is a
  // carboxy group, cited differently.
  if (
    atom.el === 'O' &&
    edge.o === 2 &&
    (atom.q || 0) === 0 &&
    adj[edge.i].filter(item => atoms[item.i].el !== 'H').length === 1
  )
    // On the phosphorus atom of a chain (P-51.4.1.1) they are separate prefixes: hidroxi, oxo.
    return adj[carbon].some(
      item =>
        atoms[carbon].el !== 'P' &&
        atoms[item.i].el === 'O' &&
        item.o === 1 &&
        adj[item.i].filter(x => atoms[x.i].el !== 'H').length === 1
    )
      ? null
      : simplePrefix('oxo');
  if (REPLACEMENT_CHALCOGENS[atom.el] && isDoubleChalcogen(edge, adj, atoms))
    return simplePrefix(REPLACEMENT_CHALCOGENS[atom.el].ylidene);
  // P-61.3, P-61.4, P-61.5, P-61.9: nitro, azido, nitroso and isocyano.
  if (edge.o === 1 && isNitroGroup(edge.i, carbon, adj, atoms)) return simplePrefix('nitro');
  if (edge.o === 1 && isIsocyanoGroup(edge.i, carbon, adj, atoms)) return simplePrefix('isociano');
  if (isDiazoGroup(edge.i, carbon, adj, atoms)) return simplePrefix('diazo');
  if (atom.q === 1)
    return edge.o === 1 && ringSystemAtoms(edge.i, blocked, adj, atoms).length
      ? describeRingCationGroup(edge.i, blocked, adj, atoms)
      : cationicPrefix(edge.i, edge, blocked, adj, atoms);
  const mononuclearyl =
    isMononuclearyl(edge.i, adj, atoms) && describeMononuclearylGroup(edge.i, carbon, blocked, adj, atoms);
  if (mononuclearyl) return mononuclearyl;
  // "(trimetilsilil)oxi".
  if (atom.el === 'O' && edge.o === 1 && !atom.q) {
    const others = adj[edge.i].filter(item => item.i !== carbon && atoms[item.i].el !== 'H');
    if (
      others.length === 1 &&
      isMononuclearyl(others[0].i, adj, atoms) &&
      !isSulfurAcyl(others[0].i, edge.i, adj, atoms) &&
      !isOxoacidAcyl(others[0].i, edge.i, adj, atoms)
    )
      return oxyPrefix(
        describeMononuclearylGroup(others[0].i, edge.i, new Set([...blocked, carbon]), adj, atoms)
      );
  }
  if (edge.o === 1 && isAzidoGroup(edge.i, carbon, adj, atoms)) return simplePrefix('azido');
  if (edge.o === 1 && isNitrosoGroup(edge.i, carbon, adj, atoms)) return simplePrefix('nitroso');
  const isocyanate = edge.o === 1 && isocyanatePrefixName(edge.i, carbon, adj, atoms);
  if (isocyanate) return simplePrefix(isocyanate);
  const nitrogens = describeNitrogenChainGroup(edge.i, carbon, edge.o, blocked, adj, atoms);
  if (nitrogens !== undefined) return nitrogens;
  if (edge.o === 2 && atom.el === 'N') return iminoPrefix(edge.i, carbon, blocked, adj, atoms);
  if (edge.o !== 1 || (atom.q || 0) !== 0) return null;
  if (['S', 'Se', 'Te'].includes(atom.el)) {
    const group = describeSulfurGroup(edge.i, carbon, blocked, adj, atoms);
    if (group !== undefined) return group;
  }
  const pair = describeChalcogenPair(edge.i, carbon, blocked, adj, atoms);
  if (pair !== undefined) return pair;
  const others = adj[edge.i].filter(item => item.i !== carbon && atoms[item.i].el !== 'H');
  // P-62.3.1.1, P-66.4.1.2.1.3: -N=CRR′ is (alkylidene)amino, "(diaminometilideno)amino".
  if (atom.el === 'N' && others.length === 1 && others[0].o === 2 && atoms[others[0].i].el === 'C') {
    if (blocked.has(others[0].i)) return null;
    const ylidene = describeYlidene(others[0].i, edge.i, new Set([...blocked, edge.i]), adj, atoms);
    return ylidene && ylideneaminoPrefix(ylidene, edge.i, others[0].i, atoms);
  }
  // P-66.1.1.4.4: a sulfonamido or sulfinamido group (metanosulfonamido).
  if (atom.el === 'N' && others.length === 1 && isSulfurAcyl(others[0].i, edge.i, adj, atoms)) {
    if (blocked.has(others[0].i)) return null;
    const acyl = describeSulfurGroup(others[0].i, edge.i, blocked, adj, atoms);
    return acyl?.kind === 'acyl' ? acylaminoPrefixFromAcyl(acyl) : null;
  }
  // The same with a carbon group on its nitrogen: 2-(N-metilacetamido)etil.
  if (
    atom.el === 'N' &&
    others.length === 2 &&
    others.every(x => (x.o === 1 && atoms[x.i].el === 'C') || isSulfurAcyl(x.i, edge.i, adj, atoms))
  ) {
    const acyl = others.find(
      x =>
        isSulfurAcyl(x.i, edge.i, adj, atoms) ||
        (isAcylCarbon(x.i, new Set([edge.i]), adj, atoms) &&
          !oxalicPrefix(x.i, new Set([edge.i]), adj, atoms))
    );
    if (acyl) {
      const side = new Set(collectConnectedAtoms(edge.i, new Set([carbon]), adj, atoms));
      return side.has(carbon) || [...side].some(i => blocked.has(i))
        ? null
        : describeSubstitutedAcylamino(side, acyl.i, atoms);
    }
  }
  // Silyl groups on O, S, Se and N, and boranyl groups on N: (trimetilsilil)amino, sililsulfanil.
  // On oxygen and nitrogen, phosphorus, arsenic, antimony and boron make acids and their amides.
  const isGroupCenter = i =>
    atoms[i].el === 'C' ||
    (isMononuclearyl(i, adj, atoms) &&
      (!ACID_FORMERS.includes(atoms[i].el) || (atom.el === 'N' && atoms[i].el === 'B')));
  // P-68.3.1.1.1.5: aminooxi, aminossulfanil, hidroxiamino.
  const isAdmitted = item =>
    isGroupCenter(item.i) ||
    // [cloro(metil)amino], clorossulfanil.
    (['N', 'S'].includes(atom.el) && HALOGENS.has(atoms[item.i].el)) ||
    // P-65.3.2.2.2, P-67.1.4.1.3, P-67.1.4.4.2: (metanossulfonil)oxi, sulfooxi, (dimetoxifosforil)amino,
    // (metoxissulfonil)amino.
    (atom.el === 'O' && isSulfurAcyl(item.i, edge.i, adj, atoms)) ||
    (atom.el === 'N' &&
      (isOxoacidAcyl(item.i, edge.i, adj, atoms) || isNitroOrNitroso(item.i, edge.i, adj, atoms))) ||
    (CHALCOGENS.includes(atom.el) && isInorganicAcyl(item.i, edge.i, adj, atoms)) ||
    (['O', 'S', 'N'].includes(atom.el) && isOxoanionAcyl(item.i, edge.i, adj, atoms)) ||
    (atom.el === 'N'
      ? isNitrogenChalcogenGroup(item.i, edge.i, adj, atoms)
      : ['O', 'S'].includes(atom.el) && isOxyNitrogen(item.i, edge.i, adj, atoms));
  if (others.some(item => blocked.has(item.i) || item.o !== 1 || !isAdmitted(item))) return null;
  const inner = new Set([...blocked, edge.i]),
    names = others.map(item =>
      isOxoanionAcyl(item.i, edge.i, adj, atoms)
        ? simplePrefix(anionicGroup(item.i, edge.i, adj, atoms).name)
        : describeGroup(item.i, edge.i, inner, adj, atoms)
    );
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
  const chalcogenyl = CHALCOGENYL_ENDINGS[atom.el];
  if (chalcogenyl)
    return others.length === 0
      ? simplePrefix(chalcogenyl)
      : others.length === 1
        ? chalcogenylPrefix(names[0], chalcogenyl)
        : null;
  if (atom.el === 'N') {
    // P-66.1.1.4.4: an N-acyl amino group is an acylamido prefix (N-alkyl acylamido not provided).
    const acyl = others.filter(item => isAcylCarbon(item.i, inner, adj, atoms));
    if (acyl.length || others.some(item => isImidoylCarbon(item.i, inner, adj, atoms)))
      return names.some(isOxalicPrefix)
        ? aminoPrefix(names)
        : others.length === 1
          ? acylaminoPrefixFromAcyl(names[0])
          : null;
    return aminoPrefix(names);
  }
  return null;
}
/* P-66.1.1.4.4: an amide with another group on its nitrogen atom as a prefix (N-metilacetamido), named
   from the amide: `side` holds its atoms, `acyl` the one with the double-bonded oxygen. */
function describeSubstitutedAcylamino(side, acyl, atoms) {
  const structure = structureOf(atoms),
    fragment = structure && extractSubstructure(structure.input, structure.idx, side);
  return fragment ? acylaminoPrefixFromAmideName(nameFragmentOf(fragment, side, atoms, acyl)) || null : null;
}
/* The atoms of the ring system of `root`; none when it is in no ring. */
function ringSystemAtoms(root, blocked, adj, atoms) {
  const cyclic = substituentRingBonds(root, blocked, adj, atoms);
  if (!cyclic.atoms.has(root)) return [];
  const ring = [root];
  for (const atom of ring)
    for (const edge of adj[atom]) if (cyclic.has(atom, edge.i) && !ring.includes(edge.i)) ring.push(edge.i);
  return ring;
}
/* P-29.2/P-32.1: a monocyclic carbocycle substituent, phenyl or cycloalkyl, numbered from its free
   valence (locant 1) to give lowest locants to its prefixes, then (P-31.1.4.3.4) the lowest locant
   to the prefix cited first. label(ringAtom,edge,ringSet) names each exocyclic group. `bond` is
   the order of the free valence: 2 for a ring "-ilideno" group (P-29.2: ciclo-hexilideno), whose
   atom has no ring double bond and may take indicated or added hydrogen (P-31.1.4.2.4). */
function describeRingSubstituent(root, blocked, adj, atoms, label = null, bond = 1) {
  const group = describeRingGroupOf(root, blocked, adj, atoms, label, bond);
  return bond === 2 ? ylidenePrefix(group) : group;
}
/* P-73.6: a group of a ring with one cationic atom ((piridin-1-io-1-il)acetato), named as its carboxylate
   (ringCationylName). Null for one with other charges or with stereodescriptors. */
function describeRingCationGroup(root, blocked, adj, atoms) {
  const side = collectSubstituentAtoms(root, blocked, adj, atoms),
    heavy = side.filter(i => atoms[i].el !== 'H'),
    charged = heavy.filter(i => atoms[i].q);
  if (charged.length !== 1 || atoms[charged[0]].q !== 1 || heavy.some(i => atoms[i].stereo)) return null;
  const at = new Map(heavy.map((i, k) => [i, k])),
    atom = (el, q, id) => ({ el, q, id, x: 0, y: 0, stereo: null }),
    fragment = { atoms: heavy.map((i, k) => atom(atoms[i].el, atoms[i].q || 0, k)), bonds: [] },
    [carbon, oxo, ion] = [0, 1, 2].map(k => heavy.length + k);
  for (const i of heavy)
    for (const edge of adj[i])
      if (at.has(edge.i) && i < edge.i) {
        if (edge.dir) return null;
        fragment.bonds.push({ a: at.get(i), b: at.get(edge.i), o: edge.o });
      }
  fragment.atoms.push(atom('C', 0, carbon), atom('O', 0, oxo), atom('O', -1, ion));
  fragment.bonds.push(
    { a: at.get(root), b: carbon, o: 1 },
    { a: carbon, b: oxo, o: 2 },
    { a: carbon, b: ion, o: 1 }
  );
  // Not kept with the names of the fragments that are carboxylates themselves, numbered otherwise.
  return ringCationylPrefix(
    ringCationylName(nameStructureIUPACInternal({ ...fragment, asSubstituent: true }))
  );
}
function describeRingGroupOf(root, blocked, adj, atoms, label, bond) {
  if (bond === 1 && ringSystemAtoms(root, blocked, adj, atoms).some(i => atoms[i].q === 1))
    return describeRingCationGroup(root, blocked, adj, atoms);
  if (!['C', 'N', 'P', 'Si', 'B'].includes(atoms[root].el) || (atoms[root].q || 0) !== 0) return null;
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
  if (
    ring.some(
      i => !(atoms[i].el === 'C' || HANTZSCH_ELEMENTS.includes(atoms[i].el)) || (atoms[i].q || 0) !== 0
    )
  )
    return null;
  if (bond === 1) {
    const phane = describePhaneGroup(root, blocked, adj, atoms);
    if (phane !== undefined) return phane;
  }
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
  if (isMacrocycle(ring.map(i => atoms[i].el)))
    return describeRingSystemSubstituent(root, ringSet, blocked, adj, atoms, label, bond);
  if (ring.some(i => atoms[i].el !== 'C'))
    return describeHeteroRingSubstituent(root, ringSet, blocked, adj, atoms, label, bond);
  // Phenyl, or a cycloalkyl or cycloalkenyl group.
  const size = ring.length,
    phenyl = size === 6 && isAromaticCarbocycle(ring, adj, atoms);
  if (!phenyl && !IUPAC_STEMS[size]) return null;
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
          : describeYlidene(edge.i, ringAtom, exclude, adj, atoms)
        : heteroSubstituentPrefix(ringAtom, edge, exclude, adj, atoms));
  const centers = ringStereocenters(ring, atoms, exclude);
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
    // P-31.1.4.2.4: the free valence is at locant 1; the multiple bonds have the next lowest ones.
    const doubles = [],
      triples = [];
    for (let k = 0; k < size && !phenyl; k++) {
      const { o } = adj[order[k]].find(edge => edge.i === order[(k + 1) % size]);
      if (o === 1) continue;
      // A multiple bond closing the ring has a compound locant; the other direction gives 1.
      if (k === size - 1 || (o !== 2 && o !== 3)) valid = false;
      (o === 2 ? doubles : triples).push(k + 1);
    }
    if (!valid) continue;
    const locants = entries.map(entry => entry.loc).sort((a, b) => a - b);
    const citationOrder = entries
      .slice()
      .sort((a, b) => comparePrefixes(a.prefix, b.prefix) || a.loc - b.loc)
      .map(entry => entry.loc);
    const stereo = locatedStereodescriptors(centers, atom => order.indexOf(atom) + 1);
    choices.push({
      entries,
      stereo,
      doubles,
      triples,
      score: [
        [...doubles, ...triples].sort((a, b) => a - b),
        doubles,
        locants,
        citationOrder,
        stereochemicalDescriptorScore(stereo)
      ]
    });
  }
  if (!choices.length) return null;
  choices.sort((a, b) => compareNumberingKeys(a.score, b.score));
  const [{ entries, stereo, doubles, triples }] = choices;
  return withStereodescriptors(ringPrefix(size, phenyl, entries, doubles, triples), stereo);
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
    centers = ringStereocenters(ringSet, atoms, blocked);
  if (!exocyclic || !centers) return null;
  let best = null;
  for (const path of fused.numberings) {
    const locant = atom => template.locants[path.indexOf(atom)],
      attachment = locant(root),
      // P-31.1.4.3.4: so does one on nitrogen (3,4-di-hidroquinolin-1(2H)-il).
      exo =
        bond === 2 || atoms[root].el === 'N' || template.neighbors[path.indexOf(root)].length > 2
          ? [attachment]
          : [],
      splits = hydrogenationSplits(
        path.filter(atom => saturated.has(atom)).map(locant),
        exo,
        template.indicatedCount,
        locants => Boolean(fusedDoubleBonds(template, locants))
      ),
      hydrogenation = freeValenceHydrogenation(splits, attachment, atoms[root].el, bond);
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
            : describeYlidene(edge.i, ringAtom, exclude, adj, atoms)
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
    centers = ringStereocenters(ringSet, atoms, blocked);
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
  if (!kind) return null;
  // P-28.2: a ring assembly, never one ring on the other (a double junction is not provided).
  if ((kind.partial || bond === 2) && ring.some(atom => joinsRingOfSameAtoms(atom, ring, adj, atoms)))
    return null;
  const indicated = new Set(ring.filter((_, k) => kind.indicated[k]));
  // A double free valence on a mancude ring takes the indicated hydrogen (4H-piran-4-ilideno).
  if (bond === 2 && kind.mancude && !kind.partial && !indicated.has(root)) return null;
  const exclude = new Set([...blocked, ...ring]),
    nameExocyclic =
      label ||
      ((ringAtom, edge) =>
        atoms[edge.i].el === 'C'
          ? edge.o === 1
            ? describeAlkyl(edge.i, exclude, adj, atoms)
            : describeYlidene(edge.i, ringAtom, exclude, adj, atoms)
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
  const centers = ringStereocenters(ring, atoms, exclude);
  if (!centers) return null;
  let best = null;
  for (let start = 0; start < size; start++)
    for (const direction of [1, -1]) {
      const path = Array.from({ length: size }, (_, j) => ring[(start + direction * j + 2 * size) % size]),
        locant = atom => path.indexOf(atom) + 1,
        entries = exocyclic.map(item => ({ prefix: item.prefix, loc: locant(item.atom) })),
        stereo = locatedStereodescriptors(centers, locant),
        elements = path.map(i => atoms[i].el),
        // P-31.1.4.2.4: a partially hydrogenated ring, from its mancude parent.
        hydrogenation = kind.partial
          ? freeValenceHydrogenation(
              hydroDescriptions(
                elements,
                path.flatMap((i, k) => (kind.partial[ring.indexOf(i)] ? [k + 1] : [])),
                bond === 2 || atoms[root].el === 'N' ? [locant(root)] : []
              ),
              locant(root),
              atoms[root].el,
              bond
            )
          : { indicated: path.flatMap((i, k) => (indicated.has(i) ? [k + 1] : [])), added: [], hydro: [] };
      if (!hydrogenation) continue;
      const key = [
        ...heteromonocycleNumberingKey(
          elements,
          path.map((_, k) => hydrogenation.indicated.includes(k + 1))
        ),
        [locant(root)],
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
        best = { key, path, entries, stereo, hydrogenation };
    }
  if (!best) return null;
  return withStereodescriptors(
    heteroRingPrefix(
      {
        elements: best.path.map(i => atoms[i].el),
        ...best.hydrogenation,
        mancude: kind.mancude
      },
      best.path.indexOf(root) + 1,
      best.entries
    ),
    best.stereo
  );
}
/* P-65.1.7.2, P-66.1.1.4.1.2: the groups -CO-COOH (oxalo) and -CO-CO-NH2 (oxamoil), or null. */
function oxalicPrefix(start, blocked, adj, atoms) {
  const heavy = atom => adj[atom].filter(edge => atoms[edge.i].el !== 'H'),
    isOxo = edge => edge.o === 2 && isDoubleChalcogen(edge, adj, atoms) && atoms[edge.i].el === 'O',
    others = heavy(start).filter(edge => !blocked.has(edge.i)),
    second = others.find(edge => atoms[edge.i].el === 'C' && edge.o === 1)?.i;
  if (atoms[start].el !== 'C' || others.length !== 2 || second === undefined || !others.some(isOxo))
    return null;
  if (isCarboxyCarbon(second, adj, atoms)) return simplePrefix('oxalo');
  const beyond = heavy(second).filter(edge => edge.i !== start);
  return beyond.length === 2 &&
    beyond.some(isOxo) &&
    beyond.some(
      edge => edge.o === 1 && atoms[edge.i].el === 'N' && !atoms[edge.i].q && heavy(edge.i).length === 1
    )
    ? simplePrefix('oxamoil')
    : null;
}
const isOxalicPrefix = prefix => OXALIC_PREFIXES.some(name => isPrefix(prefix, name));
/* The name of a structure cut from the molecule that owns `atoms` (the acid, amide or hydrazide of
   an acyl group), its atoms those of `side` in order. P-93.5: a descriptor cited in it is that of
   the whole molecule, on which the CIP ranking depends; null when the fragment gives another.
   suffixAt: the atom whose group is the suffix (nameSuffixedFragmentIUPAC). */
function nameFragmentOf(fragment, side, atoms, suffixAt = null) {
  if (!fragment) return null;
  // The descriptor of a sulfur atom with the free valence is cited before the prefix.
  const members = [...side],
    isCenter = atom => atom === suffixAt && atoms[atom].el !== 'C';
  members.forEach((old, i) => {
    if (!atoms[old].stereo || isCenter(old)) fragment.atoms[i].stereo = null;
  });
  if (!sameStereodescriptors(fragment, i => (isCenter(members[i]) ? undefined : members[i]), atoms))
    return null;
  return suffixAt === null
    ? nameFragmentIUPAC(fragment)
    : nameSuffixedFragmentIUPAC(fragment, members.indexOf(suffixAt));
}
/* Whether the marked atoms and double bonds of `fragment` have the descriptors of the atoms
   `original(i)` they stand for in the view that owns `atoms`. */
function sameStereodescriptors(fragment, original, atoms) {
  const whole = stereodescriptorsOf(atoms),
    marked = fragment.atoms.some(atom => atom.stereo) || fragment.bonds.some(bond => bond.dir),
    view = marked ? createMoleculeView(fragment) : null;
  if (!view) return !marked;
  const own = stereodescriptorsOf(view.atoms);
  return (
    fragment.atoms.every((_, i) => {
      const old = original(i);
      if (old === undefined) return true;
      const kind = own.tetra(i);
      return kind !== undefined && kind === whole.tetra(old);
    }) &&
    view.edges.every(
      ({ a, c, o }) =>
        o !== 2 ||
        original(a) === undefined ||
        original(c) === undefined ||
        own.double(a, c) === whole.double(original(a), original(c))
    )
  );
}
/* P-65.1.7: a substituent attached through a carbonyl carbon (bearing no other heteroatom) is an acyl
   group, named from its acid: -oic acid → -oyl, -carboxylic acid → -carbonyl (benzoyl). */
function describeAcylSubstituent(start, blocked, adj, atoms) {
  const oxalic = oxalicPrefix(start, blocked, adj, atoms);
  if (oxalic) return oxalic;
  const side = new Set(collectConnectedAtoms(start, blocked, adj, atoms)),
    structure = structureOf(atoms),
    link = adj[start].find(edge => blocked.has(edge.i) && atoms[edge.i].el !== 'H')?.i;
  if (!structure || link === undefined) return null;
  const acidName = nameFragmentOf(
    extractAcidFragment(structure.input, structure.idx, side, start, link),
    side,
    atoms,
    start
  );
  // The acid group of the fragment must be the one with the free valence.
  return acidName && acidCenterElement(acidName) === atoms[start].el
    ? acylPrefixFromAcidName(acidName)
    : null;
}
/* A one-carbon group -CO-X, X a heteroatom, as the prefix of its class (the carbon cannot be part
   of a chain, P-65.1.2.3): carboxy, alkoxycarbonyl (P-65.6.3.2.3), carbamoyl and its N-substituted
   forms (P-66.1.1.4.3), carbonohalidoyl (P-65.5.3). Null when such a group has no prefix here;
   undefined when the carbon is not such a group. */
/* P-62.3.1.2, P-65.1.7.2.2: the carbon of an imidoyl group -C(=NR)-R′ or -CH=NH, outside `blocked`:
   =N outside a ring with at most one group on it, the other neighbors carbon. */
function isImidoylCarbon(carbon, blocked, adj, atoms) {
  if (atoms[carbon].el !== 'C' || atoms[carbon].q || isRingAtom(carbon, adj, atoms)) return false;
  const others = adj[carbon].filter(edge => atoms[edge.i].el !== 'H' && !blocked.has(edge.i)),
    imino = others.filter(edge => edge.o === 2 && atoms[edge.i].el === 'N');
  if (imino.length !== 1 || others.some(edge => edge !== imino[0] && atoms[edge.i].el !== 'C')) return false;
  const nitrogen = imino[0].i,
    beyond = adj[nitrogen].filter(edge => edge.i !== carbon && atoms[edge.i].el !== 'H');
  return (
    !atoms[nitrogen].q &&
    beyond.length <= 1 &&
    beyond.every(
      edge => edge.o === 1 && (atoms[edge.i].el === 'C' || isOxyNeighbor(edge.i, nitrogen, adj, atoms))
    )
  );
}
/* Whether that group is named as an acyl group: on a ring or a heteroatom (P-62.3.1.2), and with
   an unsubstituted nitrogen when its carbon has no other carbon group (P-68.3.1.1.2: 4-[(ethoxyimino)
   methyl]benzene-1-sulfonic acid, but N-hydroxybenzenecarboximidoyl, P-65.1.7.2.2). */
function isImidoylGroup(carbon, blocked, adj, atoms) {
  if (!isImidoylCarbon(carbon, blocked, adj, atoms)) return false;
  const from = adj[carbon].find(edge => blocked.has(edge.i) && atoms[edge.i].el !== 'H');
  if (!from || (atoms[from.i].el === 'C' && !isRingAtom(from.i, adj, atoms))) return false;
  const others = adj[carbon].filter(edge => atoms[edge.i].el !== 'H' && edge !== from),
    nitrogen = others.find(edge => edge.o === 2).i;
  return others.length > 1 || adj[nitrogen].filter(edge => atoms[edge.i].el !== 'H').length === 1;
}
/* The group of IMIDIC_PREFIXES at `start`, or null. */
function describeImidicGroup(start, blocked, adj, atoms) {
  if (atoms[start].el !== 'C' || atoms[start].q || isRingAtom(start, adj, atoms)) return null;
  const heavy = (atom, from) => adj[atom].filter(edge => atoms[edge.i].el !== 'H' && !from.has(edge.i)),
    others = heavy(start, blocked),
    // The elements of a group of one or two atoms, null for another.
    elementsOf = atom => {
      const beyond = heavy(atom, new Set([start]));
      if (atoms[atom].q || beyond.length > 1) return null;
      if (!beyond.length) return atoms[atom].el;
      const [{ i: last, o: order }] = beyond;
      return order === 1 && !atoms[last].q && heavy(last, new Set([atom])).length === 0
        ? atoms[atom].el + atoms[last].el
        : null;
    };
  if (others.length !== 2) return null;
  const [single, double] = [1, 2].map(order => others.find(edge => edge.o === order)?.i);
  if (single === undefined || double === undefined || blocked.has(start)) return null;
  const name = IMIDIC_PREFIXES[elementsOf(single) + '=' + elementsOf(double)];
  return name ? simplePrefix(name) : null;
}
/* P-66.4.1.3.1: -C(=NH)-NH2 as a prefix, carbamimidoil, with the groups on its nitrogen atoms.
   Undefined when the carbon is not such a group; null when a group on it cannot be named. */
function describeAmidineGroup(start, blocked, adj, atoms) {
  if (atoms[start].el !== 'C' || atoms[start].q || isRingAtom(start, adj, atoms)) return undefined;
  const others = adj[start].filter(edge => atoms[edge.i].el !== 'H' && !blocked.has(edge.i));
  if (others.length !== 2 || others.some(edge => atoms[edge.i].el !== 'N')) return undefined;
  const [amino, imino] = [1, 2].map(order => others.find(edge => edge.o === order)?.i);
  if (amino === undefined || imino === undefined) return undefined;
  const inner = new Set([...blocked, start]);
  // P-73.6: with its hydron, a methyl group with two prefixes, amino(azanioilideno)metil.
  if (atoms[imino].q === 1 && !atoms[amino].q) return undefined;
  if ([amino, imino].some(atom => atoms[atom].q || isRingAtom(atom, adj, atoms))) return null;
  const groups = [amino, imino].map(nitrogen =>
    adj[nitrogen]
      .filter(edge => edge.i !== start && atoms[edge.i].el !== 'H')
      .map(edge => (edge.o === 1 ? describeNitrogenSubstituent(nitrogen, edge.i, adj, atoms, inner) : null))
  );
  return groups.flat().every(Boolean) ? carbamimidoylPrefix(...groups) : null;
}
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
    oxo = others.filter(edge => isDoubleChalcogen(edge, adj, atoms)),
    rest = others.filter(edge => !oxo.includes(edge));
  if (heavy(start).length - others.length !== 1 || oxo.length !== 1 || rest.length !== 1) return undefined;
  const [{ i: hetero, o: order }] = rest,
    element = atoms[hetero].el;
  // P-65.5.4: -CO-CN and -CS-CN (carbonocianidoil, carbonocianidotioil).
  if (element === 'C' && order === 1 && !isRingAtom(start, adj, atoms)) {
    const cyano = heavy(hetero).filter(edge => edge.i !== start),
      infix = atoms[oxo[0].i].el === 'O' ? '' : REPLACEMENT_CHALCOGENS[atoms[oxo[0].i].el].infix;
    if (cyano.length === 1 && cyano[0].o === 3 && atoms[cyano[0].i].el === 'N' && !atoms[cyano[0].i].q)
      return acylPrefix(infix ? `carbonocianido${infix}il` : 'carbonocianidoil', false);
  }
  if (element === 'C' || order !== 1) return undefined;
  if ((atoms[hetero].q || 0) !== 0) return null;
  const chalcogen = atoms[oxo[0].i].el;
  const inner = new Set([...blocked, start, hetero]),
    beyond = heavy(hetero).filter(edge => edge.i !== start);
  // P-66.3.2.1: -CO-NH-NH2 is hydrazinecarbonyl (2-(hidrazinacarbonil)benzeno-1-sulfônico); with
  // substituents on its nitrogen atoms, not provided.
  if (element === 'N' && beyond.some(edge => atoms[edge.i].el === 'N'))
    return chalcogen === 'O' &&
      beyond.length === 1 &&
      beyond[0].o === 1 &&
      !atoms[beyond[0].i].q &&
      heavy(beyond[0].i).length === 1
      ? simplePrefix('hidrazinacarbonil')
      : null;
  // P-65.7: an acyl group on the oxygen makes an anhydride, a prefix beside an acid:
  // (acetiloxi)carbonil.
  if (
    element === 'O' &&
    chalcogen === 'O' &&
    beyond.length === 1 &&
    beyond[0].o === 1 &&
    isAcylCarbon(beyond[0].i, inner, adj, atoms)
  ) {
    const acyl = describeAlkyl(beyond[0].i, inner, adj, atoms);
    return acyl && oxycarbonylPrefix(oxyPrefix(acyl));
  }
  // P-66.1.2: an N-acyl carbamoyl group, acetilcarbamoil, (metanosulfonil)carbamoil.
  if (
    beyond.some(
      edge =>
        edge.o !== 1 ||
        (element === 'N'
          ? atoms[edge.i].el !== 'C' && !isSulfurAcyl(edge.i, hetero, adj, atoms)
          : // P-65.7.6.4.2: (acetilsulfanil)carbonil.
            atoms[edge.i].el !== 'C' || (element === 'O' && isAcylCarbon(edge.i, inner, adj, atoms)))
    )
  )
    return null;
  const groups = beyond.map(edge =>
    atoms[edge.i].el === 'C'
      ? describeAlkyl(edge.i, inner, adj, atoms)
      : describeNitrogenSubstituent(hetero, edge.i, adj, atoms, inner)
  );
  if (groups.some(group => !group)) return null;
  if (element === 'O' && chalcogen === 'O')
    return groups.length === 0
      ? simplePrefix('carboxi')
      : groups.length === 1
        ? oxycarbonylPrefix(oxyPrefix(groups[0]))
        : null;
  if (element === 'N') {
    // Branches of one nitrogen must not meet again (that would be a ring).
    const sides = beyond.map(edge => new Set(collectConnectedAtoms(edge.i, inner, adj, atoms)));
    if (sides.length === 2 && [...sides[0]].some(atom => sides[1].has(atom))) return null;
    return carbamoylPrefix(groups, chalcogen);
  }
  // P-65.2.1.6, P-65.6.3.2.3: sulfanilcarbonil, hidroxicarbonotioil, ditiocarboxi and their esters.
  if (element === 'O' || REPLACEMENT_CHALCOGENS[element]) {
    if (groups.length > 1) return null;
    if (!groups.length && element === 'S' && chalcogen === 'S') return simplePrefix('ditiocarboxi');
    const own = element === 'O' ? 'hidroxi' : CHALCOGENYL_ENDINGS[element];
    return oxycarbonylPrefix(
      !groups.length
        ? simplePrefix(own)
        : element === 'O'
          ? oxyPrefix(groups[0])
          : chalcogenylPrefix(groups[0], own),
      chalcogen
    );
  }
  return chalcogen === 'O' && CARBONOHALIDOYL[element] && !groups.length
    ? simplePrefix(CARBONOHALIDOYL[element])
    : null;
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
      else if (groupSet.has(edge.i) && atoms[edge.i].el === 'C')
        sides.push({ loc: loc + 1, root: edge.i, from: order[loc], bond: edge.o });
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
    // P-61.2.3: a double bond that leaves the chain, (3-metil-2-metilidenobut-3-en-1-il)benzeno.
    const prefix =
      side.prefix ??
      (side.bond === 1
        ? describeAlkyl(side.root, inner, adj, atoms)
        : side.bond === 2
          ? describeAlkylidene(side.root, side.from, inner, adj, atoms)
          : null);
    if (!prefix) return false;
    branches.push({ loc: side.loc, prefix });
  }
  candidate.branches = branches;
  const cited = branches
    .slice()
    .sort((a, b) => comparePrefixNames(a.prefix.text, b.prefix.text) || a.loc - b.loc);
  candidate.branchNames = cited.map(branch => branch.prefix.text);
  candidate.citedLocants = cited.map(branch => branch.loc);
  candidate.stereoScore = stereochemicalDescriptorScore(
    chainStereodescriptors(candidate.order, atoms, blocked) ?? []
  );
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
/* The remaining criteria, between chains equal on the structural ones: the locants of the branch
   prefixes in order of citation (P-31.1.4.3.4), the prefixes in alphanumerical order (P-45.5), the
   stereodescriptors, R at the lowest locants (P-31.1.4.3.4), then the atoms themselves, for a
   deterministic choice. */
function compareAlkylChainsByBranchNames(left, right) {
  return (
    compareInOrder(left.citedLocants, right.citedLocants) ||
    comparePrefixNameLists(left.branchNames, right.branchNames) ||
    compareInOrder(left.stereoScore, right.stereoScore) ||
    compareInOrder(left.order, right.order)
  );
}
/* Lexicographic comparison of two lists of numbers, in the order given. */
function compareInOrder(left, right) {
  for (let k = 0; k < Math.max(left.length, right.length); k++) {
    const difference = (left[k] ?? Infinity) - (right[k] ?? Infinity);
    if (difference) return difference;
  }
  return 0;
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
function describeCarbonSubstituent(start, blocked, adj, atoms) {
  if (isCyanoCarbon(start, adj, atoms))
    return adj[start].filter(edge => blocked.has(edge.i) && atoms[edge.i].el !== 'H').length === 1
      ? simplePrefix('ciano')
      : null;
  const carbonyl = describeCarbonylGroup(start, blocked, adj, atoms);
  if (carbonyl !== undefined) return carbonyl;
  if (isAcylCarbon(start, blocked, adj, atoms)) return describeAcylSubstituent(start, blocked, adj, atoms);
  const imidic = describeImidicGroup(start, blocked, adj, atoms);
  if (imidic) return imidic;
  const amidine = describeAmidineGroup(start, blocked, adj, atoms);
  if (amidine !== undefined) return amidine;
  if (isImidoylGroup(start, blocked, adj, atoms)) return describeAcylSubstituent(start, blocked, adj, atoms);
  // P-65.1.3.1.2, P-66.4: the other groups with C=N and a heteroatom on the same carbon have prefixes
  // of their own (C-hidroxicarbonimidoil), not provided.
  if (
    !isRingAtom(start, adj, atoms) &&
    adj[start].some(
      edge => edge.o === 2 && !blocked.has(edge.i) && atoms[edge.i].el === 'N' && atoms[edge.i].q !== 1
    ) &&
    adj[start].some(edge => edge.o === 1 && !blocked.has(edge.i) && !['C', 'H'].includes(atoms[edge.i].el))
  )
    return null;
  const cyclic = substituentRingAtoms(start, blocked, adj, atoms);
  if (cyclic.has(start)) return describeRingSubstituent(start, blocked, adj, atoms);
  const replacementChain = describeReplacementChainGroup(start, blocked, adj, atoms);
  if (replacementChain !== undefined) return replacementChain;
  // A cyano or carboxy carbon is not part of the chain: its group is a prefix (P-65.1.2.3,
  // P-66.5.1.1.4): (2-cianoetil), (carboximetil).
  const cyano = new Set(
    collectAlkylAtoms(start, new Set([...blocked, ...cyclic]), adj, atoms).filter(
      i =>
        i !== start &&
        (isCyanoCarbon(i, adj, atoms) ||
          isCarboxyCarbon(i, adj, atoms) ||
          adj[i].some(edge => anionicGroup(i, edge.i, adj, atoms)))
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
            ? simplePrefix(
                anionicGroup(edge.i, atom, adj, atoms)?.name ??
                  (isCarboxyCarbon(edge.i, adj, atoms) ? 'carboxi' : 'ciano')
              )
            : null
          : cyclic.has(edge.i)
            ? edge.o === 1
              ? describeRingSubstituent(edge.i, heteroBlocked, adj, atoms)
              : edge.o === 2
                ? describeYlidene(edge.i, atom, heteroBlocked, adj, atoms)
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
  const stereo = chainStereodescriptors(chosen.order, atoms, blocked);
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
   stereogenic centers and E/Z of its double bonds and of those that leave it for its own
   substituents, computed in the whole molecule. Null when a marked center cannot be described.
   `outside`: the atoms beyond the free valence. */
function chainStereodescriptors(order, atoms, outside) {
  const source = stereodescriptorsOf(atoms),
    stereo = [];
  for (const [index, atom] of order.entries()) {
    const kind = source.tetra(atom);
    if (kind === undefined) return null;
    if (kind) stereo.push({ loc: index + 1, kind });
    const leaving = source.leaving(atom, [...order, ...outside]);
    if (leaving) stereo.push({ loc: index + 1, kind: leaving });
  }
  for (let loc = 1; loc < order.length; loc++) {
    const kind = source.double(order[loc - 1], order[loc]);
    if (kind) stereo.push({ loc, kind });
  }
  return stereo.sort((a, b) => a.loc - b.loc);
}
/* P-93.5: the descriptors of a ring substituent, computed in the whole molecule: R/S of its marked
   stereogenic atoms and E/Z of the double bonds that leave it for its own substituents
   (P-93.5.1.4.2.1): [{atom, kind}], or null when a marked center cannot be described. A marked
   center whose ligands are equivalent is not stereogenic and takes no descriptor. Ring double
   bonds take none in the rings provided (fewer than eight atoms, P-93.5.1.4.1); a larger ring with
   a described double bond fails the read-back check. `outside`: the atoms beyond the free valence. */
function ringStereocenters(ringAtoms, atoms, outside) {
  const source = stereodescriptorsOf(atoms),
    centers = [];
  for (const atom of ringAtoms) {
    const kind = source.tetra(atom);
    if (kind === undefined) return null;
    if (kind) centers.push({ atom, kind });
    const leaving = source.leaving(atom, [...ringAtoms, ...outside]);
    if (leaving) centers.push({ atom, kind: leaving });
  }
  return centers;
}
/* The descriptors of `centers` at their locants in one numbering. */
const locatedStereodescriptors = (centers, locant) =>
  centers.map(({ atom, kind }) => ({ loc: locant(atom), kind }));
/* P-29.2, P-29.3.2: a chain joined by a double bond, "-ilideno": a carbon chain, or one with
   branches and characteristic groups, chosen and numbered as the alkyl group with that free
   valence ((diaminometilideno)amino, [(4-clorofenil)metilideno]amino). */
export function describeAlkylidene(start, parent, blocked, adj, atoms) {
  const plain = describeSimpleAlkylidene(start, parent, blocked, adj, atoms);
  if (plain) return plain;
  if (atoms[start]?.el !== 'C') return null;
  const bonds = adj[start].filter(edge => blocked.has(edge.i) && atoms[edge.i].el !== 'H');
  if (bonds.length !== 1 || bonds[0].i !== parent || bonds[0].o !== 2) return null;
  const alkyl = describeAlkyl(start, blocked, adj, atoms);
  return alkyl?.kind === 'alkyl'
    ? alkylidenePrefix(
        alkyl.length,
        alkyl.attachment,
        alkyl.prefixes,
        alkyl.doubles,
        alkyl.triples,
        alkyl.stereo
      )
    : null;
}
function describeSimpleAlkylidene(start, parent, blocked, adj, atoms) {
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
  const { input, idx, atoms, adj, hydrogenCount } = view,
    { carbonyls, hydrazides } = groups;
  const acylaminoPrefixCache = new Map(),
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
  /* P-68.3.1.2.1, P-68.3.1.3.1: a hydrazine or diazene group, its free valence on nitrogen 1
     (hidrazinil, 2-fenilhidrazin-1-il, (propan-2-ilideno)hidrazinil, hidrazinilideno,
     fenildiazenil). Provided for two acyclic neutral nitrogen atoms with carbon groups that are
     not acyl groups (those make hydrazides and semicarbazides, P-66.3, P-68.3.1.2.4) and no
     stereodescriptor on its double bonds. */
  function hydrazinylLabel(c, e, path) {
    const first = e.i,
      links = adj[first].filter(
        x => x.i !== c && atoms[x.i].el === 'N' && !isNitroOrNitroso(x.i, first, adj, atoms)
      );
    if (links.length !== 1) return null;
    const [link] = links,
      second = link.i,
      unit = link.o === 1 ? 'hidrazin' : link.o === 2 ? 'diazen' : null;
    if (!unit || e.o > (unit === 'diazen' ? 1 : 2)) return null;
    // P-68.3.1.4.1: a longer chain, triaz-2-en-1-il.
    if (
      adj[second].some(
        x => x.i !== first && atoms[x.i].el === 'N' && !isNitroOrNitroso(x.i, second, adj, atoms)
      )
    )
      return collectConnectedAtoms(first, new Set([c]), adj, atoms).some(atom => path.includes(atom))
        ? null
        : describeNitrogenChainGroup(first, c, e.o, new Set(path), adj, atoms);
    // P-44.1.2: without a principal characteristic group the parent has the senior atom, nitrogen:
    // a nitrogen ring (3-hidrazinilpiridina) or the hydrazine itself (fenil-hidrazina, not
    // provided), never a carbon parent.
    if (!principal.kind && !parent.parentPath.some(atom => atoms[atom].el === 'N')) return null;
    // A carbon with a multiple bond to a heteroatom bonded to the hydrazine (a carbonyl, nitrile or
    // imidoyl carbon) is a group of the hydrazine itself, expressed by a suffix (ácido
    // hidrazinacarboxílico, fenildiazenocarbonitrila, P-68.3.1.2.1, P-68.3.1.3.1) or a hydrazide
    // (P-66.3): not provided here.
    // A chain carbon with an oxo group whose hydrazide is not the principal group is cited as
    // hydrazinyl and oxo, as an amide is as amino and oxo (P-66.3.2.2: ácido
    // 3-hidrazinil-3-oxopropanoico).
    const multiple = adj[c].filter(
      x =>
        x.i !== first &&
        x.o >= 2 &&
        atoms[x.i].el !== 'C' &&
        atoms[x.i].el !== 'H' &&
        // The bonds of the ring are of the parent (2-hidrazinilpiridina).
        !parent.parentPath?.includes(x.i) &&
        // P-68.3.1.3.5.2: (fenildiazenil)(fenil-hidrazinilideno).
        !(
          unit === 'diazen' &&
          atoms[x.i].el === 'N' &&
          x.o === 2 &&
          adj[x.i].some(y => atoms[y.i].el === 'N' && y.o === 1)
        )
    );
    if (
      atoms[c].el === 'C' &&
      multiple.length &&
      (principalCenters.has(c) || e.o !== 1 || multiple.some(x => !isDoubleChalcogen(x, adj, atoms)))
    )
      return null;
    // P-65.1.3.2.2, P-66.4.2.3.2: at the end of a chain, beside a senior group, the hydrazonic acids and
    // the amidrazones are prefixes (3-amino-3-hidrazinilidenopropanoico); elsewhere never
    // "hidrazinilideno" with "-ol" or "-amina".
    if (
      e.o === 2 &&
      !principalCenters.size &&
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
    if (acylated.length && e.o === 1) {
      if (
        unit !== 'hidrazin' ||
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
          hydrazideName = nameFragmentOf(fragment, side, atoms);
        acylaminoPrefixCache.set(key, acylhydrazidoPrefixFromHydrazideName(hydrazideName) || null);
      }
      return acylaminoPrefixCache.get(key);
    }
    const descriptors = stereodescriptorsOf(atoms);
    const stereo = [],
      own = unit === 'diazen' && descriptors.double(first, second);
    if (own) stereo.push({ loc: 1, kind: own });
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
        // P-68.3.1.2.1: hydroxy, alkoxy and sulfanyl groups (2-hidroxi-hidrazin-1-il).
        const chalcogen = unit === 'hidrazin' && isNitrogenChalcogenGroup(x.i, nitrogen, adj, atoms);
        if (
          (atoms[x.i].el !== 'C' && !chalcogen) ||
          (loc === 2 &&
            unit === 'hidrazin' &&
            e.o === 1 &&
            isAcylCarbon(x.i, new Set([nitrogen]), adj, atoms))
        )
          return null;
        const leaving = x.o === 2 && descriptors.double(nitrogen, x.i);
        if (leaving) stereo.push({ loc, kind: leaving });
        const side = collectConnectedAtoms(x.i, blocked, adj, atoms);
        if (reached.some(other => side.some(atom => other.has(atom)))) return null;
        reached.push(new Set(side));
        const ring = parent.sideRingCore?.includes(x.i),
          prefix =
            x.o === 1
              ? ring
                ? describeRingGroup(x.i, [...blocked])
                : describeGroup(x.i, nitrogen, blocked, adj, atoms)
              : x.o === 2
                ? ring
                  ? describeRingGroup(x.i, [...blocked], 2)
                  : describeAlkylidene(x.i, nitrogen, blocked, adj, atoms)
                : null;
        if (!prefix) return null;
        prefixes.push({ loc, prefix });
      }
    const group = hydrazinylPrefix(unit, e.o, prefixes);
    return group && withStereodescriptors(group, stereo);
  }
  function externalLabel(c, e, path) {
    const atom = atoms[e.i],
      el = atom.el;
    const anionic = anionicGroup(e.i, c, adj, atoms);
    if (anionic) return simplePrefix(anionic.name);
    // P-61.9: isocyano, -N⁺≡C⁻.
    if (e.o === 1 && isIsocyanoGroup(e.i, c, adj, atoms)) return simplePrefix('isociano');
    // P-73.6: a cationic group (azanioil, trimetilfosfanioil), named from its cation.
    if (atom.q === 1 && !parent.sideRingCore?.includes(e.i)) {
      const cation = cationicPrefix(e.i, e, new Set(path), adj, atoms);
      if (cation) return cation;
    }
    // A ring heteroatom with the free valence: a heteromonocycle substituent (1H-pirrol-1-il).
    if (el !== 'C' && e.o === 1 && parent.sideRingCore?.includes(e.i)) return describeRingGroup(e.i, path);
    // P-29.3, P-68: silil, trimetilsilil, dimetilfosfanil, boranil.
    const mononuclearyl =
      isMononuclearyl(e.i, adj, atoms) && describeMononuclearylGroup(e.i, c, new Set(path), adj, atoms);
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
    const pair =
      e.o === 1 &&
      adj[e.i].some(
        x =>
          x.i !== c &&
          ['O', 'S', 'Se', 'Te'].includes(atoms[x.i].el) &&
          (atoms[x.i].el + el !== 'OO' ||
            // Three oxygen atoms or more (trioxidanil).
            adj[x.i].some(y => y.i !== e.i && atoms[y.i].el === 'O'))
      )
        ? describeChalcogenPair(e.i, c, new Set(path), adj, atoms)
        : undefined;
    if (pair !== undefined) return pair;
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
      // P-65.3.2.2.2, P-67.1.4: (metanossulfonil)oxi, sulfooxi, (dimetoxifosforil)oxi, nitrooxi.
      if (
        other.length === 1 &&
        (isSulfurAcyl(other[0].i, e.i, adj, atoms) ||
          isInorganicAcyl(other[0].i, e.i, adj, atoms) ||
          isOxoanionAcyl(other[0].i, e.i, adj, atoms))
      )
        return heteroSubstituentPrefix(c, e, new Set(path), adj, atoms);
      // "(trimetilsilil)oxi".
      if (other.length === 1 && other[0].o === 1 && isMononuclearyl(other[0].i, adj, atoms))
        return oxyPrefix(describeMononuclearylGroup(other[0].i, e.i, new Set([...path, c]), adj, atoms));
      // P-68.3.1.1.1.5, P-62.3.1.1: aminooxi, (metilamino)oxi, [(propan-2-ilideno)amino]oxi.
      if (other.length === 1 && isOxyNitrogen(other[0].i, e.i, adj, atoms))
        return oxyPrefix(describeGroup(other[0].i, e.i, new Set([...path, c, e.i]), adj, atoms));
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
      if (isDiazoGroup(e.i, c, adj, atoms)) return simplePrefix('diazo');
      if (e.o === 1 && isNitrosoGroup(e.i, c, adj, atoms)) return simplePrefix('nitroso');
      // P-61.8: isocianato, isotiocianato, isosselenocianato.
      const isocyanate = e.o === 1 && isocyanatePrefixName(e.i, c, adj, atoms);
      if (isocyanate) return simplePrefix(isocyanate);
      if (adj[e.i].some(x => x.i !== c && atoms[x.i].el === 'N' && !isNitroOrNitroso(x.i, e.i, adj, atoms)))
        return hydrazinylLabel(c, e, path);
      const ns = adj[e.i].filter(x => atoms[x.i].el !== 'H'),
        carbon = ns.filter(x => atoms[x.i].el === 'C');
      if (e.o === 2) return iminoPrefix(e.i, c, new Set(path), adj, atoms);
      if (e.o === 1 && isNitroGroup(e.i, c, adj, atoms)) return simplePrefix('nitro');
      // P-66.1.1.4.4: an N-acyl amino group is cited as the amide name with -amide changed to
      // -amido (propanamido, benzamido, 2-methoxypropanamido); acetamido is retained.
      const parentN = ns.find(x => x.i === c),
        acylN = ns.find(
          x =>
            x.i !== c &&
            x.o === 1 &&
            (isAcylCarbon(x.i, new Set([e.i]), adj, atoms) ||
              isSulfurAcyl(x.i, e.i, adj, atoms) ||
              isImidoylCarbon(x.i, new Set([e.i]), adj, atoms))
        );
      // P-62.3.1.1, P-66.4.1.2.1.3: (diaminometilideno)amino.
      const ylidene = ns.find(x => x.i !== c && x.o === 2);
      if (ylidene) {
        if (atom.q || ns.length !== 2 || atoms[ylidene.i].el !== 'C' || path.includes(ylidene.i)) return null;
        const group = describeYlidene(ylidene.i, e.i, new Set([...path, e.i]), adj, atoms);
        return group && ylideneaminoPrefix(group, e.i, ylidene.i, atoms);
      }
      // P-66.1.1.4.5.1: oxaloamino, oxamoilamino.
      if (acylN && !atom.q && e.o === 1 && oxalicPrefix(acylN.i, new Set([e.i]), adj, atoms)) {
        const groups = ns
          .filter(x => x.i !== c)
          .map(x => x.o === 1 && describeGroup(x.i, e.i, new Set([...path, e.i]), adj, atoms));
        return groups.every(Boolean) ? aminoPrefix(groups) : null;
      }
      if (atom.q === 0 && e.o === 1 && ns.length === 2 && parentN?.o === 1 && acylN?.o === 1) {
        const side = new Set(collectConnectedAtoms(acylN.i, new Set([e.i]), adj, atoms));
        if (side.has(c) || path.some(i => side.has(i))) return null;
        // The acyl side is fixed by the nitrogen and its acyl carbon, so its amide is named once.
        const key = e.i + '>' + acylN.i;
        if (!acylaminoPrefixCache.has(key)) {
          const fragment = extractAcidFragment(input, idx, side, acylN.i, e.i, 'N'),
            amideName = nameFragmentOf(fragment, side, atoms, acylN.i);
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
          acylaminoPrefixCache.set(key, describeSubstitutedAcylamino(side, acylN.i, atoms));
        }
        return acylaminoPrefixCache.get(key);
      }
      if (
        atom.q === 0 &&
        e.o === 1 &&
        // P-62.2.1.3: the parent atom may be the nitrogen of a ring (1-aminopiperidina).
        ns.every(
          x =>
            x.o === 1 &&
            (x.i === c ||
              atoms[x.i].el === 'C' ||
              (isMononuclearyl(x.i, adj, atoms) && !['P', 'As', 'Sb'].includes(atoms[x.i].el)) ||
              isNitrogenChalcogenGroup(x.i, e.i, adj, atoms) ||
              isOxoacidAcyl(x.i, e.i, adj, atoms) ||
              isNitroOrNitroso(x.i, e.i, adj, atoms) ||
              HALOGENS.has(atoms[x.i].el))
        ) &&
        ns.filter(x => x.i === c).length === 1
      ) {
        // An acyl group on this nitrogen makes it an acylamido prefix (above).
        if (carbon.some(x => x.i !== c && isAcylCarbon(x.i, new Set([e.i]), adj, atoms))) return null;
        const otherGroups = ns
          .filter(x => x.i !== c)
          .map(x => describeGroup(x.i, e.i, new Set([e.i]), adj, atoms));
        if (otherGroups.every(Boolean)) return aminoPrefix(otherGroups);
      }
      return null;
    }
    // P-64.6.1: sulfanilideno, selanilideno, telanilideno.
    if (REPLACEMENT_CHALCOGENS[el] && isDoubleChalcogen(e, adj, atoms))
      return simplePrefix(REPLACEMENT_CHALCOGENS[el].ylidene);
    if (el === 'S') {
      if ((atom.q || 0) !== 0) return null;
      const ns = adj[e.i].filter(x => atoms[x.i].el !== 'H'),
        carbons = ns.filter(
          x =>
            x.o === 1 &&
            (x.i === c ||
              atoms[x.i].el === 'C' ||
              (isMononuclearyl(x.i, adj, atoms) && !ACID_FORMERS.includes(atoms[x.i].el)) ||
              isAminoNitrogen(x.i, e.i, adj, atoms))
        );
      const [inorganic] = ns.filter(x => x.i !== c && x.o === 1);
      if (ns.length === 2 && inorganic && isInorganicAcyl(inorganic.i, e.i, adj, atoms))
        return heteroSubstituentPrefix(c, e, new Set(path), adj, atoms);
      if (ns.length === 2 && inorganic && HALOGENS.has(atoms[inorganic.i].el))
        return heteroSubstituentPrefix(c, e, new Set(path), adj, atoms);
      const group = describeSulfurGroup(e.i, c, new Set(path), adj, atoms);
      if (group !== undefined)
        return principal.centers.includes(c) &&
          // An ester is a prefix beside the acid: (metoxissulfonil)metanossulfônico.
          groups.oxoacidGroups.some(
            item =>
              item.sulfur === e.i &&
              item.kind === principal.kind &&
              Boolean(item.ester) === Boolean(principal.esters?.length)
          )
          ? null
          : group;
      if (carbons.length === 1 && carbons[0].i === c && ns.length === 1) return simplePrefix('sulfanil');
      if (carbons.length === 2 && carbons.some(x => x.i === c) && ns.length === carbons.length) {
        const other = carbons.find(x => x.i !== c),
          alkyl = describeGroup(other.i, e.i, new Set([...path, e.i]), adj, atoms);
        return alkyl && chalcogenylPrefix(alkyl, 'sulfanil');
      }
      return null;
    }
    // P-63.2.5: -SeH, -TeH (selanil) and R-Se-, R-Te- (metilselanil); P-65.3.2.2.2: their oxo forms
    // (etanosseleninil).
    if ((el === 'Se' || el === 'Te') && e.o === 1 && !atom.q) {
      const group = describeSulfurGroup(e.i, c, new Set(path), adj, atoms);
      if (group !== undefined) return group;
      const ns = adj[e.i].filter(x => x.i !== c && atoms[x.i].el !== 'H');
      if (!ns.length) return simplePrefix(CHALCOGENYL_ENDINGS[el]);
      if (ns.length !== 1 || ns[0].o !== 1 || atoms[ns[0].i].el !== 'C') return null;
      return chalcogenylPrefix(
        describeAlkyl(ns[0].i, new Set([...path, e.i]), adj, atoms),
        CHALCOGENYL_ENDINGS[el]
      );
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
    // The bond from the parent to the suffix group: to the nitrogen of a group whose carbon atom is
    // in the parent, or to the carbon atom of an attached one (carboxamida, carbo-hidrazida).
    const kind = oxygenKind(suffixForm(principal.kind)?.class ?? principal.kind),
      attached = (principal.attachedGroups ?? []).some(
        group => group.carbon === e.i && group.attachment === c
      ),
      center = attached ? e.i : c,
      named = (nitrogen, roots, primes = 0) =>
        roots
          .map(root => describeNitrogenSubstituent(nitrogen, root, adj, atoms))
          .filter(Boolean)
          .map(prefix => ({ prefix, primes }));
    if (principal.kind === 'amine' && amineNitrogens.has(e.i))
      return named(e.i, [
        ...amineNitrogens.get(e.i).roots.filter(root => root !== c),
        ...amineNitrogens.get(e.i).others
      ]);
    if (!attached && !principal.centers.includes(c)) return null;
    if (kind === 'hydrazide') {
      const group = hydrazides.find(item => item.carbonyl === center);
      if (!group || (!attached && group.nitrogen !== e.i)) return null;
      return [
        ...named(group.nitrogen, group.proximalNSubRoots),
        ...named(group.terminalNitrogen, group.terminalNSubRoots, 1)
      ];
    }
    if (kind === 'amide') {
      const nitrogen = carbonyls.find(group => group.c === center && group.isAmide)?.nSingle[0];
      if (nitrogen === undefined || (!attached && nitrogen !== e.i)) return null;
      return named(
        nitrogen,
        adj[nitrogen].filter(edge => edge.i !== center && atoms[edge.i].el === 'C').map(edge => edge.i)
      );
    }
    return null;
  }
  function isDetachablePrefix(c, label) {
    if (!principal.centers.includes(c)) return true;
    if (
      isPrefix(label, REPLACEMENT_CHALCOGENS[chalcogenOfKind(principal.kind)]?.ylidene ?? 'oxo') &&
      ['acid', 'amide', 'aldehyde', 'ketone'].includes(oxygenKind(principal.kind))
    )
      return false;
    if (
      (isPrefix(label, 'hidroxi') || isPrefix(label, 'oxido')) &&
      ['acid', 'alcohol'].includes(principal.kind)
    )
      return false;
    if (isPrefix(label, 'amino') && ['amide', 'amine'].includes(oxygenKind(principal.kind))) return false;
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
      acid = acidName && parseIUPACName(acidName),
      hydroxyls = acid ? acidHydroxyls(acid) : [],
      amide = hydroxyls.length === 1 && {
        atoms: acid.atoms.map((atom, i) => ({ ...atom, id: i, ...(i === hydroxyls[0] && { el: 'N' }) })),
        bonds: acid.bonds
      },
      acylCarbon = acid && neighbourOf(acid, hydroxyls[0]),
      // The acid has the descriptors of the whole molecule (nameFragmentOf).
      same = amide && sameStereodescriptors(amide, i => i, createMoleculeView(acid).atoms);
    ACYLAMINO_PREFIXES.set(
      acyl.text,
      same ? acylaminoPrefixFromAmideName(nameSuffixedFragmentIUPAC(amide, acylCarbon)) : null
    );
  }
  return ACYLAMINO_PREFIXES.get(acyl.text);
}
/* The atom a terminal atom is bonded to. */
function neighbourOf({ bonds }, atom) {
  const bond = bonds.find(({ a, b }) => a === atom || b === atom);
  return bond && (bond.a === atom ? bond.b : bond.a);
}
/* P-28, P-29.3: the ring assembly group that bears the free valence at `root`, described like an
   assembly parent of the substituent's atoms with that free valence (describeFragment): the
   junctions lowest, then indicated hydrogen, then the free valence, then the prefixes
   ([1,1′-bifenil]-4-il, [2,2′-bipiridin]-5-il, [1¹,2¹:2⁴,3¹-terfenil]-1⁴-il). Undefined when the
   parent hydride that bears the free valence is not an assembly; null when the group cannot be
   named. */
const ASSEMBLY_DESCRIPTIONS = new WeakMap();
/* P-26, P-52.2.5: the phane group that bears the free valence at `root`, by the same route; undefined when
   there is none. */
const PHANE_DESCRIPTIONS = new WeakMap();
function describePhaneGroup(root, blocked, adj, atoms) {
  const members = collectSubstituentAtoms(root, blocked, adj, atoms);
  if (!mayHoldPhane(members, adj, atoms)) return undefined;
  let byAtoms = PHANE_DESCRIPTIONS.get(adj);
  if (!byAtoms) PHANE_DESCRIPTIONS.set(adj, (byAtoms = new WeakMap()));
  let descriptions = byAtoms.get(atoms);
  if (!descriptions) byAtoms.set(atoms, (descriptions = new Map()));
  const key = root + '|' + [...members].join(',');
  if (!descriptions.has(key)) descriptions.set(key, phaneGroupOf(root, members, adj, atoms));
  return descriptions.get(key);
}
function phaneGroupOf(root, members, adj, atoms) {
  const description = describeFragment(
    members,
    [root],
    { atoms, adj },
    { asSubstituent: true, containing: [root] }
  );
  const phane = description?.parent.phane;
  if (!phane) return undefined;
  if (description.suffix.nitrogenPrefixes.length || phane.added.length) return null;
  return withStereodescriptors(
    phanePrefix(
      phane,
      description.parent.doubles,
      description.parent.triples,
      description.attachmentLocants[0],
      description.prefixes
    ),
    description.stereo
  );
}
function describeRingAssemblyGroup(root, blocked, adj, atoms) {
  // Kept for the structure, as those of describeAlkyl.
  const members = collectSubstituentAtoms(root, blocked, adj, atoms),
    key = root + '|' + [...members].join(',');
  let byAtoms = ASSEMBLY_DESCRIPTIONS.get(adj);
  if (!byAtoms) ASSEMBLY_DESCRIPTIONS.set(adj, (byAtoms = new WeakMap()));
  let descriptions = byAtoms.get(atoms);
  if (!descriptions) byAtoms.set(atoms, (descriptions = new Map()));
  if (!descriptions.has(key)) descriptions.set(key, assemblyGroupOf(root, members, adj, atoms));
  return descriptions.get(key);
}
function assemblyGroupOf(root, members, adj, atoms) {
  const description = describeFragment(
    members,
    [root],
    { atoms, adj },
    { asSubstituent: true, containing: [root] }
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
