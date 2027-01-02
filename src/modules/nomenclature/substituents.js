import { carbonicAcylName } from './carbonic-acyls.js';
import { isSimplePrefixName } from './prefix-spellings.js';
import { CHALCOGEN_ACID_PREFIXES, chalcogenAcylName } from './chalcogen-acyls.js';
import { CHALCOGENS, HALOGENS } from '../elements.js';
import { mayHoldPhane } from './phane-parents.js';
import { extractAcidFragment, extractSubstructure } from './functional-class.js';
import {
  IUPAC_MAX_STEM_LENGTH,
  IUPAC_STEMS,
  MONONUCLEAR_CATION_STEMS,
  mononuclearGroupStem,
  ringSystemBondLocant,
  componentBondLocant
} from './lexicon.js';
import { baseElement, bondingSymbol, lambdaElement } from './bonding-numbers.js';
import {
  alkylPrefix,
  citePrefixGroups,
  groupPrefixLocants,
  alkylidenePrefix,
  carbamimidoylPrefix,
  sulfamoylPrefix,
  aminoPrefix,
  chalcogenylPrefix,
  isChalcogenylGroup,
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
import { withoutDescriptors } from './stereodescriptors.js';
import {
  HANTZSCH_ELEMENTS,
  classifyHeteromonocycle,
  heteromonocycleNumberingKey,
  freeValenceHydrogenation,
  hydroDescriptions,
  hydrogenationSplits
} from './heteromonocycles.js';
import { dehydroLocants } from './parent-description.js';
import {
  hasKekuleForm,
  localizedLocants,
  isMarkedHeteromonocycle,
  isSaturatedFusion,
  perceiveFusedSystem,
  saturatedPositions,
  templateOfStructure
} from './fused-rings.js';
import {
  isMacrocycle,
  perceiveNamedRingSystem,
  replacementChainSystem,
  replacementKey
} from './ring-system-hydrides.js';
import { chainSymbol, replacementChainKey, replacementChainPaths } from './replacement-chains.js';
import { REPLACEMENT_CHALCOGENS } from './replacement-chalcogens.js';
import { compareLocantLists, compareNumberingKeys } from './locants.js';
import { stereochemicalDescriptorScore } from './numbering.js';
import { createMoleculeView } from './molecule-view.js';
import {
  collectAlkylAtoms,
  collectConnectedAtoms,
  collectSubstituentAtoms,
  isAcylCarbon,
  isAmidoCarbon,
  isHydrazideCarbon,
  isHydrazonoylCenter,
  isDoubleChalcogen,
  hasHeteroMultipleBond,
  isOxyNitrogen,
  isNitroOrNitroso,
  isNitrogenChalcogenGroup,
  isOxyNeighbor,
  isSulfamoylGroup,
  isSulfurAcyl,
  oxideOfNitrogen,
  isAmideSulfur,
  isSulfurAcylAnalogue,
  isAromaticCarbocycle,
  isCarboxyCarbon,
  isCyanoCarbon,
  joinsIdenticalRing,
  joinsRingOfSameAtoms,
  substituentRingAtoms,
  substituentRingBonds,
  stereodescriptorsOf,
  structureOf,
  isAzidoGroup,
  isDiazoGroup,
  isIsocyanoGroup,
  isNitroGroup,
  isNitrosoGroup,
  isocyanatePrefixName,
  heavyEdges,
  TETRAVALENT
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
  heteroChainAlong,
  heteroChainNamed,
  heteroChainOf,
  heteroChainPaths,
  isAcylAtom,
  nitrogenChain
} from './hetero-chains.js';
import { isRingAtom } from './ring-perception.js';
import { halideGroup } from './acyl-halide-groups.js';
import { hydrogensOf } from '../chemistry.js';
import { ringCationylName } from './acyl-names.js';
import {
  acylPrefixOf,
  acylaminoPrefixOf,
  acylaminoPrefixOfAcyl,
  acylhydrazidoPrefixOf,
  hydrazineAcylPrefixOf,
  hydrazineAmidoPrefix,
  isHydrazonamido,
  isImidohydrazido
} from './acyl-prefixes.js';
/* P-73.6, P-73.1.2.1: a guanidinium group joined by its nitrogen atom `center`, which takes the locant N:
   guanidinioil, N′,N′-dimetilguanidinioil. The groups on the other two take the lowest locants. Undefined
   when `carbon` does not bear three acyclic nitrogen atoms. */
function describeGuanidiniumGroup(center, carbon, blocked, adj, atoms, namer) {
  const around = heavyEdges(carbon, adj, atoms),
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
            ? describeNitrogenSubstituent(nitrogen, edge.i, adj, atoms, namer, new Set([...blocked, carbon]))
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
export function cationicPrefix(center, edge, blocked, adj, atoms, namer) {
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
      atom.el === 'N' &&
      onlyDouble &&
      describeGuanidiniumGroup(center, onlyDouble.i, blocked, adj, atoms, namer);
  if (guanidinium !== undefined && guanidinium !== false) return guanidinium;
  if (
    onlyDouble &&
    atom.el === 'N' &&
    adj[onlyDouble.i].some(
      other => other.i !== center && ['N', 'O', 'S', 'Se', 'Te'].includes(atoms[other.i].el)
    )
  ) {
    const groups = branches.map(item =>
        describeNitrogenSubstituent(center, item.i, adj, atoms, namer, blocked)
      ),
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
  const cation = namer.nameFragment(fragment);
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
export const isMononuclearyl = (center, adj, atoms) =>
  !atoms[center].q && mononuclearGroupStem(bondingSymbol(center, adj, atoms)) !== null;
const isPlainOxo = (atom, adj, atoms) => atoms[atom].el === 'O' && !atoms[atom].q && adj[atom].length === 1;
const isDoubleToHeteroatom = (edge, atoms) => edge.o === 2 && atoms[edge.i].el !== 'C';
export function describeMononuclearylGroup(center, from, blocked, adj, atoms, namer) {
  return withDescriptorOf(
    center,
    atoms,
    unmarkedMononuclearylGroup(center, from, blocked, adj, atoms, namer)
  );
}
/* P-62.5, P-66.5.4.2, P-67.1.6: the group of an amine, imine or nitrile oxide, or of an aci-nitro compound, whose
   nitrogen atom `center` has the free valence: dimetil(oxo)-λ⁵-azanil, hidroxi(oxo)-λ⁵-azanilideno,
   oxo-λ⁵-azanilidino. Undefined for another group: nitro, and those with a nitrogen or acyl group on the
   nitrogen atom. */
export function describeNitrogenOxideGroup(center, from, blocked, adj, atoms, namer) {
  if (atoms[center].el !== 'N' || isRingAtom(center, adj, atoms)) return undefined;
  const link = adj[center].find(edge => edge.i === from),
    others = heavyEdges(center, adj, atoms).filter(edge => edge.i !== from),
    oxide = oxideOfNitrogen(center, adj, atoms),
    groups = others.filter(edge => edge.i !== oxide),
    isGroup = ({ i, o }) =>
      atoms[i].el === 'C'
        ? !isAcylAtom(i, { atoms, adj })
        : o === 1 && ['O', ...HALOGENS].includes(atoms[i].el);
  if (oxide === undefined || groups.some(edge => atoms[edge.i].q || !isGroup(edge))) return undefined;
  const prefixes = heteroatomGroups(center, new Set([...blocked, from, oxide]), new Set(), adj, atoms, namer);
  return (
    prefixes &&
    withDescriptorOf(
      center,
      atoms,
      mononuclearylPrefix(lambdaElement('N', 5), [simplePrefix('oxo'), ...prefixes], link.o)
    )
  );
}
/* The prefix of a group with the descriptor of its center `center`, or null. */
function withDescriptorOf(center, atoms, prefix) {
  if (!prefix || !atoms[center].stereo) return prefix;
  const kind = stereodescriptorsOf(atoms).tetra(center);
  return kind === undefined ? null : withCenterDescriptor(prefix, kind);
}
function unmarkedMononuclearylGroup(center, from, blocked, adj, atoms, namer) {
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
  const isPhosphorus = ['P', 'As', 'Sb'].includes(base);
  if (link.o === 1 && (double.length || (isPhosphorus && outer.some(edge => edge.o === 3)))) {
    const polyacid = describePolyacidGroup(center, from, blocked, adj, atoms, namer);
    if (polyacid !== undefined) return polyacid;
    const phosphoryl = isPhosphorus && describeOxoacylGroup(center, from, blocked, adj, atoms, namer);
    if (phosphoryl) return phosphoryl;
    // P-67.1.4, P-65.3.2.2: with other groups these are acyl groups of the acids of these elements and of
    // sulfur, selenium and tellurium, not provided; -PO2 is dioxo-λ⁵-fosfanil
    // and -PO oxofosfanil, as their heavy atom bears nothing else. Silicon and its group, and bismuth, make none:
    // (metilimino)silil, oxobismutanil.
    const makesAcyl = ![...TETRAVALENT, 'Bi'].includes(base);
    const alone = heavyEdges(center, adj, atoms).length === double.length + 1;
    if (makesAcyl && (!isPhosphorus || !alone || !double.every(edge => atoms[edge.i].el === 'O')))
      return null;
  }
  const replacementChain = describeReplacementChainGroup(
    center,
    new Set([...blocked, from]),
    adj,
    atoms,
    namer
  );
  if (replacementChain !== undefined) return replacementChain;
  const chain = describeHeteroChainGroup(center, from, blocked, adj, atoms, namer);
  if (chain !== undefined) return chain;
  const groups = heteroatomGroups(center, new Set([...blocked, from]), new Set(), adj, atoms, namer);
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
function heteroatomGroups(center, blocked, skip, adj, atoms, namer, reached = new Set()) {
  // Only a mononuclear group cites the descriptor of its atom (describeMononuclearylGroup).
  if (atoms[center].stereo && skip.size) return null;
  const inner = new Set([...blocked, ...skip, center]),
    prefixes = [];
  for (const edge of adj[center]) {
    if (atoms[edge.i].el === 'H' || blocked.has(edge.i) || skip.has(edge.i)) continue;
    const atom = atoms[edge.i],
      beyond = adj[edge.i].filter(x => x.i !== center && atoms[x.i].el !== 'H');
    if (edge.o > 2 || atom.q) return null;
    let prefix = null;
    if (edge.o === 2) prefix = describeDoubleGroup(edge.i, center, inner, adj, atoms, namer);
    else if (atom.el === 'O' && !beyond.length) prefix = simplePrefix('hidroxi');
    // P-67.1.4.1.1.6: also those of the esters and amides of the acids (dimetoxifosfanil, diaminofosfanil).
    else prefix = describeGroup(edge.i, center, inner, adj, atoms, namer);
    if (!prefix) return null;
    const side = collectConnectedAtoms(edge.i, inner, adj, atoms);
    if (side.some(atomIndex => reached.has(atomIndex))) return null;
    for (const atomIndex of side) reached.add(atomIndex);
    prefixes.push(prefix);
  }
  return prefixes;
}
/* The group double-bonded to `from` through `root`: metilideno, oxo, fenilimino. */
function describeDoubleGroup(root, from, blocked, adj, atoms, namer) {
  if (atoms[root].el === 'C') return describeYlidene(root, from, blocked, adj, atoms, namer);
  if (atoms[root].el === 'N') return iminoPrefix(root, from, blocked, adj, atoms, namer);
  if (atoms[root].el === 'O') return simplePrefix('oxo');
  const edge = adj[from].find(item => item.i === root);
  return REPLACEMENT_CHALCOGENS[atoms[root].el] && isDoubleChalcogen(edge, adj, atoms)
    ? simplePrefix(REPLACEMENT_CHALCOGENS[atoms[root].el].ylidene)
    : null;
}
/* The group whose free valence is at `root`, bonded to `from`: a carbon group, or one of a
   heteroatom (trimetilsilil, metoxi, dimetilamino). */
export function describeGroup(root, from, blocked, adj, atoms, namer) {
  if (atoms[root].el === 'C') return describeAlkyl(root, blocked, adj, atoms, namer);
  const edge = adj[root].find(item => item.i === from);
  // A group whose free valence is on a ring heteroatom (piperidin-1-il).
  if (edge?.o === 1 && isRingAtom(root, adj, atoms))
    return describeRingSubstituent(root, blocked, adj, atoms, namer);
  return edge && heteroSubstituentPrefix(from, { i: root, o: edge.o }, blocked, adj, atoms, namer);
}
/* P-29.3.1, P-21.2: the free valence on a silicon or phosphorus atom of a chain of heteroatoms:
   dissilanil, pentametildissiloxanil, 1-(sililsulfanil)dissiloxanil, trissilan-2-il. The longest
   chain through the atom (P-46), with the lowest locant for the free valence, then for the groups.
   Undefined when the atom is in no such chain. */
function describeHeteroChainGroup(
  center,
  from,
  blocked,
  adj,
  atoms,
  namer,
  symbolOf = atom => chainAtomSymbol(atom, adj, atoms)
) {
  const outside = new Set([...blocked, from]),
    chains = heteroChainPaths(atoms, adj, atom => !outside.has(atom), symbolOf).filter(({ path }) =>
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
  const chainOf = order => heteroChainAlong(order, symbolOf, adj).name;
  for (const { path } of senior)
    for (const order of [path, path.slice().reverse()]) {
      if (order.some(atom => atoms[atom].q)) return null;
      const reached = new Set(),
        chainAtoms = new Set(order),
        prefixes = [];
      for (const [k, atom] of order.entries()) {
        const groups = heteroatomGroups(atom, outside, chainAtoms, adj, atoms, namer, reached);
        if (!groups) return null;
        for (const prefix of groups) prefixes.push({ loc: k + 1, prefix });
      }
      const attachment = order.indexOf(center) + 1,
        node = heteroChainylPrefix(chainOf(order), attachment, prefixes);
      // The two ends of a pair are numbered from the free valence.
      if (!node) continue;
      candidates.push({
        node,
        key: [
          [attachment],
          heteroChainNamed(node.chain).doubles,
          [-prefixes.length],
          prefixes.map(entry => entry.loc)
        ]
      });
    }
  if (!candidates.length) return null;
  candidates.sort(
    (a, b) => compareNumberingKeys(a.key, b.key) || comparePrefixNames(a.node.text, b.node.text)
  );
  return candidates[0].node;
}
/* P-67.2.6 (2): the group of a polynuclear acid, on the chain of its central atoms:
   (1,3,3-tri-hidroxi-1,3-dioxo-1λ⁵,3λ⁵-difosfoxan-1-il)oxi. Undefined when `center` is of none. */
function describePolyacidGroup(center, from, blocked, adj, atoms, namer) {
  const isCentral = atom => {
      const { el, q } = atoms[atom],
        double = adj[atom].filter(edge => isDoubleToHeteroatom(edge, atoms));
      return (
        !q &&
        double.length > 0 &&
        !isRingAtom(atom, adj, atoms) &&
        (['P', 'As', 'Sb'].includes(el) ||
          // An organyl group makes a sulfur atom that of an acid with a suffix.
          (['S', 'Se', 'Te'].includes(el) && !adj[atom].some(edge => atoms[edge.i].el === 'C')))
      );
    },
    symbolOf = atom => (isCentral(atom) ? bondingSymbol(atom, adj, atoms) : linkSymbol(atom)),
    // An atom between two of the central ones.
    linkSymbol = atom => {
      const edges = heavyEdges(atom, adj, atoms);
      return !atoms[atom].q &&
        [...CHALCOGENS, 'N'].includes(atoms[atom].el) &&
        edges.filter(edge => edge.o === 1 && isCentral(edge.i)).length === 2
        ? atoms[atom].el
        : null;
    };
  return isCentral(center)
    ? describeHeteroChainGroup(center, from, blocked, adj, atoms, namer, symbolOf)
    : undefined;
}
/* P-51.4.1, P-46.1, P-32.1.3: the free valence at `root` on a chain named by skeletal replacement
   (2,5,8,11-tetraoxatridecan-1-il): the senior chain through the atom, numbered by its heteroatoms,
   then with the lowest locants for the free valence, the multiple bonds and the prefixes. Undefined
   when the atom is in no such chain. */
function describeReplacementChainGroup(root, blocked, adj, atoms, namer) {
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
            ? describeRingSubstituent(edge.i, inner, adj, atoms, namer)
            : null
          : atoms[edge.i].el !== 'C'
            ? heteroSubstituentPrefix(atom, edge, inner, adj, atoms, namer)
            : edge.o === 1
              ? describeAlkyl(edge.i, inner, adj, atoms, namer)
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
function describeOxoacylGroup(center, from, blocked, adj, atoms, namer) {
  const heavy = atom => heavyEdges(atom, adj, atoms),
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
    else if (edge.o === 3 && el === 'N') {
      doubles++;
      infixes.push('nitride');
    } else if (edge.o === 2) {
      doubles++;
      if (el === 'N' && (!beyond.length || (hydrazine && beyond[0].o === 1)))
        infixes.push(beyond.length ? 'hydrazone' : 'imide');
      else if (!CHALCOGENS.includes(el) || beyond.length) return null;
      else if (el !== 'O') infixes.push(el);
    } else if (edge.o !== 1) return null;
    else if (el === 'C') organyls.push(describeAlkyl(edge.i, inner, adj, atoms, namer));
    else if (el === 'N' && (!beyond.length || (hydrazine && beyond[0].o === 1)))
      infixes.push(beyond.length ? 'hydrazide' : 'amide');
    else if (CHALCOGENS.includes(el) && !isRingAtom(edge.i, adj, atoms)) {
      // An acyl group beyond the chalcogen atom makes an anhydride (P-67.1.3.3).
      if (beyond.length > 1 || beyond.some(item => atoms[item.i].el !== 'C')) return null;
      if (beyond.some(({ i }) => hasHeteroMultipleBond(i, adj, atoms))) return null;
      groups.push(heteroSubstituentPrefix(center, edge, inner, adj, atoms, namer));
    } else return null;
  }
  return doubles === 1 ? phosphorylPrefix(organyls, groups, { element: atoms[center].el, infixes }) : null;
}
/* P-63.2.2, P-63.2.5: the prefix of -SH, -SeH, -TeH and the ending of R-S-, R-Se-, R-Te-
   (metilsulfanil, metilselanil, metiltelanil). */
export const CHALCOGENYL_ENDINGS = Object.freeze({ S: 'sulfanil', Se: 'selanil', Te: 'telanil' });
/* P-63.3, P-63.4.2, P-68.4.2.4: the group of two or more chalcogen atoms that begins at `start`: metilperoxi,
   metildissulfanil, metoxissulfanil, hidroperoxi, sulfaniloxi, (metoxissulfanil)oxi, (acetilperoxi)sulfanil. Its units
   are the runs of identical atoms; three or more of them, and atoms that alternate between two elements
   throughout (metilditioxanil, P-68.4.2.1), are a chain. Undefined when `start` begins no such group; null when the group
   beyond it cannot be named, or when two atoms only are between an acyl group and another group (a thioperoxy acid, its
   esters and anhydrides), but for a disulfide, a pseudoketone (1-(metildissulfanil)etan-1-ona). */
const CHALCOGEN_PAIRS = Object.freeze({ O: 'peroxi', S: 'disulfanil', Se: 'diselanil', Te: 'ditelanil' });
export function describeChalcogenPair(start, from, blocked, adj, atoms, namer) {
  const { chain, beyond } = chalcogenChainFrom(start, from, adj, atoms);
  if (chain.length < (CHALCOGENS.includes(atoms[from].el) ? 1 : 2)) return undefined;
  if (chain.some(atom => blocked.has(atom) || isRingAtom(atom, adj, atoms))) return undefined;
  const elements = chain.map(atom => atoms[atom].el),
    isInner = CHALCOGENS.includes(atoms[from].el);
  if (!isInner && heteroChainOf(elements))
    return describeHeteroChainGroup(start, from, blocked, adj, atoms, namer) ?? null;
  if (beyond && !isChalcogenGroupRoot(beyond, chain.at(-1), adj, atoms)) return undefined;
  if (!isInner && chain.length === 2) {
    // P-65.7.4: a peroxyanhydride.
    if (beyond && atoms[beyond.i].el === 'C' && hasHeteroMultipleBond(beyond.i, adj, atoms)) return null;
  }
  const run = elements.findIndex(element => element !== elements[0]),
    size = run < 0 ? chain.length : run,
    inner = new Set([...blocked, from, ...chain.slice(0, size)]),
    last = chain[size - 1];
  let group = null;
  if (size < chain.length) group = describeChalcogenPair(chain[size], last, inner, adj, atoms, namer);
  else if (beyond)
    group = blocked.has(beyond.i) ? null : describeGroup(beyond.i, last, inner, adj, atoms, namer);
  if (!group && (size < chain.length || beyond)) return null;
  if (size > 2)
    return heteroChainylPrefix(
      heteroChainOf(elements.slice(0, size)).name,
      1,
      group ? [{ loc: size, prefix: group }] : []
    );
  if (size === 2) {
    if (group) return chalcogenylPrefix(group, CHALCOGEN_PAIRS[elements[0]]);
    return simplePrefix(elements[0] === 'O' ? 'hidroperoxi' : CHALCOGEN_PAIRS[elements[0]]);
  }
  if (elements[0] === 'O') return group ? oxyPrefix(group) : simplePrefix('hidroxi');
  const ending = CHALCOGENYL_ENDINGS[elements[0]];
  return group ? chalcogenylPrefix(group, ending) : simplePrefix(ending);
}
/* The neutral chalcogen atoms bonded one to another from `start` away from `from`, and the bond to the atom beyond
   them: null when the last one bears hydrogen. */
function chalcogenChainFrom(start, from, adj, atoms) {
  const chain = [];
  for (let previous = from, atom = start; ;) {
    const next = heavyEdges(atom, adj, atoms).filter(edge => edge.i !== previous);
    if (!CHALCOGENS.includes(atoms[atom].el) || atoms[atom].q || next.length > 1) return { chain: [] };
    chain.push(atom);
    const [edge = null] = next;
    if (edge && (edge.o !== 1 || chain.includes(edge.i) || edge.i === from)) return { chain: [] };
    if (!edge || !CHALCOGENS.includes(atoms[edge.i].el)) return { chain, beyond: edge };
    // A chalcogen atom with other bonds is the center of an acid or of a sulfoxide.
    if (heavyEdges(edge.i, adj, atoms).length > 2 || heavyEdges(edge.i, adj, atoms).some(x => x.o !== 1))
      return { chain, beyond: edge };
    previous = atom;
    atom = edge.i;
  }
}
/* Whether the group beyond such atoms can be a prefix on them: of carbon, or of silicon and the other elements that are
   parents of their own, and the halogens on sulfur and its analogues ((bromodissulfanil)metano). */
const isChalcogenGroupRoot = ({ i: root }, last, adj, atoms) =>
  !atoms[root].q &&
  (atoms[root].el === 'C' ||
    (atoms[last].el !== 'O' && HALOGENS.includes(atoms[root].el)) ||
    (isMononuclearyl(root, adj, atoms) && !CHALCOGENS.includes(atoms[root].el)));
/* P-62.3.1.1: an "-ilideno" group on an amino group, with the descriptor of the double bond between them
   ([(E)-benzilidenoamino]). */
export function ylideneaminoPrefix(ylidene, nitrogen, root, atoms) {
  const kind = stereodescriptorsOf(atoms).double(nitrogen, root);
  return withStereodescriptors(aminoPrefix([ylidene]), kind ? [{ loc: 1, kind }] : []);
}
/* P-68.3.1.2.1, P-68.3.1.3.1, P-68.3.1.4.1: the group of a chain of two to four nitrogen atoms, its free
   valence, of `order`, on the first: {4-[(E)-fenildiazenil]fenil}, 2-hidraziniletil, 3,3-dimetiltriaz-1-en-1-il.
   Undefined when `first` begins none; null when it cannot be named. */
export function describeNitrogenChainGroup(
  first,
  from,
  order,
  blocked,
  adj,
  atoms,
  namer,
  { asHydrazine = false, onNitrogen = false } = {}
) {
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
  if (atoms[from].el === 'N' && !onNitrogen) return null;
  const named = nitrogenChain(orders, { group: true });
  if (!named || order > (chain.length > 2 || orders[0] === 2 ? 1 : 2)) return null;
  // P-66.3.5.3, P-66.4.2.3.6: hidrazinacarbohidrazido, metanimidohidrazido.
  if (
    !asHydrazine &&
    chain.length === 2 &&
    order === 1 &&
    orders[0] === 1 &&
    chain.every(nitrogen => heavyEdges(nitrogen, adj, atoms).length === 2) &&
    heavyEdges(chain[1], adj, atoms).some(
      edge => edge.i !== first && edge.o === 1 && isHydrazideCarbon(edge.i, chain[1], adj, atoms)
    )
  ) {
    const hydrazido = describeAcylhydrazidoGroup(first, from, atoms, adj, namer);
    if (isImidohydrazido(hydrazido)) return hydrazido;
  }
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
        !asHydrazine &&
        k === chain.length - 1 &&
        order === 1 &&
        orders[k - 1] === 1 &&
        isAcylCarbon(edge.i, new Set([atom]), adj, atoms)
      )
        return chain.length === 2 && orders[0] === 1 && !prefixes.length
          ? describeAcylhydrazidoGroup(first, from, atoms, adj, namer)
          : null;
      const side = collectConnectedAtoms(edge.i, inner, adj, atoms),
        prefix = describeNitrogenSubstituent(atom, edge.i, adj, atoms, namer, inner);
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
/* P-66.3.2.1: the acyl group of a hydrazine through its atom `first`, bonded to the atom `from` of the acid group of
   suffix `kind`: hidrazinacarbonil, 2-fenil-hidrazina-1-sulfonil, 2-benzoil-hidrazina-1-carbonil. */
const hydrazineAcylPrefix = (first, from, kind, blocked, adj, atoms, namer) =>
  hydrazineAcylPrefixOf(
    describeNitrogenChainGroup(first, from, 1, blocked, adj, atoms, namer, { asHydrazine: true }),
    kind
  );
/* The prefix of an amino group with these groups: with that acyl group of a hydrazine, the prefix of its amide. */
export const aminoGroupPrefix = groups =>
  (groups.length === 1 && hydrazineAmidoPrefix(groups[0])) || aminoPrefix(groups);
/* P-66.3.2.3: acetohidrazido, from its hydrazide. */
function describeAcylhydrazidoGroup(first, from, atoms, adj, namer) {
  const structure = structureOf(atoms),
    side = new Set(collectConnectedAtoms(first, new Set([from]), adj, atoms)),
    fragment = structure && !side.has(from) && extractSubstructure(structure.input, structure.idx, side);
  return fragment ? acylhydrazidoPrefixOf(compoundOfFragment(fragment, [...side], atoms, namer)) : null;
}
/* P-62.3.1.2, P-68.3.1.1.2: a nitrogen double-bonded to `carbon`: imino, with the group on it
   (metilimino, hidroxiimino, etoxiimino); null for another nitrogen. */
export function iminoPrefix(nitrogen, carbon, blocked, adj, atoms, namer) {
  if (atoms[nitrogen].q) return null;
  const others = adj[nitrogen].filter(edge => edge.i !== carbon && atoms[edge.i].el !== 'H');
  if (!others.length) return simplePrefix('imino');
  if (others.length !== 1 || others[0].o !== 1 || blocked.has(others[0].i)) return null;
  const group = describeNitrogenSubstituent(
    nitrogen,
    others[0].i,
    adj,
    atoms,
    namer,
    new Set([...blocked, carbon])
  );
  return group && chalcogenylPrefix(group, 'imino');
}
/* A group on the nitrogen of a suffix or of an imino prefix: a carbon group, "-ilideno" when it is
   double-bonded, or a hydroxy or alkoxy group or its analogues (P-66.1.1.3.2, P-68.3.1.1). */
export function describeNitrogenSubstituent(nitrogen, root, adj, atoms, namer, blocked = new Set()) {
  const edge = adj[nitrogen].find(item => item.i === root),
    inner = new Set([...blocked, nitrogen]);
  if (atoms[root].el === 'C')
    return edge.o === 1
      ? describeAlkyl(root, inner, adj, atoms, namer)
      : edge.o === 2
        ? describeYlidene(root, nitrogen, inner, adj, atoms, namer)
        : null;
  // P-62.2.4, P-68.2: N-sililsilanamina.
  if (edge.o <= 2 && isMononuclearyl(root, adj, atoms) && !(edge.o === 1 && atoms[root].el === 'S'))
    return describeMononuclearylGroup(root, nitrogen, inner, adj, atoms, namer);
  if (edge.o === 1 && HALOGENS.includes(atoms[root].el))
    return heteroSubstituentPrefix(nitrogen, edge, inner, adj, atoms, namer);
  // N-(morfolin-4-il)acetamida.
  if (edge.o === 1 && atoms[root].el === 'N' && isRingAtom(root, adj, atoms))
    return describeRingSubstituent(root, inner, adj, atoms, namer);
  // P-68.3.1.4.2: isocianatonitramida.
  if (edge.o === 1 && PSEUDOHALIDE_PREFIXES[halideGroup(root, nitrogen, adj, atoms)?.group])
    return heteroSubstituentPrefix(nitrogen, edge, inner, adj, atoms, namer);
  // P-68.3.1.4.1: N-(triazan-1-il)benzamida.
  const nitrogens =
    edge.o === 1 &&
    describeNitrogenChainGroup(root, nitrogen, 1, inner, adj, atoms, namer, { onNitrogen: true });
  if (nitrogens) return nitrogens;
  // P-66.1.1.3.2: N-(benzenosulfonil)acetamida.
  return edge.o === 1 &&
    (isNitrogenChalcogenGroup(root, nitrogen, adj, atoms) ||
      isAmideSulfur(root, nitrogen, adj, atoms) ||
      isSulfamoylGroup(root, nitrogen, adj, atoms) ||
      isNitroOrNitroso(root, nitrogen, adj, atoms))
    ? heteroSubstituentPrefix(nitrogen, edge, inner, adj, atoms, namer)
    : null;
}
/* A carbon group with a double free valence: a ring one, or a chain. */
export function describeYlidene(root, from, blocked, adj, atoms, namer) {
  return substituentRingAtoms(root, blocked, adj, atoms).has(root)
    ? describeRingSubstituent(root, blocked, adj, atoms, namer, null, 2)
    : describeAlkylidene(root, from, blocked, adj, atoms, namer);
}
/* P-67.1.4: whether an atom bonded to a chalcogen or nitrogen atom is the center of an acid of phosphorus,
   arsenic, antimony or sulfur with =O or its analogues, which gives an acyl group. */
export function isOxoacidAcyl(center, from, adj, atoms) {
  const { el, q } = atoms[center],
    double = adj[center].filter(edge => edge.i !== from && isDoubleToHeteroatom(edge, atoms));
  if (q || !double.length || isRingAtom(center, adj, atoms)) return false;
  return ['P', 'As', 'Sb'].includes(el)
    ? double.length === 1
    : el === 'S' && double.length <= 2 && heavyEdges(center, adj, atoms).length === double.length + 2;
}
/* The same on a chalcogen atom, where nitro and nitroso groups are acyl groups too (P-67.1.4.3.1); two sulfur,
   selenium or tellurium atoms belong to a chain instead. */
export const isInorganicAcyl = (center, from, adj, atoms) =>
  isNitroOrNitroso(center, from, adj, atoms) ||
  ((atoms[from].el === 'O' || atoms[center].el !== 'S') && isOxoacidAcyl(center, from, adj, atoms));
const PSEUDOHALIDE_PREFIXES = Object.freeze({
  cyanide: 'ciano',
  azide: 'azido',
  isocyanate: 'isocianato',
  isothiocyanate: 'isotiocianato'
});
const isCyano = (carbon, from, adj, atoms) => halideGroup(carbon, from, adj, atoms)?.group === 'cyanide';
/* What is on a double bond of an acyl group of sulfur, selenium or tellurium, as in chalcogen-acyls.js: a chalcogen atom,
   =NH or =N-NH2; undefined for another bond. */
function acylDouble(edge, from, adj, atoms) {
  if (edge.o !== 2 || atoms[edge.i].q) return undefined;
  const { el } = atoms[edge.i],
    beyond = heavyEdges(edge.i, adj, atoms).filter(({ i }) => i !== from);
  if (CHALCOGENS.includes(el)) return beyond.length ? undefined : el;
  if (el !== 'N') return undefined;
  if (!beyond.length) return 'imide';
  const [{ i: second, o }] = beyond;
  return beyond.length === 1 &&
    o === 1 &&
    atoms[second].el === 'N' &&
    !atoms[second].q &&
    heavyEdges(second, adj, atoms).length === 1
    ? 'hydrazone'
    : undefined;
}
/* P-65.3.2, P-66.1.1.4.2: a sulfonic or sulfinic acid group, its amide or its acyl group as a
   prefix: sulfo, sulfino, dimetilsulfamoil, aminosulfinil, (metilamino)sulfinil, metanosulfonil,
   4-metilbenzeno-1-sulfonil. Undefined when the sulfur is
   none of these; null when its group cannot be named. */
export function describeSulfurGroup(sulfur, from, blocked, adj, atoms, namer) {
  const heavy = i => heavyEdges(i, adj, atoms),
    others = heavy(sulfur).filter(edge => edge.i !== from),
    oxo = others.filter(edge => acylDouble(edge, sulfur, adj, atoms)),
    rest = others.filter(edge => !oxo.includes(edge)),
    doubles = oxo.map(edge => acylDouble(edge, sulfur, adj, atoms)),
    isPlain = doubles.every(key => key === 'O');
  // P-65.3.2.2.2: of the analogues with =NH, =NNH2 or =S: S-metanossulfonimidoil, etanossulfonotioil.
  if (isSulfurAcylAnalogue(sulfur, from, adj, atoms))
    return others.some(edge => blocked.has(edge.i))
      ? null
      : describeAcylSubstituent(sulfur, new Set([...blocked, from]), adj, atoms, namer);
  if (atoms[sulfur].q || (oxo.length !== 1 && oxo.length !== 2) || rest.length !== 1) return undefined;
  if (isRingAtom(sulfur, adj, atoms)) return undefined;
  const [{ i: hetero, o: order }] = rest,
    beyond = heavy(hetero).filter(edge => edge.i !== sulfur);
  if (order !== 1 || atoms[hetero].q) return undefined;
  // P-65.3.2.2.2: of selenium and tellurium, the acid and the acyl groups only: selenono, (etanosseleninil)benzeno.
  const acyl = chalcogenAcylName(atoms[sulfur].el, doubles);
  if (CHALCOGENS.includes(atoms[hetero].el) && !beyond.length) {
    if (isPlain && atoms[hetero].el === 'O')
      return simplePrefix(CHALCOGEN_ACID_PREFIXES[atoms[sulfur].el][oxo.length]);
    // P-65.3.2.1: tritiossulfo; sulfanilsulfonil, hidroxissulfonotioil.
    const replaced = REPLACEMENT_CHALCOGENS[atoms[hetero].el];
    return replaced && doubles.every(key => key === atoms[hetero].el)
      ? simplePrefix(
          (oxo.length === 2 ? 'tri' : 'di') +
            replaced.infix +
            CHALCOGEN_ACID_PREFIXES[atoms[sulfur].el][oxo.length]
        )
      : chalcogenylPrefix(simplePrefix(CHALCOGENYL_ENDINGS[atoms[hetero].el] ?? 'hidroxi'), acyl);
  }
  // P-65.3.2.2.2: on a ring nitrogen atom it is the acyl group too, piperazina-1-sulfonil.
  if (
    (atoms[hetero].el === 'C' && !isCyano(hetero, sulfur, adj, atoms)) ||
    (atoms[hetero].el === 'N' && isRingAtom(hetero, adj, atoms))
  )
    return blocked.has(hetero)
      ? null
      : withDescriptorOf(
          sulfur,
          atoms,
          describeAcylSubstituent(sulfur, new Set([...blocked, from]), adj, atoms, namer)
        );
  // P-65.5.4: the pseudohalides, cianossulfonil, azidossulfonil, isocianatossulfonil.
  const pseudohalide = halideGroup(hetero, sulfur, adj, atoms)?.group;
  if (PSEUDOHALIDE_PREFIXES[pseudohalide])
    return chalcogenylPrefix(simplePrefix(PSEUDOHALIDE_PREFIXES[pseudohalide]), acyl);
  // P-65.5.4, P-65.6.3.2.3: clorossulfonil, metoxissulfonil, fenoxissulfinil.
  if (['F', 'Cl', 'Br', 'I', 'O'].includes(atoms[hetero].el)) {
    if (beyond.length > 1 || beyond.some(edge => atoms[edge.i].el !== 'C')) return undefined;
    // P-65.7.6.2: an anhydride, [(acetiloxi)sulfonil]metanossulfônico.
    const inner = new Set([...blocked, from, sulfur, hetero]);
    if (beyond.length && isAcylCarbon(beyond[0].i, inner, adj, atoms)) {
      const own = describeAlkyl(beyond[0].i, inner, adj, atoms, namer);
      return own && chalcogenylPrefix(oxyPrefix(own), acyl);
    }
    return chalcogenylPrefix(
      heteroSubstituentPrefix(sulfur, rest[0], new Set([...blocked, from]), adj, atoms, namer),
      acyl
    );
  }
  // P-65.6.3.2.3: the ester of a sulfonothioic acid, (fenilsulfanil)sulfonil.
  if (REPLACEMENT_CHALCOGENS[atoms[hetero].el] && beyond.length === 1 && atoms[beyond[0].i].el === 'C') {
    const link = heteroSubstituentPrefix(sulfur, rest[0], new Set([...blocked, from]), adj, atoms, namer);
    return isChalcogenylGroup(link) ? chalcogenylPrefix(link, acyl) : null;
  }
  if (atoms[hetero].el !== 'N') return undefined;
  // P-66.3.2.1: hidrazinassulfonil, 2-fenil-hidrazina-1-sulfonil.
  if (
    beyond.some(
      edge => edge.o === 1 && atoms[edge.i].el === 'N' && !isNitroOrNitroso(edge.i, hetero, adj, atoms)
    )
  ) {
    if (!isPlain || atoms[sulfur].el !== 'S') return null;
    const acid = oxo.length === 2 ? 'sulfonicAcid' : 'sulfinicAcid';
    return hydrazineAcylPrefix(hetero, sulfur, acid, new Set([...blocked, from]), adj, atoms, namer);
  }
  const inner = new Set([...blocked, from, sulfur, hetero]);
  if (beyond.some(edge => edge.o !== 1 || atoms[edge.i].el !== 'C' || inner.has(edge.i))) return null;
  const sides = beyond.map(edge => new Set(collectConnectedAtoms(edge.i, inner, adj, atoms)));
  if (sides.length === 2 && [...sides[0]].some(atom => sides[1].has(atom))) return null;
  const groups = beyond.map(edge => describeAlkyl(edge.i, inner, adj, atoms, namer));
  if (groups.some(group => !group)) return null;
  return acyl === 'sulfonil' ? sulfamoylPrefix(groups) : chalcogenylPrefix(aminoPrefix(groups), acyl);
}
/* P-72.6.1, P-72.6.2: an anionic characteristic group on `from`, a prefix beside the senior anion:
   oxido, sulfido, carboxilato, sulfonato, sulfinato, fosfonato, arsonato. Null when `start` is none of these. */
export function anionicGroup(start, from, adj, atoms) {
  const heavy = i => heavyEdges(i, adj, atoms),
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
export const isOxoanionAcyl = (atom, from, adj, atoms) =>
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
export function heteroSubstituentPrefix(carbon, edge, blocked, adj, atoms, namer) {
  // A ring with its free valence on a heteroatom (morfolin-4-il).
  if (edge.o === 1 && !atoms[edge.i].q && isRingAtom(edge.i, adj, atoms))
    return describeRingSubstituent(edge.i, blocked, adj, atoms, namer);
  const atom = atoms[edge.i],
    anionic = anionicGroup(edge.i, carbon, adj, atoms);
  if (anionic) return simplePrefix(anionic.name);
  // =O on a substituent carbon is oxo (2-oxoethyl), unless the carbon also bears OH: that is a
  // carboxy group, cited differently.
  if (atom.el === 'O' && edge.o === 2 && (atom.q || 0) === 0 && heavyEdges(edge.i, adj, atoms).length === 1)
    // On the phosphorus atom of a chain (P-51.4.1.1) they are separate prefixes: hidroxi, oxo.
    return adj[carbon].some(
      item =>
        atoms[carbon].el !== 'P' &&
        atoms[item.i].el === 'O' &&
        item.o === 1 &&
        heavyEdges(item.i, adj, atoms).length === 1
    )
      ? null
      : simplePrefix('oxo');
  if (REPLACEMENT_CHALCOGENS[atom.el] && isDoubleChalcogen(edge, adj, atoms))
    return simplePrefix(REPLACEMENT_CHALCOGENS[atom.el].ylidene);
  // P-61.3, P-61.4, P-61.5, P-61.9: nitro, azido, nitroso and isocyano.
  if (edge.o === 1 && isNitroGroup(edge.i, carbon, adj, atoms)) return simplePrefix('nitro');
  if (edge.o === 1 && isIsocyanoGroup(edge.i, carbon, adj, atoms)) return simplePrefix('isociano');
  if (isDiazoGroup(edge.i, carbon, adj, atoms)) return simplePrefix('diazo');
  const oxide = describeNitrogenOxideGroup(edge.i, carbon, blocked, adj, atoms, namer);
  if (oxide !== undefined) return oxide;
  if (atom.q === 1)
    return edge.o === 1 && ringSystemAtoms(edge.i, blocked, adj, atoms).length
      ? describeRingCationGroup(edge.i, blocked, adj, atoms, namer)
      : cationicPrefix(edge.i, edge, blocked, adj, atoms, namer);
  const mononuclearyl =
    isMononuclearyl(edge.i, adj, atoms) &&
    describeMononuclearylGroup(edge.i, carbon, blocked, adj, atoms, namer);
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
        describeMononuclearylGroup(others[0].i, edge.i, new Set([...blocked, carbon]), adj, atoms, namer)
      );
  }
  if (edge.o === 1 && isAzidoGroup(edge.i, carbon, adj, atoms)) return simplePrefix('azido');
  if (edge.o === 1 && isNitrosoGroup(edge.i, carbon, adj, atoms)) return simplePrefix('nitroso');
  const isocyanate = edge.o === 1 && isocyanatePrefixName(edge.i, carbon, adj, atoms);
  if (isocyanate) return simplePrefix(isocyanate);
  const nitrogens = describeNitrogenChainGroup(edge.i, carbon, edge.o, blocked, adj, atoms, namer);
  if (nitrogens !== undefined) return nitrogens;
  if (edge.o === 2 && atom.el === 'N') return iminoPrefix(edge.i, carbon, blocked, adj, atoms, namer);
  if (edge.o !== 1 || (atom.q || 0) !== 0) return null;
  if (['S', 'Se', 'Te'].includes(atom.el)) {
    const group = describeSulfurGroup(edge.i, carbon, blocked, adj, atoms, namer);
    if (group !== undefined) return group;
  }
  const pair = describeChalcogenPair(edge.i, carbon, blocked, adj, atoms, namer);
  if (pair !== undefined) return pair;
  const others = adj[edge.i].filter(item => item.i !== carbon && atoms[item.i].el !== 'H');
  // P-62.3.1.1, P-66.4.1.2.1.3: -N=CRR′ is (alkylidene)amino, "(diaminometilideno)amino".
  if (atom.el === 'N' && others.length === 1 && others[0].o === 2 && atoms[others[0].i].el === 'C') {
    if (blocked.has(others[0].i)) return null;
    const ylidene = describeYlidene(others[0].i, edge.i, new Set([...blocked, edge.i]), adj, atoms, namer);
    return ylidene && ylideneaminoPrefix(ylidene, edge.i, others[0].i, atoms);
  }
  // P-66.1.1.4.4: a sulfonamido or sulfinamido group (metanosulfonamido).
  if (atom.el === 'N' && others.length === 1 && isAmideSulfur(others[0].i, edge.i, adj, atoms)) {
    if (blocked.has(others[0].i)) return null;
    const acyl = describeSulfurGroup(others[0].i, edge.i, blocked, adj, atoms, namer);
    return acylaminoPrefixOfAcyl(acyl);
  }
  // The same with a carbon group on its nitrogen: 2-(N-metilacetamido)etil.
  if (
    atom.el === 'N' &&
    others.length === 2 &&
    others.every(
      x =>
        (x.o === 1 &&
          (atoms[x.i].el === 'C' ||
            (atoms[x.i].el === 'N' && isRingAtom(x.i, adj, atoms)) ||
            isNitrogenChalcogenGroup(x.i, edge.i, adj, atoms))) ||
        isAmideSulfur(x.i, edge.i, adj, atoms)
    )
  ) {
    const acyl = others.find(
      x =>
        isAmideSulfur(x.i, edge.i, adj, atoms) ||
        (isAmidoCarbon(x.i, new Set([edge.i]), adj, atoms) &&
          !oxalicPrefix(x.i, new Set([edge.i]), adj, atoms)) ||
        // N,N′-dimetiletanimidamido.
        isImidoylCarbon(x.i, new Set([edge.i]), adj, atoms)
    );
    if (acyl) {
      const side = new Set(collectConnectedAtoms(edge.i, new Set([carbon]), adj, atoms));
      return side.has(carbon) || [...side].some(i => blocked.has(i))
        ? null
        : describeSubstitutedAcylamino(side, acyl.i, atoms, namer);
    }
  }
  // P-66.4.2.3.5: (etanohidrazonamido)metil.
  const hydrazonoyl = atom.el === 'N' && others.find(x => isHydrazonoylCenter(x.i, edge.i, adj, atoms));
  if (hydrazonoyl && others.every(x => x.o === 1 && (x === hydrazonoyl || atoms[x.i].el === 'C'))) {
    const side = new Set(collectConnectedAtoms(edge.i, new Set([carbon]), adj, atoms)),
      amido =
        !side.has(carbon) &&
        ![...side].some(i => blocked.has(i)) &&
        describeSubstitutedAcylamino(side, hydrazonoyl.i, atoms, namer);
    if (amido && isHydrazonamido(amido)) return amido;
  }
  // P-62.2.1.1.1: the amino group of a ring nitrogen, (morfolin-4-il)amino.
  const isRingNitrogen = item =>
    atoms[item.i].el === 'N' && !atoms[item.i].q && isRingAtom(item.i, adj, atoms);
  // Silyl groups on O, S, Se and N, and those of boron, phosphorus and the like, whose acids and amides are not the
  // senior class: (trimetilsilil)amino, sililsulfanil, (dimetilfosfanil)amino.
  const isGroupCenter = i => atoms[i].el === 'C' || isMononuclearyl(i, adj, atoms);
  // P-68.3.1.1.1.5: aminooxi, aminossulfanil, hidroxiamino.
  const isAdmitted = item =>
    isGroupCenter(item.i) ||
    // [cloro(metil)amino], clorossulfanil.
    (['N', 'S'].includes(atom.el) && HALOGENS.includes(atoms[item.i].el)) ||
    // P-65.3.2.2.2, P-67.1.4.1.3, P-67.1.4.4.2: (metanossulfonil)oxi, sulfooxi, (dimetoxifosforil)amino,
    // (metoxissulfonil)amino.
    (atom.el === 'O' && isSulfurAcyl(item.i, edge.i, adj, atoms)) ||
    (atom.el === 'N' &&
      (isOxoacidAcyl(item.i, edge.i, adj, atoms) ||
        isNitroOrNitroso(item.i, edge.i, adj, atoms) ||
        isRingNitrogen(item))) ||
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
        : describeGroup(item.i, edge.i, inner, adj, atoms, namer)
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
    const acyl = others.filter(item => isAmidoCarbon(item.i, inner, adj, atoms));
    if (acyl.length || others.some(item => isImidoylCarbon(item.i, inner, adj, atoms)))
      return names.some(isOxalicPrefix)
        ? aminoPrefix(names)
        : others.length === 1
          ? acylaminoPrefixOfAcyl(names[0])
          : null;
    return aminoGroupPrefix(names);
  }
  return null;
}
/* P-66.1.1.4.4: an amide with another group on its nitrogen atom as a prefix (N-metilacetamido), from the
   amide: `side` holds its atoms, `acyl` the one with the double-bonded oxygen. */
export function describeSubstitutedAcylamino(side, acyl, atoms, namer) {
  const structure = structureOf(atoms),
    fragment = structure && extractSubstructure(structure.input, structure.idx, side);
  return fragment ? acylaminoPrefixOf(compoundOfFragment(fragment, side, atoms, namer, acyl)) : null;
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
export function describeRingSubstituent(root, blocked, adj, atoms, namer, label = null, bond = 1) {
  const group = describeRingGroupOf(root, blocked, adj, atoms, label, bond, namer);
  return bond === 2 ? ylidenePrefix(group) : group;
}
/* P-73.6: a group of a ring with one cationic atom ((piridin-1-io-1-il)acetato), named as its carboxylate
   (ringCationylName). Null for one with other charges or with stereodescriptors. */
function describeRingCationGroup(root, blocked, adj, atoms, namer) {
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
  return ringCationylPrefix(ringCationylName(namer.nameStructure({ ...fragment, asSubstituent: true })));
}
function describeRingGroupOf(root, blocked, adj, atoms, label, bond, namer) {
  if (bond === 1 && ringSystemAtoms(root, blocked, adj, atoms).some(i => atoms[i].q === 1))
    return describeRingCationGroup(root, blocked, adj, atoms, namer);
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
      i =>
        !(atoms[i].el === 'C' || HANTZSCH_ELEMENTS.includes(baseElement(atoms[i].el))) ||
        (atoms[i].q || 0) !== 0
    )
  )
    return null;
  if (bond === 1) {
    const phane = describePhaneGroup(root, blocked, adj, atoms, namer);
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
    const assembly = describeRingAssemblyGroup(root, blocked, adj, atoms, namer);
    if (assembly !== undefined) return assembly;
  }
  // A polycyclic system: a fused one (P-25) when it has a fusion name, a von Baeyer one (P-23)
  // otherwise (P-52.2.4.3).
  if (ring.some(i => adj[i].filter(edge => ringSet.has(edge.i)).length !== 2)) {
    const fused = describeFusedRingSubstituent(root, ringSet, blocked, adj, atoms, label, bond, namer);
    return fused === undefined
      ? describeRingSystemSubstituent(root, ringSet, blocked, adj, atoms, label, bond, namer)
      : fused;
  }
  if (isMacrocycle(ring.map(i => atoms[i].el)))
    return describeRingSystemSubstituent(root, ringSet, blocked, adj, atoms, label, bond, namer);
  const ringEdgesOf = atom => adj[atom].filter(edge => ringSet.has(edge.i));
  if (isMarkedHeteromonocycle(ring, ringEdgesOf, atoms))
    return describeFusedRingSubstituent(root, ringSet, blocked, adj, atoms, label, bond, namer) ?? null;
  if (ring.some(i => atoms[i].el !== 'C'))
    return describeHeteroRingSubstituent(root, ringSet, blocked, adj, atoms, label, bond, namer);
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
          ? describeAlkyl(edge.i, exclude, adj, atoms, namer)
          : describeYlidene(edge.i, ringAtom, exclude, adj, atoms, namer)
        : heteroSubstituentPrefix(ringAtom, edge, exclude, adj, atoms, namer));
  const centers = ringStereocenters(ring, atoms, exclude),
    source = stereodescriptorsOf(atoms);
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
    const dehydro = dehydroLocants(order, k => k + 1, atoms);
    for (const loc of doubles) {
      const kind = source.double(order[loc - 1], order[loc]);
      if (kind) stereo.push({ loc, kind });
    }
    stereo.sort((a, b) => a.loc - b.loc);
    choices.push({
      entries,
      stereo,
      doubles,
      triples,
      dehydro,
      score: [
        [...doubles, ...triples].sort((a, b) => a - b),
        doubles,
        dehydro,
        locants,
        citationOrder,
        stereochemicalDescriptorScore(stereo)
      ]
    });
  }
  if (!choices.length) return null;
  choices.sort((a, b) => compareNumberingKeys(a.score, b.score));
  const [{ entries, stereo, doubles, triples, dehydro }] = choices;
  return withStereodescriptors(ringPrefix(size, phenyl, entries, doubles, triples, dehydro), stereo);
}
/* P-29.3, P-32.2.1, P-25: a fused ring system as a substituent (naftalen-2-il, 1H-indol-3-il,
   1,2,3,4-tetra-hidronaftalen-1-il), numbered by its template (fused-rings.js); among the
   numberings the template admits, indicated hydrogen goes to the free valence when it can, and the
   lowest locants go to indicated hydrogen, then to the free valence, added hydrogen, hydro prefixes, the prefixes together and the prefix cited first
   (P-31.1.4). A free valence on a fusion atom takes added hydrogen (naphthalen-4a(2H)-yl,
   P-58.2.2). Undefined when the system has no fusion name, null when it has one but the
   substituent cannot be named. */
function describeFusedRingSubstituent(root, ringSet, blocked, adj, atoms, label, bond, namer) {
  const fused = perceiveFusedSystem(
    ringSet,
    atom => adj[atom].filter(edge => ringSet.has(edge.i)),
    atom => atoms[atom].el
  );
  if (!fused) return undefined;
  const { template } = fused,
    exocyclic = exocyclicRingPrefixes(ringSet, blocked, adj, atoms, label, namer),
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
        saturatedPositions(fused, path).map(k => template.locants[k]),
        exo,
        template.indicatedCount,
        locants => hasKekuleForm(template, locants)
      ),
      hydrogenation = freeValenceHydrogenation(splits, attachment, atoms[root].el, bond),
      named = templateOfStructure(template, path, atoms);
    if (!hydrogenation || !named) continue;
    const entries = exocyclic.map(item => ({ prefix: item.prefix, loc: locant(item.atom) })),
      stereo = locatedStereodescriptors(centers, locant),
      { doubles, triples, compound } = endingBondLocants(template, path, adj),
      dehydro = dehydroLocants(path, k => template.locants[k], atoms),
      byValue = (a, b) => a - b,
      key = [
        hydrogenation.indicated,
        [attachment],
        hydrogenation.added,
        [compound],
        [...hydrogenation.hydro, ...dehydro, ...doubles, ...triples].sort(byValue),
        dehydro,
        hydrogenation.hydro,
        doubles,
        entries.map(entry => entry.loc).sort((a, b) => a - b),
        entries
          .slice()
          .sort((a, b) => comparePrefixes(a.prefix, b.prefix) || a.loc - b.loc)
          .map(entry => entry.loc),
        localizedLocants(named),
        stereochemicalDescriptorScore(stereo)
      ];
    if (!best || compareNumberingKeys(key, best.key) < 0)
      best = {
        key,
        name: named.name,
        attachment,
        hydrogenation,
        isSaturated: isSaturatedFusion(fused, path),
        entries,
        stereo,
        doubles,
        triples,
        dehydro
      };
  }
  if (!best) return null;
  return withStereodescriptors(
    fusedRingPrefix(
      {
        name: best.name,
        ...best.hydrogenation,
        saturated: best.isSaturated
      },
      best.attachment,
      best.entries,
      best
    ),
    best.stereo
  );
}
/* P-31.1.5.2.1: the bond locants of the multiple bonds of a template's endings, its atoms in the order of `path`:
   {doubles, triples, compound (how many are compound)}. */
function endingBondLocants(template, path, adj) {
  const doubles = [],
    triples = [];
  let compound = 0;
  for (const pair of template.endingBonds) {
    const order = adj[path[pair[0]]].find(edge => edge.i === path[pair[1]]).o;
    if (order === 1) continue;
    const ends = pair.map(k => template.locants[k]),
      locant = componentBondLocant(...ends);
    (order < 2.75 ? doubles : triples).push(locant);
    if (!ends.includes(locant)) compound++;
  }
  for (const list of [doubles, triples]) list.sort((a, b) => a - b);
  return { doubles, triples, compound };
}
/* The groups on the atoms of a ring system named as a substituent, [{atom, prefix}], or null
   when one has no prefix. `label` (ringAtom, edge, ringSet) names them when given. */
function exocyclicRingPrefixes(ringSet, blocked, adj, atoms, label, namer) {
  const exclude = new Set([...blocked, ...ringSet]),
    nameExocyclic =
      label ||
      ((ringAtom, edge) =>
        atoms[edge.i].el === 'C'
          ? edge.o === 1
            ? describeAlkyl(edge.i, exclude, adj, atoms, namer)
            : describeYlidene(edge.i, ringAtom, exclude, adj, atoms, namer)
          : heteroSubstituentPrefix(ringAtom, edge, exclude, adj, atoms, namer));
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
function describeRingSystemSubstituent(root, ringSet, blocked, adj, atoms, label, bond, namer) {
  const system = perceiveNamedRingSystem(
    ringSet,
    atom => adj[atom].filter(edge => ringSet.has(edge.i)).map(edge => edge.i),
    atom => atoms[atom].el
  );
  if (!system) return null;
  const exocyclic = exocyclicRingPrefixes(ringSet, blocked, adj, atoms, label, namer),
    centers = ringStereocenters(ringSet, atoms, blocked);
  if (!exocyclic || !centers) return null;
  const source = stereodescriptorsOf(atoms);
  let best = null;
  for (const path of system.numberings) {
    const ringDoubles = [],
      locant = atom => path.indexOf(atom) + 1,
      doubles = [],
      triples = [];
    let compound = 0;
    for (const [a, b] of system.bonds) {
      const order = adj[path[a]].find(edge => edge.i === path[b]).o;
      if (order === 1) continue;
      if (order !== 2 && order !== 3) return null;
      if (b !== a + 1) compound++;
      (order === 2 ? doubles : triples).push(ringSystemBondLocant(a + 1, b + 1));
      const kind = order === 2 && source.inSystem(path[a], path[b], path);
      if (kind) ringDoubles.push({ loc: a + 1, ...(b !== a + 1 && { to: b + 1 }), kind });
    }
    const entries = exocyclic.map(item => ({ prefix: item.prefix, loc: locant(item.atom) })),
      stereo = [...locatedStereodescriptors(centers, locant), ...ringDoubles],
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
function describeHeteroRingSubstituent(root, ringSet, blocked, adj, atoms, label, bond, namer) {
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
            ? describeAlkyl(edge.i, exclude, adj, atoms, namer)
            : describeYlidene(edge.i, ringAtom, exclude, adj, atoms, namer)
          : heteroSubstituentPrefix(ringAtom, edge, exclude, adj, atoms, namer));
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
      const dehydro = dehydroLocants(path, k => k + 1, atoms),
        key = [
          ...heteromonocycleNumberingKey(
            elements,
            path.map((_, k) => hydrogenation.indicated.includes(k + 1))
          ),
          [locant(root)],
          hydrogenation.added,
          [...hydrogenation.hydro, ...dehydro].sort((a, b) => a - b),
          dehydro,
          entries.map(entry => entry.loc).sort((a, b) => a - b),
          entries
            .slice()
            .sort((a, b) => comparePrefixes(a.prefix, b.prefix) || a.loc - b.loc)
            .map(entry => entry.loc),
          stereochemicalDescriptorScore(stereo)
        ];
      if (!best || compareNumberingKeys(key, best.key) < 0)
        best = { key, path, entries, stereo, hydrogenation, dehydro };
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
      best.entries,
      best.dehydro
    ),
    best.stereo
  );
}
/* P-65.1.7.2, P-66.1.1.4.1.2: the groups -CO-COOH (oxalo) and -CO-CO-NH2 (oxamoil), or null. */
export function oxalicPrefix(start, blocked, adj, atoms) {
  const heavy = atom => heavyEdges(atom, adj, atoms),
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
/* The description of a structure cut from the molecule that owns `atoms` (the acid, amide or hydrazide of
   an acyl group), its atoms those of `side` in order. P-93.5: a descriptor cited in it is that of
   the whole molecule, on which the CIP ranking depends; null when the fragment gives another.
   suffixAt: the atom whose group is the suffix, by default the one the general rules choose. */
export function compoundOfFragment(fragment, side, atoms, namer, suffixAt = null) {
  if (!fragment) return null;
  // The descriptor of a sulfur atom with the free valence is cited before the prefix.
  const members = [...side],
    isCenter = atom => atom === suffixAt && atoms[atom].el !== 'C';
  members.forEach((old, i) => {
    if (!atoms[old].stereo || isCenter(old)) fragment.atoms[i].stereo = null;
  });
  const agrees = () =>
    sameStereodescriptors(fragment, i => (isCenter(members[i]) ? undefined : members[i]), atoms);
  if (!agrees()) {
    // The group that the suffix stands for may rank otherwise than the acid's own OH: the C=N of the suffix takes the
    // configuration whose descriptor is that of the molecule, 4-[(1Z)-2,2,2-trifluoro-N-hidroxietanimidoil]benzoico.
    const at = members.indexOf(suffixAt),
      imino = fragment.bonds.find(
        ({ a, b, o }) => o === 2 && [a, b].includes(at) && fragment.atoms[a === at ? b : a].el === 'N'
      ),
      nitrogen = imino && (imino.a === at ? imino.b : imino.a);
    if (!imino) return null;
    for (const bond of fragment.bonds)
      if (bond.dir && bond.o === 1 && [bond.a, bond.b].includes(nitrogen))
        bond.dir = bond.dir === '/' ? '\\' : '/';
    if (!agrees()) return null;
  }
  return namer.describeCompound(fragment, suffixAt === null ? null : members.indexOf(suffixAt));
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
   group, formed from its acid: -oic acid → -oyl, -carboxylic acid → -carbonyl (benzoyl). */
function describeAcylSubstituent(start, blocked, adj, atoms, namer) {
  const oxalic = oxalicPrefix(start, blocked, adj, atoms);
  if (oxalic) return oxalic;
  const side = new Set(collectConnectedAtoms(start, blocked, adj, atoms)),
    structure = structureOf(atoms),
    link = adj[start].find(edge => blocked.has(edge.i) && atoms[edge.i].el !== 'H')?.i;
  if (!structure || link === undefined) return null;
  const acid = extractAcidFragment(structure.input, structure.idx, side, start, link);
  return acylPrefixOf(compoundOfFragment(acid, side, atoms, namer, start));
}
/* A one-carbon group -CO-X, X a heteroatom, as the prefix of its class (the carbon cannot be part
   of a chain, P-65.1.2.3): carboxy, alkoxycarbonyl (P-65.6.3.2.3), carbamoyl and its N-substituted
   forms (P-66.1.1.4.3), carbonohalidoyl (P-65.5.3). Null when such a group has no prefix here;
   undefined when the carbon is not such a group. */
/* P-62.3.1.2, P-65.1.7.2.2: the carbon of an imidoyl group -C(=NR)-R′ or -CH=NH, outside `blocked`:
   =N outside a ring with at most one group on it, the other neighbors carbon. */
export function isImidoylCarbon(carbon, blocked, adj, atoms) {
  if (atoms[carbon].el !== 'C' || atoms[carbon].q || isRingAtom(carbon, adj, atoms)) return false;
  const others = adj[carbon].filter(edge => atoms[edge.i].el !== 'H' && !blocked.has(edge.i)),
    imino = others.filter(edge => edge.o === 2 && atoms[edge.i].el === 'N');
  // The other neighbor is a carbon atom, or that nitrogen atom of a ring: piperidina-1-carboximidamido.
  const isBearer = ({ i }) =>
    atoms[i].el === 'C' || (atoms[i].el === 'N' && !atoms[i].q && isRingAtom(i, adj, atoms));
  if (imino.length !== 1 || others.some(edge => edge !== imino[0] && !isBearer(edge))) return false;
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
  return others.length > 1 || heavyEdges(nitrogen, adj, atoms).length === 1;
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
function describeAmidineGroup(start, blocked, adj, atoms, namer) {
  if (atoms[start].el !== 'C' || atoms[start].q || isRingAtom(start, adj, atoms)) return undefined;
  const others = adj[start].filter(edge => atoms[edge.i].el !== 'H' && !blocked.has(edge.i));
  if (others.length !== 2 || others.some(edge => atoms[edge.i].el !== 'N')) return undefined;
  const [amino, imino] = [1, 2].map(order => others.find(edge => edge.o === order)?.i);
  if (amino === undefined || imino === undefined) return undefined;
  const inner = new Set([...blocked, start]);
  // P-73.6: with its hydron, a methyl group with two prefixes, amino(azanioilideno)metil.
  if (atoms[imino].q === 1 && !atoms[amino].q) return undefined;
  // With the amino nitrogen atom in a ring it is the acyl group of a ring acid, piperidina-1-carboximidoil.
  if (isImidoylCarbon(start, blocked, adj, atoms)) return undefined;
  if ([amino, imino].some(atom => atoms[atom].q || isRingAtom(atom, adj, atoms))) return null;
  const groups = [amino, imino].map(nitrogen =>
    adj[nitrogen]
      .filter(edge => edge.i !== start && atoms[edge.i].el !== 'H')
      .map(edge =>
        edge.o === 1 ? describeNitrogenSubstituent(nitrogen, edge.i, adj, atoms, namer, inner) : null
      )
  );
  if (!groups.flat().every(Boolean)) return null;
  // [(Z)-N′-hidroxicarbamimidoil].
  const kind = stereodescriptorsOf(atoms).double(start, imino),
    prefix = carbamimidoylPrefix(...groups);
  return prefix && withStereodescriptors(prefix, kind ? [{ loc: 1, kind }] : []);
}
function describeCarbonylGroup(start, blocked, adj, atoms, namer) {
  if (atoms[start].el !== 'C' || (atoms[start].q || 0) !== 0) return undefined;
  const halideAcyl = describeCarbonicHalideAcyl(start, blocked, adj, atoms);
  if (halideAcyl) return halideAcyl;
  const heavy = i => heavyEdges(i, adj, atoms),
    others = heavy(start).filter(edge => !blocked.has(edge.i)),
    oxo = others.filter(edge => isDoubleChalcogen(edge, adj, atoms)),
    rest = others.filter(edge => !oxo.includes(edge));
  if (heavy(start).length - others.length !== 1 || oxo.length !== 1 || rest.length !== 1) return undefined;
  const [{ i: hetero, o: order }] = rest,
    element = atoms[hetero].el;
  if (element === 'C' || order !== 1) return undefined;
  if ((atoms[hetero].q || 0) !== 0) return null;
  const chalcogen = atoms[oxo[0].i].el;
  // P-65.1.7.4: on a ring nitrogen atom, or on the atom of a parent hydride other than azane and the chalcogens, it is
  // the acyl group of a carboxylic acid, piperidina-1-carbonil, silanocarbonil.
  if (element === 'N' ? isRingAtom(hetero, adj, atoms) : !CHALCOGENS.includes(element))
    return blocked.has(hetero) ? null : describeAcylSubstituent(start, blocked, adj, atoms, namer);
  const inner = new Set([...blocked, start, hetero]),
    beyond = heavy(hetero).filter(edge => edge.i !== start);
  // P-66.3.2.1: -CO-NH-NH2 is hydrazinecarbonyl (2-(hidrazinacarbonil)benzeno-1-sulfônico), 2-benzoil-hidrazina-1-carbonil.
  if (
    element === 'N' &&
    beyond.some(edge => atoms[edge.i].el === 'N' && !isNitroOrNitroso(edge.i, hetero, adj, atoms))
  ) {
    const acid = { O: 'carboxylicAcid', S: 'carboxylicAcid=S' }[chalcogen];
    return acid ? hydrazineAcylPrefix(hetero, start, acid, blocked, adj, atoms, namer) : null;
  }
  // P-65.7: an acyl group on the oxygen makes an anhydride, a prefix beside an acid:
  // (acetiloxi)carbonil.
  if (
    element === 'O' &&
    chalcogen === 'O' &&
    beyond.length === 1 &&
    beyond[0].o === 1 &&
    isAcylCarbon(beyond[0].i, inner, adj, atoms)
  ) {
    const acyl = describeAlkyl(beyond[0].i, inner, adj, atoms, namer);
    return acyl && oxycarbonylPrefix(oxyPrefix(acyl));
  }
  // P-65.1.5.3: (hidroxissulfanil)carbonil, (sulfaniloxi)carbonotioil.
  if (CHALCOGENS.includes(element) && beyond.some(edge => CHALCOGENS.includes(atoms[edge.i].el))) {
    const pair = describeChalcogenPair(hetero, start, new Set([...blocked, start]), adj, atoms, namer);
    return pair ? oxycarbonylPrefix(pair, chalcogen) : null;
  }
  const isRingNitrogen = i => atoms[i].el === 'N' && !atoms[i].q && isRingAtom(i, adj, atoms);
  // P-66.1.2: an N-acyl carbamoyl group, acetilcarbamoil, (metanosulfonil)carbamoil.
  if (
    beyond.some(
      edge =>
        edge.o !== 1 ||
        (element === 'N'
          ? atoms[edge.i].el !== 'C' &&
            !isSulfurAcyl(edge.i, hetero, adj, atoms) &&
            // Hidroxicarbamoil, metoxicarbamoil.
            !isNitrogenChalcogenGroup(edge.i, hetero, adj, atoms)
          : // P-65.7.6.4.2: (acetilsulfanil)carbonil. {[(2,5-dioxopirrolidin-1-il)oxi]carbonil}.
            (atoms[edge.i].el !== 'C' && !(element === 'O' && isRingNitrogen(edge.i))) ||
            (element === 'O' && isAcylCarbon(edge.i, inner, adj, atoms)))
    )
  )
    return null;
  const groups = beyond.map(edge =>
    atoms[edge.i].el === 'C'
      ? describeAlkyl(edge.i, inner, adj, atoms, namer)
      : element === 'O'
        ? describeRingSubstituent(edge.i, inner, adj, atoms, namer)
        : describeNitrogenSubstituent(hetero, edge.i, adj, atoms, namer, inner)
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
  return null;
}
/* P-65.2.1.5, P-65.5.4: the group of carbonic acid with a halogen atom or a pseudohalogen group, -CO-Cl, -CO-CN, -CS-Cl,
   -C(=NH)-Cl; undefined for another carbon atom. */
function describeCarbonicHalideAcyl(carbon, blocked, adj, atoms) {
  const edges = heavyEdges(carbon, adj, atoms),
    others = edges.filter(edge => !blocked.has(edge.i)),
    double = others.find(edge => edge.o === 2),
    single = others.find(edge => edge.o === 1);
  if (edges.length !== 3 || others.length !== 2 || !double || !single || isRingAtom(carbon, adj, atoms))
    return undefined;
  const key = acylDouble(double, carbon, adj, atoms),
    halide = halideGroup(single.i, carbon, adj, atoms)?.group;
  if (!key || !halide) return undefined;
  const name = carbonicAcylName(halide, key);
  return isSimplePrefixName(name) ? simplePrefix(name) : acylPrefix(name, false);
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
function nameAlkylChainBranches(candidate, blocked, adj, atoms, namer) {
  if (candidate.branches) return true;
  const inner = new Set([...blocked, ...candidate.order]),
    branches = [];
  for (const side of candidate.sides) {
    // P-61.2.3: a double bond that leaves the chain, (3-metil-2-metilidenobut-3-en-1-il)benzeno.
    const prefix =
      side.prefix ??
      (side.bond === 1
        ? describeAlkyl(side.root, inner, adj, atoms, namer)
        : side.bond === 2
          ? describeAlkylidene(side.root, side.from, inner, adj, atoms, namer)
          : null);
    if (!prefix) return false;
    branches.push({ loc: side.loc, prefix });
  }
  candidate.branches = branches;
  const cited = branches
    .slice()
    .map(({ loc, prefix }) => ({ loc, spelled: prefix.text, name: withoutDescriptors(prefix.text) }))
    .sort((a, b) => comparePrefixNames(a.name, b.name) || a.loc - b.loc);
  candidate.branchNames = cited.map(branch => branch.name);
  candidate.citedLocants = cited.map(branch => branch.loc);
  candidate.stereoScore = stereochemicalDescriptorScore(
    chainStereodescriptors(candidate.order, atoms, blocked) ?? []
  );
  // P-45.6.3: R before S in the names of the branches.
  const spelled = cited.sort((a, b) => comparePrefixNames(a.spelled, b.spelled) || a.loc - b.loc);
  candidate.spelledLocants = spelled.map(branch => branch.loc);
  candidate.spelledNames = spelled.map(branch => branch.spelled);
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
    compareInOrder(left.spelledLocants, right.spelledLocants) ||
    comparePrefixNameLists(left.spelledNames, right.spelledNames) ||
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
export function describeAlkyl(start, blocked, adj, atoms, namer) {
  let byAtoms = ALKYL_DESCRIPTIONS.get(adj);
  if (!byAtoms) ALKYL_DESCRIPTIONS.set(adj, (byAtoms = new WeakMap()));
  let descriptions = byAtoms.get(atoms);
  if (!descriptions) byAtoms.set(atoms, (descriptions = new Map()));
  const key = start + '|' + [...blocked].sort((a, b) => a - b).join(',');
  if (!descriptions.has(key))
    descriptions.set(key, describeCarbonSubstituent(start, blocked, adj, atoms, namer));
  return descriptions.get(key);
}
function describeCarbonSubstituent(start, blocked, adj, atoms, namer) {
  if (isCyanoCarbon(start, adj, atoms))
    return adj[start].filter(edge => blocked.has(edge.i) && atoms[edge.i].el !== 'H').length === 1
      ? simplePrefix('ciano')
      : null;
  const carbonyl = describeCarbonylGroup(start, blocked, adj, atoms, namer);
  if (carbonyl !== undefined) return carbonyl;
  if (isAcylCarbon(start, blocked, adj, atoms))
    return describeAcylSubstituent(start, blocked, adj, atoms, namer);
  const imidic = describeImidicGroup(start, blocked, adj, atoms);
  if (imidic) return imidic;
  const amidine = describeAmidineGroup(start, blocked, adj, atoms, namer);
  if (amidine !== undefined) return amidine;
  if (isImidoylGroup(start, blocked, adj, atoms))
    return describeAcylSubstituent(start, blocked, adj, atoms, namer);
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
  if (cyclic.has(start)) return describeRingSubstituent(start, blocked, adj, atoms, namer);
  const replacementChain = describeReplacementChainGroup(start, blocked, adj, atoms, namer);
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
              ? describeRingSubstituent(edge.i, heteroBlocked, adj, atoms, namer)
              : edge.o === 2
                ? describeYlidene(edge.i, atom, heteroBlocked, adj, atoms, namer)
                : null
            : heteroSubstituentPrefix(atom, edge, heteroBlocked, adj, atoms, namer);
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
      .filter(candidate => nameAlkylChainBranches(candidate, blocked, adj, atoms, namer));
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
   center whose ligands are equivalent is not stereogenic and takes no descriptor. The double
   bonds of the ring take none with fewer than eight atoms (P-93.5.1.4.1); those of a monocycle and of a
   von Baeyer or spiro system are added where these are described, and another larger ring with one fails the
   read-back check. `outside`: the atoms beyond the free valence. */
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
export function describeAlkylidene(start, parent, blocked, adj, atoms, namer) {
  const plain = describeSimpleAlkylidene(start, parent, blocked, adj, atoms);
  if (plain) return plain;
  if (atoms[start]?.el !== 'C') return null;
  const bonds = adj[start].filter(edge => blocked.has(edge.i) && atoms[edge.i].el !== 'H');
  if (bonds.length !== 1 || bonds[0].i !== parent || bonds[0].o !== 2) return null;
  const alkyl = describeAlkyl(start, blocked, adj, atoms, namer);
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
function describePhaneGroup(root, blocked, adj, atoms, namer) {
  const members = collectSubstituentAtoms(root, blocked, adj, atoms);
  if (!mayHoldPhane(members, adj, atoms)) return undefined;
  let byAtoms = PHANE_DESCRIPTIONS.get(adj);
  if (!byAtoms) PHANE_DESCRIPTIONS.set(adj, (byAtoms = new WeakMap()));
  let descriptions = byAtoms.get(atoms);
  if (!descriptions) byAtoms.set(atoms, (descriptions = new Map()));
  const key = root + '|' + [...members].join(',');
  if (!descriptions.has(key)) descriptions.set(key, phaneGroupOf(root, members, adj, atoms, namer));
  return descriptions.get(key);
}
function phaneGroupOf(root, members, adj, atoms, namer) {
  const description = namer.describeFragment(
    members,
    [root],
    { atoms, adj },
    { asSubstituent: true, containing: [root], citesStereo: true }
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
function describeRingAssemblyGroup(root, blocked, adj, atoms, namer) {
  // Kept for the structure, as those of describeAlkyl.
  const members = collectSubstituentAtoms(root, blocked, adj, atoms),
    key = root + '|' + [...members].join(',');
  let byAtoms = ASSEMBLY_DESCRIPTIONS.get(adj);
  if (!byAtoms) ASSEMBLY_DESCRIPTIONS.set(adj, (byAtoms = new WeakMap()));
  let descriptions = byAtoms.get(atoms);
  if (!descriptions) byAtoms.set(atoms, (descriptions = new Map()));
  if (!descriptions.has(key)) descriptions.set(key, assemblyGroupOf(root, members, adj, atoms, namer));
  return descriptions.get(key);
}
function assemblyGroupOf(root, members, adj, atoms, namer) {
  const description = namer.describeFragment(
    members,
    [root],
    { atoms, adj },
    { asSubstituent: true, containing: [root], citesStereo: true }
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
