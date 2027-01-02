import { copyAt, suffixGroupsOf, withSuffixGroups } from './name-composition.js';
import { ChargeModel, implicitH } from '../chemistry.js';
import { EL, CHALCOGENS } from '../elements.js';
import { MAX_BONDS, MAX_LAYOUT_ATOMS } from '../constants.js';
import { validateGraph } from '../graph.js';
import { dehydroBondLocants, mancudeDoubleLocants, ringDoubleLocants } from './heteromonocycles.js';
import { fusedDoubleBonds, fusedTemplateNamed, templateBondOrders, templatePosition } from './fused-rings.js';
import { ringSystemNamed } from './ring-system-hydrides.js';
import { NomenclatureError } from './errors.js';
import { perfectMatching } from './ring-matching.js';
import { applyIUPACStereo, locatedStereodescriptors } from './cip.js';
import {
  METAL_BONDS,
  STANDARD_BONDING_NUMBERS,
  baseElement,
  bondingNumberOf,
  lambdaOf
} from './bonding-numbers.js';
import { heteroChainNamed } from './hetero-chains.js';
import { HALIDE_STRUCTURES } from './acyl-halide-groups.js';
import { singleInfixes } from './oxoacid-names.js';
import { HALOGENYL_GROUPS } from './name-tree.js';
import { patternStructure, patternWithLetters } from './suffix-analogues.js';
import {
  COMPOSITE_LOCANT_BASE,
  nitrogenLocant,
  readNitrogenLocant,
  ringSystemBondLocant,
  componentBondPositions,
  writtenNitrogenLocant
} from './lexicon.js';
import { phaneBondPositions, phaneReadLocant, phaneSkeletonBonds } from './phanes.js';
import {
  assemblyLocant,
  assemblyUnitLocant,
  assemblyComponent,
  componentDoubleBonds,
  componentIndicatedPositions
} from './ring-assemblies.js';
import {
  IUPAC_SUFFIX_FORMS,
  IUPAC_SUFFIX_STRUCTURES,
  acidAtomOfKind,
  chalcogenOfKind,
  oxygenKind,
  suffixDoubleBonded,
  suffixForm
} from './suffixes.js';
import {
  IUPAC_CHALCOGENYL_LINKS,
  IUPAC_SIMPLE_PREFIX_STRUCTURES,
  IUPAC_SULFUR_ACYL_SUBSTITUENTS
} from './prefix-structures.js';
import {
  parseAcylPrefixName,
  parseAcylaminoPrefixName,
  parseCationylFragment,
  parseAcyloxyPrefixName
} from './compound-groups.js';
/* The bonding number of the atoms named with the λ-convention, by atom, in each structure built from a
   name (P-14.1.3); validateNamedGraph gives them their hydrogen atoms once the bonds are known. */
const BONDING_NUMBERS = new WeakMap();
const bondingNumbersOf = g => BONDING_NUMBERS.get(g) ?? BONDING_NUMBERS.set(g, new Map()).get(g);
/* `symbol`: an element, or one with a nonstandard bonding number (bonding-numbers.js). */
export function addNameAtom(g, symbol) {
  if (g.atoms.length >= MAX_LAYOUT_ATOMS)
    throw new NomenclatureError('A estrutura está limitada a ' + MAX_LAYOUT_ATOMS + ' átomos.');
  const i = g.atoms.length,
    bonds = lambdaOf(symbol);
  g.atoms.push({ el: baseElement(symbol), q: 0, x: 0, y: 0 });
  if (bonds !== null) bondingNumbersOf(g).set(i, bonds);
  // The hydrogen atoms of a metal are always given (chemistry.js): those of its bonding number here
  // (metilestanano, trifenilbismutano).
  else if (EL[symbol]?.metal && STANDARD_BONDING_NUMBERS[symbol])
    bondingNumbersOf(g).set(i, STANDARD_BONDING_NUMBERS[symbol]);
  return i;
}
export function addNameBond(g, a, b, o = 1) {
  if (g.bonds.length >= MAX_BONDS)
    throw new NomenclatureError('A estrutura está limitada a ' + MAX_BONDS + ' ligações.');
  g.bonds.push({ a, b, o });
}
export function setNamedBondOrder(g, a, b, o) {
  const bond = g.bonds.find(edge => (edge.a === a && edge.b === b) || (edge.a === b && edge.b === a));
  if (!bond) return false;
  bond.o = o;
  return true;
}
/* Builds the structure of a prefix tree (name-tree.js) and bonds it to atom `at`. `parseName` reads a complete
   name (parseIUPACName): that of the compound an acyl, acylamino or cationic group comes from. */
export function addPrefix(g, at, prefix, parseName) {
  const record = partAtomsOf(g),
    scope = record.scope,
    first = g.atoms.length;
  if (!scope.has(prefix))
    scope.set(prefix, {
      node: prefix,
      count: 0,
      atoms: [],
      children: new Map(),
      copies: [],
      positions: [],
      centers: []
    });
  const entry = scope.get(prefix);
  const instance = { prefix, at, atoms: [], children: [], locate: null },
    siblings = record.instances,
    located = entry.positions.length;
  siblings.push(instance);
  record.scope = entry.children;
  record.entry = entry;
  record.instances = instance.children;
  BUILD_PREFIX[prefix.kind](g, at, prefix, parseName);
  record.instances = siblings;
  instance.locate = entry.positions[located] ?? null;
  if (prefix.centerStereo) {
    const link = g.bonds.find(({ a, b }) => (a === at && b >= first) || (b === at && a >= first));
    const center = link.a === at ? link.b : link.a;
    entry.centers.push(center);
    addPrefixStereodescriptors(g, [{ kind: prefix.centerStereo, center }]);
  }
  record.scope = scope;
  entry.count++;
  for (let i = first; i < g.atoms.length; i++) {
    entry.atoms.push(i);
    instance.atoms.push(i);
  }
  if (prefix.isotopes) {
    const inner = new Set(instance.children.flatMap(child => child.atoms));
    record.isotopes.push({
      text: prefix.isotopes,
      atoms: instance.atoms.filter(i => !inner.has(i)),
      locate: instance.locate
    });
  }
}
/* The atoms each part of a substitutive name gave to the structure built from it: {parent, suffix,
   oxide, prefixes, organyls}, the last two Map prefix → {node, count, atoms, children}, with the
   prefixes inside each one in `children`, and in `copies` the structures it was copied from when
   it was read as a name (an acyl group, name-composition.js), in `positions`, for a chain or ring, the
   function that gives the atom of a locant in each copy, and in `centers` the atom of its descriptor
   without locant. Equal prefixes are one node (name-tree.js) and are cited
   together, so they share an entry; `instances` has each one apart, in the order they were added, {prefix, at,
   atoms, children, locate}, and `isotopes` the descriptors of nuclides on them (isotopes.js). `scope` is the map that takes the next prefix, `entry` the last one begun. */
const PART_ATOMS = new WeakMap();
function partAtomsOf(g) {
  if (!PART_ATOMS.has(g)) {
    const prefixes = new Map();
    PART_ATOMS.set(g, {
      parent: [],
      suffix: [],
      oxide: [],
      prefixes,
      organyls: new Map(),
      scope: prefixes,
      instances: [],
      isotopes: []
    });
  }
  return PART_ATOMS.get(g);
}
/* What addPrefix recorded for a structure built without a substitutive description: {prefixes, organyls}. */
export const recordedPrefixes = g => partAtomsOf(g);
/* The prefixes added from now on are organyl groups of an ester, words of their own. */
export function beginOrganyls(g) {
  const record = partAtomsOf(g);
  record.scope = record.organyls;
}
/* Records the positions of the chain or ring prefix being added, before the prefixes on it are. */
const recordPositions = (g, atomAt) => partAtomsOf(g).entry.positions.push(atomAt);
function addOwnPrefixes(g, atoms, prefixes, parseName) {
  for (const { loc, prefix } of prefixes) addPrefix(g, atoms[loc - 1], prefix, parseName);
}
/* An alkyl chain (P-29.2) bonded through its free valence, with bond order 1 (alkyl) or 2 (alkylidene). */
function addChain(
  g,
  at,
  { length, attachment, prefixes = [], doubles = [], triples = [], stereo = [] },
  order,
  parseName
) {
  if (stereo.some(({ loc }) => !(loc >= 1 && loc <= length)))
    throw new NomenclatureError('Locante estereoquímico fora da cadeia.');
  const chain = Array.from({ length }, () => addNameAtom(g, 'C'));
  recordPositions(g, loc => chain[loc - 1]);
  for (let i = 1; i < chain.length; i++)
    addNameBond(g, chain[i - 1], chain[i], doubles.includes(i) ? 2 : triples.includes(i) ? 3 : 1);
  addPrefixStereodescriptors(
    g,
    stereo.map(({ loc, kind }) =>
      ['E', 'Z'].includes(kind)
        ? doubles.includes(loc)
          ? { kind, bond: [chain[loc - 1], chain[loc]] }
          : { kind, doubleFrom: chain[loc - 1] }
        : { kind, center: chain[loc - 1] }
    )
  );
  addNameBond(g, at, chain[attachment - 1], order);
  addOwnPrefixes(g, chain, prefixes, parseName);
}
/* Copies a fragment {graph, nitrogen, stereo}, whose free valence is on the atom `nitrogen`; `stereo`
   are its descriptors (locatedStereodescriptors) when they are not those of `graph` itself. */
function addFragment(g, at, fragment) {
  const offset = g.atoms.length;
  for (const atom of fragment.graph.atoms) {
    const i = addNameAtom(g, atom.el);
    g.atoms[i].q = atom.q || 0;
    if (Number.isInteger(atom.hx)) g.atoms[i].hx = atom.hx;
  }
  for (const bond of fragment.graph.bonds)
    g.bonds.push({
      ...bond,
      a: bond.a + offset,
      b: bond.b + offset,
      dir: undefined,
      dirFrom: undefined
    });
  // P-93.5: its descriptors are applied in the whole structure.
  addPrefixStereodescriptors(
    g,
    (fragment.stereo ?? locatedStereodescriptors(fragment.graph)).map(({ kind, center, bond }) =>
      bond ? { kind, bond: bond.map(atom => atom + offset) } : { kind, center: center + offset }
    )
  );
  addNameBond(g, at, fragment.nitrogen + offset, fragment.order ?? 1);
  // The prefix being added, for the parts of its own name.
  partAtomsOf(g).entry.copies.push(copyAt(fragment.graph, offset));
}
function requireFragment(fragment, prefix) {
  if (!fragment) throw new NomenclatureError('O prefixo ' + prefix.text + ' ainda não é suportado.');
  return fragment;
}
const BUILD_PREFIX = Object.freeze({
  simple: (g, at, prefix) => {
    const [first] = addSuffixGroup(g, at, IUPAC_SIMPLE_PREFIX_STRUCTURES[prefix.name]),
      oxygens = HALOGENYL_GROUPS[prefix.name]?.[1];
    // The halogen atom of iodosil has the bonding number 3, that of iodil 5.
    if (oxygens) setBondingNumber(g, first, 2 * oxygens + 1);
  },
  alkyl: (g, at, prefix, parseName) => addChain(g, at, prefix, 1, parseName),
  alkylidene: (g, at, prefix, parseName) => addChain(g, at, prefix, 2, parseName),
  // The ring groups bonded by their free valence, double for an "-ilideno" group (P-29.2).
  ring: (g, at, { size, aromatic, prefixes, stereo, bond = 1, ...multiple }, parseName) => {
    const ring = Array.from({ length: size }, () => addNameAtom(g, 'C')),
      { doubles, triples } = aromatic ? benzeneBonds(multiple.dehydro) : multiple,
      order = loc => (doubles.includes(loc) ? 2 : triples.includes(loc) ? 3 : 1);
    recordPositions(g, loc => ring[loc - 1]);
    addNameBond(g, at, ring[0], bond);
    for (let i = 0; i < size; i++) addNameBond(g, ring[i], ring[(i + 1) % size], order(i + 1));
    addRingStereodescriptors(g, stereo, loc => ring[loc - 1]);
    addOwnPrefixes(g, ring, prefixes, parseName);
  },
  // P-29.3: a heteromonocycle with its heteroatoms and the double bonds of its mancude form.
  heteroRing: (g, at, { hetero, dehydro, attachment, prefixes, stereo, bond = 1 }, parseName) => {
    const size = hetero.elements.length,
      hydrogenated = hetero.hydro.length + hetero.added.length + dehydro.length > 0,
      triples = dehydrogenatedBonds(dehydro, size),
      // The atom of the free valence takes no ring double bond when it is nitrogen or bears a double one.
      exo = hydrogenated && (bond === 2 || hetero.elements[attachment - 1] === 'N') ? [attachment] : [],
      doubles = !hetero.mancude
        ? []
        : hydrogenated
          ? ringDoubleLocants(hetero.elements, [
              ...new Set([...hetero.indicated, ...hetero.hydro, ...dehydro, ...hetero.added, ...exo])
            ])
          : mancudeDoubleLocants(hetero.elements, hetero.indicated);
    if (!doubles) throw new NomenclatureError('O hidrogênio indicado não corresponde ao anel.');
    // A double free valence on a mancude ring needs indicated hydrogen there (4H-piran-4-ilideno).
    if (bond === 2 && hetero.mancude && !hydrogenated && !hetero.indicated.includes(attachment))
      throw new NomenclatureError('A valência livre dupla exige hidrogênio indicado no átomo.');
    const ring = hetero.elements.map(el => addNameAtom(g, el));
    recordPositions(g, loc => ring[loc - 1]);
    for (let k = 0; k < size; k++)
      addNameBond(
        g,
        ring[k],
        ring[(k + 1) % size],
        doubles.includes(k + 1) ? 2 : triples.includes(k + 1) ? 3 : 1
      );
    addNameBond(g, at, ring[attachment - 1], bond);
    addRingStereodescriptors(g, stereo, loc => ring[loc - 1]);
    addOwnPrefixes(g, ring, prefixes, parseName);
  },
  // P-25: a fused system with the double bonds of one Kekulé form of its hydrogenation; a free
  // valence on a fusion atom, or a double one, leaves its atom without one.
  fusedRing: (g, at, { fused, attachment, prefixes, stereo, bond = 1, ...endings }, parseName) => {
    const template = fusedTemplateNamed(fused.name),
      position = loc => templatePosition(template, loc),
      exo =
        bond === 2 ||
        template.neighbors[position(attachment)].length > 2 ||
        template.elements[position(attachment)] === 'N'
          ? [attachment]
          : [],
      doubles = fusedDoubleBonds(template, [
        ...new Set([...fused.indicated, ...fused.hydro, ...endings.dehydro, ...fused.added, ...exo])
      ]);
    if (!doubles) throw new NomenclatureError('A hidrogenação do sistema fundido não é possível.');
    const atoms = template.elements.map(el => addNameAtom(g, el)),
      orderOf = templateBondOrders(template, doubles, endings);
    if (!orderOf) throw new NomenclatureError('Locante de ligação múltipla fora do sistema de anéis.');
    recordPositions(g, loc => atoms[position(loc)]);
    for (const [a, b] of template.bonds) addNameBond(g, atoms[a], atoms[b], orderOf(a, b));
    addNameBond(g, at, atoms[position(attachment)], bond);
    addRingStereodescriptors(g, stereo, loc => atoms[position(loc)]);
    for (const { loc, prefix } of prefixes) addPrefix(g, atoms[position(loc)], prefix, parseName);
  },
  // P-23, P-24: a von Baeyer or spiro system with the multiple bonds of its ending.
  ringSystem: (g, at, { system, attachment, doubles, triples, prefixes, stereo, bond = 1 }, parseName) => {
    const skeleton = ringSystemNamed(system.replacement, system.stem);
    if (!skeleton) throw new NomenclatureError('O sistema de anéis não é reconhecido.');
    const order = new Map([...doubles.map(loc => [loc, 2]), ...triples.map(loc => [loc, 3])]),
      atoms = skeleton.elements.map(el => addNameAtom(g, el));
    recordPositions(g, loc => atoms[loc - 1]);
    for (const [a, b] of skeleton.bonds)
      addNameBond(g, atoms[a], atoms[b], order.get(ringSystemBondLocant(a + 1, b + 1)) ?? 1);
    addNameBond(g, at, atoms[attachment - 1], bond);
    addRingStereodescriptors(g, stereo, loc => atoms[loc - 1]);
    for (const { loc, prefix } of prefixes) addPrefix(g, atoms[loc - 1], prefix, parseName);
  },
  // P-28, P-29.3: a ring assembly bonded by its free valence, with its own prefixes.
  ringAssembly: (g, at, { assembly, attachment, prefixes, stereo }, parseName) => {
    const { position } = addAssemblyAtoms(g, assembly),
      atom = position(attachment);
    if (atom < 0 || prefixes.some(entry => position(entry.loc) < 0))
      throw new NomenclatureError('Locante fora do conjunto de anéis.');
    recordPositions(g, position);
    addNameBond(g, at, atom);
    addRingStereodescriptors(g, stereo, position);
    for (const { loc, prefix } of prefixes) addPrefix(g, position(loc), prefix, parseName);
  },
  // P-26: a phane bonded by its free valence.
  phane: (g, at, { phane, doubles, triples, attachment, prefixes, stereo }, parseName) => {
    const built = addPhaneAtoms(g, phane, { doubles, triples }),
      atom = built.position(attachment);
    if (atom < 0 || prefixes.some(entry => built.position(entry.loc) < 0))
      throw new NomenclatureError('Locante fora do fano.');
    recordPositions(g, built.position);
    addNameBond(g, at, atom);
    addPhaneStereodescriptors(g, stereo, built);
    for (const { loc, prefix } of prefixes) addPrefix(g, built.position(loc), prefix, parseName);
  },
  chalcogenyl: (g, at, { group, ending }, parseName) => {
    const link = IUPAC_CHALCOGENYL_LINKS[ending];
    addPrefix(g, addSuffixGroup(g, at, link.atoms)[link.groupAt], group, parseName);
  },
  mononuclearyl: (g, at, { element, substituents, bond = 1 }, parseName) => {
    const center = addNameAtom(g, element);
    addNameBond(g, at, center, bond);
    for (const substituent of substituents) addPrefix(g, center, substituent, parseName);
    if (baseElement(element) === 'N') separateOxideCharges(g, center);
  },
  phosphoryl: (g, at, { element, infixes, organyls, groups }, parseName) => {
    const nitride = infixes.includes('nitride'),
      singles = singleInfixes(infixes).filter(key => key !== 'nitride'),
      [double = 'O'] = infixes.filter(key => !singles.includes(key)),
      [center, first] = addSuffixGroup(g, at, [
        [element, -1, 1],
        nitride ? ['N', 0, 3] : [double === 'imide' || double === 'hydrazone' ? 'N' : double, 0, 2]
      ]);
    if (double === 'hydrazone') addNameBond(g, first, addNameAtom(g, 'N'));
    for (const key of singles) {
      const structure = HALIDE_STRUCTURES[key] ?? [
        ['N', -1, 1],
        ...(key === 'hydrazide' ? [['N', 0, 1]] : [])
      ];
      addSuffixGroup(g, center, structure);
    }
    for (const prefix of [...organyls, ...groups]) addPrefix(g, center, prefix, parseName);
    // -PH2(=O): its bonds alone would be those of phosphorus(III).
    if (!organyls.length && !groups.length && !singles.length) g.atoms[center].hx = 2;
  },
  amino: (g, at, { substituents, stereo = [] }, parseName) => {
    const nitrogen = addNameAtom(g, 'N');
    addNameBond(g, at, nitrogen);
    if (stereo.length) recordPositions(g, () => nitrogen);
    addPrefixStereodescriptors(
      g,
      stereo.map(({ kind }) => ({ kind, doubleFrom: nitrogen }))
    );
    for (const substituent of substituents) addPrefix(g, nitrogen, substituent, parseName);
  },
  carbamimidoyl: (g, at, { amino, imino, stereo = [] }, parseName) => {
    const [, single, double] = addSuffixGroup(g, at, [
      ['C', -1, 1],
      ['N', 0, 1],
      ['N', 0, 2]
    ]);
    if (stereo.length) recordPositions(g, () => double);
    addPrefixStereodescriptors(
      g,
      stereo.map(({ kind }) => ({ kind, doubleFrom: double }))
    );
    for (const substituent of amino) addPrefix(g, single, substituent, parseName);
    for (const substituent of imino) addPrefix(g, double, substituent, parseName);
  },
  sulfamoyl: (g, at, { substituents }, parseName) => {
    const [, nitrogen] = addSuffixGroup(g, at, IUPAC_SIMPLE_PREFIX_STRUCTURES.sulfamoil);
    for (const substituent of substituents) addPrefix(g, nitrogen, substituent, parseName);
  },
  acyl: (g, at, prefix, parseName) => {
    // P-65.3.2.3: alkanesulfinyl and alkanesulfonyl groups.
    const sulfurAcyl = IUPAC_SULFUR_ACYL_SUBSTITUENTS[prefix.name];
    if (sulfurAcyl) {
      const oxo = Array.from({ length: sulfurAcyl.oxoCount }, () => ['O', 0, 2]),
        [sulfur] = addSuffixGroup(g, at, [['S', -1, 1], ...oxo]);
      addChain(g, sulfur, sulfurAcyl, 1, parseName);
      return;
    }
    addFragment(g, at, requireFragment(parseAcylPrefixName(prefix.name, parseName), prefix));
  },
  oxycarbonyl: (g, at, { oxy, chalcogen }, parseName) => {
    const [carbon] = addSuffixGroup(g, at, [
      ['C', -1, 1],
      [chalcogen, 0, 2]
    ]);
    addPrefix(g, carbon, oxy, parseName);
  },
  carbamoyl: (g, at, { substituents, chalcogen }, parseName) => {
    const [, , nitrogen] = addSuffixGroup(g, at, [
      ['C', -1, 1],
      [chalcogen, 0, 2],
      ['N', 0, 1]
    ]);
    for (const substituent of substituents) addPrefix(g, nitrogen, substituent, parseName);
  },
  acyloxy: (g, at, prefix, parseName) =>
    addFragment(g, at, requireFragment(parseAcyloxyPrefixName(prefix.text, parseName), prefix)),
  acylamino: (g, at, prefix, parseName) =>
    addFragment(g, at, requireFragment(parseAcylaminoPrefixName(prefix.name, parseName), prefix)),
  heteroChainyl: (g, at, { chain, attachment, prefixes, stereo = [] }, parseName) => {
    const { elements, doubles } = heteroChainNamed(chain),
      atoms = elements.map(element => addNameAtom(g, element));
    recordPositions(g, loc => atoms[loc - 1]);
    for (let k = 1; k < atoms.length; k++)
      addNameBond(g, atoms[k - 1], atoms[k], doubles.includes(k) ? 2 : 1);
    addPrefixStereodescriptors(
      g,
      stereo.map(({ loc, kind }) =>
        doubles.includes(loc)
          ? { kind, bond: [atoms[loc - 1], atoms[loc]] }
          : { kind, doubleFrom: atoms[loc - 1] }
      )
    );
    addNameBond(g, at, atoms[attachment - 1], 1);
    for (const { loc, prefix } of prefixes) addPrefix(g, atoms[loc - 1], prefix, parseName);
  },
  // P-68.3.1.2.1, P-68.3.1.3.1: two nitrogen atoms, the free valence on the first.
  hydrazinyl: (g, at, { unit, bond, prefixes, stereo = [] }, parseName) => {
    const first = addNameAtom(g, 'N'),
      second = addNameAtom(g, 'N');
    addNameBond(g, at, first, bond);
    addNameBond(g, first, second, unit === 'diazen' ? 2 : 1);
    recordPositions(g, loc => (loc === 1 ? first : second));
    addPrefixStereodescriptors(
      g,
      stereo.map(({ kind }) =>
        unit === 'diazen' ? { kind, bond: [first, second] } : { kind, doubleFrom: second }
      )
    );
    for (const { loc, prefix } of prefixes) addPrefix(g, loc === 1 ? first : second, prefix, parseName);
  },
  cationyl: (g, at, prefix, parseName) =>
    addFragment(g, at, requireFragment(parseCationylFragment(prefix.text, parseName), prefix))
});
/* Adds the atoms of a group given as [element, attached to, bond order, charge] entries (see
   IUPAC_SUFFIX_STRUCTURES) at atom `at`; returns the new atoms. */
function addSuffixGroup(g, at, structure) {
  const added = [];
  for (const [element, attachedTo, order, charge = 0] of structure) {
    const atom = addNameAtom(g, element);
    g.atoms[atom].q = charge;
    addNameBond(g, attachedTo < 0 ? at : added[attachedTo], atom, order);
    added.push(atom);
  }
  return added;
}
/* The OH oxygen atoms (or -SH, -SeH, -TeH) of the acid groups of a structure read from a name: the atoms
   that an acyl halide, an ester or an anhydride puts its group in place of. Those of its suffix, when
   another acid group is a prefix (ácido 3-carboxipropanossulfônico). */
export function acidHydroxyls(graph) {
  const adj = graph.atoms.map(() => []);
  for (const bond of graph.bonds) {
    adj[bond.a].push({ i: bond.b, o: bond.o });
    adj[bond.b].push({ i: bond.a, o: bond.o });
  }
  const isAcid = atom =>
      ['C', 'S', 'Se', 'Te'].includes(graph.atoms[atom].el) &&
      // N≡C-OH is cyanic acid (P-65.2.2).
      adj[atom].some(
        edge =>
          (['O', 'S', 'Se', 'Te', 'N'].includes(graph.atoms[edge.i].el) && edge.o === 2) ||
          (graph.atoms[edge.i].el === 'N' && edge.o === 3)
      ),
    found = graph.atoms.flatMap((atom, i) =>
      CHALCOGENS.includes(atom.el) &&
      !atom.q &&
      adj[i].length === 1 &&
      adj[i][0].o === 1 &&
      isAcid(adj[i][0].i)
        ? [i]
        : []
    ),
    own = new Set(suffixGroupsOf(graph).flatMap(group => group.atoms)),
    ofSuffix = found.filter(atom => own.has(atom));
  if (ofSuffix.length) return ofSuffix;
  // P-67.1: the acids of the elements other than carbon (oxoacids.js).
  const isOther = atom => !['C', 'O', 'S', 'Se', 'Te'].includes(graph.atoms[atom].el);
  return found.length
    ? found
    : graph.atoms.flatMap((atom, i) =>
        atom.el === 'O' && !atom.q && adj[i].length === 1 && adj[i][0].o === 1 && isOther(adj[i][0].i)
          ? [i]
          : []
      );
}
/* Gives an atom of a structure built from a name the bonding number its name implies (the chlorine
   atom of perchloric acid). */
export const setBondingNumber = (graph, atom, number) => bondingNumbersOf(graph).set(atom, number);
function makeNamedChain(n, cyclic, parent, prefixes, parseName, elements = null) {
  const g = { atoms: [], bonds: [] };
  for (let i = 0; i < n; i++) addNameAtom(g, elements?.[i] ?? 'C');
  if (parent.centerBonds) bondingNumbersOf(g).set(0, parent.centerBonds);
  for (let i = 0; i < n - 1; i++) addNameBond(g, i, i + 1);
  if (cyclic && n > 2) addNameBond(g, n - 1, 0);
  for (const loc of parent.doubles || []) {
    const a = loc - 1,
      b = loc % n;
    if (loc < 1 || loc > n - 1 + (cyclic ? 1 : 0))
      throw new NomenclatureError('Locante de ligação dupla fora da cadeia.');
    const bond = g.bonds.find(x => (x.a === a && x.b === b) || (x.a === b && x.b === a));
    if (!bond) throw new NomenclatureError('Locante de insaturação inválido.');
    bond.o = 2;
  }
  for (const loc of parent.triples || []) {
    const a = loc - 1,
      b = loc % n;
    if (loc < 1 || loc > n - 1 + (cyclic ? 1 : 0))
      throw new NomenclatureError('Locante de ligação tripla fora da cadeia.');
    const bond = g.bonds.find(x => (x.a === a && x.b === b) || (x.a === b && x.b === a));
    if (!bond) throw new NomenclatureError('Locante de insaturação inválido.');
    bond.o = 3;
  }
  attachNamedGroups(
    g,
    parent,
    prefixes,
    loc => (Number.isInteger(loc) && loc >= 1 && loc <= n ? loc - 1 : -1),
    parseName
  );
  return g;
}
/* Charges a skeletal atom; a hydron added or a hydride removed changes a bonding number written in the
   name (P-73.1, P-73.3: 5λ⁵-quinolizin-5-ílio has four bonds there). */
function ionize(g, at, form) {
  // P-73.1.1.2: methanium is CH5+, a hydron added to an atom without lone pairs, which is not the
  // cation that lost a hydride (methylium, CH3+). Not provided.
  if (form === IUPAC_SUFFIX_FORMS.ium && ['C', 'Si', 'Ge', 'Sn', 'Pb'].includes(g.atoms[at].el))
    throw new NomenclatureError(
      'O sufixo “io” num átomo sem par livre (metânio, CH₅⁺) ainda não é lido. Para o cátion que perdeu um hidreto, use “ílio”: metílio.'
    );
  g.atoms[at].q = form.charge;
  const numbers = BONDING_NUMBERS.get(g);
  if (numbers?.has(at)) numbers.set(at, numbers.get(at) + form.bondChange);
  // P-73.2.2.1: a heteroatom that has lost a hydride (2,5-dioxopirrolidin-1-ílio).
  else if (form.class === 'ylium' && g.atoms[at].el !== 'C')
    bondingNumbersOf(g).set(at, STANDARD_BONDING_NUMBERS[g.atoms[at].el] + form.bondChange);
}
/* The parent atom of a locant in a structure built from a name. */
const LOCATED_ATOMS = new WeakMap();
/* Bonds the prefixes and the suffix groups of a name to the parent atoms at their locants
   (`positionOf(locant)`: the atom, or −1 for a locant the parent does not have). */
function attachNamedGroups(g, parent, prefixes, positionOf, parseName) {
  LOCATED_ATOMS.set(g, positionOf);
  partAtomsOf(g).parent = g.atoms.map((_, i) => i);
  for (const p of prefixes) {
    const at = positionOf(p.loc);
    if (at < 0) throw new NomenclatureError('Locante de substituinte fora da cadeia: ' + p.loc + '.');
    addPrefix(g, at, p.prefix, parseName);
  }
  // P-73.5, P-74.1: the charged skeletal atoms cited before the suffix (-io-2-carboxilato).
  for (const { kind, locants } of parent.skeletalIons ?? [])
    for (const loc of locants) {
      const at = positionOf(loc);
      if (at < 0) throw new NomenclatureError('Locante de centro iônico fora do parente: ' + loc + '.');
      if (g.atoms[at].q) throw new NomenclatureError('Dois sufixos iônicos no mesmo átomo.');
      ionize(g, at, IUPAC_SUFFIX_FORMS[kind]);
    }
  const positions = parent.locants && parent.locants.length ? parent.locants : [1],
    structure = IUPAC_SUFFIX_STRUCTURES[parent.kind] || [];
  const groups = [];
  for (const loc of positions) {
    const at = positionOf(loc);
    if (at < 0) throw new NomenclatureError('Locante de grupo funcional fora da cadeia: ' + loc + '.');
    // P-73.1.1.2: -ium charges the skeletal atom itself.
    const form = IUPAC_SUFFIX_FORMS[parent.kind];
    if (form?.skeletal) {
      if (g.atoms[at].q) throw new NomenclatureError('Dois sufixos iônicos no mesmo átomo.');
      ionize(g, at, form);
      groups.push({ loc, atoms: [at] });
    } else groups.push({ loc, atoms: addSuffixGroup(g, at, structure) });
  }
  withSuffixGroups(g, groups);
  // A suffix that includes the chain-end carbon (-oico, -al, -nitrila) names that atom too.
  const chainEnd = IUPAC_SUFFIX_FORMS[parent.kind]?.form === 'chainEnd';
  if (parent.kind)
    partAtomsOf(g).suffix = groups.flatMap(({ loc, atoms }) =>
      chainEnd ? [positionOf(loc), ...atoms] : atoms
    );
}
export function validateNamedGraph(g) {
  try {
    validateGraph(g);
  } catch (error) {
    // validateGraph rejects a structure with plain errors: here they are refusals of the name.
    if (error.constructor !== Error) throw error;
    throw new NomenclatureError(error.message);
  }
  const sums = new Array(g.atoms.length).fill(0);
  for (const b of g.bonds) {
    sums[b.a] += b.o;
    sums[b.b] += b.o;
  }
  const numbers = BONDING_NUMBERS.get(g);
  for (let i = 0; i < g.atoms.length; i++) {
    const atom = g.atoms[i],
      charge = atom.q || 0;
    if (numbers?.has(i)) {
      const count = numbers.get(i) - sums[i];
      if (count < 0 || !Number.isInteger(count))
        throw new NomenclatureError('As ligações excedem o número de ligação λ do nome.');
      if (count === implicitH(atom.el, charge, sums[i])) delete atom.hx;
      else atom.hx = count;
      continue;
    }
    const hydrogens = implicitH(atom.el, charge, sums[i]);
    if (needsLambda(g, i, sums[i]))
      throw new NomenclatureError(
        'O nome exige um número de ligação fora do padrão (convenção λ), ainda não suportado.'
      );
    // A carbanion or carbocation has three bonds (P-72.2.2.1, P-73.2.2.1).
    if (
      // An anion has one bond more: alumanueto.
      !(
        (charge === 0 || (charge === -1 && METAL_BONDS[atom.el] === 3)) &&
        (METAL_BONDS[atom.el] ?? STANDARD_BONDING_NUMBERS[atom.el]) - charge === sums[i] + (atom.hx ?? 0)
      ) &&
      !ChargeModel.supportsFormalState(atom.el, charge, sums[i] + hydrogens)
    )
      throw new NomenclatureError(
        'Um átomo de ' +
          EL[atom.el].name +
          ' ficaria com um número de ligações que não pode ter. Confira os números e a quantidade de grupos.'
      );
  }
  return g;
}
// The bonds of a neutral atom of these elements never exceed the standard bonding number (P-14.1.2).
const MOST_BONDS = { B: 3, Si: 4, Ge: 4, Sn: 4, Pb: 4 };
/* P-14.1.3: whether an atom has a bonding number that only the λ-convention can name. The acids and
   the oxo, imino and thioxo groups of sulfur and phosphorus are not such a case; a double bond
   from the atom to a carbon atom, or to a chalcogen that has other bonds, is. */
function needsLambda({ atoms, bonds }, i, bondSum) {
  const { el, q } = atoms[i];
  if (q) return false;
  if (el in MOST_BONDS) return bondSum > MOST_BONDS[el];
  const standard = { S: 2, Se: 2, Te: 2, P: 3, As: 3 }[el];
  if (!standard || bondSum <= standard) return false;
  return bonds.some(bond => {
    if (bond.o < 2 || (bond.a !== i && bond.b !== i)) return false;
    const other = bond.a === i ? bond.b : bond.a,
      linked = bonds.filter(({ a, b }) => a === other || b === other).length > 1;
    return atoms[other].el === 'C' || (linked && ['S', 'Se', 'Te'].includes(atoms[other].el));
  });
}
/* The nitrogen atom of an oxide by its locant: that of the amine or imine suffix (N, N²), or that of a ring
   without a suffix (piridina 1-óxido); null when there is none. */
function oxideBearer(g, suffix, locant, cyclic) {
  if (typeof locant === 'number') {
    const atom = LOCATED_ATOMS.get(g)?.(locant) ?? -1;
    return suffix.kind || !cyclic || g.atoms[atom]?.el !== 'N' || g.atoms[atom].q ? null : atom;
  }
  const at = readNitrogenLocant(locant);
  if (!at || !['amine', 'imine'].includes(suffix.kind)) return null;
  // "N" names the only amine nitrogen; with several, a superscript is required.
  if (at.at === null) return unlocatedNitrogenTargets(g, suffix)[at.primes] ?? null;
  const group = suffixGroupsOf(g).filter(item => item.loc === at.at)[at.primes];
  return group?.atoms.find(atom => g.atoms[atom].el === 'N') ?? null;
}
/* P-62.5: the double bond of a λ⁵-nitrogen atom to a chalcogen, drawn as N⁺–O⁻. */
function separateOxideCharges(g, nitrogen) {
  const oxide = g.bonds
    .filter(bond => bond.o === 2 && [bond.a, bond.b].includes(nitrogen))
    .map(bond => ({ bond, end: bond.a === nitrogen ? bond.b : bond.a }))
    .find(({ end }) => CHALCOGENS.includes(g.atoms[end].el));
  if (!oxide) throw new NomenclatureError('Nitrogênio com cinco ligações sem óxido.');
  oxide.bond.o = 1;
  bondingNumbersOf(g).delete(nitrogen);
  g.atoms[nitrogen].q = 1;
  g.atoms[oxide.end].q = -1;
}
/* Adds the O⁻ of an oxide, or the S⁻ of a sulfide, on a nitrogen atom, which becomes N⁺. */
function addOxideAtom(g, nitrogen, element = 'O') {
  g.atoms[nitrogen].q = 1;
  const oxide = addNameAtom(g, element);
  g.atoms[oxide].q = -1;
  addNameBond(g, nitrogen, oxide);
  return oxide;
}
/* Completes a structure read from a name: validates it, attaches the prefixes located at a suffix
   nitrogen (amine, imine, amide, hydrazide; P-62.2.1.1.2, P-66.1.1.3.1) and applies the CIP
   stereodescriptors. A locant with a superscript (N1, N′3) names the nitrogen of the suffix group
   on that parent atom (the second group there when primed, P-62.2.4.1.2); N and N′ name the only
   suffix nitrogen, or the two nitrogens of a hydrazide. */
export function completeNamedStructure(g, suffix, stereo, n, cyclic, parseName) {
  g = validateNamedGraph(g);
  const nitrogenPrefixes = suffix.nitrogenPrefixes ?? [];
  if (nitrogenPrefixes.length) {
    const groups = suffixGroupsOf(g);
    const locatedTarget = ({ at, primes }) => {
      const atLocant = groups.filter(item => item.loc === at);
      // P-66.3.3.2, P-66.4.1.4.2: N and N′ with the locant of a hydrazide name its two nitrogen atoms (N¹, N′⁴), and N″
      // and N‴ those of a second one there; the suffix structure lists the proximal one first.
      const nitrogen = atLocant.flatMap(item => locatedNitrogens(g, suffix.kind, item.atoms))[primes];
      if (nitrogen === undefined)
        throw new NomenclatureError(
          'Locante de nitrogênio sem grupo correspondente: ' + writtenNitrogenLocant({ at, primes }) + '.'
        );
      return nitrogen;
    };
    const unlocated = unlocatedNitrogenTargets(g, suffix);
    for (const { loc, prefix } of nitrogenPrefixes) {
      const locant = readNitrogenLocant(loc);
      const target = locant.at === null ? unlocated[locant.primes] : locatedTarget(locant);
      if (target === undefined || target === null) return null;
      addPrefix(g, target, prefix, parseName);
    }
    g = validateNamedGraph(g);
  }
  if (!placeAcidAtom(g, suffix)) return null;
  // P-62.5: the oxides of amines, on the nitrogen atoms of their locants (N⁺–O⁻).
  if (suffix.oxides?.length) {
    const targets = suffix.oxides.map(locant => oxideBearer(g, suffix, locant, cyclic));
    if (targets.includes(null) || new Set(targets).size < targets.length) return null;
    partAtomsOf(g).oxide = targets.map(target => addOxideAtom(g, target, suffix.oxideElement));
    g = validateNamedGraph(g);
  }
  // Phosphinic acid is H2P(=O)OH: without prefixes, its bonds alone would be those of phosphorus(III).
  if (suffix.kind === 'phosphinicParent' && g.bonds.filter(bond => bond.a === 0 || bond.b === 0).length === 2)
    g.atoms[0].hx = 2;
  if (suffix.esterOrganyls?.length)
    g = attachEsterOrganyls(g, suffix.esterOrganyls, suffix.acidHydrogens ?? 0, parseName);
  else if (suffix.acidHydrogens) return null;
  return applyIUPACStereo(g, stereo, n, cyclic, takePrefixStereodescriptors(g));
}
/* P-65.1.5.1: the suffix of a thioic (selenoic, telluroic) acid is the same for the O-acid -CS-OH
   and the S-acid -CO-SH; the letter of the name (suffix.acidAtom, "any" for an acid that does not
   tell, read as the S-acid) puts each element in its place. False when the letter does not fit the
   suffix, or when an ester of such an acid has none. */
function placeAcidAtom(g, suffix) {
  // A description that was not read from a name has the atoms of its own kind.
  if (suffix.acidAtom === undefined) return true;
  const elements = [chalcogenOfKind(suffix.kind), acidAtomOfKind(suffix.kind)],
    letter = suffix.acidAtom;
  if (IUPAC_SUFFIX_FORMS[suffix.kind]?.pattern) return placeAcidAtomOfPattern(g, suffix.kind, letter);
  if (elements[0] === elements[1] || oxygenKind(IUPAC_SUFFIX_FORMS[suffix.kind].class) !== 'acid')
    return letter === null || letter === 'any';
  // -CS-SeH and -CSe-SH, both selenotioico, need the letter.
  const replacing = elements.filter(element => element !== 'O'),
    single = letter === 'any' && replacing.length === 1 ? replacing[0] : letter;
  if (!elements.includes(single)) return false;
  const double = elements.find(element => element !== single);
  for (const { atoms } of suffixGroupsOf(g)) {
    const chalcogens = atoms.filter(atom => g.atoms[atom].el !== 'C');
    for (const atom of chalcogens)
      g.atoms[atom].el = g.bonds.some(bond => bond.o === 2 && [bond.a, bond.b].includes(atom))
        ? double
        : single;
  }
  return true;
}
/* P-65.1.5.3, P-65.3.1.3: so it is in the analogues of the suffixes by functional replacement: the letters are those of
   the acid group, and the other chalcogen atoms are those of the double bonds (O-ácido etanossulfonotioico: -S(O)(S)-OH).
   The atoms of a group are in the order of the structure of its suffix. */
function placeAcidAtomOfPattern(g, kind, letter) {
  const { pattern, structure } = IUPAC_SUFFIX_FORMS[kind],
    told = patternWithLetters(pattern, letter);
  if (!told) return false;
  const elements = patternStructure(told, IUPAC_SUFFIX_FORMS[kind].form).map(([element]) => element);
  for (const { atoms } of suffixGroupsOf(g))
    // The carbon atom of a chain end is not among the atoms of its suffix.
    atoms.slice(-structure.length).forEach((atom, k) => (g.atoms[atom].el = elements[k]));
  return true;
}
/* P-65.6.3.2.1: the organyl groups of an ester replace the hydrogen atoms of its acid groups,
   each on the group at its locant, or in order when no locant is cited. Every hydroxy group of the
   anion carries one, except those cited as hydrogen in a partial ester (P-67.1.3.2:
   di-hidrogenofosfato de metila). */
function attachEsterOrganyls(g, organyls, acidHydrogens, parseName) {
  const isHydroxyl = atom => {
      const bonds = g.bonds.filter(bond => bond.a === atom || bond.b === atom);
      return CHALCOGENS.includes(g.atoms[atom].el) && bonds.length === 1 && bonds[0].o === 1;
    },
    free = suffixGroupsOf(g).flatMap(({ loc, atoms }) =>
      atoms.filter(isHydroxyl).map(oxygen => ({ loc, oxygen }))
    );
  if (free.length !== organyls.length + acidHydrogens)
    throw new NomenclatureError('Os grupos organila não correspondem aos grupos ácidos do ânion.');
  beginOrganyls(g);
  for (const { loc, prefix } of organyls) {
    const index = loc === null ? 0 : free.findIndex(hydroxyl => hydroxyl.loc === loc);
    if (index < 0) throw new NomenclatureError('Locante de grupo organila sem grupo ácido: ' + loc + '.');
    addPrefix(g, free[index].oxygen, prefix, parseName);
    free.splice(index, 1);
  }
  return validateNamedGraph(g);
}
/* The nitrogen atoms of a suffix group that take the locants N, N′, N′′…, in this order. */
function locatedNitrogens(g, kind, members) {
  const { nitrogens } = IUPAC_SUFFIX_FORMS[kind] ?? {};
  return nitrogens ? nitrogens.map(k => members[k]) : members.filter(atom => g.atoms[atom].el === 'N');
}
/* The nitrogen atoms of the suffix groups of a structure with their locants, [{loc: 'N', 'N′', 'N1'…, atom}],
   as completeNamedStructure reads them (`oneAtom`: the parent has one atom, and they no superscript). */
export function suffixNitrogenPositions(g, suffix, oneAtom) {
  const groups = suffixGroupsOf(g);
  if (groups.length < 2 || oneAtom)
    return unlocatedNitrogenTargets(g, suffix).flatMap((atom, k) =>
      g.atoms[atom] ? [{ loc: nitrogenLocant(null, k), atom }] : []
    );
  const nextAt = new Map(),
    positions = [];
  for (const { loc, atoms } of groups) {
    const own = locatedNitrogens(g, suffix.kind, atoms),
      first = nextAt.get(loc) ?? 0;
    own.forEach((atom, k) => positions.push({ loc: nitrogenLocant(loc, first + k), atom }));
    nextAt.set(loc, first + own.length);
  }
  return positions;
}
/* The nitrogens named by N, N′… without superscript, in this order. N is the one nitrogen of the
   suffix (amine, imine, amide) or the proximal nitrogen of a hydrazide, N′ its terminal one. */
function unlocatedNitrogenTargets(g, suffix) {
  const adj = g.atoms.map(() => []);
  for (const b of g.bonds) {
    adj[b.a].push({ i: b.b, o: b.o });
    adj[b.b].push({ i: b.a, o: b.o });
  }
  // Amines and imines, and their cations (aminium, iminium, P-73.1.2).
  const suffixClass = oxygenKind(IUPAC_SUFFIX_FORMS[suffix.kind]?.class);
  const amineParentLocants = suffixClass === 'amine' ? (suffix.locants.length ? suffix.locants : [1]) : [];
  const imineParentLocants = suffixClass === 'imine' ? (suffix.locants.length ? suffix.locants : [1]) : [];
  // The nitrogen atoms of the suffix groups, where the structure records them (a fused parent's
  // atoms are not in locant order).
  const groupNitrogens = suffixGroupsOf(g).flatMap(group => locatedNitrogens(g, suffix.kind, group.atoms));
  if (
    (IUPAC_SUFFIX_FORMS[suffix.kind]?.pattern || ['amide', 'urea', 'guanidine'].includes(suffixClass)) &&
    new Set(suffixGroupsOf(g).map(({ loc }) => loc)).size === 1
  )
    return groupNitrogens;
  const amineNs = amineParentLocants.length
    ? groupNitrogens.length
      ? groupNitrogens
      : g.atoms
          .map((a, i) =>
            a.el === 'N' && adj[i].some(e => e.o === 1 && amineParentLocants.includes(e.i + 1)) ? i : -1
          )
          .filter(i => i >= 0)
    : [];
  const imineNs = imineParentLocants.length
    ? groupNitrogens.length
      ? groupNitrogens
      : g.atoms
          .map((a, i) =>
            a.el === 'N' &&
            adj[i].some(e => e.o >= 1.75 && g.atoms[e.i].el === 'C' && imineParentLocants.includes(e.i + 1))
              ? i
              : -1
          )
          .filter(i => i >= 0)
    : [];
  // A nitrogen of the parent hydride (hidrazina-1-carboxamida) is not a suffix nitrogen.
  const amideNs = g.atoms
    .map((a, i) =>
      a.el === 'N' &&
      (!groupNitrogens.length || groupNitrogens.includes(i)) &&
      adj[i].some(
        e =>
          g.atoms[e.i].el === 'C' && adj[e.i].some(x => CHALCOGENS.includes(g.atoms[x.i].el) && x.o >= 1.75)
      )
        ? i
        : -1
    )
    .filter(i => i >= 0);
  const freeAmineNs = g.atoms
    .map((a, i) =>
      a.el === 'N' &&
      !amideNs.includes(i) &&
      adj[i].filter(e => g.atoms[e.i].el !== 'H').length === 1 &&
      adj[i].some(e => g.atoms[e.i].el === 'C' && e.o === 1)
        ? i
        : -1
    )
    .filter(i => i >= 0);
  const targets = amineNs.length
    ? amineNs
    : imineNs.length
      ? imineNs
      : amideNs.length
        ? amideNs
        : freeAmineNs;
  const hydrazidePairs = amideNs.flatMap(proximal =>
    adj[proximal]
      .filter(edge => edge.o === 1 && g.atoms[edge.i].el === 'N')
      .map(edge => ({ proximal, terminal: edge.i }))
  );
  if (hydrazidePairs.length === 1) return [hydrazidePairs[0].proximal, hydrazidePairs[0].terminal];
  // P-62.2.4.1.2: amino groups on the same atom are told apart by primes alone
  // (N,N′-dissililsilanodiamina).
  if (
    ['amine', 'imine'].includes(suffixClass) &&
    new Set(suffix.locants).size === 1 &&
    groupNitrogens.length > 1
  )
    return groupNitrogens;
  return [targets.length === 1 ? targets[0] : null, null];
}
/* Stereodescriptors read inside substituent prefixes (P-93.5), tied to the atoms built for them.
   They are applied with those of the parent once the whole structure exists, since CIP ranking
   depends on the whole molecule. */
const PREFIX_STEREODESCRIPTORS = new WeakMap();
function addPrefixStereodescriptors(g, items) {
  if (!items.length) return;
  if (!PREFIX_STEREODESCRIPTORS.has(g)) PREFIX_STEREODESCRIPTORS.set(g, []);
  PREFIX_STEREODESCRIPTORS.get(g).push(...items);
}
/* The descriptors of a ring system, at the atoms `atomAt(locant)` (P-93.5): R/S, and E/Z of the
   double bond of the ring between that locant and the next (P-93.5.1.4.1) or the second of a compound one, or of the one that leaves the ring
   there (P-93.5.1.4.2.1). */
function addRingStereodescriptors(g, stereo, atomAt) {
  if (stereo.some(({ loc, to = loc }) => !(atomAt(loc) >= 0 && atomAt(to) >= 0)))
    throw new NomenclatureError('Locante estereoquímico fora do sistema de anéis.');
  const inRing = pair => g.bonds.some(({ a, b, o }) => o === 2 && pair.includes(a) && pair.includes(b));
  addPrefixStereodescriptors(
    g,
    stereo.map(({ loc, to, kind }) => {
      const [atom, next] = [atomAt(loc), atomAt(to ?? loc + 1)];
      if ('RSrs'.includes(kind)) return { kind, center: atom };
      // P-93.5.2.3: a compound locant names both atoms.
      if (to !== undefined) return { kind, bond: [atom, next] };
      return inRing([atom, next]) ? { kind, bond: [atom, next] } : { kind, doubleFrom: atom };
    })
  );
}
export function takePrefixStereodescriptors(g) {
  const items = PREFIX_STEREODESCRIPTORS.get(g) || [];
  PREFIX_STEREODESCRIPTORS.delete(g);
  return items;
}
/* Applies the prefix stereodescriptors of a structure built without a parent locant set (an
   ester's organyl group, for instance). */
export function completePrefixStereodescriptors(g) {
  const items = takePrefixStereodescriptors(g);
  return items.length ? applyIUPACStereo(g, [], 0, false, items) : g;
}
/* The structure described by a substitutive name description (see describeSubstitutiveName):
   the inverse of renderSubstitutiveName. An aromatic parent is built in a Kekulé form. */
export function buildSubstitutiveStructure(description, parseName) {
  const g = buildParentStructure(description, parseName);
  if (g) {
    PARENT_POSITIONS.set(g, parentPositionOf(description.parent));
    DESCRIPTIONS.set(g, description);
  }
  return g;
}
/* The atoms of a structure built from a substitutive name that hold the positions of its parent
   hydride, by locant: those of a chain, monocycle or von Baeyer or spiro system are its first
   atoms in locant order; those of a fused system follow its template; those of a ring assembly,
   the positions of each component in turn. */
const PARENT_POSITIONS = new WeakMap();
const DESCRIPTIONS = new WeakMap();
/* The description a structure was built from by buildSubstitutiveStructure, with the atoms of each
   part of its name (PART_ATOMS): {description, atoms}; null for another structure. */
export function substitutiveOrigin(g) {
  const description = DESCRIPTIONS.get(g),
    atoms = PART_ATOMS.get(g);
  return description && atoms ? { description, atoms } : null;
}
function parentPositionOf(parent) {
  if (parent.fused) {
    const { locants } = fusedTemplateNamed(parent.fused.name);
    return loc => locants.indexOf(loc);
  }
  if (parent.assembly) {
    const component = assemblyComponentStructure(parent.assembly.unit);
    return component ? assemblyPositionOf(parent.assembly, component) : () => -1;
  }
  if (parent.phane) return phanePositionOf(parent.phane);
  const size = parent.system ? parent.system.size : parent.length;
  return loc => (Number.isInteger(loc) && loc >= 1 && loc <= size ? loc - 1 : -1);
}
/* The atom of the structure `g` (built by buildSubstitutiveStructure) at the locant `loc` of its
   parent hydride, or −1. */
export function parentAtomAt(g, loc) {
  return PARENT_POSITIONS.get(g)?.(loc) ?? -1;
}
function buildParentStructure({ parent, suffix, prefixes, stereo }, parseName) {
  if (parent.phane) return buildPhaneStructure({ parent, suffix, prefixes, stereo }, parseName);
  if (parent.assembly) return buildRingAssemblyStructure({ parent, suffix, prefixes, stereo }, parseName);
  if (parent.fused) return buildFusedStructure({ parent, suffix, prefixes, stereo }, parseName);
  if (parent.system) return buildRingSystemStructure({ parent, suffix, prefixes, stereo }, parseName);
  // A heteromonocycle carries its heteroatoms and the double bonds of its mancude form
  // (heteromonocycles.js, readHeteromonocycleHydrides).
  const { hetero } = parent;
  const chain = {
    // The atom of a mononuclear parent has the bonding number of its name, suffixes included
    // (P-68.3.2.3.1: fosfanona is HP=O); an acid of phosphorus is a parent of its own.
    centerBonds:
      parent.mononuclear && suffixForm(suffix.kind)?.form !== 'functionalParent'
        ? bondingNumberOf(parent.mononuclear)
        : null,
    kind: suffix.kind,
    ...ringMultipleBonds(parent),
    locants: suffix.locants,
    skeletalIons: suffix.skeletalIons
  };
  return completeNamedStructure(
    makeNamedChain(
      parent.length,
      parent.cyclic,
      chain,
      prefixes,
      parseName,
      parent.mononuclear
        ? [parent.mononuclear]
        : parent.heteroChain
          ? heteroChainNamed(parent.heteroChain).elements
          : hetero?.elements
    ),
    suffix,
    stereo,
    parent.length,
    parent.cyclic,
    parseName
  );
}
/* The bonds of a monocycle named by "desidro" (P-31.2.4), by bond locant. */
function dehydrogenatedBonds(dehydro, size) {
  const bonds = dehydroBondLocants(dehydro, size);
  if (!bonds) throw new NomenclatureError('Os locantes de desidro não formam pares de átomos ligados.');
  return bonds;
}
/* Makes triple the bonds that join the atoms of a ring assembly at the locants of its prefixes "desidro". */
function raiseDehydrogenated(g, members) {
  if (!members.length) return;
  const own = g.bonds.filter(({ a, b }) => members.includes(a) && members.includes(b)),
    pairs = perfectMatching(members, atom =>
      own.flatMap(({ a, b }) => (a === atom ? [b] : b === atom ? [a] : []))
    );
  if (!pairs) throw new NomenclatureError('Os locantes de desidro não formam pares de átomos ligados.');
  for (const [a, b] of pairs) own.find(bond => pairJoins(bond, a, b)).o = 3;
}
const pairJoins = ({ a, b }, x, y) => (a === x && b === y) || (a === y && b === x);
/* The double bonds of a Kekulé form of benzene and its triple ones (1,2-didesidrobenzeno), by bond locant. */
function benzeneBonds(dehydro) {
  const doubles = ringDoubleLocants(Array(6).fill('C'), dehydro);
  if (!doubles) throw new NomenclatureError('Os locantes de desidro não correspondem ao anel.');
  return { doubles, triples: dehydrogenatedBonds(dehydro, 6) };
}
/* The multiple bonds of the parent of a chain or monocycle, by bond locant: {doubles, triples}. */
function ringMultipleBonds({ hetero, aromatic, doubles, triples, dehydro = [], length }) {
  if (aromatic) return benzeneBonds(dehydro);
  return hetero
    ? { doubles: hetero.doubles, triples: dehydrogenatedBonds(dehydro, length) }
    : { doubles, triples };
}
/* P-25: a fused system, its atoms in the order of its template's positions, with the double
   bonds of the Kekulé form read with its hydrogenation (substitutive-grammar.js) and the multiple bonds of its
   endings; null when one is not in it. */
function buildFusedStructure({ parent, suffix, prefixes, stereo }, parseName) {
  const template = fusedTemplateNamed(parent.fused.name);
  const g = { atoms: [], bonds: [] },
    orderOf = templateBondOrders(template, parent.fused.doubles, parent);
  if (!orderOf) return null;
  for (const element of template.elements) addNameAtom(g, element);
  for (const [a, b] of template.bonds) addNameBond(g, a, b, orderOf(a, b));
  attachNamedGroups(
    g,
    { kind: suffix.kind, locants: suffix.locants, skeletalIons: suffix.skeletalIons },
    prefixes,
    loc => template.locants.indexOf(loc),
    parseName
  );
  // P-93.5: the descriptors of the parent, at the atoms of their locants ((4aR,8aS)).
  addRingStereodescriptors(g, stereo, loc => templatePosition(template, loc));
  return completeNamedStructure(g, suffix, [], template.size, true, parseName);
}
/* P-23, P-24: a von Baeyer or spiro system, its atoms in the order of its positions, with the
   multiple bonds of its ending: the locant of each is that of its first atom, or a compound
   locant, 1(8), when the second does not follow it (P-31.1.4.2.4). */
function buildRingSystemStructure({ parent, suffix, prefixes, stereo }, parseName) {
  const { system } = parent,
    order = new Map([...parent.doubles.map(loc => [loc, 2]), ...parent.triples.map(loc => [loc, 3])]),
    g = { atoms: [], bonds: [] };
  for (const element of system.elements) addNameAtom(g, element);
  for (const [a, b] of system.bonds) addNameBond(g, a, b, order.get(ringSystemBondLocant(a + 1, b + 1)) ?? 1);
  attachNamedGroups(
    g,
    { kind: suffix.kind, locants: suffix.locants, skeletalIons: suffix.skeletalIons },
    prefixes,
    loc => loc - 1,
    parseName
  );
  return completeNamedStructure(g, suffix, stereo, system.size, !system.acyclic, parseName);
}
/* P-28: the component of a ring assembly as a structure: {elements, bonds (pairs of positions),
   locants (by position), mancude}, or null. */
function assemblyComponentStructure(unit) {
  const ring = size => Array.from({ length: size }, (_, k) => [k, (k + 1) % size]),
    numbered = size => Array.from({ length: size }, (_, k) => k + 1);
  switch (unit.type) {
    case 'benzene':
      return { elements: Array(6).fill('C'), bonds: ring(6), locants: numbered(6), mancude: true };
    case 'monocycle':
      return {
        elements: Array(unit.size).fill('C'),
        bonds: ring(unit.size),
        locants: numbered(unit.size),
        mancude: false
      };
    case 'heteromonocycle':
      return {
        elements: unit.elements,
        bonds: ring(unit.elements.length),
        locants: numbered(unit.elements.length),
        mancude: unit.mancude
      };
    case 'fused': {
      const template = fusedTemplateNamed(unit.name);
      return (
        template && {
          elements: template.elements,
          bonds: template.bonds,
          locants: template.locants,
          mancude: true
        }
      );
    }
    case 'system': {
      const system = ringSystemNamed(unit.replacement, unit.stem);
      return (
        system && {
          elements: system.elements,
          bonds: system.bonds,
          locants: numbered(system.size),
          mancude: false
        }
      );
    }
    default:
      return null;
  }
}
/* The position in the structure of a locant of a ring assembly (its components one after the
   other, each in the order of its positions), or −1. */
function assemblyPositionOf({ count }, component) {
  const size = component.elements.length;
  return loc => {
    const place = assemblyUnitLocant(count, loc),
      at = place ? component.locants.findIndex(own => Math.abs(own - place.locant) < 1e-6) : -1;
    return at < 0 ? -1 : place.unit * size + at;
  };
}
/* Whether every locant of `locants` is a position of the ring assembly described by `assembly`. */
export function assemblyHasLocants(assembly, locants) {
  const component = assemblyComponentStructure(assembly.unit);
  if (!component) return false;
  const position = assemblyPositionOf(assembly, component);
  return [...locants, ...(assembly.replaced ?? []).map(([loc]) => loc)].every(loc => position(loc) >= 0);
}
/* P-28: a ring assembly, its components one after the other, joined at the junction locants. A
   mancude component takes the maximum number of noncumulative double bonds; its junction atoms
   that cannot take one (N of pyrrol-1-yl) and its indicated hydrogen are left without (P-28.2.3).
   The indicated hydrogen of each component must be the fewest saturated atoms it allows; its
   hydro prefixes and added hydrogen, and the atoms of `exo` (locants of suffixes double-bonded to
   the ring, -one), are left without a ring double bond too (P-31.2.3.3.5, P-14.7). */
function addAssemblyAtoms(g, assembly, exo = []) {
  const component = assemblyComponentStructure(assembly.unit);
  if (!component) throw new NomenclatureError('Componente do conjunto de anéis desconhecido.');
  const size = component.elements.length,
    offsetInGraph = g.atoms.length,
    local = assemblyPositionOf(assembly, component),
    position = loc => {
      const at = local(loc);
      return at < 0 ? -1 : offsetInGraph + at;
    },
    junctions = assembly.junctions.map(pair => pair.map(local));
  if (
    junctions.length !== assembly.count - 1 ||
    junctions.some(
      pair => pair.some(at => at < 0) || Math.floor(pair[0] / size) + 1 !== Math.floor(pair[1] / size)
    )
  )
    throw new NomenclatureError('Locantes de junção inválidos.');
  const indicated = assembly.indicated.map(local),
    dehydrogenated = (assembly.dehydro ?? []).map(local),
    hydrogenated = [...[...(assembly.hydro ?? []), ...(assembly.added ?? [])].map(local), ...dehydrogenated],
    exoAt = exo.map(local).filter(at => at >= 0);
  if ([...indicated, ...hydrogenated].some(at => at < 0))
    throw new NomenclatureError('Hidrogênio indicado fora do conjunto de anéis.');
  if (new Set([...indicated, ...hydrogenated]).size !== indicated.length + hydrogenated.length)
    throw new NomenclatureError('Hidrogênio repetido no conjunto de anéis.');
  // P-28.4: the heteroatoms named by "a" prefixes, on a hydrocarbon assembly.
  const replaced = new Map((assembly.replaced ?? []).map(([loc, element]) => [local(loc), element]));
  if (
    replaced.size &&
    (!['monocycle', 'system'].includes(assembly.unit.type) ||
      replaced.size !== assembly.replaced.length ||
      [...replaced.keys()].some(at => at < 0 || component.elements[at % size] !== 'C'))
  )
    throw new NomenclatureError('Prefixos de substituição inválidos no conjunto de anéis.');
  const ringComponent = assemblyComponent(component.elements, component.bonds);
  for (let place = 0; place < assembly.count; place++) {
    const offset = place * size,
      own = at => at >= offset && at < offset + size,
      junctionCounts = new Map();
    for (const at of junctions.flat().filter(own))
      junctionCounts.set(at - offset, (junctionCounts.get(at - offset) ?? 0) + (assembly.ylidene ? 2 : 1));
    const ownIndicated = indicated.filter(own).map(at => at - offset),
      saturated = [...new Set([...indicated, ...hydrogenated, ...exoAt])].filter(own).map(at => at - offset);
    let doubles = [];
    if (component.mancude) {
      const allowed = componentIndicatedPositions(ringComponent, ownIndicated, junctionCounts);
      doubles =
        allowed && allowed.length === ownIndicated.length
          ? componentDoubleBonds(ringComponent, saturated, junctionCounts)
          : null;
      if (!doubles)
        throw new NomenclatureError('O hidrogênio indicado não corresponde ao conjunto de anéis.');
    } else if (ownIndicated.length || hydrogenated.some(own))
      throw new NomenclatureError('Hidrogênio indicado num componente saturado.');
    const atomsOf = component.elements.map((el, k) => addNameAtom(g, replaced.get(offset + k) ?? el)),
      doubled = new Set(doubles.map(([a, b]) => Math.min(a, b) + ',' + Math.max(a, b)));
    for (const [a, b] of component.bonds)
      addNameBond(g, atomsOf[a], atomsOf[b], doubled.has(Math.min(a, b) + ',' + Math.max(a, b)) ? 2 : 1);
  }
  raiseDehydrogenated(
    g,
    dehydrogenated.map(at => offsetInGraph + at)
  );
  for (const [a, b] of junctions)
    addNameBond(g, offsetInGraph + a, offsetInGraph + b, assembly.ylidene ? 2 : 1);
  return {
    position,
    size: assembly.count * size,
    first: assemblyLocant(assembly.count, 0, component.locants[0])
  };
}
function buildRingAssemblyStructure({ parent, suffix, prefixes, stereo }, parseName) {
  const { assembly } = parent,
    g = { atoms: [], bonds: [] },
    // A suffix double-bonded to a ring atom (-one) takes it out of the ring double bonds.
    exo = suffixDoubleBonded(suffix.kind) ? suffix.locants : [],
    { position, size, first } = addAssemblyAtoms(g, assembly, exo);
  // [1,1′-bi(ciclo-hexan)]-1-eno: each multiple bond from its locant to the next position of the ring.
  for (const [list, order] of [
    [parent.doubles ?? [], 2],
    [parent.triples ?? [], 3]
  ])
    for (const loc of list) {
      const [at, next] = assemblyBondAtoms(assembly, loc, position),
        bond = g.bonds.find(({ a, b }) => (a === at && b === next) || (a === next && b === at));
      if (at < 0 || bond?.o !== 1) throw new NomenclatureError('Ligação múltipla fora do conjunto de anéis.');
      bond.o = order;
    }
  // Without a suffix, no group is attached (the first position stands for the suffix locant).
  attachNamedGroups(
    g,
    { kind: suffix.kind, locants: suffix.kind ? suffix.locants : [first], skeletalIons: suffix.skeletalIons },
    prefixes,
    position,
    parseName
  );
  addRingStereodescriptors(g, stereo, position);
  return completeNamedStructure(g, suffix, [], size, true, parseName);
}
/* P-26: the nodes of a phane as read: [{start, component, attachments}] by node (component null for an
   atom of the chain), with `bonds` between nodes; or null when they do not fit its skeleton. */
function phaneNodes({ skeleton, amplificants }) {
  const bonds = phaneSkeletonBonds(skeleton);
  if (!bonds) return null;
  const nodes = Array.from({ length: skeleton.size }, () => ({ component: null, attachments: null }));
  for (const { unit, nodes: at, attachments } of amplificants) {
    const component = assemblyComponentStructure(unit);
    if (!component) return null;
    for (const [k, node] of at.entries()) {
      if (!nodes[node - 1] || nodes[node - 1].component) return null;
      nodes[node - 1] = { component, attachments: attachments[k] };
    }
  }
  let start = 0;
  for (const node of nodes) {
    node.start = start;
    start += node.component?.elements.length ?? 1;
  }
  return Object.assign(nodes, { bonds, size: start });
}
/* The locants of the atoms at a node of a phane, one for an atom of its chain. */
export function phaneNodeLocants(phane, node) {
  const { component } = phaneNodes(phane)[node - 1];
  return (component?.locants ?? [0]).map(own => node * COMPOSITE_LOCANT_BASE + own);
}
/* The first and last atoms of the multiple bond of a ring assembly at `loc` (-1,1′-dieno, -1¹(2¹)-eno): of a monocycle,
   the one at its locant and the next in the ring. `atomAt` gives the atom at a locant. */
export function assemblyBondAtoms(assembly, loc, atomAt) {
  const [first, second] = componentBondPositions(loc);
  if (assembly.unit.type === 'system' || second !== first + 1) return [first, second].map(atomAt);
  const ring = assemblyComponentStructure(assembly.unit).elements.length,
    at = atomAt(loc);
  return [at, Math.floor(at / ring) * ring + ((at + 1) % ring)];
}
function phanePositionOf(phane) {
  const nodes = phaneNodes(phane);
  return written => {
    const loc = phaneReadLocant(written),
      place = nodes?.[Math.floor(loc / COMPOSITE_LOCANT_BASE) - 1],
      own = loc % COMPOSITE_LOCANT_BASE;
    if (!place) return -1;
    if (!place.component) return own === 0 ? place.start : -1;
    const at = place.component.locants.findIndex(other => Math.abs(other - own) < 1e-6);
    return at < 0 ? -1 : place.start + at;
  };
}
/* P-26: a phane, its nodes in order, each amplificant in the order of its positions. A mancude one takes
   the maximum number of noncumulative double bonds its attachments, indicated hydrogen, hydro prefixes,
   added hydrogen and double-bonded suffixes (`exo`) leave (P-31.2.3.3.4). */
function addPhaneAtoms(g, phane, { doubles = [], triples = [], exo = [] } = {}) {
  const nodes = phaneNodes(phane),
    invalid = text => new NomenclatureError(text);
  if (!nodes) throw invalid('Nós do fano inválidos.');
  const offset = g.atoms.length,
    local = phanePositionOf(phane),
    position = loc => {
      const at = local(loc);
      return at < 0 ? -1 : offset + at;
    },
    replaced = new Map(phane.replaced.map(([loc, element]) => [local(loc), element])),
    indicated = phane.indicated.map(local),
    hydrogenated = [...phane.hydro, ...phane.added].map(local),
    exoAt = exo.map(local);
  if ([...replaced.keys(), ...indicated, ...hydrogenated, ...exoAt].some(at => at < 0))
    throw invalid('Locante fora do fano.');
  if (
    replaced.size !== phane.replaced.length ||
    new Set([...indicated, ...hydrogenated]).size !== indicated.length + hydrogenated.length
  )
    throw invalid('Locante repetido no fano.');
  // P-26.3.2.2: each attachment locant belongs to the bond with the next of its neighbouring nodes.
  const neighbours = nodes.map((_, n) =>
      nodes.bonds.flatMap(([a, b]) => (a === n + 1 ? [b] : b === n + 1 ? [a] : [])).sort((a, b) => a - b)
    ),
    endAt = (n, other) => {
      const { component, attachments, start } = nodes[n - 1];
      if (!component) return start;
      if (attachments.length !== neighbours[n - 1].length) throw invalid('Locantes de ligação inválidos.');
      return local(n * COMPOSITE_LOCANT_BASE + attachments[neighbours[n - 1].indexOf(other)]);
    },
    junctions = nodes.bonds.map(([a, b]) => [endAt(a, b), endAt(b, a)]);
  if (junctions.flat().some(at => at < 0)) throw invalid('Locantes de ligação inválidos.');
  const doubleBonds = [],
    orders = new Map(),
    pairKey = (a, b) => Math.min(a, b) + ',' + Math.max(a, b),
    bondLocants = [...doubles.map(loc => [loc, 2]), ...triples.map(loc => [loc, 3])];
  for (const [loc, order] of bondLocants) {
    const [first, second] = phaneBondPositions(loc),
      from = local(first),
      // The bond of a simple locant leads to the next position, or to the first of the next node.
      to = second === null ? from + 1 : local(second);
    if (from < 0 || to < 0 || orders.has(pairKey(from, to)))
      throw invalid('Locante de insaturação inválido.');
    orders.set(pairKey(from, to), order);
    if (order === 2) doubleBonds.push([offset + from, offset + to]);
  }
  const bond = (a, b) => {
    const order = orders.get(pairKey(a, b)) ?? 1;
    orders.delete(pairKey(a, b));
    return order;
  };
  for (const { component, start } of nodes) {
    if (!component) {
      addNameAtom(g, replaced.get(start) ?? 'C');
      continue;
    }
    const size = component.elements.length,
      own = at => at >= start && at < start + size,
      junctionCounts = new Map();
    for (const at of junctions.flat().filter(own))
      junctionCounts.set(at - start, (junctionCounts.get(at - start) ?? 0) + 1);
    const atomsOf = component.elements.map((el, k) => {
      const element = replaced.get(start + k);
      if (element && (component.mancude || el !== 'C'))
        throw invalid('Prefixo de substituição inválido no fano.');
      return addNameAtom(g, element ?? el);
    });
    let doubled = null;
    if (component.mancude) {
      const ring = assemblyComponent(component.elements, component.bonds),
        ownIndicated = indicated.filter(own).map(at => at - start),
        allowed = componentIndicatedPositions(ring, ownIndicated, junctionCounts),
        saturated = [...new Set([...indicated, ...hydrogenated, ...exoAt])].filter(own).map(at => at - start),
        pairs =
          allowed?.length === ownIndicated.length && componentDoubleBonds(ring, saturated, junctionCounts);
      if (!pairs) throw invalid('O hidrogênio indicado não corresponde ao fano.');
      doubled = new Set(pairs.map(([a, b]) => Math.min(a, b) + ',' + Math.max(a, b)));
      // P-93.5.5.3: those left in a hydrogenated ring have descriptors ((1²Z)-1¹,1⁴,1⁵,1⁶-tetra-hidro…).
      if (hydrogenated.some(own))
        for (const pair of pairs) {
          const [low, high] = pair.slice().sort((a, b) => a - b);
          if (high === low + 1) doubleBonds.push([atomsOf[low], atomsOf[high]]);
        }
    } else if ([...indicated, ...hydrogenated].some(own))
      throw invalid('Hidrogênio indicado num componente saturado.');
    for (const [a, b] of component.bonds)
      addNameBond(
        g,
        atomsOf[a],
        atomsOf[b],
        doubled ? (doubled.has(Math.min(a, b) + ',' + Math.max(a, b)) ? 2 : 1) : bond(start + a, start + b)
      );
  }
  for (const [a, b] of junctions) {
    const mancude = [a, b].some(at =>
      nodes.some(
        ({ component, start }) => component?.mancude && at >= start && at < start + component.elements.length
      )
    );
    addNameBond(g, offset + a, offset + b, mancude ? 1 : bond(a, b));
  }
  if (orders.size) throw invalid('Locante de insaturação inválido.');
  return {
    position,
    doubleBonds,
    size: nodes.size,
    first: COMPOSITE_LOCANT_BASE + (nodes[0].component?.locants[0] ?? 0)
  };
}
/* P-93.5: the descriptors of a phane, E/Z of a double bond of its skeleton by the locant of its first
   atom, or by its compound locant (8(9¹)Z, P-31.1.6.1). */
function addPhaneStereodescriptors(g, stereo, { position, doubleBonds }) {
  for (const { loc, to } of stereo)
    if (to !== undefined && !doubleBonds.some(([a, b]) => a === position(loc) && b === position(to)))
      throw new NomenclatureError('Um descritor com locante composto não corresponde a uma ligação dupla.');
  const inside = new Map(doubleBonds.map(bond => [bond[0], bond])),
    ofSkeleton = ({ loc, kind }) => !'RSrs'.includes(kind) && inside.has(position(loc));
  addRingStereodescriptors(
    g,
    stereo.filter(item => !ofSkeleton(item)),
    position
  );
  addPrefixStereodescriptors(
    g,
    stereo.filter(ofSkeleton).map(({ loc, kind }) => ({ kind, bond: inside.get(position(loc)) }))
  );
}
function buildPhaneStructure({ parent, suffix, prefixes, stereo }, parseName) {
  const { phane, doubles, triples } = parent,
    g = { atoms: [], bonds: [] },
    exo = suffixDoubleBonded(suffix.kind) ? mancudeLocants(phane, suffix.locants) : [],
    { position, size, first, doubleBonds } = addPhaneAtoms(g, phane, { doubles, triples, exo });
  attachNamedGroups(
    g,
    { kind: suffix.kind, locants: suffix.kind ? suffix.locants : [first], skeletalIons: suffix.skeletalIons },
    prefixes,
    position,
    parseName
  );
  addPhaneStereodescriptors(g, stereo, { position, doubleBonds });
  return completeNamedStructure(g, suffix, [], size, true, parseName);
}
/* The locants on mancude amplificants, whose double-bonded suffixes take them out of the ring bonds. */
function mancudeLocants(phane, locants) {
  const nodes = phaneNodes(phane);
  return locants.filter(
    loc => nodes?.[Math.floor(phaneReadLocant(loc) / COMPOSITE_LOCANT_BASE) - 1]?.component?.mancude
  );
}
