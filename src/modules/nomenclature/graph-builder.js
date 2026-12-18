import { ChargeModel, implicitH } from '../chemistry.js';
import { MAX_BONDS, MAX_LAYOUT_ATOMS } from '../constants.js';
import { validateGraph } from '../graph.js';
import { mancudeDoubleLocants } from './heteromonocycles.js';
import { fusedDoubleBonds, fusedTemplateNamed } from './fused-rings.js';
import { ringSystemNamed } from './ring-system-hydrides.js';
import { NomenclatureError } from './errors.js';
import { applyIUPACStereo } from './cip.js';
import {
  IUPAC_CHALCOGENYL_LINKS,
  IUPAC_SIMPLE_PREFIX_STRUCTURES,
  IUPAC_SULFUR_ACYL_SUBSTITUENTS,
  parseAcylPrefixName,
  parseAcylaminoPrefixName,
  parseCationylFragment,
  parseAcyloxyPrefixName,
  requirePrefixTree
} from './prefixes.js';
import { HETERO_CHAIN_PARENTS, readNitrogenLocant, ringSystemBondLocant } from './lexicon.js';
import {
  assemblyLocant,
  assemblyUnitLocant,
  assemblyComponent,
  componentDoubleBonds,
  componentIndicatedPositions
} from './ring-assemblies.js';
import { IUPAC_SUFFIX_FORMS, IUPAC_SUFFIX_STRUCTURES, suffixDoubleBonded } from './suffixes.js';
export function addNameAtom(g, el) {
  if (g.atoms.length >= MAX_LAYOUT_ATOMS)
    throw new NomenclatureError('A estrutura está limitada a ' + MAX_LAYOUT_ATOMS + ' átomos.');
  const i = g.atoms.length;
  g.atoms.push({ el, q: 0, x: 0, y: 0 });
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
/* Builds the structure of a prefix tree (name-tree.js) and bonds it to atom `at`. */
export function addPrefix(g, at, prefix) {
  BUILD_PREFIX[prefix.kind](g, at, prefix);
}
/* The structure of a prefix read from a name, by its internal spelling. */
export function addNamedPrefix(g, at, name) {
  addPrefix(g, at, requirePrefixTree(name));
}
function addOwnPrefixes(g, atoms, prefixes) {
  for (const { loc, prefix } of prefixes) addPrefix(g, atoms[loc - 1], prefix);
}
/* An alkyl chain (P-29.2) bonded through its free valence, with bond order 1 (alkyl) or 2 (alkylidene). */
function addChain(
  g,
  at,
  { length, attachment, prefixes = [], doubles = [], triples = [], stereo = [] },
  order
) {
  const chain = Array.from({ length }, () => addNameAtom(g, 'C'));
  for (let i = 1; i < chain.length; i++)
    addNameBond(g, chain[i - 1], chain[i], doubles.includes(i) ? 2 : triples.includes(i) ? 3 : 1);
  addPrefixStereodescriptors(
    g,
    stereo.map(({ loc, kind }) =>
      ['E', 'Z'].includes(kind)
        ? { kind, bond: [chain[loc - 1], chain[loc]] }
        : { kind, center: chain[loc - 1] }
    )
  );
  addNameBond(g, at, chain[attachment - 1], order);
  addOwnPrefixes(g, chain, prefixes);
}
/* Copies a fragment graph whose free valence is on atom `attachment`. */
function addFragment(g, at, fragment) {
  const offset = g.atoms.length;
  for (const atom of fragment.graph.atoms) {
    const i = addNameAtom(g, atom.el);
    g.atoms[i].q = atom.q || 0;
    if (atom.stereo)
      g.atoms[i].stereo = {
        ...atom.stereo,
        refs: atom.stereo.refs.map(ref => (ref === null ? null : ref + offset))
      };
  }
  for (const bond of fragment.graph.bonds) g.bonds.push({ ...bond, a: bond.a + offset, b: bond.b + offset });
  addNameBond(g, at, fragment.nitrogen + offset);
}
function requireFragment(fragment, prefix) {
  if (!fragment) throw new NomenclatureError('O prefixo ' + prefix.text + ' ainda não é suportado.');
  return fragment;
}
const BUILD_PREFIX = Object.freeze({
  simple: (g, at, prefix) => addSuffixGroup(g, at, IUPAC_SIMPLE_PREFIX_STRUCTURES[prefix.name]),
  alkyl: (g, at, prefix) => addChain(g, at, prefix, 1),
  alkylidene: (g, at, prefix) => addChain(g, at, prefix, 2),
  // The ring groups bonded by their free valence, double for an "-ilideno" group (P-29.2).
  ring: (g, at, { size, aromatic, prefixes, stereo, bond = 1 }) => {
    const ring = Array.from({ length: size }, () => addNameAtom(g, 'C'));
    addNameBond(g, at, ring[0], bond);
    for (let i = 0; i < size; i++)
      addNameBond(g, ring[i], ring[(i + 1) % size], aromatic && i % 2 === 0 ? 2 : 1);
    addRingStereodescriptors(g, stereo, loc => ring[loc - 1]);
    addOwnPrefixes(g, ring, prefixes);
  },
  // P-29.3: a heteromonocycle with its heteroatoms and the double bonds of its mancude form.
  heteroRing: (g, at, { hetero, attachment, prefixes, stereo, bond = 1 }) => {
    const size = hetero.elements.length,
      doubles = hetero.mancude ? mancudeDoubleLocants(hetero.elements, hetero.indicated) : [];
    if (!doubles) throw new NomenclatureError('O hidrogênio indicado não corresponde ao anel.');
    // A double free valence on a mancude ring needs indicated hydrogen there (4H-piran-4-ilideno).
    if (bond === 2 && hetero.mancude && !hetero.indicated.includes(attachment))
      throw new NomenclatureError('A valência livre dupla exige hidrogênio indicado no átomo.');
    const ring = hetero.elements.map(el => addNameAtom(g, el));
    for (let k = 0; k < size; k++)
      addNameBond(g, ring[k], ring[(k + 1) % size], doubles.includes(k + 1) ? 2 : 1);
    addNameBond(g, at, ring[attachment - 1], bond);
    addRingStereodescriptors(g, stereo, loc => ring[loc - 1]);
    addOwnPrefixes(g, ring, prefixes);
  },
  // P-25: a fused system with the double bonds of one Kekulé form of its hydrogenation; a free
  // valence on a fusion atom, or a double one, leaves its atom without one.
  fusedRing: (g, at, { fused, attachment, prefixes, stereo, bond = 1 }) => {
    const template = fusedTemplateNamed(fused.name),
      position = loc => template.locants.indexOf(loc),
      exo = bond === 2 || template.neighbors[position(attachment)].length > 2 ? [attachment] : [],
      doubles = fusedDoubleBonds(template, [
        ...new Set([...fused.indicated, ...fused.hydro, ...fused.added, ...exo])
      ]);
    if (!doubles) throw new NomenclatureError('A hidrogenação do sistema fundido não é possível.');
    const atoms = template.elements.map(el => addNameAtom(g, el)),
      double = new Set(doubles.map(([a, b]) => Math.min(a, b) + ',' + Math.max(a, b)));
    for (const [a, b] of template.bonds)
      addNameBond(g, atoms[a], atoms[b], double.has(Math.min(a, b) + ',' + Math.max(a, b)) ? 2 : 1);
    addNameBond(g, at, atoms[position(attachment)], bond);
    addRingStereodescriptors(g, stereo, loc => atoms[position(loc)]);
    for (const { loc, prefix } of prefixes) addPrefix(g, atoms[position(loc)], prefix);
  },
  // P-23, P-24: a von Baeyer or spiro system with the multiple bonds of its ending.
  ringSystem: (g, at, { system, attachment, doubles, triples, prefixes, stereo, bond = 1 }) => {
    const skeleton = ringSystemNamed(system.replacement, system.stem);
    if (!skeleton) throw new NomenclatureError('O sistema de anéis não é reconhecido.');
    const order = new Map([...doubles.map(loc => [loc, 2]), ...triples.map(loc => [loc, 3])]),
      atoms = skeleton.elements.map(el => addNameAtom(g, el));
    for (const [a, b] of skeleton.bonds)
      addNameBond(g, atoms[a], atoms[b], order.get(ringSystemBondLocant(a + 1, b + 1)) ?? 1);
    addNameBond(g, at, atoms[attachment - 1], bond);
    addRingStereodescriptors(g, stereo, loc => atoms[loc - 1]);
    for (const { loc, prefix } of prefixes) addPrefix(g, atoms[loc - 1], prefix);
  },
  // P-28, P-29.3: a ring assembly bonded by its free valence, with its own prefixes.
  ringAssembly: (g, at, { assembly, attachment, prefixes, stereo }) => {
    const { position } = addAssemblyAtoms(g, assembly),
      atom = position(attachment);
    if (atom < 0 || prefixes.some(entry => position(entry.loc) < 0))
      throw new NomenclatureError('Locante fora do conjunto de anéis.');
    addNameBond(g, at, atom);
    addRingStereodescriptors(g, stereo, position);
    for (const { loc, prefix } of prefixes) addPrefix(g, position(loc), prefix);
  },
  chalcogenyl: (g, at, { group, ending }) => {
    const link = IUPAC_CHALCOGENYL_LINKS[ending];
    addPrefix(g, addSuffixGroup(g, at, link.atoms)[link.groupAt], group);
  },
  mononuclearyl: (g, at, { element, substituents }) => {
    const center = addNameAtom(g, element);
    addNameBond(g, at, center);
    for (const substituent of substituents) addPrefix(g, center, substituent);
  },
  amino: (g, at, { substituents }) => {
    const nitrogen = addNameAtom(g, 'N');
    addNameBond(g, at, nitrogen);
    for (const substituent of substituents) addPrefix(g, nitrogen, substituent);
  },
  acyl: (g, at, prefix) => {
    // P-65.3.2.3: alkanesulfinyl and alkanesulfonyl groups.
    const sulfurAcyl = IUPAC_SULFUR_ACYL_SUBSTITUENTS[prefix.name];
    if (sulfurAcyl) {
      const oxo = Array.from({ length: sulfurAcyl.oxoCount }, () => ['O', 0, 2]),
        [sulfur] = addSuffixGroup(g, at, [['S', -1, 1], ...oxo]);
      addChain(g, sulfur, sulfurAcyl, 1);
      return;
    }
    addFragment(g, at, requireFragment(parseAcylPrefixName(prefix.name), prefix));
  },
  oxycarbonyl: (g, at, { oxy }) => {
    const [carbon] = addSuffixGroup(g, at, [
      ['C', -1, 1],
      ['O', 0, 2]
    ]);
    addPrefix(g, carbon, oxy);
  },
  carbamoyl: (g, at, { substituents }) => {
    const [, , nitrogen] = addSuffixGroup(g, at, [
      ['C', -1, 1],
      ['O', 0, 2],
      ['N', 0, 1]
    ]);
    for (const substituent of substituents) addPrefix(g, nitrogen, substituent);
  },
  acyloxy: (g, at, prefix) =>
    addFragment(g, at, requireFragment(parseAcyloxyPrefixName(prefix.text), prefix)),
  acylamino: (g, at, prefix) =>
    addFragment(g, at, requireFragment(parseAcylaminoPrefixName(prefix.name), prefix)),
  // P-68.3.1.2.1, P-68.3.1.3.1: two nitrogen atoms, the free valence on the first.
  hydrazinyl: (g, at, { unit, bond, prefixes }) => {
    const first = addNameAtom(g, 'N'),
      second = addNameAtom(g, 'N');
    addNameBond(g, at, first, bond);
    addNameBond(g, first, second, unit === 'diazen' ? 2 : 1);
    for (const { loc, prefix } of prefixes) addPrefix(g, loc === 1 ? first : second, prefix);
  },
  cationyl: (g, at, prefix) => addFragment(g, at, requireFragment(parseCationylFragment(prefix.text), prefix))
});
/* Adds the atoms of a suffix group (IUPAC_SUFFIX_STRUCTURES) at parent atom `at`. */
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
/* The suffix groups of a structure built from a name, [{loc, atoms}] in the order of their
   locants: the nitrogen prefixes with a superscript locant (N1, N′3) are attached through them. */
const SUFFIX_GROUPS = new WeakMap();
export function makeNamedChain(n, cyclic, parent, prefixes, elements = null) {
  const g = { atoms: [], bonds: [] };
  for (let i = 0; i < n; i++) addNameAtom(g, elements?.[i] ?? 'C');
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
  attachNamedGroups(g, parent, prefixes, loc =>
    Number.isInteger(loc) && loc >= 1 && loc <= n ? loc - 1 : -1
  );
  return g;
}
/* Bonds the prefixes and the suffix groups of a name to the parent atoms at their locants
   (`positionOf(locant)`: the atom, or −1 for a locant the parent does not have). */
function attachNamedGroups(g, parent, prefixes, positionOf) {
  for (const p of prefixes) {
    const at = positionOf(p.loc);
    if (at < 0) throw new NomenclatureError('Locante de substituinte fora da cadeia: ' + p.loc + '.');
    addPrefix(g, at, p.prefix);
  }
  // P-74.1.1, P-74.1.2: the cationic skeletal atoms of a zwitterion (-io before the suffix).
  for (const loc of parent.cations ?? []) {
    const at = positionOf(loc);
    if (at < 0) throw new NomenclatureError('Locante de centro catiônico fora do parente: ' + loc + '.');
    if (g.atoms[at].q) throw new NomenclatureError('Dois sufixos iônicos no mesmo átomo.');
    g.atoms[at].q = 1;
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
      g.atoms[at].q = form.charge;
      groups.push({ loc, atoms: [at] });
    } else groups.push({ loc, atoms: addSuffixGroup(g, at, structure) });
  }
  SUFFIX_GROUPS.set(g, groups);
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
  for (let i = 0; i < g.atoms.length; i++) {
    const atom = g.atoms[i],
      charge = atom.q || 0,
      hydrogens = implicitH(atom.el, charge, sums[i]);
    // A carbanion or carbocation has three bonds (P-72.2.2.1, P-73.2.2.1).
    if (!ChargeModel.supportsFormalState(atom.el, charge, sums[i] + hydrogens))
      throw new NomenclatureError(
        'A estrutura produzida pelo nome tem valência inválida no átomo ' + (i + 1) + '.'
      );
  }
  return g;
}
/* Completes a structure read from a name: validates it, attaches the prefixes located at a suffix
   nitrogen (amine, imine, amide, hydrazide; P-62.2.1.1.2, P-66.1.1.3.1) and applies the CIP
   stereodescriptors. A locant with a superscript (N1, N′3) names the nitrogen of the suffix group
   on that parent atom (the second group there when primed, P-62.2.4.1.2); N and N′ name the only
   suffix nitrogen, or the two nitrogens of a hydrazide. */
export function completeNamedStructure(g, suffix, stereo, n, cyclic) {
  g = validateNamedGraph(g);
  const nitrogenPrefixes = suffix.nitrogenPrefixes ?? [];
  if (nitrogenPrefixes.length) {
    const groups = SUFFIX_GROUPS.get(g) ?? [];
    const locatedTarget = ({ at, primes }) => {
      const atLocant = groups.filter(item => item.loc === at);
      // P-66.3.3.2: N and N′ with the locant of a hydrazide name its two nitrogen atoms (N¹, N′⁴);
      // the suffix structure lists the proximal one first.
      const nitrogen = IUPAC_SUFFIX_KINDS_WITH_N_PAIR.has(suffix.kind)
        ? atLocant.length === 1
          ? atLocant[0].atoms.filter(atom => g.atoms[atom].el === 'N')[primes]
          : undefined
        : atLocant[primes]?.atoms.find(atom => g.atoms[atom].el === 'N');
      if (nitrogen === undefined)
        throw new NomenclatureError('Locante de nitrogênio sem grupo correspondente: N' + at + '.');
      return nitrogen;
    };
    const unlocated = unlocatedNitrogenTargets(g, suffix);
    for (const { loc, prefix } of nitrogenPrefixes) {
      const locant = readNitrogenLocant(loc);
      const target = locant.at === null ? unlocated[locant.primes] : locatedTarget(locant);
      if (target === undefined || target === null) return null;
      addPrefix(g, target, prefix);
    }
    g = validateNamedGraph(g);
  }
  // P-62.5: the oxide of an amine oxide, on the amine nitrogen of its locant (N⁺–O⁻).
  if (suffix.oxide) {
    const locant = readNitrogenLocant(suffix.oxide);
    if (!locant || suffix.kind !== 'amine') return null;
    const groups = SUFFIX_GROUPS.get(g) ?? [],
      groupsAt = groups.filter(item => item.loc === locant.at),
      target =
        locant.at === null
          ? unlocatedNitrogenTargets(g, suffix)[locant.primes]
          : groupsAt[locant.primes]?.atoms.find(atom => g.atoms[atom].el === 'N');
    // "N" names the only amine nitrogen; with several, a superscript is required.
    if (target === undefined || target === null) return null;
    g.atoms[target].q = 1;
    const oxygen = addNameAtom(g, 'O');
    g.atoms[oxygen].q = -1;
    addNameBond(g, target, oxygen, 1);
    g = validateNamedGraph(g);
  }
  if (suffix.esterOrganyls?.length) g = attachEsterOrganyls(g, suffix.esterOrganyls);
  return applyIUPACStereo(g, stereo, n, cyclic, takePrefixStereodescriptors(g));
}
/* P-65.6.3.2.1: the organyl groups of an ester replace the hydrogen atoms of its acid groups,
   each on the group at its locant, or in order when no locant is cited. Every acid group of the
   anion carries one. */
function attachEsterOrganyls(g, organyls) {
  const free = (SUFFIX_GROUPS.get(g) ?? []).slice(),
    hydroxyl = group =>
      group.atoms.find(
        atom =>
          g.atoms[atom].el === 'O' &&
          g.bonds.filter(bond => bond.a === atom || bond.b === atom).every(bond => bond.o === 1)
      );
  if (free.length !== organyls.length || free.some(group => hydroxyl(group) === undefined))
    throw new NomenclatureError('Os grupos organila não correspondem aos grupos ácidos do ânion.');
  for (const { loc, prefix } of organyls) {
    const index = loc === null ? 0 : free.findIndex(group => group.loc === loc);
    if (index < 0) throw new NomenclatureError('Locante de grupo organila sem grupo ácido: ' + loc + '.');
    addPrefix(g, hydroxyl(free[index]), prefix);
    free.splice(index, 1);
  }
  return validateNamedGraph(g);
}
/* Suffixes whose group holds two substitutable nitrogens, told apart as N and N′ (hydrazides). */
const IUPAC_SUFFIX_KINDS_WITH_N_PAIR = new Set(['hydrazide', 'carbohydrazide']);
/* The nitrogens named by N and N′ without superscript: [N, N′]. N is the one nitrogen of the
   suffix (amine, imine, amide) or the proximal nitrogen of a hydrazide, N′ its terminal one. */
function unlocatedNitrogenTargets(g, suffix) {
  const adj = g.atoms.map(() => []);
  for (const b of g.bonds) {
    adj[b.a].push({ i: b.b, o: b.o });
    adj[b.b].push({ i: b.a, o: b.o });
  }
  // Amines and imines, and their cations (aminium, iminium, P-73.1.2).
  const suffixClass = IUPAC_SUFFIX_FORMS[suffix.kind]?.class;
  const amineParentLocants = suffixClass === 'amine' ? (suffix.locants.length ? suffix.locants : [1]) : [];
  const imineParentLocants = suffixClass === 'imine' ? (suffix.locants.length ? suffix.locants : [1]) : [];
  // The nitrogen atoms of the suffix groups, where the structure records them (a fused parent's
  // atoms are not in locant order).
  const groupNitrogens = (SUFFIX_GROUPS.get(g) ?? []).flatMap(group =>
    group.atoms.filter(atom => g.atoms[atom].el === 'N')
  );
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
    ? g.atoms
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
      adj[i].some(e => g.atoms[e.i].el === 'C' && adj[e.i].some(x => g.atoms[x.i].el === 'O' && x.o >= 1.75))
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
/* The R/S descriptors of a ring prefix, at the atoms `atomAt(locant)` (P-93.5). Ring double bonds
   take no E/Z in the ring prefixes provided (P-93.5.1.4.1). */
function addRingStereodescriptors(g, stereo, atomAt) {
  if (stereo.some(({ kind }) => !'RSrs'.includes(kind)))
    throw new NomenclatureError('Descritores E/Z num sistema de anéis ainda não são suportados.');
  if (stereo.some(({ loc }) => !(atomAt(loc) >= 0)))
    throw new NomenclatureError('Locante estereoquímico fora do sistema de anéis.');
  addPrefixStereodescriptors(
    g,
    stereo.map(({ loc, kind }) => ({ kind, center: atomAt(loc) }))
  );
}
function takePrefixStereodescriptors(g) {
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
export function buildSubstitutiveStructure(description) {
  const g = buildParentStructure(description);
  if (g) PARENT_POSITIONS.set(g, parentPositionOf(description.parent));
  return g;
}
/* The atoms of a structure built from a substitutive name that hold the positions of its parent
   hydride, by locant: those of a chain, monocycle or von Baeyer or spiro system are its first
   atoms in locant order; those of a fused system follow its template; those of a ring assembly,
   the positions of each component in turn. */
const PARENT_POSITIONS = new WeakMap();
function parentPositionOf(parent) {
  if (parent.fused) {
    const { locants } = fusedTemplateNamed(parent.fused.name);
    return loc => locants.indexOf(loc);
  }
  if (parent.assembly) {
    const component = assemblyComponentStructure(parent.assembly.unit);
    return component ? assemblyPositionOf(parent.assembly, component) : () => -1;
  }
  const size = parent.system ? parent.system.size : parent.length;
  return loc => (Number.isInteger(loc) && loc >= 1 && loc <= size ? loc - 1 : -1);
}
/* The atom of the structure `g` (built by buildSubstitutiveStructure) at the locant `loc` of its
   parent hydride, or −1. */
export function parentAtomAt(g, loc) {
  return PARENT_POSITIONS.get(g)?.(loc) ?? -1;
}
function buildParentStructure({ parent, suffix, prefixes, stereo }) {
  if (parent.assembly) return buildRingAssemblyStructure({ parent, suffix, prefixes, stereo });
  if (parent.fused) return buildFusedStructure({ parent, suffix, prefixes, stereo });
  if (parent.system) return buildRingSystemStructure({ parent, suffix, prefixes, stereo });
  // A heteromonocycle carries its heteroatoms and the double bonds of its mancude form
  // (heteromonocycles.js, readHeteromonocycleHydrides).
  const { hetero } = parent;
  const chain = {
    kind: suffix.kind,
    doubles: hetero ? hetero.doubles : parent.aromatic ? [1, 3, 5] : parent.doubles,
    triples: parent.triples,
    locants: suffix.locants,
    cations: suffix.cations
  };
  return completeNamedStructure(
    makeNamedChain(
      parent.length,
      parent.cyclic,
      chain,
      prefixes,
      parent.mononuclear
        ? [parent.mononuclear]
        : parent.heteroChain
          ? HETERO_CHAIN_PARENTS[parent.heteroChain].elements
          : hetero?.elements
    ),
    suffix,
    stereo,
    parent.length,
    parent.cyclic
  );
}
/* P-25: a fused system, its atoms in the order of its template's positions, with the double
   bonds of the Kekulé form read with its hydrogenation (substitutive-grammar.js). */
function buildFusedStructure({ parent, suffix, prefixes, stereo }) {
  const template = fusedTemplateNamed(parent.fused.name);
  const g = { atoms: [], bonds: [] },
    doubles = new Set(parent.fused.doubles.map(([a, b]) => Math.min(a, b) + ',' + Math.max(a, b)));
  for (const element of template.elements) addNameAtom(g, element);
  for (const [a, b] of template.bonds)
    addNameBond(g, a, b, doubles.has(Math.min(a, b) + ',' + Math.max(a, b)) ? 2 : 1);
  attachNamedGroups(
    g,
    { kind: suffix.kind, locants: suffix.locants, cations: suffix.cations },
    prefixes,
    loc => template.locants.indexOf(loc)
  );
  // P-93.5: the descriptors of the parent, at the atoms of their locants ((4aR,8aS)).
  addRingStereodescriptors(g, stereo, loc => template.locants.indexOf(loc));
  return completeNamedStructure(g, suffix, [], template.size, true);
}
/* P-23, P-24: a von Baeyer or spiro system, its atoms in the order of its positions, with the
   multiple bonds of its ending: the locant of each is that of its first atom, or a compound
   locant, 1(8), when the second does not follow it (P-31.1.4.2.4). */
function buildRingSystemStructure({ parent, suffix, prefixes, stereo }) {
  const { system } = parent,
    order = new Map([...parent.doubles.map(loc => [loc, 2]), ...parent.triples.map(loc => [loc, 3])]),
    g = { atoms: [], bonds: [] };
  for (const element of system.elements) addNameAtom(g, element);
  for (const [a, b] of system.bonds) addNameBond(g, a, b, order.get(ringSystemBondLocant(a + 1, b + 1)) ?? 1);
  attachNamedGroups(
    g,
    { kind: suffix.kind, locants: suffix.locants, cations: suffix.cations },
    prefixes,
    loc => loc - 1
  );
  return completeNamedStructure(g, suffix, stereo, system.size, true);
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
    hydrogenated = [...(assembly.hydro ?? []), ...(assembly.added ?? [])].map(local),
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
      junctionCounts.set(at - offset, (junctionCounts.get(at - offset) ?? 0) + 1);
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
  for (const [a, b] of junctions) addNameBond(g, offsetInGraph + a, offsetInGraph + b);
  return {
    position,
    size: assembly.count * size,
    first: assemblyLocant(assembly.count, 0, component.locants[0])
  };
}
function buildRingAssemblyStructure({ parent, suffix, prefixes, stereo }) {
  const { assembly } = parent,
    g = { atoms: [], bonds: [] },
    // A suffix double-bonded to a ring atom (-one) takes it out of the ring double bonds.
    exo = suffixDoubleBonded(suffix.kind) ? suffix.locants : [],
    { position, size, first } = addAssemblyAtoms(g, assembly, exo);
  // Without a suffix, no group is attached (the first position stands for the suffix locant).
  attachNamedGroups(
    g,
    { kind: suffix.kind, locants: suffix.kind ? suffix.locants : [first], cations: suffix.cations },
    prefixes,
    position
  );
  addRingStereodescriptors(g, stereo, position);
  return completeNamedStructure(g, suffix, [], size, true);
}
