import { nameMultipliedCarbamicAcid } from './carbamic-units.js';
import { rethrowUnlessRefusal } from './errors.js';
import { extractAcidFragment, extractSubstructure } from './functional-class.js';
import {
  cipDoubleDescriptor,
  cipGraphContext,
  cipTetraDescriptor,
  hasEquivalentTetrahedralLigands
} from './cip.js';
import {
  IUPAC_COMPLEX_MULTIPLIERS,
  IUPAC_MULTIPLIERS,
  anionName,
  citeLocant,
  hydrogenPrefix,
  organylGroupName,
  organylWord
} from './lexicon.js';
import { readPolyvalentGroup, nameMultiplicative, namePolyvalentGroup } from './multiplicative.js';
import { placesOf } from './locants.js';
import { citeOrganylGroup, comparePrefixes, enclose, groupPrefixLocants } from './name-tree.js';
import { fullOxoacidEsters, oxoacidEsters } from './oxoacid-centers.js';
import { oxoacidAnion } from './oxoacid-names.js';
import { readOxoacidName } from './oxoacid-reader.js';
import { createMoleculeView } from './molecule-view.js';
import { collectSubstituentAtoms } from './perception.js';
import { perceiveRings } from './ring-perception.js';
import { describeGroup } from './substituents.js';
import {
  analyzeCharacteristicGroups,
  describeFragment,
  describeSubstitutiveStructure
} from './substitutive.js';
import { namedGraphsEquivalent } from './verification.js';
/* The principal esters of a structure: [{carbonyl, oxygen, root}]; those of carbamic acids too when
   every one is esterified on oxygen (P-65.2.1.2). */
function principalEsters(view) {
  const oxoacids = oxoacidEsters(view);
  if (oxoacids.length) return oxoacids;
  const { principal, groups } = analyzeCharacteristicGroups(view) ?? {};
  if (principal?.kind !== 'carbonicEster') return principal?.esters ?? [];
  const links = groups.carbonicAcids.map(({ center, hydroxyls: [first, second], amino }) =>
    amino && !second && first.key === 'O' && first.root !== null
      ? { carbonyl: center, oxygen: first.atoms[0], root: first.root }
      : null
  );
  return links.every(Boolean) ? links : [];
}
/* P-65.6.3.3.3.1: the esters of one polyhydroxy compound with identical acids are named by
   citing the polyvalent organyl group after the multiplied anion name: diacetato de
   etano-1,2-di-ila, bis(cloroacetato) de propano-1,3-di-ila, triacetato de propano-1,2,3-tri-ila.
   Applies when each acid carries one ester group and the organyl group has a name as a
   polyvalent group, simple or composite with identical arms (P-65.6.3.3.3.1:
   1,2-phenylenedi(propane-3,1-diyl) diacetate; diacetato de oxidi(etano-2,1-di-ila)); otherwise
   (P-65.6.3.3.4.2) the ester is named with acyloxy prefixes (acetato de
   2-[2-(acetiloxi)etil]fenila), by substitutive nomenclature. Different anions on one polyol
   (P-65.6.3.3.3.2) are cited in alphanumerical order, with locants when their places differ
   (acetato e formato de metileno, 1,2-diacetato e 3-propanoato de propano-1,2,3-tri-ila).
   Returns the name or null. */
export function namePolyolEster(view, namer) {
  const esters = principalEsters(view);
  if (esters.length < 2) return null;
  const whole = polyolEsterName(esters, view, namer);
  if (whole || esters.length < 3) return whole;
  // The groups on one ring system, when no organyl group bears them all: the others are prefixes of it (tetra-acetato de
  // 6-[(acetiloxi)metil]oxano-2,3,4,5-tetraila).
  const alcohol = collectSubstituentAtoms(
    esters[0].root,
    new Set(esters.map(({ oxygen }) => oxygen)),
    view.adj,
    view.atoms
  );
  if (!esters.every(({ root }) => alcohol.includes(root))) return null;
  const onRings = perceiveRings(new Set(view.heavy), view.adj)
      .systems.map(({ atoms }) => esters.filter(({ root }) => atoms.has(root)))
      .sort((a, b) => b.length - a.length),
    [chosen, next] = onRings;
  if (!chosen || chosen.length < 2 || next?.length === chosen.length) return null;
  return esters.length - chosen.length > chosen.length ? null : polyolEsterName(chosen, view, namer);
}
function polyolEsterName(esters, view, namer) {
  const { atoms, adj, input, idx: index, heavy } = view;
  const oxygens = new Set(esters.map(link => link.oxygen)),
    alcohol = collectSubstituentAtoms(esters[0].root, oxygens, adj, atoms);
  if (!esters.every(link => alcohol.includes(link.root))) return null;
  const acids = esters.map(link =>
    collectSubstituentAtoms(link.carbonyl, new Set([link.oxygen]), adj, atoms)
  );
  const covered = new Set([...alcohol, ...oxygens]);
  for (const side of acids)
    for (const atom of side) {
      if (covered.has(atom)) return null;
      covered.add(atom);
    }
  if (heavy.some(atom => !covered.has(atom))) return null;
  // P-65.6.3.3.5: bis(di-hidrogenofosfato) de etano-1,2-di-ila.
  const anions = esters.map(({ carbonyl, oxygen, hydrogens = 0, charged }, k) => {
    const fragment = extractAcidFragment(input, index, new Set(acids[k]), carbonyl, oxygen),
      anion = anionOf(charged ? withoutCharges(fragment) : fragment, namer);
    if (anion && hydrogens)
      return {
        name: hydrogenPrefix(hydrogens) + (anion.substituted ? enclose(anion.name) : anion.name),
        substituted: true
      };
    // P-16.3.6: bis(fosfato), since difosfato is another anion.
    return anion && charged ? { ...anion, substituted: true } : anion;
  });
  if (anions.some(anion => !anion)) return null;
  const organyl = namePolyvalentGroup(
    alcohol,
    esters.map(link => link.root),
    view,
    namer
  );
  if (!organyl) return null;
  // P-93.4.2.4: each anion cites its own descriptors (tri[(9Z)-octadec-9-enoato]), and the organyl group its own.
  const descriptors = organylDescriptors(
    alcohol,
    esters.map(link => link.root),
    view,
    namer
  );
  if (!descriptors || (descriptors[0] && organyl.composite)) return null;
  const word = organylWord(organyl.name),
    matches = name => {
      try {
        const g = namer.parseName(name);
        return Boolean(g) && namedGraphsEquivalent(input, g);
      } catch (error) {
        // A descriptor of an atom that these places of the anions leave without a configuration.
        rethrowUnlessRefusal(error);
        return false;
      }
    };
  if (anions.some(anion => anion.name !== anions[0].name))
    return mixedPolyolEster(anions, word, descriptors, matches, namer);
  const anion = multipliedAnion(anions[0], esters.length);
  if (!anion) return null;
  const names = descriptors.map(cited => anion + ' de ' + cited + word);
  return descriptors[0] ? (names.find(matches) ?? null) : names[0];
}
/* P-65.6.3.3.4.1: a polyhydroxy compound esterified by identical dibasic acids, each with a monovalent organyl
   group on its other acid group: dibutanodioato de dimetila e etano-1,2-di-ila, the monovalent groups first, in
   alphanumerical order. Returns the name, or null when it does not stand for this structure alone. */
export function nameBridgedEster(view, namer) {
  const { atoms, adj, input, idx, heavy } = view,
    esters = principalEsters(view),
    oxygens = new Set(esters.map(link => link.oxygen));
  if (esters.length < 4 || atoms.some(atom => atom.stereo) || view.edges.some(edge => edge.dir)) return null;
  const groups = [];
  for (const { root } of esters)
    if (!groups.some(({ side }) => side.includes(root))) {
      const side = collectSubstituentAtoms(root, oxygens, adj, atoms);
      groups.push({ side, roots: esters.filter(link => side.includes(link.root)).map(link => link.root) });
    }
  const [bridge, ...others] = groups.filter(({ roots }) => roots.length > 1);
  if (!bridge || others.length || esters.length !== 2 * bridge.roots.length) return null;
  const covered = new Set([...groups.flatMap(({ side }) => side), ...oxygens]),
    anions = [];
  for (const link of esters) {
    if (!bridge.side.includes(link.root)) continue;
    const side = collectSubstituentAtoms(link.carbonyl, oxygens, adj, atoms),
      own = esters.filter(({ carbonyl }) => side.includes(carbonyl));
    if (own.length !== 2 || side.some(atom => covered.has(atom))) return null;
    for (const atom of side) covered.add(atom);
    const acid = new Set([...side, ...own.map(({ oxygen }) => oxygen)]);
    anions.push(anionOf(extractSubstructure(input, idx, acid), namer, 2));
  }
  if (heavy.some(atom => !covered.has(atom))) return null;
  if (anions.some(anion => !anion || anion.name !== anions[0].name)) return null;
  const organyls = esters
      .filter(({ root }) => !bridge.side.includes(root))
      .map(({ root, oxygen }) => ({
        prefix: describeGroup(root, oxygen, new Set([oxygen]), adj, atoms, namer),
        loc: null
      })),
    polyvalent = namePolyvalentGroup(bridge.side, bridge.roots, view, namer),
    anion = multipliedAnion(anions[0], anions.length);
  if (!polyvalent || !anion || organyls.some(({ prefix }) => !prefix)) return null;
  const words = [...groupPrefixLocants(organyls)]
    .sort(([left], [right]) => comparePrefixes(left, right))
    .map(([prefix, locants]) => citeOrganylGroup(prefix, locants, false));
  if (!words.every(Boolean)) return null;
  const name = anion + ' de ' + joinedWords([...words, organylWord(polyvalent.name)]),
    graph = namer.parseName(name);
  return graph && namedGraphsEquivalent(input, graph) ? name : null;
}
/* The stereodescriptors of a polyvalent organyl group, as the texts to try before its name, "(2R)-": the
   numbering of a symmetrical group is not that of the name for certain, so its descriptors are given to its
   stereogenic units in every order when they are few, R before S and Z before E at the lowest locants first
   (P-31.1.4.3.4).
   [''] for a group without them; null when one has no descriptor here. */
function organylDescriptors(group, roots, view, namer) {
  const { atoms, cipGraph, edges } = view,
    inside = new Set(group),
    centers = group.filter(atom => atoms[atom].stereo);
  if (!centers.length && !edges.some(({ a, c, dir }) => dir && (inside.has(a) || inside.has(c)))) return [''];
  const locants =
    cipGraph &&
    describeFragment(group, roots, view, namer, { asSubstituent: true, containing: roots })?.parentLocants;
  if (!locants) return null;
  const context = cipGraphContext(cipGraph),
    tetrahedral = [],
    doubles = [];
  for (const atom of centers) {
    // One in a prefix of the group is cited there.
    if (!locants.has(atom)) continue;
    const kind = cipTetraDescriptor(context, atom);
    if (kind) tetrahedral.push({ loc: locants.get(atom), kind });
    else if (!hasEquivalentTetrahedralLigands(cipGraph, atom)) return null;
  }
  for (const bond of cipGraph.bonds) {
    if (bond.o !== 2 || !locants.has(bond.a) || !locants.has(bond.b)) continue;
    const kind = cipDoubleDescriptor(context, bond);
    if (kind) doubles.push({ loc: Math.min(locants.get(bond.a), locants.get(bond.b)), kind });
  }
  const orders = found => {
    if (found.length > MAX_ORDERED_CENTERS) return [found];
    const places = found.map(({ loc }) => loc).sort((a, b) => a - b);
    return kindOrders(
      found.map(({ kind }) => kind).sort((a, b) => KIND_ORDER.indexOf(a) - KIND_ORDER.indexOf(b))
    ).map(kinds => kinds.map((kind, k) => ({ loc: places[k], kind })));
  };
  return orders(tetrahedral).flatMap(first =>
    orders(doubles).map(second => {
      const cited = [...first, ...second].sort((a, b) => a.loc - b.loc);
      return cited.length ? '(' + cited.map(({ loc, kind }) => citeLocant(loc) + kind).join(',') + ')-' : '';
    })
  );
}
const MAX_ORDERED_CENTERS = 4,
  KIND_ORDER = ['R', 'r', 'S', 's', 'Z', 'E'];
/* The distinct orders of a list of descriptors, the given one first. */
function kindOrders(kinds) {
  if (!kinds.length) return [[]];
  return [...new Set(kinds)].flatMap(first => {
    const rest = kinds.filter((_, k) => k !== kinds.indexOf(first));
    return kindOrders(rest).map(others => [first, ...others]);
  });
}
/* P-65.6.3.3.3.2(1): the name with different anions. The place of each on the organyl group is
   found by reading the possible names back: the one with the lowest locants in the order of
   citation (P-31.1.4.3.4) is kept, and locants are left out when all of them are the same ester. */
function mixedPolyolEster(anions, word, descriptors, matches, namer) {
  const kinds = [...new Map(anions.map(anion => [anion.name, anion])).values()].sort((a, b) =>
      alphanumerical(a.name) < alphanumerical(b.name) ? -1 : 1
    ),
    counts = kinds.map(({ name }) => anions.filter(anion => anion.name === name).length),
    { locants } = readPolyvalentGroup(organylGroupName(word), namer.parseName) ?? {},
    cite = (places, stereo) => {
      const cited = kinds.map((anion, k) => {
        const multiplied = counts[k] > 1 ? multipliedAnion(anion, counts[k]) : anion.name;
        if (!places || !multiplied) return multiplied;
        const enclosed = counts[k] === 1 && /\d/.test(multiplied) ? enclose(multiplied) : multiplied;
        return places[k].map(at => locants[at]).join(',') + '-' + enclosed;
      });
      return cited.every(Boolean) ? joinedWords(cited) + ' de ' + stereo + word : null;
    },
    citeAll = places => descriptors.map(stereo => cite(places, stereo));
  if (!cite(null, '')) return null;
  // Without locants a name is read only when it stands for one structure (readPolyolEster).
  return (
    citeAll(null).find(matches) ??
    (locants ? (placesOf(counts, anions.length).flatMap(citeAll).find(matches) ?? null) : null)
  );
}
const alphanumerical = name => name.replace(/[^a-z]/g, '');
const joinedWords = words => words.join(', ').replace(/, (?=[^ ]+$)/, ' e ');
/* P-51.3.1, P-65.6.3.3.2: the ester of an acid named by multiplicative nomenclature, one with
   identical acid units (3,3′-oxidibenzoato de dimetila, 3,3′-sulfanodi-ildipropanoato de dietila).
   Returns the name, or null when the acid has no such name or the organyl groups need locants. */
export function nameMultiplicativeEster(view, namer) {
  const { atoms, adj, input, idx, heavy } = view;
  if (atoms.some(atom => atom.stereo) || view.edges.some(edge => edge.dir)) return null;
  const own = principalEsters(view),
    esters = own.length ? own : fullOxoacidEsters(view);
  if (esters.length < 2 || esters.some(({ hydrogens }) => hydrogens)) return null;
  const organylAtoms = new Set(),
    organyls = [];
  for (const { root, oxygen } of esters) {
    const from = new Set([oxygen]),
      prefix = describeGroup(root, oxygen, from, adj, atoms, namer),
      side = collectSubstituentAtoms(root, from, adj, atoms);
    if (!prefix || side.some(atom => organylAtoms.has(atom))) return null;
    for (const atom of side) organylAtoms.add(atom);
    organyls.push({ prefix, loc: null });
  }
  if (esters.some(({ carbonyl }) => organylAtoms.has(carbonyl))) return null;
  const acid = extractSubstructure(input, idx, new Set(heavy.filter(atom => !organylAtoms.has(atom)))),
    acidView = acid && createMoleculeView(acid),
    name = acidView && (nameMultiplicative(acidView, namer) ?? nameMultipliedCarbamicAcid(acidView, namer));
  if (!name?.startsWith('ácido ') || name !== namer.nameStructure(acid)) return null;
  const words = [...groupPrefixLocants(organyls)]
    .sort(([left], [right]) => comparePrefixes(left, right))
    .map(([prefix, locants]) => citeOrganylGroup(prefix, locants, false));
  if (!words.every(Boolean)) return null;
  const ester = anionName(name.slice('ácido '.length)) + ' de ' + joinedWords(words),
    graph = namer.parseName(ester);
  return graph && namedGraphsEquivalent(input, graph) ? ester : null;
}
/* The acid of an anion with its charges on oxygen atoms. */
const withoutCharges = fragment =>
  fragment && {
    ...fragment,
    atoms: fragment.atoms.map(atom =>
      atom.el === 'O' && atom.q === -1
        ? { ...atom, q: 0, ...(Number.isInteger(atom.hx) ? { hx: atom.hx + 1 } : {}) }
        : atom
    )
  };
/* The anion of an acid with one acid group, or with `groups`: {name, substituted}, or null. */
function anionOf(fragment, namer, groups = 1) {
  const acidName = fragment && namer.nameStructure(fragment);
  if (!acidName?.startsWith('ácido ')) return null;
  // P-67.1.3.2: nitrato, nitrito, sulfamato, dimetilfosfinato.
  const oxoacid = groups === 1 && readOxoacidName(acidName, namer.parseName);
  if (oxoacid) {
    const name = oxoacidAnion(acidName.slice('ácido '.length));
    return { name, substituted: oxoacid.atoms.some(atom => atom.el === 'C') };
  }
  if (!acidName.endsWith('ico')) return null;
  // P-65.2.1.2: carbamato, dimetilcarbamato.
  if (acidName.endsWith('carbamico'))
    return { name: anionName(acidName.slice('ácido '.length)), substituted: acidName !== 'ácido carbamico' };
  const fragmentView = createMoleculeView(fragment),
    analysis = analyzeCharacteristicGroups(fragmentView),
    description = analysis && describeSubstitutiveStructure(fragmentView, analysis, namer);
  if (description?.suffix.locants.length !== groups) return null;
  return {
    name: anionName(acidName.slice('ácido '.length)),
    substituted: description.prefixes.length > 0
  };
}
/* P-16.3: di, tri… before an unsubstituted anion, enclosed when it has locants (di(but-2-enoato));
   bis, tris… before a substituted one (bis(cloroacetato)). */
function multipliedAnion({ name, substituted }, count) {
  const multiplier = (substituted ? IUPAC_COMPLEX_MULTIPLIERS : IUPAC_MULTIPLIERS)[count];
  if (!multiplier) return null;
  return multiplier + (substituted || /[\d()[\]{}]/.test(name) ? enclose(name) : name);
}
