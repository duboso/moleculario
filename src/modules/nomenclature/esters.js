import { nameMultipliedCarbamicAcid } from './carbamic-units.js';
import { extractAcidFragment, extractSubstructure } from './functional-class.js';
import {
  IUPAC_COMPLEX_MULTIPLIERS,
  IUPAC_MULTIPLIERS,
  anionName,
  hydrogenPrefix,
  organylGroupName,
  organylWord
} from './lexicon.js';
import { buildCentralGroup, nameMultiplicative, namePolyvalentGroup } from './multiplicative.js';
import { placesOf } from './locants.js';
import { citeOrganylGroup, comparePrefixes, enclose, groupPrefixLocants } from './name-tree.js';
import { nameStructureIUPACInternal } from './naming.js';
import { fullOxoacidEsters, oxoacidAnion, oxoacidEsters, readOxoacidName } from './oxoacids.js';
import { parseIUPACName } from './parser.js';
import { collectSubstituentAtoms, createMoleculeView } from './perception.js';
import { describeGroup } from './substituents.js';
import { analyzeCharacteristicGroups, describeSubstitutiveStructure } from './substitutive.js';
import { namedGraphsEquivalent } from './verification.js';
/* The principal esters of a structure: [{carbonyl, oxygen, root}]; those of carbamic acids too when
   every one is esterified on oxygen (P-65.2.1.2). */
function principalEsters(view) {
  const oxoacids = oxoacidEsters(view);
  if (oxoacids.length) return oxoacids;
  const { principal, groups } = analyzeCharacteristicGroups(view) ?? {};
  if (principal?.kind !== 'carbonicEster') return principal?.esters ?? [];
  const links = groups.carbonicAcids.map(({ center, hydroxyls: [first, second], amino }) =>
    amino && !second && first.element === 'O' && !first.peroxy && first.root !== null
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
export function namePolyolEster(view) {
  const { atoms, adj, input, idx: index, heavy } = view;
  const esters = principalEsters(view);
  if (esters.length < 2) return null;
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
  // P-93.4.2.4: each anion cites its own descriptors (tri[(9Z)-octadec-9-enoato]); those of the organyl
  // group are not provided.
  const inAlcohol = new Set(alcohol);
  if (
    alcohol.some(atom => atoms[atom].stereo) ||
    view.edges.some(({ a, c, dir }) => dir && (inAlcohol.has(a) || inAlcohol.has(c)))
  )
    return null;
  // P-65.6.3.3.5: bis(di-hidrogenofosfato) de etano-1,2-di-ila.
  const anions = esters.map(({ carbonyl, oxygen, hydrogens = 0, charged }, k) => {
    const fragment = extractAcidFragment(input, index, new Set(acids[k]), carbonyl, oxygen),
      anion = anionOf(charged ? withoutCharges(fragment) : fragment);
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
    view
  );
  if (!organyl) return null;
  const word = organylWord(organyl.name);
  if (anions.some(anion => anion.name !== anions[0].name)) return mixedPolyolEster(anions, word, input);
  const anion = multipliedAnion(anions[0], esters.length);
  return anion && anion + ' de ' + word;
}
/* P-65.6.3.3.3.2(1): the name with different anions. The place of each on the organyl group is
   found by reading the possible names back: the one with the lowest locants in the order of
   citation (P-31.1.4.3.4) is kept, and locants are left out when all of them are the same ester. */
function mixedPolyolEster(anions, word, input) {
  const kinds = [...new Map(anions.map(anion => [anion.name, anion])).values()].sort((a, b) =>
      alphanumerical(a.name) < alphanumerical(b.name) ? -1 : 1
    ),
    counts = kinds.map(({ name }) => anions.filter(anion => anion.name === name).length),
    { locants } = buildCentralGroup(organylGroupName(word), parseIUPACName) ?? {},
    matches = name => {
      const g = parseIUPACName(name);
      return Boolean(g) && namedGraphsEquivalent(input, g);
    },
    cite = places => {
      const cited = kinds.map((anion, k) => {
        const multiplied = counts[k] > 1 ? multipliedAnion(anion, counts[k]) : anion.name;
        if (!places || !multiplied) return multiplied;
        const enclosed = counts[k] === 1 && /\d/.test(multiplied) ? enclose(multiplied) : multiplied;
        return places[k].map(at => locants[at]).join(',') + '-' + enclosed;
      });
      return cited.every(Boolean) ? joinedWords(cited) + ' de ' + word : null;
    };
  const plain = cite(null);
  if (!plain) return null;
  // Without locants a name is read only when it stands for one structure (readPolyolEster).
  if (matches(plain)) return plain;
  if (!locants) return null;
  return placesOf(counts, anions.length).map(cite).find(matches) ?? null;
}
const alphanumerical = name => name.replace(/[^a-z]/g, '');
const joinedWords = words => words.join(', ').replace(/, (?=[^ ]+$)/, ' e ');
/* P-51.3.1, P-65.6.3.3.2: the ester of an acid named by multiplicative nomenclature, one with
   identical acid units (3,3′-oxidibenzoato de dimetila, 3,3′-sulfanodi-ildipropanoato de dietila).
   Returns the name, or null when the acid has no such name or the organyl groups need locants. */
export function nameMultiplicativeEster(view) {
  const { atoms, adj, input, idx, heavy } = view;
  if (atoms.some(atom => atom.stereo) || view.edges.some(edge => edge.dir)) return null;
  const own = principalEsters(view),
    esters = own.length ? own : fullOxoacidEsters(view);
  if (esters.length < 2 || esters.some(({ hydrogens }) => hydrogens)) return null;
  const organylAtoms = new Set(),
    organyls = [];
  for (const { root, oxygen } of esters) {
    const from = new Set([oxygen]),
      prefix = describeGroup(root, oxygen, from, adj, atoms),
      side = collectSubstituentAtoms(root, from, adj, atoms);
    if (!prefix || side.some(atom => organylAtoms.has(atom))) return null;
    for (const atom of side) organylAtoms.add(atom);
    organyls.push({ prefix, loc: null });
  }
  if (esters.some(({ carbonyl }) => organylAtoms.has(carbonyl))) return null;
  const acid = extractSubstructure(input, idx, new Set(heavy.filter(atom => !organylAtoms.has(atom)))),
    acidView = acid && createMoleculeView(acid),
    name = acidView && (nameMultiplicative(acidView) ?? nameMultipliedCarbamicAcid(acidView));
  if (!name?.startsWith('ácido ') || name !== nameStructureIUPACInternal(acid)) return null;
  const words = [...groupPrefixLocants(organyls)]
    .sort(([left], [right]) => comparePrefixes(left, right))
    .map(([prefix, locants]) => citeOrganylGroup(prefix, locants, false));
  if (!words.every(Boolean)) return null;
  const ester = anionName(name.slice('ácido '.length)) + ' de ' + joinedWords(words),
    graph = parseIUPACName(ester);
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
/* The anion of an acid with one acid group: {name, substituted}, or null. */
function anionOf(fragment) {
  const acidName = fragment && nameStructureIUPACInternal(fragment);
  if (!acidName?.startsWith('ácido ')) return null;
  // P-67.1.3.2: nitrato, nitrito, sulfamato, dimetilfosfinato.
  const oxoacid = readOxoacidName(acidName);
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
    description = analysis && describeSubstitutiveStructure(fragmentView, analysis);
  if (description?.suffix.locants.length !== 1) return null;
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
