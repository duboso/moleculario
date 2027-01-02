import { perceiveCharacteristicGroups } from './characteristic-groups.js';
import { addNameAtom, addNameBond, addPrefix, validateNamedGraph } from './graph-builder.js';
import { nitrogenLocant } from './lexicon.js';
import { functionalName } from './name-composition.js';
import { comparePrefixNames } from './name-tree.js';
import { collectSubstituentAtoms } from './perception.js';
import { selectPrincipalCharacteristicGroup } from './principal-group.js';
import { citeNamePrefixes } from './render.js';
import { describeNitrogenSubstituent } from './substituents.js';
/* P-66.4.2.2: the amide of carbonohydrazonic acid, H2N-C(=N-NH2)-NH2, diamida carbonohidrazonica, which has no retained
   name as those of carbonic and carbonimidic acid have (urea, guanidine). Its amide nitrogen atoms are N and N′, and the
   end of the hydrazono group N″, as in the amidrazones (P-66.4.2.1). */
export const CARBONOHYDRAZONIC_AMIDE = 'guanidine/NN';
const CLASS_WORD = 'diamida',
  ACID = 'carbonohidrazonica';

/* ---------------------------------------------------------------- structure → name */

/* The name when it is the senior class; undefined when it is not, null when a group has no name. */
export function nameCarbonohydrazonicAmide(view, namer) {
  const { atoms, adj, heavy } = view,
    groups = perceiveCharacteristicGroups(view),
    own = groups.nitrogenAnalogues.filter(({ kind }) => kind === CARBONOHYDRAZONIC_AMIDE);
  if (!own.length || selectPrincipalCharacteristicGroup(view, groups)?.kind !== CARBONOHYDRAZONIC_AMIDE)
    return undefined;
  if (own.length > 1) return null;
  const [group] = own,
    covered = new Set([group.center, ...group.atoms]),
    cited = group.nitrogens.map((nitrogen, k) =>
      group.nSubRoots[k].map(({ i: root }) => {
        for (const atom of collectSubstituentAtoms(root, new Set([nitrogen]), adj, atoms)) covered.add(atom);
        return describeNitrogenSubstituent(nitrogen, root, adj, atoms, namer);
      })
    );
  if (!cited.flat().every(Boolean) || heavy.some(atom => !covered.has(atom))) return null;
  // The more substituted amide is N; of two alike, the one with the first-cited group.
  const [first, second, hydrazono] = cited,
    textOf = list => list.map(prefix => prefix.text).sort(comparePrefixNames)[0] ?? '',
    isSwapped = (second.length - first.length || comparePrefixNames(textOf(first), textOf(second))) > 0,
    ordered = [...(isSwapped ? [second, first] : [first, second]), hydrazono],
    prefixes = citeNamePrefixes(
      new Map(),
      ordered.flatMap((list, primes) => list.map(prefix => ({ loc: nitrogenLocant(null, primes), prefix }))),
      false
    );
  return prefixes === null ? null : CLASS_WORD + ' ' + prefixes + ACID;
}

/* ---------------------------------------------------------------- name → structure */

/* Reader of the adjective `s` after the class words `classWords` (polycarbonic-acids.js); undefined for another name. */
export function readCarbonohydrazonicAmide({ s, stereo, nitrogenPrefixes, classWords }, parseName) {
  if (s !== ACID.slice(0, -1) + 'o' || stereo.length) return undefined;
  if (classWords.length !== 2 || classWords.some(({ group, at }) => group !== 'amide' || at !== null))
    return undefined;
  const graph = { atoms: [], bonds: [] },
    center = addNameAtom(graph, 'C'),
    attach = (from, order = 1) => {
      const atom = addNameAtom(graph, 'N');
      addNameBond(graph, from, atom, order);
      return atom;
    },
    amides = [attach(center), attach(center)],
    located = new Map(
      [...amides, attach(attach(center, 2))].map((atom, primes) => [nitrogenLocant(null, primes), atom])
    );
  for (const { loc, prefix } of nitrogenPrefixes) {
    if (!located.has(loc)) return null;
    addPrefix(graph, located.get(loc), prefix, parseName);
  }
  return functionalName(validateNamedGraph(graph), [amides]);
}
