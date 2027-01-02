import { CHALCOGENS } from '../elements.js';
import { hasUnusualHydrogens, implicitH } from '../chemistry.js';
import {
  addNameAtom,
  addPrefix,
  completePrefixStereodescriptors,
  validateNamedGraph
} from './graph-builder.js';
import { norm } from '../constants.js';
import { internalSpelling, organylGroupName, organylWord } from './lexicon.js';
import { protectStereodescriptors } from './stereodescriptors.js';
import { asOrganylWord, composedOf, copyAt, piecesOf } from './name-composition.js';
import { reapplyStereodescriptors } from './cip.js';
import { readPolyvalentGroup, nameHydrideGroup } from './multiplicative.js';
import { createMoleculeView } from './molecule-view.js';
import { fragmentStereodescriptors } from './perception.js';
import { readPrefixTree } from './prefixes.js';
import { describeGroup, describeNitrogenSubstituent } from './substituents.js';
/* P-71: radicals with one center, the atom with fewer hydrogen atoms than its bonds leave room for.
   A radical is senior to every class (P-70.2), so its name is that of the substituent group with the free
   valence there: metila, propan-2-ila, fenila, acetila, fenilsulfanila, ciclo-hexilideno. Two kinds have
   names of their own:
     - on the nitrogen atom of an amine, imine or amide, the suffix of the compound followed by -ila or
       -ilideno (P-71.3.2): metanaminila, acetamidila, benzenaminilideno;
     - on an oxygen atom, "-oxila" and "-peroxila" (P-71.3.4): metoxila, acetiloxila, metilperoxila; and
       "aminoxila" on that of a hydroxylamine: dimetilaminoxila.
   Two or more centers, "ilo" prefixes, radical ions (P-75) and "-hidrila" (P-71.2.1.3) are not provided. */
const SUFFIX_STEMS = Object.freeze(['amin', 'imin', 'amid']);
const ENDINGS = Object.freeze({ 1: 'ila', 2: 'ilideno' });
// P-71.2.1.2, P-70.4 (1): the retained "terc-butil" is only the name of the substituent group.
export const TERT_BUTYL_RADICAL = '2-metilpropan-2-ila';
/* The groups whose name as a radical is another: internal spelling of the prefix → of the radical. */
const OWN_NAMES = Object.freeze({
  amino: 'azanila',
  imino: 'azanilideno',
  tercbutil: TERT_BUTYL_RADICAL
});

/* The radical centers of a structure: [{atom, count (of hydrogen atoms missing)}]. An ion with fewer hydrogen
   atoms is a cation "-ílio" (P-73.2), not a radical. */
function radicalCenters({ atoms, bonds }) {
  const sums = new Map(atoms.map((atom, i) => [atom.id ?? i, 0]));
  for (const { a, b, o } of bonds) for (const end of [a, b]) sums.set(end, (sums.get(end) ?? 0) + o);
  return atoms.flatMap((atom, i) => {
    const sum = sums.get(atom.id ?? i);
    if (atom.el === 'H' || atom.q || !hasUnusualHydrogens(atom, sum)) return [];
    const count = implicitH(atom.el, atom.q || 0, sum) - atom.hx;
    return count > 0 ? [{ atom: i, count }] : [];
  });
}
/* The name of a radical: undefined when the structure is not one, null when it has no name here.
   `nameAmineAt(structure, nitrogen)` names a structure by the suffix of the group of that nitrogen atom. */
export function nameRadical(structure, nameAmineAt, namer) {
  const centers = radicalCenters(structure);
  if (!centers.length) return undefined;
  const [{ atom: center, count }] = centers,
    { atoms, bonds } = structure;
  if (atoms.reduce((sum, atom) => sum + (atom.q || 0), 0)) return null;
  if (centers.length > 1) return nameHydrideRadical();
  const nitrogenName = atoms[center].el === 'N' && nameNitrogenRadical();
  if (nitrogenName) return nitrogenName;
  // The group with its free valence on an atom outside the structure.
  const idOf = i => atoms[i].id ?? i,
    outside = Math.max(...atoms.map((_, i) => idOf(i)), atoms.length) + 1,
    own = createMoleculeView(structure);
  // P-71.2.2.1: with three hydrogen atoms fewer, "-ilidino" in place of "-ilideno" (etilidino).
  if (!own || count > 3 || (count === 3 && atoms[center].el !== 'C')) return null;
  const view = createMoleculeView(
    {
      atoms: [
        ...atoms.map((atom, i) => ({ ...atom, id: idOf(i), ...(i === center ? { hx: undefined } : {}) })),
        { id: outside, el: 'C', q: 0, x: 0, y: 0, stereo: null }
      ],
      bonds: [...bonds, { a: idOf(center), b: outside, o: Math.min(count, 2) }]
    },
    { stereo: fragmentStereodescriptors(own.atoms, i => i) }
  );
  if (!view) return null;
  const from = atoms.length,
    prefix =
      count > 1 && atoms[center].el === 'C'
        ? describeNitrogenSubstituent(from, center, view.adj, view.atoms, namer)
        : describeGroup(center, from, new Set([from]), view.adj, view.atoms, namer);
  // An acylhydrazido group has no radical ending: 2-benzoil-hidrazin-1-ila.
  if (!prefix?.text || prefix.text.endsWith('hidrazido')) return nameHydrideRadical();
  const text = count === 3 ? prefix.text.replace(/ilideno$/, 'ilidino') : prefix.text;
  if (OWN_NAMES[text]) return OWN_NAMES[text];
  if (atoms[center].el === 'O') return oxylName(text);
  return /ilid(?:e|i)no$/.test(text) ? text : /il$/.test(text) ? organylWord(text) : null;

  /* P-71.2.3: the parent hydride that has the centers, each one hydrogen atom short: etano-1,2-di-ila,
     benzeno-1,4-di-ila, 2,2-difenil-hidrazin-1-ila. */
  function nameHydrideRadical() {
    if (centers.some(item => item.count > 1)) return null;
    const missing = new Set(centers.map(item => item.atom)),
      neutral = createMoleculeView({
        atoms: atoms.map((atom, i) => (missing.has(i) ? { ...atom, hx: atom.hx + 1 } : atom)),
        bonds
      }),
      group = neutral && nameHydrideGroup(neutral.heavy, [...missing], neutral, namer),
      phenylene = /^(.*?)-?(\d,\d)-fenileno$/.exec(group?.name ?? '');
    if (!group) return null;
    return organylWord(
      phenylene
        ? `${phenylene[1]}benzeno-${phenylene[2]}-diil`
        : // P-68.3.1.2.1, P-14.3.4: hidrazinila, fenildiazenila, with one possible placement.
          group.name.replace(/^(hidrazin|(?=.*diazen))(?:2-(?=.*diazen))?(.*?)-1-il$/, '$1$2il')
    );
  }
  function nameNitrogenRadical() {
    if (count > 2) return null;
    const neutral = {
        atoms: atoms.map((atom, i) => (i === center ? { ...atom, hx: atom.hx + count } : atom)),
        bonds
      },
      name = nameAmineAt(neutral, center),
      // P-71.3.2: benzenaminila, not a name from "anilina"; its locant is cited beside others (P-14.3.4).
      suffixed = name?.replace(/anilina$/, (_, at) =>
        /\d-/.test(name.slice(0, at)) ? 'benzen-1-amina' : 'benzenamina'
      );
    return SUFFIX_STEMS.some(stem => suffixed?.endsWith(stem + 'a'))
      ? suffixed.slice(0, -1) + ENDINGS[count]
      : null;
  }
}
/* P-73.2.2, P-73.2.3: the cation left when a hydride ion is taken from an atom of N, O, S, Se, Te or P is named as
   the radical, with "-ílio" for "-ila": etanaminílio, acetamidílio, metoxílio, dimetilfosfinoílio. Null when the
   structure is not such a cation, or for the aminoxylium ions, whose name is another (P-73.2.3.2). */
const YLIUM_ELEMENTS = ['N', ...CHALCOGENS, 'P'];
/* Whether the charged atom has one bond fewer than its neutral form, and not one more, as in an onium ion
   (trimetilsulfânio): two of N or P, one of O or S, and two more for each =O of an acid group. */
function lacksHydride(charged, { atoms, bonds }) {
  const own = bonds.filter(({ a, b }) => [a, b].includes(charged.id ?? atoms.indexOf(charged))),
    elementAt = id => atoms.find((atom, i) => (atom.id ?? i) === id).el,
    end = ({ a, b }) => (a === (charged.id ?? atoms.indexOf(charged)) ? b : a),
    oxo = own.filter(bond => bond.o === 2 && CHALCOGENS.includes(elementAt(end(bond)))).length,
    bonded = own.reduce((sum, bond) => sum + bond.o, charged.hx ?? 0),
    acidOxo = ['N', 'O'].includes(charged.el) ? 0 : oxo;
  return bonded === (['N', 'P'].includes(charged.el) ? 2 : 1) + 2 * acidOxo;
}
export function nameYlium(structure, nameNeutral, elements = YLIUM_ELEMENTS) {
  const charged = structure.atoms.filter(atom => atom.q);
  if (charged.length !== 1 || charged[0].q !== 1 || !elements.includes(charged[0].el)) return null;
  // Without its hydrogen atoms given, an atom has those of an onium ion.
  if (!Number.isInteger(charged[0].hx)) return null;
  if (!lacksHydride(charged[0], structure)) return null;
  const radical = {
      atoms: structure.atoms.map(atom => (atom === charged[0] ? { ...atom, q: 0 } : atom)),
      bonds: structure.bonds
    },
    centers = radicalCenters(radical);
  if (centers.length !== 1 || centers[0].count !== 1 || radical.atoms[centers[0].atom].el !== charged[0].el)
    return null;
  const name = nameNeutral(radical);
  return name && !/aminoxila$/.test(name) && name.endsWith('ila') ? name.slice(0, -1) + 'io' : null;
}
const YLIUM_NAME =
  /(?:ox|amin|amid|imin|hidrazin-\d-|hidrazin|dis{1,2}ulfan|dis{1,2}elan|ditelan|sulfin|sulfon|fosfino|fosfono)[ií]lio$/i;
export function readYliumName(source, readRadical) {
  if (/\s/.test(source) || !YLIUM_NAME.test(source) || /aminox[ií]lio$/i.test(source)) return undefined;
  const graph = readRadical(source.replace(/io$/i, 'a')),
    centers = graph ? radicalCenters(graph) : [];
  if (centers.length !== 1 || centers[0].count !== 1) return undefined;
  const { atom } = centers[0];
  if (!YLIUM_ELEMENTS.includes(graph.atoms[atom].el)) return undefined;
  graph.atoms[atom] = { ...graph.atoms[atom], q: 1 };
  const [{ text, copies }] = piecesOf(graph);
  return composedOf(graph, [{ text: source, form: text, copies }]);
}
/* "metoxi" → metoxila; "(dimetilamino)oxi" → dimetilaminoxila. */
function oxylName(text) {
  if (!/oxi$/.test(text)) return null;
  const amino = /^[([{](.*amino)[)\]}]oxi$/.exec(text);
  return (amino ? amino[1].slice(0, -1) + 'oxi' : text) + 'la';
}

/* ---------------------------------------------------------------- reading */

/* Name reader; undefined when the name does not have the form of a radical. `suffixNitrogen(graph, name)`
   gives the nitrogen atom of the suffix of a compound's name. */
export function readRadicalName(source, parseName, suffixNitrogen) {
  if (/\s/.test(source.trim()) || !/(?:[ií]la|ilideno|ilidino)[)\]}]*$/i.test(source)) return undefined;
  const text = internalSpelling(norm(protectStereodescriptors(source.trim())));
  const suffixed = /^(.*(?:amin|imin|amid))(ila|ilideno)$/.exec(text);
  if (suffixed) {
    const neutral = parseName(suffixed[1] + 'a'),
      nitrogen = neutral && suffixNitrogen(neutral, suffixed[1] + 'a');
    if (neutral && Number.isInteger(nitrogen))
      return validRadical(
        copyOf(neutral),
        [[nitrogen, suffixed[2] === 'ila' ? 1 : 2]],
        source,
        copyAt(neutral, 0)
      );
  }
  // P-71.2.3: etano-1,2-di-ila.
  if (/-(?:di|tri|tetra)ila$/.test(text)) {
    const read = readPolyvalentGroup(organylGroupName(text), parseName);
    if (!read) return undefined;
    return validRadical(
      copyOf(read.graph),
      read.valences.map(atom => [atom, 1]),
      source,
      copyAt(read.graph, 0)
    );
  }
  const own = Object.keys(OWN_NAMES).find(key => OWN_NAMES[key] === text),
    amino = /^(.*amin)oxila$/.exec(text),
    triple = text.endsWith('ilidino'),
    group =
      own ??
      (triple
        ? text.replace(/ilidino$/, 'ilideno')
        : amino
          ? `(${amino[1]}o)oxi`
          : text.endsWith('oxila')
            ? text.slice(0, -2)
            : organylGroupName(text)),
    prefix = readPrefixTree(group, parseName);
  if (!prefix) return undefined;
  const drawn = { atoms: [], bonds: [] },
    outside = addNameAtom(drawn, 'C');
  addPrefix(drawn, outside, prefix, parseName);
  const graph = completePrefixStereodescriptors(validateNamedGraph(drawn));
  const free = graph.bonds.filter(({ a, b }) => a === outside || b === outside);
  if (free.length !== 1) return null;
  const [{ a, b, o }] = free,
    shift = atom => atom - 1,
    radical = {
      atoms: graph.atoms.slice(1).map(atom => ({
        ...atom,
        stereo: atom.stereo && {
          ...atom.stereo,
          refs: atom.stereo.refs.map(ref => (Number.isInteger(ref) ? shift(ref) : ref))
        }
      })),
      bonds: graph.bonds
        .filter(bond => bond !== free[0])
        .map(bond => ({
          ...bond,
          a: shift(bond.a),
          b: shift(bond.b),
          ...(Number.isInteger(bond.dirFrom) ? { dirFrom: shift(bond.dirFrom) } : {})
        }))
    };
  return validRadical(radical, [[shift(a === outside ? b : a), triple ? 3 : o]], source, {
    graph: asOrganylWord(graph),
    atomOf: atom => (atom === outside ? undefined : shift(atom))
  });
}
const copyOf = ({ atoms, bonds }) => ({
  atoms: atoms.map(atom => ({ ...atom })),
  bonds: bonds.map(bond => ({ ...bond }))
});
/* The structure with fewer hydrogen atoms at its centers, [[atom, count]]; null when an atom does not have
   them. `read`: the structure the name was read from, with the atom of `graph` each of its atoms is. */
function validRadical(graph, centers, source, read) {
  validateNamedGraph(graph);
  for (const [center, count] of centers) {
    const sum = graph.bonds.reduce((all, { a, b, o }) => all + (a === center || b === center ? o : 0), 0),
      { el, q, hx } = graph.atoms[center],
      hydrogens = (hx ?? implicitH(el, q || 0, sum)) - count;
    if (hydrogens < 0) return null;
    graph.atoms[center] = { ...graph.atoms[center], hx: hydrogens };
  }
  reapplyStereodescriptors(graph, [read]);
  return composedOf(graph, [{ text: source, copies: [read] }]);
}
