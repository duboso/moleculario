import { permutations } from './permutations.js';
import { namedGraphsEquivalent } from './verification.js';
import { hydrogensOf } from '../chemistry.js';
import { perceiveCharacteristicGroups } from './characteristic-groups.js';
import {
  addPrefix,
  beginOrganyls,
  completePrefixStereodescriptors,
  validateNamedGraph
} from './graph-builder.js';
import { IUPAC_COMPLEX_MULTIPLIERS } from './lexicon.js';
import { readOrganylWord } from './located-prefixes.js';
import { classAtomsOf, composedOf, copyAt } from './name-composition.js';
import { citeOrganylGroup, comparePrefixes, enclose, groupPrefixLocants } from './name-tree.js';
import {
  RANKED_AFTER,
  classOf,
  hasAnhydrideLink,
  isHydroxyl,
  isIonic,
  isPlainPhosphoric,
  oxoacidCenter
} from './oxoacid-centers.js';
import { oxoacidAnion, oxoacidOfAnion } from './oxoacid-names.js';
import { normalizedOxoacidText, readClassWords, readOxoacidName } from './oxoacid-reader.js';
import {
  acidGroups,
  areAlike,
  describeOxoacid,
  oxoacidAtoms,
  wordDerivative,
  wordOxoacid
} from './oxoacids.js';
import { appendGraph, joinAtoms, nameCentralGroup, readPolyvalentGroup } from './multiplicative.js';
import { collectSubstituentAtoms } from './perception.js';
import {
  estersTakeLetters,
  GROUP_LETTERS,
  groupOfLetters,
  lettersOfAcid,
  peroxyLetters
} from './peroxy-groups.js';
import { classRank } from './suffixes.js';
import { seniorSuffixClass } from './principal-group.js';
/* P-51.3.1, P-67.1.1.2, P-67.1.3.2: two or more acids alike of an element other than carbon, or their esters, halides,
   amides and hydrazides, whose central atoms are bonded to one polyvalent group: a multiplicative name, ácido
   (naftaleno-2,6-di-il)bis(fosfonoso), tetracloreto (etano-1,2-di-il)bis(fosfônico). The organyl groups of an ester have
   the letters of their atoms, primed for each acid, or the symbols of the central atoms when they are not all alike:
   P,P′-(etano-1,2-di-il)bis(fosfonotioato) de S,S′-dietila e O,O′-dimetila. */

/* ---------------------------------------------------------------- structure → name */

/* The name, or undefined when the structure is not one of these or other rules name it. */
export function nameMultipliedOxoacids(view, namer) {
  const { atoms, adj, heavy, edges } = view,
    found = heavy.map(atom => oxoacidCenter(atom, view)).filter(Boolean),
    // P-41: an acid is the parent of its ester, a prefix: ácido [2-(dimetoxifosforil)etil]fosfônico.
    centers = found.filter(
      item => classOf(item) === 'acid' || found.every(other => classOf(other) !== 'acid')
    ),
    [first] = centers;
  if (centers.length < 2 || !IUPAC_COMPLEX_MULTIPLIERS[centers.length]) return undefined;
  if (centers.some(({ acid }) => acid !== first.acid) || hasAnhydrideLink(view)) return undefined;
  if (new Set(centers.map(classOf)).size > 1) return undefined;
  if (heavy.some(atom => isIonic(atom, view) || atoms[atom].stereo) || edges.some(edge => edge.dir))
    return undefined;
  const kind = classOf(first),
    senior = seniorSuffixClass(view, perceiveCharacteristicGroups(view));
  if (senior === null || (senior && classRank(senior) <= classRank(RANKED_AFTER[kind]))) return undefined;
  const own = new Set(centers.map(({ center }) => center)),
    joins = centers.map(({ center, organyls }) =>
      organyls.filter(root =>
        collectSubstituentAtoms(root, new Set([center]), adj, atoms).some(atom => own.has(atom))
      )
    );
  if (joins.some(roots => roots.length !== 1)) return undefined;
  const roots = joins.flat(),
    central = collectSubstituentAtoms(roots[0], own, adj, atoms);
  if (!roots.every(root => central.includes(root))) return undefined;
  const covered = new Set([...central, ...centers.flatMap(oxoacidAtoms)]),
    units = centers.map((center, k) => {
      const unit = { ...center, organyls: center.organyls.filter(root => root !== roots[k]) },
        described = describeOxoacid(unit, view, namer, covered),
        words = described && wordOxoacid(unit, kind, described);
      return words && { unit, described, words, letters: lettersOf(unit).join() };
    });
  if (!units.every(Boolean) || heavy.some(atom => !covered.has(atom))) return undefined;
  const [{ words, described, letters }] = units;
  // Groups on the nitrogen atoms would need the locants of each unit: not provided.
  if ([...described.nitrogens, ...described.hydrazides.flat()].some(list => list.length)) return undefined;
  const wording = ({ words: { adjective, named } }) => adjective() + '|' + named.slice().sort().join();
  if (units.some(item => wording(item) !== wording(units[0]) || item.letters !== letters)) return undefined;
  const centralName = nameCentralGroup(
    central,
    roots.map(from => ({ from })),
    view,
    namer
  );
  if (!centralName) return undefined;
  const multiplied = text => centralName + IUPAC_COMPLEX_MULTIPLIERS[units.length] + enclose(text);
  if (kind === 'acid') return letters ? undefined : 'ácido ' + multiplied(words.adjective());
  if (kind === 'ester')
    return units.every(item => item.described.organyls.length === item.unit.groups.filter(isHydroxyl).length)
      ? nameEster(units, multiplied, view.input, namer)
      : undefined;
  const { classWords, adjective } = wordDerivative(first, kind, words, units.length);
  return classWords + ' ' + multiplied(adjective);
}
const lettersOf = unit => {
  const { keys, atDoubles } = acidGroups(unit);
  return lettersOfAcid(keys, atDoubles);
};
/* P-67.1.3.2: the ester with every group of the acids esterified. The acid of the group cited first has the lowest
   locants, as the places of the acids on the central group allow: P,P-dietila e P′,P′-dimetila (P-14.3.5). */
function nameEster(units, multiplied, input, namer) {
  const firstCited = ({ described }) =>
      described.organyls.map(({ prefix }) => prefix).sort(comparePrefixes)[0],
    sorted = units.slice().sort((a, b) => comparePrefixes(firstCited(a), firstCited(b)));
  for (const order of units.length > 3 ? [sorted] : permutations(sorted)) {
    const name = citeEster(order, multiplied),
      graph = name && namer.parseName(name);
    if (graph && namedGraphsEquivalent(input, graph)) return name;
  }
  return undefined;
}
/* The same with the acids in this order, as their locants are primed. */
function citeEster(units, multiplied) {
  const [{ unit, words }] = units,
    { keys, atDoubles } = acidGroups(unit),
    groupsOfAll = units.flatMap(({ described }) => described.organyls),
    mixed = estersTakeLetters(keys, atDoubles, areAlike(groupsOfAll, groupsOfAll.length)),
    { element } = unit.acid,
    organyls = units.flatMap(({ described }, k) =>
      described.organyls.map(({ prefix, letter }) => ({
        prefix,
        loc: (mixed ? peroxyLetters(letter) : element) + '′'.repeat(k)
      }))
    );
  const groups = [...groupPrefixLocants(organyls)].sort(([a], [b]) => comparePrefixes(a, b)),
    located = mixed || groups.length > 1;
  // The esters alike of the acids without infixes are named from their acids (esters.js).
  if (!located && isPlainPhosphoric(unit)) return undefined;
  const cited = groups.map(([prefix, locants]) => {
    const word = citeOrganylGroup(
      prefix,
      locants.map(() => 1),
      false
    );
    if (!word || !located) return word;
    return locants.join(',') + '-' + (locants.length === 1 && prefix.compound ? enclose(word) : word);
  });
  if (!cited.every(Boolean)) return undefined;
  const symbols = mixed ? units.map((_, k) => element + '′'.repeat(k)).join(',') + '-' : '';
  return (
    symbols +
    multiplied(oxoacidAnion(words.adjective())) +
    ' de ' +
    cited.join(', ').replace(/, (?=[^ ]+$)/, ' e ')
  );
}

/* ---------------------------------------------------------------- name → structure */

const SYMBOLS = '(?:as|sb|p|b|n)',
  UNITS = Object.entries(IUPAC_COMPLEX_MULTIPLIERS).filter(([count]) => count > 1),
  MULTIPLIED = new RegExp(
    `^(?:${SYMBOLS}(?:,${SYMBOLS}′+)+-)?(.+?)(${UNITS.map(([, word]) => word).join('|')})\\((.+)\\)$`
  );
/* Reads a name of this family; undefined for another one. */
export function readMultipliedOxoacids(source, parseName) {
  const text = source.trim(),
    acid = /^[áa]cido\s+(\S+)$/i.exec(text),
    ester = acid ? null : /^(\S+[ai]to\)?[\]})]+)\s+de\s+(\S.*)$/i.exec(text),
    derivative = acid || ester ? null : /^(\S.*?)\s+(\S*\))$/.exec(text),
    body = (acid ?? ester)?.[1] ?? derivative?.[2];
  if (!body) return undefined;
  const [, centralText, multiplier, unitText] = MULTIPLIED.exec(normalizedOxoacidText(body)) ?? [];
  if (!centralText) return undefined;
  const count = Number(UNITS.find(([, word]) => word === multiplier)[0]),
    central = readPolyvalentGroup(centralText, parseName);
  if (!central || central.valences.length !== count) return undefined;
  const classWords = derivative && readClassWords(normalizedOxoacidText(derivative[1]), count);
  if (derivative && !classWords) return undefined;
  const organyls = ester ? readOrganyls(ester[2], count, parseName) : [];
  if (!organyls) return ester ? null : undefined;
  const letters = organyls.filter(({ unit, key }) => key && unit === 0).map(({ key }) => peroxyLetters(key)),
    adjective = ester ? oxoacidOfAnion(unitText) : unitText,
    name = derivative
      ? classWords + ' ' + adjective
      : (letters.length ? letters.join(',') + '-' : '') + 'ácido ' + adjective,
    unit = readOxoacidName(name, parseName) ?? (derivative ? null : parseName(name)),
    center = unit ? unit.atoms.findIndex((_, i) => isOpenCenter(unit, i)) : -1;
  if (center < 0) return undefined;
  return build();

  function build() {
    const graph = { atoms: central.graph.atoms.map(atom => ({ ...atom })), bonds: [...central.graph.bonds] },
      copies = central.valences.map(valence => {
        const offset = appendGraph(graph, unit);
        joinAtoms(graph, valence, offset + center, 1);
        return copyAt(unit, offset);
      }),
      // The class words, then the acid: what is left of each unit.
      classes = derivative ? (classAtomsOf(unit) ?? []).flat() : [],
      pieces = [
        ...(derivative
          ? [
              {
                text: normalizedOxoacidText(derivative[1]),
                atoms: copies.flatMap(({ atomOf }) => classes.map(atomOf))
              }
            ]
          : []),
        { text: centralText, copies: [copyAt(central.graph, 0)] },
        derivative
          ? {
              text: `${multiplier}(${unitText})`,
              atoms: copies.flatMap(({ atomOf }) =>
                unit.atoms.flatMap((_, i) => (classes.includes(i) ? [] : [atomOf(i)]))
              )
            }
          : { text: unitText, copies, ...(ester ? { form: name } : {}) }
      ],
      hydroxyls = hydroxylsOf(unit, center),
      free = copies.map(({ atomOf }) => hydroxyls.map(({ key, atom }) => ({ key, atom: atomOf(atom) })));
    beginOrganyls(graph);
    for (const { unit: k, key, prefix, word } of organyls) {
      const places = free[k] ?? [],
        at = places.findIndex(place => !key || place.key === key),
        from = graph.atoms.length;
      if (at < 0) return null;
      addPrefix(graph, places[at].atom, prefix, parseName);
      places.splice(at, 1);
      const piece = pieces.find(item => item.word === word) ?? { word, text: word, atoms: [] };
      if (!pieces.includes(piece)) pieces.push(piece);
      for (let atom = from; atom < graph.atoms.length; atom++) piece.atoms.push(atom);
    }
    if (ester && free.flat().length) return null;
    return composedOf(completePrefixStereodescriptors(validateNamedGraph(graph)), pieces);
  }
}
/* Whether an atom of a unit is the center of an acid with a hydrogen atom, whose place the polyvalent group takes. */
function isOpenCenter({ atoms, bonds }, i) {
  if (!['P', 'As', 'Sb', 'B', 'N'].includes(atoms[i].el)) return false;
  const own = bonds.filter(({ a, b }) => a === i || b === i);
  return (
    own.some(({ a, b }) => atoms[a === i ? b : a].el !== 'C') &&
    hydrogensOf(
      atoms[i],
      own.reduce((sum, { o }) => sum + o, 0)
    ) > 0
  );
}
/* The -OH groups of a unit and their analogues: [{key, atom}], the atom that bears the hydrogen. */
function hydroxylsOf({ atoms, bonds }, center) {
  const around = atom =>
    bonds.flatMap(({ a, b, o }) => (a === atom ? [{ i: b, o }] : b === atom ? [{ i: a, o }] : []));
  return around(center).flatMap(({ i, o }) => {
    const { el } = atoms[i],
      [next, ...others] = around(i).filter(edge => edge.i !== center);
    if (o !== 1 || others.length || !groupOfLetters(el)) return [];
    if (!next) return [{ key: el, atom: i }];
    const key = groupOfLetters(el + atoms[next.i].el);
    return key ? [{ key, atom: next.i }] : [];
  });
}
/* The organyl groups of the ester of `count` acids: [{unit, key (of the atom that bears it, or null), prefix, word}], or
   null. Without locants they are all alike. */
const PLACES = new RegExp(
  `^((?:${GROUP_LETTERS}|${SYMBOLS})′*(?:,(?:${GROUP_LETTERS}|${SYMBOLS})′*)*)-(.+)$`,
  'i'
);
function readOrganyls(text, count, parseName) {
  const words = text.split(/,\s+|\s+e\s+/),
    found = [];
  for (const word of words) {
    const [, places, own] = PLACES.exec(word) ?? [null, null, word],
      spelled = normalizedOxoacidText(own),
      read = readOrganylWord(spelled, parseName);
    if (!read || (!places && words.length > 1)) return null;
    const cited = places?.split(',');
    if (cited ? cited.length !== read.length : read.length % count) return null;
    read.forEach(({ prefix }, k) => {
      const [, letters, primes] = /^([a-z]+)(′*)$/i.exec(cited?.[k] ?? '') ?? [];
      found.push({
        ...{ prefix, word: spelled },
        unit: cited ? primes.length : k % count,
        key: letters ? groupOfLetters(letters) : null
      });
    });
  }
  return found;
}
