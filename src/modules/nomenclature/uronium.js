/* P-73.1.2.2: the uronium ions, the cations of isourea and of its chalcogen analogues, with a group on the
   chalcogen atom: N,N′-dimetil-O-feniluronio, S-metiltiouronio. The charge is shared by the two nitrogen
   atoms, whichever way it is drawn. The chalcogen and nitrogen atoms are outside rings and the ion has the
   only charge; its groups are neutral. Without a group on the chalcogen atom the hydron is one of urea,
   which is not provided. */
import { norm } from '../constants.js';
import {
  addNameAtom,
  addNameBond,
  addPrefix,
  completePrefixStereodescriptors,
  validateNamedGraph
} from './graph-builder.js';
import { internalSpelling, normalizeEnclosingMarks } from './lexicon.js';
import { protectStereodescriptors } from './stereodescriptors.js';
import { functionalName } from './name-composition.js';
import { citePrefix, comparePrefixNames } from './name-tree.js';
import { createMoleculeView } from './molecule-view.js';
import { heavyEdges } from './perception.js';
import { isRingAtom } from './ring-perception.js';
import { describeGroup } from './substituents.js';
import { parsePrefixNames } from './prefixes.js';

const PARENTS = Object.freeze({ O: 'uronio', S: 'tiouronio', Se: 'selenouronio', Te: 'telurouronio' });
/* The name of a uronium ion; undefined for another structure. */
export function nameUronium(input, namer) {
  if (input.atoms.filter(atom => atom.q).length !== 1) return undefined;
  const view = createMoleculeView(input);
  if (!view) return undefined;
  const { atoms, adj, heavy } = view,
    linked = atom => heavyEdges(atom, adj, atoms),
    cation = heavy.find(atom => atoms[atom].q),
    carbon = linked(cation).find(edge => edge.o === 2 && atoms[edge.i].el === 'C')?.i;
  if (atoms[cation].el !== 'N' || atoms[cation].q !== 1 || carbon === undefined) return undefined;
  const others = linked(carbon).filter(edge => edge.i !== cation),
    nitrogen = others.find(edge => edge.o === 1 && atoms[edge.i].el === 'N')?.i,
    chalcogen = others.find(edge => edge.o === 1 && PARENTS[atoms[edge.i].el])?.i;
  if (
    others.length !== 2 ||
    nitrogen === undefined ||
    chalcogen === undefined ||
    linked(chalcogen).length !== 2 ||
    [carbon, cation, nitrogen, chalcogen].some(atom => isRingAtom(atom, adj, atoms))
  )
    return undefined;
  const groupsOf = atom =>
      linked(atom)
        .filter(edge => edge.i !== carbon)
        .map(edge => (edge.o === 1 ? describeGroup(edge.i, atom, new Set([atom]), adj, atoms, namer) : null)),
    ends = [groupsOf(cation), groupsOf(nitrogen)],
    own = groupsOf(chalcogen);
  if (![...ends.flat(), ...own].every(prefix => prefix?.text)) return undefined;
  // The groups take the lowest locants, N before N′, then the first cited has the lowest.
  const [name] = [ends, [...ends].reverse()]
    .map(([first, second]) =>
      cite([
        ...first.map(prefix => ({ prefix, loc: 'N' })),
        ...second.map(prefix => ({ prefix, loc: 'N′' })),
        ...own.map(prefix => ({ prefix, loc: atoms[chalcogen].el }))
      ])
    )
    .sort((a, b) => a.key.localeCompare(b.key));
  return name.text === null ? undefined : name.text + PARENTS[atoms[chalcogen].el];
}
function cite(entries) {
  const grouped = new Map();
  for (const { prefix, loc } of entries)
    grouped.set(prefix.text, { prefix, locants: [...(grouped.get(prefix.text)?.locants ?? []), loc] });
  const cited = [...grouped.values()].sort((a, b) => comparePrefixNames(a.prefix.text, b.prefix.text)),
    parts = cited.map(({ prefix, locants }) => citePrefix(prefix, locants, false)),
    rank = locants => locants.map(loc => ({ N: 0, 'N′': 1 })[loc] ?? 2).join('');
  return {
    text: parts.every(Boolean) ? parts.join('-') : null,
    key:
      rank(entries.map(({ loc }) => loc).sort()) + '|' + cited.map(({ locants }) => rank(locants)).join(',')
  };
}
const LOCATED = /(^|-|,)(N′|N|O|Se|S|Te)(?=[,-])/gi;
const NAME = new RegExp(
  `^(.+?)(${Object.values(PARENTS)
    .sort((a, b) => b.length - a.length)
    .join('|')})$`
);
/* Name reader; undefined for another name. */
export function readUronium(source, parseName) {
  const text = normalizeEnclosingMarks(internalSpelling(norm(protectStereodescriptors(source.trim())))),
    [, groups, parent] = NAME.exec(text) ?? [];
  if (!parent) return undefined;
  const el = Object.keys(PARENTS).find(key => PARENTS[key] === parent),
    graph = { atoms: [], bonds: [] },
    carbon = addNameAtom(graph, 'C'),
    cation = addNameAtom(graph, 'N'),
    nitrogen = addNameAtom(graph, 'N'),
    chalcogen = addNameAtom(graph, el),
    // The locants as numbers for the prefix grammar: 1 the N, 2 the N′, 3 the chalcogen atom.
    places = { n: 1, 'n′': 2, [el.toLowerCase()]: 3 },
    targets = { 1: cation, 2: nitrogen, 3: chalcogen };
  let known = true;
  const numbered = groups.replace(LOCATED, (_, before, locant) => {
    const place = places[locant.toLowerCase()];
    if (!place) known = false;
    return before + place;
  });
  const prefixes = known && parsePrefixNames(numbered, parseName);
  if (!prefixes?.length || !prefixes.every(({ loc }) => targets[loc])) return undefined;
  addNameBond(graph, carbon, cation, 2);
  addNameBond(graph, carbon, nitrogen);
  addNameBond(graph, carbon, chalcogen);
  graph.atoms[cation].q = 1;
  for (const { loc, prefix } of prefixes) addPrefix(graph, targets[loc], prefix, parseName);
  return functionalName(completePrefixStereodescriptors(validateNamedGraph(graph)));
}
