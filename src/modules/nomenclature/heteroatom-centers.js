import {
  applyIUPACStereo,
  canBeStereogenic,
  cipGraphContext,
  cipTetraDescriptor,
  locatedStereodescriptors
} from './cip.js';
import { rethrowUnlessRefusal } from './errors.js';
import { withLoneCenter } from './name-composition.js';
/* P-93.2: the configuration of a nitrogen, phosphorus, arsenic, antimony, sulfur or selenium atom that belongs
   to a suffix or to an acid, and so has no locant: the descriptor is cited alone, before the name without it
   ((R)-N-benzil-N-metil-N-(prop-2-en-1-il)anilínio, (R)-4-nitrobenzeno-1-sulfinato de etila). The anion of
   an acid of phosphorus or sulfur is enclosed after it (P-93.2.4, P-93.2.5), as the descriptor is that of the whole
   anion: (S)-[fenil(metil)fosfinato] de metila, (S)-(benzenossulfonotioato) de O-metila; not a sulfinate (P-93.4.1).
   Both forms are read. Provided for one
   such atom, without other descriptors in front of the name. */
const CENTERS = new Set(['N', 'P', 'As', 'Sb', 'S', 'Se']);
// After a class word (ácido, amida), if there is one.
const CLASS_WORD = '((?:[a-zá]+ (?!de |e |N))?)';
const NAME_START = new RegExp(`^${CLASS_WORD}`),
  LONE_DESCRIPTOR = new RegExp(`^${CLASS_WORD}\\(([RS])\\)-(?=\\S)`),
  OWN_DESCRIPTORS = new RegExp(`^${CLASS_WORD}\\([^)]*[RSrsEZ]\\)-`);
const ENCLOSED_ANION = /^(?!\S*sulfinato )\S*(?:fosf|sulf|ars|estib)[a-z]*ato(?= de )/;
/* The enclosed anion that begins at `start`: the index of its closing mark, or -1. */
export function endOfEnclosedAnion(text, start) {
  let depth = 0;
  for (let i = start; i < text.length; i++) {
    if ('([{'.includes(text[i])) depth++;
    else if (')]}'.includes(text[i])) depth--;
    if (!depth)
      return i > start && /[ai]to$/.test(text.slice(start, i)) && /^(?: |$)/.test(text.slice(i + 1)) ? i : -1;
  }
  return -1;
}
function withoutMarks(name) {
  const start = LONE_DESCRIPTOR.exec(name)[0].length,
    end = endOfEnclosedAnion(name, start);
  return end < 0 ? name : name.slice(0, start) + name.slice(start + 1, end) + name.slice(end + 1);
}
/* `enclose` puts the marks of name-tree.js, which is not imported here: that would be a cycle. */
export function nameHeteroatomCenter(input, nameStructure, enclose) {
  const { atoms, bonds } = input,
    marked = atoms.flatMap((atom, i) => (atom.stereo && CENTERS.has(atom.el) ? [i] : []));
  // The descriptor belongs to one ion of a salt, not to the whole name.
  if (marked.length !== 1 || isSalt(atoms, bonds)) return null;
  const [center] = marked,
    at = new Map(atoms.map((atom, i) => [atom.id ?? i, i])),
    kind = cipTetraDescriptor(
      cipGraphContext({
        atoms,
        bonds: bonds.map(bond => ({ ...bond, a: at.get(bond.a), b: at.get(bond.b) }))
      }),
      center
    );
  if (kind !== 'R' && kind !== 'S') return null;
  const name = nameStructure({
    atoms: atoms.map((atom, i) => (i === center ? { ...atom, stereo: null } : atom)),
    bonds
  });
  // With descriptors of its own, the name would need one list of them all.
  if (!name || OWN_DESCRIPTORS.test(name)) return null;
  return name.replace(ENCLOSED_ANION, enclose).replace(NAME_START, `$1(${kind})-`);
}
function isSalt(atoms, bonds) {
  const reached = new Set([atoms[0].id ?? 0]);
  for (const from of reached)
    for (const { a, b } of bonds) {
      if (a === from) reached.add(b);
      if (b === from) reached.add(a);
    }
  return reached.size < atoms.length;
}
/* The inverse: undefined when the name does not begin so, null when the descriptor could be that of another atom
   or of none. */
export function readHeteroatomCenter(name, parseName) {
  const match = LONE_DESCRIPTOR.exec(name);
  if (!match) return undefined;
  const graph = parseName(withoutMarks(name).replace(LONE_DESCRIPTOR, '$1'));
  if (!graph) return null;
  const open = graph.atoms.flatMap((atom, i) => (!atom.stereo && canBeStereogenic(graph, i) ? [i] : []));
  if (open.length !== 1 || !CENTERS.has(graph.atoms[open[0]].el)) return null;
  try {
    // In the structure read, which keeps what was recorded of the words of its name.
    const located = [...locatedStereodescriptors(graph), { kind: match[2], center: open[0] }];
    return withLoneCenter(applyIUPACStereo(graph, [], 0, false, located), open[0]);
  } catch (error) {
    rethrowUnlessRefusal(error);
    return null;
  }
}
