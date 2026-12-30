/* The names made of other names: a salt of its ions, a multiplicative name of its units and central
   group, an anhydride of its acids. Their readers record here which words they read and the atoms
   each one gave, for the parts of the name (name-parts.js).

   A piece is {text, atoms} (a word that is one part: "anidrido", "sodio", a central group) or
   {text, copies: [{graph, atomOf}]}: a word read as a name of its own, `graph` its structure and
   atomOf(i) the atom of the whole structure its atom i became (undefined when it was left out);
   several copies when the name multiplies it; `form`, when that structure has the name of another form of the
   word (metoxila, of metoxílio). A piece with atoms may have a word inside it that is
   divided further, `inside` {text, copies}: the central group between its locants and marks. With
   `organyls` (as the graph builder records them), the text is the name of the acid of an ester, and the
   name has that of its anion, up to " de ", then those groups. The
   pieces are in the order of the name. */
const PIECES = new WeakMap();
/* Records the pieces of the name `graph` was read from; returns the graph. */
export function composedOf(graph, pieces) {
  if (graph) PIECES.set(graph, pieces);
  return graph;
}
/* The names of the acids of one central atom, or of a chain of them, and of what is made of them (diamida
   N¹,N¹-dimetilimidodicarbonimídica, dimetilcarbamato de metila), whose prefixes and organyl groups the
   graph builder records: `classes` has the atoms of each class word, in the order of the name. What is left
   after those is the acid, or another parent (dietilzinco); `suffix` {text, atoms}, the ending of the name that
   is a part of its own (metildissulfanol). */
const FUNCTIONAL = new WeakMap(),
  SUFFIXES = new WeakMap();
export function functionalName(graph, classes = [], suffix = null) {
  if (graph) {
    FUNCTIONAL.set(graph, classes);
    SUFFIXES.set(graph, suffix);
  }
  return graph;
}
export const suffixPartOf = graph => SUFFIXES.get(graph) ?? null;
export function classAtomsOf(graph) {
  return FUNCTIONAL.get(graph) ?? null;
}
/* A ring read without a substitutive description (oxaciclododecano), its atoms in locant order: `hydride` is
   {hetero: {elements}, length, cyclic, doubles, triples, stereo}, as in a description. */
const BARE_HYDRIDES = new WeakMap();
export function bareHydride(graph, hydride) {
  BARE_HYDRIDES.set(graph, hydride);
  return graph;
}
export function bareHydrideOf(graph) {
  return BARE_HYDRIDES.get(graph) ?? null;
}
/* P-93.2: the atom of a descriptor cited without a locant before a name read without it (heteroatom-centers.js). */
const LONE_CENTERS = new WeakMap();
export function withLoneCenter(graph, center) {
  LONE_CENTERS.set(graph, center);
  return graph;
}
export function loneCenterOf(graph) {
  return LONE_CENTERS.get(graph) ?? null;
}
/* A graph that is one prefix on an atom outside it: its name is an organyl word (2-nitroetila, radicals.js). */
const ORGANYL_WORDS = new WeakSet();
export function asOrganylWord(graph) {
  ORGANYL_WORDS.add(graph);
  return graph;
}
export const isOrganylWord = graph => ORGANYL_WORDS.has(graph);
/* P-82: a name with isotope descriptors (isotopes.js): `note` is {graph, own, isotopes, stereo, units}: the
   structure as read without the descriptors `own` (their places among all of the name), `isotopes` {parent, suffix}
   as in a description, `stereo` the configurations given only by the isotopes, and `units` [{text, role, modified:
   [{host, atom}]}], what each descriptor modified, `role` that of the parent and of the suffix. */
const ISOTOPIC = new WeakMap();
export function isotopicName(graph, note) {
  ISOTOPIC.set(graph, note);
  return graph;
}
export const isotopicNoteOf = graph => ISOTOPIC.get(graph) ?? null;
export function piecesOf(graph) {
  return PIECES.get(graph) ?? null;
}
/* The same structure, read from another form of its name: an amide from its acylamino prefix. */
export const readAs = (graph, text) => composedOf({ ...graph }, [{ text, copies: [copyAt(graph, 0)] }]);
/* The copy of a structure whose atoms begin at `offset` in the whole one. */
export const copyAt = (graph, offset) => ({ graph, atomOf: i => i + offset });
/* The suffix groups of a structure built from a name, [{loc, atoms}] in the order of their locants: the nitrogen
   prefixes with a superscript locant (N1, N′3) are attached through them. */
const SUFFIX_GROUPS = new WeakMap();
export function withSuffixGroups(graph, groups) {
  SUFFIX_GROUPS.set(graph, groups);
  return graph;
}
export const suffixGroupsOf = graph => SUFFIX_GROUPS.get(graph) ?? [];
/* The atoms of an element in them. */
export const suffixAtoms = (graph, element) =>
  suffixGroupsOf(graph).flatMap(group => group.atoms.filter(atom => graph.atoms[atom].el === element));
