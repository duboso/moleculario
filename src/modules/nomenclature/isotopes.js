import { EL } from '../elements.js';
import { hydrogensOf } from '../chemistry.js';
import { fusedTemplateNamed } from './fused-rings.js';
import { parentAtomAt, recordedPrefixes, substitutiveOrigin } from './graph-builder.js';
import { applyIUPACStereo, cipDoubleDescriptor, cipGraphContext, cipTetraDescriptor } from './cip.js';
import { rethrowUnlessRefusal } from './errors.js';
import { isotopicName } from './name-composition.js';
import { anionName, citeLocant, internalSpelling, readLocant } from './lexicon.js';
import { norm } from '../constants.js';
import { withIsotopes } from './name-tree.js';
import { renderSubstitutiveName, renderSubstitutiveNameParts } from './render.js';
import { parentIsVertexTransitive } from './numbering.js';
import { IUPAC_N_SUBSTITUTABLE_SUFFIX_KINDS } from './suffixes.js';
import { correspondencesOfNamedGraphs } from './verification.js';
/* Isotopically substituted compounds (P-82): the name of the unmodified compound with a descriptor before
   each part that holds modified atoms, (2-²H₁)etan-1-ol, 1-fenil(1,2-¹³C₂)etan-1-ona, (²H₃)metoxibenzeno.

   The name of the unmodified compound is read back into its description (graph-builder.js); its descriptors
   are added to the prefix nodes, the parent and the suffix, and it is written again. Of the numberings the
   unmodified compound admits, which are the correspondences between the drawing and the structure read, the
   one with the lowest locants for the modified atoms is taken (P-82.5.2). */

/* ---------------------------------------------------------------- descriptors */

const SUPERSCRIPTS = '⁰¹²³⁴⁵⁶⁷⁸⁹',
  SUBSCRIPTS = '₀₁₂₃₄₅₆₇₈₉';
const inDigits = (number, digits) => String(number).replace(/\d/g, digit => digits[digit]),
  fromDigits = text =>
    text.replace(/[⁰¹²³⁴⁵⁶⁷⁸⁹₀₁₂₃₄₅₆₇₈₉]/g, letter =>
      String(Math.max(SUPERSCRIPTS.indexOf(letter), SUBSCRIPTS.indexOf(letter)))
    );
const LOCANT = `(?:\\d+[a-n]?|N|O)`,
  ITEM = `(?:${LOCANT}(?:,${LOCANT})*-)?(?:[${SUPERSCRIPTS}]+|\\^\\d+)[A-Z][a-z]?[\\d${SUBSCRIPTS}]*`,
  DESCRIPTOR = new RegExp(`\\((${ITEM}(?:,${ITEM})*)\\)`, 'g');
/* The descriptors of a name in any letter case, as in the spelling name-parts.js compares. */
export const isotopeDescriptorsIn = text => [...text.matchAll(new RegExp(DESCRIPTOR.source, 'gi'))];
export const hasIsotopeDescriptor = name => name.search(DESCRIPTOR) >= 0;

/* The text of a descriptor from its nuclides, [{el, mass, locants, count}]: in alphabetical order, then in
   that of the mass numbers (P-82.3); `count` is null when it is not cited. */
const descriptorText = nuclides =>
  nuclides
    .sort((a, b) => a.el.localeCompare(b.el) || a.mass - b.mass)
    .map(
      ({ el, mass, locants, count }) =>
        (locants.length ? citedLocants(locants).join(',') + '-' : '') +
        inDigits(mass, SUPERSCRIPTS) +
        el +
        (count === null ? '' : inDigits(count, SUBSCRIPTS))
    )
    .join(',');
/* A letter is cited once, (N-²H₂)anilina; a numeral for each nuclide, (2,2-²H₂)etil. */
function citedLocants(locants) {
  return locants
    .filter((loc, k) => typeof loc === 'number' || locants.indexOf(loc) === k)
    .map(loc => citeLocant(loc));
}
function readDescriptor(text) {
  return Array.from(text.matchAll(new RegExp(ITEM, 'g')), ([item]) => {
    const [, locants, mass, el, count] = /^(?:(.*)-)?([⁰¹²³⁴⁵⁶⁷⁸⁹]+|\^\d+)([A-Z][a-z]?)(.*)$/.exec(item);
    return {
      el,
      mass: +fromDigits(mass.replace('^', '')),
      locants: locants ? locants.split(',').map(loc => (/^\d/.test(loc) ? readLocant(loc) : loc)) : [],
      count: count ? +fromDigits(count) : null
    };
  });
}

/* ---------------------------------------------------------------- generator */

/* The structure without its isotopes, by indices, and what they modified: {graph, modified: Map atom →
   [{el, mass}]}, a hydrogen isotope on the atom that bears it; null for a form that is not named. */
function unmodified(input) {
  const index = new Map(input.atoms.map((atom, i) => [atom.id ?? i, i])),
    bonds = input.bonds.map(bond => ({ ...bond, a: index.get(bond.a), b: index.get(bond.b) })),
    removed = new Set(),
    modified = new Map(),
    add = (atom, nuclide) => modified.set(atom, [...(modified.get(atom) ?? []), nuclide]);
  for (const [i, { el, isotope, q }] of input.atoms.entries()) {
    if (!isotope) continue;
    if (el !== 'H') {
      add(i, { el, mass: isotope });
      continue;
    }
    const own = bonds.filter(bond => bond.a === i || bond.b === i),
      host = own.length === 1 ? own[0].a + own[0].b - i : -1;
    if (host < 0 || q || input.atoms[host].el === 'H') return null;
    add(host, { el, mass: isotope });
    removed.add(i);
  }
  if (!modified.size) return null;
  const kept = input.atoms.map((_, i) => i).filter(i => !removed.has(i)),
    place = new Map(kept.map((i, k) => [i, k])),
    hydrogensAt = i =>
      (modified.get(i) ?? []).filter(({ el }) => el === 'H').length +
      hydrogensOf(
        input.atoms[i],
        bonds.reduce((sum, bond) => sum + (bond.a === i || bond.b === i ? bond.o : 0), 0)
      );
  const atoms = kept.map(i => {
    const atom = { ...input.atoms[i], id: place.get(i) };
    delete atom.isotope;
    if (Number.isInteger(atom.hx)) atom.hx += (modified.get(i) ?? []).filter(({ el }) => el === 'H').length;
    if (atom.stereo) {
      // A centre that exists only by its isotopes is none here.
      if (hydrogensAt(i) > 1) {
        atom.stereo = null;
        return atom;
      }
      atom.stereo = {
        ...atom.stereo,
        refs: atom.stereo.refs.map(ref => {
          const at = index.has(ref) ? index.get(ref) : ref;
          return at === null || removed.has(at) ? null : place.get(at);
        })
      };
    }
    return atom;
  });
  return {
    source: {
      atoms: input.atoms.map((atom, i) => ({
        ...atom,
        id: i,
        ...(atom.stereo && {
          stereo: {
            ...atom.stereo,
            refs: atom.stereo.refs.map(ref => (index.has(ref) ? index.get(ref) : ref))
          }
        })
      })),
      bonds: bonds.map(bond => ({
        ...bond,
        dirFrom: bond.dirFrom === undefined ? undefined : index.get(bond.dirFrom)
      }))
    },
    kept,
    graph: {
      atoms,
      bonds: bonds
        .filter(bond => !removed.has(bond.a) && !removed.has(bond.b))
        .map(bond => ({
          ...bond,
          a: place.get(bond.a),
          b: place.get(bond.b),
          dirFrom: bond.dirFrom === undefined ? undefined : place.get(index.get(bond.dirFrom))
        }))
    },
    modified: new Map([...modified].map(([atom, nuclides]) => [place.get(atom), nuclides]))
  };
}

/* P-82.4.1: the descriptors of the configurations that only the isotopes make, [{kind, atoms}]. */
function isotopicStereo({ source, graph, kept }) {
  const whole = cipGraphContext(source),
    plain = cipGraphContext(graph),
    found = [];
  graph.atoms.forEach((atom, i) => {
    const kind = cipTetraDescriptor(whole, kept[i]);
    if (kind && !cipTetraDescriptor(plain, i)) found.push({ kind, atoms: [i] });
  });
  for (const bond of source.bonds) {
    const ends = [bond.a, bond.b].map(atom => kept.indexOf(atom));
    if (bond.o !== 2 || ends.includes(-1)) continue;
    const kind = cipDoubleDescriptor(whole, bond),
      same = graph.bonds.find(({ a, b }) => ends.includes(a) && ends.includes(b));
    if (kind && !cipDoubleDescriptor(plain, same)) found.push({ kind, atoms: ends });
  }
  return found;
}

/* The descriptor of a part of a name, {text, locants (of each nuclide), nuclides}, from its atoms and the
   nuclides on them; '' without any, null when it cannot be written. `locantOf` gives the locant of an atom,
   or null; `bare`: the part has no other prefix or suffix, and its unmodified name no locant; `equivalent`: nor
   would it have one with a single substituent, on any of its atoms. */
function describePart(atoms, { nuclidesAt, hydrogensAt, elementAt, locantOf, bare, equivalent = false }) {
  const found = new Map();
  for (const atom of atoms)
    for (const nuclide of nuclidesAt(atom)) {
      const key = nuclide.el + nuclide.mass;
      if (!found.has(key)) found.set(key, { ...nuclide, hosts: [] });
      found.get(key).hosts.push(atom);
    }
  if (!found.size) return { text: '', locants: [] };
  const items = [],
    cited = [],
    // P-82.6.1.1: (²H₁)benzeno, (¹⁴C₁)ciclo-hexano, as in bromobenzeno.
    lone = equivalent && [...found.values()].reduce((sum, { hosts }) => sum + hosts.length, 0) === 1;
  for (const { el, mass, hosts } of found.values()) {
    const available =
        el === 'H' ? atoms.filter(atom => hydrogensAt(atom)) : atoms.filter(atom => elementAt(atom) === el),
      total = el === 'H' ? available.reduce((sum, atom) => sum + hydrogensAt(atom), 0) : available.length,
      // P-82.6.1: no locants on the only atom of an element, nor when every position is modified alike.
      implied =
        (bare && (total === hosts.length || available.length === 1)) ||
        (el !== 'H' && el !== 'C' && total === 1) ||
        atoms.length === 1 ||
        lone,
      locants = hosts.map(locantOf);
    if (!implied && locants.some(loc => loc === null)) return null;
    // P-82.2.1: the number is cited, even one, where several atoms could be modified.
    const several = hosts.length > 1 || lone || (el === 'H' && hydrogensAt(hosts[0]) > 1);
    items.push({
      el,
      mass,
      locants: implied ? [] : locants.sort(compareLocants),
      count: several ? hosts.length : null
    });
    cited.push(...locants.filter(loc => typeof loc === 'number').map(loc => ({ loc, el, mass })));
  }
  return { text: descriptorText(items), locants: cited };
}
const compareLocants = (a, b) =>
  typeof a === typeof b
    ? typeof a === 'number'
      ? a - b
      : a.localeCompare(b)
    : typeof a === 'number'
      ? 1
      : -1;

/* The node of a prefix as it was added (an instance of graph-builder.js), with the descriptors of its atoms
   and those of the prefixes on it; null when they cannot be written. */
function modifiedPrefix(instance, context) {
  const { prefix, atoms, children, locate } = instance;
  if (!atoms.some(atom => context.nuclidesAt(atom).length)) return prefix;
  let failed = false,
    next = 0;
  const replaced = value => {
    if (Array.isArray(value)) return value.map(replaced);
    if (!value || typeof value !== 'object') return value;
    if (typeof value.text === 'string' && value.kind) {
      const child = children[next++];
      if (child?.prefix !== value) return ((failed = true), value);
      const node = modifiedPrefix(child, context);
      if (!node) failed = true;
      return node;
    }
    return value.prefix ? { ...value, prefix: replaced(value.prefix) } : value;
  };
  const node = Object.fromEntries(Object.entries(prefix).map(([field, value]) => [field, replaced(value)]));
  if (failed || next !== children.length) return null;
  const inner = new Set(children.flatMap(child => child.atoms)),
    own = atoms.filter(atom => !inner.has(atom)),
    locantOf = atom => (locate ? locantIn(prefix, locate, atom) : null),
    part = describePart(own, { ...context, locantOf, bare: !children.length });
  if (!part) return null;
  context.nested.push(...part.locants);
  return withIsotopes(node, part.text);
}
function locantIn(prefix, locate, atom) {
  const locants = prefix.fused
    ? fusedTemplateNamed(prefix.fused.name).locants
    : Array.from(
        {
          length: prefix.length ?? prefix.size ?? prefix.hetero?.elements.length ?? prefix.system?.size ?? 0
        },
        (_, k) => k + 1
      );
  return locants.find(loc => locate(loc) === atom) ?? null;
}

function isConnected({ atoms, bonds }) {
  const neighbours = new Map(atoms.map((atom, i) => [atom.id ?? i, []]));
  for (const { a, b } of bonds) {
    neighbours.get(a).push(b);
    neighbours.get(b).push(a);
  }
  const [first] = neighbours.keys(),
    seen = new Set([first]);
  for (const atom of seen) for (const next of neighbours.get(atom)) seen.add(next);
  return seen.size === atoms.length;
}
const CORRESPONDENCE_LIMIT = 2000;
/* The name of a structure with isotopes; undefined for one without them, null when it is not named. `namers` are the
   ways to name the unmodified compound, in order of preference: units multiplied in its name that are not modified
   alike are expressed separately (P-82.2.2), in the next of them. */
export function nameIsotopic(input, namers, parseName) {
  // The ions of a salt are named each by itself.
  if (!input.atoms.some(atom => atom.isotope) || !isConnected(input)) return undefined;
  const plain = unmodified(input);
  if (!plain) return null;
  for (const nameUnmodified of namers) {
    const unmodifiedName = nameUnmodified(plain.graph),
      name = unmodifiedName && nameModified(plain, unmodifiedName, parseName);
    if (name) return name;
  }
  return null;
}
function nameModified(plain, name, parseName) {
  const graph = parseName(name);
  if (!graph) return null;
  const stereo = isotopicStereo(plain);
  const correspondences = correspondencesOfNamedGraphs(plain.graph, graph, CORRESPONDENCE_LIMIT);
  if (!correspondences.length || correspondences.length === CORRESPONDENCE_LIMIT) return null;
  const heavyBonds = i =>
      graph.bonds.reduce((sum, bond) => sum + (bond.a === i || bond.b === i ? bond.o : 0), 0),
    counts = graph.atoms.map((atom, i) => hydrogensOf(atom, heavyBonds(i)));
  let best = null;
  const tried = new Set();
  for (const correspondence of correspondences) {
    const nuclides = new Map([...plain.modified].map(([atom, list]) => [correspondence[atom], list])),
      signature = JSON.stringify([...nuclides].sort((a, b) => a[0] - b[0]));
    if (tried.has(signature)) continue;
    tried.add(signature);
    const found = nameWithNuclides(name, graph, {
      nuclidesAt: atom => nuclides.get(atom) ?? [],
      hydrogensAt: atom => counts[atom],
      elementAt: atom => graph.atoms[atom].el,
      nested: [],
      stereo: stereo.map(({ kind, atoms }) => ({ kind, atoms: atoms.map(atom => correspondence[atom]) }))
    });
    if (found && (!best || compareChoices(found, best) < 0)) best = found;
  }
  return best?.name ?? null;
}
/* P-82.5.2: the lowest locants for the modified atoms and groups together, then for the nuclides of higher
   atomic number, then of higher mass number. */
function compareChoices(a, b) {
  const lists = ({ locants }) => [
      locants.map(({ loc }) => loc).sort((x, y) => x - y),
      [...locants]
        .sort((x, y) => EL[y.el].z - EL[x.el].z || y.mass - x.mass || x.loc - y.loc)
        .map(({ loc }) => loc)
    ],
    compare = (x, y) => {
      for (let k = 0; k < Math.max(x.length, y.length); k++)
        if (x[k] !== y[k]) return (x[k] ?? Infinity) - (y[k] ?? Infinity);
      return 0;
    },
    [ownA, ownB] = [lists(a), lists(b)];
  return (
    compare(ownA[0], ownB[0]) ||
    compare(ownA[1], ownB[1]) ||
    compare(
      a.nested.sort((x, y) => x - y),
      b.nested.sort((x, y) => x - y)
    ) ||
    (a.name < b.name ? -1 : a.name > b.name ? 1 : 0)
  );
}
/* The atoms of the parent hydride and those the suffix adds to it, of the parts recorded (graph-builder.js):
   the carbon atom of a chain that ends in an acid is of the parent. */
function ownAtoms(graph, atoms) {
  const inParent = new Set(atoms.parent),
    inSuffix = new Set(atoms.suffix),
    added = new Set(recordedPrefixes(graph).instances.flatMap(item => item.atoms)),
    own = graph.atoms.map((_, i) => i).filter(i => graph.atoms[i].el !== 'H' && !added.has(i));
  return {
    parentAtoms: own.filter(i => inParent.has(i) || !inSuffix.has(i)),
    suffixAtoms: own.filter(i => inSuffix.has(i) && !inParent.has(i))
  };
}
/* Whether a parent hydride without a suffix is a chain of two atoms or a monocycle whose atoms are equivalent. */
function hasEquivalentAtoms({ parent, suffix }) {
  const { length, cyclic, doubles, triples, aromatic, dehydro } = parent;
  return (
    !suffix.kind &&
    !dehydro?.length &&
    length > 1 &&
    !['hetero', 'fused', 'system', 'assembly', 'phane', 'mononuclear'].some(field => parent[field]) &&
    (!parent.heteroChain || length === 2) &&
    (aromatic || parentIsVertexTransitive(length, cyclic, doubles, triples, []))
  );
}
function nameWithNuclides(name, graph, context) {
  const heavy = graph.atoms.map((_, i) => i).filter(i => graph.atoms[i].el !== 'H'),
    origin = substitutiveOrigin(graph);
  // Água, amônia: a name of one atom.
  if (heavy.length === 1 && !origin) {
    const part = describePart(heavy, { ...context, locantOf: () => null, bare: true });
    return part && { name: `(${part.text})${name}`, locants: [], nested: [] };
  }
  if (!origin || origin.atoms.oxide.length) return null;
  const { description, atoms } = origin,
    written = renderSubstitutiveNameParts(description);
  if (written?.name !== name) return null;
  const { parent, suffix } = description,
    locants = [],
    instances = [...recordedPrefixes(graph).instances],
    // The prefix added for an entry of the description, with its descriptors.
    rebuild = (entry, at = null) => {
      const k = instances.findIndex(item => item.prefix === entry.prefix && (at === null || item.at === at));
      if (k < 0) throw new Error('Prefixo sem átomos: ' + entry.prefix.text);
      const [instance] = instances.splice(k, 1),
        prefix = modifiedPrefix(instance, context);
      if (prefix && prefix !== entry.prefix && typeof entry.loc === 'number')
        for (const atom of instance.atoms)
          for (const { el, mass } of context.nuclidesAt(atom)) locants.push({ loc: entry.loc, el, mass });
      return prefix && { ...entry, prefix };
    };
  const prefixes = description.prefixes.map(entry => rebuild(entry, parentAtomAt(graph, entry.loc))),
    nitrogenPrefixes = suffix.nitrogenPrefixes.map(entry => rebuild(entry)),
    esterOrganyls = suffix.esterOrganyls.map(entry => rebuild(entry));
  if ([...prefixes, ...nitrogenPrefixes, ...esterOrganyls].includes(null)) return null;
  const { parentAtoms, suffixAtoms } = ownAtoms(graph, atoms),
    inSuffix = new Set(suffixAtoms),
    whole = written.spans.some(span => span.part === 'whole'),
    shape = parent.fused || parent.system ? parent : { length: parent.length },
    parentLocant = atom => locantIn(shape, loc => parentAtomAt(graph, loc), atom),
    modifiedSuffix = suffixAtoms.filter(atom => context.nuclidesAt(atom).length),
    nitrogenous = IUPAC_N_SUBSTITUTABLE_SUFFIX_KINDS.includes(suffix.kind);
  let parentUnit = parentAtoms,
    suffixText = '';
  if (modifiedSuffix.length) {
    // One suffix group only: the descriptor does not say which of several.
    if (suffix.locants.length > 1) return null;
    const onlyHydrogen = modifiedSuffix.every(atom => context.nuclidesAt(atom).every(({ el }) => el === 'H')),
      nitrogens = suffixAtoms.filter(atom => graph.atoms[atom].el === 'N'),
      lettered = nitrogenous
        ? nitrogens.length === 1 && modifiedSuffix.every(atom => atom === nitrogens[0])
        : whole && onlyHydrogen && modifiedSuffix.every(atom => graph.atoms[atom].el === 'O');
    // P-82.2.5: (N-²H₁)acetamida; in the retained names, (O-²H)acético.
    if (lettered) parentUnit = [...parentAtoms, ...modifiedSuffix];
    else {
      const part = describePart(suffixAtoms, { ...context, locantOf: () => null, bare: true });
      // Which of the two oxygen atoms of an acid it is has no locant here.
      if (!part) return null;
      suffixText = part.text;
    }
  }
  const part = describePart(parentUnit, {
    ...context,
    equivalent: !prefixes.length && hasEquivalentAtoms(description),
    locantOf: atom => (inSuffix.has(atom) ? graph.atoms[atom].el : parentLocant(atom)),
    bare:
      !/\d/.test(name) &&
      !prefixes.length &&
      // (2-²H₁)acético, but (²H₃)acetonitrila: the suffix hydrogens of a retained name count.
      !(
        whole &&
        suffixAtoms.some(atom => context.hydrogensAt(atom)) &&
        parentUnit.length === parentAtoms.length
      )
  });
  if (!part) return null;
  // P-82.2.3: a hydro position with both hydrogen atoms modified has modified hydro prefixes.
  const hydro = (parent.fused ?? parent.hetero ?? parent.assembly)?.hydro ?? [];
  if (
    hydro.some(loc => context.nuclidesAt(parentAtomAt(graph, loc)).filter(({ el }) => el === 'H').length > 1)
  )
    return null;
  locants.push(...part.locants);
  const stereo = [...description.stereo];
  for (const { kind, atoms } of context.stereo) {
    const cited = atoms.map(parentLocant);
    if (cited.includes(null)) return null;
    stereo.push({ kind, loc: Math.min(...cited) });
  }
  stereo.sort((a, b) => a.loc - b.loc);
  const text = renderSubstitutiveName({
    ...description,
    stereo,
    prefixes,
    suffix: { ...suffix, nitrogenPrefixes, esterOrganyls },
    isotopes: { parent: part.text, suffix: suffixText }
  });
  return text && { name: text, locants, nested: context.nested.map(({ loc }) => loc) };
}

/* ---------------------------------------------------------------- reader */

/* A descriptor stands in the name as one private-use character, always the same for the same text, so that
   the prefixes read with it can be remembered (remember.js). */
const TOKEN_START = 0xf000,
  TOKEN_COUNT = 0x800,
  TOKENS = new Map(),
  TEXTS = [];
function tokenOf(text) {
  if (!TOKENS.has(text)) {
    if (TEXTS.length === TOKEN_COUNT) return null;
    TOKENS.set(text, String.fromCharCode(TOKEN_START + TEXTS.length));
    TEXTS.push(text);
  }
  return TOKENS.get(text);
}
const TOKEN = /[\uF000-\uF7FF]/;
export const hasIsotopeToken = text => TOKEN.test(text);
const letters = text => internalSpelling(norm(text)).replace(/[^a-z]/g, '');

/* The structure of a name with isotope descriptors, null when it is not read. */
export function readIsotopicName(name, parseName) {
  let refused = false;
  const text = name.replace(DESCRIPTOR, (_, descriptor) => {
    const token = tokenOf(descriptorText(readDescriptor(descriptor)));
    if (!token) refused = true;
    return token ?? '';
  });
  if (refused) return null;
  const places = [];
  for (let k = 0, depth = 0; k < text.length; k++) {
    if ('([{'.includes(text[k])) depth++;
    else if (')]}'.includes(text[k])) depth--;
    else if (!depth && TOKEN.test(text[k])) places.push(k);
  }
  const total = Array.from(text).filter(letter => TOKEN.test(letter)).length;
  // Which of the descriptors out of any prefix are of the parent and of its suffix: first none, then one,
  // then two that follow each other.
  const choices = [[], ...places.map(k => [k]), ...places.slice(1).map((k, i) => [places[i], k])];
  for (const own of choices) {
    const stripped = withoutLetters(text, own),
      configured = attempt(() => parseName(stripped)),
      descriptors = configured ? null : LEADING_DESCRIPTORS.exec(stripped),
      graph =
        configured ?? (descriptors && attempt(() => parseName(stripped.replace(LEADING_DESCRIPTORS, '$1'))));
    if (!graph) continue;
    const pending = recordedPrefixes(graph).isotopes;
    const inPrefixes = Array.from(text).filter((letter, k) => TOKEN.test(letter) && !own.includes(k));
    if (
      pending.length < total - own.length ||
      new Set(pending.map(item => item.text)).size !== new Set(inPrefixes).size
    )
      continue;
    const units = pending.map(item => ({ ...item }));
    if (own.length && !addOwnUnits(graph, text, own, units)) continue;
    const stereo = descriptors ? locatedStereo(graph, descriptors[2]) : [];
    if (!stereo || !applyIsotopes(graph, units)) continue;
    const tokens = Array.from(text).flatMap((letter, k) => (TOKEN.test(letter) ? [k] : [])),
      ownText = role => units.find(unit => unit.role === role)?.text ?? '';
    return isotopicName(applyIUPACStereo({ ...graph }, [], 0, false, stereo), {
      graph,
      own: own.map(k => tokens.indexOf(k)),
      isotopes: { parent: ownText('parent'), suffix: ownText('suffix') },
      stereo: stereo.map(({ kind, loc }) => ({ kind, loc })),
      units
    });
  }
  return null;
}
/* A configuration that only the isotopes make is given to the structure that has them. */
// Without compound locants, which are refused here.
const LEADING_DESCRIPTORS = /^((?:[áa]cido )?)\(((?:\d+[a-n]?[RSEZrs])(?:,\d+[a-n]?[RSEZrs])*)\)-/;
function attempt(read) {
  try {
    return read();
  } catch (error) {
    rethrowUnlessRefusal(error);
    return null;
  }
}
function locatedStereo(graph, text) {
  const items = text.split(',').map(item => {
    const kind = item.at(-1),
      loc = readLocant(item.slice(0, -1)),
      atom = parentAtomAt(graph, loc);
    return 'EZ'.includes(kind)
      ? { kind, loc, bond: [atom, parentAtomAt(graph, loc + 1)] }
      : { kind, loc, center: atom };
  });
  return items.some(({ center, bond }) => (bond ?? [center]).includes(-1)) ? null : items;
}
const withoutLetters = (text, places) =>
  Array.from(text)
    .filter((_, k) => !places.includes(k))
    .join('')
    // "(¹⁵N)-1H-indol": the hyphen of a descriptor goes with it.
    .replace(/^-/, '');
const textOf = token => TEXTS[token.charCodeAt(0) - TOKEN_START];
/* The units of the descriptors `own` of a name, on the parent and the suffix of the structure read, by what
   follows each of them; false when they are elsewhere. */
function addOwnUnits(graph, text, own, units) {
  const origin = substitutiveOrigin(graph),
    heavy = graph.atoms.map((_, i) => i).filter(i => graph.atoms[i].el !== 'H');
  if (!origin) {
    if (heavy.length !== 1 || own.length > 1) return false;
    units.push({ text: textOf(text[own[0]]), role: 'parent', atoms: heavy, locate: null });
    return true;
  }
  const { description, atoms } = origin,
    { parentAtoms, suffixAtoms } = ownAtoms(graph, atoms),
    plainDescription = {
      ...description,
      prefixes: [],
      stereo: [],
      suffix: { ...description.suffix, nitrogenPrefixes: [], esterOrganyls: [], oxides: [] }
    },
    bare = renderSubstitutiveNameParts(plainDescription);
  if (!bare) return false;
  // As a retained name (ácido benzoico) and as a systematic one, the suffix apart (benzenocarboxílico).
  const MARK = '\uF8FF',
    systematic = renderSubstitutiveName({ ...plainDescription, isotopes: { parent: '', suffix: MARK } }),
    ester = description.suffix.esterOrganyls.length,
    formOf = name => (ester ? anionName(name) : name),
    after = [bare.name, systematic?.replace(`(${MARK})`, '')]
      .filter(Boolean)
      .map(name => letters(formOf(name.replace(/^ácido /, '')))),
    unhydro = after.map(form => form.replace(/^(?:[a-z]+?hidro)+/, '')),
    suffixes = systematic?.includes(MARK) ? [letters(formOf(systematic.split(`(${MARK})`)[1]))] : [];
  for (const place of own) {
    const rest = letters(
      withoutLetters(text.slice(place + 1).split(/\s/)[0], []).replace(/[\uF000-\uF7FF]/g, '')
    );
    const kept = value => value && (rest === value || rest === 'h' + value || 'h' + rest === value);
    if (after.some(kept) || unhydro.some(kept))
      units.push({
        text: textOf(text[place]),
        role: 'parent',
        atoms: [...parentAtoms, ...suffixAtoms],
        locate: loc => parentAtomAt(graph, loc),
        parentAtoms,
        equivalent: !description.prefixes.length && hasEquivalentAtoms(description)
      });
    else if (suffixes.some(form => form && rest === form))
      units.push({ text: textOf(text[place]), role: 'suffix', atoms: suffixAtoms, locate: null });
    else return false;
  }
  return true;
}
/* Puts the nuclides of the descriptors in the structure, recorded in each unit: `modified`, [{host, atom}], the atom
   that is the nuclide and the one named that it is or that bears it. False when one does not say where. */
function applyIsotopes(graph, units) {
  const free = i =>
    hydrogensOf(
      graph.atoms[i],
      graph.bonds.reduce((sum, bond) => sum + (bond.a === i || bond.b === i ? bond.o : 0), 0)
    );
  for (const unit of units) {
    const { text, atoms, locate, parentAtoms = atoms, equivalent = false } = unit,
      nuclides = readDescriptor(text);
    unit.modified = [];
    for (const { el, mass, locants: cited, count } of nuclides) {
      // (N-²H₂): the letter is cited once.
      const locants =
        cited.length === 1 && typeof cited[0] === 'string' ? Array(count ?? 1).fill(cited[0]) : cited;
      let hosts;
      if (locants.length) {
        hosts = locants.map(loc =>
          typeof loc === 'number'
            ? (locate?.(loc) ?? -1)
            : (atoms.find(i => !parentAtoms.includes(i) && graph.atoms[i].el === loc && free(i)) ?? -1)
        );
      } else {
        const choose = own => {
          const available = own.filter(i => (el === 'H' ? free(i) : graph.atoms[i].el === el)),
            places = available.flatMap(i => Array(el === 'H' ? free(i) : 1).fill(i));
          return places.length === (count ?? 1) ||
            available.length === 1 ||
            (equivalent && count === 1 && nuclides.length === 1 && places.length)
            ? places.slice(0, count ?? 1)
            : null;
        };
        hosts = choose(atoms) ?? choose(parentAtoms);
        if (hosts?.length !== (count ?? 1)) return false;
      }
      for (const host of hosts) {
        const atom = graph.atoms[host];
        if (!atom) return false;
        if (el !== 'H') {
          if (atom.el !== el || atom.isotope) return false;
          atom.isotope = mass;
          unit.modified.push({ host, atom: host });
          continue;
        }
        if (!free(host)) return false;
        const hydrogen = graph.atoms.length;
        unit.modified.push({ host, atom: hydrogen });
        if (Number.isInteger(atom.hx)) atom.hx--;
        graph.atoms.push({ el: 'H', q: 0, x: 0, y: 0, isotope: mass });
        graph.bonds.push({ a: host, b: hydrogen, o: 1 });
        const implicit = atom.stereo?.refs.indexOf(null) ?? -1;
        if (implicit >= 0) atom.stereo.refs[implicit] = hydrogen;
      }
      if (count !== null && locants.length && count !== locants.length) return false;
    }
  }
  return true;
}
/* The descriptor that stands before the last part of a prefix, outside its enclosing marks: {text, before,
   after}, or null. */
export function isotopesInPrefix(text) {
  if (!TOKEN.test(text)) return null;
  let last = -1;
  for (let k = 0, depth = 0; k < text.length; k++) {
    if ('([{'.includes(text[k])) depth++;
    else if (')]}'.includes(text[k])) depth--;
    else if (!depth && TOKEN.test(text[k])) last = k;
  }
  return last < 0
    ? null
    : { text: textOf(text[last]), before: text.slice(0, last), after: text.slice(last + 1) };
}
