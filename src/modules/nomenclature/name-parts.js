/* The parts of a name and the atoms each one names, to point at them in the drawing. The name is read
   back (parser.js): the reader knows which atoms it built for each part, the renderer where it
   wrote each part, and the equivalence of the two structures which atom of the drawing each one is.

   A name is painted letter by letter: {owner, parts}, where owner[i] is the part (index in `parts`)
   the letter i of the internal spelling belongs to, or −1. A part is {atoms, within}: `within`, the
   parts a longer one encloses. In "2-(3,5-dimetilfenil)", "3,5-dimetil" and "fenil" are parts, and
   the letters left, "2-(" and ")", are the whole prefix. */
import { endOfEnclosedAnion } from './heteroatom-centers.js';
import { resonanceForms } from './resonance-forms.js';
import { norm } from '../constants.js';
import { normalizeSpellings } from '../spellings.js';
import { NomenclatureError } from './errors.js';
import { fusedTemplateNamed } from './fused-rings.js';
import {
  assemblyBondAtoms,
  parentAtomAt,
  phaneNodeLocants,
  recordedPrefixes,
  substitutiveOrigin
} from './graph-builder.js';
import { amplificantTerm, citePhaneBond, phaneBondPositions } from './phanes.js';
import {
  IUPAC_COMPLEX_MULTIPLIERS,
  IUPAC_MULTIPLIERS,
  IUPAC_STEMS,
  bondLocantPositions,
  citeBondLocant,
  hydrogenPrefix,
  internalOrderPieces,
  internalSpelling,
  organylGroupName,
  citeComponentBond,
  componentBondPositions
} from './lexicon.js';
import { readWrittenStereodescriptors, restoreStereodescriptors } from './stereodescriptors.js';
import { isotopeDescriptorsIn } from './isotopes.js';
import {
  bareHydrideOf,
  classAtomsOf,
  isOrganylWord,
  isotopicNoteOf,
  loneCenterOf,
  piecesOf,
  suffixPartOf
} from './name-composition.js';
import { parseIUPACName } from './parser.js';
import { TERT_BUTYL_RADICAL } from './radicals.js';
import { acidAtomOfKind } from './suffixes.js';
import { replacementPrefix, replacementTerms } from './ring-system-hydrides.js';
import { renderSubstitutiveNameParts } from './render.js';
import { correspondenceOfNamedGraphs } from './verification.js';

/* The spelling in which two writings of a word are compared: internal, without letter case (the
   locant N inside a compound prefix is read in lower case) nor the kind of the enclosing marks. */
const comparable = text =>
  internalSpelling(norm(restoreStereodescriptors(text)))
    .replace(/[[{]/g, '(')
    .replace(/[\]}]/g, ')');
const ACID_WORD = /^(?:[^\s()]+-)?acido /;

const blank = length => new Array(length).fill(-1);
function paint(painting, start, end, part) {
  painting.owner.fill(part, start, end);
}
function addPart(painting, atoms, within = []) {
  return painting.parts.push({ atoms, within }) - 1;
}
/* Puts the painting of a word, read from the structure of `copies`, at the letter `at` of another;
   returns its parts. The copies were read from the same word: their atoms are in the same order. */
function embed(painting, at, inner, copies) {
  const offset = painting.parts.length;
  for (const part of inner.parts)
    painting.parts.push({
      atoms: copies.flatMap(({ atomOf }) => part.atoms.map(atomOf).filter(atom => atom !== undefined)),
      within: part.within.map(k => k + offset)
    });
  inner.owner.forEach((part, i) => {
    if (part >= 0) painting.owner[at + i] = part + offset;
  });
  return inner.parts.map((_, k) => k + offset);
}

/* ---------------------------------------------------------------- prefixes */

const LOCANTS =
  /(?:^|[-()])((?:n?′*[\d⁰¹²³⁴⁵⁶⁷⁸⁹]*[a-nᵃᵇᶜᵈᵉᶠᵍʰⁱʲᵏˡᵐⁿ]?′*|o|s|se|te)(?:,(?:n?′*[\d⁰¹²³⁴⁵⁶⁷⁸⁹]*[a-nᵃᵇᶜᵈᵉᶠᵍʰⁱʲᵏˡᵐⁿ]?′*|o|s|se|te))*-)$/;
/* The citation of the prefix `entry` in `text` (comparable spelling): its place with the locants,
   multiplying prefix and enclosing marks, {start, end}; null when it is not cited there, or
   undefined when more than one place could be it. The places in `taken` are of other prefixes. */
function citationOf(entry, text, taken) {
  const word = comparable(entry.node.text),
    multipliers =
      entry.count > 1 ? [IUPAC_COMPLEX_MULTIPLIERS[entry.count], IUPAC_MULTIPLIERS[entry.count]] : [''],
    found = [];
  for (let at = text.indexOf(word); at >= 0; at = text.indexOf(word, at + 1)) {
    let start = at,
      end = at + word.length;
    const enclosed = text[start - 1] === '(' && text[end] === ')';
    if (enclosed) [start, end] = [start - 1, end + 1];
    const multiplier = multipliers.find(item => item !== undefined && text.slice(0, start).endsWith(item));
    if (multiplier === undefined) continue;
    start -= multiplier.length;
    // A letter before it is of another word (etil in metil), unless marks separate them (P-16.5.1.3:
    // etil(metil)amino).
    if (!enclosed && /[a-z]/.test(text[start - 1] ?? '')) continue;
    const locants = LOCANTS.exec(text.slice(0, start));
    if (locants && locants[1] !== '-') start -= locants[1].length;
    if (taken.every(place => end <= place.start || start >= place.end)) found.push({ start, end });
  }
  return found.length === 1 ? found[0] : found.length ? undefined : null;
}
/* The prefixes cited in the text of another, with their places. A prefix whose name is not in the
   text was contracted into it (methyl in "metoxi", phenyl in "anilino"): those on it are looked
   for instead. */
function citedInside(entry, text, taken = []) {
  // The longest first: a short one may be cited again inside it (carboximetil in
  // {2-[bis(carboximetil)amino]etil}(carboximetil)amino).
  const children = [...entry.children.values()].sort((a, b) => b.node.text.length - a.node.text.length);
  for (const child of children) {
    const place = citationOf(child, text, taken);
    if (place) taken.push({ entry: child, ...place });
    else if (place === null) citedInside(child, text, taken);
  }
  return taken;
}
/* The spelling of a prefix in `text`: its own, or that of the radical of terc-butil. */
function prefixWord({ text: own }, text) {
  const systematic = organylGroupName(TERT_BUTYL_RADICAL);
  return comparable(own === 'tercbutil' && text.includes(systematic) ? systematic : own);
}
/* Paints the prefix `entry` cited at [start, end) of the name; returns its parts. */
function paintPrefix(painting, text, start, end, entry) {
  const word = prefixWord(entry.node, text.slice(start, end)),
    at = text.slice(start, end).lastIndexOf(word);
  // A prefix read as a name (4-clorobenzoil, of 4-chlorobenzoic acid) has the parts of that name.
  if (entry.copies.length && at >= 0) {
    const whole = addPart(painting, entry.atoms),
      inner = paintName(entry.copies[0].graph, word);
    paint(painting, start, end, whole);
    if (inner.parts.length > 1)
      painting.parts[whole].within = embed(painting, start + at, inner, entry.copies);
    return [whole, ...painting.parts[whole].within];
  }
  const inside = at < 0 ? [] : citedInside(entry, word),
    ring = at >= 0 && entry.positions.length ? dividedHydride(entry.node) : null,
    descriptors = at >= 0 ? descriptorsOf(entry, word) : [];
  inside.sort((a, b) => a.start - b.start);
  const overlapping = inside.some((item, k) => k && item.start < inside[k - 1].end);
  if ((!inside.length && !ring && !descriptors.length) || overlapping) {
    const only = addPart(painting, entry.atoms);
    paint(painting, start, end, only);
    return [only];
  }
  const bodyStart = start + at,
    // An organyl word ends in "a" (2-cloroetila), a radical in "la" too (metoxila).
    bodyEnd =
      bodyStart + word.length + /^(?:l?a)?(?![a-z])|/.exec(text.slice(bodyStart + word.length))[0].length,
    cited = new Set(inside.flatMap(item => item.entry.atoms)),
    ownAtoms = entry.atoms.filter(atom => !cited.has(atom)),
    whole = addPart(painting, entry.atoms);
  paint(painting, start, end, whole);
  if (ownAtoms.length) {
    const own = addPart(painting, ownAtoms);
    let from = bodyStart;
    for (const item of [...inside, { start: Infinity, end: Infinity }]) {
      const to = Math.min(bodyStart + item.start, bodyEnd),
        letters = /^-*(.*?)-*$/.exec(text.slice(from, to))[1];
      if (/[a-z\d]/.test(letters)) {
        const first = from + text.slice(from, to).indexOf(letters);
        paint(painting, first, first + letters.length, own);
        // The ring or chain is named after its prefixes.
        if (ring && to === bodyEnd)
          paintRingPrefix(painting, first, first + letters.length, entry, ring, own);
      }
      from = bodyStart + item.end;
    }
  }
  if (descriptors.length) {
    paint(painting, bodyStart, bodyStart + word.indexOf(')-') + 2, whole);
    let from = bodyStart + 1;
    for (const { length, atoms } of descriptors) {
      paint(painting, from, from + length, addPart(painting, atoms));
      from += length + 1;
    }
  }
  for (const item of inside)
    paintPrefix(painting, text, bodyStart + item.start, bodyStart + item.end, item.entry);
  // Every part added since is inside this one.
  painting.parts[whole].within = painting.parts.slice(whole + 1).map((_, k) => whole + 1 + k);
  return [whole, ...painting.parts[whole].within];
}
/* The stereodescriptors that begin the text of a prefix, "(1s,2r)-" (P-93.5), each with its length and
   atoms: the stereocentre, or those of the double bond. Those of a chain contracted into the prefix
   ((2s)-2-metilbutoxi) are cited there too. */
function descriptorsOf(entry, word) {
  const cited = readWrittenStereodescriptors(word)?.list.split(','),
    child = entry.children.get(entry.node.group),
    { node, positions, centers } =
      child?.node.stereo?.length && !word.includes(comparable(child.node.text)) ? child : entry,
    stereo = node.centerStereo ? [{ center: true }] : (node.stereo ?? []);
  if (!stereo.length || cited?.length !== stereo.length) return [];
  return stereo.map(({ loc, to, kind, center }, k) => {
    const locants =
      to !== undefined
        ? [loc, to]
        : 'EZ'.includes(kind) && (node.doubles?.includes(loc) || (node.unit === 'diazen' && loc === 1))
          ? [loc, loc + 1]
          : [loc];
    return {
      length: cited[k].length,
      atoms: center ? centers : positions.flatMap(atomAt => locants.map(atomAt))
    };
  });
}
/* Paints a ring prefix at [start, end), `own` its part. The free valence ("-2-il") goes with the name of
   the ring; when that is of several components, it is the whole prefix. */
function paintRingPrefix(painting, start, end, { node, positions }, ring, own) {
  const written = () => painting.text.slice(start, end);
  if (node.stereo.length) start += readWrittenStereodescriptors(written())?.text.length ?? 0;
  const ending = ring.components ? /-[^-]*-il(?:ideno)?a?$/.exec(written()) : null;
  if (ending) {
    paint(painting, end - ending[0].length + 1, end, own - 1);
    painting.owner[end - ending[0].length] = -1;
    end -= ending[0].length;
  }
  paintHydride(painting, start, end, ring, positions, own);
}

/* ---------------------------------------------------------------- rings and chains */

// P-22.2.4: a heteromonocycle of more than ten members takes "a" prefixes.
const MAX_HANTZSCH_RING = 10;
/* What divides the name of a ring or chain, a parent hydride or a prefix: {dehydro, hydro, indicated (locants),
   template, components (of its template, fused-rings.js), replacement (its "a" prefixes), heteroatoms (the
   locants of those of a large heteromonocycle), amplificants (of a phane, P-26: the text of each and the
   locants of its atoms), doubles, triples, stem, length, bonds (how a bond locant is cited, and its atoms)};
   null when nothing does. */
function dividedHydride({ fused, hetero, assembly, phane, system, doubles = [], triples = [], ...own }) {
  const { dehydro = [] } = own;
  const { hydro = [], indicated = [] } = fused ?? hetero ?? assembly ?? phane ?? {},
    template = fused ? fusedTemplateNamed(fused.name) : null,
    components = template?.components?.() ?? null;
  const length = own.length ?? own.size,
    replacement = phane?.replaced?.length
      ? replacementPrefix(
          phane.replaced.map(([, element]) => element),
          phane.replaced.map(([loc]) => loc)
        )
      : (system?.replacement ?? ''),
    amplificants = (phane?.amplificants ?? []).map(entry => ({
      text: comparable(amplificantTerm(entry)),
      locants: entry.nodes.flatMap(node => phaneNodeLocants(phane, node))
    })),
    heteroatoms =
      hetero?.elements.length > MAX_HANTZSCH_RING
        ? hetero.elements.flatMap((element, k) => (element === 'C' ? [] : [k + 1]))
        : [],
    cyclic = own.cyclic || own.kind === 'ring',
    stem = system ? '' : (cyclic ? 'ciclo' : '') + IUPAC_STEMS[length],
    parts = {
      dehydro,
      hydro,
      indicated,
      components,
      replacement,
      heteroatoms,
      amplificants,
      doubles,
      triples
    },
    bonds = phane
      ? PHANE_BONDS
      : assembly
        ? assemblyBonds(assembly)
        : fused
          ? COMPONENT_BONDS
          : ownBonds(length);
  return Object.values(parts).some(item => item?.length) ? { ...parts, template, stem, bonds } : null;
}
/* How the multiple bonds of a hydride are cited, and the atoms of the one at a locant. */
const ownBonds = length => ({
    cite: citeBondLocant,
    // The bond of a monocycle between its last position and the first.
    atoms: (loc, atomAt) => bondLocantPositions(loc).map(position => atomAt(position > length ? 1 : position))
  }),
  PHANE_BONDS = {
    cite: citePhaneBond,
    atoms: (loc, atomAt) => {
      const [first, second] = phaneBondPositions(loc);
      return [atomAt(first), second === null ? atomAt(first) + 1 : atomAt(second)];
    }
  },
  COMPONENT_BONDS = {
    cite: citeComponentBond,
    atoms: (loc, atomAt) => componentBondPositions(loc).map(atomAt)
  },
  assemblyBonds = assembly => ({
    cite: citeComponentBond,
    atoms: (loc, atomAt) => assemblyBondAtoms(assembly, loc, atomAt)
  });
/* Paints the name of a ring at [start, end): its hydro prefixes and indicated hydrogen, each with the
   atoms that bear them (P-31.1.4, "desidro" first: P-31.2.1), then its heteroatoms named by "a" prefixes (P-15.4), its double and
   triple bonds, or the bridges and the components of a ring system named from others, the atoms two
   components share in both. What is not divided is of the part `own`. `rings` gives the atom of a locant in
   each copy of the ring. */
function paintHydride(painting, start, end, divided, rings, own) {
  const { dehydro, hydro, indicated, template, components } = divided;
  const name = painting.text,
    at = locants => rings.flatMap(atomAt => locants.map(atomAt)).filter(atom => atom >= 0),
    hydrogenated = (pattern, locants) => {
      const cited = locants.length ? pattern.exec(name.slice(start, end)) : null;
      if (!cited) return;
      paint(painting, start, start + cited[1].length, addPart(painting, at(locants)));
      start += cited[1].length;
      // The hyphen that joins two parts belongs to neither.
      if (cited[0].length > cited[1].length) painting.owner[start++] = -1;
    };
  hydrogenated(/^((?:\d[^-]*-)?[a-z]+desidro)-?/, dehydro);
  hydrogenated(/^((?:\d[^-]*-)?[a-z]+hidro)-?/, hydro);
  hydrogenated(/^(\d[^-]*h)-/, indicated);
  paint(painting, start, end, own);
  paintReplacement(painting, start, end, divided, at);
  paintAmplificants(painting, start, end, divided, at);
  paintUnsaturation(painting, start, end, divided, rings);
  if (!components) return;
  // The final vowel is elided before some suffixes (P-31.1.1.2), also inside a closing bracket.
  const written = name.slice(start, end),
    elided = comparable(template.base + template.closing) === written,
    vowelAt = template.base.length,
    placed = index => start + (elided && index > vowelAt ? index - template.vowel.length : index);
  if (!elided && comparable(template.base + template.vowel + template.closing) !== written) return;
  paint(painting, start, end, -1);
  for (const { spans, positions } of components) {
    const part = addPart(painting, at(positions.map(k => template.locants[k])));
    for (const [from, to] of spans) paint(painting, placed(from), placed(to), part);
  }
}

/* The "a" prefixes that begin the name at [start, end), each with its heteroatoms. */
function paintReplacement(painting, start, end, { replacement, heteroatoms }, at) {
  const large = heteroatoms.length ? /^(.*?)-?(?=ciclo)/.exec(painting.text.slice(start, end)) : null,
    text = comparable(replacement) || large?.[1];
  if (!text || !painting.text.startsWith(text, start)) return;
  const terms = replacementTerms(text);
  // Without locant, the only heteroatom (oxaciclododecano).
  if (!terms.length) terms.push({ start: 0, end: text.length, locants: heteroatoms });
  for (const { start: from, end: to, locants } of terms) {
    paint(painting, start + from, start + to, addPart(painting, at(locants)));
    if (painting.text[start + to] === '-') painting.owner[start + to] = -1;
  }
}
/* The rings a phane cites before its skeleton (P-26.2.2), each with its atoms and its locants. */
function paintAmplificants(painting, start, end, { amplificants }, at) {
  let from = start;
  for (const { text, locants } of amplificants) {
    const place = painting.text.indexOf(text, from);
    if (place < 0 || place >= end) return;
    from = place + text.length;
    paint(painting, place, from, addPart(painting, at(locants)));
    // The hyphen that joins two parts belongs to neither.
    if (painting.text[place - 1] === '-') painting.owner[place - 1] = -1;
  }
}
/* The endings of the double and triple bonds (P-31.1.4.2.4) in the name at [start, end), with their
   locants, each with the atoms of its bonds. */
function paintUnsaturation(painting, start, end, { doubles, triples, stem, bonds }, rings) {
  const written = painting.text.slice(start, end);
  for (const [locants, ending] of [
    [doubles, 'en'],
    [triples, 'in']
  ]) {
    if (!locants.length) continue;
    const spelled = (locants.length > 1 ? IUPAC_MULTIPLIERS[locants.length] : '') + ending,
      located = '-' + comparable(locants.map(bonds.cite).join(',')) + '-' + spelled,
      place = written.lastIndexOf(located),
      // eteno, propeno, ciclo-hexeno.
      implied = place < 0 && written.startsWith(stem + spelled);
    if (place < 0 && !implied) continue;
    const from = implied ? stem.length : place + 1,
      last = implied ? from + spelled.length : place + located.length,
      // The final vowel, and none of what follows.
      to = written.slice(last) === 'o' ? last + 1 : last,
      atoms = rings.flatMap(atomAt => locants.flatMap(loc => bonds.atoms(loc, atomAt)));
    paint(
      painting,
      start + from,
      start + to,
      addPart(painting, [...new Set(atoms.filter(atom => atom >= 0))])
    );
    // The hyphens that join two parts belong to neither.
    for (const hyphen of [from - 1, to]) if (written[hyphen] === '-') painting.owner[start + hyphen] = -1;
  }
}

/* ---------------------------------------------------------------- substitutive names */

/* The atoms of a stereodescriptor: the stereocentre, or the two atoms of the double bond. */
function descriptorAtoms(g, { loc, to, kind }) {
  const at = parentAtomAt(g, loc);
  if (at < 0) return [];
  if (!'EZ'.includes(kind)) return [at];
  const others = g.bonds.flatMap(({ a, b, o }) =>
      o === 2 && (a === at || b === at) ? [a === at ? b : a] : []
    ),
    next = parentAtomAt(g, to ?? loc + 1);
  if (!others.length) return [];
  return [at, others.includes(next) ? next : others.at(-1)];
}
/* Paints the name of a ring that is the whole structure (bareHydride), its descriptors before it. */
function paintBareHydride(graph, hydride, text) {
  const painting = { text, owner: blank(text.length), parts: [], acid: -1 },
    own = addPart(
      painting,
      graph.atoms.map((_, i) => i)
    ),
    atomAt = loc => (loc - 1) % hydride.length,
    cited = hydride.stereo.length ? readWrittenStereodescriptors(text) : null;
  let from = 1;
  cited?.list.split(',').forEach((item, k) => {
    const { loc, to, kind } = hydride.stereo[k];
    paint(
      painting,
      from,
      from + item.length,
      addPart(painting, ('EZ'.includes(kind) ? [loc, to ?? loc + 1] : [loc]).map(atomAt))
    );
    from += item.length + 1;
  });
  paintHydride(painting, cited?.text.length ?? 0, text.length, dividedHydride(hydride), [atomAt], own);
  return painting;
}
/* Paints the parent hydride at [start, end) of the name, its charged atoms apart (P-74.1.1). */
function paintParent(painting, graph, start, end, { parent, suffix }, atoms) {
  const atomAt = loc => parentAtomAt(graph, loc),
    own = addPart(painting, atoms),
    ring = dividedHydride(parent);
  // Each suffix with its locants: -1-io, -1,4-di-io, -1,2-bis(ílio).
  for (const { locants } of [...(suffix.skeletalIons ?? [])].reverse()) {
    const cited = /-([^-]+-(?:di-|tri-|tetra-)?[^-]+)$/.exec(painting.text.slice(start, end));
    if (!cited) break;
    paint(painting, end - cited[1].length, end, addPart(painting, locants.map(atomAt)));
    end -= cited[0].length;
  }
  painting.hydride = own;
  if (ring) paintHydride(painting, start, end, ring, [atomAt], own);
  else paint(painting, start, end, own);
}
/* Paints the name of a structure built from a substitutive description, `text` its spelling in the
   whole name; null when the two do not agree. */
function paintSubstitutive(graph, { description, atoms }, text) {
  const rendered = renderSubstitutiveNameParts(description);
  if (!rendered) return null;
  const { parent, suffix, prefixes, organyls, oxide } = atoms,
    { ester } = rendered,
    name = comparable(ester ? ester.acidName : rendered.name);
  if (name.length !== (ester ? ester.acidName : rendered.name).length) return null;
  const painting = { text: name, owner: blank(name.length), parts: [], acid: -1 },
    whole = rendered.spans.find(({ part }) => part === 'whole'),
    included = whole?.included?.flatMap(prefix => prefixes.get(prefix)?.atoms ?? []) ?? [];
  const acid = addPart(painting, whole ? [...parent, ...suffix, ...included] : suffix);
  if (rendered.spans.some(({ part }) => part === 'class')) painting.acid = acid;
  for (const { part, prefix, descriptor, start, end } of rendered.spans) {
    if (part === 'prefix') {
      if (prefixes.has(prefix)) paintPrefix(painting, name, start, end, prefixes.get(prefix));
      continue;
    }
    const own = {
        oxide: () => oxide,
        stereo: () => descriptorAtoms(graph, descriptor)
      }[part],
      // The hyphen that joins two parts belongs to neither.
      last = name[end - 1] === '-' ? end - 1 : end;
    if (part === 'parent') paintParent(painting, graph, start, last, description, parent);
    else paint(painting, start, last, own ? addPart(painting, own()) : acid);
  }
  if (!ester) return fitted(painting, text);
  // P-65.6.3.2.1: "<anion> de <organyl groups>", the anion from the name of the acid.
  const full = comparable(rendered.name);
  if (full.length !== rendered.name.length || full !== text) return null;
  const anionEnd = full.indexOf(' de '),
    hydrogens = comparable(hydrogenPrefix(description.suffix.acidHydrogens ?? 0)).length,
    anion = fitted(painting, full.slice(hydrogens, anionEnd));
  if (!anion) return null;
  const result = {
    text: full,
    owner: [...blank(hydrogens), ...anion.owner, ...blank(full.length - anionEnd)],
    parts: anion.parts,
    acid: -1
  };
  for (const { prefix, start, end } of ester.organyls)
    if (organyls.has(prefix)) paintPrefix(result, full, start, end, organyls.get(prefix));
  return result;
}
/* The painting of a name for another form of it: without the word "ácido" (acético in an
   anhydride), or with another ending (acetato, acetila, from acético). The letters after the
   common ones take the last part; null when more than one part is there. */
function fitted(painting, text) {
  let { text: from, owner } = painting;
  if (from === text) return painting;
  const acidWord = ACID_WORD.exec(from)?.[0];
  if (acidWord && !ACID_WORD.test(text)) {
    from = from.slice(acidWord.length);
    owner = owner.slice(acidWord.length);
  }
  // The marks that close both are not of the ending (bis(3-clorobenzoato), from bis(3-clorobenzoico)).
  const marks = Math.min(...[from, text].map(item => /\)*$/.exec(item)[0].length)),
    closing = marks ? owner.slice(-marks) : [];
  if (marks) {
    const inner = fitted(
      { ...painting, text: from.slice(0, -marks), owner: owner.slice(0, -marks) },
      text.slice(0, -marks)
    );
    return inner && { ...painting, text, owner: [...inner.owner, ...closing] };
  }
  let common = 0;
  while (common < from.length && from[common] === text[common]) common++;
  if (common < from.length || common < text.length) {
    // At least the letter before the ending is of the last part, or the ending is all of it.
    const last = owner.at(-1);
    if (owner.slice(common).some(part => part !== last)) return null;
    // The free valences of a hydride belong to all of it (but-2-eno-1,4-di-il).
    const valences = /^-[^ ]*il(?:ideno)?a?$/.test(text.slice(common)),
      tail = valences ? (painting.hydride ?? last) : last;
    owner = [...owner.slice(0, common), ...new Array(text.length - common).fill(tail)];
    // The hyphen that joins two parts belongs to neither (etan-1-ol, from etanol).
    if (text[common] === '-' && owner[common - 1] !== tail) owner[common] = -1;
  }
  return { ...painting, text, owner };
}

/* ---------------------------------------------------------------- acids of one center and their derivatives */

/* Paints the organyl groups of an ester, the words of the name from `from` on; false when they are not
   the recorded ones. */
function paintOrganyls(painting, organyls, from) {
  const { text } = painting,
    cited = new Set();
  for (const word of text.slice(from).split(/, | e /)) {
    const entry = [...organyls.values()]
      .filter(({ node }) => word.replace(/a\)*$/, '').endsWith(comparable(node.text)))
      .sort((a, b) => b.node.text.length - a.node.text.length)[0];
    if (!entry) return false;
    paintPrefix(painting, text, from, from + word.length, entry);
    cited.add(entry);
    from += word.length;
    from += /^(?:, | e |)/.exec(text.slice(from))[0].length;
  }
  return cited.size === organyls.size;
}
/* Paints the name of an acid read whole, with its derivatives (functionalName): the class words, the
   prefixes, the organyl groups of an ester and, in what is left, the acid itself. Null when the text is
   another than those have. */
function paintFunctional(graph, classes, text) {
  const { prefixes, organyls } = recordedPrefixes(graph),
    painting = { text, owner: blank(text.length), parts: [], acid: -1 },
    named = new Set(),
    name = (start, end, atoms) => {
      for (const atom of atoms) named.add(atom);
      paint(painting, start, end, addPart(painting, atoms));
    };
  let start = 0,
    end = text.length;
  if (organyls.size) {
    end = text.indexOf(' de ');
    if (end < 0) return null;
    if (!paintOrganyls(painting, organyls, end + ' de '.length)) return null;
    for (const { atoms } of organyls.values()) for (const atom of atoms) named.add(atom);
  }
  if (classes.length) {
    start = text.lastIndexOf(' ') + 1;
    const words = text
      .slice(0, Math.max(0, start - 1))
      .replace(/ de$/, '')
      .split(' e ');
    if (words.length !== classes.length || !words[0]) return null;
    let from = 0;
    words.forEach((word, k) => {
      name(from, from + word.length, classes[k]);
      from += word.length + ' e '.length;
    });
  }
  // The place of each prefix is looked for in the last word, that of the acid.
  start = Math.max(start, text.lastIndexOf(' ', end - 1) + 1);
  const cited = citedInside({ children: prefixes }, text.slice(start, end)),
    inside = cited.flatMap(({ entry }) => entry.atoms),
    acid = addPart(painting, []);
  painting.acid = acid;
  paint(painting, classes.length ? start : 0, end, acid);
  for (const { entry, start: from, end: to } of cited) {
    paintPrefix(painting, text, start + from, start + to, entry);
    for (const at of [start + from - 1, start + to]) if (text[at] === '-') painting.owner[at] = -1;
  }
  for (const atom of inside) named.add(atom);
  const suffix = suffixPartOf(graph);
  if (suffix && text.slice(start, end).endsWith(suffix.text)) {
    const at = end - suffix.text.length,
      hyphen = text[at] === '-' ? 1 : 0;
    if (hyphen) painting.owner[at] = -1;
    name(at + hyphen, end, suffix.atoms);
  }
  painting.parts[acid].atoms = graph.atoms.flatMap((_, i) => (named.has(i) ? [] : [i]));
  return painting;
}

/* ---------------------------------------------------------------- names made of names */

/* Paints `text`, the name (or word) a structure was read from. Without a finer division, the word
   is one part, all the atoms. */
function paintName(graph, text) {
  const note = isotopicNoteOf(graph);
  if (note) return paintIsotopic(note, text) ?? paintWhole(graph, text);
  const center = loneCenterOf(graph);
  return center === null
    ? paintReadName(graph, text)
    : paintLoneCenter(text, center, inner => paintReadName(graph, inner));
}
/* A name with a descriptor without locant, which is a part of its own, the atom `center`; `paintRest` paints the
   name without it. */
function paintLoneCenter(text, center, paintRest) {
  const descriptor = /\([rs]\)-/.exec(text);
  if (!descriptor) return paintRest(text);
  // The marks of (S)-[fenil(metil)fosfinato] de metila go with the descriptor.
  const at = descriptor.index,
    start = at + descriptor[0].length,
    end = endOfEnclosedAnion(text, start),
    isOwn = i => (i >= at && i < start) || (end >= 0 && (i === start || i === end)),
    inner = paintRest([...text].filter((_, i) => !isOwn(i)).join(''));
  if (!inner) return null;
  const part = inner.parts.length,
    rest = [...inner.owner];
  return {
    ...inner,
    text,
    owner: Array.from(text, (_, i) => (isOwn(i) ? part : rest.shift())),
    parts: [...inner.parts, { atoms: [center], within: [] }]
  };
}
function paintReadName(graph, text) {
  const pieces = piecesOf(graph),
    classes = classAtomsOf(graph),
    bare = bareHydrideOf(graph),
    origin = pieces || classes ? null : substitutiveOrigin(graph),
    painted = pieces
      ? paintPieces(pieces, text)
      : isOrganylWord(graph)
        ? paintOrganylWord(graph, text)
        : classes
          ? paintFunctional(graph, classes, text)
          : bare
            ? paintBareHydride(graph, bare, text)
            : origin && paintOrigin(graph, origin, text);
  return painted ?? paintWhole(graph, text);
}
/* An ester whose organyl words cite the acid groups they are on (P-65.6.3.3.2.2: …de 1,1-dietila e 3-metila),
   or an atom of a thioic acid other than the one its description has the hydrogen on (pentanotioato de O-etila,
   metanossulfonotioato de S-metila). */
function paintLocatedEster(graph, { description, atoms }, text) {
  const { suffix } = description;
  if (!suffix.esterOrganyls?.length) return null;
  const located = { atoms, description: { ...description, suffix: { ...suffix, esterLocants: true } } },
    [cited, own] = [suffix.acidAtom, acidAtomOfKind(suffix.kind)].map(letter => letter?.toLowerCase()),
    words = text.indexOf(' de ');
  if (!'os'.includes(cited ?? '-') || own === cited || words < 0)
    return paintSubstitutive(graph, located, text);
  const at = [...text.matchAll(/(?<=[ ,])[os](?=[,-])/g)]
      .filter(({ index, 0: letter }) => letter === cited && index > words)
      .map(({ index }) => index),
    // The letter of each place of the text in the other spelling, whose letter may be longer (Se).
    places = Array.from(text).flatMap((_, k) => new Array(at.includes(k) ? own.length : 1).fill(k)),
    spelled = Array.from(text, (letter, k) => (at.includes(k) ? own : letter)).join(''),
    painted = paintSubstitutive(graph, { description, atoms }, spelled),
    owner = blank(text.length);
  painted?.owner.forEach((part, k) => (owner[places[k]] = part));
  return painted && { ...painted, text, owner };
}
/* The name of a structure built from a description, in the forms it may have been read in. */
function paintOrigin(graph, origin, text) {
  const { description, atoms } = origin,
    { stereo } = description,
    painted =
      paintSubstitutive(graph, origin, text) ??
      paintSubstitutive(graph, asUnit(origin), text) ??
      paintLocatedEster(graph, origin, text);
  // (S)-[fenil(metil)fosfinato] de metila: the center of an acid of phosphorus, which has no locant.
  if (!painted && stereo.length === 1 && stereo[0].loc === null)
    return paintLoneCenter(text, parentAtomAt(graph, 1), inner =>
      inner === text
        ? null
        : paintSubstitutive(graph, { atoms, description: { ...description, stereo: [] } }, inner)
    );
  // Benzenaminila, of anilina: the ring apart from its suffix.
  if (painted?.parts.length === 1 && text.startsWith('benzen')) {
    const systematic = { ...description, isotopes: { parent: '', suffix: '-', uncited: true } };
    return paintSubstitutive(graph, { atoms, description: systematic }, text) ?? painted;
  }
  return painted;
}
const paintWhole = (graph, text) => ({
  text,
  owner: new Array(text.length).fill(0),
  parts: [{ atoms: graph.atoms.map((_, i) => i), within: [] }],
  acid: -1
});
/* The name of a radical: the only prefix of `graph`, with its ending. */
function paintOrganylWord(graph, text) {
  const [entry] = recordedPrefixes(graph).prefixes.values(),
    amino = /^(.*amin)oxila$/.exec(text),
    // (dimetilamino)oxi is spelled dimetilaminoxila.
    spelled = amino ? `(${amino[1]}o)oxila` : text,
    painting = { text: spelled, owner: blank(spelled.length), parts: [], acid: -1 };
  paintPrefix(painting, spelled, 0, spelled.length, entry);
  if (amino) (painting.owner.splice(amino[1].length + 1, 2), painting.owner.shift());
  return { ...painting, text };
}
/* P-82: a name with isotope descriptors: painted without those of the parent and the suffix, which the
   description of the structure does not have, and then each descriptor as a part, the nuclides it cites. */
function paintIsotopic({ graph, own, isotopes, stereo, units }, text) {
  const descriptors = isotopeDescriptorsIn(text),
    cut = own.map(k => {
      const { index, 0: found } = descriptors[k],
        // "(¹⁵N)-1H-indol": the hyphen that leaves nothing to join goes with it.
        hyphen = text[index + found.length] === '-' && !/[^\s-]$/.test(text.slice(0, index));
      return { start: index, end: index + found.length + (hyphen ? 1 : 0) };
    }),
    kept = Array.from(text, (_, k) => k).filter(k => cut.every(({ start, end }) => k < start || k >= end)),
    plain = kept.map(k => text[k]).join(''),
    origin = own.length || stereo.length ? substitutiveOrigin(graph) : null,
    description = origin && {
      ...origin.description,
      stereo: [...origin.description.stereo, ...stereo],
      isotopes: { ...isotopes, uncited: true }
    },
    painted = origin
      ? paintSubstitutive(graph, { ...origin, description }, plain)
      : own.length && plain
        ? paintWhole(graph, plain)
        : paintReadName(graph, plain);
  if (!painted) return null;
  const painting = { ...painted, text, owner: blank(text.length) };
  kept.forEach((k, i) => (painting.owner[k] = painted.owner[i]));
  const hydrogens = new Map(units.flatMap(unit => unit.modified.map(({ host, atom }) => [atom, host])));
  for (const [k, { index, 0: found }] of descriptors.entries()) {
    const end = index + found.length,
      alike = units.filter(
        unit => comparable(`(${unit.text})`) === found && Boolean(unit.role) === own.includes(k)
      ),
      // The next part named says which of the units with the same descriptor these are.
      next = painting.owner.slice(end).find(part => part >= 0),
      following = new Set(painting.parts[next]?.atoms ?? []),
      cited = alike.flatMap(unit => unit.modified),
      near = own.includes(k) ? [] : cited.filter(({ host }) => following.has(host)),
      part = addPart(painting, [...new Set((near.length ? near : cited).map(({ atom }) => atom))]);
    paint(painting, index, end, part);
    // The longer parts that hold the letters around it hold it too.
    for (const outer of painting.parts) if (outer.within.includes(next)) outer.within.push(part);
  }
  // A hydrogen isotope is of its descriptor and of the longer parts it is inside.
  for (const outer of painting.parts)
    if (outer.within.length)
      outer.atoms = [
        ...new Set([
          ...outer.atoms,
          ...outer.within.flatMap(k => painting.parts[k].atoms.filter(i => hydrogens.has(i)))
        ])
      ];
  return painting;
}
/* The description of a unit of a multiplicative name, which cites the locants its free valence makes
   necessary (P-15.3: 1,1′-oxibis(4-bromobenzeno), but bromobenzeno). */
function asUnit({ description, atoms }) {
  return { description: { ...description, attachmentLocants: [1] }, atoms };
}
/* A partial ester whose organyl words come before a cation, in one list with it (fosfato de fenila, metila e sodio,
   from fosfato de fenila e metila): its painting with the comma of the list. */
const LAST_ORGANYL = / e (?=\S+$)/;
const listed = word => word.replace(LAST_ORGANYL, ', ');
function listedPainting(painting) {
  const { index: at } = LAST_ORGANYL.exec(painting.text);
  return { ...painting, text: listed(painting.text), owner: painting.owner.filter((_, k) => k !== at) };
}
function paintPieces(pieces, text) {
  const painting = { text, owner: blank(text.length), parts: [], acid: -1 };
  let from = 0;
  for (const { text: word, form, atoms, copies, inside, organyls } of pieces) {
    const single = organyls ? text.slice(0, Math.max(0, text.indexOf(' de '))) : comparable(word),
      inList = !text.includes(single, from) && text.includes(listed(single), from),
      own = inList ? listed(single) : single,
      at = text.indexOf(own, from);
    if (at < 0) return null;
    from = at + own.length;
    if (organyls && !paintOrganyls(painting, organyls, from + ' de '.length)) return null;
    if (!copies) {
      const whole = addPart(painting, atoms);
      paint(painting, at, from, whole);
      // "ácido" belongs to the acid units, the last word (ácido etano-1,2-di-ildicarbâmico).
      const acidWord = from === text.length && ACID_WORD.exec(text)?.[0];
      if (acidWord && painting.owner[0] < 0 && at >= acidWord.length)
        paint(painting, 0, acidWord.length - 1, whole);
      if (inside) {
        const insideText = comparable(inside.text),
          inner = paintName(inside.copies[0].graph, insideText);
        if (inner.parts.length > 1)
          painting.parts[whole].within = embed(painting, at + own.indexOf(insideText), inner, inside.copies);
      }
      continue;
    }
    const inner =
      organyls || form
        ? fitted(paintName(copies[0].graph, comparable(form ?? word)), own)
        : inList
          ? listedPainting(paintName(copies[0].graph, single))
          : paintName(copies[0].graph, own);
    if (!inner) return null;
    // The marks around the word, with its multiplying prefix, are the word itself; an organyl word
    // may end in "a" before them (bis(oxietano-2,1-di-ila)).
    const closing = /^a?\)/.exec(text.slice(from))?.[0];
    const enclosed = text[at - 1] === '(' && Boolean(closing),
      wordStart = enclosed ? at - 1 : at,
      multiplier =
        [IUPAC_COMPLEX_MULTIPLIERS, IUPAC_MULTIPLIERS]
          .map(multipliers => (copies.length > 1 ? multipliers[copies.length] : ''))
          .find(item => text.slice(0, wordStart).endsWith(item)) ?? '';
    let whole = -1;
    if (enclosed || (multiplier && new Set(inner.owner.filter(part => part >= 0)).size > 1)) {
      whole = addPart(painting, []);
      paint(painting, wordStart - multiplier.length, enclosed ? from + closing.length : from, whole);
    }
    const parts = embed(painting, at, inner, copies),
      [first] = parts;
    // The multiplying prefix of a word that is one part is of that part (dibenzoato).
    if (whole < 0) paint(painting, wordStart - multiplier.length, wordStart, painting.owner[at]);
    else
      Object.assign(painting.parts[whole], {
        atoms: [...new Set(parts.flatMap(k => painting.parts[k].atoms))],
        within: parts
      });
    // The ending of an organyl word (etano-1,2-di-ila).
    if (/^a\)*$/.test(text.slice(from)) && painting.owner[from - 1] >= 0)
      painting.owner[from] = painting.owner[from - 1];
    // "ácido" before the locants of a multiplicative name (ácido 4,4′-oxidibenzoico); that of an adduct is of
    // its first component.
    const acidWord = ACID_WORD.exec(text)?.[0];
    if (inner.acid >= 0 && acidWord && at >= acidWord.length && painting.owner[0] < 0)
      paint(painting, 0, acidWord.length - 1, inner.acid + first);
  }
  return painting;
}

/* ---------------------------------------------------------------- the parts of a name */

const plainLetter = letter => norm(letter).replace(/[[{]/, '(').replace(/[\]}]/, ')') || letter;
/* For each position of the internal spelling, its position in the Portuguese one, which only adds
   accents, hyphens, a doubled s or r and the marks of N^(1⁴) (localizePortugueseSpelling); null if they differ
   otherwise. */
function spellingPositions(internal, portuguese) {
  const positions = [],
    marks = new Set(
      [...portuguese.matchAll(/\^\([^()]*\)/g)].flatMap(({ index, 0: { length } }) => [
        index,
        index + 1,
        index + length - 1
      ])
    );
  let at = 0;
  for (const letter of internal) {
    while (marks.has(at)) at++;
    while (at < portuguese.length && plainLetter(portuguese[at]) !== plainLetter(letter)) {
      if (!'sr-'.includes(portuguese[at])) return null;
      at++;
    }
    if (at === portuguese.length) return null;
    positions.push(at++);
  }
  return at === portuguese.length ? [...positions, at] : null;
}
/* The parts of the name of a structure, in the order of the name: [{spans: [[start, end]…], atoms,
   within}], the atoms by their id (by index in a structure without ids), `within` the parts (by
   index) that a longer one encloses; null when the name is not one of the structure. */
export function namePartsIUPAC(name, drawing) {
  // As the name was given to it (nameMoleculeIUPAC); the atoms keep their ids.
  const source = normalizeSpellings(drawing);
  let graph;
  try {
    graph = parseIUPACName(name);
  } catch (error) {
    if (error instanceof NomenclatureError) return null;
    throw error;
  }
  // The class word is read in its internal place: `places` has that of each of its letters in the name.
  const pieces = internalOrderPieces(name),
    ordered = pieces.map(([piece]) => piece).join(''),
    places = pieces.flatMap(([piece, start]) => Array.from(piece, (_, k) => (start < 0 ? -1 : start + k))),
    text = comparable(ordered),
    positions = graph && spellingPositions(text, ordered),
    // An ion may be drawn in another form than the one its name gives (resonance-forms.js), with the
    // same atoms in the same order.
    correspondence =
      positions &&
      resonanceForms(source).reduce((found, form) => found ?? correspondenceOfNamedGraphs(form, graph), null);
  if (!correspondence) return null;
  const { owner, parts } = paintName(graph, text),
    spans = parts.map(() => []);
  for (let start = 0; start < owner.length;) {
    let end = start + 1;
    while (end < owner.length && owner[end] === owner[start]) end++;
    if (owner[start] >= 0)
      for (let at = positions[start]; at <= positions[end - 1]; at++) {
        if (places[at] < 0) continue;
        const own = spans[owner[start]],
          last = own.at(-1);
        if (last?.[1] === places[at]) last[1]++;
        else own.push([places[at], places[at] + 1]);
      }
    start = end;
  }
  for (const own of spans) {
    own.sort((a, b) => a[0] - b[0]);
    for (let k = own.length - 1; k > 0; k--)
      if (own[k - 1][1] === own[k][0]) own[k - 1][1] = own.splice(k, 1)[0][1];
    for (const span of own) while (name[span[1] - 1] === ' ') span[1]--;
  }
  const idOf = i => source.atoms[i].id ?? i,
    indexOf = new Map(source.atoms.map((_, i) => [idOf(i), i])),
    drawnHydrogens = new Map();
  for (const { a, b } of source.bonds)
    for (const [hydrogen, other] of [
      [a, b],
      [b, a]
    ])
      if (source.atoms[indexOf.get(hydrogen)]?.el === 'H') drawnHydrogens.set(hydrogen, indexOf.get(other));
  const idsOf = atoms => {
    const named = new Set(atoms);
    return source.atoms.flatMap((_, i) =>
      named.has(correspondence[i]) ||
      // A drawn hydrogen the name does not cite goes with the atom that bears it.
      (correspondence[i] >= graph.atoms.length && named.has(correspondence[drawnHydrogens.get(idOf(i))]))
        ? [idOf(i)]
        : []
    );
  };
  const shown = parts
    .map((part, k) => ({ k, spans: spans[k], atoms: idsOf(part.atoms), within: part.within }))
    .filter(part => part.spans.length && part.atoms.length)
    .sort((a, b) => a.spans[0][0] - b.spans[0][0]);
  const place = new Map(shown.map((part, i) => [part.k, i]));
  return shown.map(({ spans, atoms, within }) => ({
    spans,
    atoms,
    within: within.filter(k => place.has(k)).map(k => place.get(k))
  }));
}
