import { citeLocant, fusionLocant, IUPAC_MULTIPLIERS, readLocant } from './lexicon.js';
import { hydroPrefix, readHydroLocants } from './heteromonocycles.js';
import { bicyclicFusionName, readBicyclicFusionName } from './fusion-names.js';
import { polycyclicFusionName, readPolycyclicFusionName } from './polycyclic-fusion.js';
import { numberOrthoFusedSystem } from './fusion-numbering.js';
import { maximumMatchingSize, perfectMatching, takesRingDoubleBond } from './ring-matching.js';
/* Fused ring systems as parent hydrides (P-25): each is a template with a fixed numbering
   (P-25.3.3), its atoms in locant order, its bonds, and the elements of its positions. The
   numberings a structure admits are the isomorphisms between the ring system and the template,
   so the symmetry of the system follows from the template alone. Its hydrogenation state is
   expressed like that of a heteromonocycle: indicated hydrogen, added hydrogen and hydro
   prefixes (P-31.2, P-14.7), from the maximum matching of the atoms able to take a double bond
   (ring-matching.js). Depends on no naming operation: the parent hydride, the generator and the
   reader all use it. */

/* P-25.1.1, P-25.1.2, P-25.2.1 (Table 2.8): fused parent hydrides named by retained or trivial
   names, with their numbering. Each is [name, periphery, fusion bonds]: the peripheral atoms in
   ring order, each written as its locant (an element symbol before it for a heteroatom), and the
   bonds across the system between fusion atoms. Anthracene, phenanthrene, carbazole, acridine,
   xanthene and purine keep their traditional numbering (P-25.3.3). Systems with interior atoms
   (pyrene, phenalene, perimidine; superscript locants, P-25.3.3.3.1) are not provided yet. */
const FUSED_PARENTS = [
  ['pentaleno', '1 2 3 3a 4 5 6 6a', '3a-6a'],
  ['indeno', '1 2 3 3a 4 5 6 7 7a', '3a-7a'],
  ['naftaleno', '1 2 3 4 4a 5 6 7 8 8a', '4a-8a'],
  ['azuleno', '1 2 3 3a 4 5 6 7 8 8a', '3a-8a'],
  ['heptaleno', '1 2 3 4 5 5a 6 7 8 9 10 10a', '5a-10a'],
  ['bifenileno', '1 2 3 4 4a 4b 5 6 7 8 8a 8b', '4a-8b 4b-8a'],
  ['fluoreno', '1 2 3 4 4a 4b 5 6 7 8 8a 9 9a', '4a-9a 4b-8a'],
  ['antraceno', '1 2 3 4 4a 10 10a 5 6 7 8 8a 9 9a', '4a-9a 10a-8a'],
  ['fenantreno', '1 2 3 4 4a 4b 5 6 7 8 8a 9 10 10a', '4a-10a 4b-8a'],
  ['criseno', '1 2 3 4 4a 4b 5 6 6a 7 8 9 10 10a 10b 11 12 12a', '4a-12a 4b-10b 6a-10a'],
  ['tetraceno', '1 2 3 4 4a 5 5a 6 6a 7 8 9 10 10a 11 11a 12 12a', '4a-12a 5a-11a 6a-10a'],
  ['trifenileno', '1 2 3 4 4a 4b 5 6 7 8 8a 8b 9 10 11 12 12a 12b', '4a-12b 4b-8a 8b-12a'],
  [
    'pentaceno',
    '1 2 3 4 4a 5 5a 6 6a 7 7a 8 9 10 11 11a 12 12a 13 13a 14 14a',
    '4a-14a 5a-13a 6a-12a 7a-11a'
  ],
  ['indol', 'N1 2 3 3a 4 5 6 7 7a', '3a-7a'],
  ['isoindol', '1 N2 3 3a 4 5 6 7 7a', '3a-7a'],
  ['indazol', 'N1 N2 3 3a 4 5 6 7 7a', '3a-7a'],
  ['indolizina', '1 2 3 N4 5 6 7 8 8a', '4-8a'],
  ['pirrolizina', '1 2 3 N4 5 6 7 7a', '4-7a'],
  ['purina', 'N1 2 N3 4 N9 8 N7 5 6', '4-5'],
  ['quinolina', 'N1 2 3 4 4a 5 6 7 8 8a', '4a-8a'],
  ['isoquinolina', '1 N2 3 4 4a 5 6 7 8 8a', '4a-8a'],
  ['quinolizina', '1 2 3 4 N5 6 7 8 9 9a', '5-9a'],
  ['cinolina', 'N1 N2 3 4 4a 5 6 7 8 8a', '4a-8a'],
  ['quinazolina', 'N1 2 N3 4 4a 5 6 7 8 8a', '4a-8a'],
  ['quinoxalina', 'N1 2 3 N4 4a 5 6 7 8 8a', '4a-8a'],
  ['ftalazina', '1 N2 N3 4 4a 5 6 7 8 8a', '4a-8a'],
  // Naphthyridines: retained, with the locants of the nitrogen atoms (Table 2.8).
  ['1,5-naftiridina', 'N1 2 3 4 4a N5 6 7 8 8a', '4a-8a'],
  ['1,6-naftiridina', 'N1 2 3 4 4a 5 N6 7 8 8a', '4a-8a'],
  ['1,7-naftiridina', 'N1 2 3 4 4a 5 6 N7 8 8a', '4a-8a'],
  ['1,8-naftiridina', 'N1 2 3 4 4a 5 6 7 N8 8a', '4a-8a'],
  ['2,6-naftiridina', '1 N2 3 4 4a 5 N6 7 8 8a', '4a-8a'],
  ['2,7-naftiridina', '1 N2 3 4 4a 5 6 N7 8 8a', '4a-8a'],
  ['pteridina', 'N1 2 N3 4 4a N5 6 7 N8 8a', '4a-8a'],
  ['carbazol', '1 2 3 4 4a 4b 5 6 7 8 8a N9 9a', '4a-9a 4b-8a'],
  ['acridina', '1 2 3 4 4a N10 10a 5 6 7 8 8a 9 9a', '4a-9a 10a-8a'],
  ['fenazina', '1 2 3 4 4a N5 5a 6 7 8 9 9a N10 10a', '4a-10a 5a-9a'],
  ['fenantridina', '1 2 3 4 4a N5 6 6a 7 8 9 10 10a 10b', '4a-10b 6a-10a'],
  ['xanteno', '1 2 3 4 4a O10 10a 5 6 7 8 8a 9 9a', '4a-9a 10a-8a'],
  ['tioxanteno', '1 2 3 4 4a S10 10a 5 6 7 8 8a 9 9a', '4a-9a 10a-8a'],
  ['fenotiazina', '1 2 3 4 4a S5 5a 6 7 8 9 9a N10 10a', '4a-10a 5a-9a'],
  ['fenoxazina', '1 2 3 4 4a O5 5a 6 7 8 9 9a N10 10a', '4a-10a 5a-9a'],
  ...phenanthrolines()
].map(([name, periphery, fusion]) => fusedTemplate(name, periphery, fusion));

/* Table 2.8: phenanthrolines, the phenanthrene skeleton with one nitrogen atom in each terminal
   ring, named by the locants of the nitrogen atoms in the numbering of the fused system
   (1,10-fenantrolina, 4,7-fenantrolina). */
function phenanthrolines() {
  // Systematic phenanthrene: rings 1 2 3 4 4a 10b, 4a 5 6 6a 10a 10b, 6a 7 8 9 10 10a.
  const ring = (...atoms) => atoms,
    peripheral = Array.from({ length: 14 }, (_, k) => k),
    bonds = [...peripheral.map(k => [k, (k + 1) % 14]), [4, 13], [7, 12]],
    neighbors = peripheral.map(k =>
      bonds.filter(bond => bond.includes(k)).map(([a, b]) => (a === k ? b : a))
    ),
    terminal = [ring(0, 1, 2, 3), ring(8, 9, 10, 11)],
    found = new Map();
  for (const first of terminal[0])
    for (const second of terminal[1]) {
      const elementOf = atom => (atom === first || atom === second ? 'N' : 'C'),
        numbered = numberOrthoFusedSystem(peripheral, atom => neighbors[atom], elementOf);
      if (!numbered) continue;
      const locantOf = atom => numbered.positions.find(item => item.atom === atom).locant,
        name =
          [first, second]
            .map(locantOf)
            .sort((a, b) => a - b)
            .join(',') + '-fenantrolina';
      found.set(name, [
        name,
        numbered.positions
          .map(({ atom, locant }) => (elementOf(atom) === 'N' ? 'N' : '') + citeLocant(locant))
          .join(' '),
        numbered.fusionBonds.map(pair => pair.map(atom => citeLocant(locantOf(atom))).join('-')).join(' ')
      ]);
    }
  return [...found.values()];
}

/* A template: {name, base, vowel, size, locants (numeric, in ring order), elements, bonds (pairs of
   positions), able (positions able to take a double bond), indicatedCount}. */
function fusedTemplate(name, periphery, fusion) {
  const positions = periphery.split(' ').map(text => {
      const [, element = 'C', position, letter] = /^([A-Z][a-z]?)?(\d+)([a-i]?)$/.exec(text);
      return { element, locant: fusionLocant(Number(position), letter) };
    }),
    indexOf = text => positions.findIndex(item => item.locant === readLocant(text)),
    size = positions.length,
    bonds = [
      ...positions.map((_, k) => [k, (k + 1) % size]),
      ...fusion.split(' ').map(pair => pair.split('-').map(indexOf))
    ],
    neighbors = positions.map(() => []);
  for (const [a, b] of bonds) {
    neighbors[a].push(b);
    neighbors[b].push(a);
  }
  const able = positions.flatMap((item, k) =>
      takesRingDoubleBond(item.element, neighbors[k].length) ? [k] : []
    ),
    vowel = /[ao]$/.test(name) ? name.slice(-1) : '';
  return Object.freeze({
    name,
    base: name.slice(0, name.length - vowel.length),
    vowel,
    size,
    locants: positions.map(item => item.locant),
    elements: positions.map(item => item.element),
    bonds,
    neighbors,
    able,
    indicatedCount: able.length - 2 * maximumMatchingSize(able, k => neighbors[k])
  });
}

/* ---------------------------------------------------------------- structure → template */

/* The fused templates a ring system matches: [{template, numberings}], each numbering the atoms
   of the system in the order of the template's positions. `ringNeighbors(atom)` gives the ring
   bonds of the system; `elementOf(atom)` its element. */
export function matchFusedTemplates(systemAtoms, ringNeighbors, elementOf) {
  const atoms = [...systemAtoms],
    bondCount = atoms.reduce((sum, atom) => sum + ringNeighbors(atom).length, 0) / 2,
    found = [];
  for (const template of FUSED_PARENTS) {
    if (template.size !== atoms.length || template.bonds.length !== bondCount) continue;
    const numberings = templateIsomorphisms(template, atoms, ringNeighbors, elementOf);
    if (numberings.length) found.push({ template, numberings });
  }
  // P-25.3: a system without a retained name takes a systematic fusion name.
  if (!found.length) {
    const named =
        bicyclicFusionName(atoms, ringNeighbors, elementOf) ??
        polycyclicFusionName(atoms, ringNeighbors, elementOf, RETAINED_CONTEXT),
      template = named && systematicTemplate(named);
    if (template)
      found.push({ template, numberings: templateIsomorphisms(template, atoms, ringNeighbors, elementOf) });
  }
  return found;
}
/* Every bijection of the template positions onto `atoms` that keeps elements and bonds. */
function templateIsomorphisms(template, atoms, ringNeighbors, elementOf) {
  // Positions in breadth-first order, so that each one after the first has a mapped neighbor.
  const order = [0];
  for (let p = 0; p < order.length; p++)
    for (const next of template.neighbors[order[p]]) if (!order.includes(next)) order.push(next);
  const image = new Array(template.size).fill(-1),
    used = new Set(),
    results = [];
  (function extend(depth) {
    if (depth === order.length) {
      results.push(image.slice());
      return;
    }
    const position = order[depth],
      mappedNeighbor = template.neighbors[position].find(other => image[other] >= 0),
      options = mappedNeighbor === undefined ? atoms : ringNeighbors(image[mappedNeighbor]);
    for (const atom of options) {
      if (used.has(atom) || elementOf(atom) !== template.elements[position]) continue;
      if (ringNeighbors(atom).length !== template.neighbors[position].length) continue;
      if (
        template.neighbors[position].some(
          other => image[other] >= 0 && !ringNeighbors(atom).includes(image[other])
        )
      )
        continue;
      image[position] = atom;
      used.add(atom);
      extend(depth + 1);
      used.delete(atom);
      image[position] = -1;
    }
  })(0);
  return results;
}

/* A ring system named as a fused parent hydride: {template, numberings, saturated (its atoms able
   to take a ring double bond that have none: indicated hydrogen, hydro prefixes or added
   hydrogen, P-31.2), doubles (the number of ring double bonds)}, or null when no fused name is
   provided for it or its ring bonds are not those of a mancude or hydrogenated system.
   `ringEdges(atom)` gives its ring bonds as {i, o}. */
export function perceiveFusedSystem(systemAtoms, ringEdges, elementOf) {
  const [match, ...others] = matchFusedTemplates(
    systemAtoms,
    atom => ringEdges(atom).map(edge => edge.i),
    elementOf
  );
  if (!match || others.length) return null;
  const saturated = new Set();
  let doubles = 0;
  for (const atom of systemAtoms) {
    const edges = ringEdges(atom),
      ringDoubles = edges.filter(edge => edge.o === 2).length;
    if (edges.some(edge => edge.o !== 1 && edge.o !== 2) || ringDoubles > 1) return null;
    const able = takesRingDoubleBond(elementOf(atom), edges.length);
    if (ringDoubles && !able) return null;
    if (able && !ringDoubles) saturated.add(atom);
    doubles += ringDoubles;
  }
  return { template: match.template, numberings: match.numberings, saturated, doubles: doubles / 2 };
}

/* ---------------------------------------------------------------- hydrogenation */

/* Whether the template, with indicated hydrogen at `indicated` (locants), has a mancude form. */
export function fusedAdmitsIndicated(template, indicated) {
  if (indicated.length !== template.indicatedCount) return false;
  return Boolean(fusedDoubleBonds(template, indicated));
}
/* The double bonds (pairs of positions) of one Kekulé form of the template with the atoms at
   `saturatedLocants` left without a ring double bond, or null when there is none. */
export function fusedDoubleBonds(template, saturatedLocants) {
  const saturated = new Set(saturatedLocants.map(loc => template.locants.indexOf(loc)));
  if (saturated.has(-1) || [...saturated].some(k => !template.able.includes(k))) return null;
  return perfectMatching(
    template.able.filter(k => !saturated.has(k)),
    k => template.neighbors[k]
  );
}

/* ---------------------------------------------------------------- names */

/* The name of a fused parent hydride with its indicated hydrogen, split as {base, vowel} like a
   heteromonocycle name (the final vowel elided before a vowel: naftalen-2-ol, quinolin-8-ol). */
export function fusedHydrideName(template, indicated) {
  const hydrogen = indicated.length ? indicated.map(loc => citeLocant(loc) + 'H').join(',') + '-' : '';
  return { base: hydrogen + template.base, vowel: template.vowel };
}
/* The name of a fused parent hydride with its hydrogenation, {name, indicated, hydro, saturated}
   (see describeSubstitutiveName), as {base, vowel}: hydro prefixes, cited just before it (P-31.2.1),
   without locants when no ring double bond is left (P-31.1.4.2.4: decahydronaphthalene,
   hexahydro-1H-isoindole-1,3(2H)-dione), then indicated hydrogen and the name; or null. */
export function fusedHydrideSpelling({ name, indicated, hydro, saturated }) {
  const template = fusedTemplateNamed(name);
  if (!template) return null;
  const named = fusedHydrideName(template, indicated),
    hydroText = saturated && hydro.length ? IUPAC_MULTIPLIERS[hydro.length] + '-hidro' : hydroPrefix(hydro);
  if (typeof hydroText !== 'string') return null;
  return {
    base: hydroText + (hydroText && /^\d/.test(named.base) ? '-' : '') + named.base,
    vowel: named.vowel
  };
}
/* Templates of systematic fusion names (fusion-names.js), by name. */
const SYSTEMATIC_TEMPLATES = new Map();
function systematicTemplate({ name, periphery, fusion }) {
  if (!SYSTEMATIC_TEMPLATES.has(name)) SYSTEMATIC_TEMPLATES.set(name, fusedTemplate(name, periphery, fusion));
  return SYSTEMATIC_TEMPLATES.get(name);
}
/* The template of a description (by name): a retained name or a systematic fusion name. */
export function fusedTemplateNamed(name) {
  const retained = FUSED_PARENTS.find(template => template.name === name);
  if (retained || SYSTEMATIC_TEMPLATES.has(name)) return retained ?? SYSTEMATIC_TEMPLATES.get(name);
  const named = readBicyclicFusionName(name) ?? readPolycyclicFusionName(name, RETAINED_CONTEXT);
  return named && systematicTemplate(named);
}
/* What the names of polycyclic systems need of the retained ones (polycyclic-fusion.js). */
const RETAINED_CONTEXT = Object.freeze({
  templates: FUSED_PARENTS,
  isomorphisms: (template, atoms, neighbors, elementOf) =>
    templateIsomorphisms(template, atoms, neighbors, elementOf),
  templateNamed: name => fusedTemplateNamed(name),
  templateOf: named => systematicTemplate(named)
});
/* Where a systematic fusion name may be in `text`: [{at, template}], `at` where the name begins.
   A benzo name begins with its heteroatom locants (1-benzofurano); a name of two components holds
   a fusion descriptor ([2,3-b]) a few letters after its beginning. */
function systematicNamesIn(text) {
  const found = [],
    tryName = (start, end) => {
      const base = text.slice(start, end);
      for (const vowel of ['', 'a', 'o']) {
        const template = /[a-z]$/.test(base) && fusedTemplateNamed(base + vowel);
        if (template && template.base === base && !FUSED_PARENTS.includes(template))
          found.push({ at: start, template });
      }
    };
  for (const match of text.matchAll(/(?<![\d,])\d+(?:,\d+)*-benz/g))
    for (let end = match.index + match[0].length + 3; end <= Math.min(text.length, match.index + 40); end++)
      tryName(match.index, end);
  for (const match of text.matchAll(/\[[^[\]]*[a-z][′″‴]?\]/g)) {
    const after = match.index + match[0].length;
    for (let start = Math.max(0, match.index - 40); start < match.index; start++) {
      // A name begins with a bracket ([1,3]oxazolo) or a letter, also right after a prefix
      // (3-metilimidazo…, 2,3-di-hidrotieno…).
      if (!/[a-z[]/.test(text[start])) continue;
      for (let end = after + 3; end <= Math.min(text.length, after + 30); end++) tryName(start, end);
    }
  }
  return found;
}
/* Every way to read a fused parent hydride in `text` (internal spelling): [{at, end, hydride}] as
   readHeteromonocycleHydrides gives them, `at` where its name begins (indicated hydrogen
   included), `end` where its stem ends; hydride.fused = {name, indicated}. Without indicated
   hydrogen, a system that needs it takes the lowest locants possible (indeno is read as
   1H-indeno). */
export function readFusedHydrides(text) {
  const readings = [],
    places = [];
  for (const template of FUSED_PARENTS)
    for (let at = text.indexOf(template.base); at >= 0; at = text.indexOf(template.base, at + 1)) {
      // A longer stem that contains this one (isoindol, isoquinolina, tioxanteno) is its own.
      if (
        FUSED_PARENTS.some(
          other =>
            other !== template &&
            other.base.endsWith(template.base) &&
            text.slice(0, at + template.base.length).endsWith(other.base)
        )
      )
        continue;
      places.push({ at, template });
    }
  for (const { at, template } of [...places, ...systematicNamesIn(text)]) {
    {
      const before = /(?:((?:\d+[a-i]?h,)*\d+[a-i]?h)-)?$/.exec(text.slice(0, at)),
        given = before[1] ? before[1].split(',').map(item => readLocant(item.slice(0, -1))) : null;
      let indicated = null;
      if (given) indicated = fusedAdmitsIndicated(template, given) ? given : null;
      else indicated = lowestIndicated(template);
      if (!indicated) continue;
      readings.push({
        at: at - before[0].length,
        end: at + template.base.length,
        hydride: {
          length: template.size,
          cyclic: true,
          aromatic: false,
          namedSaturation: true,
          finalVowel: template.vowel,
          positionsEquivalent: false,
          fused: { name: template.name, indicated }
        }
      });
    }
  }
  return readings;
}
/* P-25, P-31.2: the double bonds of a fused parent read with its hydro prefixes (`hydro`, a match
   of HYDRO_PREFIXES), added hydrogen and suffix or free valence (`suffixLocants`, double-bonded
   or not): one Kekulé form with every other atom able to take a double bond saturated. Returns
   the hydride with fused.doubles, or null. */
export function readFusedHydrogenation(hydride, suffixLocants, doubleBonded, hydro, added) {
  const template = fusedTemplateNamed(hydride.fused.name),
    { indicated } = hydride.fused,
    // Suffix atoms without a ring double bond: a double-bonded suffix (-one), and any suffix on a
    // fusion atom (naphthalene-4a(2H)-carboxylic acid, P-58.2.2).
    suffixed = suffixLocants.filter(
      loc => doubleBonded || template.neighbors[template.locants.indexOf(loc)]?.length > 2
    ),
    unlocated = hydro && !hydro[1],
    // Hydro prefixes without locants saturate every position left (decahydronaphthalene,
    // hexahydro-1H-isoindole-1,3(2H)-dione).
    hydroLocants = hydro
      ? readHydroLocants(
          hydro,
          unlocated
            ? template.able
                .map(k => template.locants[k])
                .filter(loc => !indicated.includes(loc) && !added.includes(loc) && !suffixed.includes(loc))
            : null
        )
      : [];
  if (!hydroLocants) return null;
  const doubles = fusedDoubleBonds(template, [...indicated, ...hydroLocants, ...added, ...suffixed]);
  return (
    doubles && {
      ...hydride,
      fused: { ...hydride.fused, doubles, hydro: hydroLocants, added, saturated: Boolean(unlocated) }
    }
  );
}
/* The indicated hydrogen of lowest locants a template admits ([] when it needs none). */
function lowestIndicated(template) {
  const ableLocants = template.able.map(k => template.locants[k]).sort((a, b) => a - b);
  function choose(from, chosen) {
    if (chosen.length === template.indicatedCount)
      return fusedAdmitsIndicated(template, chosen) ? chosen : null;
    for (let k = from; k < ableLocants.length; k++) {
      const found = choose(k + 1, [...chosen, ableLocants[k]]);
      if (found) return found;
    }
    return null;
  }
  return choose(0, []);
}
