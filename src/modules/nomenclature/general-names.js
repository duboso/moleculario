/* Reading of names in general use that the generator never gives, once the reading by the rules has failed: a
   class word with its organyl groups (P-51.2: iodeto de metila, etil metil cetona, éter dietílico, álcool
   benzílico), the amines named the same way (trietilamina), and the forms of the readers below (cis-but-2-eno,
   cloridrato de anilina, dicloreto de etileno, anidrido ftálico, tetra-hidrofurano, 2-nitrotolueno). The name shown for the structure is always the
   preferred one (iodometano, butan-2-ona). */
import { norm } from '../constants.js';
import { refinedLabels } from '../graph.js';
import {
  addNameAtom,
  addNameBond,
  addPrefix,
  completePrefixStereodescriptors,
  validateNamedGraph
} from './graph-builder.js';
import { readBinaryCompound } from './binary-compounds.js';
import { NomenclatureError } from './errors.js';
import { internalSpelling } from './lexicon.js';
import { readTolueneOrAnisole } from './toluene-anisole.js';
import { namedGraphsEquivalent } from './verification.js';

/* The atoms of each class, [element, charge], their bonds and the atoms that take the organyl groups. */
const single = el => ({ atoms: [[el]], bonds: [], valences: [0] }),
  double = el => ({ atoms: [[el]], bonds: [], valences: [0, 0] }),
  pair = el => ({ atoms: [[el], [el]], bonds: [[0, 1, 1]], valences: [0, 1] });
const CLASSES = {
  fluoreto: single('F'),
  cloreto: single('Cl'),
  brometo: single('Br'),
  iodeto: single('I'),
  alcool: single('O'),
  hidroperoxido: { ...pair('O'), valences: [0] },
  cianeto: { atoms: [['C'], ['N']], bonds: [[0, 1, 3]], valences: [0] },
  isocianeto: {
    atoms: [
      ['N', 1],
      ['C', -1]
    ],
    bonds: [[0, 1, 3]],
    valences: [0]
  },
  isocianato: {
    atoms: [['N'], ['C'], ['O']],
    bonds: [
      [0, 1, 2],
      [1, 2, 2]
    ],
    valences: [0]
  },
  isotiocianato: {
    atoms: [['N'], ['C'], ['S']],
    bonds: [
      [0, 1, 2],
      [1, 2, 2]
    ],
    valences: [0]
  },
  azida: {
    atoms: [['N'], ['N', 1], ['N', -1]],
    bonds: [
      [0, 1, 2],
      [1, 2, 2]
    ],
    valences: [0]
  },
  eter: double('O'),
  sulfeto: double('S'),
  seleneto: double('Se'),
  peroxido: pair('O'),
  disulfeto: pair('S'),
  cetona: { atoms: [['C'], ['O']], bonds: [[0, 1, 2]], valences: [0, 0] },
  sulfoxido: { atoms: [['S'], ['O']], bonds: [[0, 1, 2]], valences: [0, 0] },
  sulfona: {
    atoms: [['S'], ['O'], ['O']],
    bonds: [
      [0, 1, 2],
      [0, 2, 2]
    ],
    valences: [0, 0]
  }
};
// Longer texts are no names of general use, and have too many divisions.
const MAX_LENGTH = 150;
const WORDS = Object.keys(CLASSES).join('|'),
  // Classes whose groups may be written as adjectives (éter dietílico) or before the word (dimetil sulfona).
  ADJECTIVES = /^(eter|alcool) (.+)$/,
  GROUPS_FIRST = /^(.+?)[ -]?(cetona|eter|sulfoxido|sulfona)$/,
  OF = new RegExp(`^(${WORDS}) de (.+)$`);

/* The organyl groups written in `text`, one after another, with or without spaces: the lists of prefixes it can
   be read as. */
function groupLists(text, readOrganyls) {
  const read = part => readOrganyls(part.replace(/a$/, '') + 'a')?.map(({ prefix }) => prefix) ?? null,
    lists = new Map(),
    walk = (rest, found) => {
      if (!rest) {
        const key = found
          .map(prefix => prefix.text)
          .sort()
          .join(' ');
        lists.set(key, found);
        return;
      }
      if (found.length >= 3) return;
      for (const { index } of rest.matchAll(/il(?=[a-z(\- ]|$)/g)) {
        const end = index + 2,
          prefixes = read(rest.slice(0, end));
        if (prefixes) walk(rest.slice(end).replace(/^[ -]/, ''), [...found, ...prefixes]);
      }
    };
  walk(text, []);
  return [...lists.values()];
}
function structure({ atoms, bonds, valences }, prefixes, parseName) {
  const graph = { atoms: [], bonds: [] };
  for (const [el, charge = 0] of atoms) {
    const at = addNameAtom(graph, el);
    if (charge) graph.atoms[at].q = charge;
  }
  for (const [a, b, order] of bonds) addNameBond(graph, a, b, order);
  prefixes.forEach((prefix, k) => addPrefix(graph, valences[k], prefix, parseName));
  return completePrefixStereodescriptors(validateNamedGraph(graph));
}
/* The heterocycles saturated by "tetra-hidro" without locants, which are then implied: tetra-hidrofurano is
   oxolano. With locants the name is read by the rules. */
const SATURATED = {
    furan: 'oxolan',
    piran: 'oxan',
    tiofen: 'tiolan',
    tiopiran: 'tian',
    selenofen: 'selenolan'
  },
  TETRAHYDRO = /(?<!\d[a-z]?-)tetra-?hidro-?(?:2h-)?(furan|piran|tiofen|tiopiran|selenofen)/gi;

/* Heavy neighbours of each atom: [[atom, order]]. */
function neighboursOf({ atoms, bonds }) {
  const list = atoms.map(() => []);
  for (const { a, b, o } of bonds) {
    if (atoms[a].el === 'H' || atoms[b].el === 'H') continue;
    list[a].push([b, o]);
    list[b].push([a, o]);
  }
  return list;
}
/* Whether a and b stay connected without the bond between them. */
function inRing(neighbours, a, b) {
  const seen = new Set([a]),
    pending = [a];
  while (pending.length) {
    const at = pending.pop();
    for (const [next] of neighbours[at]) {
      if ((at === a && next === b) || seen.has(next)) continue;
      if (next === b) return true;
      seen.add(next);
      pending.push(next);
    }
  }
  return false;
}
/* Cis- and trans- before a name (P-91.2.1.2.1), read where they have one meaning: a single double bond with
   one hydrogen atom at each end (P-93.4.2.1.1: cis is then Z), or a single ring with two atoms that have
   each a hydrogen atom and another group (P-93.5.1.2). With locants, one before each double bond:
   2-cis,4-trans-octa-2,4-dieno. */
function readCisTrans(text, parseName) {
  const located = /^(acido )?((?:\d+-(?:cis|trans),)*\d+-(?:cis|trans))-(.+)$/i.exec(
    text.replace(/^ácido /i, 'acido ')
  );
  if (located) {
    const [, acid = '', cited, rest] = located,
      plain = parseName(acid + rest),
      kinds = cited.split(',').map(item => item.split('-'));
    if (!plain || simpleDoubles(plain).length < kinds.length) return null;
    return parseName(
      `${acid}(${kinds.map(([locant, word]) => locant + (word.toLowerCase() === 'cis' ? 'Z' : 'E')).join(',')})-${rest}`
    );
  }
  const match = /^(acido )?(cis|trans)-(.+)$/i.exec(text.replace(/^ácido /i, 'acido '));
  if (!match) return undefined;
  const [, acid = '', word, rest] = match,
    plain = parseName(acid + rest);
  if (!plain) return null;
  const doubles = simpleDoubles(plain),
    ring = substitutedRingAtoms(plain),
    cis = word.toLowerCase() === 'cis';
  if (doubles.length === 1 && !ring.length) return parseName(`${acid}(${cis ? 'Z' : 'E'})-${rest}`);
  return !doubles.length && ring.length === 2 ? relativeRing(plain, ring, cis) : null;
}
/* The double bonds outside rings between carbon atoms with one hydrogen atom each. */
function simpleDoubles(graph) {
  const neighbours = neighboursOf(graph);
  return graph.bonds.filter(
    ({ a, b, o }) =>
      o === 2 &&
      [a, b].every(at => graph.atoms[at].el === 'C' && neighbours[at].length === 2) &&
      !inRing(neighbours, a, b)
  );
}
/* The atoms of a saturated ring position with a hydrogen atom and three other groups, two at least in a ring. */
function substitutedRingAtoms(graph) {
  const neighbours = neighboursOf(graph);
  return neighbours.flatMap((list, at) =>
    graph.atoms[at].el === 'C' &&
    list.length === 3 &&
    list.every(([, order]) => order === 1) &&
    list.some(([next]) => inRing(neighbours, at, next))
      ? [at]
      : []
  );
}
/* Two groups on the same side of a ring, or on opposite ones: the configuration of both atoms, seen along the
   ring. The name fits two structures when they are mirror images of each other, and says so. */
function relativeRing(plain, [one, other], cis) {
  const graph = structuredClone(plain),
    neighbours = neighboursOf(graph),
    ring = shortestRingThrough(neighbours, one, other);
  if (!ring) return null;
  const configured = sign => {
    const { atoms, bonds } = structuredClone(graph);
    for (const [at, parity] of [
      [one, sign],
      [other, cis ? sign : -sign]
    ]) {
      const k = ring.indexOf(at),
        sides = [ring.at(k - 1), ring[(k + 1) % ring.length]],
        [group] = neighbours[at].map(([next]) => next).filter(next => !sides.includes(next));
      atoms[at].stereo = { parity, refs: [...sides, group, null] };
    }
    return { atoms, bonds };
  };
  const found = configured(1),
    mirrored = configured(-1);
  if (!namedGraphsEquivalent(found, mirrored))
    throw new NomenclatureError(
      `“${cis ? 'cis' : 'trans'}” serve aqui para duas moléculas, uma a imagem no espelho da outra.`,
      [found, mirrored]
    );
  return found;
}
/* The smallest ring with both atoms, in order; null when there is none. */
function shortestRingThrough(neighbours, one, other) {
  let best = null;
  const walk = path => {
    if (best && path.length >= best.length) return;
    for (const [next] of neighbours[path.at(-1)]) {
      if (next === one && path.length > 2 && path.includes(other)) best = [...path];
      else if (!path.includes(next) && path.length < MAX_RING) walk([...path, next]);
    }
  };
  walk([one]);
  return best;
}
const MAX_RING = 8;

/* Hidrogenoftalato de potássio, bitartarato de potássio: the salt with every hydrogen ion replaced, with those
   of the name put back (P-65.6.2.3.1 (2), P-77.3.2). */
const ACID_SALT = /^(?:(di|tri)?-?hidrogeno(?:-|s(?=s))?|bi)(.+?) de (?:(di|tri)-?)?([a-z]+)$/;
function readAcidSalt(text, parseName) {
  const [, hydrogens, anion, multiplier, cation] = ACID_SALT.exec(text) ?? [];
  if (!anion) return undefined;
  const count = { di: 2, tri: 3 }[hydrogens] ?? 1,
    cations = { di: 2, tri: 3 }[multiplier] ?? 1;
  let salt;
  try {
    salt = parseName(`${anion} de ${cation}`);
  } catch (error) {
    if (error instanceof NomenclatureError) return undefined;
    throw error;
  }
  const { atoms, bonds } = salt ?? { atoms: [], bonds: [] },
    bonded = new Set(bonds.flatMap(({ a, b }) => [a, b])),
    metals = atoms.flatMap(({ q }, at) => (q === 1 && !bonded.has(at) ? [at] : [])),
    anionic = atoms.flatMap(({ el, q }, at) => (el === 'O' && q === -1 ? [at] : []));
  if (metals.length !== count + cations || anionic.length !== metals.length) return undefined;
  const labels = refinedLabels(
    atoms.map(({ el }) => el),
    neighboursOf(salt)
  );
  if (anionic.some(at => labels[at] !== labels[anionic[0]]))
    throw new NomenclatureError(
      'Este nome não diz qual dos grupos ácidos conserva o hidrogênio, e eles são diferentes entre si.'
    );
  for (const at of anionic.slice(0, count)) {
    atoms[at].q = 0;
    delete atoms[at].hx;
  }
  const removed = new Set(metals.slice(0, count)),
    places = new Map(
      atoms
        .map((_, at) => at)
        .filter(at => !removed.has(at))
        .map((at, k) => [at, k])
    );
  return {
    atoms: atoms.filter((_, at) => !removed.has(at)),
    bonds: bonds.map(bond => ({ ...bond, a: places.get(bond.a), b: places.get(bond.b) }))
  };
}

/* Cloridrato de anilina: the salt of the base with the hydrogen halide, cloreto de anilínio. */
const HYDROHALIDE = /^(di|tri)?-?(?:(fluor|clor|brom|iod)idrato|hidro(fluor|clor|brom|iod)eto) de (.+)$/i,
  HALOGEN = { fluor: 'F', clor: 'Cl', brom: 'Br', iod: 'I' };
/* How readily a nitrogen atom takes the hydrogen ion: 3 for that of an amidine or a guanidine, 2 for an
   amine, 1 for an aromatic ring or an amine on one; 0 for those that are not basic (amides, nitriles). */
function basicity(graph, neighbours, at) {
  const { atoms } = graph,
    list = neighbours[at];
  if (atoms[at].el !== 'N' || atoms[at].q || list.some(([, order]) => order === 3)) return 0;
  if (!list.every(([next]) => atoms[next].el === 'C')) return 0;
  const others = next => neighbours[next].filter(([atom]) => atom !== at),
    imine = list.find(([, order]) => order === 2);
  if (imine)
    return others(imine[0]).some(
      ([atom]) => atoms[atom].el === 'N' && !neighbours[atom].some(([, order]) => order === 2)
    ) && !inRing(neighbours, at, imine[0])
      ? 3
      : 1;
  const unsaturated = list.filter(([next]) => others(next).some(([, order]) => order > 1));
  if (unsaturated.some(([next]) => others(next).some(([atom, order]) => order > 1 && atoms[atom].el !== 'C')))
    return 0;
  // The nitrogen atom of pyrrole gives its pair to the ring.
  if (unsaturated.length === 2 && unsaturated.every(([next]) => inRing(neighbours, at, next))) return 0;
  return unsaturated.length ? 1 : 2;
}
function readHydrohalide(text, parseName) {
  const match = HYDROHALIDE.exec(text);
  if (!match) return undefined;
  const count = { di: 2, tri: 3 }[match[1]?.toLowerCase()] ?? 1,
    base = parseName(match[4]);
  if (!base || base.atoms.some(atom => atom.q)) return null;
  const neighbours = neighboursOf(base),
    strengths = base.atoms.map((_, at) => basicity(base, neighbours, at)),
    basic = strengths.flatMap((strength, at) => (strength ? [at] : [])),
    strongest = basic.filter(at => strengths[at] === Math.max(...strengths));
  let sites = basic.length === count ? basic : strongest.length === count ? strongest : null;
  if (!sites && count === 1 && strongest.length) {
    // Any one of equivalent atoms: cloridrato de etano-1,2-diamina.
    const labels = refinedLabels(
      base.atoms.map(({ el }) => el),
      neighbours
    );
    if (strongest.every(at => labels[at] === labels[strongest[0]])) sites = [strongest[0]];
  }
  if (!sites && !strongest.length) return null;
  if (!sites)
    throw new NomenclatureError(
      'Este nome não diz qual nitrogênio recebe o hidrogênio do ácido, e há mais de um possível.'
    );
  for (const at of sites) {
    base.atoms[at].q = 1;
    base.atoms[addNameAtom(base, HALOGEN[(match[2] ?? match[3]).toLowerCase()])].q = -1;
  }
  return validateNamedGraph(base);
}

/* The bivalent groups of general use, as a carbon chain: {length, ends, double}. */
const BIVALENT = {
    metileno: { length: 1, ends: [0, 0] },
    etileno: { length: 2, ends: [0, 1] },
    propileno: { length: 3, ends: [0, 1] },
    etilideno: { length: 2, ends: [0, 0] },
    vinilideno: { length: 2, ends: [0, 0], double: true }
  },
  METHYLENES = { tri: 3, tetra: 4, penta: 5, hexa: 6, hepta: 7, octa: 8, nona: 9, deca: 10 },
  TWICE = new RegExp(`^(?:di-?)?(${WORDS}) de ([a-z]+)$`);
/* Dicloreto de etileno, cloreto de metileno, di-isocianato de hexametileno: two groups of the class on it. */
function readBivalent(text) {
  const [, word, group] = TWICE.exec(text) ?? [];
  if (!word || CLASSES[word].valences.length !== 1) return undefined;
  const count = METHYLENES[/^(.+)metileno$/.exec(group)?.[1]],
    chain = count
      ? { length: count, ends: [0, count - 1] }
      : Object.hasOwn(BIVALENT, group) && BIVALENT[group];
  if (!chain) return undefined;
  const graph = { atoms: [], bonds: [] };
  for (let k = 0; k < chain.length; k++) {
    addNameAtom(graph, 'C');
    if (k) addNameBond(graph, k - 1, k, chain.double ? 2 : 1);
  }
  const { atoms, bonds, valences } = CLASSES[word];
  for (const end of chain.ends) {
    const first = graph.atoms.length;
    for (const [el, charge = 0] of atoms) graph.atoms[addNameAtom(graph, el)].q = charge;
    for (const [a, b, order] of bonds) addNameBond(graph, first + a, first + b, order);
    addNameBond(graph, end, first + valences[0]);
  }
  return validateNamedGraph(graph);
}

/* Traditional names of acids in general use (P-65.1.1.2), written with their accents, by the systematic name. */
const TRADITIONAL_ACIDS = {
  propiônico: 'propanoico',
  butírico: 'butanoico',
  láurico: 'dodecanoico',
  mirístico: 'tetradecanoico',
  palmítico: 'hexadecanoico',
  esteárico: 'octadecanoico',
  oleico: '(9Z)-octadec-9-enoico',
  acrílico: 'prop-2-enoico',
  metacrílico: '2-metilprop-2-enoico',
  cinâmico: '(2E)-3-fenilprop-2-enoico',
  malônico: 'propanodioico',
  succínico: 'butanodioico',
  glutárico: 'pentanodioico',
  adípico: 'hexanodioico',
  maleico: '(2Z)-but-2-enodioico',
  fumárico: '(2E)-but-2-enodioico',
  ftálico: 'benzeno-1,2-dicarboxilico',
  isoftálico: 'benzeno-1,3-dicarboxilico',
  tereftálico: 'benzeno-1,4-dicarboxilico',
  salicílico: '2-hidroxibenzoico',
  lático: '2-hidroxipropanoico',
  láctico: '2-hidroxipropanoico',
  málico: '2-hidroxibutanodioico',
  tartárico: '2,3-di-hidroxibutanodioico',
  cítrico: '2-hidroxipropano-1,2,3-tricarboxilico',
  pirúvico: '2-oxopropanoico',
  nicotínico: 'piridina-3-carboxilico',
  isonicotínico: 'piridina-4-carboxilico'
};
const ACIDS = Object.fromEntries(Object.entries(TRADITIONAL_ACIDS).map(([name, acid]) => [norm(name), acid])),
  ANION = new RegExp(
    `^(${Object.keys(ACIDS)
      .map(name => name.replace(/ico$/, 'ato'))
      .join('|')})(?= de )`
  );
/* Ftalato de dietila, citrato de sódio: read with the systematic name of the anion. */
function readTraditionalAnion(text, parseName) {
  const match = ANION.exec(text);
  if (!match) return undefined;
  const [anion] = match,
    systematic = ACIDS[anion.replace(/ato$/, 'ico')].replace(/ico$/, 'ato');
  return parseName(systematic + text.slice(anion.length));
}
/* An acid of the table, or the anhydride of a dicarboxylic acid with itself in a ring of five or six atoms
   (P-65.7.7): anidrido ftálico, anidrido butanodioico. */
function readTraditionalAcid(text, parseName) {
  const [, word, name] = /^(acido|anidrido) (\S+)$/.exec(text) ?? [];
  if (!word) return undefined;
  const systematic = Object.hasOwn(ACIDS, name) ? ACIDS[name] : null;
  if (word === 'acido') return systematic ? parseName('ácido ' + systematic) : undefined;
  // The configuration of the double bond is that of the ring.
  const graph = parseName('ácido ' + (systematic ?? name).replace(/^\(2Z\)-/, ''));
  if (!graph) return null;
  const neighbours = neighboursOf(graph),
    hydroxyls = graph.atoms.flatMap(({ el }, at) => {
      const [[carbon, order] = []] = neighbours[at],
        carboxyl =
          el === 'O' &&
          neighbours[at].length === 1 &&
          order === 1 &&
          neighbours[carbon].some(([next, o]) => o === 2 && graph.atoms[next].el === 'O');
      return carboxyl ? [{ at, carbon }] : [];
    });
  if (hydroxyls.length === 1 && systematic) return parseName('anidrido ' + systematic);
  if (hydroxyls.length !== 2) return null;
  const [kept, lost] = hydroxyls,
    distance = distanceBetween(neighbours, kept.carbon, lost.carbon);
  if (distance !== 3 && distance !== 4) return null;
  // Two atoms of one ring with another between them (ácido isoftálico) do not close it; those on each side of a
  // fusion atom do (naphthalene-1,8-dicarboxylic acid).
  if (distance === 4) {
    const [[from], [to]] = hydroxyls.map(({ at, carbon }) =>
        neighbours[carbon].map(([next]) => next).filter(next => next !== at && graph.atoms[next].el !== 'O')
      ),
      between = neighbours[from].find(([next]) => neighbours[to].some(([other]) => other === next))?.[0],
      around = neighbours.map((list, at) =>
        at === between ? [] : list.filter(([next]) => next !== between)
      );
    if (distanceBetween(around, from, to) <= 4) return null;
  }
  const bond = graph.bonds.find(({ a, b }) => a === lost.at || b === lost.at);
  Object.assign(bond, { a: kept.at, b: lost.carbon });
  graph.atoms.splice(lost.at, 1);
  for (const edge of graph.bonds) for (const end of ['a', 'b']) if (edge[end] > lost.at) edge[end]--;
  // Atoms with a configuration refer to others by place: refused, not renumbered.
  return graph.atoms.some(({ stereo }) => stereo) ? null : validateNamedGraph(graph);
}
function distanceBetween(neighbours, from, to) {
  let reached = new Set([from]);
  for (let distance = 0; distance <= 4; distance++) {
    if (reached.has(to)) return distance;
    reached = new Set([...reached, ...[...reached].flatMap(at => neighbours[at].map(([next]) => next))]);
  }
  return Infinity;
}

/* P-56.4: metileno was also the prefix of =CH₂, now metilideno (metilenociclo-hexano). As –CH₂– it is read by the
   rules, between two parts. Substituted, it is enclosed: (clorometileno)ciclo-hexano. */
const FORMER_METHYLIDENE =
  /(?<![\p{L})\]}])((?:di|tri|tetra)?)metileno(?=\p{L})|metileno(?=[)\]}]-?[\p{L}\d])/giu;
function readFormerMethylidene(name, parseName) {
  const present = name.replace(FORMER_METHYLIDENE, (_, multiplier = '') => multiplier + 'metilideno');
  return present === name ? undefined : parseName(present);
}

/* The structure of a name of general use, or null. `readOrganyls` reads the word of an organyl group with its
   multiplier (dimetila) as [{prefix}]; `parseName` reads a name by the rules. */
export function readGeneralName(name, { readOrganyls, parseName }) {
  if (name.length > MAX_LENGTH) return null;
  const saturated = name.replace(TETRAHYDRO, (_, ring) => SATURATED[ring.toLowerCase()]);
  if (saturated !== name) return parseName(saturated);
  const text = internalSpelling(norm(name))
      .replace(/\s+/g, ' ')
      .trim()
      .replace(/^formiato(?= de )/, 'formato'),
    special =
      readBinaryCompound(name) ??
      readCisTrans(name, parseName) ??
      readHydrohalide(name, base => parseName(base) ?? readGeneralName(base, { readOrganyls, parseName })) ??
      readBivalent(text) ??
      (text.startsWith('formato de ') ? parseName(text) : undefined) ??
      readAcidSalt(text, name => parseName(name) ?? readTraditionalAnion(name, parseName)) ??
      readTraditionalAnion(text, parseName) ??
      readTraditionalAcid(text, parseName) ??
      readTolueneOrAnisole(text, parseName) ??
      readFormerMethylidene(name, parseName);
  if (special) return special;
  const amine = /^(.+il)[ -]?amina$/.exec(text.replace(/(^|-)n(?:,n)*-/g, '$1'));
  if (amine) {
    // Fenilmetilamina is benzylamine or N-methylaniline: refused.
    const lists = groupLists(amine[1], readOrganyls);
    if (lists.length > 1)
      throw new NomenclatureError(
        'Este nome serve para mais de uma molécula. Diga com números ou parênteses onde fica cada grupo.'
      );
    return lists.length === 1 && lists[0].length <= 3
      ? structure({ atoms: [['N']], bonds: [], valences: [0, 0, 0] }, lists[0], parseName)
      : null;
  }
  const of = OF.exec(text),
    adjective = ADJECTIVES.exec(text),
    first = GROUPS_FIRST.exec(text);
  const [word, groups] = of
    ? [of[1], of[2].replace(/il([)\]}]*)a(?= e |$)/g, 'il$1').replace(' e ', ' ')]
    : adjective && /ilico$/.test(adjective[2])
      ? [adjective[1], adjective[2].replace(/ilico$/, 'il')]
      : first
        ? [first[2], first[1]]
        : [];
  if (!word) return null;
  const { valences } = CLASSES[word],
    count = valences.length,
    lists = groupLists(groups, readOrganyls);
  let fitting = lists.filter(list => list.length === count);
  // Éter etílico is diethyl ether.
  if (!fitting.length && word === 'eter' && lists.length === 1 && lists[0].length === 1)
    fitting = [[lists[0][0], lists[0][0]]];
  return fitting.length === 1 ? structure(CLASSES[word], fitting[0], parseName) : null;
}

const letters = text => new Set(text.match(/[a-z]+/g));
/* The words of the names read here, unaccented, for the division of a mistyped name (name-help.js). */
export const GENERAL_WORDS = letters(
  [
    WORDS.replaceAll('|', ' '),
    Object.keys(CLASSES)
      .filter(word => /o$/.test(word))
      .join(' '),
    'cis trans hidro amina formiato ilico ilica tercbutilico',
    'fluoridrato cloridrato bromidrato iodidrato hidrofluoreto hidrocloreto hidrobrometo hidroiodeto',
    Object.keys(BIVALENT).join(' '),
    Object.keys(ACIDS).join(' '),
    Object.keys(ACIDS)
      .map(name => name.replace(/ico$/, 'ato'))
      .join(' ')
  ].join(' ')
);
/* Unaccented word → the written one. */
export const ACCENTED_WORDS = new Map(
  [
    ...Object.keys(TRADITIONAL_ACIDS),
    'ácido',
    'éter',
    'álcool',
    'sulfóxido',
    'peróxido',
    'hidroperóxido'
  ].map(word => [norm(word), word])
);
