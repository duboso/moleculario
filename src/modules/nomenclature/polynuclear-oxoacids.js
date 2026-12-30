import { heavyEdges } from './perception.js';
import { hydrogensOf } from '../chemistry.js';
import { norm } from '../constants.js';
import {
  addNameAtom,
  addNameBond,
  addPrefix,
  beginOrganyls,
  completePrefixStereodescriptors,
  validateNamedGraph
} from './graph-builder.js';
import { IUPAC_MULTIPLIERS, hydrogenPrefix, internalSpelling, normalizeEnclosingMarks } from './lexicon.js';
import { functionalName } from './name-composition.js';
import { citeOrganylGroup, comparePrefixes, enclose, groupPrefixLocants } from './name-tree.js';
import { compareNumberingKeys } from './locants.js';
import { seniorSuffixClass } from './principal-group.js';
import { isRingAtom } from './ring-perception.js';
import { describeGroup } from './substituents.js';
import { IUPAC_FUNCTIONAL_GROUP_SENIORITY } from './suffixes.js';
import { perceiveCharacteristicGroups } from './characteristic-groups.js';
import { readEsterWords } from './located-prefixes.js';
/* P-67.2.1: the acids of two to four phosphoric or sulfuric acids joined by oxygen atoms, functional
   parent compounds: ácido difosfórico, ácido trifosfórico, ácido dissulfúrico. P-67.2.6: their salts and
   esters: difosfato, tri-hidrogenodifosfato de metila, difosfato de tetraetila. The groups of an ester
   have the locants of their central atoms, 1, 3, 5… along the chain (P-65.2.3.1), but when they can be
   placed in one way: one group on an end (as in the nucleotides), or the same group on every oxygen atom. Analogues with other elements or groups (P-67.2.2)
   and the halides and amides are not provided. */
const ACIDS = Object.freeze([
  { element: 'P', stem: 'fosforico', anion: 'fosfato', oxo: 1, hydroxyls: 3, hydrogens: 0, chain: true },
  { element: 'S', stem: 'sulfurico', anion: 'sulfato', oxo: 2, hydroxyls: 2, hydrogens: 0, chain: true },
  // Of two centers only, joined by an oxygen atom (ácido difosfônico) or to each other, with "hipo" (ácido
  // hipodifosfórico). Their esters are provided when every place has the same group.
  ...[
    ['P', 'fosf', 1],
    ['P', 'fosf', 0],
    ['As', 'ars', 1],
    ['As', 'ars', 0],
    ['Sb', 'estib', 1],
    ['Sb', 'estib', 0]
  ].flatMap(([element, root, oxo]) =>
    [
      ['or', oxo ? 'at' : 'it', 3],
      ['on', oxo ? 'onat' : 'onit', 2]
    ]
      .map(([infix, anion, hydroxyls]) => ({
        element,
        stem: root + infix + (oxo ? 'ico' : 'oso'),
        // Fosfato, fosfito; arsorato, arsorito, estiborato.
        anion: root + (infix === 'or' && root !== 'fosf' ? 'or' : '') + anion + 'o',
        oxo,
        hydroxyls,
        hydrogens: 3 - hydroxyls,
        chain: false
      }))
      .filter(({ stem }) => stem !== 'fosforico')
  ),
  { element: 'B', stem: 'borico', anion: 'borato', oxo: 0, hydroxyls: 3, hydrogens: 0, chain: false },
  { element: 'Si', stem: 'silicico', anion: 'silicato', oxo: 0, hydroxyls: 4, hydrogens: 0, chain: false }
]);
const MOST_CENTERS = 4,
  HYPO = 'hipo';
/* P-65.6.3.3.5: whether the hydrogen atoms of a partial ester can be shared with the charges in one way, so
   that no numbers tell where they are (hidrogenodifosfato de 1,3-dimetila, but 1-hidrogenodifosfato de 1-etila
   e 3-metila). `places`: for each center, its free oxygen atoms and the text of its organyl groups. */
function hydrogensImplied(places, hydrogens) {
  const spread = (k, left) =>
      k === places.length
        ? left
          ? []
          : [[]]
        : Array.from({ length: Math.min(places[k].free, left) + 1 }, (_, own) =>
            spread(k + 1, left - own).map(rest => [own, ...rest])
          ).flat(),
    textOf = list => list.map(({ free, groups }) => free + groups.slice().sort().join()).join(';'),
    turns = textOf(places) === textOf(places.slice().reverse());
  return (
    new Set(
      spread(0, hydrogens).map(own =>
        turns ? [own.join(), own.slice().reverse().join()].sort()[0] : own.join()
      )
    ).size === 1
  );
}
/* The chain of centers of a structure: {acid, centers, groups [{center, oxygen, root, charge}]};
   undefined when two of these acids are not joined, null when they are joined otherwise. */
function polyacidOf({ atoms, adj, heavy }) {
  const edges = atom => heavyEdges(atom, adj, atoms),
    isAcidElement = atom => ACIDS.some(({ element }) => element === atoms[atom].el),
    isBridge = atom =>
      atoms[atom].el === 'O' &&
      edges(atom).length === 2 &&
      edges(atom).every(edge => edge.o === 1 && isAcidElement(edge.i)) &&
      new Set(edges(atom).map(edge => atoms[edge.i].el)).size === 1,
    bridges = heavy.filter(isBridge),
    pair = bridges.length
      ? null
      : heavy.filter(isAcidElement).flatMap(atom =>
          edges(atom)
            .filter(edge => edge.o === 1 && edge.i > atom && atoms[edge.i].el === atoms[atom].el)
            .map(edge => [atom, edge.i])
        )[0];
  if (!bridges.length && !pair) return undefined;
  const centers = pair ?? [...new Set(bridges.flatMap(bridge => edges(bridge).map(edge => edge.i)))],
    isCenter = (atom, { element, oxo, hydroxyls, hydrogens }) => {
      const own = edges(atom).filter(edge => !pair?.includes(edge.i)),
        doubles = own.filter(edge => edge.o === 2),
        bondSum = adj[atom].reduce((sum, edge) => sum + edge.o, 0);
      return (
        atoms[atom].el === element &&
        !atoms[atom].q &&
        !isRingAtom(atom, adj, atoms) &&
        own.every(edge => atoms[edge.i].el === 'O') &&
        doubles.length === oxo &&
        doubles.every(edge => !atoms[edge.i].q && edges(edge.i).length === 1) &&
        own.length === oxo + hydroxyls - (pair ? 1 : 0) &&
        hydrogensOf(atoms[atom], bondSum) + adj[atom].filter(edge => atoms[edge.i].el === 'H').length ===
          hydrogens
      );
    },
    acid = ACIDS.find(entry => centers.some(center => isCenter(center, entry)));
  if (!acid || (pair && acid.element === 'S')) return undefined;
  const next = center =>
    pair
      ? pair.filter(other => other !== center)
      : edges(center)
          .filter(edge => isBridge(edge.i))
          .map(edge => edges(edge.i).find(item => item.i !== center).i);
  if (
    (!pair && centers.length !== bridges.length + 1) ||
    centers.length > (acid.chain ? MOST_CENTERS : 2) ||
    !centers.every(center => isCenter(center, acid) && next(center).length <= 2)
  )
    // Another rule may name the compound of an acid that is not a chain (tetrametildiboroxano).
    return acid.chain && !pair ? null : undefined;
  const order = [centers.find(center => next(center).length === 1)];
  while (order.length < centers.length)
    order.push(next(order.at(-1)).find(center => !order.includes(center)));
  const groups = order.flatMap(center =>
    edges(center)
      .filter(edge => edge.o === 1 && !isBridge(edge.i) && !pair?.includes(edge.i))
      .map(({ i: oxygen }) => ({
        oxygen,
        end: next(center).length === 1,
        place: order.indexOf(center),
        charge: atoms[oxygen].q ?? 0,
        root: edges(oxygen).find(edge => edge.i !== center)?.i ?? null
      }))
  );
  return { acid, centers: order, bridges, groups, hypo: Boolean(pair) };
}
/* The name of a compound that is one of these acids, its ester or its anion; undefined when no two acids
   are joined in this way, null when it has no name here. */
export function namePolynuclearOxoacid(view, namer) {
  const found = polyacidOf(view);
  if (!found) return found;
  const { atoms, adj, heavy } = view,
    { acid, centers, bridges, groups, hypo } = found,
    organyls = groups.filter(({ root }) => root !== null),
    charged = groups.filter(({ charge }) => charge),
    hydrogens = groups.length - organyls.length - charged.length,
    count = (hypo ? HYPO : '') + IUPAC_MULTIPLIERS[centers.length],
    owned = new Set([...centers, ...bridges, ...groups.map(({ oxygen }) => oxygen)]);
  for (const center of centers) for (const edge of adj[center]) owned.add(edge.i);
  if (groups.some(({ charge }) => charge && charge !== -1)) return null;
  const rest = heavy.filter(atom => !owned.has(atom));
  // P-74.1.3: a cationic group of an anion is a prefix of its organyl group.
  if (
    rest.some(
      atom =>
        atoms[atom].q && !(atoms[atom].q === 1 && charged.length) && !adj[atom].some(edge => atoms[edge.i].q)
    )
  )
    return null;
  if (!charged.length) {
    // P-41: an acid or ester of a senior class is the principal one; it has no name here.
    const rankOf = name => IUPAC_FUNCTIONAL_GROUP_SENIORITY.indexOf(name),
      senior = seniorSuffixClass(view, perceiveCharacteristicGroups(view));
    if (senior && rankOf(senior) <= rankOf(organyls.length ? 'carbonicEster' : 'carbonicAcid')) return null;
  }
  const anion = hydrogenPrefix(hydrogens) + count + acid.anion;
  if (!organyls.length) {
    if (rest.length) return null;
    return charged.length ? anion : 'ácido ' + count + acid.stem;
  }
  if ((!acid.chain || hypo) && organyls.length !== groups.length) return null;
  const described = organyls.map(({ oxygen, root }) =>
    atoms[root].el === 'C' && !adj[root].some(edge => edge.o >= 2 && atoms[edge.i].el !== 'C')
      ? describeGroup(root, oxygen, new Set([oxygen]), adj, atoms, namer)
      : null
  );
  if (!described.every(Boolean)) return null;
  const uniform = described.every(prefix => prefix.text === described[0].text),
    hydrogensTold =
      !charged.length ||
      !hydrogens ||
      hydrogensImplied(
        centers.map((_, k) => ({
          free: groups.filter(({ place, root }) => place === k && root === null).length,
          groups: described.filter((_, i) => organyls[i].place === k).map(({ text }) => text)
        })),
        hydrogens
      ),
    implied =
      hydrogensTold &&
      uniform &&
      (organyls.length === 1 ? organyls[0].end : organyls.length === groups.length);
  if (!implied && (!acid.chain || hypo)) return null;
  if (implied) {
    const word = citeOrganylGroup(
      described[0],
      organyls.map(() => 1),
      false
    );
    return word && anion + ' de ' + word;
  }
  // P-31.1.4: from the end that gives the groups the lowest locants, then the first cited, then the hydrogen atoms.
  const last = centers.length - 1,
    [cited] = [k => 2 * k + 1, k => 2 * (last - k) + 1]
      .map(locantOf => ({
        hydrogenLocants: hydrogensTold
          ? []
          : groups
              .filter(({ root, charge }) => root === null && !charge)
              .map(({ place }) => locantOf(place))
              .sort((a, b) => a - b),
        words: [
          ...groupPrefixLocants(
            organyls.map(({ place }, k) => ({ prefix: described[k], loc: locantOf(place) }))
          )
        ]
          .sort(([a], [b]) => comparePrefixes(a, b))
          .map(([prefix, locants]) => [prefix, locants.sort((a, b) => a - b)])
      }))
      .map(({ words, hydrogenLocants }) => {
        const locants = words.flatMap(([, own]) => own);
        return {
          words,
          hydrogenLocants,
          key: [locants.slice().sort((a, b) => a - b), locants, hydrogenLocants]
        };
      })
      .sort((a, b) => compareNumberingKeys(a.key, b.key)),
    words = cited.words.map(([prefix, locants]) => {
      const word = citeOrganylGroup(prefix, locants, false);
      if (!word) return null;
      const enclosed = locants.length === 1 && (prefix.compound || /\d/.test(word));
      return locants.join(',') + '-' + (enclosed ? enclose(word) : word);
    });
  const located = cited.hydrogenLocants.length ? cited.hydrogenLocants.join(',') + '-' : '';
  return words.every(Boolean)
    ? located + anion + ' de ' + words.join(', ').replace(/, (?=[^ ]+$)/, ' e ')
    : null;
}
const normalized = text => normalizeEnclosingMarks(internalSpelling(norm(text)));
const NAME = new RegExp(
  `^(?:(?:(\\d+(?:,\\d+)*)-)?(${Object.values(IUPAC_MULTIPLIERS).join('|')})?-?hidrogeno)?-?(hipo)?(di|tri|tetra)(${ACIDS.flatMap(({ stem, anion }) => [stem, anion]).join('|')})$`
);
/* Name reader of the same names; undefined for another. */
export function readPolynuclearOxoacid(source, parseName) {
  const [, isAcid, body, organylText] = /^([áa]cido\s+)?(\S+)(\s+de\s+\S.*)?$/i.exec(source.trim()) ?? [];
  if (!body) return undefined;
  const [, hydrogenLocants, multiplier, hypo, count, word] = NAME.exec(normalized(body)) ?? [];
  if (!word) return undefined;
  const acid = ACIDS.find(entry => entry[isAcid ? 'stem' : 'anion'] === word);
  if (!acid || ((!acid.chain || hypo) && count !== 'di') || (hypo && acid.element === 'S')) return undefined;
  const centers = { di: 2, tri: 3, tetra: 4 }[count],
    cited = /hidrogeno/.test(normalized(body)),
    hydrogens = cited ? readCount(multiplier) : 0,
    ester = organylText ? readEsterWords(source.trim(), parseName) : null;
  if (isAcid && (cited || organylText)) return null;
  if (organylText && !ester) return ester;
  const graph = { atoms: [], bonds: [] },
    chain = [],
    free = [];
  for (let k = 0; k < centers; k++) {
    const center = addNameAtom(graph, acid.element);
    if (k && hypo) addNameBond(graph, chain[k - 1], center);
    else if (k) {
      const bridge = addNameAtom(graph, 'O');
      addNameBond(graph, chain[k - 1], bridge);
      addNameBond(graph, bridge, center);
    }
    chain.push(center);
    for (let n = 0; n < acid.oxo; n++) addNameBond(graph, center, addNameAtom(graph, 'O'), 2);
    const bridges = centers === 1 ? 0 : k === 0 || k === centers - 1 ? 1 : 2;
    for (let n = 0; n < acid.hydroxyls - bridges; n++) {
      const oxygen = addNameAtom(graph, 'O');
      addNameBond(graph, center, oxygen);
      free.push({ oxygen, loc: 2 * k + 1 });
    }
  }
  const organyls = ester?.organyls ?? [];
  if ((!acid.chain || hypo) && organyls.length && organyls.length !== free.length) return null;
  // Which atoms bear the groups is told by their locants, but for one of them or as many as there can be.
  const located = organyls.filter(({ loc }) => loc !== null);
  if (located.length && located.length !== organyls.length) return null;
  if (!located.length && organyls.length > 1 && organyls.length !== free.length) return null;
  if (organyls.length + hydrogens > free.length) return null;
  const places = chain.map((_, k) => ({ free: 0, groups: [], loc: 2 * k + 1 }));
  beginOrganyls(graph);
  for (const { prefix, atom, loc } of organyls) {
    const at = loc === null ? 0 : free.findIndex(place => place.loc === loc);
    if ((atom && atom !== 'O') || at < 0) return null;
    const [{ oxygen, loc: own }] = free.splice(at, 1);
    places.find(place => place.loc === own).groups.push(prefix.text);
    addPrefix(graph, oxygen, prefix, parseName);
  }
  for (const { loc } of free) places.find(place => place.loc === loc).free++;
  const bearers = [];
  if (hydrogenLocants) {
    // The hydrogen atoms are told beside the groups they tell from the charges, and the groups have their locants.
    const locants = hydrogenLocants.split(',').map(Number);
    if (locants.length !== hydrogens || !located.length) return null;
    for (const loc of locants) {
      const at = free.findIndex(place => place.loc === loc);
      if (at < 0) return null;
      bearers.push(...free.splice(at, 1));
    }
  } else {
    if (organyls.length && free.length !== hydrogens && hydrogens && !hydrogensImplied(places, hydrogens))
      return null;
    bearers.push(...free.splice(0, hydrogens));
  }
  if (!isAcid) for (const { oxygen } of free) graph.atoms[oxygen].q = -1;
  return functionalName(completePrefixStereodescriptors(validateNamedGraph(graph)));
}
function readCount(multiplier) {
  if (!multiplier) return 1;
  return Number(Object.keys(IUPAC_MULTIPLIERS).find(count => IUPAC_MULTIPLIERS[count] === multiplier));
}
