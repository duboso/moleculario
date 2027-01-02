import { CHALCOGENS } from '../elements.js';
import { oxoacidCenter } from './oxoacid-centers.js';
import { ACIDS, oxoacidAnion } from './oxoacid-names.js';
import { heavyEdges } from './perception.js';
import { isRingAtom } from './ring-perception.js';
import { IUPAC_MULTIPLIERS } from './lexicon.js';
/* P-67.2.1: the acids of several central atoms alike, in a chain: joined by oxygen atoms or what is in place of them
   (ácido difosfórico, 2-tiodifosfórico) or, two of them, to each other (ácido hipodifosfórico, ácido ditiônico). Their
   names and the chains perceived in a structure. Depends on no naming operation. */

/* The acids that are joined. The structure that the name "dissulfuroso" would tell has another, which that name is used
   for (P-67.3.2): it is named substitutively, and only the one without a linking atom, ácido ditionoso, is here. */
const isLinked = ({ element, groups, ending }, hypo) =>
  element === 'N' || groups < 2
    ? false
    : ['P', 'As', 'Sb'].includes(element) || groups > 2
      ? element !== 'B' || groups === 3
      : ending === 'ico'
        ? ['S', 'Se', 'Te'].includes(element) && (!hypo || element === 'S')
        : element === 'S' && hypo;
/* {acid, hypo, stem (fosforico), anion (fosfato)}: the word of the name after its multiplying prefix. */
export const POLYACIDS = Object.freeze(
  ACIDS.flatMap(acid =>
    [false, true]
      .filter(hypo => isLinked(acid, hypo))
      .map(hypo => {
        const thionic = hypo && acid.element === 'S',
          stem = (thionic ? 'tion' : acid.stem) + acid.ending;
        return Object.freeze({ acid, hypo, thionic, stem, anion: oxoacidAnion(stem) });
      })
  )
);
export const MOST_CENTERS = 10;
/* The end of a name: difosforico, hipodifosforico, ditionico. */
export const polyacidWord = ({ hypo, thionic }, count, word) =>
  (hypo && !thionic ? 'hipo' : '') + IUPAC_MULTIPLIERS[count] + word;
/* The places of one central atom for groups in place of -OH, which the atoms that link it to others take too. */
export const groupPlaces = ({ acid }, count, k) => acid.groups - (k > 0 ? 1 : 0) - (k < count - 1 ? 1 : 0);
/* P-67.2.2.1: the locant of the central atom `k`, and of the atom that links it to the next one. */
export const centerLocant = (hypo, k) => (hypo ? k + 1 : 2 * k + 1);
export const linkLocant = k => 2 * k + 2;

/* The chain of a structure: {polyacid, centers (as oxoacidCenter gives them), links: [{key, atoms, roots}], from the
   first central atom to the last}; undefined when two of these acids are not joined in this way. */
export function polyacidOf(view) {
  const { atoms, adj, heavy } = view,
    edges = atom => heavyEdges(atom, adj, atoms),
    elements = new Set(POLYACIDS.map(({ acid }) => acid.element)),
    // A chalcogen atom with two bonds is a group or a linking atom (ácido 2-tiodissulfúrico).
    isCenter = atom =>
      elements.has(atoms[atom].el) &&
      !atoms[atom].q &&
      !isRingAtom(atom, adj, atoms) &&
      !(CHALCOGENS.includes(atoms[atom].el) && edges(atom).length < 3),
    bonds = heavy.filter(isCenter).flatMap(atom => linksFrom(atom).map(link => ({ ...link, from: atom })));
  if (!bonds.length) return undefined;
  const next = atom => bonds.filter(({ from }) => from === atom),
    joined = [...new Set(bonds.map(({ from }) => from))],
    ends = joined.filter(atom => next(atom).length === 1);
  if (ends.length !== 2 || joined.some(atom => next(atom).length > 2) || joined.length > MOST_CENTERS)
    return undefined;
  const order = [ends[0]],
    links = [];
  for (let link; (link = next(order.at(-1)).find(({ to }) => !order.includes(to)));) {
    order.push(link.to);
    links.push(link);
  }
  const hypo = !links[0].atoms.length;
  if (
    order.length !== joined.length ||
    (hypo && links.length > 1) ||
    links.some(({ atoms: own }) => !own.length !== hypo)
  )
    return undefined;
  const centers = order.map((atom, k) =>
      oxoacidCenter(
        atom,
        view,
        [links[k - 1], links[k]].filter(Boolean).map(link => neighbourOn(link, atom))
      )
    ),
    polyacid = POLYACIDS.find(entry => entry.acid === centers[0]?.acid && entry.hypo === hypo);
  return polyacid && centers.every(center => center?.acid === polyacid.acid && !center.acyloxy)
    ? { polyacid, centers, links: links.map(({ key, atoms: own, roots }) => ({ key, atoms: own, roots })) }
    : undefined;

  /* What joins a central atom to others: {to, atoms, key ('O', 'S-S', 'imide'; null when they are bonded), roots}. */
  function linksFrom(atom) {
    const isOther = ({ i, o }, from) =>
      i !== from && o === 1 && atoms[i].el === atoms[atom].el && isCenter(i);
    return edges(atom)
      .filter(({ o }) => o === 1)
      .flatMap(edge => {
        const { i } = edge,
          { el, q } = atoms[i];
        if (isOther(edge, atom) && atoms[i].el !== 'O') return { to: i, atoms: [], key: null, roots: [] };
        if (q || isRingAtom(i, adj, atoms)) return [];
        const beyond = edges(i).filter(other => other.i !== atom),
          other = beyond.find(item => isOther(item, atom));
        if (el === 'N')
          return other && beyond.length <= 2 && beyond.every(item => item.o === 1)
            ? {
                ...{ to: other.i, atoms: [i], key: 'imide' },
                roots: beyond.filter(item => item !== other).map(item => item.i)
              }
            : [];
        if (!CHALCOGENS.includes(el) || beyond.length !== 1 || beyond[0].o !== 1) return [];
        if (other) return { to: other.i, atoms: [i], key: el, roots: [] };
        // P-67.1.2.3.3: -O-O-, -S-S-.
        const [{ i: second }] = beyond,
          last = edges(second).filter(item => item.i !== i);
        return CHALCOGENS.includes(atoms[second].el) &&
          !atoms[second].q &&
          last.length === 1 &&
          isOther(last[0], atom)
          ? { to: last[0].i, atoms: [i, second], key: el + '-' + atoms[second].el, roots: [] }
          : [];
      });
  }
  function neighbourOn({ from, to, atoms: own }, atom) {
    if (!own.length) return atom === from ? to : from;
    return atom === from ? own[0] : own.at(-1);
  }
}
