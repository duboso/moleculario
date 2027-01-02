import { CHALCOGENS } from '../elements.js';
import { heavyEdges } from './perception.js';
import { phosphorylGroups } from './phosphorus-acids.js';
/* The parent compound R-CO-XH of an ester, anhydride or acylamino side: the side's atoms,
   renumbered, with the linking atom (O or N) kept as the terminal heteroatom. Stereo references
   and bond directions follow the renumbering. */
export function extractAcidFragment(input, index, side, carbonyl, linkOxygen, linkElement = 'O') {
  return extractSubstructure(input, index, side, { carbonyl, linkOxygen, linkElement });
}
/* The atoms `side` of a structure as a structure of their own, renumbered, with stereo references
   and bond directions following the renumbering (null when a stereo reference leaves `side`); a
   `link` atom {carbonyl, linkOxygen, linkElement} is added on the carbonyl, standing for the atom
   linkOxygen of the structure. */
export function extractSubstructure(input, index, side, link = null) {
  const map = new Map(),
    fragment = { atoms: [], bonds: [] };
  for (const old of side) (map.set(old, fragment.atoms.length), fragment.atoms.push(null));
  const hydroxyl = fragment.atoms.length;
  if (link) map.set(link.linkOxygen, hydroxyl);
  const newId = ref => {
    if (ref === null) return null;
    const old = index.get(ref);
    return map.has(old) ? map.get(old) : undefined;
  };
  for (const old of side) {
    const atom = input.atoms[old];
    let stereo = null;
    if (atom.stereo) {
      const refs = atom.stereo.refs.map(newId);
      if (refs.some(ref => ref === undefined)) return null;
      stereo = { ...atom.stereo, refs };
    }
    fragment.atoms[map.get(old)] = { ...atom, id: map.get(old), stereo };
  }
  if (link) fragment.atoms.push({ el: link.linkElement, q: 0, id: hydroxyl, x: 0, y: 0, stereo: null });
  for (const bond of input.bonds) {
    const a = index.get(bond.a),
      b = index.get(bond.b);
    if (!side.has(a) || !side.has(b)) continue;
    fragment.bonds.push({
      a: map.get(a),
      b: map.get(b),
      o: bond.o,
      dir: bond.dir,
      dirFrom: bond.dirFrom === bond.a ? map.get(a) : bond.dirFrom === bond.b ? map.get(b) : undefined
    });
  }
  if (link) {
    // The bond it replaces may fix the configuration of a double bond of that carbon atom (C=N of an imidoyl group).
    const [carbonyl, outer] = [link.carbonyl, link.linkOxygen].map(i => input.atoms[i].id ?? i),
      replaced = input.bonds.find(
        ({ a, b }) => (a === carbonyl && b === outer) || (a === outer && b === carbonyl)
      );
    fragment.bonds.push({
      a: map.get(link.carbonyl),
      b: hydroxyl,
      o: 1,
      ...(replaced?.dir && {
        dir: replaced.dir,
        dirFrom: replaced.dirFrom === carbonyl ? map.get(link.carbonyl) : hydroxyl
      })
    });
  }
  return fragment;
}
/* The sulfur atom of a hydrogen sulfate or hydrogen sulfite, -O-SO2-OH, an ester of an acid of another element. */
export const isSulfuricEster = (sulfur, adj, atoms) =>
  atoms[sulfur].el === 'S' &&
  adj[sulfur].every(edge => atoms[edge.i].el === 'O') &&
  adj[sulfur].some(edge => edge.o === 1 && adj[edge.i].some(next => atoms[next.i].el === 'C'));
/* P-41: classes senior to esters that this module perceives: acids whose characteristic group
   keeps an OH on C, S or P (carboxylic, peroxy, sulfonic, sulfinic, phosphonic) and anhydrides. A
   phosphorus or sulfuric acid with some hydroxy groups esterified ranks with the esters, below the carboxylic
   ones (P-107.3: (2R)-3-{[(2-aminoethoxy)hydroxyphosphoryl]oxy}propane-1,2-diyl
   di(hexadecanoate)). The atoms of `formicLinks` (characteristic-groups.js) are of no anhydride. */
export function hasClassSeniorToEster(atoms, adj, formicLinks) {
  for (let center = 0; center < atoms.length; center++) {
    if (!['C', 'S', 'P'].includes(atoms[center].el)) continue;
    const oxo = adj[center].some(
      edge =>
        CHALCOGENS.includes(atoms[edge.i].el) && edge.o >= 1.75 && heavyEdges(edge.i, adj, atoms).length === 1
    );
    if (!oxo || phosphorylGroups(center, adj, atoms)?.links.length || isSulfuricEster(center, adj, atoms))
      continue;
    for (const edge of adj[center]) {
      if (!CHALCOGENS.includes(atoms[edge.i].el) || edge.o !== 1 || (atoms[edge.i].q || 0) !== 0) continue;
      const others = heavyEdges(edge.i, adj, atoms).filter(item => item.i !== center);
      if (!others.length) return true;
      if (
        others.length === 1 &&
        atoms[others[0].i].el === 'O' &&
        heavyEdges(others[0].i, adj, atoms).length === 1
      )
        return true;
      if (
        others.length === 1 &&
        !formicLinks.has(edge.i) &&
        atoms[center].el === 'C' &&
        atoms[others[0].i].el === 'C' &&
        adj[others[0].i].some(item => CHALCOGENS.includes(atoms[item.i].el) && item.o >= 1.75)
      )
        return true;
    }
  }
  return false;
}
