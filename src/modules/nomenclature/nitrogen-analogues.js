/* The carbon atoms with a double-bonded nitrogen atom and another heteroatom, those of urea and its
   analogues (P-65.1.3, P-66.1.6.1.1, P-66.4.1): imidic acids, amidines, guanidines and the like, and those of the
   peroxy acids with sulfur, selenium or tellurium in the group (P-65.1.5.3). */
import { CHALCOGENS, HALOGENS } from '../elements.js';
import {
  hydrazineAttachment,
  isDiazenylKetone,
  isAciNitroGroup,
  isDiazoGroup,
  isDoubleChalcogen,
  isNitroOrNitroso,
  heavyEdges
} from './perception.js';
import { isPeroxyPair } from './peroxy-groups.js';
import { analogueKind } from './suffixes.js';
import { analogueKindOfPattern } from './suffix-analogues.js';
import { acidEnd, nitrogenUnit } from './suffix-groups.js';
/* The class of an analogue that is not provided, by its other groups (P-41): an acid when one of them keeps a
   hydrogen on a chalcogen, an ester, a halide or an amide otherwise. */
function analogueClass(single, { atoms, adj }) {
  const chalcogens = single.filter(e => CHALCOGENS.includes(atoms[e.i].el));
  if (chalcogens.some(e => heavyEdges(e.i, adj, atoms).length === 1)) return 'imidicAcid';
  if (chalcogens.length) return 'ester';
  return single.some(e => atoms[e.i].el !== 'N') ? 'acidHalide' : 'imidamide';
}
/* P-65.1.3.1, P-66.1.6.1.1, P-66.4.1: the carbon atom of an imidic acid, amidine, urea or
     guanidine, with its nitrogen atoms outside rings, each bearing only carbon, hydroxy or alkoxy
     groups: {center, kind, oxygen, nitrogens (in the order of the locants N, N′, N′′), nSubRoots
     (the groups on each)}. A carbon with a double-bonded nitrogen and another heteroatom that is
     none of these (an imidic ester, an amidrazone, an isothiourea…) is listed with kind null: its
     class is not provided. */
export function findNitrogenAnalogues(view, context) {
  const { atoms, adj, carbons } = view,
    { isSkeletal, hydrazine, inRing } = context,
    nitrogenAnalogues = [];
  for (const c of carbons) {
    // A hydrazine that is the parent hydride (hidrazinacarboximidamida).
    const attachment = hydrazineAttachment(view, hydrazine, c),
      heavyNs = adj[c].filter(e => atoms[e.i].el !== 'H' && e.i !== attachment),
      // P-68.3.1.1.3, P-61.4: a nitro, nitroso, diazo or aci-nitro group is a prefix (N-hidroxi-1-nitroetan-1-imina).
      hetero = heavyNs.filter(
        e =>
          !isSkeletal(c, e) &&
          !isNitroOrNitroso(e.i, c, adj, atoms) &&
          !isDiazoGroup(e.i, c, adj, atoms) &&
          !isAciNitroGroup(e.i, c, adj, atoms)
      ),
      double = hetero.filter(e => e.o === 2),
      single = hetero.filter(e => e.o === 1);
    if (atoms[c].q || double.length !== 1 || !single.length || single.length + 1 !== hetero.length) continue;
    const [{ i: first }] = double,
      imino = atoms[first].el === 'N';
    if (inRing(first) || (!imino && !isDoubleChalcogen(double[0], adj, atoms))) continue;
    const amino = single.filter(e => atoms[e.i].el === 'N'),
      isGroup = heavyNs.length === 3 && amino.length === 2 && single.length === 2,
      // The analogues of an acid, amide or hydrazide have one group in place of the -OH.
      end =
        !isGroup && single.length === 1 && heavyNs.length <= 3 ? acidEnd(single[0], c, view, context) : null,
      // -CO-OOH and -CS-OOH are of carbonyl-groups.js.
      isPeroxy = !imino && Boolean(end) && isPeroxyPair(end.item) && end.item !== 'O-O',
      isHalide = imino && single.length === 1 && HALOGENS.includes(atoms[single[0].i].el);
    // A carbonyl carbon is one of the classes below; only urea is described here.
    if (!imino && !isGroup && !isPeroxy) continue;
    if (isDiazenylKetone(c, adj, atoms)) continue;
    // P-68.3.1.3.5: the carbon atom of a formazan, a parent hydride.
    const nitrogenBeyond = (atom, order) =>
      adj[atom].some(x => x.o === order && atoms[x.i].el === 'N' && !atoms[x.i].q && !inRing(x.i));
    if (imino && single.length === 1 && amino.length && !inRing(amino[0].i))
      if (nitrogenBeyond(first, 1) && nitrogenBeyond(amino[0].i, 2)) continue;
    const units = [
        ...(isGroup || isHalide ? amino : []).map(e => nitrogenUnit(e, c, view, inRing)),
        ...(end ? [end] : []),
        ...(imino ? [nitrogenUnit(double[0], c, view, inRing)] : []),
        ...(isPeroxy ? [{ item: atoms[first].el, atoms: [first], located: [] }] : [])
      ],
      complete = units.every(Boolean) && (isGroup || isHalide || end !== null),
      // P-66.1.6.1.1, P-66.4.1.2.1: urea and guanidine have no nitrogen in place of a hydrogen atom.
      kind = !complete
        ? null
        : isGroup
          ? units.some(unit => unit.item === 'NN')
            ? // P-66.4.2.2: diamida carbono-hidrazônica.
              units.map(unit => unit.item).join() === 'N,N,NN'
              ? 'guanidine/NN'
              : null
            : imino
              ? 'guanidine'
              : analogueKind('urea', atoms[first].el)
          : isHalide
            ? units[0].item === 'N'
              ? 'acidHalide'
              : null
            : analogueKindOfPattern('C', [units[1].item], end.item);
    // A urea with other groups on its nitrogen atoms (semicarbazides) is classed below.
    if (!imino && !kind) continue;
    const located = kind ? units.flatMap(unit => unit.located) : [],
      nitrogenAtoms = kind
        ? units.flatMap(unit => unit.atoms).filter(atom => atoms[atom].el === 'N')
        : [...amino.map(e => e.i), ...(imino ? [first] : [])],
      chalcogens = [...(end && atoms[end.atoms[0]].el !== 'N' ? end.atoms : []), ...(imino ? [] : [first])];
    nitrogenAnalogues.push({
      center: c,
      kind,
      seniority: kind ?? analogueClass(single, view),
      oxygen: chalcogens[0] ?? null,
      ester: kind ? (end?.ester ?? null) : null,
      // Every heteroatom of the group, and those cited as N, N′ and N′′ with the groups on each.
      atoms: [...nitrogenAtoms, ...chalcogens],
      nitrogenAtoms,
      nitrogens: located.map(([nitrogen]) => nitrogen),
      nSubRoots: located.map(([, roots]) => roots.map(({ i, o }) => ({ i, o })))
    });
  }
  return nitrogenAnalogues;
}
