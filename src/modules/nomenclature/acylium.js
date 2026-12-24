import { reapplyStereodescriptors } from './cip.js';
import { composedOf } from './name-composition.js';
import { NomenclatureError } from './errors.js';
import { acidNameFromAcylPrefix, acylGroupFromAcidName } from './prefixes.js';
import { validateNamedGraph } from './graph-builder.js';
import { acidHydroxyls } from './graph-builder.js';
/* P-73.2.3.1: acylium cations, an acid with its hydroxy group removed as a hydroxide ion, named
   from the acyl group with "-io" added (internal spelling; "-ílio" written): acetílio,
   propanoílio, ciclo-hexanocarbonílio, benzoílio. The acyl group is that of the acid (P-65.1.7),
   so the acid's own rules choose and number it. Provided for one carbon acylium in a structure
   with no other charged atom; thioacyl, sulfinyl and phosphinoyl cations (pentanetioílio,
   etenossulfinílio, dimetilfosfinoílio) and polycations (1,4-dioxobutano-1,4-bis(ílio)) are not. */

/* The name of an acylium cation, or null. `nameAcid` names the acid (nameStructureIUPACInternal). */
export function nameAcylium(view, nameAcid) {
  const { input, atoms, adj } = view;
  const charged = atoms.flatMap((atom, i) => ((atom.q || 0) !== 0 ? [i] : []));
  if (charged.length !== 1) return null;
  const [carbon] = charged,
    atom = atoms[carbon];
  if (atom.el !== 'C' || atom.q !== 1) return null;
  const heavy = adj[carbon].filter(edge => atoms[edge.i].el !== 'H'),
    oxo = heavy.filter(
      edge =>
        edge.o === 2 &&
        atoms[edge.i].el === 'O' &&
        adj[edge.i].filter(e => atoms[e.i].el !== 'H').length === 1
    ),
    others = heavy.filter(edge => !oxo.includes(edge));
  if (oxo.length !== 1 || others.length > 1 || others.some(edge => edge.o !== 1)) return null;
  // The acid: the cationic carbon with a hydroxy group (the view keeps the input's atom order).
  const ids = input.atoms.map((item, i) => item.id ?? i),
    hydroxy = Math.max(...ids.filter(Number.isFinite), input.atoms.length) + 1,
    acid = {
      atoms: [
        ...input.atoms.map((item, i) => (i === carbon ? { ...item, q: 0 } : item)),
        { id: hydroxy, el: 'O', q: 0, x: 0, y: 0, stereo: null }
      ],
      bonds: [...input.bonds, { a: ids[carbon], b: hydroxy, o: 1 }]
    };
  const acyl = acylGroupFromAcidName(nameAcid(acid));
  return acyl && acyl.count === 1 ? acyl.name + 'io' : null;
}
/* Name reader: "<acila>io" (acetilio, ciclohexanocarbonilio in the internal spelling); the acid of
   the acyl group without its hydroxy oxygen, the carbonyl carbon charged. Undefined when the name
   does not have this form (propan-2-ilio is a carbocation, read by the substitutive grammar). */
export function readAcyliumName({ s, stereo }, parseName) {
  if (!s.endsWith('ilio')) return undefined;
  const acidName = acidNameFromAcylPrefix(s.slice(0, -'io'.length));
  if (!acidName) return undefined;
  if (stereo.length) return null;
  const acid = parseName(acidName);
  if (!acid) return null;
  const hydroxyls = acidHydroxyls(acid);
  if (hydroxyls.length !== 1) return null;
  const [hydroxyl] = hydroxyls,
    bond = acid.bonds.find(b => b.a === hydroxyl || b.b === hydroxyl),
    carbon = bond.a === hydroxyl ? bond.b : bond.a,
    map = new Map(),
    graph = { atoms: [], bonds: [] };
  acid.atoms.forEach((item, i) => {
    if (i === hydroxyl) return;
    map.set(i, graph.atoms.length);
    if (item.stereo) throw new NomenclatureError('Estereodescritores no acílio ainda não são suportados.');
    graph.atoms.push({ ...item, q: i === carbon ? 1 : item.q || 0 });
  });
  for (const b of acid.bonds)
    if (b.a !== hydroxyl && b.b !== hydroxyl) graph.bonds.push({ ...b, a: map.get(b.a), b: map.get(b.b) });
  reapplyStereodescriptors(graph, [{ graph: acid, atomOf: i => map.get(i) }]);
  return composedOf(validateNamedGraph(graph), [
    { text: s, copies: [{ graph: acid, atomOf: i => map.get(i) }] }
  ]);
}
