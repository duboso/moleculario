/* The parent of a substitutive name as it is described for the renderer and the graph builder: a chain, a ring or a
   ring system with its multiple bonds, indicated hydrogen, hydro prefixes and replaced atoms. */
import { hydrideBondLocant, hydrideBonds } from './parent-hydride.js';
import { phaneNamesBond } from './numbering.js';
import { compareSeniority } from './phanes.js';
import { assemblyNamesBond } from './ring-assemblies.js';
/* The locants of the multiple bonds that the endings -eno and -ino cite, {doubles, triples}; null when one has no
   locant that can be cited. */
export function citedMultipleBonds(parent, hydride) {
  const {
    parentPath,
    skeleton: { cadj }
  } = parent;
  const doubleLoc = [],
    tripleLoc = [];
  // The double bonds of a mancude heteromonocycle or a fused system are part of its name, like
  // those of benzene.
  if (
    !parent.hetero?.mancude &&
    !parent.fused &&
    (!parent.assembly || ['monocycle', 'system'].includes(parent.assembly.units[0].type))
  )
    for (const [k, j] of hydrideBonds(hydride)) {
      if (parent.phane && phaneNamesBond(parent.phane, k, j)) continue;
      if (assemblyNamesBond(parent.assembly, k, j)) continue;
      const e = cadj.get(parentPath[k]).find(x => x.i === parentPath[j]);
      if (!e || e.o < 1.75) continue;
      // A compound locant (1(7)) in an assembly is not provided.
      if (parent.assembly?.units[0].type === 'system' && j !== k + 1) return null;
      (e.o >= 2.75 ? tripleLoc : doubleLoc).push(hydrideBondLocant(hydride, k, j));
    }
  for (const list of [doubleLoc, tripleLoc]) list.sort((a, b) => a - b);
  return { doubles: doubleLoc, triples: tripleLoc };
}
/* The parent of the description (describeSubstitutiveName). `locant` gives that of a place in the parent path,
   `hydrogenation` the hydrogen the name cites (ringHydrogenation), null when it cites none. */
export function describeParent(parent, { doubles, triples }, locant, hydrogenation, atoms) {
  const { parentPath } = parent;
  return {
    length: parentPath.length,
    // P-73.1.1.1: the element of a mononuclear heteroatom parent (sulfânio).
    mononuclear: parent.mononuclear ?? null,
    // P-68.3.1.2.1: an acyclic parent of two heteroatoms (hidrazina, diazeno).
    heteroChain: parent.heteroChain ?? null,
    cyclic: parent.isCycle,
    aromatic: parent.aromatic,
    doubles,
    triples,
    // P-28: a ring assembly, by its component, junctions and indicated hydrogen; a hydrogenated
    // one adds its hydro prefixes and added hydrogen (P-31.2.3.3.5).
    assembly: parent.assembly && describeAssembly(parent.assembly, parentPath, locant, atoms, hydrogenation),
    // A heteromonocycle (P-22.2); a partially hydrogenated ring adds its hydro prefixes and added
    // hydrogen (P-31.2, P-14.7).
    hetero: parent.hetero && {
      elements: parentPath.map(atom => atoms[atom].el),
      indicated: hydrogenation
        ? hydrogenation.indicated
        : parentPath.flatMap((atom, k) => (parent.hetero.indicated.has(atom) ? [locant(k)] : [])),
      mancude: parent.hetero.mancude,
      hydro: hydrogenation?.hydro ?? [],
      added: hydrogenation?.added ?? []
    },
    // P-25: a fused system, by the name of its template, with its hydrogenation (P-31.2, P-14.7).
    fused: parent.fused && {
      name: parent.fused.template.name,
      indicated: hydrogenation.indicated,
      hydro: hydrogenation.hydro,
      added: hydrogenation.added,
      // No ring double bond left: the hydro locants are omitted (P-31.1.4.2.4).
      saturated: parent.fused.saturated.size === parent.fused.template.able.length
    },
    // P-26: a phane, by its simplified skeleton and amplificants (phanes.js).
    phane: parent.phane && describePhaneParent(parent.phane, parentPath, atoms, hydrogenation),
    // P-23: a von Baeyer system, by its stem and skeletal replacement prefixes.
    system: parent.system && {
      stem: parent.system.stem,
      replacement: parent.system.replacement
    }
  };
}
/* P-26: a phane as described for its name (phaneName): {skeleton, amplificants, indicated, hydro, added,
   replaced}. */
function describePhaneParent({ skeleton, places, locants, bonds }, parentPath, atoms, hydrogenation) {
  const placeOf = k => places.findIndex(({ start, size }) => k >= start && k < start + size),
    groups = new Map(),
    replaced = [];
  places.forEach(({ start, size, unit }, n) => {
    const own = parentPath.slice(start, start + size);
    if (!unit || unit.replacement)
      own.forEach((atom, k) => {
        if (atoms[atom].el !== 'C') replaced.push([locants[start + k], atoms[atom].el]);
      });
    if (!unit) return;
    const attachments = bonds
      .flatMap(([k, j]) => [
        [k, j],
        [j, k]
      ])
      .filter(([k, j]) => placeOf(k) === n && placeOf(j) !== n)
      .sort((a, b) => a[1] - b[1])
      .map(([k]) => unit.locantOf(k - start));
    if (!groups.has(unit.name)) groups.set(unit.name, { unit, nodes: [], attachments: [] });
    const group = groups.get(unit.name);
    group.nodes.push(n + 1);
    group.attachments.push(attachments);
  });
  return {
    skeleton,
    amplificants: [...groups.values()]
      .sort((a, b) => compareSeniority(b.unit.seniority, a.unit.seniority))
      .map(({ unit, ...rest }) => ({ unit: unit.description, ...rest })),
    indicated: hydrogenation?.indicated ?? [],
    hydro: hydrogenation?.hydro ?? [],
    added: hydrogenation?.added ?? [],
    replaced
  };
}
/* P-28.2.1, P-28.3.1: a ring assembly as described for its name: {count, unit (the description of
   its component as a parent hydride, without hydrogenation), junctions (the locant pairs, from
   the first component to the last), indicated (the locants of its indicated hydrogen), hydro and
   added (those of its hydro prefixes and added hydrogen, P-31.2.3.3.5), replaced (its heteroatoms
   named by "a" prefixes)}. */
function describeAssembly(assembly, parentPath, locant, atoms, hydrogenation) {
  const { units, junctions, indicatedAtoms, replacedAtoms } = assembly,
    size = units[0].size,
    at = atom => locant(parentPath.indexOf(atom)),
    place = atom => Math.floor(parentPath.indexOf(atom) / size),
    pairs = junctions
      .map(pair => pair.slice().sort((a, b) => place(a.atom) - place(b.atom)))
      .sort((a, b) => place(a[0].atom) - place(b[0].atom))
      .map(pair => pair.map(end => at(end.atom))),
    unit = units[0].description;
  return {
    count: units.length,
    ...(assembly.ylidene ? { ylidene: true } : {}),
    unit:
      unit.type === 'heteromonocycle'
        ? { ...unit, elements: parentPath.slice(0, size).map(atom => atoms[atom].el) }
        : unit,
    junctions: pairs,
    indicated: hydrogenation ? hydrogenation.indicated : [...indicatedAtoms].map(at).sort((a, b) => a - b),
    hydro: hydrogenation?.hydro ?? [],
    added: hydrogenation?.added ?? [],
    // P-28.4: the heteroatoms of components named by skeletal replacement, [[locant, element]].
    replaced: [...replacedAtoms].map(([atom, element]) => [at(atom), element]).sort((a, b) => a[0] - b[0])
  };
}
