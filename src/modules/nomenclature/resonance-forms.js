/* Ions with one structure and several drawings: the amidinium ions (P-73.1.2.1), whose charge may be on any
   nitrogen atom of the group, and the thioates (P-72.2.2.2.1.1), whose charge may be on either
   chalcogen atom. A structure has its bonds between identifiers; atoms are given here by position. */
import { CHALCOGENS } from '../elements.js';
/* The bonds of each atom: [{i (the other atom), o, bond}]. */
export function bondsAround({ atoms, bonds }) {
  const at = new Map(atoms.map((atom, i) => [atom.id ?? i, i])),
    around = atoms.map(() => []);
  for (const bond of bonds) {
    const [a, b] = [at.get(bond.a), at.get(bond.b)];
    around[a].push({ i: b, o: bond.o, bond });
    around[b].push({ i: a, o: bond.o, bond });
  }
  return around;
}
/* Whether the bond between two atoms is in a ring. */
export function isInRing(around, a, b) {
  const seen = new Set([a]),
    todo = [a];
  for (const atom of todo)
    for (const { i } of around[atom]) {
      if (seen.has(i) || (atom === a && i === b)) continue;
      if (i === b) return true;
      seen.add(i);
      todo.push(i);
    }
  return false;
}
/* The ion on the charged atom `ion`: {ion, center, link (their bond), others (the bonds that can take
   its place, each {i, bond})}; null when it is none of these. */
export function delocalizedIon({ atoms }, ion, around) {
  const { el, q } = atoms[ion];
  if (el === 'N' && q === 1) {
    const link = around[ion].find(edge => edge.o === 2);
    // In a ring it is a cation of the heterocycle (1H-imidazol-3-io).
    if (!link || atoms[link.i].el !== 'C' || isInRing(around, ion, link.i)) return null;
    const others = around[link.i].filter(
      edge =>
        edge.o === 1 && atoms[edge.i].el === 'N' && !atoms[edge.i].q && !isInRing(around, link.i, edge.i)
    );
    return others.length ? { ion, center: link.i, link: link.bond, others } : null;
  }
  // P-65.2.2: a cyanate or thiocyanate, N⁻=C=S as N≡C–S⁻.
  if (q === -1 && el === 'N' && around[ion].length === 1) {
    const [link] = around[ion],
      others = around[link.i].filter(edge => edge.o === 2 && CHALCOGENS.includes(atoms[edge.i].el));
    return link.o === 2 && others.length === 1
      ? { ion, center: link.i, link: link.bond, others, orders: [3, 1] }
      : null;
  }
  if (q !== -1 || !CHALCOGENS.includes(el)) return null;
  const [link, ...rest] = around[ion];
  if (!link || rest.length || link.o !== 1) return null;
  const others = around[link.i].filter(
    edge => edge.o === 2 && CHALCOGENS.includes(atoms[edge.i].el) && atoms[edge.i].el !== el
  );
  return others.length ? { ion, center: link.i, link: link.bond, others } : null;
}
/* The structure with the charge of the ion moved to one of its other atoms. */
const withChargeAt = ({ atoms, bonds }, { ion, link, orders }, { i, o, bond }) => ({
  atoms: atoms.map((atom, k) =>
    k === ion ? { ...atom, q: 0 } : k === i ? { ...atom, q: atoms[ion].q } : atom
  ),
  bonds: bonds.map(item =>
    item === link
      ? { ...item, o: orders?.[0] ?? o }
      : item === bond
        ? { ...item, o: orders?.[1] ?? link.o }
        : item
  )
});
/* P-74.1.3: beside an anion an amidinium ion is a prefix, whose charge is given to the nitrogen atom that
   joins it to the anion, (guanidinioil)acetato: that drawing of a structure. */
export function withJoiningCations(structure) {
  const charges = new Set(structure.atoms.map(atom => Math.sign(atom.q || 0)));
  if (!charges.has(1) || !charges.has(-1)) return structure;
  const linked = (form, atom) => bondsAround(form)[atom].filter(({ i }) => form.atoms[i].el !== 'H').length;
  // Whether the groups on a nitrogen atom, away from the carbon atom of the ion, hold an anionic atom.
  const holdsAnion = (form, atom, center) => {
    const around = bondsAround(form),
      seen = new Set([atom, center]),
      todo = [atom];
    for (const at of todo)
      for (const { i } of around[at]) {
        if (seen.has(i)) continue;
        if (form.atoms[i].q < 0) return true;
        seen.add(i);
        todo.push(i);
      }
    return false;
  };
  return structure.atoms.reduce((form, { q }, i) => {
    const group = q === 1 && delocalizedIon(form, i, bondsAround(form));
    if (!group || (linked(form, i) > 1 && holdsAnion(form, i, group.center))) return form;
    const joined = group.others.filter(
      edge => linked(form, edge.i) > 1 && holdsAnion(form, edge.i, group.center)
    );
    return joined.length === 1 ? withChargeAt(form, group, joined[0]) : form;
  }, structure);
}
const MOST_FORMS = 64;
/* Every drawing of a structure, itself first. */
export function resonanceForms(structure) {
  let forms = [structure];
  structure.atoms.forEach((atom, i) => {
    if (!atom.q || forms.length > MOST_FORMS) return;
    forms = forms.flatMap(form => {
      const group = delocalizedIon(form, i, bondsAround(form));
      return group ? [form, ...group.others.map(edge => withChargeAt(form, group, edge))] : [form];
    });
  });
  return forms;
}
