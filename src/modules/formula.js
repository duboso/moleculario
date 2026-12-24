// Fórmula molecular: contagem de átomos, massa, carga e a ordem dos elementos.
// Compostos orgânicos seguem a ordem de Hill (C, H, depois alfabética). Os demais são escritos como
// os químicos costumam escrevê-los: cátions metálicos primeiro, ácidos oxigenados com os hidrogênios
// ácidos à frente (H2SO4), hidróxidos como OH, hidretos com o elemento central antes do H (NH3) e,
// no resto, os elementos em ordem crescente de eletronegatividade.
import { EL, atomicMass } from './elements.js';

const HYDRIDE_CENTERS = new Set(['B', 'C', 'N', 'Si', 'P']);
function hasOrganicCarbon(atoms, bonds, amap, adj) {
  const carbons = atoms.filter(a => a.el === 'C');
  if (!carbons.length) return false;
  const carbonIds = new Set(carbons.map(a => a.id));
  if (bonds.some(b => carbonIds.has(b.a) && carbonIds.has(b.b))) return true;
  const cyanideOnly = carbons.every(a => {
    const heavy = (adj.get(a.id) || []).filter(e => amap.get(e.n)?.el !== 'H');
    return heavy.length === 1 && amap.get(heavy[0].n)?.el === 'N' && heavy[0].b.o >= 2.8;
  });
  if (cyanideOnly) return false;
  return carbons.some(a => {
    if ((a._h || 0) > 0) return true;
    return (adj.get(a.id) || []).some(e => {
      const other = amap.get(e.n);
      if (!other || other.el === 'H' || other.el === 'O' || EL[other.el]?.metal) return false;
      if (other.el === 'N' && e.b.o >= 2.8) return false;
      return true;
    });
  });
}
function formulaParts(counts, atoms, bonds, amap, adj) {
  const elements = Object.keys(counts),
    alpha = (a, b) => a.localeCompare(b),
    byEN = (a, b) => (EL[a]?.en ?? 3) - (EL[b]?.en ?? 3) || alpha(a, b);
  const fromOrder = order => order.filter(el => (counts[el] || 0) > 0).map(el => [el, counts[el]]);
  if (hasOrganicCarbon(atoms, bonds, amap, adj)) {
    const order = counts.C
      ? ['C'].concat(counts.H ? ['H'] : [], elements.filter(el => el !== 'C' && el !== 'H').sort(alpha))
      : elements.sort(alpha);
    return fromOrder(order);
  }
  const cationAtoms = atoms.filter(
      a =>
        EL[a.el]?.metal ||
        (a.el !== 'H' && (a.q || 0) > 0 && !(adj.get(a.id) || []).some(e => amap.get(e.n)?.el !== 'H'))
    ),
    cationCounts = {};
  for (const atom of cationAtoms) cationCounts[atom.el] = (cationCounts[atom.el] || 0) + 1;
  const cationHydrogens = cationAtoms.reduce(
    (sum, atom) =>
      sum + (atom._h || 0) + (adj.get(atom.id) || []).filter(e => amap.get(e.n)?.el === 'H').length,
    0
  );
  const metals = elements.filter(el => EL[el]?.metal).sort(alpha),
    positive = elements.filter(el => !EL[el]?.metal && el !== 'H' && cationCounts[el]).sort(alpha);
  const prefix = [...metals, ...positive].map(el => [el, cationCounts[el] || 0]);
  const remaining = { ...counts };
  for (const [el, n] of prefix) remaining[el] = Math.max(0, (remaining[el] || 0) - n);
  const central = atoms.filter(a => a.el !== 'H' && a.el !== 'O' && !EL[a.el]?.metal);
  let acidH = 0;
  if (central.length)
    for (const oxygen of atoms)
      if (
        oxygen.el === 'O' &&
        (adj.get(oxygen.id) || []).some(e => {
          const other = amap.get(e.n);
          return other && other.el !== 'H' && other.el !== 'O' && !EL[other.el]?.metal;
        })
      ) {
        acidH += (oxygen._h || 0) + (adj.get(oxygen.id) || []).filter(e => amap.get(e.n)?.el === 'H').length;
      }
  if (acidH > 0) {
    const centers = Object.keys(remaining)
        .filter(el => el !== 'H' && el !== 'O' && (remaining[el] || 0) > 0)
        .sort(byEN),
      parts = prefix.slice();
    const attachedCationH = Math.min(cationHydrogens, remaining.H || 0),
      availableH = Math.max(0, (remaining.H || 0) - attachedCationH);
    if (attachedCationH) parts.push(['H', attachedCationH]);
    parts.push(['H', Math.min(acidH, availableH)]);
    for (const el of centers) parts.push([el, remaining[el]]);
    const otherH = Math.max(0, availableH - acidH);
    if (otherH) parts.push(['H', otherH]);
    if (remaining.O) parts.push(['O', remaining.O]);
    return parts.filter(([, count]) => count > 0);
  }
  if (prefix.length) {
    const parts = prefix.slice(),
      h = Math.min(cationHydrogens, remaining.H || 0),
      positiveO = positive.some(el => el === 'O');
    if (h && positiveO) parts.unshift(['H', h]);
    else if (h) parts.push(['H', h]);
    remaining.H = Math.max(0, (remaining.H || 0) - h);
    const rest = Object.keys(remaining).filter(el => (remaining[el] || 0) > 0);
    const hydroxide =
      rest.length === 2 &&
      rest.includes('H') &&
      rest.includes('O') &&
      atoms.some(
        a =>
          a.el === 'O' &&
          ((a.q || 0) < 0 || metals.length > 0) &&
          ((a._h || 0) > 0 || (adj.get(a.id) || []).some(e => amap.get(e.n)?.el === 'H'))
      );
    for (const el of hydroxide ? ['O', 'H'] : rest.sort(byEN))
      if ((remaining[el] || 0) > 0) parts.push([el, remaining[el]]);
    return parts.filter(([, count]) => count > 0);
  }
  const nonHydrogen = elements.filter(el => el !== 'H');
  if (elements.length === 2 && counts.H && nonHydrogen.length === 1 && HYDRIDE_CENTERS.has(nonHydrogen[0]))
    return fromOrder([nonHydrogen[0], 'H']);
  return fromOrder(elements.slice().sort(byEN));
}

/* A fórmula de uma estrutura: `atoms` com id, el, q e _h (hidrogênios implícitos); `bonds` com a, b
   (ids dos átomos) e o (ordem). Devolve as partes [elemento, quantidade] em ordem, a carga total e
   a massa molar em g/mol. Os isótopos indicados vêm à parte, depois do elemento: [elemento,
   quantidade, número de massa]. */
export function molecularFormula(atoms, bonds) {
  const amap = new Map(atoms.map(atom => [atom.id, atom])),
    adj = new Map(atoms.map(atom => [atom.id, []]));
  for (const bond of bonds) {
    adj.get(bond.a)?.push({ n: bond.b, b: bond });
    adj.get(bond.b)?.push({ n: bond.a, b: bond });
  }
  const counts = {},
    labelled = {};
  let mass = 0,
    charge = 0;
  for (const atom of atoms) {
    counts[atom.el] = (counts[atom.el] || 0) + 1;
    if (atom.isotope)
      (labelled[atom.el] ??= new Map()).set(atom.isotope, (labelled[atom.el].get(atom.isotope) || 0) + 1);
    mass += atomicMass(atom.el, atom.isotope);
    charge += atom.q || 0;
    if (atom._h) {
      counts.H = (counts.H || 0) + atom._h;
      mass += atom._h * EL.H.m;
    }
  }
  const parts = formulaParts(counts, atoms, bonds, amap, adj).flatMap(([el, n]) => {
    // Um elemento pode vir em duas partes (H2SO4 com H em separado): cada isótopo sai na primeira em que cabe.
    const out = [];
    for (const [isotope, count] of [...(labelled[el] ?? [])].sort((a, b) => a[0] - b[0])) {
      const taken = Math.min(count, n);
      if (!taken) continue;
      out.push([el, taken, isotope]);
      labelled[el].set(isotope, count - taken);
      n -= taken;
    }
    return n ? [[el, n], ...out] : out;
  });
  return { parts, charge, mass };
}
