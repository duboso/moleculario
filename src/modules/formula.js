// Fórmula molecular: contagem de átomos, massa, carga e a ordem dos elementos.
// Compostos orgânicos seguem a ordem de Hill (C, H, depois alfabética). Os demais seguem o Red Book da IUPAC (IR-4):
// - sais: cada íon com vários átomos fica junto, entre parênteses se repetido, com os cátions antes dos ânions (IR-4.4.3.4);
// - água e outras moléculas à parte: depois de um ponto (IR-4.4.3.5);
// - ácidos oxigenados: os hidrogênios ácidos à frente (H2SO4, H2PHO3; IR-4.4.3.2);
// - cadeias de três elementos: na ordem das ligações (SCN; IR-4.4.3.3);
// - no resto, os elementos em ordem crescente de eletronegatividade, com o elemento central antes do H (NH3).
import { EL, atomicMass, isPlaceholder } from './elements.js';

const HYDRIDE_CENTERS = new Set(['B', 'C', 'N', 'Si', 'P']);
/* Cianato, tiocianato e semelhantes: três átomos em linha, N, C e um calcogênio, escritos na ordem das ligações, a
   partir da ponta com a carga ou o hidrogênio. Devolve os símbolos, ou null. */
function pseudohalideChain(atoms, amap, adj) {
  const heavy = atoms.filter(atom => atom.el !== 'H'),
    middle = heavy.find(atom => atom.el === 'C');
  if (heavy.length !== 3 || !middle || !isPseudohalideCarbon(middle, amap, adj)) return null;
  const ends = heavy.filter(atom => atom !== middle),
    nitrogen = ends.find(atom => atom.el === 'N'),
    chalcogen = ends.find(atom => ['O', 'S', 'Se'].includes(atom.el));
  if (!nitrogen || !chalcogen) return null;
  const isMarked = atom => (atom.q || 0) < 0 || hydrogensOn(atom, amap, adj) > 0;
  return isMarked(nitrogen) ? ['N', 'C', chalcogen.el] : [chalcogen.el, 'C', 'N'];
}
/* Se o carbono, sem hidrogênios, só está ligado a um N e a um calcogênio, os dois sem outros vizinhos. */
function isPseudohalideCarbon(carbon, amap, adj) {
  const ends = adj.get(carbon.id).map(e => amap.get(e.n));
  return (
    !carbon._h &&
    ends.length === 2 &&
    ends.some(atom => atom.el === 'N') &&
    ends.some(atom => ['O', 'S', 'Se'].includes(atom.el)) &&
    ends.every(atom => adj.get(atom.id).every(e => e.n === carbon.id || amap.get(e.n).el === 'H'))
  );
}
const hydrogensOn = (atom, amap, adj) =>
  (atom._h || 0) + adj.get(atom.id).filter(e => amap.get(e.n)?.el === 'H').length;
/* A hidroxilamina e os silanóis: um só centro com hidrogênios próprios em que todo oxigênio é um OH (NH2OH, SiH3OH). Os
   outros centros seguem a ordem dos ácidos (H2PHO2). Devolve as partes, ou null. */
function hydroxyHydride(atoms, amap, adj) {
  const [center, ...others] = atoms.filter(atom => atom.el !== 'H' && atom.el !== 'O'),
    oxygens = atoms.filter(atom => atom.el === 'O'),
    hydrogens = center && hydrogensOn(center, amap, adj);
  if (others.length || !hydrogens || !oxygens.length || !['N', 'Si', 'Ge'].includes(center.el)) return null;
  if (center.el === 'N' && oxygens.length > 1) return null;
  const isHydroxy = oxygen =>
    hydrogensOn(oxygen, amap, adj) === 1 && adj.get(oxygen.id).some(e => e.n === center.id);
  if (!oxygens.every(isHydroxy)) return null;
  return [[center.el, 1], ['H', hydrogens], ...hydroxyGroup(oxygens.length)];
}
const hydroxyGroup = count =>
  count > 1
    ? [
        [
          [
            ['O', 1],
            ['H', 1]
          ],
          count
        ]
      ]
    : [
        ['O', 1],
        ['H', 1]
      ];
function hasOrganicCarbon(atoms, bonds, amap, adj) {
  const carbons = atoms.filter(a => a.el === 'C' && !isPseudohalideCarbon(a, amap, adj));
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
  // R–OH, R–NH₂: os grupos quaisquer na frente, e os hidrogênios no fim.
  const groups = elements.filter(isPlaceholder).sort(alpha);
  if (groups.length) {
    const others = elements.filter(el => !isPlaceholder(el) && el !== 'H').sort(byEN);
    return fromOrder([...groups, ...others, 'H']);
  }
  const hydroxy = hydroxyHydride(atoms, amap, adj);
  if (hydroxy) return hydroxy;
  const chain = pseudohalideChain(atoms, amap, adj);
  if (chain) return [...(counts.H ? [['H', counts.H]] : []), ...chain.map(el => [el, 1])];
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
    const otherH = Math.max(0, availableH - acidH),
      // Os grupos NH2 presos a um só tipo de centro ácido vêm depois dele: HSO3NH2.
      nitrogens = central.filter(atom => atom.el === 'N'),
      isAmide =
        centers.length === 2 &&
        nitrogens.length > 0 &&
        nitrogens.every(atom => !adj.get(atom.id).some(e => amap.get(e.n)?.el === 'O')) &&
        nitrogens.reduce((sum, atom) => sum + hydrogensOn(atom, amap, adj), 0) === otherH &&
        otherH > 0,
      side = isAmide ? ['N'] : [],
      hydrogenParts = otherH ? [['H', otherH]] : [];
    for (const el of centers) if (!side.includes(el)) parts.push([el, remaining[el]]);
    if (!side.length) parts.push(...hydrogenParts);
    if (remaining.O) parts.push(['O', remaining.O]);
    for (const el of side) parts.push([el, remaining[el]]);
    if (side.length) parts.push(...hydrogenParts);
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
    if (hydroxide && remaining.O === remaining.H)
      return [...parts.filter(([, count]) => count > 0), ...hydroxyGroup(remaining.O)];
    for (const el of hydroxide ? ['O', 'H'] : rest.sort(byEN))
      if ((remaining[el] || 0) > 0) parts.push([el, remaining[el]]);
    return parts.filter(([, count]) => count > 0);
  }
  const nonHydrogen = elements.filter(el => el !== 'H');
  if (elements.length === 2 && counts.H && nonHydrogen.length === 1 && HYDRIDE_CENTERS.has(nonHydrogen[0]))
    return fromOrder([nonHydrogen[0], 'H']);
  return fromOrder(elements.slice().sort(byEN));
}

/* Os grupos de átomos ligados entre si, na ordem do primeiro átomo de cada um. */
function componentsOf(atoms, amap, adj) {
  const seen = new Set(),
    components = [];
  for (const first of atoms) {
    if (seen.has(first.id)) continue;
    seen.add(first.id);
    const component = [first];
    for (const atom of component)
      for (const { n } of adj.get(atom.id))
        if (!seen.has(n) && amap.has(n)) {
          seen.add(n);
          component.push(amap.get(n));
        }
    components.push(component);
  }
  return components;
}
/* As partes [elemento ou grupo, quantidade, número de massa] de um conjunto de átomos. */
function partsOf(atoms, bonds, amap, adj) {
  const ids = new Set(atoms.map(atom => atom.id)),
    counts = {},
    labelled = {};
  for (const atom of atoms) {
    counts[atom.el] = (counts[atom.el] || 0) + 1;
    if (atom._h) counts.H = (counts.H || 0) + atom._h;
    if (atom.isotope)
      (labelled[atom.el] ??= new Map()).set(atom.isotope, (labelled[atom.el].get(atom.isotope) || 0) + 1);
  }
  const inside = bonds.filter(bond => ids.has(bond.a)),
    parts = formulaParts(counts, atoms, inside, amap, adj);
  // Com um isótopo dentro de um grupo repetido, o grupo se abre, para o número de massa ficar em um só átomo.
  const isLabelled = Object.keys(labelled).length > 0,
    flat = parts.flatMap(([unit, n]) =>
      isLabelled && Array.isArray(unit) ? unit.map(([el, m]) => [el, m * n]) : [[unit, n]]
    );
  return flat.flatMap(([el, n]) => {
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
}
/* Junta os iguais: [{ parts, count }], na ordem em que aparecem. */
function tally(list) {
  const found = new Map();
  for (const parts of list) {
    const key = JSON.stringify(parts);
    if (found.has(key)) found.get(key).count++;
    else found.set(key, { parts, count: 1 });
  }
  return [...found.values()];
}
const firstSymbol = parts => (Array.isArray(parts[0][0]) ? firstSymbol(parts[0][0]) : parts[0][0]),
  byFirstSymbol = (a, b) => firstSymbol(a.parts).localeCompare(firstSymbol(b.parts));
/* A fórmula de um sal: `ions` são os conjuntos de átomos dos íons. */
function saltParts(ions, chargeOf, bonds, amap, adj) {
  const isMetal = parts => EL[firstSymbol(parts)]?.metal,
    unitsOf = sign =>
      tally(
        ions
          .filter(ion => Math.sign(chargeOf(ion)) === sign)
          .map(ion => {
            const parts = partsOf(ion, bonds, amap, adj);
            // Sozinho, o hidróxido é HO⁻; em um sal, OH.
            const isHydroxide = parts.length === 2 && parts[0][0] === 'H' && parts[1][0] === 'O';
            return isHydroxide && sign < 0 && parts.every(([, n]) => n === 1) ? parts.reverse() : parts;
          })
      ).sort((a, b) => (sign > 0 && !isMetal(a.parts) - !isMetal(b.parts)) || byFirstSymbol(a, b));
  const cations = unitsOf(1),
    anions = unitsOf(-1),
    written = ({ parts, count }, isGrouped) => {
      if (count === 1) return isGrouped && parts.length > 1 ? [[parts, 1]] : parts;
      const [[unit, n, isotope]] = parts;
      return parts.length === 1 && n === 1 ? [[unit, count, isotope]] : [[parts, count]];
    };
  // Depois de outro ânion, um com vários átomos vai entre parênteses, mesmo sozinho: MgCl(OH).
  return [...cations.flatMap(unit => written(unit)), ...anions.flatMap((unit, i) => written(unit, i > 0))];
}

/* A fórmula de uma estrutura: `atoms` com id, el, q e _h (hidrogênios implícitos); `bonds` com a, b (ids dos átomos) e o
   (ordem). Devolve a carga total, a massa molar em g/mol (null, com um
   grupo ou átomo qualquer) e `terms`, separados por um ponto: { count, parts }, em que cada
   parte é [elemento, quantidade, número de massa, se indicado] ou [partes de um grupo entre parênteses, quantidade]. */
export function molecularFormula(atoms, bonds) {
  const amap = new Map(atoms.map(atom => [atom.id, atom])),
    adj = new Map(atoms.map(atom => [atom.id, []]));
  for (const bond of bonds) {
    adj.get(bond.a)?.push({ n: bond.b, b: bond });
    adj.get(bond.b)?.push({ n: bond.a, b: bond });
  }
  let mass = 0,
    charge = 0;
  for (const atom of atoms) {
    mass += atomicMass(atom.el, atom.isotope) + (atom._h || 0) * EL.H.m;
    charge += atom.q || 0;
  }
  const chargeOf = component => component.reduce((sum, atom) => sum + (atom.q || 0), 0),
    isWater = component => {
      const oxygens = component.filter(atom => atom.el !== 'H');
      return (
        !chargeOf(component) &&
        oxygens.length === 1 &&
        oxygens[0].el === 'O' &&
        hydrogensOn(oxygens[0], amap, adj) === 2
      );
    },
    components = componentsOf(atoms, amap, adj),
    waters = components.filter(isWater),
    others = components.filter(component => !isWater(component)),
    rest = others.flat(),
    terms = [];
  if (rest.length && hasOrganicCarbon(rest, bonds, amap, adj))
    terms.push({ count: 1, parts: partsOf(rest, bonds, amap, adj) });
  else {
    const ions = others.filter(component => chargeOf(component));
    if (ions.length === 1) terms.push({ count: 1, parts: partsOf(ions[0], bonds, amap, adj) });
    else if (ions.length) terms.push({ count: 1, parts: saltParts(ions, chargeOf, bonds, amap, adj) });
    terms.push(
      ...tally(
        others
          .filter(component => !chargeOf(component))
          .map(component => partsOf(component, bonds, amap, adj))
      )
    );
    terms.sort((a, b) => a.count - b.count || byFirstSymbol(a, b));
  }
  terms.push(...tally(waters.map(water => partsOf(water, bonds, amap, adj))));
  return { terms, charge, mass: atoms.some(({ el }) => isPlaceholder(el)) ? null : mass };
}
