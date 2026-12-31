// A ressonância de uma estrutura, para os desenhos 2D e 3D e para as medidas da geometria: por onde os elétrons π se
// espalham e que cargas vão com eles.
//
// A regra é uma só: átomos vizinhos com orbitais p paralelos, unidos por uma ligação simples, formam um sistema conjugado.
// Têm orbital p disponível:
//   - os dois átomos de uma ligação dupla ou tripla;
//   - um átomo sem ligação π com um par livre (o O de um éster, o N de uma amida ou do pirrol, um carbânion);
//   - um átomo com um orbital vazio (carbocátion, boro) ou com um elétron desemparelhado.
// Pelo menos um dos dois vizinhos tem ligação π ou orbital vazio: dois pares livres lado a lado não se espalham.
//
// Também se espalham os elétrons em volta de um átomo que só tem ligações duplas, todas com átomos de ponta com pares livres
// (CO₂, SO₂, SO₃): o orbital p dele é um só para mais de uma delas ou, numa molécula linear, cada um fica paralelo a um par
// livre do átomo do outro lado. Um centro tetraédrico ou piramidal (XeO₃, XeO₄) não tem esse orbital. O Si e o Ge ficam de
// fora: SiO₂ e GeO₂ são redes de ligações simples, e não moléculas com ligações duplas.
//
// Duas exceções:
//   - um centro com mais ligações do que o octeto permite (S de um sulfato, P de um fosfato, Cl de um perclorato) só
//     espalha a carga entre os átomos ligados a ele, e só quando há um com carga negativa;
//   - num anel de 4n átomos com ligações duplas alternadas, como o ciclo-octatetraeno e o ciclobutadieno, as duplas ficam
//     no lugar, e as ligações simples dele não conjugam.
import { hydrogensOf, lonePairCount, nonbondingElectrons } from './chemistry.js';
import { EL } from './elements.js';
import { findRings } from './graph.js';

// Quantas ligações cada elemento faz sem passar do octeto, com carga 0.
const OCTET_BONDS = {
  N: 3,
  P: 3,
  As: 3,
  Sb: 3,
  O: 2,
  S: 2,
  Se: 2,
  Te: 2,
  F: 1,
  Cl: 1,
  Br: 1,
  I: 1,
  Xe: 0
};

// Quantos elétrons tem cada tipo de orbital p (orbitalsOf).
const ORBITAL_ELECTRONS = { pi: 1, expanded: 1, pair: 2, empty: 0, single: 1 };

/* O grafo por posição: { atoms, ends: [[a, b]…], orders, charges, around: [[{ to, bond }…]…], hydrogens, sums }. */
function indexed({ atoms, bonds }) {
  const at = new Map(atoms.map((atom, i) => [atom.id ?? i, i])),
    ends = bonds.map(({ a, b }) => [at.get(a), at.get(b)]),
    orders = bonds.map(({ o }) => o),
    around = atoms.map(() => []);
  ends.forEach(([a, b], bond) => {
    around[a].push({ to: b, bond });
    around[b].push({ to: a, bond });
  });
  const sumAt = i => around[i].reduce((sum, { bond }) => sum + orders[bond], 0),
    hydrogens = atoms.map((atom, i) => hydrogensOf(atom, sumAt(i)));
  return {
    atoms,
    ends,
    around,
    hydrogens,
    orders,
    charges: atoms.map(({ q }) => q || 0),
    sumAt
  };
}
/* Um N⁻ terminal de duas duplas acumuladas (N⁻=N⁺=N–R, N⁻=C=O) passa à forma com a tripla (N≡N⁺–N⁻–R, N≡C–O⁻), em que a
   carga está ao lado de uma ligação π. As duas formas contribuem, e o resultado é o mesmo com qualquer uma desenhada. */
function openCumulated({ atoms, around, orders, charges }) {
  atoms.forEach(({ el }, end) => {
    if (el !== 'N' || charges[end] !== -1 || around[end].length !== 1) return;
    const [{ to: middle, bond }] = around[end],
      other = around[middle].find(edge => edge.bond !== bond);
    if (orders[bond] !== 2 || around[middle].length !== 2 || orders[other.bond] !== 2) return;
    orders[bond] = 3;
    orders[other.bond] = 1;
    charges[end] = 0;
    charges[other.to] -= 1;
  });
}
/* Os anéis: { atoms, bonds }. */
function ringsOf({ atoms, ends, around }) {
  return findRings(atoms.length, ends).map(ring => ({
    atoms: ring,
    bonds: ring.map((atom, k) => around[atom].find(({ to }) => to === ring[(k + 1) % ring.length]).bond)
  }));
}
/* O orbital p de cada átomo: 'pi', 'expanded' (π além do octeto), 'pair', 'empty', 'single' ou null. */
function orbitalsOf({ atoms, around, orders, charges, hydrogens, sumAt }) {
  return atoms.map(({ el }, i) => {
    if (EL[el]?.metal || el === 'H') return null;
    const q = charges[i],
      sum = sumAt(i);
    if (around[i].some(({ bond }) => orders[bond] === 2 || orders[bond] === 3))
      return sum + hydrogens[i] > (OCTET_BONDS[el] ?? Infinity) + q ? 'expanded' : 'pi';
    if (!around[i].length) return null;
    const electrons = nonbondingElectrons(el, q, sum + hydrogens[i]) ?? 0;
    if (electrons % 2 === 1) return 'single';
    // Um carbeno guarda o par no plano e tem o orbital p vazio.
    if (el === 'C' && q === 0) return electrons === 2 ? 'empty' : null;
    if (lonePairCount(el, q, sum, hydrogens[i]) > 0) return 'pair';
    const isEmpty = (el === 'C' && q === 1) || (el === 'B' && q === 0);
    return isEmpty && sum + hydrogens[i] === 3 ? 'empty' : null;
  });
}
/* As ligações simples entre orbitais p que conjugam. */
function linksOf({ ends, orders, charges, around }, orbitals, rings) {
  const inRing = new Set(rings.flatMap(({ bonds }) => bonds)),
    isFixed = ({ atoms }) =>
      atoms.length % 4 === 0 &&
      atoms.every(
        atom =>
          orbitals[atom] === 'pi' && around[atom].some(({ bond }) => orders[bond] === 2 && inRing.has(bond))
      ),
    fixed = new Set(rings.filter(isFixed).flatMap(({ bonds }) => bonds));
  for (const ring of rings) if (!isFixed(ring)) for (const bond of ring.bonds) fixed.delete(bond);
  const accepts = (a, b) => {
    const [one, other] = [orbitals[a], orbitals[b]];
    if (one === 'expanded') return other === 'pair' && charges[b] < 0;
    if (one === 'pi') return other !== null && other !== 'expanded';
    return one === 'empty' && other === 'pair';
  };
  return new Set(
    ends.flatMap(([a, b], bond) =>
      orders[bond] === 1 && !fixed.has(bond) && (accepts(a, b) || accepts(b, a)) ? [bond] : []
    )
  );
}
/* Os átomos que só têm ligações duplas com átomos de ponta com pares livres: Map átomo → { bonds, isLinear, electrons }, com os
   elétrons que ele dá aos orbitais p. */
function hubsOf({ atoms, around, orders, charges, hydrogens, sumAt }) {
  const hubs = new Map(),
    formsNetwork = el => el === 'Si' || el === 'Ge',
    isMain = i => !EL[atoms[i].el]?.metal && !hydrogens[i],
    isEnd = ({ to, bond }) =>
      orders[bond] === 2 &&
      around[to].length === 1 &&
      isMain(to) &&
      lonePairCount(atoms[to].el, charges[to], 2, 0) > 0;
  atoms.forEach(({ el }, i) => {
    const bonds = around[i].map(({ bond }) => bond);
    if (bonds.length < 2 || !isMain(i) || formsNetwork(el) || !around[i].every(isEnd)) return;
    const others = nonbondingElectrons(el, charges[i], sumAt(i)) ?? 0,
      // Um elétron sozinho fica no plano das ligações (NO₂); com um par no plano, ele fica no orbital p (ClO₂).
      inPlane = others === 3 ? 1 : Math.ceil(others / 2);
    if (bonds.length + inPlane <= 3)
      hubs.set(i, {
        bonds,
        isLinear: bonds.length + inPlane === 2,
        electrons: bonds.length + (others === 3 ? 1 : 0)
      });
  });
  return hubs;
}
/* Os sistemas conjugados, cada um com as suas ligações. As duas ligações π de um átomo com duas duplas acumuladas são
   perpendiculares e ficam em sistemas separados; as de um centro com octeto expandido ficam juntas. */
function systemsOf({ around, ends, orders }, orbitals, links) {
  const isPi = bond => orders[bond] === 2 || orders[bond] === 3,
    seen = new Set(),
    systems = [];
  for (const link of links) {
    if (seen.has(link)) continue;
    const bonds = [link];
    seen.add(link);
    for (const bond of bonds) {
      for (const atom of ends[bond])
        for (const { bond: next } of around[atom]) {
          if (seen.has(next) || !(links.has(next) || isPi(next))) continue;
          if (isPi(next) && isPi(bond) && orbitals[atom] !== 'expanded') continue;
          seen.add(next);
          bonds.push(next);
        }
    }
    systems.push(bonds);
  }
  return systems;
}
/* Os átomos a que a carga ou o elétron de `start` chega: por uma ligação que conjuga e pela π seguinte, quantas vezes der.
   `takesPairs`: uma carga positiva também passa a um átomo neutro que cede um par livre. */
function reachedFrom({ around, orders, charges }, orbitals, links, start, takesPairs, avoided = null) {
  const reached = new Set([start]);
  for (const atom of reached) {
    if (orbitals[atom] === 'pair' && takesPairs) continue;
    for (const { to: next, bond } of around[atom]) {
      if (!links.has(bond) || next === avoided) continue;
      if (takesPairs && orbitals[next] === 'pair' && charges[next] === 0) reached.add(next);
      for (const { to: end, bond: pi } of around[next])
        if ((orders[pi] === 2 || orders[pi] === 3) && end !== avoided) reached.add(end);
    }
  }
  return reached;
}
/* As cargas e os elétrons desemparelhados que se espalham: [{ kind, charge, carriers }]. Os que alcançam os mesmos átomos
   ficam juntos. */
function mobileCharges(graph, orbitals, links) {
  const { atoms, around, orders, charges } = graph,
    found = [];
  atoms.forEach((_, i) => {
    const q = charges[i],
      orbital = orbitals[i];
    let kind = q < 0 ? 'negative' : 'positive',
      carriers = null;
    if (orbital === 'pair' && q < 0) carriers = reachedFrom(graph, orbitals, links, i, false);
    else if (orbital === 'empty' && q > 0) carriers = reachedFrom(graph, orbitals, links, i, true);
    else if (orbital === 'single' && q === 0) {
      kind = 'radical';
      carriers = reachedFrom(graph, orbitals, links, i, false);
    } else if (orbital === 'pi' && q > 0) {
      // Um N⁺ ou O⁺ com ligação dupla só perde a carga para um átomo que ceda um par livre.
      const { to } = around[i].find(({ bond }) => orders[bond] > 1),
        donors = [...reachedFrom(graph, orbitals, links, to, true, i)].filter(
          atom => orbitals[atom] === 'pair'
        );
      carriers = new Set([i, ...donors]);
    }
    if (!carriers || carriers.size < 2) return;
    let merged = { kind, charge: q, carriers };
    for (const other of found.filter(entry => entry.kind === kind))
      if ([...other.carriers].some(atom => merged.carriers.has(atom))) {
        found.splice(found.indexOf(other), 1);
        merged = {
          kind,
          charge: merged.charge + other.charge,
          carriers: new Set([...other.carriers, ...merged.carriers])
        };
      }
    found.push(merged);
  });
  return found;
}
/* O átomo mais perto de todos os que levam a carga: o C de um carboxilato, o S de um sulfato. */
function middleOf({ around }, bonds, carriers) {
  const total = new Map();
  for (const carrier of carriers) {
    const distance = new Map([[carrier, 0]]);
    for (const [atom, steps] of distance)
      for (const { to, bond } of around[atom])
        if (bonds.has(bond) && !distance.has(to)) distance.set(to, steps + 1);
    // Ao quadrado, para o meio de uma cadeia vencer os outros átomos dela.
    for (const [atom, steps] of distance) total.set(atom, (total.get(atom) ?? 0) + steps ** 2);
  }
  return [...total].reduce((best, entry) => (entry[1] < best[1] ? entry : best))[0];
}

/* O que muda no desenho:
     systems   os sistemas conjugados, cada um com os ids das suas ligações;
     bonds     Map id da ligação → quantas linhas inteiras ela tem;
     rings     os anéis em que todas as ligações conjugam, cada um com os ids dos átomos na ordem;
     charges   as cargas espalhadas, { kind: 'negative' | 'positive' | 'radical', charge, carriers (ids) } e o lugar delas:
               `ring` (ids do anel que leva mais da metade dos átomos) ou `center` (id do átomo no meio deles);
     carriers  Set dos ids dos átomos que levam alguma dessas cargas;
     lonePairs Map id → quantos pares livres participam e não aparecem no átomo;
     electrons Map id → quantos elétrons tem o orbital p com que cada átomo participa. */
export function resonanceHybrid(molecule) {
  const graph = indexed(molecule),
    { atoms, orders, charges, hydrogens, sumAt } = graph,
    pairsAt = i => lonePairCount(atoms[i].el, charges[i], sumAt(i), hydrogens[i]),
    drawnPairs = atoms.map((_, i) => pairsAt(i)),
    idOf = i => atoms[i].id ?? i,
    bondIdOf = i => molecule.bonds[i].id ?? i;
  openCumulated(graph);
  const rings = ringsOf(graph),
    orbitals = orbitalsOf(graph),
    links = linksOf(graph, orbitals, rings),
    hubs = hubsOf(graph),
    systems = [...systemsOf(graph, orbitals, links), ...[...hubs.values()].map(({ bonds }) => bonds)],
    conjugated = new Set(systems.flat()),
    loops = rings.filter(({ bonds }) => bonds.every(bond => conjugated.has(bond))),
    hybrid = {
      systems: systems.map(bonds => bonds.map(bondIdOf)),
      bonds: new Map(),
      rings: loops.map(ring => ring.atoms.map(idOf)),
      charges: [],
      carriers: new Set(),
      lonePairs: new Map(),
      electrons: new Map(
        [...new Set([...conjugated].flatMap(bond => graph.ends[bond]))].map(i => [
          idOf(i),
          ORBITAL_ELECTRONS[orbitals[i]]
        ])
      )
    },
    // No íon azida, os dois pares do N²⁻ participam, um de cada lado da ligação.
    isDoubleDonor = i => orbitals[i] === 'pair' && charges[i] === -2;
  for (const bond of conjugated) {
    const facesDoubleDonor = graph.ends[bond].some(atom =>
      graph.around[atom].some(({ to, bond: link }) => links.has(link) && isDoubleDonor(to))
    );
    hybrid.bonds.set(bondIdOf(bond), orders[bond] === 3 && !facesDoubleDonor ? 2 : 1);
  }
  atoms.forEach((_, i) => {
    const shares = orbitals[i] === 'pair' && graph.around[i].some(({ bond }) => links.has(bond)),
      hidden = drawnPairs[i] - pairsAt(i) + (shares ? (isDoubleDonor(i) ? 2 : 1) : 0);
    if (hidden) hybrid.lonePairs.set(idOf(i), hidden);
  });
  for (const [i, { isLinear, electrons }] of hubs) {
    hybrid.electrons.set(idOf(i), electrons);
    // Um par de cada ponta de uma molécula linear está no plano da ligação π do outro lado.
    if (isLinear) for (const { to } of graph.around[i]) hybrid.lonePairs.set(idOf(to), 1);
  }
  const used = new Set();
  for (const { kind, charge, carriers } of mobileCharges(graph, orbitals, links)) {
    const ring = loops.find(
      loop => !used.has(loop) && loop.atoms.filter(atom => carriers.has(atom)).length > carriers.size / 2
    );
    if (ring) used.add(ring);
    for (const atom of carriers) hybrid.carriers.add(idOf(atom));
    hybrid.charges.push({
      kind,
      charge,
      carriers: [...carriers].map(idOf),
      ...(ring ? { ring: ring.atoms.map(idOf) } : { center: idOf(middleOf(graph, conjugated, carriers)) })
    });
  }
  return hybrid;
}

/* Os grupos de átomos que dividem por igual uma carga que se espalha: { sign, atoms (posições) }. São os do mesmo elemento
   do átomo em que ela foi desenhada (os cinco C do ciclopentadienila; do fenolato, só o O). */
export function sharedCharges({ atoms, bonds }) {
  if (!atoms.some(({ q }) => q)) return [];
  return resonanceHybrid({
    atoms: atoms.map((atom, id) => ({ ...atom, id })),
    bonds
  })
    .charges.filter(({ kind }) => kind !== 'radical')
    .map(({ kind, carriers }) => {
      const sign = kind === 'negative' ? -1 : 1,
        drawn = carriers.find(i => Math.sign(atoms[i].q || 0) === sign);
      return {
        sign,
        atoms: carriers.filter(i => atoms[i].el === atoms[drawn]?.el)
      };
    })
    .filter(group => group.atoms.length > 1);
}
/* Os grupos que dividem uma carga negativa. */
export const sharedAnions = molecule =>
  sharedCharges(molecule)
    .filter(({ sign }) => sign < 0)
    .map(({ atoms }) => atoms);
