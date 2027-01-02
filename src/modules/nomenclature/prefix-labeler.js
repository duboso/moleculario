/* The substituent prefixes of a substitutive name on its parent (P-29, P-6x): the prefix of each bond that leaves
   the parent, by the atom it leads to. What lies deeper in a group is described in substituents.js. */
import { CHALCOGENS, HALOGENS } from '../elements.js';
import {
  aminoGroupPrefix,
  anionicGroup,
  cationicPrefix,
  isMononuclearyl,
  describeMononuclearylGroup,
  describeNitrogenOxideGroup,
  describeChalcogenPair,
  describeRingSubstituent,
  describeAlkyl,
  describeAlkylidene,
  isInorganicAcyl,
  isOxoanionAcyl,
  heteroSubstituentPrefix,
  describeGroup,
  iminoPrefix,
  isImidoylCarbon,
  describeYlidene,
  ylideneaminoPrefix,
  oxalicPrefix,
  isOxoacidAcyl,
  compoundOfFragment,
  describeSubstitutedAcylamino,
  describeNitrogenChainGroup,
  describeSulfurGroup,
  CHALCOGENYL_ENDINGS,
  describeNitrogenSubstituent
} from './substituents.js';
import {
  simplePrefix,
  chalcogenylPrefix,
  oxyPrefix,
  aminoPrefix,
  hydrazinylPrefix,
  withStereodescriptors,
  isPrefix
} from './name-tree.js';
import {
  isIsocyanoGroup,
  isDoubleChalcogen,
  isSulfurAcyl,
  isAmideSulfur,
  isOxyNitrogen,
  isAzidoGroup,
  isDiazoGroup,
  isNitrosoGroup,
  isocyanatePrefixName,
  isNitroOrNitroso,
  isNitroGroup,
  isAmidoCarbon,
  isHydrazideCarbon,
  isHydrazonoylCenter,
  isNitrogenChalcogenGroup,
  collectConnectedAtoms,
  stereodescriptorsOf,
  isAminoNitrogen,
  heavyEdges
} from './perception.js';
import { isRingAtom } from './ring-perception.js';
import { REPLACEMENT_CHALCOGENS } from './replacement-chalcogens.js';
import { oxygenKind, suffixForm, chalcogenOfKind } from './suffixes.js';
import { extractAcidFragment, extractSubstructure } from './functional-class.js';
import {
  acylaminoPrefixOf,
  acylhydrazidoPrefixOf,
  isHydrazonamido,
  isImidohydrazido
} from './acyl-prefixes.js';
/* Names the substituent prefixes attached to the parent of a substitutive name: for each bond from
   a parent atom to a non-parent atom, externalLabel gives the prefix that describes everything on
   that side (P-29, P-6x), or null when it cannot be named. isDetachablePrefix tells whether a
   group on a principal-group center is a prefix rather than part of the suffix. The labeler
   reads the principal group and parent as they stand when called. */
export function createPrefixLabeler(view, groups, principal, parent, namer) {
  const labeling = {
    ...{ view, groups, principal, parent, namer },
    // Every principal group of the structure: the parent chosen later keeps only its own in
    // principal.centers.
    principalCenters: new Set(principal.allCenters ?? principal.centers ?? []),
    amineNitrogens: new Map((principal.amineGroups ?? []).map(group => [group.nitrogen, group])),
    // The prefixes named from an amide or a hydrazide, by the bond or the atoms that fix it.
    amidoPrefixes: new Map()
  };
  return {
    externalLabel: (c, e, path) => externalLabel(labeling, c, e, path),
    isDetachablePrefix: (c, label) => isDetachablePrefix(principal, c, label),
    suffixNitrogenPrefixes: (c, e) => suffixNitrogenPrefixes(labeling, c, e)
  };
}
/* The prefix `makePrefix` gives, or null, made once for each key of a labeler. */
function amidoPrefix({ amidoPrefixes }, key, makePrefix) {
  if (!amidoPrefixes.has(key)) amidoPrefixes.set(key, makePrefix() || null);
  return amidoPrefixes.get(key);
}
/* The prefix of the group that edge `e` of the parent atom `c` leads to, by its first atom; `path` are the atoms
   that are not of the group. */
function externalLabel(labeling, c, e, path) {
  const { view, parent, namer } = labeling,
    { atoms, adj } = view;
  const atom = atoms[e.i],
    el = atom.el;
  const anionic = anionicGroup(e.i, c, adj, atoms);
  if (anionic) return simplePrefix(anionic.name);
  // P-61.9: isocyano, -N⁺≡C⁻.
  if (e.o === 1 && isIsocyanoGroup(e.i, c, adj, atoms)) return simplePrefix('isociano');
  const oxide = describeNitrogenOxideGroup(e.i, c, new Set(path), adj, atoms, namer);
  if (oxide !== undefined) return oxide;
  // P-73.6: a cationic group (azanioil, trimetilfosfanioil), named from its cation.
  if (atom.q === 1 && !parent.sideRingCore?.includes(e.i)) {
    const cation = cationicPrefix(e.i, e, new Set(path), adj, atoms, namer);
    if (cation) return cation;
  }
  // A ring heteroatom with the free valence: a heteromonocycle substituent (1H-pirrol-1-il).
  if (el !== 'C' && e.o === 1 && parent.sideRingCore?.includes(e.i))
    return describeRingGroup(labeling, e.i, path);
  // P-29.3, P-68: silil, trimetilsilil, dimetilfosfanil, boranil.
  const mononuclearyl =
    isMononuclearyl(e.i, adj, atoms) && describeMononuclearylGroup(e.i, c, new Set(path), adj, atoms, namer);
  if (mononuclearyl) return mononuclearyl;
  if (el === 'C') return carbonLabel(labeling, c, e, path);
  const pair =
    e.o === 1 &&
    adj[e.i].some(
      x =>
        x.i !== c &&
        CHALCOGENS.includes(atoms[x.i].el) &&
        (atoms[x.i].el + el !== 'OO' ||
          // Three chalcogen atoms or more (trioxidanil, (metilsulfanil)peroxi).
          adj[x.i].some(y => y.i !== e.i && CHALCOGENS.includes(atoms[y.i].el)))
    )
      ? describeChalcogenPair(e.i, c, new Set(path), adj, atoms, namer)
      : undefined;
  if (pair !== undefined) return pair;
  if (el === 'O') return oxygenLabel(labeling, c, e, path);
  if (el === 'N') return nitrogenLabel(labeling, c, e, path);
  // P-64.6.1: sulfanilideno, selanilideno, telanilideno.
  if (REPLACEMENT_CHALCOGENS[el] && isDoubleChalcogen(e, adj, atoms))
    return simplePrefix(REPLACEMENT_CHALCOGENS[el].ylidene);
  if (el === 'S') return sulfurLabel(labeling, c, e, path);
  if ((el === 'Se' || el === 'Te') && e.o === 1 && !atom.q) return selaneLabel(labeling, c, e, path);
  const halogen = { F: 'fluoro', Cl: 'cloro', Br: 'bromo', I: 'iodo' }[el];
  return halogen && e.o === 1 && heavyEdges(e.i, adj, atoms).length === 1 ? simplePrefix(halogen) : null;
}
/* P-29.2/P-32.1: a monocyclic carbocycle attached to the parent is phenyl or cycloalkyl, numbered
     from the free valence (locant 1) to give the lowest locants to its prefixes. */
function describeRingGroup(labeling, root, path, bond = 1) {
  const {
    view: { atoms, adj },
    parent,
    namer
  } = labeling;
  if (!parent.sideRingCore || !parent.sideRingCore.includes(root)) return null;
  return describeRingSubstituent(
    root,
    new Set(path),
    adj,
    atoms,
    namer,
    (ringAtom, edge, ringSet) => externalLabel(labeling, ringAtom, edge, [...path, ...ringSet]),
    bond
  );
}
function carbonLabel(labeling, c, e, path) {
  const {
    view: { atoms, adj },
    groups: { carbonyls },
    parent,
    namer
  } = labeling;
  if (e.o === 1) {
    const peroxyAcid = carbonyls.find(
      group => group.c === e.i && group.isPeroxyAcid && group.chalcogen === 'O'
    );
    const otherCarbonNeighbors = adj[c].filter(
      edge => edge.i !== e.i && atoms[edge.i].el === 'C' && edge.o === 1
    ).length;
    // P-65.1.4.2(1): use this compound prefix for a branch, not to turn
    // an end-of-chain group into a longer parent (method (2)).
    if (peroxyAcid && peroxyAcid.peroxyOxygens.length === 2 && (parent.isCycle || otherCarbonNeighbors >= 2))
      return simplePrefix('carbonoperoxoil');
    return parent.sideRingCore && parent.sideRingCore.includes(e.i)
      ? describeRingGroup(labeling, e.i, path)
      : describeAlkyl(e.i, new Set(path), adj, atoms, namer);
  }
  if (e.o !== 2) return null;
  // P-29.2: a ring atom with the double free valence makes a ring "-ilideno" group.
  return parent.sideRingCore?.includes(e.i)
    ? describeRingGroup(labeling, e.i, path, 2)
    : describeAlkylidene(e.i, c, new Set(path), adj, atoms, namer);
}
function oxygenLabel(labeling, c, e, path) {
  const {
      view: { atoms, adj, hydrogenCount },
      parent,
      namer
    } = labeling,
    atom = atoms[e.i];
  if (e.o === 2) return simplePrefix('oxo');
  if (e.o !== 1) return null;
  const other = adj[e.i].filter(x => x.i !== c && atoms[x.i].el !== 'H');
  if (!other.length) return simplePrefix('hidroxi');
  if (other.length === 1 && atoms[other[0].i].el === 'O' && other[0].o === 1) {
    const terminal = other[0].i,
      terminalNeighbors = heavyEdges(terminal, adj, atoms);
    if (
      (atom.q || 0) === 0 &&
      (atoms[terminal].q || 0) === 0 &&
      terminalNeighbors.length === 1 &&
      terminalNeighbors[0].i === e.i &&
      terminalNeighbors[0].o === 1 &&
      hydrogenCount(e.i) === 0 &&
      hydrogenCount(terminal) === 1
    )
      return simplePrefix('hidroperoxi');
    if (
      (atom.q || 0) === 0 &&
      (atoms[terminal].q || 0) === 0 &&
      terminalNeighbors.length === 2 &&
      terminalNeighbors.some(x => x.i === e.i && x.o === 1)
    ) {
      const root = terminalNeighbors.find(x => x.i !== e.i && atoms[x.i].el === 'C' && x.o === 1)?.i;
      if (root !== undefined) {
        const alkyl = describeAlkyl(root, new Set([...path, e.i, terminal]), adj, atoms, namer);
        if (alkyl) return chalcogenylPrefix(alkyl, 'peroxi');
      }
    }
  }
  // P-65.3.2.2.2, P-67.1.4: (metanossulfonil)oxi, sulfooxi, (dimetoxifosforil)oxi, nitrooxi.
  if (
    other.length === 1 &&
    (isSulfurAcyl(other[0].i, e.i, adj, atoms) ||
      isInorganicAcyl(other[0].i, e.i, adj, atoms) ||
      isOxoanionAcyl(other[0].i, e.i, adj, atoms))
  )
    return heteroSubstituentPrefix(c, e, new Set(path), adj, atoms, namer);
  // "(trimetilsilil)oxi".
  if (other.length === 1 && other[0].o === 1 && isMononuclearyl(other[0].i, adj, atoms))
    return oxyPrefix(describeMononuclearylGroup(other[0].i, e.i, new Set([...path, c]), adj, atoms, namer));
  // P-68.3.1.1.1.5, P-62.3.1.1: aminooxi, (metilamino)oxi, [(propan-2-ilideno)amino]oxi.
  if (other.length === 1 && isOxyNitrogen(other[0].i, e.i, adj, atoms))
    return oxyPrefix(describeGroup(other[0].i, e.i, new Set([...path, c, e.i]), adj, atoms, namer));
  if (other.length !== 1 || atoms[other[0].i].el !== 'C' || other[0].o !== 1) return null;
  // P-63.2.2.2: alkoxy, or aryloxy and cycloalkyloxy for a ring (phenoxy, cyclohexyloxy).
  const group = parent.sideRingCore?.includes(other[0].i)
    ? describeRingGroup(labeling, other[0].i, [...path, e.i])
    : describeAlkyl(other[0].i, new Set([...path, e.i]), adj, atoms, namer);
  return oxyPrefix(group);
}
function nitrogenLabel(labeling, c, e, path) {
  const {
      view: { atoms, adj },
      namer
    } = labeling,
    atom = atoms[e.i];
  // P-61.4, P-61.7: azido, -N=N⁺=N⁻ (or -N⁻-N⁺≡N), and nitroso, -N=O.
  if (e.o === 1 && isAzidoGroup(e.i, c, adj, atoms)) return simplePrefix('azido');
  if (isDiazoGroup(e.i, c, adj, atoms)) return simplePrefix('diazo');
  if (e.o === 1 && isNitrosoGroup(e.i, c, adj, atoms)) return simplePrefix('nitroso');
  // P-61.8: isocianato, isotiocianato, isosselenocianato.
  const isocyanate = e.o === 1 && isocyanatePrefixName(e.i, c, adj, atoms);
  if (isocyanate) return simplePrefix(isocyanate);
  // The amino group of a ring nitrogen is no hydrazine: (morfolin-4-il)amino.
  const isRingNitrogen = x =>
      x.o === 1 && atoms[x.i].el === 'N' && !atoms[x.i].q && isRingAtom(x.i, adj, atoms),
    nitrogens = adj[e.i].filter(
      x => x.i !== c && atoms[x.i].el === 'N' && !isNitroOrNitroso(x.i, e.i, adj, atoms)
    );
  if (nitrogens.length && (nitrogens.length > 1 || !isRingNitrogen(nitrogens[0])))
    return hydrazinylLabel(labeling, c, e, path);
  const ns = heavyEdges(e.i, adj, atoms),
    carbon = ns.filter(x => atoms[x.i].el === 'C');
  if (e.o === 2) return iminoPrefix(e.i, c, new Set(path), adj, atoms, namer);
  if (e.o === 1 && isNitroGroup(e.i, c, adj, atoms)) return simplePrefix('nitro');
  // P-66.1.1.4.4: an N-acyl amino group is cited as the amide name with -amide changed to
  // -amido (propanamido, benzamido, 2-methoxypropanamido); acetamido is retained.
  const acylN = ns.find(
    x =>
      x.i !== c &&
      x.o === 1 &&
      (isAmidoCarbon(x.i, new Set([e.i]), adj, atoms) ||
        isAmideSulfur(x.i, e.i, adj, atoms) ||
        isImidoylCarbon(x.i, new Set([e.i]), adj, atoms) ||
        isHydrazonoylCenter(x.i, e.i, adj, atoms))
  );
  // P-62.3.1.1, P-66.4.1.2.1.3: (diaminometilideno)amino.
  const ylidene = ns.find(x => x.i !== c && x.o === 2);
  if (ylidene) {
    if (atom.q || ns.length !== 2 || atoms[ylidene.i].el !== 'C' || path.includes(ylidene.i)) return null;
    const group = describeYlidene(ylidene.i, e.i, new Set([...path, e.i]), adj, atoms, namer);
    return group && ylideneaminoPrefix(group, e.i, ylidene.i, atoms);
  }
  // P-66.1.1.4.5.1: oxaloamino, oxamoilamino.
  if (acylN && !atom.q && e.o === 1 && oxalicPrefix(acylN.i, new Set([e.i]), adj, atoms)) {
    const groups = ns
      .filter(x => x.i !== c)
      .map(x => x.o === 1 && describeGroup(x.i, e.i, new Set([...path, e.i]), adj, atoms, namer));
    return groups.every(Boolean) ? aminoPrefix(groups) : null;
  }
  const amido = acylN && acylamidoLabel(labeling, c, e, path, acylN);
  if (amido !== undefined && (isHydrazonamido(amido) || !isHydrazonoylCenter(acylN.i, e.i, adj, atoms)))
    return amido;
  if (
    atom.q === 0 &&
    e.o === 1 &&
    // P-62.2.1.3: the parent atom may be the nitrogen of a ring (1-aminopiperidina).
    ns.every(
      x =>
        x.o === 1 &&
        (x.i === c ||
          atoms[x.i].el === 'C' ||
          nitrogens.includes(x) ||
          isMononuclearyl(x.i, adj, atoms) ||
          isNitrogenChalcogenGroup(x.i, e.i, adj, atoms) ||
          isOxoacidAcyl(x.i, e.i, adj, atoms) ||
          isNitroOrNitroso(x.i, e.i, adj, atoms) ||
          HALOGENS.includes(atoms[x.i].el))
    ) &&
    ns.filter(x => x.i === c).length === 1
  ) {
    // An acyl group on this nitrogen makes it an acylamido prefix (above).
    if (carbon.some(x => x.i !== c && isAmidoCarbon(x.i, new Set([e.i]), adj, atoms))) return null;
    const otherGroups = ns
      .filter(x => x.i !== c)
      .map(x => describeGroup(x.i, e.i, new Set([e.i]), adj, atoms, namer));
    if (otherGroups.every(Boolean)) return aminoGroupPrefix(otherGroups);
  }
  return null;
}
/* P-66.1.1.4.4: the prefix of an amide bonded by its nitrogen atom, that of the edge `e`, with the acyl group of the
   edge `acylN`; undefined when the nitrogen atom has other groups than those of an amide. */
function acylamidoLabel(labeling, c, e, path, acylN) {
  const { view, namer } = labeling,
    { input, idx, atoms, adj } = view,
    atom = atoms[e.i],
    ns = heavyEdges(e.i, adj, atoms),
    parentN = ns.find(x => x.i === c);
  if (atom.q === 0 && e.o === 1 && ns.length === 2 && parentN?.o === 1 && acylN?.o === 1) {
    const side = new Set(collectConnectedAtoms(acylN.i, new Set([e.i]), adj, atoms));
    if (side.has(c) || path.some(i => side.has(i))) return null;
    // The acyl side is fixed by the nitrogen and its acyl carbon, so its amide is described once.
    return amidoPrefix(labeling, e.i + '>' + acylN.i, () => {
      const fragment = extractAcidFragment(input, idx, side, acylN.i, e.i, 'N');
      return acylaminoPrefixOf(compoundOfFragment(fragment, side, atoms, namer, acylN.i));
    });
  }
  // P-66.1.1.4.4: with another substituent on its nitrogen, the N-substituted amide's name
  // (N-metilacetamido).
  const otherN = ns.filter(x => x !== parentN && x !== acylN);
  if (
    atom.q === 0 &&
    e.o === 1 &&
    ns.length === 3 &&
    parentN?.o === 1 &&
    acylN?.o === 1 &&
    otherN.every(
      x =>
        x.o === 1 &&
        (atoms[x.i].el === 'C' ||
          (atoms[x.i].el === 'N' && isRingAtom(x.i, adj, atoms)) ||
          // N-hidroxiacetamido.
          isNitrogenChalcogenGroup(x.i, e.i, adj, atoms))
    )
  ) {
    const side = new Set(collectConnectedAtoms(e.i, new Set([c]), adj, atoms));
    if (side.has(c) || path.some(i => side.has(i))) return null;
    return amidoPrefix(labeling, e.i + '>' + [...side].sort((a, b) => a - b).join(','), () =>
      describeSubstitutedAcylamino(side, acylN.i, atoms, namer)
    );
  }
  return undefined;
}
/* P-68.3.1.2.1, P-68.3.1.3.1: a hydrazine or diazene group, its free valence on nitrogen 1
     (hidrazinil, 2-fenilhidrazin-1-il, (propan-2-ilideno)hidrazinil, hidrazinilideno,
     fenildiazenil). Provided for two acyclic neutral nitrogen atoms with carbon groups that are
     not acyl groups (those make hydrazides and semicarbazides, P-66.3, P-68.3.1.2.4) and no
     stereodescriptor on its double bonds. */
function hydrazinylLabel(labeling, c, e, path) {
  const {
    view: { atoms, adj },
    groups,
    principal,
    parent,
    namer,
    principalCenters
  } = labeling;
  const first = e.i,
    links = adj[first].filter(
      x => x.i !== c && atoms[x.i].el === 'N' && !isNitroOrNitroso(x.i, first, adj, atoms)
    );
  if (links.length !== 1) return null;
  const [link] = links,
    second = link.i,
    unit = link.o === 1 ? 'hidrazin' : link.o === 2 ? 'diazen' : null;
  if (!unit || e.o > (unit === 'diazen' ? 1 : 2)) return null;
  // P-68.3.1.4.1: a longer chain, triaz-2-en-1-il.
  if (
    adj[second].some(
      x => x.i !== first && atoms[x.i].el === 'N' && !isNitroOrNitroso(x.i, second, adj, atoms)
    )
  )
    return collectConnectedAtoms(first, new Set([c]), adj, atoms).some(atom => path.includes(atom))
      ? null
      : describeNitrogenChainGroup(first, c, e.o, new Set(path), adj, atoms, namer);
  // P-44.1.2: without a principal characteristic group the parent has the senior atom, nitrogen:
  // a nitrogen ring (3-hidrazinilpiridina) or the hydrazine itself (fenil-hidrazina, not
  // provided), never a carbon parent.
  if (!principal.kind && !parent.parentPath.some(atom => atoms[atom].el === 'N')) return null;
  // A carbon with a multiple bond to a heteroatom bonded to the hydrazine (a carbonyl, nitrile or
  // imidoyl carbon) is a group of the hydrazine itself, expressed by a suffix (ácido
  // hidrazinacarboxílico, fenildiazenocarbonitrila, P-68.3.1.2.1, P-68.3.1.3.1) or a hydrazide
  // (P-66.3): not provided here.
  // A chain carbon with an oxo group whose hydrazide is not the principal group is cited as
  // hydrazinyl and oxo, as an amide is as amino and oxo (P-66.3.2.2: ácido
  // 3-hidrazinil-3-oxopropanoico).
  const multiple = adj[c].filter(
    x =>
      x.i !== first &&
      x.o >= 2 &&
      atoms[x.i].el !== 'C' &&
      atoms[x.i].el !== 'H' &&
      // The bonds of the ring are of the parent (2-hidrazinilpiridina) or of a ring group.
      !parent.parentPath?.includes(x.i) &&
      !(groups.cyclicAtoms.has(c) && groups.cyclicAtoms.has(x.i)) &&
      // P-68.3.1.3.5.2: (fenildiazenil)(fenil-hidrazinilideno).
      !(
        unit === 'diazen' &&
        atoms[x.i].el === 'N' &&
        x.o === 2 &&
        adj[x.i].some(y => atoms[y.i].el === 'N' && y.o === 1)
      )
  );
  if (
    atoms[c].el === 'C' &&
    multiple.length &&
    // P-68.3.1.3.6: bis(diazenil)metanona.
    ((principalCenters.has(c) && !(oxygenKind(principal.kind) === 'ketone' && unit === 'diazen')) ||
      e.o !== 1 ||
      multiple.some(
        x =>
          !isDoubleChalcogen(x, adj, atoms) &&
          // P-66.4.2.3.2, P-66.4.3.4: so are the hydrazidines and the imidohydrazides, 3-hidrazinil-3-iminopropanoico.
          !(
            principalCenters.size &&
            unit === 'hidrazin' &&
            atoms[x.i].el === 'N' &&
            x.o === 2 &&
            !atoms[x.i].q
          )
      ))
  )
    return null;
  // P-65.1.3.2.2, P-66.4.2.3.2: at the end of a chain, beside a senior group, the hydrazonic acids and
  // the amidrazones are prefixes (3-amino-3-hidrazinilidenopropanoico); elsewhere never
  // "hidrazinilideno" with "-ol" or "-amina".
  if (
    e.o === 2 &&
    !principalCenters.size &&
    adj[c].some(x => x.i !== first && x.o === 1 && ['N', 'O', 'S', 'Se', 'Te'].includes(atoms[x.i].el))
  )
    return null;
  if (
    [first, second].some(
      atom => (atoms[atom].q || 0) !== 0 || atoms[atom].stereo || groups.cyclicAtoms.has(atom)
    )
  )
    return null;
  // P-66.3.2.3: R-CO-NH-NH- is an acylhydrazido prefix, its hydrazide's name with -hidrazida
  // changed to -hidrazido (ácido 4-acetohidrazidobenzoico); the free valence is on N′, which
  // has no other substituent.
  const acylated = adj[second].filter(
    x =>
      x.i !== first &&
      x.o === 1 &&
      (isAmidoCarbon(x.i, new Set([second]), adj, atoms) ||
        // The nitrogen atoms with other groups make a hydrazinyl group.
        (unit === 'hidrazin' &&
          [first, second].every(atom => heavyEdges(atom, adj, atoms).length === 2) &&
          isHydrazideCarbon(x.i, second, adj, atoms)))
  );
  if (acylated.length && e.o === 1) {
    if (
      unit !== 'hidrazin' ||
      acylated.length !== 1 ||
      adj[first].some(x => x.i !== c && x.i !== second && atoms[x.i].el !== 'H')
    )
      return null;
    const label = acylhydrazidoLabel(labeling, first, c, path);
    if (isImidohydrazido(label) || !isHydrazideCarbon(acylated[0].i, second, adj, atoms)) return label;
  }
  return hydrazinylGroup(labeling, c, e, path, unit, second);
}
/* P-66.3.2.3: the acylhydrazido prefix of the hydrazide that begins at `first`, on `c`. */
function acylhydrazidoLabel(labeling, first, c, path) {
  const {
    view: { input, idx, atoms, adj },
    namer,
    principalCenters
  } = labeling;
  const side = collectConnectedAtoms(first, new Set([c]), adj, atoms);
  if (side.includes(c) || side.some(atom => path.includes(atom) || principalCenters.has(atom))) return null;
  return amidoPrefix(labeling, first + '>' + c, () => {
    const fragment = extractSubstructure(input, idx, new Set(side));
    return acylhydrazidoPrefixOf(compoundOfFragment(fragment, side, atoms, namer));
  });
}
/* The hydrazinyl or diazenyl group, by `unit`, of the edge `e` and its second nitrogen atom, with the prefixes on
   both. */
function hydrazinylGroup(labeling, c, e, path, unit, second) {
  const {
      view: { atoms, adj },
      parent,
      namer
    } = labeling,
    first = e.i;
  const descriptors = stereodescriptorsOf(atoms);
  const stereo = [],
    own = unit === 'diazen' && descriptors.double(first, second);
  if (own) stereo.push({ loc: 1, kind: own });
  const blocked = new Set([...path, c, first, second]),
    prefixes = [],
    reached = [];
  for (const [nitrogen, loc] of [
    [first, 1],
    [second, 2]
  ])
    for (const x of adj[nitrogen]) {
      if (blocked.has(x.i) || atoms[x.i].el === 'H') continue;
      // P-66.3.2.3: an acyl group on nitrogen 1 is a prefix of the hydrazinyl group
      // (4-(1-acetil-2-etil-hidrazin-1-il)benzoico); one on nitrogen 2 makes an acylhydrazido
      // prefix (above).
      // P-68.3.1.2.1: hydroxy, alkoxy and sulfanyl groups (2-hidroxi-hidrazin-1-il).
      const chalcogen = unit === 'hidrazin' && isNitrogenChalcogenGroup(x.i, nitrogen, adj, atoms);
      if (
        (atoms[x.i].el !== 'C' && !chalcogen) ||
        (loc === 2 && unit === 'hidrazin' && e.o === 1 && isAmidoCarbon(x.i, new Set([nitrogen]), adj, atoms))
      )
        return null;
      const leaving = x.o === 2 && descriptors.double(nitrogen, x.i);
      if (leaving) stereo.push({ loc, kind: leaving });
      const side = collectConnectedAtoms(x.i, blocked, adj, atoms);
      if (reached.some(other => side.some(atom => other.has(atom)))) return null;
      reached.push(new Set(side));
      const ring = parent.sideRingCore?.includes(x.i),
        prefix =
          x.o === 1
            ? ring
              ? describeRingGroup(labeling, x.i, [...blocked])
              : describeGroup(x.i, nitrogen, blocked, adj, atoms, namer)
            : x.o === 2
              ? ring
                ? describeRingGroup(labeling, x.i, [...blocked], 2)
                : describeYlidene(x.i, nitrogen, blocked, adj, atoms, namer)
              : null;
      if (!prefix) return null;
      prefixes.push({ loc, prefix });
    }
  const group = hydrazinylPrefix(unit, e.o, prefixes);
  return group && withStereodescriptors(group, stereo);
}
function sulfurLabel(labeling, c, e, path) {
  const {
      view: { atoms, adj },
      groups,
      principal,
      namer
    } = labeling,
    atom = atoms[e.i];
  if ((atom.q || 0) !== 0) return null;
  const ns = heavyEdges(e.i, adj, atoms),
    carbons = ns.filter(
      x =>
        x.o === 1 &&
        (x.i === c ||
          atoms[x.i].el === 'C' ||
          isMononuclearyl(x.i, adj, atoms) ||
          isAminoNitrogen(x.i, e.i, adj, atoms))
    );
  const [inorganic] = ns.filter(x => x.i !== c && x.o === 1);
  if (ns.length === 2 && inorganic && isInorganicAcyl(inorganic.i, e.i, adj, atoms))
    return heteroSubstituentPrefix(c, e, new Set(path), adj, atoms, namer);
  if (ns.length === 2 && inorganic && HALOGENS.includes(atoms[inorganic.i].el))
    return heteroSubstituentPrefix(c, e, new Set(path), adj, atoms, namer);
  const group = describeSulfurGroup(e.i, c, new Set(path), adj, atoms, namer);
  if (group !== undefined)
    return principal.centers.includes(c) &&
      // An ester is a prefix beside the acid: (metoxissulfonil)metanossulfônico.
      groups.oxoacidGroups.some(
        item =>
          item.sulfur === e.i &&
          item.kind === principal.kind &&
          Boolean(item.ester) === Boolean(principal.esters?.length)
      )
      ? null
      : group;
  if (carbons.length === 1 && carbons[0].i === c && ns.length === 1) return simplePrefix('sulfanil');
  if (carbons.length === 2 && carbons.some(x => x.i === c) && ns.length === carbons.length) {
    const other = carbons.find(x => x.i !== c),
      alkyl = describeGroup(other.i, e.i, new Set([...path, e.i]), adj, atoms, namer);
    return alkyl && chalcogenylPrefix(alkyl, 'sulfanil');
  }
  return null;
}
/* P-63.2.5: -SeH, -TeH (selanil) and R-Se-, R-Te- (metilselanil); P-65.3.2.2.2: their oxo forms
   (etanosseleninil). */
function selaneLabel({ view: { atoms, adj }, namer }, c, e, path) {
  const { el } = atoms[e.i];
  const group = describeSulfurGroup(e.i, c, new Set(path), adj, atoms, namer);
  if (group !== undefined) return group;
  const ns = adj[e.i].filter(x => x.i !== c && atoms[x.i].el !== 'H');
  if (!ns.length) return simplePrefix(CHALCOGENYL_ENDINGS[el]);
  if (ns.length !== 1 || ns[0].o !== 1 || atoms[ns[0].i].el !== 'C') return null;
  return chalcogenylPrefix(
    describeAlkyl(ns[0].i, new Set([...path, e.i]), adj, atoms, namer),
    CHALCOGENYL_ENDINGS[el]
  );
}
/* The prefixes on the nitrogen atoms of a suffix group that parent atom c reaches through edge e (P-62.2.4.1.2,
   P-66.1.1.3.1), [{prefix, primes}], empty for an unsubstituted group: an amine or imine nitrogen atom bonded to c,
   those of the amide, hydrazide or amidine whose carbon atom is c or is attached to it, and of the amide of a sulfur
   acid. Null when e does not lead to such a group; a substituent that cannot be named is left out. */
function suffixNitrogenPrefixes({ view: { atoms, adj }, groups, principal, namer, amineNitrogens }, c, e) {
  const { carbonyls, hydrazides, imines, nitrogenAnalogues, oxoacidGroups } = groups;
  // The bond from the parent to the suffix group: to the nitrogen of a group whose carbon atom is
  // in the parent, or to the carbon atom of an attached one (carboxamida, carbo-hidrazida).
  const suffixClass = suffixForm(principal.kind)?.class ?? principal.kind,
    kind = oxygenKind(suffixClass),
    attached = (principal.attachedGroups ?? []).some(group => group.carbon === e.i && group.attachment === c),
    center = attached ? e.i : c,
    named = (nitrogen, roots, primes = 0) =>
      roots
        .map(root => describeNitrogenSubstituent(nitrogen, root, adj, atoms, namer))
        .filter(Boolean)
        .map(prefix => ({ prefix, primes }));
  if (principal.kind === 'amine' && amineNitrogens.has(e.i))
    return named(e.i, [
      ...amineNitrogens.get(e.i).roots.filter(root => root !== c),
      ...amineNitrogens.get(e.i).others
    ]);
  if (!attached && !principal.centers.includes(c)) return null;
  if (principal.kind === 'imine') {
    const imine = imines.find(group => group.c === c && group.n === e.i);
    return imine ? named(imine.n, imine.nSubRoots) : null;
  }
  if (kind === 'hydrazide') {
    const group = hydrazides.find(item => item.carbonyl === center);
    if (group) {
      if (!attached && group.nitrogen !== e.i) return null;
      return [
        ...named(group.nitrogen, group.proximalNSubRoots),
        ...named(group.terminalNitrogen, group.terminalNSubRoots, 1)
      ];
    }
  }
  if (kind === 'amide') {
    const nitrogen = carbonyls.find(group => group.c === center && group.isAmide)?.nSingle[0];
    if (nitrogen !== undefined) {
      if (!attached && nitrogen !== e.i) return null;
      return named(
        nitrogen,
        adj[nitrogen].filter(edge => edge.i !== center && atoms[edge.i].el !== 'H').map(edge => edge.i)
      );
    }
  }
  const analogue = nitrogenAnalogues.find(group => group.kind === suffixClass && group.center === center);
  if (analogue) {
    // All of them at one bond: the last nitrogen atom of a hydrazide is not bonded to the carbon atom.
    const bonded = attached
      ? [e.i]
      : analogue.nitrogens.filter(nitrogen => adj[c].some(edge => edge.i === nitrogen));
    if (!bonded.includes(e.i)) return null;
    return bonded[0] !== e.i
      ? []
      : analogue.nitrogens.flatMap((nitrogen, primes) =>
          named(
            nitrogen,
            analogue.nSubRoots[primes].map(root => root.i),
            primes
          )
        );
  }
  const oxoacid = oxoacidGroups.find(
    group => group.kind === principal.kind && group.center === c && group.atoms.includes(e.i)
  );
  return oxoacid?.nitrogens.length
    ? oxoacid.nitrogens.flatMap((nitrogen, primes) => named(nitrogen, oxoacid.nSubRoots[primes], primes))
    : null;
}
/* Whether the prefix `label` on the parent atom `c` is one, and not a part of the suffix group there. */
function isDetachablePrefix(principal, c, label) {
  if (!principal.centers.includes(c)) return true;
  if (
    isPrefix(label, REPLACEMENT_CHALCOGENS[chalcogenOfKind(principal.kind)]?.ylidene ?? 'oxo') &&
    ['acid', 'amide', 'aldehyde', 'ketone'].includes(oxygenKind(principal.kind))
  )
    return false;
  if (
    (isPrefix(label, 'hidroxi') || isPrefix(label, 'oxido')) &&
    ['acid', 'alcohol'].includes(principal.kind)
  )
    return false;
  if (isPrefix(label, 'amino') && ['amide', 'amine'].includes(oxygenKind(principal.kind))) return false;
  return true;
}
