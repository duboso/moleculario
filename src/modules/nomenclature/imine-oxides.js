import { composedOf } from './name-composition.js';
import { parentAtomAt, validateNamedGraph } from './graph-builder.js';
import { namedGraphsEquivalent } from './verification.js';
import { bondsAround, isInRing } from './resonance-forms.js';
import { CHALCOGENIDE_WORD, elementOfChalcogenideWord } from './lexicon.js';
/* P-62.5, P-74.2.2.1.9: the oxides of imines (nitrones), R2C=N⁺(R)–O⁻, named as the imine followed by
   "N-óxido", like the oxides of amines: N-metilpropan-2-imina N-óxido; and those of nitriles and symmetrical
   diazenes, whose name takes "óxido". The oxide is senior to every
   characteristic group, so the imine must be the suffix. Provided for one oxide in a structure without
   other charges but those of nitro groups and the like. `nameNeutral` names the compound without the oxide,
   `nameNeutralAt` by the suffix of its nitrogen atom, whatever senior groups it has. The reader of the first is that of the amine oxides. */
export function nameImineOxide(input, nameNeutral, nameNeutralAt, parseName) {
  const { atoms, bonds } = input;
  const neighbors = bondsAround({ atoms, bonds }),
    idOf = i => atoms[i].id ?? i,
    around = i => bonds.filter(bond => bond.a === idOf(i) || bond.b === idOf(i)),
    at = new Map(atoms.map((_, i) => [idOf(i), i])),
    beyond = (bond, i) => at.get(bond.a === idOf(i) ? bond.b : bond.a),
    found = atoms.flatMap((atom, nitrogen) => {
      if (atom.el !== 'N' || atom.q !== 1) return [];
      const own = around(nitrogen),
        oxide = own.find(
          bond =>
            bond.o === 1 && atoms[beyond(bond, nitrogen)].el === 'O' && atoms[beyond(bond, nitrogen)].q === -1
        ),
        // A nitro group is no oxide.
        multiple = own.find(bond => bond.o >= 2 && atoms[beyond(bond, nitrogen)].el !== 'O');
      // P-67.1.6: an aci-nitro compound is not an oxide (oxoacids.js).
      if (own.some(bond => bond !== oxide && bond.o === 1 && atoms[beyond(bond, nitrogen)].el === 'O'))
        return [];
      return oxide && multiple && !isInRing(neighbors, nitrogen, beyond(multiple, nitrogen))
        ? [{ nitrogen, oxygen: beyond(oxide, nitrogen) }]
        : [];
    });
  if (found.length !== 1) return undefined;
  const [{ nitrogen, oxygen }] = found,
    gone = idOf(oxygen);
  const neutral = {
    atoms: atoms
      .map((atom, i) => ({ ...atom, id: idOf(i), ...(i === nitrogen ? { q: 0 } : {}) }))
      .filter(atom => atom.id !== gone),
    bonds: bonds.filter(bond => bond.a !== gone && bond.b !== gone)
  };
  let name = nameNeutral(neutral) ?? '';
  // P-41: the oxide is a zwitterion, senior to every other class: the nitrile or imine is the parent and
  // the other groups are prefixes (4-(metoxicarbonil)benzonitrila óxido).
  if (!/(?:nitrila|imina|diazeno)$/.test(name ?? '')) {
    if (!neighbors[nitrogen].some(({ o, i }) => o >= 2 && ['C', 'N'].includes(atoms[i].el))) return undefined;
    name = nameNeutralAt(
      neutral,
      neutral.atoms.findIndex(atom => atom.id === idOf(nitrogen))
    );
  }
  // P-74.2.2.2.1.2, P-68.3.1.3.3: acetonitrila óxido, difenildiazeno óxido (the two nitrogen atoms with the
  // same groups).
  if (/nitrila$/.test(name ?? '') || /^(?:di|bis\()[^,]*diazeno$/.test(name ?? '')) return `${name} óxido`;
  // P-68.3.1.3.3: with two different groups, 1-(2-clorofenil)-2-fenildiazeno 2-óxido; the group cited first has the
  // locant 1.
  const [, first, second] = /^(.+?)(\((?:[^()]|\((?:[^()]|\([^()]*\))*\))*\))diazeno$/.exec(name ?? '') ?? [];
  if (second) {
    const cited = text => (/^\([a-z]+\)$/.test(text) ? text.slice(1, -1) : text),
      located = `1-${cited(first)}-2-${cited(second)}diazeno`;
    return [1, 2]
      .map(loc => `${located} ${loc}-óxido`)
      .find(text => {
        const graph = readFunctionalOxide(text, parseName);
        return graph && namedGraphsEquivalent(input, graph);
      });
  }
  // The oxide of a ring nitrogen (piridina 1-óxido) is named elsewhere.
  return name?.endsWith('imina') ? `${name} N-óxido` : undefined;
}
const FUNCTIONAL_OXIDE = new RegExp(`^(.*(?:nitrila|diazeno))\\s+(?:([12])-)?(${CHALCOGENIDE_WORD})$`, 'i');
/* Name reader of the last two, and of their sulfides, selenides and tellurides: the neutral compound with an oxygen atom,
   or one of those, on its nitrile or diazene nitrogen.
   Undefined when the name does not have this form, null when it cannot be read. */
export function readFunctionalOxide(source, parseName) {
  const [, neutralName, locant, word] = FUNCTIONAL_OXIDE.exec(source.normalize('NFC')) ?? [];
  if (!neutralName) return undefined;
  const neutral = parseName(neutralName);
  if (!neutral || neutral.atoms.some(atom => atom.q)) return null;
  const ofNitrile = /nitrila$/i.test(neutralName);
  if (locant && ofNitrile) return undefined;
  const sites = locant
    ? [parentAtomAt(neutral, +locant)]
    : neutral.atoms.flatMap((atom, i) =>
        atom.el === 'N' &&
        neutral.bonds.some(
          ({ a, b, o }) =>
            (a === i || b === i) &&
            (ofNitrile ? o === 3 : o === 2 && neutral.atoms[a].el === 'N' && neutral.atoms[b].el === 'N')
        )
          ? [i]
          : []
      );
  const oxides = sites.map(site =>
    validateNamedGraph({
      ...neutral,
      atoms: [
        ...neutral.atoms.map((atom, i) => (i === site ? { ...atom, q: 1 } : atom)),
        { el: elementOfChalcogenideWord(word), q: -1, x: 0, y: 0 }
      ],
      bonds: [...neutral.bonds, { a: site, b: neutral.atoms.length, o: 1 }]
    })
  );
  const [first, ...others] = oxides;
  if (!first || (ofNitrile && others.length) || !others.every(other => namedGraphsEquivalent(first, other)))
    return null;
  return composedOf(first, [
    { text: neutralName, copies: [{ graph: neutral, atomOf: i => i }] },
    { text: word, atoms: [neutral.atoms.length] }
  ]);
}
