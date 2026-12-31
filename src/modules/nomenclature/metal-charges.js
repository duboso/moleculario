/* Names that leave out the charge of a metal with more than one: sulfato de cobre, cloreto de ferro. When the
   multipliers tell it (IR-5.4.2.1: tricloreto de ferro), the name is read; otherwise it is refused, with the salt
   of each usual charge to choose from. */
import { norm } from '../constants.js';
import { EL } from '../elements.js';
import { NomenclatureError, rethrowUnlessRefusal } from './errors.js';
import { VARIABLE_METALS } from './salts.js';

const METALS = new Map(
    VARIABLE_METALS.flatMap(([el, name, english, charges, spelling]) =>
      [name, english, spelling]
        .filter(Boolean)
        .map(word => [word, { el, charges, isEnglish: word === english }])
    )
  ),
  METAL_WORD = new RegExp(`(?<![a-z-])((?:di|tri|tetra)?)(${[...METALS.keys()].join('|')})(?![a-z(-]| \\()`),
  // Metals that have each charge, to know which ones the multipliers of the name admit.
  STAND_INS = {
    1: ['cobre', 'copper'],
    ...Object.fromEntries([2, 3, 4].map(charge => [charge, ['titanio', 'titanium']]))
  };

/* The structure of such a name, or null when it is not one. `readName` reads a complete name. */
export function readWithoutCharge(name, readName) {
  // One plain letter for each character: the places are those of the name.
  const text = [...name.normalize('NFC')],
    match = METAL_WORD.exec(text.map(letter => norm(letter)[0] ?? ' ').join(''));
  if (!match) return null;
  const [, multiplier, word] = match,
    { el, charges, isEnglish } = METALS.get(word),
    end = match.index + multiplier.length + word.length,
    readAs = (metal, charge) => {
      const start = match.index + multiplier.length;
      try {
        return readName(`${text.slice(0, start).join('')}${metal}(${charge}+)${text.slice(end).join('')}`);
      } catch (error) {
        rethrowUnlessRefusal(error);
        return null;
      }
    },
    admitted = Object.entries(STAND_INS).filter(([charge, [portuguese, english]]) =>
      readAs(isEnglish ? english : portuguese, charge)
    );
  const salts = charges.map(charge => [charge, readAs(word, charge)]).filter(([, graph]) => graph);
  if (!salts.length) return null;
  if (admitted.length === 1) return salts[0][1];
  // The usual salts of manganese have the other charges; Mn⁴⁺ is that of the dioxide, whose multiplier tells it.
  const usual = salts.filter(([charge]) => !(el === 'Mn' && charge === 4)),
    cited = usual.map(([charge]) => `${EL[el].name.toLowerCase()}(${charge}+)`);
  throw new NomenclatureError(
    `Falta a carga do metal: ${[cited.slice(0, -1).join(', '), cited.at(-1)].filter(Boolean).join(' ou ')}.`,
    usual.map(([, graph]) => graph)
  );
}
