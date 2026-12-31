/* Reading of the compositional names of molecular binary compounds (IR-5.2, IR-5.4), for the search: hexafluoreto de
   enxofre, tetrafluoreto de xenônio, cloreto de berílio, trióxido de xenônio. The structure has one central
   atom. The multiplier may be left out only when the element has one such compound.
   ../binary-names.js writes these names. */
import {
  BINARY_HALIDES as HALIDES,
  BINARY_MULTIPLIERS as MULTIPLIERS,
  HALIDE_COUNTS,
  OXIDE_COUNTS
} from '../binary-names.js';
import { norm } from '../constants.js';
import { EL } from '../elements.js';
import { addNameAtom, addNameBond } from './graph-builder.js';

const ENGLISH_ANIONS = { fluoride: 'F', chloride: 'Cl', bromide: 'Br', iodide: 'I', oxide: 'O' },
  ENGLISH_ELEMENTS = {
    ...{
      beryllium: 'Be',
      boron: 'B',
      aluminium: 'Al',
      carbon: 'C',
      silicon: 'Si',
      germanium: 'Ge',
      tin: 'Sn',
      nitrogen: 'N'
    },
    ...{ oxygen: 'O', phosphorus: 'P', arsenic: 'As', antimony: 'Sb', sulfur: 'S', sulphur: 'S' },
    ...{
      selenium: 'Se',
      tellurium: 'Te',
      chlorine: 'Cl',
      bromine: 'Br',
      iodine: 'I',
      krypton: 'Kr',
      xenon: 'Xe'
    },
    ...{
      chromium: 'Cr',
      molybdenum: 'Mo',
      tungsten: 'W',
      uranium: 'U',
      ruthenium: 'Ru',
      osmium: 'Os'
    }
  },
  ELEMENTS = {
    ...Object.fromEntries(
      Object.keys({ ...HALIDE_COUNTS, ...OXIDE_COUNTS }).map(el => [norm(EL[el].name), el])
    ),
    cromo: 'Cr'
  },
  // Metals with other oxides, of ions: óxido de cromo needs a charge or a multiplier.
  OTHER_OXIDES = new Set(['Cr', 'Mo', 'W', 'Ru', 'Os']),
  MULTIPLIER = '(mono|di|tri|tetra|penta|hexa|hepta)?',
  PORTUGUESE = new RegExp(`^${MULTIPLIER}(${Object.keys(HALIDES).join('|')}|oxido) de ([a-z]+)$`),
  ENGLISH = new RegExp(`^([a-z]+) ${MULTIPLIER}(${Object.keys(ENGLISH_ANIONS).join('|')})$`);

export function readBinaryCompound(name) {
  // The multiplier is also read without its last vowel before "óxido": tetróxido, pentóxido.
  const text = norm(name)
    .replace(/\s+/g, ' ')
    .trim()
    .replace(/\b(tetr|pent|hex|hept)(?=oxid)/, '$1a')
    // Tri-iodeto.
    .replace(/\b(di|tri)-(?=iodeto)/, '$1');
  let multiplier, ligand, center;
  const portuguese = PORTUGUESE.exec(text),
    english = !portuguese && ENGLISH.exec(text);
  if (portuguese) {
    [, multiplier] = portuguese;
    ligand = HALIDES[portuguese[2]] ?? 'O';
    center = Object.hasOwn(ELEMENTS, portuguese[3]) && ELEMENTS[portuguese[3]];
  } else if (english) {
    [, , multiplier] = english;
    ligand = ENGLISH_ANIONS[english[3]];
    center = Object.hasOwn(ENGLISH_ELEMENTS, english[1]) && ENGLISH_ELEMENTS[english[1]];
  }
  const allowed = center && (ligand === 'O' ? OXIDE_COUNTS : HALIDE_COUNTS)[center];
  if (!allowed || ligand === center) return null;
  const count = multiplier
    ? MULTIPLIERS[multiplier]
    : allowed.length === 1 && !OTHER_OXIDES.has(center)
      ? allowed[0]
      : 0;
  if (!allowed.includes(count)) return null;
  const graph = { atoms: [], bonds: [] },
    at = addNameAtom(graph, center);
  for (let k = 0; k < count; k++) addNameBond(graph, at, addNameAtom(graph, ligand), ligand === 'O' ? 2 : 1);
  // The numbers of bonds were checked above: many are outside the usual valences.
  return graph;
}
