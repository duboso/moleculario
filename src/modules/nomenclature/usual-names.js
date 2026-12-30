/* Names in general use shown below the systematic one, made from its text: apart from the generator, because the page uses
   them. */
import { EL } from '../elements.js';
import { classicalNameOfHydrate, renameComponents } from './adduct-names.js';

const CATIONS = new Set(['amônio', ...Object.values(EL).map(({ name }) => name.toLowerCase())]);

/* The anions with a second name that the Red Book accepts: thiosulfate (Table IR-8.2), arsenate and arsenite (Table IX). */
const USUAL_ANIONS = Object.freeze({
    sulfurotioato: 'tiossulfato',
    arsorato: 'arsenato',
    arsorito: 'arsenito'
  }),
  SYSTEMATIC = Object.keys(USUAL_ANIONS).join('|'),
  // Arsorato de trissódio, bis(arsorato) de tricálcio.
  SALT = new RegExp(`^(?:(${SYSTEMATIC})|(?:bis|tris)\\((${SYSTEMATIC})\\))(?: de (.+))?$`);

/* The cation of a salt without its multiplier: dissódio → sódio, trirrubídio → rubídio; null for one that is not of
   an element or ammonium. */
function withoutMultiplier(cation) {
  const [, word, charge = ''] = /^([^(]+)(\(\d\+\))?$/.exec(cation) ?? [],
    single = word?.replace(/^(?:di|tri|tetra)/, '').replace(/^([rs])\1/, '$1'),
    known = [word, single].find(name => CATIONS.has(name));
  return known ? known + charge : null;
}
function usualName(name) {
  const [, alone, multiplied, listed] = SALT.exec(name) ?? [],
    anion = USUAL_ANIONS[alone ?? multiplied];
  if (!anion) return '';
  if (!listed) return alone ? anion : '';
  const cations = listed.split(/ e |, /),
    single = cations.map(withoutMultiplier);
  if (single.includes(null)) return '';
  // The charges give the proportion of one cation (IR-5.2), but not those of two: arsenato de potássio e dissódio.
  if (cations.length > 1) return alone ? `${anion} de ${listed}` : '';
  return `${anion} de ${single[0]}`;
}
/* Whether nameInGeneralNomenclature (naming.js) may have another name for a compound with this one: a cheap test, before
   the structure is named again. */
export const mayHaveGeneralName = name => /fosfa|met(?:il|oxi).*benzeno$/.test(name);
/* The name in general use of a salt or of its hydrate, tiossulfato de sódio penta-hidratado; '' when it has none. */
export function usualNameOfSalt(name) {
  const renamed = renameComponents(name, component => usualName(component) || component);
  if (renamed === null) return usualName(name);
  return renamed === name ? '' : classicalNameOfHydrate(renamed) || renamed;
}
