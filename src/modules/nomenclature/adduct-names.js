/* The names of adducts and hydrates (adducts.js) as text: apart from the reader, because the page uses them too. */
import { norm } from '../constants.js';
import { IUPAC_MULTIPLIERS } from './numerical-terms.js';

export const WATER = 'água';
const MULTIPLIERS = { '1/1': 'mono', '2/1': 'hemi', '2/3': 'sesqui' };
for (const [count, multiplier] of Object.entries(IUPAC_MULTIPLIERS)) MULTIPLIERS['1/' + count] = multiplier;
const PROPORTIONS = new Map(Object.entries(MULTIPLIERS).map(([counts, multiplier]) => [multiplier, counts])),
  CLASSICAL = /^(.+?) (([a-z]+?)-?(?:hidratad[oa]|hydrate))$/i,
  ADDUCT = /^(.+) ?\((\d+(?:\/\d+)+)\)$/,
  // The em dash; the en dash, and a hyphen between spaces or before water, are read in its place.
  DASH = / ?[—–] ?| --? |-(?=(?:água|agua|water) ?$)/gi;

/* The components of an adduct or hydrate, [{name, start, count}], in the order of the name, `start` their place in
   it; null for another name. In a classical name (di-hidratado) the last one is that word, with `isEnding`. */
export function splitAdduct(name) {
  const [, compound, ending, multiplier] = CLASSICAL.exec(name) ?? [],
    proportions = compound && PROPORTIONS.get(norm(multiplier));
  if (proportions) {
    const [own, water] = proportions.split('/').map(Number);
    return [
      { name: compound, start: 0, count: own },
      { name: ending, start: name.length - ending.length, count: water, isEnding: true }
    ];
  }
  // P-16.2.4.5: without proportions, one of each: monóxido de carbono—metilborano.
  const [, listed = name, cited] = ADDUCT.exec(name) ?? [];
  if (!cited && !name.includes('—')) return null;
  const counts = cited?.split('/').map(Number),
    components = [];
  let start = 0;
  for (const { 0: dash, index } of [...listed.matchAll(DASH), { 0: '', index: listed.trimEnd().length }]) {
    components.push({
      name: listed.slice(start, index),
      start,
      count: counts ? counts[components.length] : 1
    });
    start = index + dash.length;
  }
  return components.length > 1 &&
    components.length === (counts?.length ?? components.length) &&
    components.every(item => item.name && item.count)
    ? components
    : null;
}
/* P-14.8.1: ácido oxálico—etano-1,2-diamina—água (2/2/3). */
export const adductName = components =>
  `${components.map(({ name }) => name).join('—')} (${components.map(({ count }) => count).join('/')})`;
/* The name with each component replaced by `rename(name)`; null when it is not one of these. */
export function renameComponents(name, rename) {
  const components = splitAdduct(name);
  if (!components) return null;
  let renamed = '',
    end = 0;
  for (const { name: component, start, isEnding } of components) {
    renamed += name.slice(end, start) + (isEnding ? component : rename(component));
    end = start + component.length;
  }
  return renamed + name.slice(end);
}
/* The first word of a name that is feminine: azida de lítio, prop-2-enamida, D-glicose. */
const FEMININE = /^\S*(?:a|ose)[)\]}]*(?= |$)/;
/* The classical name of a hydrate, sulfato de cobre(2+) penta-hidratado, sulfato de cálcio hemi-hidratado; '' for
   another name, and for the proportions that have none. The ending agrees with the first word: anilina
   mono-hidratada. */
export function classicalNameOfHydrate(name) {
  const [compound, water, ...others] = splitAdduct(name) ?? [];
  if (!water || others.length || norm(water.name) !== norm(WATER)) return '';
  const multiplier = MULTIPLIERS[`${compound.count}/${water.count}`];
  return multiplier
    ? `${compound.name} ${multiplier}-hidratad${FEMININE.test(compound.name) ? 'a' : 'o'}`
    : '';
}
