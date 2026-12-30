import { norm } from '../constants.js';
import { internalSpelling } from './lexicon.js';
import { composedOf } from './name-composition.js';
/* Retained names that are the preferred ones for a compound itself and admit no substitution in
   preferred names: with any prefix or suffix the systematic name is used (1-cloro-4-metilbenzeno,
   etinilbenzeno). By the systematic name, both in the internal spelling, with the English form read.
     toluene, xylene   P-22.1.3
     acetylene         P-31.1.2.1
     anisole           P-34.1.1.4, P-63.2.3
     chalcone          P-64.2.1.1, the E isomer (its ring-substituted derivatives are not provided)
     tert-butoxide     P-63.8.1 */
const RETAINED = [
  ['metilbenzeno', 'tolueno', 'toluene'],
  ['1,2-dimetilbenzeno', '1,2-xileno', '1,2-xylene'],
  ['1,3-dimetilbenzeno', '1,3-xileno', '1,3-xylene'],
  ['1,4-dimetilbenzeno', '1,4-xileno', '1,4-xylene'],
  ['etino', 'acetileno', 'acetylene'],
  ['metoxibenzeno', 'anisol', 'anisole'],
  ['(2E)-1,3-difenilprop-2-en-1-ona', 'chalcona', 'chalcone'],
  ['2-metilpropan-2-olato', 'tercbutoxido', 'tert-butoxide']
];
/* P-63.8.1: isopropoxide, of general nomenclature only, is read. */
const READ_ONLY = [['propan-2-olato', 'isopropoxido', 'isopropoxide']];
const BY_SYSTEMATIC = new Map(RETAINED.map(([systematic, retained]) => [systematic, retained])),
  BY_RETAINED = new Map(
    [...RETAINED, ...READ_ONLY].flatMap(([systematic, retained, english]) => [
      [retained, { systematic, retained }],
      [english, { systematic, retained }]
    ])
  );
/* The preferred name of a compound with this systematic name. */
export const preferredWholeName = name => BY_SYSTEMATIC.get(name) ?? name;
/* Name reader: one of these names, the whole name; undefined for any other. */
export function readRetainedName(name, parseName) {
  const entry = BY_RETAINED.get(internalSpelling(norm(name)));
  if (!entry) return undefined;
  const graph = parseName(entry.systematic);
  return graph && composedOf(graph, [{ text: entry.retained, atoms: graph.atoms.map((_, i) => i) }]);
}
