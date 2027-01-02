import { CHALCOGENIDE_WORDS } from './lexicon.js';
/* P-62.5, P-74.2.2.2.1: the sulfides, selenides and tellurides of amines, imines, nitriles, diazenes and ring nitrogen
   atoms, N⁺–S⁻. The name is that of the oxide with the same structure, its class word changed: N,N-dietiletanamina
   N-sulfeto, acetonitrila sulfeto. Their readers are those of the oxides. */
const OXIDE_ENDING = new RegExp(`^(.+ (?:\\S+-(?:di|tri|tetra)?)?)${CHALCOGENIDE_WORDS.O}$`);
/* The atoms of `element` with a negative charge, each bonded to one cationic nitrogen atom only. */
function chalcogenidesOn({ atoms, bonds }, element) {
  const at = new Map(atoms.map((atom, i) => [atom.id ?? i, i]));
  return atoms.flatMap(({ el, q }, i) => {
    if (el !== element || q !== -1) return [];
    const own = bonds.filter(({ a, b }) => at.get(a) === i || at.get(b) === i);
    if (own.length !== 1 || own[0].o !== 1) return [];
    const nitrogen = atoms[at.get(at.get(own[0].a) === i ? own[0].b : own[0].a)];
    return nitrogen.el === 'N' && nitrogen.q === 1 ? [i] : [];
  });
}
/* Undefined for another structure; null when the compound has no name here. */
export function nameAmineSulfide(input, nameStructure) {
  const element = ['S', 'Se', 'Te'].find(el => chalcogenidesOn(input, el).length);
  if (!element) return undefined;
  const found = new Set(chalcogenidesOn(input, element)),
    oxide = nameStructure({
      ...input,
      atoms: input.atoms.map((atom, i) => (found.has(i) ? { ...atom, el: 'O', rankedAs: element } : atom))
    }),
    [, rest] = OXIDE_ENDING.exec(oxide ?? '') ?? [];
  return rest ? rest + CHALCOGENIDE_WORDS[element] : null;
}
