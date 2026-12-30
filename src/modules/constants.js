// Valores comuns ao app: escala do desenho 2D (BL, pixels por ligação), limites de tamanho das
// estruturas e das entradas, a normalização de texto das buscas (norm) e o agrupamento por chave (groupBy).
export const BL = 40;
export const PI = Math.PI;
export const MAX_SEARCH_CHARS = 2_000;
export const MAX_LAYOUT_ATOMS = 300;
export const MAX_BONDS = 999;
// Maior carga formal de um átomo, positiva ou negativa, no editor e no SMILES.
export const MAX_CHARGE = 15;
export const MAX_3D_ATOMS = 350;
export const MAX_POTENTIAL_ATOMS = 180;
export const MAX_SMILES_BRANCH_DEPTH = 300;
export const norm = value =>
  // Plain ASCII has no accents to take out.
  (/[^ -~]/.test(value) ? value.normalize('NFD').replace(/[\u0300-\u036f]/g, '') : value)
    .toLowerCase()
    .trim();
/* Os itens por chave, na ordem em que vêm: o Map.groupBy, que falta nos navegadores de antes de 2024. */
export function groupBy(items, keyOf) {
  const groups = new Map();
  for (const item of items) {
    const key = keyOf(item);
    if (groups.has(key)) groups.get(key).push(item);
    else groups.set(key, [item]);
  }
  return groups;
}
