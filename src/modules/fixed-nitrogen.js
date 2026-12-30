// O nitrogênio que não se inverte (P-93.5.4.1, base de Tröger): a cabeça de ponte de uma gaiola pequena.

// Átomos de cada anel que passa pelo N: num maior, o par livre pode ir para dentro da gaiola.
const LARGEST_RIGID_RING = 8;

/* Se o átomo `center`, com três ligantes, é uma cabeça de ponte: de cada ligante sai um caminho a um mesmo átomo, sem que
   os três se cruzem, e dois quaisquer fecham um anel pequeno. O N comum a dois anéis fundidos (quinolizidina) está ligado
   à outra cabeça de ponte, e se inverte. `neighborsOf(atom)` dá os vizinhos de um átomo. */
export function isBridgeheadCenter(center, neighborsOf) {
  const starts = neighborsOf(center);
  if (starts.length !== 3) return false;
  const blocked = new Set([center, ...starts]),
    longest = LARGEST_RIGID_RING - 3;
  // Para cada ligante, os caminhos até cada átomo com três vizinhos: Map átomo → [átomos do caminho, sem as pontas].
  const [first, second, third] = starts.map(start => {
    const ends = new Map(),
      walk = path => {
        for (const next of neighborsOf(path.at(-1))) {
          if (blocked.has(next) || path.includes(next)) continue;
          if (neighborsOf(next).length > 2) ends.set(next, [...(ends.get(next) ?? []), path]);
          if (path.length < longest) walk([...path, next]);
        }
      };
    walk([start]);
    return ends;
  });
  const close = (a, b) => a.length + b.length + 2 <= LARGEST_RIGID_RING && !a.some(atom => b.includes(atom));
  return [...first].some(([end, paths]) =>
    paths.some(a =>
      second.get(end)?.some(b => close(a, b) && third.get(end)?.some(c => close(a, c) && close(b, c)))
    )
  );
}
