export function sub3(a, b) { return [a[0] - b[0], a[1] - b[1], a[2] - b[2]]; }
export function cross3(a, b) { return [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]; }
export function dot3(a, b) { return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]; }

export function doubleBondMarkAt(bonds, center, other, left) {
  for (const bond of bonds) {
    if (bond.o !== 1 || !bond.dir) continue;
    const substituent = bond.a === center ? bond.b : bond.b === center ? bond.a : -1;
    if (substituent < 0 || substituent === other) continue;
    const fromCenter = bond.dirFrom === center;
    const followsPath = center === left ? !fromCenter : fromCenter;
    return { sub: substituent, sign: (bond.dir === '/' ? 1 : -1) * (followsPath ? 1 : -1) };
  }
  return null;
}
