// Ângulos de ligação no 3D: uma fatia translúcida no plano das duas ligações, com a cor da faixa do ângulo, e o seu valor.
// A fatia é parte da cena (os átomos a encobrem); o valor fica por cima da imagem.
import { cross3, dot3, sub3 } from '../../modules/math3d.js';
import { atomRadius } from './molecule-surface.js';

/* A borda da fatia, em Å, e as opacidades do miolo e da borda. */
export const SECTOR = { rim: 0.04, fill: 0.5, edge: 0.95 };
const ARC_POINTS = 8;
/* Cor de cada faixa, até o ângulo dado: perto de 90°, de 109,5°, de 120° e de 180°. */
const BANDS = [
  { upTo: 100, color: [255, 150, 90] },
  { upTo: 115, color: [90, 225, 205] },
  { upTo: 150, color: [150, 170, 255] },
  { upTo: 180, color: [240, 130, 200] }
];
const unit = v => {
  const length = Math.hypot(...v) || 1;
  return v.map(x => x / length);
};
const position = ({ x, y, z }) => [x, y, z];

/* As fatias na orientação atual, da mais distante para a mais próxima: centro, os eixos `u` e `w` do plano (o arco vai de u,
   no ângulo 0, a `theta`), a normal, o raio, o meio do arco, o valor em graus e a cor. */
export function angleSectors(V, { P, visible }) {
  const sectors = [];
  for (const [ia, ic, ib] of V.bondAngleTriplets) {
    const a = P[ia],
      c = P[ic],
      b = P[ib];
    if (!a || !c || !b || !visible(a) || !visible(c) || !visible(b)) continue;
    const center = position(c),
      toA = sub3(position(a), center),
      toB = sub3(position(b), center),
      shorter = Math.min(Math.hypot(...toA), Math.hypot(...toB));
    if (shorter < 1e-6) continue;
    const u = unit(toA),
      v = unit(toB),
      cosine = Math.max(-1, Math.min(1, dot3(u, v))),
      theta = Math.acos(cosine);
    let w = v.map((x, k) => x - cosine * u[k]);
    // Com as ligações em linha, qualquer plano serve: o que fica de frente para a tela.
    if (Math.hypot(...w) < 0.03) w = cross3(Math.abs(u[2]) < 0.9 ? [0, 0, 1] : [0, 1, 0], u);
    w = unit(w);
    const degrees = Math.round((theta * 180) / Math.PI),
      at = angle => u.map((x, k) => Math.cos(angle) * x + Math.sin(angle) * w[k]);
    sectors.push({
      center,
      u,
      w,
      normal: cross3(u, w),
      theta,
      radius: Math.min(shorter * 0.78, Math.max(atomRadius(c.a, V.style) + 0.14, shorter * 0.5)),
      at,
      middle: at(theta / 2),
      degrees,
      color: BANDS.find(({ upTo }) => degrees <= upTo).color
    });
  }
  return sectors.sort((a, b) => a.middle[2] - b.middle[2]);
}
const pointOf = ({ center, radius }, direction) => {
  const [x, y, z] = center.map((v, k) => v + radius * direction[k]);
  return { x, y, z };
};

/* Dentro das esferas CPK as fatias sumiriam: ali aparecem por cima. */
export const sectorsOnTop = V => V.style === 'sf';

/* Pinta as fatias no quadro. */
export function renderAngleSectors(V, frame, sectors) {
  const { project, bounds, surface, rw, eyeX, Dc } = frame,
    { depth, rayX, rayY, data } = surface,
    onTop = sectorsOnTop(V);
  for (const sector of sectors) {
    const { center, u, w, normal, theta, radius, color } = sector,
      corners = [project({ x: center[0], y: center[1], z: center[2] })];
    for (let k = 0; k <= ARC_POINTS; k++)
      corners.push(project(pointOf(sector, sector.at((theta * k) / ARC_POINTS))));
    const xs = corners.map(p => p.x),
      ys = corners.map(p => p.y),
      box = bounds(Math.min(...xs), Math.min(...ys), Math.max(...xs), Math.max(...ys), 3);
    // O raio de cada pixel corta o plano em t; ali, a posição em relação ao centro é (alongU, alongW). Tudo é linear em
    // rayX ao longo de uma linha, e nada é alocado por pixel.
    const eye = [eyeX - center[0], -center[1], Dc - center[2]],
      eyeN = dot3(eye, normal),
      eyeU = dot3(eye, u),
      eyeW = dot3(eye, w),
      sin = Math.sin(theta),
      cos = Math.cos(theta),
      outer = radius * radius,
      inner = (radius - SECTOR.rim) ** 2,
      [red, green, blue] = color;
    for (let py = box.y0; py <= box.y1; py++) {
      const ry = rayY[py],
        rowN = ry * normal[1] - Dc * normal[2],
        rowU = ry * u[1] - Dc * u[2],
        rowW = ry * w[1] - Dc * w[2],
        row = py * rw;
      for (let px = box.x0; px <= box.x1; px++) {
        const rx = rayX[px],
          slope = rx * normal[0] + rowN;
        if (slope > -1e-6 && slope < 1e-6) continue;
        const t = -eyeN / slope;
        if (t <= 0 || (!onTop && t >= depth[row + px])) continue;
        const alongW = eyeW + t * (rx * w[0] + rowW);
        if (alongW < 0) continue;
        const alongU = eyeU + t * (rx * u[0] + rowU);
        if (alongU * sin - alongW * cos < 0) continue;
        const distance = alongU * alongU + alongW * alongW;
        if (distance > outer) continue;
        const opacity = distance > inner ? SECTOR.edge : SECTOR.fill,
          j = (row + px) * 4;
        data[j] += (red - data[j]) * opacity;
        data[j + 1] += (green - data[j + 1]) * opacity;
        data[j + 2] += (blue - data[j + 2]) * opacity;
      }
    }
  }
}

/* O valor de cada ângulo, do lado de fora do arco. De dois que se sobrepõem na tela, só aparece o da frente. */
export function drawAngleLabels(ctx, { project, sc }, sectors, background, dpr) {
  const size = Math.max(13, Math.min(18, sc * 0.2)),
    light = background === 'light',
    placed = [];
  ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
  ctx.font = `600 ${size}px system-ui`;
  ctx.textAlign = 'center';
  ctx.textBaseline = 'middle';
  ctx.lineJoin = 'round';
  ctx.lineWidth = 4;
  ctx.strokeStyle = light ? 'rgba(255,255,255,.92)' : 'rgba(8,12,18,.85)';
  for (const sector of [...sectors].sort((a, b) => b.middle[2] - a.middle[2])) {
    const arc = project(pointOf(sector, sector.middle)),
      [cx, cy, cz] = sector.center,
      center = project({ x: cx, y: cy, z: cz }),
      dx = arc.x - center.x,
      dy = arc.y - center.y,
      length = Math.hypot(dx, dy) || 1,
      x = arc.x + (dx / length) * size * 0.95,
      y = arc.y + (dy / length) * size * 0.8;
    if (placed.some(p => Math.abs(p.x - x) < size * 2.1 && Math.abs(p.y - y) < size * 1.15)) continue;
    placed.push({ x, y });
    // A cor da faixa, clareada no fundo escuro e escurecida no claro.
    const text = sector.degrees + '°',
      tone = sector.color.map(v => Math.round(light ? v * 0.42 : v + (255 - v) * 0.45));
    ctx.fillStyle = `rgb(${tone})`;
    ctx.strokeText(text, x, y);
    ctx.fillText(text, x, y);
  }
}
