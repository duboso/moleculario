// Os programas da placa de vídeo (GLSL). Cada um repete, no lugar indicado, as contas do desenho pelo processador:
//   sphere, cylinder   molecule-surface.js      lobe     lone-pairs.js        plane, tint   symmetry-planes.js
//   surface            potential-surface.js     sector   bond-angles.js       resolve       só a placa: junta as amostras
// Esferas, cilindros e lóbulos não têm malha: cada um é um retângulo que o cobre na tela, e o raio de cada amostra é
// calculado contra o sólido (Sigg et al., “GPU-Based Ray-Casting of Quadratic Surfaces”, 2006; referência completa nos
// créditos). As contas são relativas ao sólido, e não ao olho, porque a placa só tem precisão simples.
import { SECTOR } from '../bond-angles.js';
import { LOBE } from '../lone-pairs.js';
import { CYLINDER } from '../molecule-surface.js';
import { MESH_SPECULAR, POTENTIAL_COLORS } from '../potential-surface.js';
import { PLANE_EDGE } from '../symmetry-planes.js';
import { LIGHT, SHADE } from '../view.js';

/* Um número e um vetor escritos em GLSL. Os valores vão nos textos como ${number(x)}, sem espaços dentro das chaves: é o que
   permite à montagem da página (scripts/page.mjs) reconhecer estas linhas. */
const number = x => (Number.isInteger(x) ? x + '.0' : String(x)),
  vector = v => `vec3(${v.map(number)})`;

const HEADER = `#version 300 es
precision highp float;
uniform vec3 eye;
`;

/* Vértices: `projection` leva um ponto da vista à tela; `pixel` é o tamanho de 1 px da página, na escala de −1 a 1 da tela;
   `scale`, quantos px tem 1 Å no centro. */
const VERTEX = `${HEADER}
uniform mat4 projection;
uniform vec2 pixel;
uniform float scale;

vec2 onScreen(vec3 point) {
  vec4 at = projection * vec4(point, 1.0);
  return at.xy / at.w;
}
// Quanto se afasta do centro, em px da página, um sólido de raio radius cujo ponto mais próximo está em nearZ.
float reach(float nearZ, float radius) {
  return 1.05 * scale * radius * eye.z / (eye.z - nearZ) + 2.0;
}
vec2 corner() {
  return vec2(gl_VertexID & 1, gl_VertexID >> 1) * 2.0 - 1.0;
}
`;

/* Amostras: `rays` dá, do lugar de uma amostra na tela, o raio que passa por ela; `depths`, a profundidade de um z. */
const FRAGMENT = `${HEADER}
uniform vec4 rays;
uniform vec2 depths;
out vec4 paint;

vec3 rayDirection() {
  return normalize(vec3(gl_FragCoord.xy * rays.xy + rays.zw, -eye.z));
}
float depthAt(float z) {
  return depths.x + depths.y / (eye.z - z);
}
// A cor (de 0 a 255) de um ponto com a normal dada, visto na direção dada, com luz difusa e brilho (Phong, 1975).
vec4 shaded(vec3 color, vec3 normal, vec3 direction, float specular) {
  const vec3 light = ${vector(LIGHT)};
  float facing = max(0.0, dot(normal, light)),
    shine = max(0.0, dot(light - 2.0 * facing * normal, direction)),
    shine2 = shine * shine,
    shine8 = shine2 * shine2 * shine2 * shine2;
  return vec4(
    color / 255.0 * (${number(SHADE.ambient)} + ${number(SHADE.diffuse)} * facing) + shine8 * shine8 * shine8 * specular,
    1.0
  );
}
`;

const SPHERE = {
  attributes: { center: 3, radius: 1, color: 3, specular: 1 },
  vertex: `${VERTEX}
in vec3 center;
in float radius;
in vec3 color;
in float specular;
flat out vec4 sphere;
flat out vec4 look;
void main() {
  sphere = vec4(center, radius);
  look = vec4(color, specular);
  gl_Position = vec4(onScreen(center) + corner() * reach(center.z + radius, radius) * pixel, 0.0, 1.0);
}`,
  fragment: `${FRAGMENT}
flat in vec4 sphere;
flat in vec4 look;
void main() {
  vec3 direction = rayDirection(), fromEye = eye - sphere.xyz;
  // O ponto do raio mais próximo do centro e, dele, a metade da corda dentro da esfera.
  vec3 closest = fromEye - dot(fromEye, direction) * direction;
  float inside = sphere.w * sphere.w - dot(closest, closest);
  if (inside < 0.0) discard;
  vec3 normal = (closest - sqrt(inside) * direction) / sphere.w;
  gl_FragDepth = depthAt(sphere.z + normal.z * sphere.w);
  paint = shaded(look.rgb, normal, direction, look.a);
}`
};

const CYLINDER_PROGRAM = {
  attributes: { start: 3, radius: 1, end: 3, startColor: 3, endColor: 3 },
  vertex: `${VERTEX}
in vec3 start;
in float radius;
in vec3 end;
in vec3 startColor;
in vec3 endColor;
flat out vec4 base;
flat out vec4 axis;
flat out vec3 fromColor;
flat out vec3 toColor;
void main() {
  vec3 along = end - start;
  float size = length(along);
  base = vec4(start, radius);
  axis = vec4(along / max(size, 1e-6), size);
  fromColor = startColor;
  toColor = endColor;
  // Um retângulo ao longo do eixo projetado, em px da página.
  vec2 a = onScreen(start) / pixel, b = onScreen(end) / pixel, line = b - a, side = corner();
  float extent = length(line), margin = reach(max(start.z, end.z) + radius, radius);
  line = extent > 1e-3 ? line / extent : vec2(1.0, 0.0);
  vec2 at = (side.x < 0.0 ? a : b) + (line * side.x + vec2(-line.y, line.x) * side.y) * margin;
  gl_Position = vec4(at * pixel, 0.0, 1.0);
}`,
  fragment: `${FRAGMENT}
flat in vec4 base;
flat in vec4 axis;
flat in vec3 fromColor;
flat in vec3 toColor;
void main() {
  vec3 direction = rayDirection(), origin = eye - base.xyz;
  origin -= dot(origin, direction) * direction;
  // O raio e a sua origem, separados na parte ao longo do eixo e na parte perpendicular a ele.
  float originAlong = dot(origin, axis.xyz), perDistance = dot(direction, axis.xyz);
  vec3 across = origin - originAlong * axis.xyz, turned = direction - perDistance * axis.xyz;
  float sine = dot(turned, turned);
  if (sine < 1e-12) discard;
  float middle = -dot(across, turned) / sine;
  vec3 closest = across + middle * turned;
  float inside = base.w * base.w - dot(closest, closest);
  if (inside < 0.0) discard;
  // A entrada do raio no cilindro ou, pela ponta aberta, a saída.
  float chord = sqrt(inside / sine), distance = middle - chord, along = originAlong + distance * perDistance;
  if (along < 0.0 || along > axis.w) {
    distance = middle + chord;
    along = originAlong + distance * perDistance;
    if (along < 0.0 || along > axis.w) discard;
  }
  vec3 normal = normalize(across + distance * turned);
  gl_FragDepth = depthAt(base.z + along * axis.z + normal.z * base.w);
  paint = shaded(
    mix(fromColor, toColor, along / axis.w) * ${number(CYLINDER.tone)},
    normal,
    direction,
    ${number(CYLINDER.specular)}
  );
}`
};

/* O elipsoide do lóbulo: |x|² · LOBE_ACROSS + (x · eixo)² · LOBE_STRETCH = 1. */
const LOBE_ACROSS = 1 / LOBE.width ** 2,
  LOBE_STRETCH = 1 / LOBE.half ** 2 - LOBE_ACROSS;
const LOBE_PROGRAM = {
  attributes: { center: 3, axis: 3 },
  vertex: `${VERTEX}
in vec3 center;
in vec3 axis;
flat out vec3 middle;
flat out vec3 pole;
void main() {
  middle = center;
  pole = axis;
  gl_Position = vec4(
    onScreen(center) + corner() * reach(center.z + ${number(LOBE.half)}, ${number(LOBE.half)}) * pixel,
    0.0,
    1.0
  );
}`,
  fragment: `${FRAGMENT}
flat in vec3 middle;
flat in vec3 pole;
void main() {
  const float across = ${number(LOBE_ACROSS)}, stretch = ${number(LOBE_STRETCH)};
  vec3 direction = rayDirection(), origin = eye - middle;
  origin -= dot(origin, direction) * direction;
  float originAlong = dot(origin, pole), perDistance = dot(direction, pole),
    a = across + perDistance * perDistance * stretch,
    b = originAlong * perDistance * stretch,
    c = dot(origin, origin) * across + originAlong * originAlong * stretch - 1.0,
    inside = b * b - a * c;
  if (inside < 0.0) discard;
  vec3 hit = origin - (b + sqrt(inside)) / a * direction;
  vec3 normal = normalize(hit * across + dot(hit, pole) * stretch * pole);
  float edge = 1.0 - abs(dot(normal, direction));
  gl_FragDepth = depthAt(middle.z + hit.z);
  paint = vec4(${vector(LOBE.color)} / 255.0, ${number(LOBE.opacity)} + ${number(LOBE.rim)} * edge * edge);
}`
};

const SECTOR_PROGRAM = {
  attributes: { center: 3, radius: 1, u: 3, cosine: 1, w: 3, sine: 1, color: 3 },
  vertex: `${VERTEX}
in vec3 center;
in float radius;
in vec3 u;
in float cosine;
in vec3 w;
in float sine;
in vec3 color;
out vec2 at;
flat out vec4 slice;
flat out vec3 tone;
void main() {
  // O retângulo do plano que contém a fatia: de u, no ângulo 0, até o ângulo de cosseno e seno dados.
  vec2 side = corner() * 0.5 + 0.5;
  at = vec2(mix(min(0.0, cosine), 1.0, side.x), side.y) * radius;
  slice = vec4(cosine, sine, radius * radius, (radius - ${number(SECTOR.rim)}) * (radius - ${number(SECTOR.rim)}));
  tone = color / 255.0;
  gl_Position = projection * vec4(center + at.x * u + at.y * w, 1.0);
}`,
  fragment: `${FRAGMENT}
in vec2 at;
flat in vec4 slice;
flat in vec3 tone;
void main() {
  float distance = dot(at, at);
  if (at.x * slice.y - at.y * slice.x < 0.0 || distance > slice.z) discard;
  paint = vec4(tone, distance > slice.w ? ${number(SECTOR.edge)} : ${number(SECTOR.fill)});
}`
};

const SURFACE = {
  attributes: { position: 3, normal: 3, potential: 1 },
  vertex: `${VERTEX}
uniform mat3 turn;
in vec3 position;
in vec3 normal;
in float potential;
out vec3 point;
out vec3 facing;
out float level;
void main() {
  point = turn * position;
  facing = turn * normal;
  level = potential;
  gl_Position = projection * vec4(point, 1.0);
}`,
  fragment: `${FRAGMENT}
uniform float range;
in vec3 point;
in vec3 facing;
in float level;
void main() {
  float value = clamp(level / range, -1.0, 1.0);
  vec3 end = value < 0.0 ? ${vector(POTENTIAL_COLORS.negative)} : ${vector(POTENTIAL_COLORS.positive)};
  paint = shaded(
    round(mix(vec3(255.0), end, abs(value))),
    normalize(facing),
    normalize(point - eye),
    ${number(MESH_SPECULAR)}
  );
}`
};

/* Os planos só contam as suas camadas em cada amostra, numa imagem à parte: miolos no vermelho, contornos no verde. */
const PLANE = {
  attributes: { corner0: 3, corner1: 3, corner2: 3, corner3: 3, side0: 3, side1: 3, side2: 3, side3: 3 },
  vertex: `${VERTEX}
in vec3 corner0;
in vec3 corner1;
in vec3 corner2;
in vec3 corner3;
in vec3 side0;
in vec3 side1;
in vec3 side2;
in vec3 side3;
flat out mat4x3 sides;
void main() {
  sides = mat4x3(side0, side1, side2, side3);
  vec3 at = gl_VertexID == 0 ? corner0 : gl_VertexID == 1 ? corner1 : gl_VertexID == 2 ? corner3 : corner2;
  gl_Position = projection * vec4(at, 1.0);
}`,
  fragment: `${FRAGMENT}
uniform vec4 toPage;
flat in mat4x3 sides;
void main() {
  // A distância da amostra a cada lado, em px da página.
  vec4 distances = vec3(gl_FragCoord.xy * toPage.xy + toPage.zw, 1.0) * sides;
  float nearest = min(min(distances.x, distances.y), min(distances.z, distances.w));
  paint = nearest < ${number(PLANE_EDGE)} ? vec4(0.0, 1.0 / 255.0, 0.0, 0.0) : vec4(1.0 / 255.0, 0.0, 0.0, 0.0);
}`
};

const SCREEN = `#version 300 es
out vec2 at;
void main() {
  at = vec2((gl_VertexID << 1) & 2, gl_VertexID & 2);
  gl_Position = vec4(at * 2.0 - 1.0, 0.0, 1.0);
}`;

/* As camadas de plano contadas, misturadas de uma vez só. */
const TINT = {
  attributes: {},
  vertex: SCREEN,
  fragment: `#version 300 es
precision highp float;
uniform sampler2D image;
uniform vec3 tint;
uniform vec2 opacity;
out vec4 paint;
void main() {
  vec2 layers = round(texelFetch(image, ivec2(gl_FragCoord.xy), 0).rg * 255.0);
  if (layers.x + layers.y == 0.0) discard;
  float fill = 1.0 - pow(1.0 - opacity.x, layers.x);
  paint = vec4(tint, layers.y > 0.0 ? max(opacity.y, fill) : fill);
}`
};

/* A imagem final: cada pixel é a média das suas amostras. */
const RESOLVE = {
  attributes: {},
  vertex: SCREEN,
  fragment: `#version 300 es
precision highp float;
uniform sampler2D image;
in vec2 at;
out vec4 paint;
void main() {
  paint = vec4(texture(image, at).rgb, 1.0);
}`
};

export const PROGRAMS = {
  sphere: SPHERE,
  cylinder: CYLINDER_PROGRAM,
  lobe: LOBE_PROGRAM,
  sector: SECTOR_PROGRAM,
  surface: SURFACE,
  plane: PLANE,
  tint: TINT,
  resolve: RESOLVE
};
