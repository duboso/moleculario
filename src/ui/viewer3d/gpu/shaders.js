// Os programas da placa de vídeo (GLSL). Cada um repete, no lugar indicado, as contas do desenho pelo processador:
//   sphere, cylinder   molecule-surface.js      lobe     lone-pairs.js        plane, tint   symmetry-planes.js
//   surface            potential-surface.js     sector   bond-angles.js       cloud         bonding-cloud.js
//   resolve            só a placa: junta as amostras
// Esferas e cilindros não têm malha: cada um é um retângulo que o cobre na tela, e o raio de cada amostra é calculado contra o
// sólido (Sigg et al., “GPU-Based Ray-Casting of Quadratic Surfaces”, 2006; referência completa nos créditos). As
// contas são relativas ao sólido, e não ao olho, porque a placa só tem precisão simples.
import { SECTOR } from '../bond-angles.js';
import { BONDING_CLOUD, ELECTRON_CLOUD, LIGHT, SHADE, SOLID_LIGHT } from '../light.js';
import { LOBE } from '../lone-pairs.js';
import { CYLINDER } from '../molecule-surface.js';
import { MESH_SPECULAR, POTENTIAL_STEPS } from '../potential-surface.js';
import { PLANE_EDGE } from '../symmetry-planes.js';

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

/* Amostras: `rays` dá, do lugar de uma amostra na tela, o raio que passa por ela; `depths`, a profundidade de um z; `haze`, a
   cor do fundo e o inverso do raio da vista. */
const FRAGMENT = `${HEADER}
uniform vec4 rays;
uniform vec2 depths;
uniform vec4 haze;
out vec4 paint;

vec3 rayDirection() {
  return normalize(vec3(gl_FragCoord.xy * rays.xy + rays.zw, -eye.z));
}
float depthAt(float z) {
  return depths.x + depths.y / (eye.z - z);
}
// A cor (de 0 a 255) de um ponto da superfície do potencial com a normal dada, visto na direção dada, com luz difusa e brilho (Phong, 1975).
vec4 shaded(vec3 color, vec3 normal, vec3 direction, float specular) {
  const vec3 light = ${vector(LIGHT)};
  float facing = dot(normal, light),
    lit = ${number(SHADE.ambient)}
      + ${number(SHADE.diffuse)} * max(0.0, (facing + ${number(SHADE.wrap)}) / (1.0 + ${number(SHADE.wrap)})),
    shine = max(0.0, dot(light - 2.0 * max(0.0, facing) * normal, direction)),
    shine2 = shine * shine,
    shine8 = shine2 * shine2 * shine2 * shine2;
  return vec4(
    color / 255.0 * lit + shine8 * shine8 * shine8 * specular,
    1.0
  );
}
// O mesmo para um ponto dos sólidos, na altura z, com a luz de SOLID_LIGHT (view.js).
vec4 shadedSolid(vec3 color, vec3 normal, vec3 direction, float specular, float z) {
  const vec3 light = ${vector(LIGHT)};
  float facing = dot(normal, light),
    shine = max(0.0, dot(light - 2.0 * facing * normal, direction)),
    shine2 = shine * shine,
    shine4 = shine2 * shine2,
    shine16 = shine4 * shine4 * shine4 * shine4,
    lit = mix(${number(SOLID_LIGHT.below)}, ${number(SOLID_LIGHT.above)}, normal.y * 0.5 + 0.5)
      + ${number(SOLID_LIGHT.diffuse)} * max(0.0, (facing + ${number(SOLID_LIGHT.wrap)}) / (1.0 + ${number(SOLID_LIGHT.wrap)})),
    gloss = specular * (
      shine16 * shine16 * shine16 * ${number(SOLID_LIGHT.sharp)}
      + shine4 * ${number(SOLID_LIGHT.broad)} * max(0.0, facing)
    );
  return vec4(
    mix(color / 255.0 * lit + gloss, haze.rgb, ${number(SOLID_LIGHT.haze)} * clamp(-z * haze.w, 0.0, 1.0)),
    1.0
  );
}
// Um ponto de uma gota de elétrons, mais opaca no contorno.
vec4 translucent(vec3 normal, vec3 direction) {
  float edge = 1.0 - abs(dot(normal, direction)),
    lit = ${number(ELECTRON_CLOUD.shade)} + (1.0 - ${number(ELECTRON_CLOUD.shade)}) * max(0.0, dot(normal, ${vector(LIGHT)}));
  return vec4(${vector(ELECTRON_CLOUD.color)} / 255.0 * lit, ${number(ELECTRON_CLOUD.opacity)} + ${number(ELECTRON_CLOUD.rim)} * edge * edge);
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
  paint = shadedSolid(look.rgb, normal, direction, look.a, sphere.z + normal.z * sphere.w);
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
  float height = base.z + along * axis.z + normal.z * base.w;
  gl_FragDepth = depthAt(height);
  paint = shadedSolid(
    mix(fromColor, toColor, along / axis.w) * ${number(CYLINDER.tone)},
    normal,
    direction,
    ${number(CYLINDER.specular)},
    height
  );
}`
};

/* A gota do lóbulo é uma malha: procurar, em cada amostra, onde o raio entra nela pede um laço que algumas placas de celular
   interrompem no primeiro passo. A malha é uma só faixa de triângulos, em espiral da extremidade à ponta: `rings` voltas de
   `around` partes. Os vértices ficam `swell` Å para fora, para o contorno coincidir, em média, com o da gota. */
const LOBE_MESH = { around: 64, rings: 32, swell: 0.0006 };
export const LOBE_VERTICES = 2 * (LOBE_MESH.around * (LOBE_MESH.rings + 1) + 1);
const LOBE_PROGRAM = {
  attributes: { tip: 3, width: 1, axis: 3, size: 1 },
  vertex: `${VERTEX}
in vec3 tip;
in float width;
in vec3 axis;
in float size;
out vec3 point;
out vec3 facing;
void main() {
  const float quarter = 1.5707963267948966;
  int turn = gl_VertexID >> 1;
  // O ângulo com o eixo, de 0, na extremidade, a um quarto de volta, na ponta; e o ângulo em volta do eixo.
  float ring = float(turn) / ${number(LOBE_MESH.around)} + float(gl_VertexID & 1) - 1.0,
    polar = clamp(ring / ${number(LOBE_MESH.rings)}, 0.0, 1.0) * quarter,
    round = float(turn % ${LOBE_MESH.around}) / ${number(LOBE_MESH.around)} * 4.0 * quarter,
    c = cos(polar),
    s = sin(polar);
  vec3 side = normalize(cross(axis, abs(axis.y) < 0.8 ? vec3(0.0, 1.0, 0.0) : vec3(1.0, 0.0, 0.0))),
    outward = cos(round) * side + sin(round) * cross(axis, side);
  point = tip + size * ${number(LOBE.length)} * c * c * (c / width * axis + s * width * outward);
  // O gradiente de r³ − length · (x · eixo)², dividido pelo que se anula na ponta.
  facing = normalize(3.0 * c * s / width * outward + (3.0 * c * c - 2.0) * width * axis);
  point += ${number(LOBE_MESH.swell)} * facing;
  gl_Position = projection * vec4(point, 1.0);
}`,
  // `layer`: 0, a gota inteira; com a nuvem das ligações, 1, a parte atrás dela, e 2, a da frente. `front` é a profundidade dela.
  fragment: `${FRAGMENT}
uniform highp sampler2D front;
uniform float layer;
in vec3 point;
in vec3 facing;
void main() {
  if (layer > 0.5) {
    bool isInFront = gl_FragCoord.z < texelFetch(front, ivec2(gl_FragCoord.xy), 0).r;
    if (isInFront != (layer > 1.5)) discard;
  }
  paint = translucent(normalize(facing), normalize(point - eye));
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
uniform vec3 colors[${POTENTIAL_STEPS}];
uniform float range;
in vec3 point;
in vec3 facing;
in float level;
void main() {
  float value = clamp(level / range, -1.0, 1.0);
  float place = (value * 0.5 + 0.5) * float(colors.length() - 1);
  int step = min(int(place), colors.length() - 2);
  paint = shaded(
    round(mix(colors[step], colors[step + 1], place - float(step))),
    normalize(facing),
    normalize(point - eye),
    ${number(MESH_SPECULAR)}
  );
}`
};

/* A nuvem dos elétrons, com a cor pela parte π e pela dos pares livres na densidade de cada ponto. */
const CLOUD = {
  attributes: { position: 3, normal: 3, share: 1, free: 1 },
  vertex: `${VERTEX}
uniform mat3 turn;
in vec3 position;
in vec3 normal;
in float share;
in float free;
out vec3 point;
out vec3 facing;
out float part;
out float lone;
void main() {
  point = turn * position;
  facing = turn * normal;
  part = share;
  lone = free;
  gl_Position = projection * vec4(point, 1.0);
}`,
  fragment: `${FRAGMENT}
uniform vec3 tint;
uniform vec3 piTint;
uniform float opacity;
in vec3 point;
in vec3 facing;
in float part;
in float lone;
void main() {
  vec3 normal = normalize(facing), direction = normalize(point - eye);
  float edge = 1.0 - abs(dot(normal, direction)),
    lit = ${number(BONDING_CLOUD.shade)} + (1.0 - ${number(BONDING_CLOUD.shade)}) * max(0.0, dot(normal, ${vector(LIGHT)}));
  vec3 bonding = mix(tint, piTint, smoothstep(${number(BONDING_CLOUD.piFrom)}, ${number(BONDING_CLOUD.piTo)}, part)),
    color = mix(bonding, ${vector(ELECTRON_CLOUD.color)}, smoothstep(${number(BONDING_CLOUD.loneFrom)}, ${number(BONDING_CLOUD.loneTo)}, lone)) / 255.0;
  paint = vec4(color * lit, mix(opacity, min(1.0, opacity + ${number(BONDING_CLOUD.rim)}), edge * edge));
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
  cloud: CLOUD,
  plane: PLANE,
  tint: TINT,
  resolve: RESOLVE
};
