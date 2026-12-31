// Comprimentos de ligação (Å) e ângulos (graus) por tipo, arredondados das geometrias experimentais em fase gasosa
// reunidas pelo NIST (CCCBDB). Os marcados com * não têm medida lá e são de geometrias calculadas com
// B3LYP-D3/def2-TZVP. As fontes estão nos créditos do app. São valores por tipo de ligação, e não por molécula.

// Ligação simples entre carbonos: soma de um raio por hibridização (1 = sp, 2 = sp², 3 = sp³).
export const CARBON_RADIUS = { 1: 0.693, 2: 0.737, 3: 0.765 };
// Entre carbonos sp³ de anéis de três, com e sem heteroátomo, e de quatro.
export const SMALL_RING_CARBON = { three: 1.501, heteroThree: 1.475, four: 1.555 };
export const CYCLOPROPENE_DOUBLE = 1.296;
// Entre duas carbonilas (glioxal).
export const DICARBONYL = 1.526;

// Ligações simples do carbono com cada elemento, pela hibridização do carbono. As que faltam são a do sp³ menos a
// diferença entre os raios do carbono.
export const CARBON_SINGLE = {
  H: { 1: 1.062, 2: 1.085, 3: 1.092 },
  N: { 1: 1.347, 2: 1.37, 3: 1.465 },
  O: { 2: 1.355, 3: 1.422 },
  F: { 1: 1.28, 2: 1.35, 3: 1.383 },
  // * As de sp² com Si, P, S e I: a medida do sp³ menos a diferença calculada entre as duas.
  Si: { 2: 1.856, 3: 1.87 },
  P: { 2: 1.827, 3: 1.858 },
  S: { 2: 1.743, 3: 1.81 },
  Cl: { 1: 1.633, 2: 1.732, 3: 1.775 },
  Br: { 1: 1.789, 2: 1.884, 3: 1.934 },
  I: { 2: 2.08, 3: 2.136 },
  B: { 3: 1.578 }
};
// C–H de aldeídos.
export const ALDEHYDE_HYDROGEN = 1.108;
// Carbono ligado a enxofre com quatro ligantes (sulfonas) e, se for sp², também com três (sulfóxidos).
export const CARBON_SULFONYL = 1.777;
// * Carbono sp² ligado a fósforo com quatro ligantes ou mais.
export const CARBON_PHOSPHORYL = 1.795;
// Cada flúor a mais no mesmo carbono encurta as ligações C–F (CH₃F, CH₂F₂, CHF₃, CF₄).
export const GEMINAL_FLUORINE = -0.022;
// Ligação simples entre um carbono e um centro N⁺ sp² (nitro).
export const CARBON_NITRO = 1.487;

// Demais ligações, pelos símbolos em ordem alfabética.
export const SINGLE = {
  'F-H': 0.917,
  'Cl-H': 1.275,
  'Br-H': 1.414,
  'H-I': 1.609,
  'H-N': 1.014,
  'H-O': 0.962,
  'H-S': 1.336,
  'H-P': 1.42,
  'H-Si': 1.482,
  'N-N': 1.446,
  'N-O': 1.43,
  'F-N': 1.37,
  'Cl-N': 1.76,
  'O-O': 1.475,
  'Cl-O': 1.69,
  'N-S': 1.715, // *
  'O-S': 1.59,
  'F-S': 1.561,
  'Cl-S': 2.014,
  'S-S': 2.038,
  'N-P': 1.708, // *
  'O-P': 1.667, // *
  'F-P': 1.565,
  'Cl-P': 2.043,
  'N-Si': 1.72, // *
  'O-Si': 1.65, // *
  'F-Si': 1.555,
  'Cl-Si': 2.02,
  'Si-Si': 2.32,
  'B-N': 1.436,
  'B-O': 1.365,
  'B-F': 1.307,
  'B-Cl': 1.742,
  'B-Br': 1.893,
  'B-I': 2.11, // no cristal (Albert e Schmitt, 2001)
  'Be-Cl': 1.75,
  'Cl-Mg': 2.18,
  'Al-F': 1.63,
  'Al-Cl': 2.06,
  'Al-Br': 2.211,
  'Br-Si': 2.183,
  'Br-P': 2.22,
  'As-H': 1.511,
  'H-Se': 1.46,
  'H-Te': 1.651,
  'H-Sb': 1.7,
  'As-F': 1.706,
  'As-Cl': 2.166,
  'As-Br': 2.324,
  'Cl-Sb': 2.333,
  'Cl-Se': 2.177, // *
  'Cl-Te': 2.35, // *
  'Cl-Ti': 2.17,
  'F-O': 1.405,
  'Cl-F': 1.65
};
// * As mais curtas, com o S de três ligantes ou mais (sulfonamidas) e o P de quatro ou mais (fosfatos).
export const OXIDIZED_SINGLE = { 'N-S': 1.658, 'N-P': 1.666, 'O-P': 1.601 };
export const DOUBLE = {
  'C-C': 1.337,
  'C-N': 1.273,
  'C-O': 1.212,
  'C-S': 1.611,
  'N-N': 1.252,
  'N-O': 1.2,
  'O-S': 1.427,
  'O-P': 1.455
};
// Dupla com um átomo sp numa das pontas (alenos, cetenos, CO₂, isocianatos).
export const CUMULATED = { 'C-C': 1.31, 'C-N': 1.214, 'C-O': 1.163, 'C-S': 1.557, 'N-N': 1.18 };
export const TRIPLE = { 'C-C': 1.205, 'C-N': 1.157 };
// Cl–S com o enxofre ligado a oxigênio (SOCl₂, SO₂Cl₂).
export const SULFINYL_CHLORIDE = 2.07;
// P–Cl com o fósforo tetraédrico (POCl₃).
export const PHOSPHORYL_CHLORIDE = 1.989;
// C=O com halogênio no mesmo carbono (COF₂, COCl₂).
export const ACYL_HALIDE = 1.175;
// Azidas: a ligação do N substituído e a do N terminal.
export const AZIDE = { inner: 1.237, terminal: 1.133 };
// Dupla S=O com um par isolado no enxofre (sulfóxidos).
export const SULFINYL = 1.48;
// N–O equivalentes por ressonância (nitro, nitrato).
export const NITRO = 1.22;
// N–O do NO₂.
export const NITROGEN_DIOXIDE = 1.193;

// Centros com cinco direções: as ligações do eixo são mais longas que as do equador, com par isolado (SF₄, ClF₃) e sem
// (PF₅).
export const AXIAL = {
  lonePair: { axial: 1.04, equatorial: 0.98 },
  full: { axial: 1.007, equatorial: 0.98 }
};
export const SEESAW = { axes: 175, axialEquatorial: 87.8, equatorial: 102 };

// XeF₆ idealizado: ângulo de cada trio de flúores com o par isolado, que afasta os três mais próximos dele.
export const DISTORTED_OCTAHEDRON = [67, 130];

// Anéis aromáticos com os elétrons igualmente distribuídos (benzeno, piridina).
export const AROMATIC = { 'C-C': 1.397, 'C-N': 1.339 };
// Em anéis fundidos (naftaleno), quanto a ligação C–C encurta, em Å por unidade de ordem π acima da do benzeno. Ajustado às
// geometrias B3LYP-D3/def2-TZVP do naftaleno e do azuleno.
export const PI_ORDER = { benzene: 2 / 3, shortening: 0.275 };
// Anéis de cinco com um heteroátomo que cede o par isolado (furano, pirrol, tiofeno): simples e duplas ainda diferem.
export const HETEROAROMATIC = {
  single: { 'C-C': 1.424, 'C-N': 1.372, 'C-O': 1.362, 'C-S': 1.714, 'C-Se': 1.87 /* * */ },
  double: { 'C-C': 1.368, 'C-N': 1.316 }
};

// Centros sp² com uma ligação dupla: ângulo entre ela e cada ligação simples, e entre as duas simples, conforme a
// ligação simples seja a um átomo que atrai mais os elétrons (O e halogênios).
export const TRIGONAL = {
  double: 122,
  carbonDouble: 123.7,
  single: 116,
  polarDouble: 124.5,
  polarSingle: 111.5,
  nitro: 125.3
};
// Centros angulares e piramidais: com par isolado, pelo número de hidrogênios entre os dois ligantes; `polar` quando um
// deles é N, O ou halogênio.
export const LONE_PAIR = {
  N: [111, 109, 106.7, 104],
  O: [111.5, 108, 104.5, 101.5],
  S: [99, 97.5, 92.1, 103],
  P: [98.8, 96.5, 93.4, 100],
  // * Os de Se, As, Te e Sb com carbono e o de Se e Te com halogênio.
  Se: [97.4, 95.3, 90.9, 102.2],
  As: [97.4, 95.4, 92.1, 98.6],
  Te: [95, 93.7, 90.3, 100.1],
  Sb: [95, 94.1, 91.6, 97.2]
};
// * O ligado a um ou a dois átomos de silício abre bastante o ângulo.
export const SILOXANE = { one: 121, two: 150 };
// Centros sp² com dois ligantes e um par isolado (iminas, SO₂) ou com o par conjugado (O de ácidos e ésteres).
export const BENT = {
  N: { polar: 110, other: 116 },
  O: { hydrogen: 107, polar: 102, other: 115.5 },
  S: { hydrogen: 97, other: 98 },
  Se: { hydrogen: 95.3, other: 97.4 },
  Te: { hydrogen: 93.7, other: 95 }
};
export const SULFUR_DIOXIDE = 119.5;
// Centros sp² com dois ligantes e um elétron sozinho no plano: o N do NO₂ e, * de cálculos B3LYP/6-31G*, o C dos radicais acila
// (o ligante com a dupla é O) e vinila.
export const UNPAIRED = { N: 134.1, acyl: 126, vinyl: 138 };
// Centros com quatro ligantes: H e átomos pesados, e os oxigênios de sulfonas, sulfatos e fosfatos.
export const TETRAHEDRAL = {
  hydrogens: 107.8,
  // H–C–H num carbono com halogênio.
  haloHydrogens: 111,
  mixed: 109.7,
  heavy: 112,
  polar: 109.5,
  halogens: 110,
  oxo: { double: 121, mixed: 108, single: 102.5 },
  phosphoryl: { mixed: 115, single: 103.5 },
  sulfinyl: { double: 106.7, single: 97 }
};
// Ângulo entre os dois ligantes de fora de um anel pequeno: abre à medida que o do anel fecha (H–C–H do ciclopropano).
export const EXOCYCLIC = { base: 109.5, slope: 0.105 };
// Anel de cinco não plano: centros sp³, sp² e S.
export const FIVE_RING = { sp3: 104.5, sp2: 110, S: 93, Se: 89.6 /* * */ };
// Fora de um anel plano, a ligação se inclina para o heteroátomo vizinho (H–C2 do pirrol e da piridina), em graus.
export const LEAN_TO_HETEROATOM = { 5: { N: 4.5, S: 4.5, O: 9 }, 6: { N: 1.5 } };
// Num anel plano de cinco, os heteroátomos fecham o ângulo ou o abrem: S 92°, O 106,6°, N sem H 105°, N com H 109°.
export const PLANAR_RING_ANGLE = {
  S: 91,
  Se: 87.1 /* * */,
  O: 106.5,
  N: { two: 104.5, three: 109 },
  six: { N: 116.5 }
};
