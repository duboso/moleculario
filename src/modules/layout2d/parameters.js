// Parâmetros do layout 2D. Distâncias em comprimentos de ligação; ângulos em radianos.
// Os custos só valem uns em relação aos outros: o que importa é a ordem de gravidade
// (sobreposição e cruzamento ≫ substituinte dentro de anel > aproximação de rótulos >
// ângulos imperfeitos).

// Maior anel cuja forma de referência é o polígono regular; acima disso o anel é
// tratado como macrociclo flexível.
export const RIGID_RING_SIZE = 8;

// Distância mínima confortável entre dois átomos não ligados. Carbonos sem rótulo
// podem chegar mais perto que átomos com símbolo escrito.
export const LABEL_GAP = { hiddenPair: 0.78, hiddenOne: 0.88, labeled: 1 };

// Pesos do modelo de energia (energy.js). Ligações são bem mais rígidas que os
// ângulos, para que a tensão deforme ângulos e não comprimentos; sobreposição de
// átomos e cruzamentos são os erros mais graves.
export const ENERGY = {
  bond: 24,
  // Comprimentos fora destes limites são um erro de leitura: sem isso, um sistema com pontes
  // seria espremido ou esticado só para evitar um cruzamento.
  bondLimits: { min: 0.45, max: 1.5 },
  ringAngle: 2,
  // Corda 1-3 de macrociclos, que só impede o anel de se dobrar.
  macrocycleChord: 2,
  // Setores entre ligações; o peso é maior em carbonos com ligação múltipla
  // (alcenos, carbonilas), cuja geometria trigonal o leitor espera ver.
  sector: { weight: 2, unsaturatedCarbonWeight: 3 },
  // Duas ligações de um mesmo átomo a menos de 60° se confundem.
  minSector: { angle: Math.PI / 3, weight: 3 },
  // Carbono quaternário da cadeia principal: ramos opostos e simétricos.
  chainBranches: { opposite: 3, symmetric: 2 },
  // Átomos não ligados: abaixo da folga entre rótulos (peso menor entre carbonos
  // sem rótulo) e, muito mais caro, abaixo da distância em que se confundem, o que é um
  // erro de leitura.
  contact: { hidden: 5, labeled: 24, overlap: 200, overlapDistance: 0.42 },
  // Átomo encostado no interior de uma ligação: a projeção conta só entre as frações
  // endMargin e 1 − endMargin; o custo cresce abaixo de `near` e muito mais abaixo
  // de `touch`.
  clearance: { endMargin: 0.08, near: 0.36, nearWeight: 12, touch: 0.18, touchWeight: 200 },
  // Termos discretos. Um substituinte dentro da face de um anel é um erro de
  // leitura comparável a um cruzamento de ligações.
  crossing: 12,
  insideRing: 3,
  // Zigue-zague: em quatro átomos consecutivos de uma cadeia, o primeiro e o último
  // ficam em lados opostos da ligação central (anti). É uma preferência de estilo:
  // perde para qualquer defeito de leitura.
  zigzag: 0.5,
  // Ligação dupla E/Z: substituinte do lado errado, e área (produto vetorial)
  // abaixo da qual o lado fica ambíguo.
  stereo: { wrongSide: 40, minArea: 0.2 }
};

// Preferência, em cadeias abertas, pelos grupos carbonila acima da cadeia.
export const CARBONYL_BELOW_COST = 0.08;

// Sequências de viradas guardadas a cada átomo na busca do traçado da cadeia principal.
export const BACKBONE_BEAM = 32;

// Ordem de desenho dos anéis: primeiro o que tem mais átomos já posicionados; entre
// esses, o mais completo e o menor.
export const RING_ORDER_SIZE_WEIGHT = 0.02;

// Variantes de construção testadas (o lado preferido dos ramos nos empates de
// energia): árvores alternam o lado de cada expansão e são baratas; moléculas muito
// grandes ficam com poucas tentativas.
export const LAYOUT_TRIES = { acyclic: 16, cyclic: 4, large: 4, largeSize: 100 };

// Refinamento (descida com inércia e passo precondicionado pela rigidez): limite de
// passos, inércia, fração do passo de Newton e força residual abaixo da qual o
// desenho é considerado estável: a de uma ligação esticada em 0,1% (a força de uma
// ligação é 2 × peso × estiramento). Um critério pelo tamanho do passo não serve:
// um anel espiro gira quase livremente e mantém passos pequenos sem mudar o desenho.
export const REFINE = {
  iterations: 600,
  momentum: 0.9,
  step: 0.5,
  forceTolerance: 2 * ENERGY.bond * 0.001
};

// Correção de desenhos com erro de leitura (untangle.js): giros testados em cada ramo,
// quantos movimentos são refinados por rodada, limite de rodadas e de átomos.
export const UNTANGLE = {
  angles: [Math.PI / 6, -Math.PI / 6, Math.PI / 3, -Math.PI / 3],
  refined: 12,
  rounds: 8,
  maxAtoms: 120
};

// Lado de referência para desfazer ângulos degenerados (0° ou 180°) na relaxação;
// qualquer direção fixa serve, desde que não seja paralela a uma ligação da rede.
export const DEGENERATE_SIDE = [Math.cos(1), Math.sin(1)];

// Moldes de sistemas de anéis (ringsystems.js): quantos anéis iniciais e quantas
// faces externas são testados, quantos anéis no máximo se combinam para formar uma
// face externa, a partir de quantos anéis a busca de faces não é feita, quantas
// varreduras tem a projeção baricêntrica e quantas combinações de pontas são testadas
// para corrigir as duplas E de um anel e quantos moldes do maior sistema são tentados
// enquanto o desenho da molécula tiver erro de leitura.
export const RING_SYSTEM = {
  constructiveStarts: 6,
  outerFaces: 4,
  combinedRings: 3,
  maxRingsForFaces: 40,
  barycentricSweeps: 200,
  reflections: 8,
  alternatives: 4
};

// Arranjo de várias moléculas (íons, misturas): espaço entre os desenhos e largura
// das linhas em relação a um quadrado de mesma área.
export const COMPONENT_MARGIN = 1.75;
export const ROW_WIDTH_FACTOR = 1.5;
