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

// Anéis pequenos presos num anel grande (macrocycle.js): o desenho em colar só é tentado se algum ângulo dos pequenos se
// desvia do regular mais que `distortion` ou se há erro de leitura, e só serve se acaba com os dois; `flipGain`, quanto a
// energia precisa baixar para um grupo ficar do lado contrário ao dos outros; `rounds`, quantas vezes um grupo pode trocar
// de lado; `maxGroups`, quantos grupos o colar pode ter;
// `shortBranch`, quantos átomos, no máximo, tem um substituinte que pode ficar dentro do anel grande.
export const MACROCYCLE = {
  distortion: Math.PI / 12,
  flipGain: 0.25,
  rounds: 4,
  maxGroups: 10,
  shortBranch: 3
};

// Arranjo de várias moléculas (íons, misturas): espaço entre os desenhos e largura
// das linhas em relação a um quadrado de mesma área.
export const COMPONENT_MARGIN = 1.75;
export const ROW_WIDTH_FACTOR = 1.5;

// Arranjo dos íons de um sal e da água dos hidratos (ions.js). `gap`: distância, em comprimentos de ligação, entre átomos
// de componentes diferentes. As energias só valem umas em relação às outras: a de duas cargas unitárias à distância de
// uma ligação é 1. `steric` afasta de leve todos os átomos, para que um íon fique do lado de fora da molécula;
// `solvation` atrai uma molécula neutra para os íons, e `crowding` afasta as neutras entre si.
// `screening` é a distância em que as forças perdem alcance; `vertical`, a preferência por ficar na mesma altura; `rounds`,
// quantas vezes, no máximo, cada componente pode escolher outro lugar depois que todos entraram, se não passarem de
// `reconsidered`. Além de `cutoff` as forças são desprezadas.
export const ION_ARRANGEMENT = {
  gap: { labeled: 1.75, hidden: 1.5 },
  wall: 20,
  steric: 0.02,
  solvation: 0.4,
  crowding: 0.3,
  screening: 2,
  vertical: 0.01,
  cutoff: 12,
  rounds: 3,
  reconsidered: 12,
  settle: { steps: 600, rate: 0.02, maxStep: 0.1, tolerance: 1e-4 },
  directions: [0, 180, 90, 270, 30, 150, 210, 330, 60, 120, 240, 300, 45, 135, 225, 315].map(degrees => {
    const angle = (degrees * Math.PI) / 180;
    return [Math.cos(angle), -Math.sin(angle)];
  })
};

// Desenho dos sanduíches (sandwich.js): inclinação dos anéis, distância do centro de cada um ao metal e menor comprimento da
// ligação de um ramo; e, para escolher o giro de cada anel, o peso de deixar os ramos e a carga dos lados (`sideways`) e à
// direita (`right`) e a folga entre um ramo e os outros átomos.
export const SANDWICH = {
  tilt: (22 * Math.PI) / 180,
  height: 1.45,
  shortest: 0.5,
  sideways: 1,
  right: 0.1,
  clearance: 1.2
};

// Quando um sistema com pontes é desenhado em perspectiva (cages.js). Ou a maior ligação de anel do desenho plano passa de
// `distortion` vezes a menor, e a perspectiva custa menos que ele, com a deformação das ligações (soma de ln² dos
// comprimentos) incluída; ou há uma gaiola, com dois anéis de até `largestRing` átomos que dividem três ou mais; ou os
// próprios anéis têm um custo de leitura (cage-view.js) maior que `unreadable`, e o da perspectiva é uma fração pequena
// (`clearGain`) do custo do desenho plano. Sem pontes, segue o mesmo caminho o que passa sobre si mesmo: ligações que se
// cruzam ou átomos a menos de `samePoint` ligação.
// Os que cabem no plano com cruzamentos partem de `viewedDirections` vistas da forma 3D, ampliadas por `viewedScale`; os
// `viewedRefined` melhores são corrigidos em até `viewedRounds` rodadas. Fica o desenho de menor energia, em que cada
// cruzamento custa `shownCrossing` a menos, por mostrar qual ligação passa na frente, e o custo de leitura, com
// `fusedOverlap` por átomo que cai sobre um anel fundido ao seu, entra com o peso `readingWeight`. Energias a menos de
// `sameEnergy` são do mesmo desenho. Acima de `largeSize` átomos, só o melhor é corrigido.
export const CAGE = {
  maxAtoms: 60,
  distortion: 1.7,
  distortionWeight: 8,
  unreadable: 1.5,
  largestRing: 8,
  samePoint: 0.5,
  clearGain: 0.5,
  viewedDirections: 50,
  viewedScale: 1.2,
  viewedRefined: 4,
  largeSize: 22,
  viewedRounds: 6,
  shownCrossing: 6,
  readingWeight: 4,
  fusedOverlap: 0.5,
  sameEnergy: 0.05
};

// Forma 3D de uma gaiola (cage-shape.js): número de posições de partida (`foldedStarts`: num sistema que passa sobre si
// mesmo) e de passos, lado do cubo de onde partem (por raiz cúbica do número de átomos), peso das distâncias entre vizinhos
// de um mesmo átomo, distância confortável entre os demais, volume mínimo de um centro com configuração (o de um tetraedro
// regular é 1,03) e fração de cada correção de volume. São igualmente boas as formas de resíduo até `sameResidue` acima do
// menor, no máximo `most`; é a mesma forma se as distâncias diferem menos que `sameShape`, em média quadrática. Uma busca
// grosseira escolhe as `compared` cujas vistas são examinadas, além da primeira, e uma delas a substitui se custa menos que
// `clearGain` vezes o custo dela.
export const CAGE_SHAPE = {
  seed: 1,
  starts: 24,
  foldedStarts: 48,
  steps: 250,
  startSize: 1.5,
  angleWeight: 0.6,
  apart: 1.9,
  apartWeight: 0.05,
  chiralVolume: 0.3,
  volumeStep: 0.5,
  residueError: 1e-6,
  sameResidue: 0.3,
  sameShape: 0.06,
  most: 12,
  compared: 2,
  clearGain: 0.75
};

// Vista de uma gaiola (cage-view.js): custos de leitura, com a medida a partir da qual cada um some (`label`: a de um átomo
// escrito com letra, que ocupa espaço); direções testadas em meia esfera; passos do ajuste da direção; giros testados num
// quarto de volta e desvio em que uma ligação ainda conta como alinhada.
export const CAGE_VIEW = {
  atoms: { weight: 8, enough: 0.6, label: 0.8 },
  bond: { weight: 12, enough: 0.33, label: 0.5 },
  short: { weight: 6, enough: 0.75, labelWeight: 120, label: 0.95 },
  crossing: {
    weight: 0.15,
    shallow: 0.5,
    sine: 0.7,
    fromEnd: 0.25,
    substituent: 2,
    hidden: 120,
    label: 0.85
  },
  angle: { weight: 2, enough: (40 * Math.PI) / 180 },
  straight: { weight: 2.5, enough: (30 * Math.PI) / 180 },
  flatLook: 3,
  inside: 0.5,
  ringArea: { weight: 24, enough: 0.6 },
  directions: 500,
  glances: 120,
  sameDirection: 0.95,
  firstStep: 0.06,
  lastStep: 0.004,
  turns: 90,
  aligned: (4 * Math.PI) / 180
};
