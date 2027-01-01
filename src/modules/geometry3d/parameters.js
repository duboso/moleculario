// Parâmetros da geometria 3D. Distâncias em Å, ângulos em graus e rigidezes
// relativas (1 é a de uma ligação). O otimizador satisfaz vínculos de distância por
// projeções sucessivas; os pesos só valem uns em relação aos outros.

// Geometria de cada hibridização (1 = sp, 2 = sp², 3 = sp³): ângulo ideal, fator de
// encurtamento de uma ligação simples e se o centro é plano.
export const HYBRIDIZATION = {
  1: { type: 'sp', angle: 180, single: 0.96, planar: true },
  2: { type: 'sp2', angle: 120, single: 0.97, planar: true },
  3: { type: 'sp3', angle: 109.5, single: 1, planar: false }
};

// Ligações entre elementos sem valor medido na tabela (`reference-values.js`): soma dos raios covalentes, encurtada em
// anéis aromáticos e em ligações múltiplas.
export const BOND_SHORTENING = { aromatic: 0.94, double: 0.88, triple: 0.79 };

// Rigidez de cada tipo de vínculo de distância.
export const STIFFNESS = {
  bond: 1,
  // Os ângulos cedem bem antes das ligações, como nas moléculas reais (anéis tensionados).
  angle: 0.25,
  planarRing: 1,
  // Distância entre os substituintes de uma ligação dupla com estereoquímica E/Z.
  stereoDouble: 1.2,
  cumulene: 0.9,
  // Lado (cis/trans) dos substituintes de uma ligação simples entre centros sp²,
  // como no desenho 2D.
  conjugated: 0.8
};

// Centros com `ligands` ou mais ligantes e sem arranjo definido (SF₆, metais): ângulo mínimo entre dois ligantes
// e, com exatamente cinco, um empurrão fraco (`spread`) que afasta todos os pares, como a
// repulsão dos pares de elétrons, e separa a bipirâmide trigonal da pirâmide quadrada.
export const HYPERVALENT = { ligands: 5, minimumAngle: 90, stiffness: 0.9, spread: 0.05 };

// Conformação alternada nas ligações dos anéis saturados alternados: diedro mínimo
// entre substituintes das duas pontas (55°, o do ciclo-hexano).
export const STAGGERING = { gauche: 55, stiffness: 0.5 };

// Repulsão entre átomos a três ou mais ligações: abaixo da fração `radiusFactor` da
// soma dos raios de van der Waals (`hydrogenBond`: entre o H de um OH ou NH e um átomo com pares livres).
export const REPULSION = { radiusFactor: 0.75, hydrogenBond: 0.65, strength: 0.25 };

// Coordenadas iniciais a partir do desenho 2D: comprimento médio de ligação, espessura
// da profundidade aleatória, profundidade de um ligante em cunha, alternância dos anéis
// saturados e posição dos hidrogênios implícitos.
export const INITIAL = {
  bondLength: 1.5,
  depth: 1.8,
  wedgeDepth: 0.9,
  // Afastamento do plano, para cada lado, dos átomos de anéis saturados pares (cadeira).
  ringPucker: 0.25,
  hydrogen: { distance: 1.05, sp3Spread: 2.5, sp3Depth: 1.6, planarDepth: 0.02, collinear: 0.25 }
};

// Rotação em torno de ligações simples que separam a molécula (rotores).
export const ROTORS = {
  // A cada quantas iterações os rotores são reorientados.
  interval: 16,
  // Atenuação da folga de contato pela distância topológica (3, 4 ou 5 ligações).
  contactScale: { 3: 0.8, 4: 0.88, 5: 1 },
  // Preferência pela conformação anti entre os dois ramos pesados de uma ligação sp³–sp³.
  anti: 0.2,
  // Preferência por um OH ou NH₂ eclipsado com a carbonila vizinha.
  eclipsed: 0.2,
  // Peso de 1 kcal/mol dos perfis de `LONE_PAIR_ROTATION`.
  lonePair: 0.04,
  // Conjugação entre dois anéis aromáticos ligados (planos próximos).
  conjugation: 0.4,
  // Custo mínimo de girar, para desempatar a favor da conformação atual.
  rest: 0.002
};

// Energia ao girar uma ligação simples entre dois átomos com pares isolados, em kcal/mol: [V₁, V₂, V₃], com a soma de
// Vₙ·(1 + cos nφ)/2 sobre os diedros φ entre os ligantes das duas pontas. Os pares isolados se evitam, e os ligantes ficam quase
// perpendiculares (85° no dissulfeto de dimetila). Ajustados a cálculos ωB97X/def2-TZVP de CH₃SSCH₃, N₂H₄, NH₂OH, NH₂SH e H₂O₂.
export const LONE_PAIR_ROTATION = {
  'S-S': [1.9, 8.4, 2.1],
  'N-N': [2.9, 8.4, 0.2],
  'N-O': [2.1, 2.3, 1],
  'N-S': [2.9, 7.6, -0.5],
  'O-O': [6.1, 3.7, 0.3]
};

// Ligação de hidrogênio dentro da molécula (hydrogen-bonds.js). `donors` e `acceptors`: força relativa de quem doa e de quem
// recebe; `shared`: quanto sobra dela num O com um par na conjugação; `minSteps` e `maxSteps`: a quantas ligações do H fica o
// receptor. Distâncias, em Å: `closest`, a que já dá o ganho inteiro; `margin`, a folga além do contato; `taken`, a de um H que já
// aponta para o átomo; `blocked`, a de dois H que se encostam. `weight`: o ganho na escala dos rotores, maior que o custo de
// deixar a conformação anti. O S fica de fora: no plano do anel, apontar o OH para ele não compensa (B3LYP/6-31G*).
export const HYDROGEN_BOND = {
  donors: { O: 1, N: 0.5 },
  acceptors: { O: 1, N: 1, F: 0.6, Cl: 0.5, Br: 0.5, I: 0.4 },
  shared: 0.5,
  minSteps: 4,
  maxSteps: 6,
  closest: 2,
  margin: 0.3,
  taken: 2.7,
  blocked: 2.2,
  weight: 0.8
};

// Centros quirais: volume assinado mínimo (fração do cubo da distância média aos
// ligantes), passo e limite do empurrão, e o assentamento final.
export const STEREO = {
  volumeFactor: 0.42,
  // Num centro com par livre, o tetraedro vai só até o centro, e o volume é bem menor.
  pyramidalFactor: 0.25,
  minimumVolume: 0.2,
  rate: 0.55,
  maxStep: 0.2,
  settle: { passes: 128, rate: 0.68, maxStep: 0.24, tolerance: 0.04 }
};

// Partidas tentadas até todos os centros quirais e duplas E/Z ficarem certos: menos nas
// moléculas grandes, em que cada uma demora mais.
export const CONFIGURATION_ATTEMPTS = { min: 4, max: 24, workPerAtom: 1500 };
// Uma ligação com desvio relativo acima deste está presa num arranjo ruim de partida (anéis com ponte virados do
// avesso), e o app tenta outras `attempts` partidas.
export const DISTORTED_BOND = { measure: 'distortion', tolerance: 0.12, attempts: 6, gain: 0.7 };
// O mesmo na relaxação, pela energia que sobrou no mínimo: a de um ciclo-hexano é 0,0001 em cadeira e 0,035 em barco.
export const STRAINED = { measure: 'strain', tolerance: 0.01, attempts: 8, gain: 0.9 };

// Coplanaridade dos ligantes de um centro sp².
export const LOCAL_PLANARITY = { rate: 0.55, maxStep: 0.16, minimumScale: 0.1 };

// Projeções por iteração: eixo de átomos lineares e plano de anéis aromáticos.
export const PROJECTION = { linear: 0.9, planarRing: 0.8 };

// Modo rápido (sem relaxação): número de iterações, entre min e max, inversamente
// proporcional ao número de átomos, e ruído decrescente na fração inicial.
export const FAST = {
  minIterations: 220,
  maxIterations: 650,
  workPerAtom: 55000,
  noise: 0.42,
  noiseFraction: 0.35
};

// Relaxação: a descida até o mínimo da energia, alternada com a escolha do melhor ângulo de cada rotor, até nenhum deles
// girar mais que `settledTurn` (radianos) ou por `maxRounds` voltas. O teto de tempo só impede que o app fique ocupado por muito
// tempo: o critério normal de parada não depende da velocidade da máquina.
export const RELAX = {
  maxDuration: 15_000,
  maxRounds: 12,
  settledTurn: 0.35,
  previewInterval: 180
};

// Peso, na energia da relaxação, do que não tem rigidez própria (a de uma ligação é 1): sobreposição de átomos afastados na
// topologia, coplanaridade, eixos retos, configuração dos centros quirais, ângulo dos rotores e torção das ligações duplas e das conjugadas. `ringBond`: comprimento típico,
// em Å, das ligações de um anel plano. `curvedPlanarity`: a coplanaridade onde três anéis não cabem num plano (`curved`, em
// ideal-geometry.js), ajustada à profundidade medida das cuias do coranuleno e do sumaneno.
export const ENERGY = {
  overlap: 0.5,
  planarity: 0.6,
  curvedPlanarity: 0.1,
  ringBond: 1.4,
  linear: 4,
  stereo: 0.3,
  rotor: 0.02,
  doubleBond: 0.1,
  conjugated: 0.02
};

// A descida (descent.js): passos lembrados, maior passo de uma coordenada (Å), primeiro passo em relação ao gradiente, queda
// exigida em relação à prevista pela inclinação e o maior componente do gradiente num mínimo.
export const DESCENT = {
  memory: 12,
  maxMove: 0.2,
  firstStep: 0.2,
  sufficient: 1e-4,
  maxShortenings: 25,
  tolerance: 1e-5,
  maxSteps: 4000
};

// Posição relativa das partes separadas (assembly.js). Energias em e²/Å: a de duas cargas unitárias a 1 Å é 1.
export const ASSEMBLY = {
  // Contato entre átomos de partes diferentes, em relação à soma dos raios de van der Waals.
  radiusFactor: { hydrogenBond: 0.7, metal: 0.75, contact: 0.9 },
  // Repulsão entre dois átomos encostados (`bareWall`: entre um metal e um átomo sem par isolado, como o C de um
  // carbonato), a atração fraca entre todos e a menor distância considerada no cálculo.
  wall: 0.003,
  bareWall: 0.01,
  cohesion: 0.001,
  minimumDistance: 0.6,
  // Força, por Å, que prende ao centro as partes de um conjunto com carga total.
  confinement: 0.01,
  // Partidas sorteadas em cada etapa, com a folga em volta das partes já postas, e quanto o resultado de uma delas tem de
  // ser melhor para trocar o que vem do desenho. O número de partidas cai quando há muitos pares de átomos.
  starts: 16,
  scatter: 2,
  preference: 1e-3,
  workLimit: 20000,
  descent: {
    firstStep: 0.5,
    maxMove: 0.3,
    scout: { iterations: 150, tolerance: 1e-4 },
    finish: { iterations: 1500, tolerance: 1e-7 }
  }
};

// Intervalo, em ms, entre devoluções do controle ao laço de eventos.
export const YIELD_INTERVAL = 12;

// Anéis grandes aromáticos (macrocycles.js): tamanhos, em átomos; ângulo típico, em graus, de cada tipo de canto (`cornersOf`)
// e o quanto ele resiste a mudar; a maior diferença, em graus, entre a soma deles e a de um polígono fechado; comprimento, em Å,
// de uma ligação com a ordem π do benzeno e quanto ela encurta por unidade de ordem a mais, ajustados à porfina calculada com B3LYP/6-31G*.
export const MACROCYCLE = {
  shortest: 15,
  longest: 22,
  corner: { around: 252, beside: 126, convex: 120, reflex: 240 },
  weight: { around: 100, beside: 10, convex: 1, reflex: 1 },
  closure: 60,
  length: { 'C-C': 1.388, 'C-N': 1.343 },
  shortening: { 'C-C': 0.33, 'C-N': 0.14 }
};
