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

// Elétrons de valência, para reconhecer pares isolados em centros com ligações
// múltiplas acumuladas.
export const VALENCE_ELECTRONS = { B: 3, C: 4, N: 5, O: 6, Si: 4, P: 5, S: 6, Se: 6 };

// Comprimento de ligação: soma dos raios covalentes, encurtada em anéis aromáticos e
// em ligações múltiplas.
export const BOND_SHORTENING = { aromatic: 0.94, double: 0.88, triple: 0.79 };

// Ângulos de ligação ideais.
export const BOND_ANGLES = {
  tetrahedral: 109.5,
  trigonal: 120,
  // Anéis pequenos impõem o ângulo; no de cinco, depende de o centro ser plano.
  smallRing: { 3: 60, 4: 90, 5: { planar: 108, other: 105 } },
  // Centros sp³ com pares isolados fecham o ângulo; com `full` ligantes (sem pares
  // isolados) voltam ao tetraédrico.
  lonePair: {
    N: { full: 4, angle: 107 },
    O: { full: 3, angle: 104.5 },
    S: { full: 4, angle: 98 },
    P: { full: 4, angle: 100 }
  }
};

// Rigidez de cada tipo de vínculo de distância.
export const STIFFNESS = {
  bond: 1,
  angle: 0.9,
  planarRing: 1,
  // Distância entre os substituintes de uma ligação dupla com estereoquímica E/Z.
  stereoDouble: 1.2,
  cumulene: 0.9,
  // Lado (cis/trans) dos substituintes de uma ligação simples entre centros sp²,
  // como no desenho 2D.
  conjugated: 0.8
};

// Centros com `ligands` ou mais ligantes (PCl₅, SF₆): ângulo mínimo entre dois ligantes
// e, com exatamente cinco, um empurrão fraco (`spread`) que afasta todos os pares, como a
// repulsão dos pares de elétrons, e separa a bipirâmide trigonal da pirâmide quadrada.
export const HYPERVALENT = { ligands: 5, minimumAngle: 90, stiffness: 0.9, spread: 0.05 };

// Conformação alternada nas ligações dos anéis saturados alternados: diedro mínimo
// entre substituintes das duas pontas.
export const STAGGERING = { gauche: 60, stiffness: 0.5 };

// Repulsão entre átomos a três ou mais ligações: abaixo da fração `radiusFactor` da
// soma dos raios de van der Waals.
export const REPULSION = { radiusFactor: 0.75, strength: 0.25 };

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
  // Conjugação entre dois anéis aromáticos ligados (planos próximos).
  conjugation: 0.4,
  // Custo mínimo de girar, para desempatar a favor da conformação atual.
  rest: 0.002
};

// Centros quirais: volume assinado mínimo (fração do cubo da distância média aos
// ligantes), passo e limite do empurrão, e o assentamento final.
export const STEREO = {
  volumeFactor: 0.42,
  minimumVolume: 0.2,
  rate: 0.55,
  maxStep: 0.2,
  settle: { passes: 128, rate: 0.68, maxStep: 0.24, tolerance: 0.04 }
};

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

// Relaxação. O teto de tempo só impede que o app fique ocupado por muito tempo; o
// critério normal de parada é a convergência, medida em iterações (o resultado não
// depende da velocidade da máquina): a energia é conferida a cada `checkInterval`
// iterações, e a relaxação termina depois de `patience` iterações sem uma queda
// relativa de pelo menos `meaningfulDrop`.
export const RELAX = {
  maxDuration: 10_000,
  checkInterval: 64,
  patience: 640,
  meaningfulDrop: 1e-5,
  previewInterval: 180,
  // Pesos dos resíduos na energia de convergência (a de uma ligação é 1).
  energy: { overlap: 0.25, planarity: 0.15, stereo: 0.05 }
};

// Intervalo, em ms, entre devoluções do controle ao laço de eventos.
export const YIELD_INTERVAL = 12;
