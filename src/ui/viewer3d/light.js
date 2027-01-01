// A luz do visualizador 3D, a mesma para o desenho pelo processador e pela placa de vídeo.

/* Direção da luz, na vista: quase de frente, um pouco de cima e da esquerda. */
const TOWARD_LIGHT = [-0.22, 0.32, 0.92];
export const LIGHT = TOWARD_LIGHT.map(x => x / Math.hypot(...TOWARD_LIGHT));
/* Quanto da superfície do potencial se vê na sombra, quanto a luz soma e quanto ela passa da linha da sombra (`wrap`, como em
   SOLID_LIGHT). A sombra é fraca para as cores ficarem próximas das da legenda. */
export const SHADE = { ambient: 0.5, diffuse: 0.5, wrap: 0.35 };
/* As gotas dos pares livres: a opacidade cresce em `rim` no contorno, e a cor escurece até
   `shade` onde a luz não bate. */
export const ELECTRON_CLOUD = { color: [170, 184, 200], opacity: 0.22, rim: 0.4, shade: 0.72 };
/* A nuvem dos elétrons: as cores da parte σ e da π, e de quanto a quanto da densidade a π leva de uma à outra (`piFrom`, `piTo`) e
   os pares livres levam ao cinza das gotas (`loneFrom`, `loneTo`). A
   opacidade é escolhida no painel; `rim` e `shade`, como nas gotas. */
export const BONDING_CLOUD = {
  sigma: [107, 158, 242],
  pi: [255, 0, 191],
  piFrom: 0.06,
  piTo: 0.38,
  loneFrom: 0.4,
  loneTo: 0.6,
  rim: 0.35,
  shade: 0.62
};
/* A luz dos sólidos. `below` e `above`: a luz ambiente numa face voltada para baixo e para cima; `diffuse`: a luz direta, que
   passa da linha da sombra em `wrap` (Green, 2004; referência completa nos créditos); `sharp` e `broad`: o brilho estreito e o
   largo. `haze`: quanto da cor do fundo entra num ponto atrás do centro, à distância do raio da vista. */
export const SOLID_LIGHT = {
  below: 0.25,
  above: 0.42,
  diffuse: 0.66,
  wrap: 0.35,
  sharp: 0.9,
  broad: 0.22,
  haze: 0.45
};
