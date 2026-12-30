// A frase de um painel vazio, na letra do nome da molécula.
const FONT = 'italic 400 19px "Source Serif 4", Georgia, serif',
  // Espaço livre, em px, de cada lado da frase; num painel estreito, a letra diminui para caber.
  MARGIN = 16;

/* O canvas não espera a fonte: sem ela, a frase sairia em outra letra. */
export const hintFontReady = () => document.fonts.load(FONT);

/* Escreve a frase no centro de um painel de width × height px. `halo`: a cor do contorno, para ler sobre a grade. */
export function drawEmptyHint(ctx, text, { width, height, color, halo = null }) {
  ctx.save();
  ctx.font = FONT;
  ctx.textAlign = 'center';
  ctx.textBaseline = 'middle';
  const fit = Math.min(1, Math.max(1, width - 2 * MARGIN) / ctx.measureText(text).width);
  ctx.translate(width / 2, height / 2);
  ctx.scale(fit, fit);
  if (halo) {
    ctx.strokeStyle = halo;
    ctx.lineWidth = 3;
    ctx.lineJoin = 'round';
    ctx.strokeText(text, 0, 0);
  }
  ctx.fillStyle = color;
  ctx.fillText(text, 0, 0);
  ctx.restore();
}
