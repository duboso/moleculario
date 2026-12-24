// Quantas amostras por pixel a placa de vídeo calcula: 4 numa tela comum e menos numa de alta densidade. Se ela não termina os
// quadros a tempo, a resolução baixa; se nem a menor resolve, o desenho volta para o processador.

/* Amostras por pixel em cada direção. A última já é a resolução do desenho pelo processador. */
const SCALES = [2, 1.5, 1, 0.75],
  // A metade de uma tela 4K, com 1,5 amostra em cada direção; daí em diante, a memória e o tempo não compensam o ganho.
  MAX_SAMPLES = 1e7,
  // Em ms: o tempo de um quadro a 60 por segundo, com folga; e a partir de quanto dois desenhos não são da mesma animação.
  FRAME = 15,
  PAUSE = 60,
  // Quantos quadros atrasados, descontados os pontuais, fazem baixar a resolução; e quantos bastam se já somam HOPELESS ms.
  // Um só nunca basta: o primeiro quadro e a volta de uma aba escondida demoram em qualquer placa.
  PATIENCE = 8,
  FEW = 3,
  HOPELESS = 500,
  // Quantos quadros o navegador deixa na fila da placa: o atraso de um inclui os que estão à frente dele.
  QUEUE = 3;

/* `steady`: não baixa a resolução, por mais lenta que a placa seja; `now`: o relógio, em ms. */
export function createPace(gl, { steady = false, now = () => performance.now() } = {}) {
  const largest = Math.min(gl.getParameter(gl.MAX_TEXTURE_SIZE), gl.getParameter(gl.MAX_RENDERBUFFER_SIZE));
  let level = 0,
    shown = 0,
    delays = [],
    // O quadro acompanhado e até quando, contado do desenho, ele foi visto inacabado; 0, se não atrasou.
    fence = null,
    drawnAt = 0,
    delay = 0;
  /* O primeiro nível, a partir de `from`, em que a imagem cabe na placa. */
  function fitting(from, width, height) {
    let fit = from;
    while (
      fit < SCALES.length - 1 &&
      (width * height * SCALES[fit] ** 2 > MAX_SAMPLES || Math.max(width, height) * SCALES[fit] > largest)
    )
      fit++;
    return fit;
  }
  /* As amostras por pixel de uma imagem exportada, que não tem pressa. */
  const exportScale = (width, height) => SCALES[fitting(0, width, height)];
  /* As da tela, ou undefined se nem o mínimo a placa consegue. */
  function scaleFor(width, height, dpr) {
    shown = fitting(Math.max(level, dpr < 1.25 ? 0 : dpr < 2.5 ? 1 : 2), width, height);
    return SCALES[shown];
  }
  /* Baixa um nível, ou mais, se o seguinte também não teria como caber num quadro: o tempo da placa acompanha o número de
     amostras. */
  function lower() {
    const typical = delays.sort((a, b) => a - b)[delays.length >> 1],
      affordable = (SCALES[shown] ** 2 * FRAME * QUEUE) / typical;
    level = shown + 1;
    while (level < SCALES.length && SCALES[level] ** 2 > affordable) level++;
    delays = [];
  }
  function addDelay() {
    delays.push(delay);
    const enough = delays.reduce((a, b) => a + b) < HOPELESS ? PATIENCE : FEW;
    if (!steady && delays.length >= enough) lower();
  }
  /* Antes de um quadro: a placa já terminou o que se acompanhava? */
  function begin() {
    if (!fence) return;
    const elapsed = now() - drawnAt;
    if (gl.getSyncParameter(fence, gl.SYNC_STATUS) !== gl.SIGNALED) {
      if (elapsed > FRAME) delay = elapsed;
      return;
    }
    if (delay) addDelay();
    // Um desenho isolado, que teve tempo de sobra, não diz se uma animação caberia.
    else if (elapsed < PAUSE) delays.pop();
    gl.deleteSync(fence);
    fence = null;
    delay = 0;
  }
  /* Depois dos comandos de um quadro: passa a acompanhá-lo, se não acompanha outro. O flush leva o pedido à placa; sem ele,
     a resposta só viria com o quadro seguinte. */
  function watch() {
    if (!fence) {
      fence = gl.fenceSync(gl.SYNC_GPU_COMMANDS_COMPLETE, 0);
      drawnAt = now();
    }
    gl.flush();
  }
  /* No fim de um quadro, que ocupou o processador por `spent` ms: alguns navegadores esperam a placa para copiar a imagem. */
  function end(spent) {
    if (spent > FRAME) delay = Math.max(delay, spent);
  }
  return Object.freeze({ scaleFor, exportScale, begin, watch, end });
}
