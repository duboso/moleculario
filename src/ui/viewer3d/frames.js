// Quando o visualizador 3D se redesenha: sob pedido (draw3) e, durante a rotação automática e as vibrações, a cada quadro.
// A placa de vídeo acompanha a tela, qualquer que seja a frequência dela; o desenho pelo processador fica em até 60 quadros por
// segundo, somadas as animações e os pedidos.
import { mul, orth, rot3 } from '../../modules/math3d.js';

const MAX_3D_FPS = 60,
  MIN_3D_FRAME_MS = 1000 / MAX_3D_FPS;

/* `updateVibrationFrame(now)`: põe em V os átomos no instante dado; diz se há o que desenhar. `onDraw()`: a tela foi
   desenhada. */
export function createFrames(viewer, updateVibrationFrame, onDraw = () => {}) {
  const { V, renderer } = viewer,
    { draw3Now } = renderer;
  let draw3Queued = 0,
    last3DScreenFrame = 0,
    raf = 0,
    lastAutoFrame = 0;
  function draw3(highQualityExport = false, target = viewer.target) {
    if (target === viewer.target) {
      queueDraw3();
      return;
    }
    draw3Now(highQualityExport, target);
  }
  /* Se já é hora de outro desenho. Com a placa, um por quadro da tela: a animação e um pedido no mesmo quadro mostrariam a
     mesma coisa. */
  function screen3DFrameReady(now) {
    return renderer.usesGpu
      ? now !== last3DScreenFrame
      : !last3DScreenFrame || now - last3DScreenFrame >= MIN_3D_FRAME_MS - 1.5;
  }
  function drawScreen(now) {
    last3DScreenFrame = now;
    draw3Now(false, viewer.target);
    onDraw();
  }
  function queueDraw3() {
    if (draw3Queued) return;
    const draw = now => {
      if (!screen3DFrameReady(now)) {
        draw3Queued = requestAnimationFrame(draw);
        return;
      }
      draw3Queued = 0;
      drawScreen(now);
    };
    draw3Queued = requestAnimationFrame(draw);
  }
  function loop(now = performance.now()) {
    raf = 0;
    const rotating = V.auto && !V.relaxing,
      vibrating = V.vibrating && !!viewer.vibrationState;
    if (!rotating && !vibrating) {
      lastAutoFrame = 0;
      return;
    }
    if (screen3DFrameReady(now)) {
      let shouldDraw = false;
      if (rotating) {
        const dt = lastAutoFrame ? Math.min(50, now - lastAutoFrame) : MIN_3D_FRAME_MS;
        V.R = orth(mul(rot3(0.00072 * dt, 0), V.R));
        lastAutoFrame = now;
        shouldDraw = true;
      }
      if (vibrating) shouldDraw = updateVibrationFrame(now) || shouldDraw;
      if (shouldDraw) {
        drawScreen(now);
      }
    }
    if ((V.auto && !V.relaxing) || (V.vibrating && viewer.vibrationState)) raf = requestAnimationFrame(loop);
  }
  /* Começa a animar o que estiver ligado (V.auto, V.vibrating), se já não estiver animando. */
  function startLoop() {
    if (raf) return;
    lastAutoFrame = 0;
    loop();
  }
  function stopLoop() {
    if (raf) cancelAnimationFrame(raf);
    raf = 0;
    lastAutoFrame = 0;
  }
  /* A rotação recomeça a contar o tempo do próximo quadro. */
  function restartClock() {
    lastAutoFrame = 0;
  }
  /* Para a animação e esquece o redesenho pedido. */
  function cancelAll() {
    stopLoop();
    if (draw3Queued) cancelAnimationFrame(draw3Queued);
    draw3Queued = 0;
  }
  return Object.freeze({ draw3, startLoop, stopLoop, restartClock, cancelAll });
}
