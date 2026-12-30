// Avisos do visualizador 3D para leitores de tela: um cálculo que demora e o fim dele.
import { $ } from '../dom.js';

// Um cálculo mais curto que isto só é anunciado se o fim dele tiver o que dizer.
const SLOW_MS = 1000;
const say = text => ($('#keyboardStatus3d').textContent = text);

/* `waiting`: o que dizer se o cálculo demora; `ready`: o que dizer no fim, se a demora foi anunciada. */
export function createWaitNotice(waiting, ready = '') {
  let timer = 0,
    isAnnounced = false;
  const stop = () => clearTimeout(timer);
  return Object.freeze({
    stop,
    start() {
      stop();
      if (isAnnounced) return;
      timer = setTimeout(() => {
        isAnnounced = true;
        say(waiting);
      }, SLOW_MS);
    },
    /* `message`, se houver, é dita mesmo que o cálculo tenha sido rápido. */
    finish(message = isAnnounced ? ready : '') {
      stop();
      isAnnounced = false;
      if (message) say(message);
    },
    /* O cálculo falhou, e o motivo foi dito num aviso passageiro. */
    fail() {
      stop();
      isAnnounced = false;
    }
  });
}
