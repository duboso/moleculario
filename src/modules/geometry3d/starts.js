// A escolha entre várias partidas da otimização 3D, no modo rápido e na relaxação.
//
// Em sistemas de anéis fundidos, a otimização pode parar com um centro quiral invertido, e relaxar não o corrige. O
// resultado é então refeito a partir de outra profundidade sorteada, até o limite de CONFIGURATION_ATTEMPTS. O mesmo vale,
// em poucas tentativas, para um arranjo ruim: no modo rápido, uma ligação muito deformada; na relaxação, uma energia que
// não chega perto de zero, como a de um ciclo-hexano que ficou em barco.
import { CONFIGURATION_ATTEMPTS, STRAINED } from './parameters.js';

/* As partidas são julgadas na ordem dos seus números. Uma partida é { result, errors, [measure] }: o modelo, as
   configurações erradas e o quanto o arranjo é ruim, tolerado até `tolerance`. Trocar um arranjo só ruim exige um ganho
   claro, para não mudar a conformação à toa. */
export function createChoice({ measure, tolerance, attempts, gain }) {
  const { min, max, workPerAtom } = CONFIGURATION_ATTEMPTS;
  let best = null;
  return Object.freeze({
    get best() {
      return best;
    },
    add(start) {
      if (
        !best ||
        start.errors < best.errors ||
        (start.errors === best.errors && start[measure] < gain * best[measure])
      )
        best = start;
    },
    /* O número da última partida necessária, pelo que já foi julgado: 0 se a primeira basta. */
    get last() {
      if (best.errors)
        return Math.max(min, Math.min(max, Math.round(workPerAtom / best.result.atoms.length))) - 1;
      return best[measure] > tolerance ? attempts : 0;
    },
    needs(index) {
      return index <= this.last;
    }
  });
}

/* O modelo escolhido; `wrongConfiguration` diz que nenhuma partida serviu para a configuração, e quem o recebe não deve
   mostrá-lo. */
export const chosenModel = ({ result, errors }) =>
  errors ? { ...result, wrongConfiguration: true } : result;

/* O modelo relaxado. `lanes`: uma ou mais funções que calculam a partida de um número (`relaxationStart`), cada uma com uma
   partida por vez; a primeira faz sozinha a partida 0, e as extras, se ela não basta, são divididas entre todas. O modelo é
   o mesmo com qualquer número delas. `hasTime()`: se ainda dá tempo de começar outra; `onBest(modelo)`: chamada quando uma
   partida extra passa a ser a melhor; `onAttempt(número, última)`: chamada quando a escolha passa a depender da partida extra
   desse número. A promessa resolve assim que a escolha está feita, mesmo com partidas em andamento. */
export async function relaxedModel(lanes, { hasTime = () => true, onBest = null, onAttempt = null } = {}) {
  const choice = createChoice(STRAINED),
    finished = new Map();
  let next = 1,
    judged = 1,
    announced = 0;
  choice.add(await lanes[0](0));
  /* Julga as partidas prontas que não esperam uma de número menor; diz se a escolha está feita. */
  function judge() {
    for (; choice.needs(judged) && finished.has(judged); judged++) {
      const before = choice.best;
      choice.add(finished.get(judged));
      if (choice.best !== before) onBest?.(choice.best.result);
    }
    if (!choice.needs(judged)) return true;
    if (announced !== judged) onAttempt?.((announced = judged), choice.last);
    return false;
  }
  if (judge()) return chosenModel(choice.best);
  await new Promise((resolve, reject) => {
    const work = async lane => {
      while (choice.needs(next) && hasTime()) {
        const index = next++;
        finished.set(index, await lane(index));
        if (judge()) resolve();
      }
    };
    Promise.all(lanes.map(work)).then(resolve, reject);
  });
  return chosenModel(choice.best);
}
