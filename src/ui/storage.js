// O que o app guarda no navegador de uma visita para a outra: algumas opções, a última molécula aberta e a marca de que ele
// já foi aberto. Tudo fica no armazenamento local, no computador do usuário. Ele pode estar bloqueado ou cheio: aí o app funciona sem guardar nada.
const SETTINGS_KEY = 'moleculario:opcoes',
  MOLECULE_KEY = 'moleculario:molecula',
  VISITED_KEY = 'moleculario:visitado';

/* O valor guardado, ou null se não há um que se leia. */
function read(key) {
  try {
    return JSON.parse(localStorage.getItem(key));
  } catch {
    return null;
  }
}
/* Guarda um valor; null apaga o que havia. */
function write(key, value) {
  try {
    if (value === null) localStorage.removeItem(key);
    else localStorage.setItem(key, JSON.stringify(value));
  } catch {
    // Sem armazenamento, o valor vale só até a página ser fechada.
  }
}

/* As opções que ficam guardadas e as que só são comuns aos dois painéis, com o valor de quem nunca as mudou. */
const KEPT = {
    lonePairs: true,
    autoCharges: true,
    style3D: 'bs',
    background3D: 'dark',
    darkMode: false,
    colorBlindMap: false
  },
  SHARED = { resonance: false };
/* `watch(name, onChange)`: chama `onChange(value)` a cada mudança da opção, em qualquer painel. */
export function createSettings() {
  const saved = read(SETTINGS_KEY),
    values = { ...KEPT, ...SHARED },
    watchers = {};
  for (const name of Object.keys(KEPT))
    if (typeof saved?.[name] === typeof KEPT[name]) values[name] = saved[name];
  return Object.freeze({
    get: name => values[name],
    set(name, value) {
      values[name] = value;
      if (Object.hasOwn(KEPT, name))
        write(SETTINGS_KEY, Object.fromEntries(Object.keys(KEPT).map(kept => [kept, values[kept]])));
      watchers[name]?.forEach(onChange => onChange(value));
    },
    watch: (name, onChange) => (watchers[name] ??= []).push(onChange)
  });
}

/* Se o app nunca foi aberto neste navegador; a partir daí, deixa de ser verdade. Sem armazenamento, em que toda visita
   pareceria a primeira, é sempre falso. */
export function isFirstVisit() {
  if (read(VISITED_KEY)) return false;
  write(VISITED_KEY, true);
  return read(VISITED_KEY) === true;
}

/* Tira do armazenamento a molécula da visita anterior, { mol, metadata }, ou null. Ela volta para lá em keepMolecule, depois
   de aberta: uma que fizesse o app falhar não o impediria de abrir na próxima vez. */
export function takeMolecule() {
  const saved = read(MOLECULE_KEY);
  write(MOLECULE_KEY, null);
  return saved;
}
/* Guarda a molécula do editor agora e quando a página é fechada ou deixa de aparecer: no celular, uma página fora da tela
   pode ser encerrada sem outro aviso. Com o editor vazio, nada fica guardado. */
export function keepMolecule({ model, names }) {
  const save = () =>
    write(
      MOLECULE_KEY,
      model.mol.atoms.length
        ? { mol: model.serialized(), metadata: names.metadataOf(model.signature()) }
        : null
    );
  save();
  window.addEventListener('pagehide', save);
  document.addEventListener('visibilitychange', () => {
    if (document.visibilityState === 'hidden') save();
  });
}
