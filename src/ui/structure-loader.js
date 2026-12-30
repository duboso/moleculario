// Põe no editor uma estrutura lida pela busca e redesenha a atual, com o layout 2D calculado no worker: a pedido, ou depois de
// uma edição que pede perspectiva.
import { MAX_LAYOUT_ATOMS } from '../modules/constants.js';
import { validateGraph } from '../modules/graph.js';
import { depthCauses, partOf } from './depth-causes.js';
import { holdToast, toast } from './dom.js';

// O desenho que passa deste tempo é anunciado.
const DRAWING_NOTICE_MS = 500,
  DRAWING_NOTICE = 'Desenhando a molécula…';

export function createStructureLoader({ model, editor2D, viewer3D, names, entry, calculations, changed }) {
  let task = 0;
  const loader = { busy: false };
  // Se o layout põe em perspectiva os sistemas de anéis que não cabem bem no plano.
  let perspective = true;
  // As causas de profundidade (depth-causes.js) depois da última mudança, e os átomos das que uma edição criou e que ainda
  // esperam o layout.
  let causes = new Map();
  const awaiting = new Set();

  /* Avisa no lugar do desenho ou, com o painel 2D oculto (no celular, com o 3D à mostra), embaixo na página. Devolve a
     função que tira o aviso. */
  const announceDrawing = () => editor2D.holdNotice(DRAWING_NOTICE) ?? holdToast(DRAWING_NOTICE);
  const timeoutMessage = () =>
    'o desenho passou do tempo máximo' +
    (perspective ? '; tente de novo com a opção "Perspectiva" desligada' : '');
  /* As posições dos átomos, ou null se outro pedido ou uma edição tornou este inútil. */
  async function layout(atoms, bonds) {
    const id = ++task,
      // O cálculo 3D da molécula atual, que o layout interrompe.
      wasBuilding = viewer3D.viewer.geometryStatus !== 'idle';
    let release = null;
    const notice = setTimeout(() => (release = announceDrawing()), DRAWING_NOTICE_MS);
    loader.busy = true;
    viewer3D.abandonGeometry();
    try {
      // Se a opção de perspectiva mudar durante o cálculo, ele recomeça.
      for (;;) {
        const chosen = perspective;
        try {
          const positions = await calculations.run(
            'layout',
            { atoms, bonds, perspective },
            { isLimited: true }
          );
          if (id !== task) return null;
          if (chosen === perspective) return positions;
        } catch (error) {
          if (id !== task) return null;
          if (error.cancelled && chosen !== perspective) continue;
          if (wasBuilding) viewer3D.schedule3D();
          throw error.timedOut ? new Error(timeoutMessage(), { cause: error }) : error;
        }
      }
    } finally {
      clearTimeout(notice);
      release?.();
      if (id === task) loader.busy = false;
    }
  }
  /* Abandona o layout em andamento, depois de uma edição. */
  function abandon() {
    task++;
    loader.busy = false;
  }
  /* Um grafo sem coordenadas (de um SMILES ou de um nome); `metadata`: { name, iupac, source }, o que a busca sabe dele. */
  async function load(graph, metadata = null) {
    const positions = await layout(graph.atoms, graph.bonds);
    if (!positions) return;
    const placed = {
      atoms: graph.atoms.map((atom, i) => ({ ...atom, ...positions[i] })),
      bonds: graph.bonds
    };
    validateGraph(placed);
    viewer3D.resetView();
    model.replace(placed);
    model.mol.flattened = !perspective;
    changed({ refreshInfo: false, doubleBonds: 'load' });
    names.setMetadata(metadata);
    entry.updateInfo2D();
    editor2D.showWhole();
    const notice = graph.parseWarning || graph.notices?.join(' ');
    if (notice) toast(notice);
  }
  /* Abre a molécula guardada na visita anterior, { mol, metadata }, com o desenho como estava. Uma que não se lê, como a de
     outra versão do app, é ignorada. */
  function reopen({ mol, metadata }) {
    try {
      model.open(mol);
    } catch {
      return;
    }
    changed({ refreshInfo: false, doubleBonds: 'accept' });
    names.setMetadata(metadata);
    entry.updateInfo2D();
    editor2D.showWhole();
  }
  /* As posições que o layout automático dá aos átomos `members` do editor, que não têm ligação com os outros; null se a
     molécula mudou enquanto isso. */
  async function arrange(members) {
    const idx = new Map(members.map((a, i) => [a.id, i]));
    const atoms = members.map(({ el, q, stereo }) => ({
        el,
        q,
        stereo: stereo && {
          parity: stereo.parity,
          refs: stereo.refs.map(ref => (ref === null ? null : idx.get(ref)))
        }
      })),
      bonds = model.mol.bonds
        .filter(b => idx.has(b.a))
        .map(b => {
          const t = { a: idx.get(b.a), b: idx.get(b.b), o: b.o };
          if (b.dir) {
            t.dir = b.dir;
            t.dirFrom = idx.get(b.dirFrom);
          }
          return t;
        });
    const revision = model.revision,
      positions = await layout(atoms, bonds);
    return revision === model.revision ? positions : null;
  }
  /* Põe os átomos `members` nas posições dadas. */
  function place(members, positions) {
    // Se a opção desligada pode ter deixado no plano o que ela poria em perspectiva.
    model.mol.flattened = !perspective;
    members.forEach((a, i) => {
      a.x = positions[i].x;
      a.y = positions[i].y;
      if (positions[i].z === undefined) delete a.z;
      else a.z = positions[i].z;
    });
    editor2D.wedges.clearManualStereoWedges(new Set(members.map(({ id }) => id)));
    changed({ reindexStructure: false, doubleBonds: 'accept' });
  }
  /* O layout não altera o desenho: ele fica como está, e o 3D, que o layout interrompeu, continua. */
  function keepDrawing() {
    model.mol.flattened = !perspective;
    viewer3D.schedule3D();
  }
  /* Redesenha a molécula atual com o layout automático; se `isWanted(positions)` for falso, deixa o desenho como está.
     `undoable`: se é um passo do histórico. */
  async function redraw(isWanted, { undoable = true } = {}) {
    const members = model.mol.atoms;
    if (!members.length) return;
    if (members.length > MAX_LAYOUT_ATOMS)
      return toast('A reorganização 2D está limitada a ' + MAX_LAYOUT_ATOMS + ' átomos.');
    const positions = await arrange(members);
    if (!positions) return;
    if (!isWanted(positions)) return keepDrawing();
    if (undoable) model.pushUndo();
    place(members, positions);
    editor2D.view.fitView();
    editor2D.draw2D();
  }
  const cleanUp = () => redraw(() => true);
  const isDeep = ({ z }) => z !== undefined;
  const middleOf = points => ({
    x: points.reduce((sum, { x }) => sum + x, 0) / points.length,
    y: points.reduce((sum, { y }) => sum + y, 0) / points.length
  });
  /* Põe em perspectiva a parte do desenho que os átomos `awaiting` pedem, se o layout lhe dá profundidade. Ela fica no lugar em
     que estava, e as outras partes não mudam. É um passo do histórico: desfazê-lo devolve o desenho feito à mão. */
  async function deepen() {
    const part = partOf(model, causes, awaiting),
      members = model.mol.atoms.filter(({ id }) => part.has(id)),
      revision = model.revision,
      positions = await arrange(members);
    if (!positions) return;
    // Um arrasto em andamento aponta para o desenho que está na tela.
    await editor2D.released();
    if (revision !== model.revision) return;
    awaiting.clear();
    if (!positions.some(isDeep)) return keepDrawing();
    const from = middleOf(positions),
      to = middleOf(members),
      wasWhole = editor2D.view.showsWhole();
    model.pushUndo();
    place(
      members,
      positions.map(p => ({ ...p, x: p.x + to.x - from.x, y: p.y + to.y - from.y }))
    );
    if (wasWhole && !editor2D.view.showsWhole()) editor2D.view.fitView();
    editor2D.draw2D();
  }
  /* Depois de cada mudança na molécula. `edited`: se foi uma edição, e não uma estrutura aberta, redesenhada ou do histórico. */
  function follow({ edited }) {
    const known = causes;
    causes = depthCauses(model);
    if (!edited || !perspective) return awaiting.clear();
    for (const id of awaiting) if (!model.amap.has(id)) awaiting.delete(id);
    for (const [key, atoms] of causes) if (!known.has(key)) atoms.forEach(id => awaiting.add(id));
    if (!awaiting.size) return;
    // Se o layout falhar, fica o desenho feito à mão.
    deepen().catch(error => {
      if (error.cancelled) return;
      awaiting.clear();
      console.error(error);
    });
  }
  /* Liga ou desliga a perspectiva. O desenho atual é refeito só se ela o altera, sem criar um passo no histórico. */
  async function setPerspective(enabled) {
    perspective = enabled;
    const { atoms } = model.mol;
    if (loader.busy) calculations.cancel('A opção de perspectiva mudou.', 'layout');
    if (loader.busy || atoms.length > MAX_LAYOUT_ATOMS) return;
    if (!enabled) {
      if (atoms.some(isDeep)) await redraw(() => true, { undoable: false });
      return;
    }
    if (causes.size) await redraw(positions => positions.some(isDeep), { undoable: false });
  }
  /* Depois de desfazer ou refazer: um desenho feito com a opção no outro estado segue o estado atual dela. */
  async function followPerspective() {
    const { atoms, flattened } = model.mol;
    if (!(perspective ? flattened : atoms.some(isDeep))) return;
    try {
      await setPerspective(perspective);
    } catch (error) {
      if (!error.cancelled) toast('Não foi possível redesenhar a molécula (' + error.message + ')');
    }
  }
  return Object.assign(loader, {
    load,
    reopen,
    cleanUp,
    follow,
    setPerspective,
    followPerspective,
    abandon
  });
}
