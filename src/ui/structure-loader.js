// Põe no editor uma estrutura lida pela busca e redesenha a atual, com o layout 2D calculado no worker.
import { MAX_LAYOUT_ATOMS } from '../modules/constants.js';
import { validateGraph } from '../modules/graph.js';
import { toast } from './dom.js';

export function createStructureLoader({ model, editor2D, viewer3D, names, entry, calculations, changed }) {
  let task = 0;
  const loader = { busy: false };

  /* As posições dos átomos, ou null se outro pedido ou uma edição tornou este inútil. */
  async function layout(atoms, bonds) {
    const id = ++task;
    loader.busy = true;
    viewer3D.abandonGeometry();
    try {
      const positions = await calculations.run('layout', { atoms, bonds });
      return id === task ? positions : null;
    } finally {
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
      atoms: graph.atoms.map((atom, i) => ({ ...atom, x: positions[i].x, y: positions[i].y })),
      bonds: graph.bonds
    };
    validateGraph(placed);
    viewer3D.resetView();
    model.replace(placed);
    changed({ refreshInfo: false, doubleBonds: 'load' });
    names.setMetadata(metadata);
    entry.updateInfo2D();
    editor2D.showWhole();
    const notice = graph.parseWarning || graph.notices?.join(' ');
    if (notice) toast(notice);
  }
  /* Redesenha a molécula atual com o layout automático. */
  async function cleanUp() {
    if (!model.mol.atoms.length) return;
    if (model.mol.atoms.length > MAX_LAYOUT_ATOMS)
      return toast('A reorganização 2D está limitada a ' + MAX_LAYOUT_ATOMS + ' átomos.');
    const idx = new Map(model.mol.atoms.map((a, i) => [a.id, i]));
    const atoms = model.mol.atoms.map(({ el, q }) => ({ el, q })),
      bonds = model.mol.bonds.map(b => {
        const t = { a: idx.get(b.a), b: idx.get(b.b), o: b.o };
        if (b.dir) {
          t.dir = b.dir;
          t.dirFrom = idx.get(b.dirFrom);
        }
        return t;
      });
    const revision = model.revision,
      pos = await layout(atoms, bonds);
    if (!pos || revision !== model.revision) return;
    model.pushUndo();
    model.mol.atoms.forEach((a, i) => {
      a.x = pos[i].x;
      a.y = pos[i].y;
    });
    editor2D.wedges.clearManualStereoWedges();
    changed({ reindexStructure: false, doubleBonds: 'accept' });
    editor2D.view.fitView();
    editor2D.draw2D();
  }
  return Object.assign(loader, { load, cleanUp, abandon });
}
