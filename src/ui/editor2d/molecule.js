// A molécula do editor 2D: átomos e ligações, os índices derivados deles, as edições e o histórico.
//   mol        { atoms, bonds, nid }: o que o histórico guarda; é trocado por inteiro ao desfazer
//   amap       átomo por id
//   adj        por id, a lista de { n: id do vizinho, b: ligação }
//   rings      menor ciclo por ligação, como listas de ids
//   bpair      ligação por par de átomos (pk)
//   revision   aumenta a cada mudança da geometria
// Quem muda `mol` por fora das funções daqui chama `reindex` depois.
import { MAX_BONDS, MAX_LAYOUT_ATOMS } from '../../modules/constants.js';
import {
  ChargeModel,
  hasUnusualHydrogens,
  implicitH,
  isCarbeneCenter,
  isRadical
} from '../../modules/chemistry.js';
import { EL } from '../../modules/elements.js';
import { findRings, moleculeGraphSignature, validateGraph } from '../../modules/graph.js';
import { separateNitrogenCharges } from '../../modules/spellings.js';
import { stereoWedges, wedgesWithHydrogens } from '../../modules/wedges.js';
import { toast } from '../dom.js';

/* Chave de um par de átomos, em qualquer ordem. */
export const pk = (a, b) => (a < b ? a + ',' + b : b + ',' + a);
const emptyMolecule = () => ({ atoms: [], bonds: [], nid: 1 });
// Elementos que não passam de quatro ligações, com qualquer carga.
const OCTET_ELEMENTS = new Set(['B', 'C', 'N', 'O', 'F']);

export function createMolecule() {
  const model = {
    mol: emptyMolecule(),
    amap: new Map(),
    adj: new Map(),
    rings: [],
    bpair: new Map(),
    autoFormalCharges: true,
    revision: 0,
    // Chamada com { canUndo, canRedo } a cada mudança do histórico.
    onHistory: () => {}
  };
  // Os ciclos só mudam com a conectividade, e não com coordenadas, cargas ou ordens de ligação.
  let ringTopologySignature = null;
  function reindex() {
    model.amap = new Map();
    model.adj = new Map();
    model.bpair = new Map();
    for (const a of model.mol.atoms) {
      model.amap.set(a.id, a);
      model.adj.set(a.id, []);
    }
    // Uma ligação sem um dos átomos não existe: deixá-la faria toda ação seguinte falhar.
    if (model.mol.bonds.some(b => !model.amap.has(b.a) || !model.amap.has(b.b)))
      model.mol.bonds = model.mol.bonds.filter(b => model.amap.has(b.a) && model.amap.has(b.b));
    if (model.autoFormalCharges) separateNitrogenCharges(model.mol);
    for (const b of model.mol.bonds) {
      model.adj.get(b.a).push({ n: b.b, b });
      model.adj.get(b.b).push({ n: b.a, b });
      model.bpair.set(pk(b.a, b.b), b);
    }
    for (const a of model.mol.atoms) {
      let bs = 0;
      for (const e of model.adj.get(a.id)) bs += e.b.o;
      a._bonds = bs;
      if (Number.isInteger(a.hx)) {
        // Hidrogênios dados na entrada ([CH3], [IH3]): a carga também é a dada, e nada se deduz.
        a._h = a.hx;
        a._valenceWarning = false;
      } else if (model.autoFormalCharges && !a.qManual) {
        if (a.qAuto) {
          a.q = 0;
          a.qAuto = false;
        }
        const neutralH = implicitH(a.el, 0, bs);
        const inferred = ChargeModel.inferFormalCharge(a.el, bs + neutralH);
        if (inferred === null) {
          a.q = 0;
          a.qAuto = false;
          a._valenceWarning = Boolean(EL[a.el].val);
        } else {
          a._valenceWarning = false;
          a.q = inferred;
          a.qAuto = inferred !== 0;
        }
        a._h = implicitH(a.el, a.q, bs);
      } else if (a.qManual) {
        a._h = implicitH(a.el, a.q, bs);
        a._valenceWarning = Boolean(EL[a.el].val) && !ChargeModel.supportsFormalState(a.el, a.q, bs + a._h);
      } else {
        // Sem cargas automáticas, só se avisa do que passa do octeto.
        a._valenceWarning = OCTET_ELEMENTS.has(a.el) && bs > 4;
        a._h = implicitH(a.el, a.q, bs);
      }
    }
    const topologySignature =
      model.mol.atoms.map(a => a.id).join(',') + '#' + model.mol.bonds.map(b => b.a + ',' + b.b).join('|');
    if (topologySignature !== ringTopologySignature) {
      const idx = new Map(model.mol.atoms.map((a, i) => [a.id, i]));
      model.rings = findRings(
        model.mol.atoms.length,
        model.mol.bonds.map(b => [idx.get(b.a), idx.get(b.b)])
      )
        .map(r => r.map(i => model.mol.atoms[i].id))
        .sort((p, q) => p.length - q.length);
      ringTopologySignature = topologySignature;
    }
    updateRingCenters();
  }
  function updateRingCenters() {
    for (const b of model.mol.bonds) b._c = null;
    for (const r of model.rings) {
      let cx = 0,
        cy = 0;
      for (const id of r) {
        const a = model.amap.get(id);
        cx += a.x;
        cy += a.y;
      }
      cx /= r.length;
      cy /= r.length;
      for (let k = 0; k < r.length; k++) {
        const b = model.bpair.get(pk(r[k], r[(k + 1) % r.length]));
        if (b && !b._c) b._c = [cx, cy];
      }
    }
  }
  function canAddAtoms(count = 1) {
    if (model.mol.atoms.length + count <= MAX_LAYOUT_ATOMS) return true;
    toast('A estrutura está limitada a ' + MAX_LAYOUT_ATOMS + ' átomos no editor 2D.');
    return false;
  }
  function canAddBonds(count = 1) {
    if (model.mol.bonds.length + count <= MAX_BONDS) return true;
    toast('A estrutura está limitada a ' + MAX_BONDS + ' ligações.');
    return false;
  }
  function addAtom(el, x, y) {
    if (!canAddAtoms()) return null;
    const a = { id: model.mol.nid++, el, x, y, q: 0, qManual: false, qAuto: false };
    model.mol.atoms.push(a);
    model.amap.set(a.id, a);
    if (!model.adj.has(a.id)) model.adj.set(a.id, []);
    return a;
  }
  function clearDrawBondStyle(bond) {
    if (!bond) return;
    const center = model.amap.get(bond.stereoFrom);
    if (center) center.stereo = null;
    delete bond.stereoStyle;
    delete bond.stereoFrom;
  }
  function clearStereoForAtom(id) {
    const atom = model.amap.get(id);
    if (atom) atom.stereo = null;
  }
  function clearExplicitHydrogen(atom) {
    if (atom && Number.isInteger(atom.hx)) delete atom.hx;
  }
  function addBond(a, b, o) {
    if (a === b) return;
    const ex = model.mol.bonds.find(t => (t.a === a.id && t.b === b.id) || (t.a === b.id && t.b === a.id));
    if (ex) {
      if (ex.o !== o) {
        clearStereoForAtom(a.id);
        clearStereoForAtom(b.id);
        clearExplicitHydrogen(a);
        clearExplicitHydrogen(b);
      }
      if (ex.o !== o && o !== 1) {
        delete ex.dir;
        delete ex.dirFrom;
        clearDrawBondStyle(ex);
      }
      ex.o = o;
      return ex;
    }
    if (model.mol.bonds.length >= MAX_BONDS) {
      canAddBonds();
      return null;
    }
    clearStereoForAtom(a.id);
    clearStereoForAtom(b.id);
    clearExplicitHydrogen(a);
    clearExplicitHydrogen(b);
    const t = { id: model.mol.nid++, a: a.id, b: b.id, o };
    model.mol.bonds.push(t);
    return t;
  }
  function removeAtom(id) {
    for (const b of model.mol.bonds)
      if (b.a === id || b.b === id) clearExplicitHydrogen(model.amap.get(b.a === id ? b.b : b.a));
    model.mol.bonds = model.mol.bonds.filter(b => b.a !== id && b.b !== id);
    for (const a of model.mol.atoms)
      if (a.stereo && (a.id === id || a.stereo.refs.includes(id))) a.stereo = null;
    for (const b of model.mol.bonds) if (b.stereoFrom === id) clearDrawBondStyle(b);
    model.mol.atoms = model.mol.atoms.filter(a => a.id !== id);
  }
  function removeBond(b) {
    clearStereoForAtom(b.a);
    clearStereoForAtom(b.b);
    clearDrawBondStyle(b);
    clearExplicitHydrogen(model.amap.get(b.a));
    clearExplicitHydrogen(model.amap.get(b.b));
    model.mol.bonds = model.mol.bonds.filter(t => t !== b);
  }
  /* Um clique numa ligação lhe dá a ordem escolhida ou, se já a tem, passa à seguinte. */
  function cycleBond(b, order) {
    const old = b.o;
    b.o = b.o === order ? (b.o % 3) + 1 : order;
    if (b.o !== old) {
      clearExplicitHydrogen(model.amap.get(b.a));
      clearExplicitHydrogen(model.amap.get(b.b));
      clearStereoForAtom(b.a);
      clearStereoForAtom(b.b);
    }
    if (b.o !== 1) {
      clearDrawBondStyle(b);
      delete b.dir;
      delete b.dirFrom;
    }
  }
  function flippableRingBonds(b) {
    const r = model.rings.find(r => r.length === 6 && r.includes(b.a) && r.includes(b.b));
    if (!r) return null;
    const bs = r.map((id, k) => model.bpair.get(pk(id, r[(k + 1) % 6])));
    if (bs.some(x => !x) || !bs.every((x, k) => (x.o === 1 || x.o === 2) && x.o !== bs[(k + 1) % 6].o))
      return null;
    if (!r.every(id => model.adj.get(id).filter(e => e.b.o === 2).length === 1)) return null;
    return bs;
  }
  function flipRing(b) {
    const bs = flippableRingBonds(b);
    if (!bs) return false;
    bs.forEach(x => {
      clearStereoForAtom(x.a);
      clearStereoForAtom(x.b);
      clearExplicitHydrogen(model.amap.get(x.a));
      clearExplicitHydrogen(model.amap.get(x.b));
      x.o = 3 - x.o;
      if (x.o !== 1) {
        clearDrawBondStyle(x);
        delete x.dir;
        delete x.dirFrom;
      }
    });
    return true;
  }
  // Elétron desemparelhado, sempre à mostra: sem ele, o radical pareceria outra molécula. Os dois de um carbeno também.
  const hasUnpairedElectron = a =>
    hasUnusualHydrogens(a, a._bonds) && isRadical(a.el, a.q, a._bonds + (a._h || 0));
  const hasCarbeneElectrons = a => isCarbeneCenter(a, a._bonds);
  /* Identidade química, para o nome e os metadados: sem as coordenadas nem o desenho das cunhas. */
  const signature = () => moleculeGraphSignature(model.mol);
  const inRing = bond => Boolean(bond._c);
  const wedges = () => stereoWedges(model.mol, model.amap, model.adj, inRing);
  /* As cunhas do desenho com os hidrogênios à mostra, nas direções dadas: { bonds, hydrogens }. */
  const wedgesShowingHydrogens = directions =>
    wedgesWithHydrogens(model.mol, wedges(), model.amap, model.adj, inRing, directions);

  /* ================= Histórico ================= */
  const ser = () => JSON.stringify(model.mol, (k, v) => (k[0] === '_' ? undefined : v));
  const undoS = [],
    redoS = [];
  // As duas pilhas antes do último passo guardado.
  let beforeStep = null;
  const reportHistory = () => model.onHistory({ canUndo: undoS.length > 0, canRedo: redoS.length > 0 });
  function pushUndo() {
    beforeStep = { undo: undoS.slice(), redo: redoS.slice() };
    undoS.push(ser());
    if (undoS.length > 100) undoS.shift();
    redoS.length = 0;
    reportHistory();
  }
  const restoreStacks = ({ undo, redo }) => {
    undoS.splice(0, undoS.length, ...undo);
    redoS.splice(0, redoS.length, ...redo);
    reportHistory();
  };
  /* Descarta o último passo guardado se a molécula continua igual, e devolve o que havia para refazer. Verdadeiro se
     descartou. */
  function dropUnchangedStep() {
    if (!beforeStep || undoS.at(-1) !== ser()) return false;
    restoreStacks(beforeStep);
    beforeStep = null;
    return true;
  }
  /* Passa um passo de uma pilha para a outra; falso se não havia nenhum. */
  function travel(from, to) {
    if (!from.length) return false;
    beforeStep = null;
    to.push(ser());
    model.mol = JSON.parse(from.pop());
    reportHistory();
    return true;
  }
  const undo = () => travel(undoS, redoS),
    redo = () => travel(redoS, undoS);
  /* O estado antes de um arrasto, com o histórico, para que cancelá-lo não deixe rastro. */
  const snapshot = () => ({ mol: ser(), undo: undoS.slice(), redo: redoS.slice() });
  function rollback(saved) {
    model.mol = JSON.parse(saved.mol);
    restoreStacks(saved);
    beforeStep = null;
    model.revision++;
    reindex();
  }
  /* Abre uma molécula guardada (`serialized`), como ponto de partida do histórico; rejeita uma que o editor não aceita. */
  function open(text) {
    const mol = JSON.parse(text),
      index = new Map(mol.atoms.map(({ id }, i) => [id, i])),
      at = id => (id === null ? null : (index.get(id) ?? -1)),
      ids = [...mol.atoms, ...mol.bonds].map(({ id }) => id);
    validateGraph({
      atoms: mol.atoms.map(atom => ({
        ...atom,
        stereo: atom.stereo && { ...atom.stereo, refs: atom.stereo.refs.map(at) }
      })),
      bonds: mol.bonds.map(bond => ({ ...bond, a: at(bond.a), b: at(bond.b), dirFrom: at(bond.dirFrom) }))
    });
    if (new Set(ids).size < ids.length || !ids.every(id => Number.isInteger(id) && id < mol.nid))
      throw new Error('Estrutura molecular inválida');
    model.mol = mol;
  }
  function clear() {
    pushUndo();
    model.mol = emptyMolecule();
  }
  /* Troca a molécula por um grafo com coordenadas, em que as ligações e a estereoquímica se referem aos índices. */
  function replace(g) {
    clear();
    const ids = g.atoms.map(a => {
      const q = a.q || 0;
      const t = {
        id: model.mol.nid++,
        el: a.el,
        x: a.x,
        y: a.y,
        q,
        qManual: !!a.qManual || (!a.qAuto && q !== 0),
        qAuto: !!a.qAuto,
        stereo: null
      };
      // Profundidade no desenho 2D (layout2d/cages.js).
      if (Number.isFinite(a.z)) t.z = a.z;
      if (Number.isInteger(a.hx)) t.hx = a.hx;
      if (a.isotope) t.isotope = a.isotope;
      model.mol.atoms.push(t);
      return t.id;
    });
    g.atoms.forEach((a, i) => {
      if (a.stereo)
        model.mol.atoms[i].stereo = {
          parity: a.stereo.parity,
          refs: a.stereo.refs.map(r => (r === null ? null : ids[r]))
        };
    });
    for (const b of g.bonds) {
      const t = { id: model.mol.nid++, a: ids[b.a], b: ids[b.b], o: b.o };
      if (b.dir) {
        t.dir = b.dir;
        t.dirFrom = ids[b.dirFrom];
      }
      if (b.stereoStyle && ['solid', 'hashed'].includes(b.stereoStyle) && Number.isInteger(b.stereoFrom)) {
        t.stereoStyle = b.stereoStyle;
        t.stereoFrom = ids[b.stereoFrom];
      }
      model.mol.bonds.push(t);
    }
  }

  return Object.assign(model, {
    reindex,
    updateRingCenters,
    canAddAtoms,
    canAddBonds,
    addAtom,
    addBond,
    removeAtom,
    removeBond,
    cycleBond,
    flippableRingBonds,
    flipRing,
    clearDrawBondStyle,
    clearStereoForAtom,
    clearExplicitHydrogen,
    hasUnpairedElectron,
    hasCarbeneElectrons,
    signature,
    wedges,
    wedgesShowingHydrogens,
    pushUndo,
    dropUnchangedStep,
    undo,
    redo,
    snapshot,
    rollback,
    serialized: ser,
    open,
    clear,
    replace
  });
}
