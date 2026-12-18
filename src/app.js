import {
  BL,
  PI,
  MAX_SEARCH_CHARS,
  MAX_LAYOUT_ATOMS,
  MAX_BONDS,
  MAX_MEP_ATOMS,
  EL,
  norm
} from './modules/constants.js';
import { ChargeModel, implicitH, implicitHForManualCharge, lonePairCount } from './modules/chemistry.js';
import {
  moleculeSeed,
  findRings,
  moleculeGraphSignature as graphSignature,
  buildBondAngleTriplets,
  validateGraph
} from './modules/graph.js';
import { sub3, cross3, dot3, identity3 as I3, mul, rot3, orth } from './modules/math3d.js';
import { molecularFormula } from './modules/formula.js';
import { IUPAC_TO_NAME, LIB, LIB_ALIASES, NAME_TO_IUPAC } from './modules/library.js';
import { normalizeNonStereogenicTetrahedralMarks } from './modules/nomenclature/cip.js';
import { parseSMILES as parseSMILESCore } from './modules/smiles.js';
import { symmetryOf } from './modules/symmetry.js';
import { createWorkerClient } from './modules/worker-client.js';
import {
  calculationWorkerSource as CALCULATION_WORKER_SOURCE,
  potentialWorkerSource as POTENTIAL_WORKER_SOURCE,
  gifWorkerSource as GIF_WORKER_SOURCE,
  namingWorkerSource as NAMING_WORKER_SOURCE
} from 'virtual:worker-sources';
import { labelColor } from './ui/colors.js';
import { createViewer3DRenderer, MAX_3D_EXPORT_RASTER } from './ui/viewer3d-render.js';

(() => {
  'use strict';
  const $ = s => document.querySelector(s),
    $$ = s => [...document.querySelectorAll(s)];
  const vibrationModeButton = $('#btnVibrationMode'),
    vibrationModeOptions = $('#vibrationModeOptions'),
    currentVibrationMode = $('#currentVibrationMode');
  let vibrationMode = 'off';
  const VIBRATION_MODE_NAMES = { off: 'Desligado', individual: 'Modos individuais', all: 'Todos os modos' };
  function syncVibrationMenu() {
    currentVibrationMode.textContent = VIBRATION_MODE_NAMES[vibrationMode];
    $$('[data-vibration-mode]').forEach(button => {
      button.setAttribute('aria-pressed', String(button.dataset.vibrationMode === vibrationMode));
      button.disabled = vibrationModeButton.disabled;
    });
  }
  function setVibrationControlsDisabled(disabled) {
    vibrationModeButton.disabled = disabled;
    $$('[data-vibration-mode]').forEach(button => (button.disabled = disabled));
    if (disabled) {
      vibrationModeOptions.hidden = true;
      vibrationModeButton.setAttribute('aria-expanded', 'false');
    }
  }
  function setVibrationMode(mode) {
    if (!Object.prototype.hasOwnProperty.call(VIBRATION_MODE_NAMES, mode)) return;
    vibrationMode = mode;
    syncVibrationMenu();
    vibrationModeOptions.hidden = true;
    vibrationModeButton.setAttribute('aria-expanded', 'false');
  }
  const GIF_FPS = 20,
    GIF_TURNS = 1,
    GIF_TURN_SECONDS = 8.75;
  const GIF_FRAME_COUNT = Math.round(GIF_FPS * GIF_TURNS * GIF_TURN_SECONDS),
    GIF_DURATION_SECONDS = GIF_FRAME_COUNT / GIF_FPS;
  const escapeMarkup = s =>
    String(s).replace(
      /[&<>"']/g,
      c => ({ '&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;', "'": '&#39;' })[c]
    );
  function createInlineWorker(source) {
    const url = URL.createObjectURL(new Blob([source], { type: 'text/javascript' }));
    try {
      return { worker: new Worker(url), url };
    } catch (error) {
      URL.revokeObjectURL(url);
      throw error;
    }
  }
  let tt;
  const toastEl = $('#toast');
  function placeToast() {
    const target = document.querySelector('dialog[open]') || document.body;
    if (toastEl.parentElement !== target) target.append(toastEl);
  }
  function restoreToast() {
    if (toastEl.parentElement?.tagName === 'DIALOG' && !toastEl.parentElement.open) placeToast();
  }
  $$('dialog').forEach(d => d.addEventListener('close', restoreToast));
  function toast(m) {
    placeToast();
    toastEl.textContent = m;
    toastEl.style.opacity = 1;
    clearTimeout(tt);
    tt = setTimeout(() => (toastEl.style.opacity = 0), 3800);
  }

  /* ================= Anéis (menor ciclo por ligação) ================= */
  /* ================= Modelo da molécula (editor 2D) ================= */
  let mol = { atoms: [], bonds: [], nid: 1 },
    moleculeMetadata = null,
    iupacNameCache = null;
  /* Worker de nomenclatura (ver "Nome IUPAC"). */
  const namingClient = createWorkerClient(NAMING_WORKER_SOURCE, 'Falha na nomenclatura.');
  let iupacNameJob = null,
    iupacNoticeSignature = null,
    iupacNoticeTimer = 0;
  /* Keep cycle detection keyed to connectivity, not coordinates, charges, or bond orders. */
  let amap = new Map(),
    adj = new Map(),
    rings = [],
    bpair = new Map(),
    ringTopologySignature = null;
  const pk = (a, b) => (a < b ? a + ',' + b : b + ',' + a);
  let autoFormalCharges = true;
  function reindex() {
    amap = new Map();
    adj = new Map();
    bpair = new Map();
    for (const a of mol.atoms) {
      amap.set(a.id, a);
      adj.set(a.id, []);
    }
    for (const b of mol.bonds) {
      adj.get(b.a).push({ n: b.b, b });
      adj.get(b.b).push({ n: b.a, b });
      bpair.set(pk(b.a, b.b), b);
    }
    for (const a of mol.atoms) {
      let bs = 0;
      for (const e of adj.get(a.id)) bs += e.b.o;
      if (autoFormalCharges && !a.qManual) {
        if (a.qAuto) {
          a.q = 0;
          a.qAuto = false;
        }
        const neutralH = Number.isInteger(a.hExplicit) ? a.hExplicit : implicitH(a.el, 0, bs);
        const inferred = ChargeModel.inferFormalCharge(a.el, bs + neutralH);
        if (inferred === null) {
          a.q = 0;
          a.qAuto = false;
          a._valenceWarning = !(EL[a.el] && EL[a.el].metal);
        } else {
          a._valenceWarning = false;
          a.q = inferred;
          a.qAuto = inferred !== 0;
        }
        a._h = Number.isInteger(a.hExplicit) ? a.hExplicit : implicitH(a.el, a.q, bs);
      } else if (a.qManual) {
        a._h = Number.isInteger(a.hExplicit) ? a.hExplicit : implicitHForManualCharge(a.el, a.q, bs);
        a._valenceWarning =
          !(EL[a.el] && EL[a.el].metal) && !ChargeModel.supportsFormalState(a.el, a.q, bs + a._h);
      } else {
        a._valenceWarning = false;
        a._h = Number.isInteger(a.hExplicit) ? a.hExplicit : implicitH(a.el, a.q, bs);
      }
    }
    const topologySignature =
      mol.atoms.map(a => a.id).join(',') + '#' + mol.bonds.map(b => b.a + ',' + b.b).join('|');
    if (topologySignature !== ringTopologySignature) {
      const idx = new Map(mol.atoms.map((a, i) => [a.id, i]));
      rings = findRings(
        mol.atoms.length,
        mol.bonds.map(b => [idx.get(b.a), idx.get(b.b)])
      )
        .map(r => r.map(i => mol.atoms[i].id))
        .sort((p, q) => p.length - q.length);
      ringTopologySignature = topologySignature;
    }
    updateRingCenters();
  }
  function updateRingCenters() {
    for (const b of mol.bonds) b._c = null;
    for (const r of rings) {
      let cx = 0,
        cy = 0;
      for (const id of r) {
        const a = amap.get(id);
        cx += a.x;
        cy += a.y;
      }
      cx /= r.length;
      cy /= r.length;
      for (let k = 0; k < r.length; k++) {
        const b = bpair.get(pk(r[k], r[(k + 1) % r.length]));
        if (b && !b._c) b._c = [cx, cy];
      }
    }
  }
  function canAddAtoms(count = 1) {
    if (mol.atoms.length + count <= MAX_LAYOUT_ATOMS) return true;
    toast('A estrutura está limitada a ' + MAX_LAYOUT_ATOMS + ' átomos no editor 2D.');
    return false;
  }
  function canAddBonds(count = 1) {
    if (mol.bonds.length + count <= MAX_BONDS) return true;
    toast('A estrutura está limitada a ' + MAX_BONDS + ' ligações.');
    return false;
  }
  function addAtom(el, x, y) {
    if (!canAddAtoms()) return null;
    const a = { id: mol.nid++, el, x, y, q: 0, qManual: false, qAuto: false };
    mol.atoms.push(a);
    amap.set(a.id, a);
    if (!adj.has(a.id)) adj.set(a.id, []);
    return a;
  }
  function clearDrawBondStyle(bond) {
    if (!bond) return;
    const center = amap.get(bond.stereoFrom);
    if (center) center.stereo = null;
    delete bond.stereoStyle;
    delete bond.stereoFrom;
  }
  function clearManualStereoWedges(centers = null) {
    for (const b of mol.bonds)
      if (b.stereoStyle && Number.isInteger(b.stereoFrom) && (!centers || centers.has(b.stereoFrom))) {
        delete b.stereoStyle;
        delete b.stereoFrom;
      }
  }
  function clearManualStereoWedgesForAtomMove(id) {
    const centers = new Set([id]);
    for (const e of adj.get(id) || []) centers.add(e.n);
    clearManualStereoWedges(centers);
  }
  function clearStereoForAtom(id) {
    const atom = amap.get(id);
    if (atom) atom.stereo = null;
  }
  function clearExplicitHydrogen(atom) {
    if (atom && Number.isInteger(atom.hExplicit)) delete atom.hExplicit;
  }
  function addBond(a, b, o) {
    if (a === b) return;
    const ex = mol.bonds.find(t => (t.a === a.id && t.b === b.id) || (t.a === b.id && t.b === a.id));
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
    if (mol.bonds.length >= MAX_BONDS) {
      canAddBonds();
      return null;
    }
    clearStereoForAtom(a.id);
    clearStereoForAtom(b.id);
    clearExplicitHydrogen(a);
    clearExplicitHydrogen(b);
    const t = { id: mol.nid++, a: a.id, b: b.id, o };
    mol.bonds.push(t);
    return t;
  }
  function stableTetraRefs(centerId) {
    const center = amap.get(centerId),
      neighbors = adj.get(centerId) || [];
    if (!center || center.el !== 'C' || neighbors.some(e => e.b.o !== 1)) return null;
    const bondSum = neighbors.reduce((sum, e) => sum + e.b.o, 0),
      hydrogens = Number.isInteger(center._h) ? center._h : implicitH(center.el, center.q || 0, bondSum);
    if (hydrogens < 0 || hydrogens > 1 || neighbors.length + hydrogens !== 4) return null;
    const refs = neighbors.map(e => e.n).sort((a, b) => a - b);
    if (hydrogens) refs.push(null);
    return refs;
  }
  function recalculateDrawBondStereo(bond, centerId) {
    const center = amap.get(centerId),
      otherId = bond.a === centerId ? bond.b : bond.a,
      refs = stableTetraRefs(centerId);
    if (!center || !refs || !refs.includes(otherId)) {
      if (center) center.stereo = null;
      return false;
    }
    const coords = refs.map(ref => {
      if (ref === null) return null;
      const atom = amap.get(ref);
      return atom ? [atom.x - center.x, -(atom.y - center.y), 0] : null;
    });
    if (coords.some((point, i) => point === null && refs[i] !== null)) {
      center.stereo = null;
      return false;
    }
    const selected = refs.indexOf(otherId),
      depth = bond.stereoStyle === 'solid' ? 1 : -1;
    coords[selected][2] = depth;
    const hydrogen = refs.indexOf(null);
    if (hydrogen >= 0) {
      const sum = [0, 0];
      let avg = 0,
        count = 0;
      for (const point of coords)
        if (point) {
          const d = Math.hypot(point[0], point[1]) || 1;
          sum[0] += point[0] / d;
          sum[1] += point[1] / d;
          avg += d;
          count++;
        }
      const length = Math.hypot(sum[0], sum[1]),
        radius = avg / (count || 1) || BL;
      if (length > 1e-6)
        coords[hydrogen] = [(-sum[0] / length) * radius, (-sum[1] / length) * radius, -depth];
      else {
        const wedge = coords[selected],
          wedgeLength = Math.hypot(wedge[0], wedge[1]) || 1;
        coords[hydrogen] = [(-wedge[1] / wedgeLength) * radius, (wedge[0] / wedgeLength) * radius, -depth];
      }
    }
    const u = sub3(coords[0], coords[3]),
      v = sub3(coords[1], coords[3]),
      w = sub3(coords[2], coords[3]),
      volume = dot3(u, cross3(v, w));
    center.stereo =
      Number.isFinite(volume) && Math.abs(volume) > 1e-7 ? { parity: volume > 0 ? 1 : -1, refs } : null;
    return !!center.stereo;
  }
  function setDrawBondStyle(bond, style, centerId) {
    if (!bond || bond.o !== 1) {
      toast('Cunhas e traços só podem ser aplicados a ligações simples.');
      return false;
    }
    const center = amap.get(centerId);
    if (!center || ![bond.a, bond.b].includes(centerId)) return false;
    const previousFrom = bond.stereoFrom,
      storedStyle = style === 'wedge' ? 'solid' : 'hashed';
    bond.stereoStyle = storedStyle;
    bond.stereoFrom = centerId;
    if (previousFrom && previousFrom !== centerId) {
      const oldCenter = amap.get(previousFrom);
      if (oldCenter) oldCenter.stereo = null;
    }
    delete bond.dir;
    delete bond.dirFrom;
    for (const otherBond of mol.bonds)
      if (otherBond !== bond && otherBond.stereoFrom === centerId) {
        delete otherBond.stereoStyle;
        delete otherBond.stereoFrom;
      }
    recalculateDrawBondStereo(bond, centerId);
    return true;
  }
  function refreshManualStereoWedges() {
    const manual = mol.bonds
      .filter(b => b.stereoStyle && Number.isInteger(b.stereoFrom))
      .sort((a, b) => a.id - b.id);
    for (const bond of manual)
      if (bond.stereoStyle && Number.isInteger(bond.stereoFrom))
        setDrawBondStyle(bond, bond.stereoStyle === 'solid' ? 'wedge' : 'hash', bond.stereoFrom);
  }
  function addDrawBond(a, b, o = bondOrder) {
    const bond = addBond(a, b, o);
    if (bond && bondStyle !== 'normal' && o === 1) setDrawBondStyle(bond, bondStyle, a.id);
    return bond;
  }
  function removeAtom(id) {
    for (const b of mol.bonds)
      if (b.a === id || b.b === id) clearExplicitHydrogen(amap.get(b.a === id ? b.b : b.a));
    mol.bonds = mol.bonds.filter(b => b.a !== id && b.b !== id);
    for (const a of mol.atoms) if (a.stereo && (a.id === id || a.stereo.refs.includes(id))) a.stereo = null;
    for (const b of mol.bonds) if (b.stereoFrom === id) clearDrawBondStyle(b);
    mol.atoms = mol.atoms.filter(a => a.id !== id);
  }
  function removeBond(b) {
    clearStereoForAtom(b.a);
    clearStereoForAtom(b.b);
    clearDrawBondStyle(b);
    clearExplicitHydrogen(amap.get(b.a));
    clearExplicitHydrogen(amap.get(b.b));
    mol.bonds = mol.bonds.filter(t => t !== b);
  }
  const ser = () => JSON.stringify(mol, (k, v) => (k[0] === '_' ? undefined : v));
  const undoS = [],
    redoS = [];
  function pushUndo() {
    undoS.push(ser());
    if (undoS.length > 100) undoS.shift();
    redoS.length = 0;
  }
  function undo() {
    if (!undoS.length) return;
    drag = null;
    redoS.push(ser());
    mol = JSON.parse(undoS.pop());
    changed();
  }
  function redo() {
    if (!redoS.length) return;
    drag = null;
    undoS.push(ser());
    mol = JSON.parse(redoS.pop());
    changed();
  }

  function stats() {
    const { parts, charge: q, mass: mw } = molecularFormula(mol.atoms, mol.bonds);
    const f =
      parts.map(([el, n]) => escapeMarkup(el) + (n > 1 ? '<sub>' + n + '</sub>' : '')).join('') +
      (q ? '<sup>' + (Math.abs(q) > 1 ? Math.abs(q) : '') + (q > 0 ? '+' : '−') + '</sup>' : '');
    return { f, mw };
  }
  /* Chemical identity for metadata and name caching; coordinates and wedge depiction are excluded. */
  function moleculeGraphSignature() {
    return graphSignature(mol);
  }
  /* Nome sistemático com o itálico das convenções do Blue Book: hidrogênio indicado (1H), localizantes que são
     símbolos de elementos (N, O, S…), descritores entre parênteses (E, Z, R, S) e o, m, p, cis, trans, sec, terc. */
  function formatSystematicName(name) {
    return escapeMarkup(name)
      .replace(/(\d)H(?=[-,)\]]|$)/g, '$1<i>H</i>')
      .replace(/(^|[\s,([-])(N|O|S|P|B|Se|Te|As|Si)(?=[\d′'’]*[,-])/g, '$1<i>$2</i>')
      .replace(/\(([^()]*)\)/g, (all, inner) =>
        /^(?:\d*[EZRS]|[EZRS]?\*?)(?:,\d*[EZRS])*$/.test(inner)
          ? '(' + inner.replace(/(\d*)([EZRS])/g, '$1<i>$2</i>') + ')'
          : all
      )
      .replace(/(^|[\s([-])(o|m|p|cis|trans|sec|terc|tert)(?=-)/g, '$1<i>$2</i>');
  }
  /* Chave de comparação de estruturas pequenas: refinamento de Weisfeiler-Lehman sobre os átomos pesados (elemento e
     carga, vizinhos e ordens de ligação). Os hidrogênios ficam de fora, porque decorrem da valência; a estereoquímica
     também. Serve para reconhecer as poucas estruturas da biblioteca que o app ainda não nomeia (LIB), não como
     identidade química em geral. */
  function structureKey(atoms, bonds, idOf) {
    const heavy = new Map();
    atoms.forEach((atom, index) => {
      if (atom.el !== 'H') heavy.set(idOf(atom, index), { label: atom.el + (atom.q || 0), next: [] });
    });
    for (const bond of bonds) {
      const a = heavy.get(bond.a),
        b = heavy.get(bond.b);
      if (a && b) {
        a.next.push([b, bond.o]);
        b.next.push([a, bond.o]);
      }
    }
    for (let round = 0; round < 3; round++) {
      const labels = new Map();
      for (const node of heavy.values())
        labels.set(
          node,
          node.label +
            '(' +
            node.next
              .map(([other, o]) => o + other.label)
              .sort()
              .join(',') +
            ')'
        );
      for (const [node, label] of labels) node.label = label;
    }
    return [...heavy.values()]
      .map(node => node.label)
      .sort()
      .join('|');
  }
  let libraryStructureKeys = null;
  function libraryNameOfStructure() {
    if (!mol.atoms.length || mol.atoms.length > 40) return '';
    if (!libraryStructureKeys) {
      libraryStructureKeys = new Map();
      for (const [names, smiles] of LIB)
        try {
          const g = parseSMILES(smiles);
          const key = structureKey(g.atoms, g.bonds, (atom, index) => index);
          if (!libraryStructureKeys.has(key)) libraryStructureKeys.set(key, names[0]);
        } catch {
          // Uma entrada que não se lê não impede as outras.
        }
    }
    return libraryStructureKeys.get(structureKey(mol.atoms, mol.bonds, atom => atom.id)) || '';
  }
  /* Anúncio para leitores de tela: só o nome (sistemático e comum) e só quando ele muda, depois de uma pausa; a faixa
     inteira do verbete, que muda a cada átomo desenhado, não é anunciada. */
  const NAME_ANNOUNCE_DELAY_MS = 900;
  let announcedName = '',
    nameAnnounceTimer = 0;
  function announceName(text) {
    clearTimeout(nameAnnounceTimer);
    if (text === announcedName) return;
    nameAnnounceTimer = setTimeout(() => {
      announcedName = text;
      $('#nameStatus2d').textContent = text;
    }, NAME_ANNOUNCE_DELAY_MS);
  }
  function updateInfo2D() {
    if (!mol.atoms.length) {
      $('#info2d').innerHTML = 'Editor vazio';
      announceName('');
      return;
    }
    const s = stats(),
      bad = mol.atoms.filter(a => a._valenceWarning).length;
    const signature = moleculeGraphSignature(),
      metadata = moleculeMetadata && moleculeMetadata.signature === signature ? moleculeMetadata : null;
    const { name: iupac, pending } = displayedIUPACName(signature);
    // O nome comum vem da busca quando ela usou um nome comum; senão (estrutura desenhada ou buscada pelo nome IUPAC
    // ou pelo SMILES), da biblioteca: pelo nome IUPAC ou, para o que o app ainda não nomeia, pela própria estrutura.
    const searchedName =
      metadata && metadata.name && norm(metadata.name) !== norm(iupac || metadata.iupac || '')
        ? metadata.name
        : '';
    const commonName =
      searchedName ||
      (iupac && IUPAC_TO_NAME[norm(iupac)]) ||
      (!iupac && !pending && libraryNameOfStructure()) ||
      '';
    // A entrada do verbete é o nome sistemático; o nome comum só vai para a linha de baixo quando é outro nome.
    const headword = pending
      ? '<span class="entry-name pending">calculando o nome IUPAC…</span>'
      : iupac
        ? '<span class="entry-name">' + formatSystematicName(iupac) + '</span>'
        : commonName
          ? '<span class="entry-name">' + escapeMarkup(commonName) + '</span>'
          : '';
    const common =
      commonName && (pending || iupac) && norm(commonName) !== norm(iupac || '')
        ? '<span class="entry-common">' + escapeMarkup(commonName) + '</span>'
        : '';
    $('#info2d').innerHTML =
      headword +
      '<span class="entry-meta">' +
      common +
      '<span>' +
      s.f +
      '</span><span>' +
      s.mw.toLocaleString('pt-BR', { minimumFractionDigits: 2, maximumFractionDigits: 2 }) +
      ' g/mol</span>' +
      (bad ? '<span class="entry-warning">⚠ ' + bad + ' valência(s) fora do modelo automático</span>' : '') +
      '</span>';
    if (!pending) announceName([iupac, commonName].filter(Boolean).join(', '));
  }
  let geomRevision = 0,
    geometryTaskStatus = 'idle',
    layoutTaskStatus = 'idle',
    layoutTaskId = 0;
  function changed({ reindexStructure = true, refreshInfo = true } = {}) {
    hover = null;
    if (V.vibrating) stopVibrations(true);
    clearTimeout(t3);
    t3 = 0;
    clearTimeout(tRelax3D);
    tRelax3D = 0;
    layoutTaskId++;
    layoutTaskStatus = 'idle';
    cancelActiveCalculation('A estrutura foi alterada.');
    if (V.relaxing) setRelaxing(false);
    latest3DRun++;
    geometryTaskStatus = 'idle';
    geomRevision++;
    if (reindexStructure) reindex();
    else updateRingCenters();
    refreshManualStereoWedges();
    if (!amap.has(keyboardAtomId)) keyboardAtomId = mol.atoms[0]?.id ?? null;
    if (!amap.has(keyboardBondStartId)) keyboardBondStartId = null;
    draw2D();
    if (refreshInfo) updateInfo2D();
    schedule3D();
  }

  /* ================= SMILES ================= */
  /* Módulo interno: entrada única para a geração geométrica 3D. */
  const Geometry3D = Object.freeze({
    build: (model, relax = false, seed = null, handlers = {}) =>
      runLocalCalculation(
        'geometry',
        {
          model,
          relax,
          seed,
          randomSeed: moleculeSeed(model.atoms, model.bonds, true)
        },
        handlers
      )
  });

  /* ================= Canvas 2D (editor) ================= */
  const c2 = $('#c2d'),
    ctx = c2.getContext('2d', { alpha: false }),
    S2 = { w: 0, h: 0, dpr: 1 };
  let keyboardAtomId = null,
    keyboardBondStartId = null,
    keyboardNavigationActive = false,
    draw2DFrame = 0;
  document.addEventListener(
    'pointerdown',
    () => {
      keyboardNavigationActive = false;
    },
    true
  );
  document.addEventListener(
    'keydown',
    () => {
      keyboardNavigationActive = true;
    },
    true
  );
  const view = { s: 1, x: 0, y: 0, r: 0 };
  let showHexGrid = true,
    showLonePairs = false;
  let viewFitPending = false;
  const toS = (x, y) => {
    const sx = x * view.s + view.x,
      sy = y * view.s + view.y,
      cx = S2.w / 2,
      cy = S2.h / 2,
      c = Math.cos(view.r),
      s = Math.sin(view.r),
      dx = sx - cx,
      dy = sy - cy;
    return [cx + dx * c - dy * s, cy + dx * s + dy * c];
  };
  const toM = (sx, sy) => {
    if (!Number.isFinite(view.s) || view.s <= 0) return [0, 0];
    const cx = S2.w / 2,
      cy = S2.h / 2,
      c = Math.cos(view.r),
      s = Math.sin(view.r),
      dx = sx - cx,
      dy = sy - cy;
    return [(cx + dx * c + dy * s - view.x) / view.s, (cy - dx * s + dy * c - view.y) / view.s];
  };
  function normalizedWheelDelta(event) {
    return event.deltaY * (event.deltaMode === 1 ? 33 : event.deltaMode === 2 ? 100 : 1);
  }
  function transformViewBetween(prevX, prevY, nextX, nextY, factor) {
    const [mx, my] = toM(prevX, prevY),
      nextScale = Math.max(0.2, Math.min(5, view.s * factor));
    const cx = S2.w / 2,
      cy = S2.h / 2,
      c = Math.cos(view.r),
      s = Math.sin(view.r),
      dx = nextX - cx,
      dy = nextY - cy;
    view.x = cx + dx * c + dy * s - mx * nextScale;
    view.y = cy - dx * s + dy * c - my * nextScale;
    view.s = nextScale;
  }
  let tool = 'draw',
    curEl = 'C',
    bondOrder = 1,
    bondStyle = 'normal',
    ringSel = { n: 6, arom: true },
    hover = null,
    drag = null;
  const touchPointers = new Map();
  let pinchGesture = null;

  // Faixas do canvas 2D cobertas pelo que flutua sobre ele: a barra de ferramentas em cima; as ações e a faixa de
  // informação embaixo. Juntas, nunca tiram mais da metade da altura, para a molécula não ficar minúscula.
  function canvasOverlayInsets() {
    const wrap = c2.parentElement.getBoundingClientRect();
    if (wrap.height <= 0) return { top: 0, bottom: 0 };
    let top = 0,
      bottom = 0;
    const toolbar = $('.panel-2d .toolbar').getBoundingClientRect();
    if (toolbar.height > 0) top = Math.max(0, toolbar.bottom - wrap.top);
    for (const element of [$('.panel-2d .canvas-controls'), $('#info2d')]) {
      const r = element.getBoundingClientRect();
      if (r.height > 0) bottom = Math.max(bottom, wrap.bottom - r.top);
    }
    const limit = wrap.height / 2;
    if (top + bottom > limit) {
      const k = limit / (top + bottom);
      top *= k;
      bottom *= k;
    }
    return { top, bottom };
  }
  // overlays: desconta as faixas cobertas (falso na exportação, que desenha sem a interface por cima).
  function fitView(force = false, overlays = true) {
    const rect = c2.parentElement.getBoundingClientRect();
    if (S2.w <= 0 || S2.h <= 0 || (!force && (rect.width <= 0 || rect.height <= 0))) {
      viewFitPending = true;
      return;
    }
    viewFitPending = false;
    if (!mol.atoms.length) {
      view.s = 1;
      view.x = S2.w / 2;
      view.y = S2.h / 2;
      return;
    }
    let x0 = 1e9,
      y0 = 1e9,
      x1 = -1e9,
      y1 = -1e9;
    for (const a of mol.atoms) {
      x0 = Math.min(x0, a.x);
      x1 = Math.max(x1, a.x);
      y0 = Math.min(y0, a.y);
      y1 = Math.max(y1, a.y);
    }
    const rawW = x1 - x0 + BL * 2.2,
      rawH = y1 - y0 + BL * 2.2,
      cos = Math.abs(Math.cos(view.r)),
      sin = Math.abs(Math.sin(view.r));
    const w = cos * rawW + sin * rawH,
      h = sin * rawW + cos * rawH;
    const { top, bottom } = overlays ? canvasOverlayInsets() : { top: 0, bottom: 0 },
      shift = (top - bottom) / 2;
    view.s = Math.min(S2.w / w, (S2.h - top - bottom) / h, 1.5);
    // O centro da molécula vai para o meio da faixa livre: deslocamento vertical na tela, desfeito da rotação da vista.
    view.x = S2.w / 2 + shift * Math.sin(view.r) - ((x0 + x1) / 2) * view.s;
    view.y = S2.h / 2 + shift * Math.cos(view.r) - ((y0 + y1) / 2) * view.s;
  }
  const hasLabel = a => !(a.el === 'C' && a.q === 0 && adj.get(a.id).length > 0);
  const labelFontSize = () => Math.max(11, Math.min(26, 17 * view.s));
  const bondLineWidth = () => Math.max(1.5, 2 * view.s);
  // O hidrogênio do rótulo fica do lado oposto ao das ligações.
  function hydrogenOnLeft(a) {
    let direction = 0;
    for (const edge of adj.get(a.id) || []) direction += amap.get(edge.n).x - a.x;
    return direction > 0;
  }
  function visibleLonePairs(a) {
    if (!showLonePairs || a._valenceWarning) return 0;
    const bondSum = (adj.get(a.id) || []).reduce((sum, edge) => sum + edge.b.o, 0);
    return lonePairCount(a.el, a.q, bondSum, a._h || 0);
  }
  /* Direções (ângulos na tela) de `count` pares livres: cada um vai para o setor livre que ainda dá o maior espaço, e os
     pares de um mesmo setor ficam igualmente espaçados. Ocupam espaço as ligações e o H do rótulo; no empate, vence o
     setor mais ao alto. */
  const LABEL_H_HALF_ANGLE = PI / 6;
  function lonePairAngles(a, count) {
    const [x, y] = toS(a.x, a.y),
      blocked = [];
    for (const edge of adj.get(a.id) || []) {
      const neighbor = amap.get(edge.n),
        [nx, ny] = toS(neighbor.x, neighbor.y);
      blocked.push({ angle: Math.atan2(ny - y, nx - x), half: 0 });
    }
    if (a._h > 0 && hasLabel(a))
      blocked.push({ angle: hydrogenOnLeft(a) ? PI : 0, half: LABEL_H_HALF_ANGLE });
    if (!blocked.length) return Array.from({ length: count }, (_, i) => -PI / 2 + (i * 2 * PI) / count);
    for (const block of blocked) block.angle = (block.angle + 2 * PI) % (2 * PI);
    blocked.sort((p, q) => p.angle - q.angle);
    const sectors = blocked.map((block, i) => {
      const next = blocked[i + 1] || { ...blocked[0], angle: blocked[0].angle + 2 * PI },
        start = block.angle + block.half;
      return { start, size: Math.max(0, next.angle - next.half - start), pairs: 0 };
    });
    const spacing = sector => sector.size / (sector.pairs + 1),
      height = sector => -Math.sin(sector.start + sector.size / 2);
    for (let i = 0; i < count; i++)
      sectors.reduce((best, sector) => {
        const gain = spacing(sector) - spacing(best);
        return gain > 1e-3 || (gain > -1e-3 && height(sector) > height(best) + 1e-3) ? sector : best;
      }).pairs++;
    return sectors.flatMap(sector =>
      Array.from({ length: sector.pairs }, (_, i) => sector.start + (i + 1) * spacing(sector))
    );
  }
  // Pontos dos pares livres de um átomo, em volta do símbolo (ou do vértice, num carbono sem rótulo).
  function lonePairDots(a, x, y, fs) {
    const count = visibleLonePairs(a);
    if (!count) return [];
    let halfWidth = 0,
      halfHeight = 0;
    if (hasLabel(a)) {
      ctx.save();
      ctx.font = '600 ' + fs + 'px system-ui,sans-serif';
      halfWidth = ctx.measureText(a.el).width / 2;
      halfHeight = fs * 0.37;
      ctx.restore();
    }
    const rx = halfWidth + fs * 0.26,
      ry = halfHeight + fs * 0.26,
      halfGap = fs * 0.15,
      r = Math.max(1, fs * 0.075),
      color = labelColor(a.el);
    return lonePairAngles(a, count).flatMap(angle => {
      const cos = Math.cos(angle),
        sin = Math.sin(angle),
        distance = 1 / Math.hypot(cos / rx, sin / ry);
      return [-halfGap, halfGap].map(offset => ({
        x: x + cos * distance - sin * offset,
        y: y + sin * distance + cos * offset,
        r,
        color
      }));
    });
  }
  // Contorno branco do rótulo e dos pares livres, em px: separa-os de uma ligação que passe por trás.
  const LABEL_HALO = 1;
  function labelLayout(a, x, y, fs) {
    const mainFont = '600 ' + fs + 'px system-ui,sans-serif',
      subFont = '600 ' + fs * 0.7 + 'px system-ui,sans-serif';
    const color = labelColor(a.el),
      runs = [];
    ctx.save();
    try {
      ctx.font = mainFont;
      const elementWidth = ctx.measureText(a.el).width,
        left = x - elementWidth / 2;
      let right = x + elementWidth / 2;
      runs.push({ text: a.el, x, y, size: fs, align: 'center', color });
      if (a._h > 0) {
        const onLeft = hydrogenOnLeft(a),
          count = a._h > 1 ? String(a._h) : '';
        ctx.font = mainFont;
        const hydrogenWidth = ctx.measureText('H').width;
        ctx.font = subFont;
        const countWidth = count ? ctx.measureText(count).width : 0;
        if (!onLeft) {
          runs.push({ text: 'H', x: right, y, size: fs, align: 'left', color });
          if (count)
            runs.push({
              text: count,
              x: right + hydrogenWidth,
              y: y + fs * 0.28,
              size: fs * 0.7,
              align: 'left',
              color
            });
          right += hydrogenWidth + countWidth;
        } else {
          if (count)
            runs.push({ text: count, x: left, y: y + fs * 0.28, size: fs * 0.7, align: 'right', color });
          runs.push({ text: 'H', x: left - countWidth, y, size: fs, align: 'right', color });
        }
      }
      if (a.q !== 0) {
        const charge = (Math.abs(a.q) > 1 ? Math.abs(a.q) : '') + (a.q > 0 ? '+' : '−');
        // Com pares livres à mostra, a carga se afasta para o canto, fora da coroa de pontos.
        const apart = visibleLonePairs(a) > 0 && (!a._h || hydrogenOnLeft(a));
        const chargeX = right + (apart ? fs * 0.32 : 1),
          chargeY = y - fs * (apart ? 0.6 : 0.4);
        runs.push({ text: charge, x: chargeX, y: chargeY, size: fs * 0.7, align: 'left', color });
      }
    } finally {
      ctx.restore();
    }
    return runs;
  }
  // Rótulo e pares livres. Os contornos vêm todos antes, para o de um trecho não apagar a borda do vizinho.
  function drawLabel(a, x, y, fs) {
    const runs = hasLabel(a) ? labelLayout(a, x, y, fs) : [],
      dots = lonePairDots(a, x, y, fs);
    ctx.save();
    ctx.strokeStyle = '#fff';
    ctx.lineWidth = 2 * LABEL_HALO;
    ctx.lineJoin = 'round';
    ctx.textBaseline = 'middle';
    for (const outline of [true, false]) {
      for (const run of runs) {
        ctx.font = '600 ' + run.size + 'px system-ui,sans-serif';
        ctx.textAlign = run.align;
        ctx.fillStyle = run.color;
        if (outline) ctx.strokeText(run.text, run.x, run.y);
        else ctx.fillText(run.text, run.x, run.y);
      }
      for (const dot of dots) {
        ctx.fillStyle = dot.color;
        ctx.beginPath();
        ctx.arc(dot.x, dot.y, dot.r, 0, 2 * PI);
        if (outline) ctx.stroke();
        else ctx.fill();
      }
    }
    ctx.restore();
  }
  function stereoWedgeMap() {
    const out = new Map(),
      reserved = new Set(),
      manualCenters = new Set();
    for (const b of mol.bonds)
      if (b.stereoStyle && Number.isInteger(b.stereoFrom) && [b.a, b.b].includes(b.stereoFrom)) {
        out.set(b.id, { center: b.stereoFrom, style: b.stereoStyle });
        reserved.add(b.id);
        manualCenters.add(b.stereoFrom);
      }
    for (const a of mol.atoms) {
      if (!a.stereo || manualCenters.has(a.id)) continue;
      const refs = a.stereo.refs,
        explicit = refs.filter(id => id !== null),
        actual = (adj.get(a.id) || []).map(e => e.n).sort((x, y) => x - y),
        expected = explicit.slice().sort((x, y) => x - y);
      if (actual.length !== expected.length || actual.some((id, i) => id !== expected[i])) continue;
      const candidates = mol.bonds
        .filter(
          b => b.o === 1 && (b.a === a.id || b.b === a.id) && explicit.includes(b.a === a.id ? b.b : b.a)
        )
        .sort((x, y) => (x._c ? 1 : 0) - (y._c ? 1 : 0) || x.id - y.id);
      for (const b of candidates) {
        if (reserved.has(b.id)) continue;
        const end = b.a === a.id ? b.b : b.a,
          neighbors = refs.map(id => {
            if (id === null) return null;
            const atom = amap.get(id);
            return atom ? [atom.x - a.x, -(atom.y - a.y), 0] : null;
          });
        if (neighbors.some((p, i) => p === null && refs[i] !== null)) continue;
        const sums = [0, 0];
        let avg = 0,
          count = 0;
        for (const p of neighbors)
          if (p) {
            const d = Math.hypot(p[0], p[1]) || 1;
            sums[0] += p[0] / d;
            sums[1] += p[1] / d;
            avg += d;
            count++;
          }
        if (refs.includes(null)) {
          const h = [-sums[0], -sums[1]],
            l = Math.hypot(h[0], h[1]);
          if (l > 1e-6) {
            const r = avg / (count || 1);
            neighbors[refs.indexOf(null)] = [(h[0] / l) * r, (h[1] / l) * r, 0];
          } else neighbors[refs.indexOf(null)] = [0, 0, 0];
        }
        const k = refs.indexOf(end);
        if (k < 0) continue;
        neighbors[k][2] = 1;
        if (refs.includes(null)) neighbors[refs.indexOf(null)][2] = -1;
        const u = sub3(neighbors[0], neighbors[3]),
          v = sub3(neighbors[1], neighbors[3]),
          w = sub3(neighbors[2], neighbors[3]),
          volume = dot3(u, cross3(v, w));
        if (Math.abs(volume) < 1e-7) continue;
        out.set(b.id, { center: a.id, style: volume * a.stereo.parity > 0 ? 'solid' : 'hashed' });
        reserved.add(b.id);
        break;
      }
    }
    return out;
  }
  function bondGeometry(b, fs, wedge = null) {
    const A = amap.get(b.a),
      B = amap.get(b.b);
    if (!A || !B) return [];
    let [x1, y1] = toS(A.x, A.y),
      [x2, y2] = toS(B.x, B.y);
    const len = Math.hypot(x2 - x1, y2 - y1);
    if (len < 1) return [];
    const ux = (x2 - x1) / len,
      uy = (y2 - y1) / len,
      nx = -uy,
      ny = ux,
      rr = fs * 0.7;
    if (len > 2 * rr + 4) {
      if (hasLabel(A)) {
        x1 += ux * rr;
        y1 += uy * rr;
      }
      if (hasLabel(B)) {
        x2 -= ux * rr;
        y2 -= uy * rr;
      }
    }
    const lineWidth = bondLineWidth(),
      gap = Math.max(4, BL * 0.13 * view.s),
      primitives = [];
    const line = (x1, y1, x2, y2, width = lineWidth) =>
      primitives.push({ type: 'line', x1, y1, x2, y2, width });
    const fill = points => primitives.push({ type: 'fill', points });
    if (wedge) {
      const forward = b.a === wedge.center,
        sx = forward ? x1 : x2,
        sy = forward ? y1 : y2,
        ex = forward ? x2 : x1,
        ey = forward ? y2 : y1,
        dx = ex - sx,
        dy = ey - sy,
        l = Math.hypot(dx, dy) || 1,
        wx = -dy / l,
        wy = dx / l,
        width = Math.max(5, fs * 0.34);
      if (wedge.style === 'solid') {
        fill([
          [sx + wx, sy + wy],
          [ex + (wx * width) / 2, ey + (wy * width) / 2],
          [ex - (wx * width) / 2, ey - (wy * width) / 2]
        ]);
      } else {
        for (let j = 1; j <= 7; j++) {
          const t = j / 8,
            cx = sx + dx * t,
            cy = sy + dy * t,
            w = width * t;
          line(
            cx - (wx * w) / 2,
            cy - (wy * w) / 2,
            cx + (wx * w) / 2,
            cy + (wy * w) / 2,
            Math.max(1, fs * 0.065)
          );
        }
      }
    } else if (b.o === 1) line(x1, y1, x2, y2);
    else if (b.o === 3) {
      line(x1, y1, x2, y2);
      line(x1 + nx * gap, y1 + ny * gap, x2 + nx * gap, y2 + ny * gap);
      line(x1 - nx * gap, y1 - ny * gap, x2 - nx * gap, y2 - ny * gap);
    } else if (b._c) {
      line(x1, y1, x2, y2);
      const [cx, cy] = toS(b._c[0], b._c[1]),
        sg = (cx - (x1 + x2) / 2) * nx + (cy - (y1 + y2) / 2) * ny >= 0 ? 1 : -1,
        sh = 0.14,
        dx = x2 - x1,
        dy = y2 - y1;
      line(
        x1 + dx * sh + nx * gap * sg,
        y1 + dy * sh + ny * gap * sg,
        x2 - dx * sh + nx * gap * sg,
        y2 - dy * sh + ny * gap * sg
      );
    } else {
      line(x1 + (nx * gap) / 2, y1 + (ny * gap) / 2, x2 + (nx * gap) / 2, y2 + (ny * gap) / 2);
      line(x1 - (nx * gap) / 2, y1 - (ny * gap) / 2, x2 - (nx * gap) / 2, y2 - (ny * gap) / 2);
    }
    return primitives;
  }
  function drawBond(b, fs, wedge = null) {
    const primitives = bondGeometry(b, fs, wedge);
    if (!primitives.length) return;
    ctx.save();
    ctx.strokeStyle = '#222';
    ctx.fillStyle = '#222';
    for (const primitive of primitives) {
      if (primitive.type === 'fill') {
        ctx.beginPath();
        ctx.moveTo(primitive.points[0][0], primitive.points[0][1]);
        for (let i = 1; i < primitive.points.length; i++)
          ctx.lineTo(primitive.points[i][0], primitive.points[i][1]);
        ctx.closePath();
        ctx.fill();
      } else {
        ctx.lineWidth = primitive.width;
        ctx.beginPath();
        ctx.moveTo(primitive.x1, primitive.y1);
        ctx.lineTo(primitive.x2, primitive.y2);
        ctx.stroke();
      }
    }
    ctx.restore();
  }
  // Grade de guia em favo: lado BL e ligações em 30° + k·60°, a rede do layout 2D. Um vértice fica sobre o
  // primeiro átomo e uma aresta segue a primeira ligação dele, para a molécula cair sobre a grade; sem átomos,
  // parte da origem do modelo. Gira com a vista e some quando o lado fica pequeno demais para guiar.
  function drawHexGrid(W, H) {
    if (BL * view.s < 12) return;
    const anchor = mol.atoms[0] || { x: 0, y: 0 },
      edge = mol.atoms.length && adj.get(anchor.id)?.[0],
      other = edge && amap.get(edge.n),
      bondAngle = other ? Math.atan2(other.y - anchor.y, other.x - anchor.x) : PI / 6,
      rot = bondAngle - PI / 6,
      c = Math.cos(rot),
      sn = Math.sin(rot),
      r3 = Math.sqrt(3);
    // Coordenadas locais: origem no átomo âncora, eixos girados por rot; nelas, a âncora é o vértice a 30° de um hexágono.
    const toLocal = (x, y) => {
      const dx = x - anchor.x,
        dy = y - anchor.y;
      return [dx * c + dy * sn, -dx * sn + dy * c];
    };
    const toScreen = (lx, ly) => toS(anchor.x + lx * c - ly * sn, anchor.y + lx * sn + ly * c);
    const corners = [toM(0, 0), toM(W, 0), toM(0, H), toM(W, H)].map(([x, y]) => toLocal(x, y));
    const lx0 = Math.min(...corners.map(p => p[0])) - 2 * BL,
      lx1 = Math.max(...corners.map(p => p[0])) + 2 * BL,
      ly0 = Math.min(...corners.map(p => p[1])) - 2 * BL,
      ly1 = Math.max(...corners.map(p => p[1])) + 2 * BL;
    const ox = (-BL * r3) / 2,
      oy = -BL / 2,
      dx = BL * r3,
      dy = 1.5 * BL;
    // Três arestas por hexágono (vértices 330°→30°→90°→150°) cobrem o favo sem repetir nenhuma.
    const vertex = [-PI / 6, PI / 6, PI / 2, (5 * PI) / 6].map(t => [BL * Math.cos(t), BL * Math.sin(t)]);
    ctx.save();
    ctx.strokeStyle = 'rgba(34,34,34,.08)';
    ctx.lineWidth = 1;
    ctx.beginPath();
    for (let j = Math.floor((ly0 - oy) / dy); j <= Math.ceil((ly1 - oy) / dy); j++) {
      const cy = oy + j * dy,
        shift = ox + (j * dx) / 2;
      for (let i = Math.floor((lx0 - shift) / dx); i <= Math.ceil((lx1 - shift) / dx); i++) {
        const cx = shift + i * dx;
        let [px, py] = toScreen(cx + vertex[0][0], cy + vertex[0][1]);
        ctx.moveTo(px, py);
        for (let k = 1; k < 4; k++) {
          [px, py] = toScreen(cx + vertex[k][0], cy + vertex[k][1]);
          ctx.lineTo(px, py);
        }
      }
    }
    ctx.stroke();
    ctx.restore();
  }
  function draw2D() {
    if (draw2DFrame) {
      cancelAnimationFrame(draw2DFrame);
      draw2DFrame = 0;
    }
    draw2DNow();
  }
  function queueDraw2D() {
    if (draw2DFrame) return;
    draw2DFrame = requestAnimationFrame(() => {
      draw2DFrame = 0;
      draw2DNow();
    });
  }
  function draw2DNow() {
    const W = S2.w,
      H = S2.h;
    if (!W) return;
    ctx.setTransform(S2.dpr, 0, 0, S2.dpr, 0, 0);
    ctx.fillStyle = '#fff';
    ctx.fillRect(0, 0, W, H);
    if (showHexGrid) drawHexGrid(W, H);
    if (!mol.atoms.length && !drag) {
      ctx.fillStyle = '#6b6b6b';
      ctx.font = '15px system-ui';
      ctx.textAlign = 'center';
      ctx.textBaseline = 'middle';
      const hint = 'Clique para desenhar ou busque uma molécula acima';
      // Contorno branco de 1px (metade do traço fica sob o texto), para ler sobre a grade.
      ctx.save();
      ctx.strokeStyle = '#fff';
      ctx.lineWidth = 2;
      ctx.lineJoin = 'round';
      ctx.strokeText(hint, W / 2, H / 2);
      ctx.restore();
      ctx.fillText(hint, W / 2, H / 2);
    }
    const fs = labelFontSize();
    ctx.lineCap = 'round';
    ctx.lineWidth = bondLineWidth();
    ctx.strokeStyle = '#222';
    if (hover && hover.b) {
      ctx.save();
      ctx.strokeStyle = 'rgba(43,108,176,.35)';
      ctx.lineWidth = 10 * Math.max(0.8, view.s);
      const A = amap.get(hover.b.a),
        B = amap.get(hover.b.b),
        [a1, a2] = toS(A.x, A.y),
        [b1, b2] = toS(B.x, B.y);
      ctx.beginPath();
      ctx.moveTo(a1, a2);
      ctx.lineTo(b1, b2);
      ctx.stroke();
      ctx.restore();
      ctx.strokeStyle = '#222';
    }
    const stereoWedges = stereoWedgeMap();
    for (const b of mol.bonds) drawBond(b, fs, stereoWedges.get(b.id));
    for (const a of mol.atoms) {
      const [x, y] = toS(a.x, a.y);
      if (hover && hover.a === a) {
        ctx.fillStyle = 'rgba(43,108,176,.28)';
        ctx.beginPath();
        ctx.arc(x, y, Math.max(12, fs * 0.8), 0, 2 * PI);
        ctx.fill();
      }
      if (document.activeElement === c2 && a.id === keyboardAtomId) {
        ctx.save();
        ctx.beginPath();
        ctx.arc(x, y, Math.max(15, fs * 0.95), 0, 2 * PI);
        ctx.strokeStyle = a.id === keyboardBondStartId ? '#b45309' : '#247c68';
        ctx.lineWidth = 2.5;
        ctx.setLineDash(a.id === keyboardBondStartId ? [4, 3] : []);
        ctx.stroke();
        ctx.restore();
      }
      drawLabel(a, x, y, fs);
      if (a._valenceWarning) {
        const r = Math.max(6, fs * 0.28),
          wx = x - fs * 0.95,
          wy = y - fs * 0.72;
        ctx.save();
        ctx.fillStyle = '#b42318';
        ctx.beginPath();
        ctx.arc(wx, wy, r, 0, 2 * PI);
        ctx.fill();
        ctx.fillStyle = '#fff';
        ctx.font = 'bold ' + Math.max(10, fs * 0.62) + 'px system-ui';
        ctx.textAlign = 'center';
        ctx.textBaseline = 'middle';
        ctx.fillText('!', wx, wy + 0.5);
        ctx.restore();
      }
    }
    if (drag && drag.type === 'tool' && drag.moved && (tool === 'draw' || tool === 'atom')) {
      const st = drag.ha || null;
      let sx, sy;
      if (st) [sx, sy] = toS(st.x, st.y);
      else [sx, sy] = [drag.sx, drag.sy];
      const [mx, my] = toM(drag.cur[0], drag.cur[1]),
        sm = st ? [st.x, st.y] : toM(drag.sx, drag.sy);
      const tgt = hitAtom(drag.cur[0], drag.cur[1]);
      let ex, ey;
      if (tgt && tgt !== st) [ex, ey] = toS(tgt.x, tgt.y);
      else {
        const p = snapEnd(sm, mx, my);
        [ex, ey] = toS(p[0], p[1]);
      }
      ctx.save();
      ctx.setLineDash([5, 4]);
      ctx.strokeStyle = '#2b6cb0';
      ctx.beginPath();
      ctx.moveTo(sx, sy);
      ctx.lineTo(ex, ey);
      ctx.stroke();
      ctx.restore();
      if (angleSnapReleased) drawCursorTag(formatScreenAngle(ex - sx, ey - sy), drag.cur, 0);
    }
    if (drag && drag.type === 'chain' && drag.cur) drawChainCount(drag);
  }
  // Número de carbonos que a cadeia em desenho acrescenta, ao lado do cursor; com Shift, também o ângulo livre.
  function drawChainCount(d) {
    const count = d.chainAtoms.length + (d.rootIsNew ? 1 : 0);
    if (!count) return;
    drawCursorTag(String(count), d.cur, 0);
    if (angleSnapReleased) {
      const [x0, y0] = toS(d.chainStartX, d.chainStartY);
      drawCursorTag(formatScreenAngle(d.cur[0] - x0, d.cur[1] - y0), d.cur, 1);
    }
  }
  // Ângulo na tela, em graus de 0 a 359, contado no sentido anti-horário a partir da horizontal à direita.
  function formatScreenAngle(dx, dy) {
    const deg = Math.round((Math.atan2(-dy, dx) * 180) / PI);
    return (((deg % 360) + 360) % 360) + '°';
  }
  // Texto em negrito ao lado do cursor; row empilha os textos um abaixo do outro.
  function drawCursorTag(text, cur, row) {
    const x = cur[0] + 14,
      y = cur[1] + 16 + row * 16;
    ctx.save();
    ctx.font = 'bold 12px system-ui';
    ctx.textAlign = 'left';
    ctx.textBaseline = 'top';
    ctx.fillStyle = '#247c68';
    ctx.fillText(text, x, y);
    ctx.restore();
  }
  function hitAtom(sx, sy) {
    let best = null,
      bd = 14;
    for (const a of mol.atoms) {
      const [x, y] = toS(a.x, a.y),
        d = Math.hypot(x - sx, y - sy);
      if (d < bd) {
        bd = d;
        best = a;
      }
    }
    return best;
  }
  function hitBond(sx, sy) {
    let best = null,
      bd = 8;
    for (const b of mol.bonds) {
      const A = amap.get(b.a),
        B = amap.get(b.b);
      if (!A || !B) continue;
      const [x1, y1] = toS(A.x, A.y),
        [x2, y2] = toS(B.x, B.y),
        dx = x2 - x1,
        dy = y2 - y1,
        l2 = dx * dx + dy * dy || 1;
      let t = ((sx - x1) * dx + (sy - y1) * dy) / l2;
      t = Math.max(0, Math.min(1, t));
      const d = Math.hypot(sx - (x1 + t * dx), sy - (y1 + t * dy));
      if (d < bd) {
        bd = d;
        best = b;
      }
    }
    return best;
  }
  function announceKeyboardSelection(message = null) {
    const status = $('#keyboardStatus2d'),
      atom = amap.get(keyboardAtomId);
    if (message) {
      status.textContent = message;
      return;
    }
    if (!atom) {
      status.textContent = mol.atoms.length
        ? 'Nenhum átomo selecionado.'
        : 'Editor vazio. Pressione Enter para adicionar um átomo no centro.';
      return;
    }
    const degree = (adj.get(atom.id) || []).length;
    status.textContent =
      'Átomo ' +
      atom.el +
      ' selecionado, ' +
      degree +
      ' ligação(ões).' +
      (keyboardBondStartId === atom.id ? ' Ponto inicial da nova ligação.' : '');
  }
  function selectKeyboardNeighbor(dx, dy) {
    if (!mol.atoms.length) {
      announceKeyboardSelection('Editor vazio. Pressione Enter para adicionar um átomo no centro.');
      return;
    }
    const current = amap.get(keyboardAtomId);
    if (!current) {
      keyboardAtomId = mol.atoms[0].id;
      announceKeyboardSelection();
      draw2D();
      return;
    }
    const [cx, cy] = toS(current.x, current.y);
    let best = null,
      bestScore = Infinity;
    for (const atom of mol.atoms) {
      if (atom === current) continue;
      const [x, y] = toS(atom.x, atom.y),
        vx = x - cx,
        vy = y - cy,
        forward = vx * dx + vy * dy;
      if (forward <= 0) continue;
      const distance = Math.hypot(vx, vy),
        lateral = Math.abs(vx * dy - vy * dx),
        score = distance + lateral * 1.4;
      if (score < bestScore) {
        best = atom;
        bestScore = score;
      }
    }
    if (!best) {
      announceKeyboardSelection('Não há outro átomo nessa direção.');
      return;
    }
    keyboardAtomId = best.id;
    announceKeyboardSelection();
    draw2D();
  }
  function activateKeyboardTool() {
    const atom = amap.get(keyboardAtomId),
      [sx, sy] = atom ? toS(atom.x, atom.y) : [S2.w / 2, S2.h / 2],
      before = mol.atoms.length;
    onToolUp({ ha: atom, hb: null, moved: false, sx, sy }, sx, sy);
    if (mol.atoms.length > before) keyboardAtomId = mol.atoms[mol.atoms.length - 1].id;
    else if (!amap.has(keyboardAtomId)) keyboardAtomId = mol.atoms[0]?.id ?? null;
    announceKeyboardSelection();
    draw2D();
  }
  function startOrFinishKeyboardBond() {
    if (tool !== 'draw') {
      activateKeyboardTool();
      return;
    }
    const atom = amap.get(keyboardAtomId);
    if (!atom) {
      announceKeyboardSelection('Selecione um átomo antes de iniciar uma ligação.');
      return;
    }
    if (keyboardBondStartId === null) {
      keyboardBondStartId = atom.id;
      announceKeyboardSelection(
        'Início da ligação definido em ' +
          atom.el +
          '. Use as setas para selecionar o destino e pressione Espaço novamente.'
      );
      draw2D();
      return;
    }
    const start = amap.get(keyboardBondStartId);
    if (!start) {
      keyboardBondStartId = null;
      announceKeyboardSelection('O átomo inicial não está mais disponível.');
      draw2D();
      return;
    }
    if (start.id === atom.id) {
      announceKeyboardSelection('Escolha um átomo diferente como destino.');
      return;
    }
    pushUndo();
    addDrawBond(start, atom, bondOrder);
    keyboardBondStartId = null;
    changed();
    announceKeyboardSelection('Ligação criada entre ' + start.el + ' e ' + atom.el + '.');
    draw2D();
  }
  c2.addEventListener('focus', () => {
    if (keyboardNavigationActive && !amap.has(keyboardAtomId)) keyboardAtomId = mol.atoms[0]?.id ?? null;
    announceKeyboardSelection();
    draw2D();
  });
  c2.addEventListener('blur', () => {
    keyboardBondStartId = null;
    draw2D();
  });
  c2.addEventListener('keydown', event => {
    if (event.altKey || event.ctrlKey || event.metaKey) return;
    const directions = { ArrowLeft: [-1, 0], ArrowRight: [1, 0], ArrowUp: [0, -1], ArrowDown: [0, 1] };
    if (directions[event.key]) {
      event.preventDefault();
      hover = null;
      selectKeyboardNeighbor(...directions[event.key]);
      return;
    }
    if (event.key === 'Home' || event.key === 'End') {
      if (!mol.atoms.length) return;
      event.preventDefault();
      hover = null;
      keyboardAtomId = event.key === 'Home' ? mol.atoms[0].id : mol.atoms[mol.atoms.length - 1].id;
      announceKeyboardSelection();
      draw2D();
      return;
    }
    if (event.key === 'Enter') {
      event.preventDefault();
      activateKeyboardTool();
      return;
    }
    if (event.key === ' ' || event.key === 'Spacebar') {
      event.preventDefault();
      startOrFinishKeyboardBond();
      return;
    }
    if (event.key === 'Escape') {
      event.preventDefault();
      event.stopPropagation();
      if (keyboardBondStartId !== null) {
        keyboardBondStartId = null;
        announceKeyboardSelection('Criação da ligação cancelada.');
      } else {
        keyboardAtomId = null;
        announceKeyboardSelection(
          'Seleção limpa. Pressione Enter para adicionar um átomo com a ferramenta ativa.'
        );
      }
      draw2D();
      return;
    }
    if ((event.key === 'Delete' || event.key === 'Backspace') && !hover && amap.has(keyboardAtomId)) {
      event.preventDefault();
      event.stopPropagation();
      pushUndo();
      removeAtom(keyboardAtomId);
      keyboardAtomId = null;
      keyboardBondStartId = null;
      changed();
      announceKeyboardSelection('Átomo apagado.');
      draw2D();
    }
  });
  // Ligações desenhadas à mão mudam de direção em degraus de 15°, contados na tela (com a vista girada também).
  // Com Shift apertado, o ângulo fica livre.
  const DRAW_ANGLE_STEP = PI / 12;
  let angleSnapReleased = false;
  function setAngleSnapReleased(released) {
    if (released === angleSnapReleased) return;
    angleSnapReleased = released;
    if (!drag) return;
    if (drag.type === 'chain' && drag.cur) updateChainDrag(drag, drag.cur[0], drag.cur[1]);
    else if (drag.type === 'tool' && drag.moved) queueDraw2D();
  }
  document.addEventListener('keydown', e => {
    if (e.key === 'Shift') setAngleSnapReleased(true);
  });
  document.addEventListener('keyup', e => {
    if (e.key === 'Shift') setAngleSnapReleased(false);
  });
  window.addEventListener('blur', () => setAngleSnapReleased(false));
  function snapDrawAngle(angle) {
    if (angleSnapReleased) return angle;
    return Math.round((angle + view.r) / DRAW_ANGLE_STEP) * DRAW_ANGLE_STEP - view.r;
  }
  function snapEnd(st, mx, my) {
    const sx = Array.isArray(st) ? st[0] : st.x,
      sy = Array.isArray(st) ? st[1] : st.y;
    const a = snapDrawAngle(Math.atan2(my - sy, mx - sx));
    return [sx + BL * Math.cos(a), sy + BL * Math.sin(a)];
  }
  function freeAngle(a, forRing) {
    const ns = adj.get(a.id).map(e => ({ o: amap.get(e.n), b: e.b }));
    if (!ns.length) return forRing ? -PI / 2 : -PI / 6;
    const ang = ns.map(t => Math.atan2(t.o.y - a.y, t.o.x - a.x));
    if (ns.length === 1) {
      if (forRing || ns[0].b.o === 3) return ang[0] + PI;
      const cands = [ang[0] + (2 * PI) / 3, ang[0] - (2 * PI) / 3];
      let best = cands[0],
        bd = -1;
      for (const c of cands) {
        const px = a.x + BL * Math.cos(c),
          py = a.y + BL * Math.sin(c);
        let md = 1e9;
        for (const o of mol.atoms) {
          if (o === a) continue;
          md = Math.min(md, Math.hypot(o.x - px, o.y - py));
        }
        if (md > bd) {
          bd = md;
          best = c;
        }
      }
      return best;
    }
    const s = [...ang].sort((x, y) => x - y);
    let bg = -1,
      bm = 0;
    for (let i = 0; i < s.length; i++) {
      const nx = i + 1 < s.length ? s[i + 1] : s[0] + 2 * PI,
        g = nx - s[i];
      if (g > bg) {
        bg = g;
        bm = s[i] + g / 2;
      }
    }
    return bm;
  }
  function addSubstituent(a, el) {
    if (!canAddAtoms() || !canAddBonds()) return false;
    const ang = freeAngle(a, false),
      n = addAtom(el, a.x + BL * Math.cos(ang), a.y + BL * Math.sin(ang));
    addDrawBond(a, n, bondOrder);
    return true;
  }
  function cycleBond(b) {
    const old = b.o;
    b.o = b.o === bondOrder ? (b.o % 3) + 1 : bondOrder;
    if (b.o !== old) {
      clearExplicitHydrogen(amap.get(b.a));
      clearExplicitHydrogen(amap.get(b.b));
    }
    if (b.o !== old) {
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
    const r = rings.find(r => r.length === 6 && r.includes(b.a) && r.includes(b.b));
    if (!r) return null;
    const bs = r.map((id, k) => bpair.get(pk(id, r[(k + 1) % 6])));
    if (bs.some(x => !x) || !bs.every((x, k) => (x.o === 1 || x.o === 2) && x.o !== bs[(k + 1) % 6].o))
      return null;
    if (!r.every(id => adj.get(id).filter(e => e.b.o === 2).length === 1)) return null;
    return bs;
  }
  function flipRing(b) {
    const bs = flippableRingBonds(b);
    if (!bs) return false;
    bs.forEach(x => {
      clearStereoForAtom(x.a);
      clearStereoForAtom(x.b);
      clearExplicitHydrogen(amap.get(x.a));
      clearExplicitHydrogen(amap.get(x.b));
      x.o = 3 - x.o;
      if (x.o !== 1) {
        clearDrawBondStyle(x);
        delete x.dir;
        delete x.dirFrom;
      }
    });
    return true;
  }
  function makeRingPlan(d, mx, my) {
    const { n, arom } = ringSel,
      st = (2 * PI) / n,
      ord = (i, fl) => {
        if (!arom) return 1;
        const order = i % 2 === 0 ? 2 : 1;
        return fl ? 3 - order : order;
      };
    const vertices = [];
    let orders = [],
      sharedBond = null,
      flipBonds = null;
    if (d.hb) {
      const A = amap.get(d.hb.a),
        B = amap.get(d.hb.b);
      if (!A || !B) return null;
      const l = Math.hypot(B.x - A.x, B.y - A.y) || BL,
        mxp = (A.x + B.x) / 2,
        myp = (A.y + B.y) / 2;
      let nx = -(B.y - A.y) / l,
        ny = (B.x - A.x) / l,
        side = 0;
      for (const at of [A, B])
        for (const edge of adj.get(at.id) || []) {
          const other = amap.get(edge.n);
          if (!other || other === A || other === B) continue;
          side += Math.sign((other.x - mxp) * nx + (other.y - myp) * ny);
        }
      if (side > 0 || (side === 0 && (mx - mxp) * nx + (my - myp) * ny < 0)) {
        nx = -nx;
        ny = -ny;
      }
      const R = l / (2 * Math.sin(PI / n)),
        ap = l / (2 * Math.tan(PI / n)),
        cx = mxp + nx * ap,
        cy = myp + ny * ap;
      const tA = Math.atan2(A.y - cy, A.x - cx),
        tB = Math.atan2(B.y - cy, B.x - cx);
      let df = tB - (tA + st);
      df = Math.atan2(Math.sin(df), Math.cos(df));
      const dir = Math.abs(df) < 0.1 ? 1 : -1;
      sharedBond = d.hb;
      if (arom && d.hb.o !== 1 && d.hb.o !== 2) return null;
      if (arom && d.hb.o === 1) flipBonds = flippableRingBonds(d.hb);
      const fl = arom && (d.hb.o === 2 || !!flipBonds);
      vertices.push({ atom: A }, { atom: B });
      for (let k = 2; k < n; k++) {
        const t = tA + dir * k * st;
        vertices.push({ x: cx + R * Math.cos(t), y: cy + R * Math.sin(t) });
      }
      orders = Array.from({ length: n }, (_, i) => ord((i + n - 1) % n, fl));
      orders[0] = flipBonds ? 3 - d.hb.o : d.hb.o;
    } else if (d.ha) {
      const a = d.ha,
        ang = freeAngle(a, true),
        R = BL / (2 * Math.sin(PI / n)),
        cx = a.x + R * Math.cos(ang),
        cy = a.y + R * Math.sin(ang);
      const t0 = Math.atan2(a.y - cy, a.x - cx),
        hasD = (adj.get(a.id) || []).some(e => e.b.o >= 2);
      vertices.push({ atom: a });
      for (let k = 1; k < n; k++) {
        const t = t0 + k * st;
        vertices.push({ x: cx + R * Math.cos(t), y: cy + R * Math.sin(t) });
      }
      orders = Array.from({ length: n }, (_, i) => ord(i, hasD));
    } else {
      const R = BL / (2 * Math.sin(PI / n));
      for (let k = 0; k < n; k++) {
        const t = -PI / 2 + k * st;
        vertices.push({ x: mx + R * Math.cos(t), y: my + R * Math.sin(t) });
      }
      orders = Array.from({ length: n }, (_, i) => ord(i, false));
    }
    const used = new Set(vertices.filter(v => v.atom).map(v => v.atom.id)),
      matches = [],
      snap = BL * 0.18;
    for (let i = 0; i < vertices.length; i++)
      if (!vertices[i].atom)
        for (const atom of mol.atoms) {
          if (atom.el !== 'C' || used.has(atom.id)) continue;
          const distance = Math.hypot(atom.x - vertices[i].x, atom.y - vertices[i].y);
          if (distance <= snap) matches.push({ i, atom, distance });
        }
    matches.sort((a, b) => a.distance - b.distance || a.i - b.i || a.atom.id - b.atom.id);
    for (const match of matches)
      if (!vertices[match.i].atom && !used.has(match.atom.id)) {
        vertices[match.i].atom = match.atom;
        used.add(match.atom.id);
      }
    const edges = [],
      newIds = vertices.map(v => (v.atom ? v.atom.id : null)),
      existingBonds = new Map(mol.bonds.map(b => [pk(b.a, b.b), b])),
      flipSet = new Set(flipBonds || []);
    for (let i = 0; i < n; i++) {
      const j = (i + 1) % n,
        aId = newIds[i],
        bId = newIds[j],
        existing = aId !== null && bId !== null ? existingBonds.get(pk(aId, bId)) || null : null;
      const postFlip = existing && flipSet.has(existing) ? 3 - existing.o : existing?.o;
      if (existing && postFlip !== orders[i]) return null;
      edges.push({ a: i, b: j, o: orders[i], existing });
    }
    const newAtoms = vertices.filter(v => !v.atom).length,
      newBonds = edges.filter(e => !e.existing).length;
    return { vertices, edges, sharedBond, flipBonds, newAtoms, newBonds };
  }
  function addRing(plan) {
    if (plan.flipBonds && !flipRing(plan.sharedBond)) return false;
    const vertices = plan.vertices.map(v => v.atom || addAtom('C', v.x, v.y));
    if (vertices.some(v => !v)) return false;
    for (const edge of plan.edges) {
      const a = vertices[edge.a],
        b = vertices[edge.b],
        existing = edge.existing;
      if (existing) {
        if (existing.o !== edge.o) return false;
        continue;
      }
      if (!addBond(a, b, edge.o)) return false;
    }
    return true;
  }
  function onToolUp(d, sx, sy) {
    const [mx, my] = toM(sx, sy);
    if (tool === 'erase') {
      if (d.ha) {
        pushUndo();
        removeAtom(d.ha.id);
        changed();
      } else if (d.hb) {
        pushUndo();
        removeBond(d.hb);
        changed();
      }
      return;
    }
    if (tool === 'charge+' || tool === 'charge-') {
      if (d.ha) {
        pushUndo();
        clearExplicitHydrogen(d.ha);
        d.ha.q += tool === 'charge+' ? 1 : -1;
        d.ha.qManual = true;
        d.ha.qAuto = false;
        changed();
      }
      return;
    }
    if (tool === 'ring') {
      if (d.moved) return;
      const plan = makeRingPlan(d, mx, my);
      if (!plan) {
        toast('Não foi possível encaixar o anel porque as ligações coincidentes têm ordens incompatíveis.');
        return;
      }
      if (!plan.newAtoms && !plan.newBonds) return;
      if (!canAddAtoms(plan.newAtoms) || !canAddBonds(plan.newBonds)) return;
      pushUndo();
      if (!addRing(plan)) return;
      changed();
      return;
    }
    if (tool === 'draw' || tool === 'atom') {
      const el = tool === 'atom' ? curEl : 'C';
      if (!d.moved) {
        if (d.ha) {
          if (tool === 'draw' && (!canAddAtoms() || !canAddBonds())) return;
          pushUndo();
          if (tool === 'atom') {
            if (d.ha.el !== el) {
              delete d.ha.hExplicit;
              d.ha.stereo = null;
            }
            d.ha.el = el;
            if (d.ha.qAuto) {
              d.ha.q = 0;
              d.ha.qAuto = false;
            }
          } else addSubstituent(d.ha, 'C');
        } else if (d.hb) {
          if (tool === 'draw') {
            if (bondStyle !== 'normal') {
              if (d.hb.o !== 1) {
                toast('Cunhas e traços só podem ser aplicados a ligações simples.');
                return;
              }
              pushUndo();
              const storedStyle = bondStyle === 'wedge' ? 'solid' : 'hashed',
                centerId =
                  d.hb.stereoStyle === storedStyle && d.hb.stereoFrom
                    ? d.hb.stereoFrom === d.hb.a
                      ? d.hb.b
                      : d.hb.a
                    : d.hb.a;
              setDrawBondStyle(d.hb, bondStyle, centerId);
            } else {
              pushUndo();
              if (d.hb.stereoStyle && bondOrder === 1) clearDrawBondStyle(d.hb);
              else cycleBond(d.hb);
            }
          } else return;
        } else {
          if (!canAddAtoms()) return;
          pushUndo();
          addAtom(el, mx, my);
        }
        changed();
        return;
      }
      const endBefore = hitAtom(sx, sy),
        newAtoms = (d.ha ? 0 : 1) + (!endBefore || endBefore === d.ha ? 1 : 0);
      const needsBond = !endBefore || endBefore === d.ha || !d.ha || !bpair.has(pk(d.ha.id, endBefore.id));
      if (!canAddAtoms(newAtoms) || (needsBond && !canAddBonds())) return;
      pushUndo();
      let start = d.ha;
      if (!start) {
        const [x0, y0] = toM(d.sx, d.sy);
        start = addAtom(el, x0, y0);
      }
      const end = hitAtom(sx, sy);
      if (end && end !== start) addDrawBond(start, end, bondOrder);
      else {
        const p = snapEnd(start, mx, my),
          n = addAtom(el, p[0], p[1]);
        addDrawBond(start, n, bondOrder);
      }
      changed();
    }
  }
  function updateChainDrag(d, sx, sy) {
    d.cur = [sx, sy];
    const [mx, my] = toM(sx, sy),
      dx = mx - d.chainStartX,
      dy = my - d.chainStartY,
      distance = Math.hypot(dx, dy);
    const advance = BL * Math.cos(Math.PI / 6),
      requested = Math.floor(distance / advance);
    const target = Math.min(requested, d.maxNew);
    if (requested > d.maxNew && !d.limitNotified) {
      toast('A estrutura está limitada a ' + MAX_LAYOUT_ATOMS + ' átomos e ' + MAX_BONDS + ' ligações.');
      d.limitNotified = true;
    }
    if (target > d.chainAtoms.length && !d.pushed) rememberGestureUndo(d);
    let topologyChanged = false;
    while (d.chainAtoms.length < target) {
      const previous = d.chainAtoms.length ? d.chainAtoms[d.chainAtoms.length - 1] : d.anchor;
      const atom = addAtom('C', previous.x, previous.y);
      addBond(previous, atom, 1);
      d.chainAtoms.push(atom);
      topologyChanged = true;
    }
    while (d.chainAtoms.length > target) {
      removeAtom(d.chainAtoms.pop().id);
      topologyChanged = true;
    }
    if (!d.pushed) return;
    geomRevision++;
    const baseAngle = snapDrawAngle(Math.atan2(dy, dx));
    let x = d.chainStartX,
      y = d.chainStartY;
    for (let i = 0; i < d.chainAtoms.length; i++) {
      const angle = baseAngle + (i % 2 === 0 ? -Math.PI / 6 : Math.PI / 6);
      x += BL * Math.cos(angle);
      y += BL * Math.sin(angle);
      d.chainAtoms[i].x = x;
      d.chainAtoms[i].y = y;
    }
    if (topologyChanged) reindex();
    else updateRingCenters();
    queueDraw2D();
  }
  function rememberGestureUndo(d) {
    d.before = ser();
    d.undoBefore = undoS.slice();
    d.redoBefore = redoS.slice();
    pushUndo();
    d.pushed = true;
  }
  function rollbackDragForPinch() {
    if (drag && drag.before !== undefined) {
      mol = JSON.parse(drag.before);
      undoS.splice(0, undoS.length, ...drag.undoBefore);
      redoS.splice(0, redoS.length, ...drag.redoBefore);
      geomRevision++;
      reindex();
    }
    drag = null;
    hover = null;
    c2.classList.remove('is-rotating-view');
    draw2D();
  }
  function startTouchPinch() {
    const ids = [...touchPointers.keys()].slice(0, 2);
    if (ids.length < 2) return;
    rollbackDragForPinch();
    const a = touchPointers.get(ids[0]),
      b = touchPointers.get(ids[1]);
    const midX = (a.x + b.x) / 2,
      midY = (a.y + b.y) / 2;
    pinchGesture = { ids, distance: Math.max(1, Math.hypot(b.x - a.x, b.y - a.y)), midX, midY };
  }
  function updateTouchPinch() {
    if (!pinchGesture) return;
    const a = touchPointers.get(pinchGesture.ids[0]),
      b = touchPointers.get(pinchGesture.ids[1]);
    if (!a || !b) return;
    const distance = Math.max(1, Math.hypot(b.x - a.x, b.y - a.y)),
      midX = (a.x + b.x) / 2,
      midY = (a.y + b.y) / 2;
    transformViewBetween(pinchGesture.midX, pinchGesture.midY, midX, midY, distance / pinchGesture.distance);
    pinchGesture = { ...pinchGesture, distance, midX, midY };
    queueDraw2D();
  }
  c2.addEventListener('contextmenu', e => e.preventDefault());
  c2.addEventListener('pointerdown', e => {
    c2.setPointerCapture(e.pointerId);
    const r = c2.getBoundingClientRect(),
      sx = e.clientX - r.left,
      sy = e.clientY - r.top;
    if (e.pointerType === 'touch') {
      touchPointers.set(e.pointerId, { x: sx, y: sy });
      if (pinchGesture) return;
      if (touchPointers.size >= 2) {
        startTouchPinch();
        return;
      }
    }
    const ha = hitAtom(sx, sy),
      hb = ha ? null : hitBond(sx, sy);
    keyboardAtomId = ha ? ha.id : null;
    keyboardBondStartId = null;
    if (e.button === 1 || e.button === 2 || (tool === 'select' && !ha)) {
      drag = { type: 'pan', sx, sy, vx: view.x, vy: view.y };
      return;
    }
    if (e.button !== 0) return;
    if (tool === 'rotate') {
      drag = { type: 'rotate', sx, sy, rotation: view.r };
      c2.classList.add('is-rotating-view');
      return;
    }
    if (tool === 'chain') {
      if (mol.atoms.length >= MAX_LAYOUT_ATOMS) {
        toast('A estrutura está limitada a ' + MAX_LAYOUT_ATOMS + ' átomos no editor 2D.');
        return;
      }
      if (mol.bonds.length >= MAX_BONDS) {
        toast('A estrutura está limitada a ' + MAX_BONDS + ' ligações.');
        return;
      }
      const [mx, my] = toM(sx, sy),
        initialAtomCount = mol.atoms.length,
        rootIsNew = !ha;
      let anchor = ha || { x: mx, y: my };
      drag = {
        type: 'chain',
        anchor,
        chainStartX: anchor.x,
        chainStartY: anchor.y,
        chainAtoms: [],
        maxNew: Math.min(
          MAX_LAYOUT_ATOMS - initialAtomCount - (rootIsNew ? 1 : 0),
          MAX_BONDS - mol.bonds.length
        ),
        rootIsNew,
        cur: [sx, sy],
        pushed: false,
        limitNotified: false
      };
      if (rootIsNew) {
        rememberGestureUndo(drag);
        anchor = addAtom('C', mx, my);
        drag.anchor = anchor;
        drag.chainStartX = anchor.x;
        drag.chainStartY = anchor.y;
        geomRevision++;
      }
      if (rootIsNew) {
        reindex();
        draw2D();
      }
      return;
    }
    drag = { type: 'tool', sx, sy, ha, hb, moved: false, cur: [sx, sy] };
    if (tool === 'select' && ha) {
      const [mx, my] = toM(sx, sy);
      drag.type = 'move';
      drag.ox = ha.x - mx;
      drag.oy = ha.y - my;
      drag.pushed = false;
    }
  });
  c2.addEventListener('pointermove', e => {
    angleSnapReleased = e.shiftKey;
    const r = c2.getBoundingClientRect(),
      sx = e.clientX - r.left,
      sy = e.clientY - r.top;
    if (e.pointerType === 'touch' && touchPointers.has(e.pointerId)) {
      touchPointers.set(e.pointerId, { x: sx, y: sy });
      if (pinchGesture) {
        if (pinchGesture.ids.includes(e.pointerId)) updateTouchPinch();
        return;
      }
    }
    if (!drag) {
      const ha = hitAtom(sx, sy),
        hb = ha ? null : hitBond(sx, sy);
      if (!hover || hover.a !== ha || hover.b !== hb) {
        hover = ha || hb ? { a: ha, b: hb } : null;
        queueDraw2D();
      }
      return;
    }
    if (drag.type === 'pan') {
      const dx = sx - drag.sx,
        dy = sy - drag.sy,
        c = Math.cos(view.r),
        s = Math.sin(view.r);
      view.x = drag.vx + dx * c + dy * s;
      view.y = drag.vy - dx * s + dy * c;
      queueDraw2D();
    } else if (drag.type === 'rotate') {
      view.r = drag.rotation + (sx - drag.sx) * 0.01;
      queueDraw2D();
    } else if (drag.type === 'chain') {
      updateChainDrag(drag, sx, sy);
    } else if (drag.type === 'move') {
      geomRevision++;
      if (!drag.pushed) rememberGestureUndo(drag);
      const [mx, my] = toM(sx, sy);
      drag.ha.x = mx + drag.ox;
      drag.ha.y = my + drag.oy;
      updateRingCenters();
      queueDraw2D();
    } else {
      drag.cur = [sx, sy];
      if (Math.hypot(sx - drag.sx, sy - drag.sy) > 6) drag.moved = true;
      if (drag.moved) queueDraw2D();
    }
  });
  c2.addEventListener('pointerup', e => {
    angleSnapReleased = e.shiftKey;
    const r = c2.getBoundingClientRect(),
      sx = e.clientX - r.left,
      sy = e.clientY - r.top;
    if (e.pointerType === 'touch' && touchPointers.has(e.pointerId)) {
      touchPointers.set(e.pointerId, { x: sx, y: sy });
      if (pinchGesture) {
        const endedPinch = pinchGesture.ids.includes(e.pointerId);
        if (endedPinch) updateTouchPinch();
        touchPointers.delete(e.pointerId);
        if (endedPinch) pinchGesture = null;
        hover = null;
        draw2D();
        return;
      }
      touchPointers.delete(e.pointerId);
    }
    if (!drag) return;
    const d = drag;
    drag = null;
    c2.classList.remove('is-rotating-view');
    if (d.type === 'move') {
      if (d.pushed) {
        clearManualStereoWedgesForAtomMove(d.ha.id);
        changed({ reindexStructure: false });
      }
    } else if (d.type === 'chain') {
      updateChainDrag(d, sx, sy);
      if (d.pushed) changed({ reindexStructure: false });
    } else if (d.type === 'tool') {
      d.moved = Math.hypot(sx - d.sx, sy - d.sy) > 6;
      onToolUp(d, sx, sy);
    }
    hover = null;
    draw2D();
  });
  const cancel2DPointer = e => {
    if (e && e.pointerType === 'touch') touchPointers.delete(e.pointerId);
    if (pinchGesture) {
      if (!e || pinchGesture.ids.includes(e.pointerId)) pinchGesture = null;
      hover = null;
      draw2D();
      return;
    }
    if (!drag) return;
    const moved = drag.type === 'move' && drag.pushed,
      movedAtomId = moved && drag.ha ? drag.ha.id : null,
      chainChanged = drag.type === 'chain' && drag.pushed;
    drag = null;
    hover = null;
    c2.classList.remove('is-rotating-view');
    if (chainChanged) changed({ reindexStructure: false });
    else if (moved) {
      clearManualStereoWedgesForAtomMove(movedAtomId);
      changed({ reindexStructure: false });
    }
    draw2D();
  };
  c2.addEventListener('pointercancel', cancel2DPointer);
  c2.addEventListener('lostpointercapture', cancel2DPointer);
  c2.addEventListener('pointerleave', () => {
    if (!drag && hover) {
      hover = null;
      draw2D();
    }
  });
  c2.addEventListener(
    'wheel',
    e => {
      e.preventDefault();
      const r = c2.getBoundingClientRect(),
        sx = e.clientX - r.left,
        sy = e.clientY - r.top;
      const f = Math.exp(-normalizedWheelDelta(e) * 0.0015);
      transformViewBetween(sx, sy, sx, sy, f);
      draw2D();
    },
    { passive: false }
  );

  /* ================= Visualizador 3D ================= */
  const c3 = $('#c3d'),
    g3 = c3.getContext('2d', { alpha: false }),
    c3Buffer = document.createElement('canvas'),
    g3b = c3Buffer.getContext('2d'),
    S3 = { w: 0, h: 0, dpr: 1 };
  const screen3DTarget = {
    canvas: c3,
    context: g3,
    buffer: c3Buffer,
    bufferContext: g3b,
    surface: null,
    w: 0,
    h: 0,
    dpr: 1
  };
  const V = {
    atoms: [],
    bonds: [],
    bondAngleTriplets: [],
    rad: 3,
    R: I3(),
    zoom: 1,
    px: 0,
    py: 0,
    style: 'bs',
    showH: true,
    labels: false,
    bg: 'dark',
    auto: false,
    showDipoles: false,
    showBondAngles: false,
    showSymmetryPlanes: false,
    symmetry: null,
    symmetryPlanes: [],
    potentialMode: false,
    potentialData: null,
    potScale: 15,
    potDielectric: 1,
    relaxing: false,
    vibrating: false,
    stereo: false
  };
  const viewer3DRenderer = createViewer3DRenderer(V, screen3DTarget);
  const { draw3Now, create3DRenderTarget, drawPotentialLegendOnCanvas } = viewer3DRenderer;
  let last3D = null,
    potentialBuildSerial = 0;
  let vibrationState = null,
    vibrationBase = null,
    vibrationBuildSerial = 0;
  /* Módulo interno: cargas parciais, nuvem e grade de potencial. */
  let potentialWorker = null,
    potentialWorkerUrl = null;
  function cancelPotentialWorker() {
    if (potentialWorker) {
      potentialWorker.terminate();
      potentialWorker = null;
    }
    if (potentialWorkerUrl) {
      URL.revokeObjectURL(potentialWorkerUrl);
      potentialWorkerUrl = null;
    }
  }
  function makePotentialWorker() {
    return createInlineWorker(POTENTIAL_WORKER_SOURCE);
  }
  function failPotentialBuild(serial, message) {
    if (serial !== potentialBuildSerial) return;
    cancelPotentialWorker();
    V.potentialData = null;
    V.potentialMode = false;
    $('#chkPotential').checked = false;
    $('#potentialControls').style.display = 'none';
    $('#potentialLegend').style.display = 'none';
    $('#info3d').textContent = message;
    toast(message);
    draw3();
  }
  function updatePotentialColors() {
    const data = V.potentialData;
    if (!data) return;
    $('#potMin').textContent = '−' + V.potScale;
    $('#potMax').textContent = '+' + V.potScale;
    $('#potScaleValue').textContent = '±' + V.potScale;
  }
  function schedulePotentialBuild() {
    cancelPotentialWorker();
    const model = last3D,
      serial = ++potentialBuildSerial;
    if (!model || !V.potentialMode) return;
    if (model.atoms.length > MAX_MEP_ATOMS) {
      failPotentialBuild(
        serial,
        'O mapa de potencial eletrostático está limitado a ' + MAX_MEP_ATOMS + ' átomos.'
      );
      return;
    }
    $('#info3d').textContent = 'Calculando cargas parciais e mapa MEP… 0%';
    const complete = result => {
      if (serial !== potentialBuildSerial || model !== last3D || !V.potentialMode) return;
      cancelPotentialWorker();
      V.potentialData = result;
      updatePotentialColors();
      const warning = result.unsupported.length ? ` · sem parâmetros: ${result.unsupported.join(', ')}` : '';
      $('#info3d').textContent = `MEP aproximado · PEOE–Gasteiger${warning}`;
      $('#potentialLegend').style.display = 'block';
      draw3();
    };
    try {
      const created = makePotentialWorker(),
        worker = created.worker;
      potentialWorker = worker;
      potentialWorkerUrl = created.url;
      worker.onmessage = e => {
        if (serial !== potentialBuildSerial || model !== last3D || !V.potentialMode) return;
        if (e.data.type === 'progress') {
          $('#info3d').textContent = 'Calculando cargas parciais e mapa MEP… ' + e.data.value + '%';
          return;
        }
        if (e.data.type === 'error') {
          failPotentialBuild(serial, e.data.message || 'Falha ao calcular o potencial eletrostático.');
          return;
        }
        if (e.data.type === 'result') complete(e.data.result);
      };
      worker.onerror = e => {
        e.preventDefault();
        console.error(e.message);
        failPotentialBuild(serial, 'Falha no cálculo do potencial eletrostático.');
      };
      worker.postMessage(model);
    } catch (err) {
      cancelPotentialWorker();
      console.error(err);
      failPotentialBuild(serial, 'Não foi possível iniciar o cálculo do MEP em segundo plano.');
    }
  }
  function setPotentialMode(enabled) {
    V.potentialMode = !!enabled;
    $('#potentialControls').style.display = V.potentialMode ? 'inline-flex' : 'none';
    $('#potentialLegend').style.display = V.potentialMode && V.potentialData ? 'block' : 'none';
    if (V.potentialMode) {
      if (V.potentialData) {
        updatePotentialColors();
        draw3();
      } else schedulePotentialBuild();
    } else {
      potentialBuildSerial++;
      cancelPotentialWorker();
      draw3();
    }
  }
  function setMol3(m) {
    if (V.vibrating) stopVibrations(false);
    cancelPotentialWorker();
    last3D = m;
    $('#btnRelax3D').disabled = !m;
    setVibrationControlsDisabled(!m);
    V.potentialData = null;
    potentialBuildSerial++;
    updateSymmetry(m);
    if (!m) {
      V.atoms = [];
      V.bonds = [];
      V.bondAngleTriplets = [];
      V.potentialMode = false;
      $('#chkPotential').checked = false;
      $('#potentialControls').style.display = 'none';
      $('#potentialLegend').style.display = 'none';
      draw3();
      return;
    }
    V.atoms = m.atoms;
    V.bonds = m.bonds;
    V.bondAngleTriplets = V.showBondAngles ? buildBondAngleTriplets(m.atoms, m.bonds) : [];
    let r = 0;
    for (const a of m.atoms) r = Math.max(r, Math.hypot(a.x, a.y, a.z) + (EL[a.el] || { rv: 1.7 }).rv);
    V.rad = Math.max(r, 2.5);
    draw3();
    if (V.potentialMode) schedulePotentialBuild();
  }
  // Simetria da geometria 3D: grupo pontual (legenda) e planos de simetria finitos, como
  // retângulos que cobrem a molécula, em coordenadas da molécula: centro, normal, eixos
  // u e v no plano e limites ao longo deles.
  function updateSymmetry(m) {
    V.symmetry = m ? symmetryOf(m.atoms) : null;
    V.symmetryPlanes = V.symmetry
      ? V.symmetry.mirrors.map(n => symmetryPlane(m.atoms, V.symmetry.center, n))
      : [];
    const available = V.symmetryPlanes.length > 0;
    $('#chkSymmetryPlanes').disabled = !available;
    $('#lblSymmetryPlanes').title = available
      ? 'Mostrar os planos de simetria da molécula (' + V.symmetryPlanes.length + ')'
      : V.symmetry && V.symmetry.group.includes('∞')
        ? 'A molécula tem infinitos planos de simetria'
        : 'A molécula não tem planos de simetria';
  }
  function symmetryPlane(atoms, center, n) {
    const rel = atoms.map(a => [a.x - center[0], a.y - center[1], a.z - center[2]]);
    // Primeiro eixo do retângulo: a direção, no plano, do átomo mais afastado da normal.
    let u = null,
      best = -1;
    for (const p of rel) {
      const along = dot3(p, n),
        inPlane = [p[0] - along * n[0], p[1] - along * n[1], p[2] - along * n[2]],
        size = Math.hypot(...inPlane);
      if (size > best) {
        best = size;
        u = inPlane;
      }
    }
    if (best < 1e-6) u = Math.abs(n[0]) < 0.9 ? cross3(n, [1, 0, 0]) : cross3(n, [0, 1, 0]);
    const ul = Math.hypot(...u);
    u = u.map(x => x / ul);
    const v = cross3(n, u);
    const pad = 0.9;
    let u0 = -pad,
      u1 = pad,
      v0 = -pad,
      v1 = pad;
    for (const p of rel) {
      const pu = dot3(p, u),
        pv = dot3(p, v);
      u0 = Math.min(u0, pu - pad);
      u1 = Math.max(u1, pu + pad);
      v0 = Math.min(v0, pv - pad);
      v1 = Math.max(v1, pv + pad);
    }
    return { center, n, u, v, u0, u1, v0, v1 };
  }
  function setMol3Preview(m) {
    cancelPotentialWorker();
    V.atoms = m.atoms;
    V.bonds = m.bonds;
    V.bondAngleTriplets = V.showBondAngles ? buildBondAngleTriplets(m.atoms, m.bonds) : [];
    V.potentialData = null;
    potentialBuildSerial++;
    if (V.potentialMode) $('#potentialLegend').style.display = 'none';
    let r = 0;
    for (const a of m.atoms) r = Math.max(r, Math.hypot(a.x, a.y, a.z) + (EL[a.el] || { rv: 1.7 }).rv);
    V.rad = Math.max(r, 2.5);
    draw3();
  }

  function stopVibrations(restore = true) {
    if (!V.vibrating && !vibrationBase && !vibrationState) return;
    const base = vibrationBase;
    vibrationBuildSerial++;
    if (activeCalculation && activeCalculation.kind === 'vibrations')
      cancelActiveCalculation('Vibrações interrompidas.');
    vibrationState = null;
    vibrationBase = null;
    V.vibrating = false;
    setVibrationMode('off');
    $('#chkPotential').disabled = false;
    setRelaxing(false);
    if (restore && base) {
      setMol3(base);
      if (!V.potentialMode) $('#info3d').textContent = 'Geometria base restaurada';
    }
  }
  let calculationWorker = null,
    calculationWorkerUrl = null,
    activeCalculation = null,
    calculationJobId = 0;
  function createCalculationWorker() {
    return createInlineWorker(CALCULATION_WORKER_SOURCE);
  }
  function ensureCalculationWorker() {
    if (calculationWorker) return calculationWorker;
    if (typeof Worker === 'undefined') throw new Error('Este navegador não oferece trabalhadores locais.');
    const created = createCalculationWorker();
    const worker = created.worker,
      url = created.url;
    calculationWorker = worker;
    calculationWorkerUrl = url;
    worker.onerror = event => {
      event.preventDefault();
      const task = activeCalculation && activeCalculation.worker === worker ? activeCalculation : null;
      if (task) activeCalculation = null;
      worker.terminate();
      if (calculationWorker === worker) {
        calculationWorker = null;
        calculationWorkerUrl = null;
      }
      URL.revokeObjectURL(url);
      if (task) task.reject(new Error('O cálculo local falhou.'));
    };
    return worker;
  }
  function cancelActiveCalculation(reason = 'Cálculo cancelado.') {
    const task = activeCalculation;
    if (!task) return;
    activeCalculation = null;
    task.cancelled = true;
    if (task.worker) {
      try {
        task.worker.postMessage({ type: 'cancel', id: task.id });
      } catch (_) {
        /* um worker encerrado não precisa do aviso de cancelamento */
      }
    }
    task.reject(Object.assign(new Error(reason), { cancelled: true }));
  }
  function runLocalCalculation(kind, payload, handlers = {}) {
    cancelActiveCalculation('Cálculo substituído por uma operação mais recente.');
    const id = ++calculationJobId;
    let worker;
    try {
      worker = ensureCalculationWorker();
    } catch (error) {
      return Promise.reject(error);
    }
    return new Promise((resolve, reject) => {
      const task = { id, kind, worker, payload, handlers, resolve, reject, cancelled: false };
      activeCalculation = task;
      worker.onmessage = event => {
        const data = event.data;
        if (activeCalculation !== task || data.id !== id) return;
        if (data.type === 'progress') {
          if (handlers.onProgress) handlers.onProgress(data.value);
          return;
        }
        if (data.type === 'preview') {
          if (handlers.onPreview) handlers.onPreview(data.model, data.progress);
          return;
        }
        activeCalculation = null;
        if (data.type === 'error') reject(new Error(data.message || 'Falha no cálculo local.'));
        else if (data.type === 'result') resolve(data.result);
      };
      try {
        worker.postMessage({ type: 'run', id, kind, payload });
      } catch (error) {
        if (activeCalculation === task) activeCalculation = null;
        reject(error);
      }
    });
  }
  function disposeCalculationWorker() {
    cancelActiveCalculation('A página foi fechada.');
    if (calculationWorker) calculationWorker.terminate();
    if (calculationWorkerUrl) URL.revokeObjectURL(calculationWorkerUrl);
    calculationWorker = null;
    calculationWorkerUrl = null;
  }
  window.addEventListener('pagehide', disposeCalculationWorker);
  function setAllModesFrame(s, elapsed) {
    const dim = s.base.atoms.length * 3,
      sum = new Float32Array(dim),
      amp = 0.12;
    for (let m = 0; m < s.modes.length; m++) {
      const mode = s.modes[m],
        phase = 2 * Math.PI * (0.8 + 1.8 * mode.freq) * elapsed + m * 2.399963229728653,
        factor = amp * Math.sin(phase),
        disp = mode.disp;
      for (let k = 0; k < dim; k++) sum[k] += factor * disp[k];
    }
    let maxAtom = 0;
    for (let i = 0; i < s.base.atoms.length; i++)
      maxAtom = Math.max(maxAtom, Math.hypot(sum[3 * i], sum[3 * i + 1], sum[3 * i + 2]));
    const scale = maxAtom > 0.32 ? 0.32 / maxAtom : 1;
    V.atoms = s.base.atoms.map((a, i) => ({
      el: a.el,
      q: a.q || 0,
      x: a.x + scale * sum[3 * i],
      y: a.y + scale * sum[3 * i + 1],
      z: a.z + scale * sum[3 * i + 2]
    }));
    V.bonds = s.base.bonds;
  }
  function updateVibrationFrame(now) {
    const s = vibrationState;
    if (!s || !V.vibrating) return false;
    const elapsed = (now - s.start) / 1000,
      allModes = vibrationMode === 'all';
    let modeIndex = -1;
    if (allModes) {
      setAllModesFrame(s, elapsed);
      if (s.lastMode !== -2) {
        $('#info3d').textContent =
          'Superposição: todos os ' + s.modes.length + ' modos · harmônicos aproximados';
        s.lastMode = -2;
      }
    } else {
      const duration = 1600;
      modeIndex = Math.floor((elapsed * 1000) / duration) % s.modes.length;
      const local = ((elapsed * 1000) % duration) / 1000,
        mode = s.modes[modeIndex];
      const amp = 0.28,
        phase = 2 * Math.PI * (0.8 + 1.8 * mode.freq) * local,
        factor = amp * Math.sin(phase);
      V.atoms = s.base.atoms.map((a, i) => ({
        el: a.el,
        q: a.q || 0,
        x: a.x + factor * mode.disp[3 * i],
        y: a.y + factor * mode.disp[3 * i + 1],
        z: a.z + factor * mode.disp[3 * i + 2]
      }));
      if (modeIndex !== s.lastMode) {
        $('#info3d').textContent =
          'Modo vibracional ' + (modeIndex + 1) + ' / ' + s.modes.length + ' · harmônico aproximado';
        s.lastMode = modeIndex;
      }
    }
    V.bonds = s.base.bonds;
    return true;
  }
  async function startVibrations() {
    if (!last3D) return;
    if (geometryTaskStatus !== 'idle') {
      setVibrationMode('off');
      return toast('Aguarde o cálculo da geometria 3D.');
    }
    if (V.vibrating) stopVibrations(true);
    const base = last3D;
    cancelActiveCalculation('Cálculo substituído pelo cálculo dos modos vibracionais.');
    latest3DRun++;
    geometryTaskStatus = 'idle';
    const serial = ++vibrationBuildSerial;
    vibrationBase = base;
    V.vibrating = true;
    $('#chkPotential').disabled = true;
    cancelPotentialWorker();
    V.potentialData = null;
    potentialBuildSerial++;
    if (V.potentialMode) $('#potentialLegend').style.display = 'none';
    draw3();
    $('#info3d').textContent = 'Calculando modos vibracionais…';
    try {
      const modes = await runLocalCalculation(
        'vibrations',
        { model: base },
        { onProgress: p => ($('#info3d').textContent = 'Calculando modos vibracionais… ' + p + '%') }
      );
      if (serial !== vibrationBuildSerial || !V.vibrating) return;
      if (!modes || !modes.length) {
        stopVibrations(true);
        toast('Não foram encontrados modos vibracionais internos.');
        return;
      }
      vibrationState = { base, modes, start: performance.now(), lastMode: -1 };
      if (!raf) {
        lastAutoFrame = 0;
        loop();
      }
    } catch (err) {
      if (err.cancelled || serial !== vibrationBuildSerial || !V.vibrating) return;
      console.error(err);
      stopVibrations(true);
      toast(err.message || 'Falha ao calcular os modos vibracionais.');
    }
  }
  function restartVibrationFrame() {
    if (!vibrationState || !V.vibrating) return;
    vibrationState.start = performance.now();
    vibrationState.lastMode = -1;
    updateVibrationFrame(vibrationState.start);
    draw3();
  }

  function draw3(highQualityExport = false, target = screen3DTarget) {
    if (target === screen3DTarget) {
      queueDraw3();
      return;
    }
    draw3Now(highQualityExport, target);
  }
  const ptrs = new Map();
  const MAX_3D_FPS = 60,
    MIN_3D_FRAME_MS = 1000 / MAX_3D_FPS;
  let lastPinch = null,
    draw3Queued = 0,
    last3DScreenFrame = 0;
  function screen3DFrameReady(now) {
    return !last3DScreenFrame || now - last3DScreenFrame >= MIN_3D_FRAME_MS - 1.5;
  }
  function queueDraw3() {
    if (draw3Queued) return;
    const draw = now => {
      if (!screen3DFrameReady(now)) {
        draw3Queued = requestAnimationFrame(draw);
        return;
      }
      draw3Queued = 0;
      last3DScreenFrame = now;
      draw3Now(false, screen3DTarget);
    };
    draw3Queued = requestAnimationFrame(draw);
  }
  c3.addEventListener('contextmenu', e => e.preventDefault());
  c3.addEventListener('pointerdown', e => {
    c3.setPointerCapture(e.pointerId);
    ptrs.set(e.pointerId, { x: e.clientX, y: e.clientY, btn: e.button, sh: e.shiftKey });
    lastPinch = null;
  });
  c3.addEventListener('pointermove', e => {
    const p = ptrs.get(e.pointerId);
    if (!p) return;
    const dx = e.clientX - p.x,
      dy = e.clientY - p.y;
    p.x = e.clientX;
    p.y = e.clientY;
    if (ptrs.size === 2) {
      const [q1, q2] = [...ptrs.values()],
        d = Math.hypot(q1.x - q2.x, q1.y - q2.y),
        cx = (q1.x + q2.x) / 2,
        cy = (q1.y + q2.y) / 2;
      if (lastPinch) {
        V.zoom = Math.max(0.2, Math.min(10, (V.zoom * d) / lastPinch.d));
        V.px += cx - lastPinch.cx;
        V.py += cy - lastPinch.cy;
      }
      lastPinch = { d, cx, cy };
      queueDraw3();
      return;
    }
    if (p.btn === 2 || p.btn === 1 || p.sh) {
      V.px += dx;
      V.py += dy;
    } else V.R = orth(mul(rot3(dx * 0.01, dy * 0.01), V.R));
    queueDraw3();
  });
  const endP = e => {
    ptrs.delete(e.pointerId);
    lastPinch = null;
  };
  c3.addEventListener('pointerup', endP);
  c3.addEventListener('pointercancel', endP);
  c3.addEventListener('lostpointercapture', endP);
  c3.addEventListener(
    'wheel',
    e => {
      e.preventDefault();
      V.zoom = Math.max(0.2, Math.min(10, V.zoom * Math.exp(-normalizedWheelDelta(e) * 0.0015)));
      queueDraw3();
    },
    { passive: false }
  );
  c3.addEventListener('dblclick', () => {
    V.R = I3();
    V.zoom = 1;
    V.px = V.py = 0;
    draw3();
  });
  c3.addEventListener('keydown', event => {
    if (event.altKey || event.ctrlKey || event.metaKey) return;
    let handled = true;
    if (event.key === 'Home') {
      V.R = I3();
      V.zoom = 1;
      V.px = V.py = 0;
      $('#keyboardStatus3d').textContent = 'Vista 3D reiniciada.';
    } else if (event.key.startsWith('Arrow')) {
      const step = 24;
      if (event.shiftKey) {
        if (event.key === 'ArrowLeft') V.px -= step;
        else if (event.key === 'ArrowRight') V.px += step;
        else if (event.key === 'ArrowUp') V.py -= step;
        else V.py += step;
        $('#keyboardStatus3d').textContent = 'Vista 3D deslocada.';
      } else {
        const angle = 0.12,
          ax = event.key === 'ArrowLeft' ? -angle : event.key === 'ArrowRight' ? angle : 0,
          ay = event.key === 'ArrowUp' ? -angle : event.key === 'ArrowDown' ? angle : 0;
        V.R = orth(mul(rot3(ax, ay), V.R));
        $('#keyboardStatus3d').textContent = 'Molécula 3D girada.';
      }
    } else if (event.key === '+' || event.key === '=' || event.key === 'Add') {
      V.zoom = Math.min(10, V.zoom * 1.15);
      $('#keyboardStatus3d').textContent = 'Zoom aumentado.';
    } else if (event.key === '-' || event.key === 'Subtract') {
      V.zoom = Math.max(0.2, V.zoom / 1.15);
      $('#keyboardStatus3d').textContent = 'Zoom reduzido.';
    } else handled = false;
    if (handled) {
      event.preventDefault();
      draw3();
    }
  });
  let raf = 0,
    lastAutoFrame = 0;
  function loop(now = performance.now()) {
    raf = 0;
    const rotating = V.auto && !V.relaxing,
      vibrating = V.vibrating && !!vibrationState;
    if (!rotating && !vibrating) {
      lastAutoFrame = 0;
      return;
    }
    if (screen3DFrameReady(now)) {
      let shouldDraw = false;
      // A rotação e as vibrações compartilham o limite de 60 quadros por segundo.
      if (rotating) {
        const dt = lastAutoFrame ? Math.min(50, now - lastAutoFrame) : MIN_3D_FRAME_MS;
        V.R = orth(mul(rot3(0.00072 * dt, 0), V.R));
        lastAutoFrame = now;
        shouldDraw = true;
      }
      if (vibrating) shouldDraw = updateVibrationFrame(now) || shouldDraw;
      if (shouldDraw) {
        last3DScreenFrame = now;
        draw3Now(false, screen3DTarget);
      }
    }
    if ((V.auto && !V.relaxing) || (V.vibrating && vibrationState)) raf = requestAnimationFrame(loop);
  }

  /* ================= Geometria 3D ================= */
  let t3 = 0,
    tRelax3D = 0,
    autoRotationAfterRelax = null;
  function setRelaxing(active) {
    if (active) {
      if (autoRotationAfterRelax === null) autoRotationAfterRelax = V.auto;
      V.relaxing = true;
      V.auto = false;
      if (raf) cancelAnimationFrame(raf);
      raf = 0;
      lastAutoFrame = 0;
    } else {
      V.relaxing = false;
      if (autoRotationAfterRelax !== null) {
        V.auto = autoRotationAfterRelax;
        autoRotationAfterRelax = null;
      }
      if (V.auto && !raf) {
        lastAutoFrame = 0;
        loop();
      }
    }
  }
  function schedule3D() {
    clearTimeout(t3);
    t3 = 0;
    clearTimeout(tRelax3D);
    tRelax3D = 0;
    cancelActiveCalculation('Cálculo geométrico substituído.');
    if (V.relaxing) setRelaxing(false);
    latest3DRun++;
    geometryTaskStatus = 'scheduled';
    $('#btnRelax3D').disabled = true;
    setVibrationControlsDisabled(true);
    $('#info3d').textContent = 'Calculando 3D…';
    t3 = setTimeout(() => run3D(false), 220);
  }
  // Grupo pontual da geometria mostrada, em notação de Schoenflies (C₂ᵥ: "C" e o índice "2v").
  function appendPointGroup(target, group) {
    if (!group) return;
    const symbol = document.createElement('span'),
      index = document.createElement('sub');
    symbol.title = 'Grupo pontual da geometria 3D mostrada';
    symbol.append(group[0]);
    index.textContent = group.slice(1);
    symbol.append(index);
    target.append((target.textContent ? ' · ' : '') + 'simetria ', symbol);
  }
  let latest3DRun = 0;
  async function run3D(relax = false) {
    const runId = ++latest3DRun,
      revision = geomRevision;
    geometryTaskStatus = 'running';
    setRelaxing(relax);
    if (relax) {
      setVibrationControlsDisabled(true);
    }
    try {
      const stereoWedges = stereoWedgeMap(),
        atoms = mol.atoms.map(a => ({ ...a, stereo: a.stereo ? { ...a.stereo } : null })),
        atomById = new Map(atoms.map(a => [a.id, a]));
      for (const [bondId, wedge] of stereoWedges) {
        const bond = mol.bonds.find(b => b.id === bondId),
          center = atomById.get(wedge.center);
        if (bond && center && center.stereo) {
          center.stereo.wedgeRef = bond.a === center.id ? bond.b : bond.a;
          center.stereo.wedgeSign = wedge.style === 'solid' ? 1 : -1;
        }
      }
      const model = { atoms, bonds: mol.bonds.map(b => ({ ...b })) };
      const seed = relax ? last3D : null,
        m = await Geometry3D.build(model, relax, seed, {
          onPreview: (preview, progress) => {
            if (runId !== latest3DRun || revision !== geomRevision) return;
            setMol3Preview(preview);
            $('#info3d').textContent =
              'Relaxando geometria 3D… ' +
              progress +
              '%' +
              (V.potentialMode ? ' · MEP recalculado ao final' : '');
          }
        });
      if (runId !== latest3DRun) return;
      if (revision !== geomRevision) {
        setRelaxing(false);
        if (last3D) setMol3(last3D);
        else $('#btnRelax3D').disabled = true;
        return;
      }
      setRelaxing(false);
      setMol3(m);
      const summary = m && relax ? 'relaxada' : '';
      $('#info3d').replaceChildren(summary);
      if (m && V.symmetry) appendPointGroup($('#info3d'), V.symmetry.group);
    } catch (err) {
      if (err.cancelled || runId !== latest3DRun) return;
      setRelaxing(false);
      console.error(err);
      if (!relax) setMol3(null);
      else {
        $('#btnRelax3D').disabled = !last3D;
        setVibrationControlsDisabled(!last3D);
      }
      const msg = (err && err.message) || 'Erro ao gerar 3D';
      $('#info3d').textContent = msg;
      toast(msg);
    } finally {
      if (runId === latest3DRun) geometryTaskStatus = 'idle';
    }
  }

  /* ================= Carregar estruturas ================= */
  /* Módulo interno: importação de SMILES e validação do grafo. */
  function parseSMILES(s) {
    return parseSMILESCore(s, normalizeNonStereogenicTetrahedralMarks);
  }
  const MoleculeIO = Object.freeze({
    parseSMILES,
    validateGraph
  });
  function loadGraph(g, metadata = null) {
    MoleculeIO.validateGraph(g);
    pushUndo();
    V.R = I3();
    V.zoom = 1;
    V.px = V.py = 0;
    mol = { atoms: [], bonds: [], nid: 1 };
    const ids = g.atoms.map(a => {
      const q = a.q || 0;
      const t = {
        id: mol.nid++,
        el: a.el,
        x: a.x,
        y: a.y,
        q,
        qManual: !!a.qManual || (!a.qAuto && q !== 0),
        qAuto: !!a.qAuto,
        stereo: null
      };
      if (Number.isInteger(a.hx)) t.hExplicit = a.hx;
      mol.atoms.push(t);
      return t.id;
    });
    g.atoms.forEach((a, i) => {
      if (a.stereo)
        mol.atoms[i].stereo = {
          parity: a.stereo.parity,
          refs: a.stereo.refs.map(r => (r === null ? null : ids[r]))
        };
    });
    for (const b of g.bonds) {
      const t = { id: mol.nid++, a: ids[b.a], b: ids[b.b], o: b.o };
      if (b.dir) {
        t.dir = b.dir;
        t.dirFrom = ids[b.dirFrom];
      }
      if (b.stereoStyle && ['solid', 'hashed'].includes(b.stereoStyle) && Number.isInteger(b.stereoFrom)) {
        t.stereoStyle = b.stereoStyle;
        t.stereoFrom = ids[b.stereoFrom];
      }
      mol.bonds.push(t);
    }
    changed({ refreshInfo: false });
    moleculeMetadata = metadata ? { ...metadata, signature: moleculeGraphSignature() } : null;
    updateInfo2D();
    view.r = 0;
    fitView();
    draw2D();
  }
  async function loadParsedSMILESGraph(g, metadata = null) {
    const taskId = ++layoutTaskId;
    layoutTaskStatus = 'running';
    cancelPending3DForLayout();
    let pos;
    try {
      pos = await runLocalCalculation('layout', { atoms: g.atoms, bonds: g.bonds });
    } catch (error) {
      if (taskId === layoutTaskId) layoutTaskStatus = 'idle';
      throw error;
    }
    if (taskId !== layoutTaskId) return;
    layoutTaskStatus = 'idle';
    loadGraph(
      {
        atoms: g.atoms.map((a, i) => ({
          el: a.el,
          q: a.q,
          hx: a.hx,
          stereo: a.stereo,
          x: pos[i].x,
          y: pos[i].y
        })),
        bonds: g.bonds
      },
      metadata
    );
  }
  async function loadSMILES(s, metadata = null) {
    if (typeof s !== 'string') throw new Error('O SMILES deve ser texto.');
    if (s.length > MAX_SEARCH_CHARS)
      throw new Error('A entrada excede o limite de ' + MAX_SEARCH_CHARS + ' caracteres.');
    return loadParsedSMILESGraph(MoleculeIO.parseSMILES(s), metadata);
  }
  async function cleanUp() {
    if (!mol.atoms.length) return;
    if (mol.atoms.length > MAX_LAYOUT_ATOMS)
      return toast('A reorganização 2D está limitada a ' + MAX_LAYOUT_ATOMS + ' átomos.');
    const idx = new Map(mol.atoms.map((a, i) => [a.id, i]));
    const atoms = mol.atoms.map(({ el, q }) => ({ el, q })),
      bonds = mol.bonds.map(b => {
        const t = { a: idx.get(b.a), b: idx.get(b.b), o: b.o };
        if (b.dir) {
          t.dir = b.dir;
          t.dirFrom = idx.get(b.dirFrom);
        }
        return t;
      });
    const revision = geomRevision,
      taskId = ++layoutTaskId;
    layoutTaskStatus = 'running';
    cancelPending3DForLayout();
    let pos;
    try {
      pos = await runLocalCalculation('layout', { atoms, bonds });
    } catch (error) {
      if (taskId === layoutTaskId) layoutTaskStatus = 'idle';
      throw error;
    }
    if (revision !== geomRevision || taskId !== layoutTaskId) return;
    layoutTaskStatus = 'idle';
    pushUndo();
    mol.atoms.forEach((a, i) => {
      a.x = pos[i].x;
      a.y = pos[i].y;
    });
    clearManualStereoWedges();
    changed({ reindexStructure: false });
    fitView();
    draw2D();
  }

  function cancelPending3DForLayout() {
    if (V.relaxing) setRelaxing(false);
    clearTimeout(t3);
    t3 = 0;
    clearTimeout(tRelax3D);
    tRelax3D = 0;
    latest3DRun++;
    geometryTaskStatus = 'idle';
  }

  /* ================= Busca ================= */
  function isSmilesTokenSequence(text) {
    const value = text.trim();
    if (!value) return false;
    for (let i = 0; i < value.length;) {
      const c = value[i];
      if (c === '[') {
        const end = value.indexOf(']', i + 1);
        if (end < 0) return true;
        i = end + 1;
        continue;
      }
      if (value.startsWith('Cl', i) || value.startsWith('Br', i)) {
        i += 2;
        continue;
      }
      if ('BCNOPSFIbcnops'.includes(c) || /[0-9]/.test(c) || '%-=#:()./\\@+'.includes(c)) {
        i++;
        continue;
      }
      return false;
    }
    return true;
  }
  const searchNames = [
    ...new Set([
      ...LIB.flatMap(m => m[0]),
      ...LIB_ALIASES.flatMap(([aliases]) => aliases),
      ...Object.values(NAME_TO_IUPAC)
    ])
  ];
  $('#molList').innerHTML = searchNames.map(name => `<option value="${escapeMarkup(name)}">`).join('');
  let searchSerial = 0;
  async function searchMol(q) {
    if (q.length > MAX_SEARCH_CHARS) {
      toast('A busca excede o limite de ' + MAX_SEARCH_CHARS + ' caracteres.');
      return;
    }
    const nq = norm(q);
    if (!nq) return;
    const serial = ++searchSerial,
      superseded = () => serial !== searchSerial;
    const iupac = m => norm(NAME_TO_IUPAC[norm(m[0][0])] || '');
    const hit = LIB.find(m => m[0].some(x => norm(x) === nq)) || LIB.find(m => iupac(m) === nq);
    if (hit) {
      const name = hit[0][0],
        iupac = NAME_TO_IUPAC[norm(name)] || '';
      loadSMILES(hit[1], { name, iupac }).catch(e => {
        if (!e.cancelled) toast('Não foi possível carregar a molécula (' + e.message + ')');
      });
      return;
    }
    const mappedIUPAC = NAME_TO_IUPAC[nq];
    if (mappedIUPAC) {
      let mappedGraph = null;
      try {
        mappedGraph = await parseIUPACNameInWorker(mappedIUPAC);
      } catch (error) {
        mappedGraph = null;
      }
      if (superseded()) return;
      if (mappedGraph) {
        loadNamedGraph(mappedGraph, { name: q.trim(), iupac: mappedIUPAC, source: 'parsed-name' }).catch(
          e => {
            if (!e.cancelled) toast('Não foi possível interpretar esse nome (' + e.message + ')');
          }
        );
        return;
      }
    }
    let named;
    try {
      named = await parseIUPACNameInWorker(q);
    } catch (error) {
      if (superseded() || error.cancelled) return;
      if (!error.refusal) console.error(error);
      toast('Nome IUPAC inválido: ' + error.message);
      return;
    }
    if (superseded()) return;
    if (named) {
      loadNamedGraph(named, { name: q.trim(), iupac: q.trim(), source: 'parsed-name' }).catch(e => {
        if (!e.cancelled) toast('Não foi possível interpretar esse nome (' + e.message + ')');
      });
      return;
    }
    let parsedSMILES = null,
      smilesError = null;
    try {
      parsedSMILES = MoleculeIO.parseSMILES(q);
    } catch (error) {
      smilesError = error;
    }
    if (parsedSMILES) {
      loadParsedSMILESGraph(parsedSMILES).catch(e => {
        if (!e.cancelled) toast('Não foi possível carregar esse SMILES (' + e.message + ')');
      });
      return;
    }
    const findPartial = match => LIB.find(m => m[0].some(x => match(norm(x))) || match(iupac(m)));
    const partialHit =
      nq.length >= 3
        ? findPartial(name => name.startsWith(nq)) || findPartial(name => name.includes(nq))
        : null;
    if (partialHit) {
      const name = partialHit[0][0],
        iupac = NAME_TO_IUPAC[norm(name)] || '';
      toast('Mostrando resultado aproximado: ' + name + '.');
      loadSMILES(partialHit[1], { name, iupac }).catch(e => {
        if (!e.cancelled) toast('Não foi possível carregar a molécula (' + e.message + ')');
      });
      return;
    }
    const partialAliasHit =
      nq.length >= 3
        ? LIB_ALIASES.find(([aliases, iupac]) => {
            const names = [...aliases, iupac].map(norm);
            return names.some(name => name.startsWith(nq)) || names.some(name => name.includes(nq));
          })
        : null;
    if (partialAliasHit) {
      const [aliases, iupac] = partialAliasHit,
        name = aliases[0];
      let aliasGraph = null;
      try {
        aliasGraph = await parseIUPACNameInWorker(iupac);
      } catch (error) {
        aliasGraph = null;
      }
      if (superseded()) return;
      if (aliasGraph) {
        toast('Mostrando resultado aproximado: ' + name + '.');
        loadNamedGraph(aliasGraph, { name, iupac, source: 'parsed-name' }).catch(e => {
          if (!e.cancelled) toast('Não foi possível interpretar esse nome (' + e.message + ')');
        });
        return;
      }
    }
    if (nq.length < 3) {
      toast('A busca parcial exige pelo menos 3 caracteres; nenhum resultado exato foi encontrado.');
      return;
    }
    if (isSmilesTokenSequence(q)) toast('SMILES inválido: ' + smilesError.message);
    else
      toast(
        '“' +
          q.trim() +
          '” não foi reconhecido como nome IUPAC nem como SMILES. Confira a raiz, os locantes e o sufixo do nome, ou informe um SMILES como CCO.'
      );
  }

  /* ================= Nome IUPAC ================= */
  /* A nomenclatura roda num worker próprio: dar nome a uma estrutura grande não trava o editor nem
   interrompe o cálculo 3D. Só um pedido de nome fica em andamento por vez. Se a estrutura mudar
   enquanto ele roda, o nome da estrutura atual é pedido quando ele terminar; e se o pedido já sem
   utilidade passar de NAME_RESTART_MS, o worker é recriado para não fazer o usuário esperar. */
  const NAME_RESTART_MS = 400,
    NAME_PENDING_NOTICE_MS = 200;
  window.addEventListener('pagehide', () => namingClient.dispose('A página foi fechada.'));
  /* Lê um nome IUPAC no worker: resolve com o grafo (ou null, se o nome não tem forma conhecida) e
   rejeita com a mensagem do leitor (error.refusal indica um nome inválido). */
  function parseIUPACNameInWorker(name) {
    return namingClient.request('parse', name);
  }
  /* O nome já conhecido da estrutura de assinatura `signature`: o dos metadados (biblioteca) ou o já
   calculado; undefined se ainda não foi calculado. */
  function knownIUPACName(signature) {
    const metadata = moleculeMetadata && moleculeMetadata.signature === signature ? moleculeMetadata : null;
    if (metadata && metadata.iupac && metadata.source !== 'parsed-name') return metadata.iupac;
    if (iupacNameCache && iupacNameCache.signature === signature) return iupacNameCache.name;
    return undefined;
  }
  /* O nome da estrutura atual (de assinatura `signature`): resolve com o nome, ou null quando não há
   nome no escopo do app; rejeita com error.cancelled se a estrutura mudar antes do cálculo. */
  function iupacNameFor(signature = moleculeGraphSignature()) {
    const known = knownIUPACName(signature);
    if (known !== undefined) return Promise.resolve(known);
    if (iupacNameJob && iupacNameJob.signature === signature) return iupacNameJob.promise;
    const previous = iupacNameJob,
      job = { signature, started: null, done: false };
    iupacNameJob = job;
    if (previous && previous.started !== null && !previous.done) {
      const wait = Math.max(0, previous.started + NAME_RESTART_MS - performance.now());
      setTimeout(() => {
        if (!previous.done && iupacNameJob !== previous) namingClient.restart('Cálculo do nome substituído.');
      }, wait);
    }
    job.promise = (previous ? previous.promise.catch(() => {}) : Promise.resolve())
      .then(() => {
        if (iupacNameJob !== job || moleculeGraphSignature() !== signature)
          throw Object.assign(new Error('A estrutura mudou.'), { cancelled: true });
        job.started = performance.now();
        return namingClient.request('name', { atoms: mol.atoms, bonds: mol.bonds });
      })
      .then(
        name => name || null,
        error => {
          if (error.cancelled) throw error;
          console.error(error);
          return null;
        }
      )
      .then(name => {
        iupacNameCache = { signature, name };
        return name;
      })
      .finally(() => {
        job.done = true;
        if (iupacNameJob === job) iupacNameJob = null;
      });
    job.promise.catch(() => {});
    return job.promise;
  }
  /* O nome mostrado sob a fórmula. Se ainda não é conhecido, é pedido ao worker e a informação é
   redesenhada quando ele chegar; o aviso "calculando" só aparece se a espera passar de
   NAME_PENDING_NOTICE_MS, para não piscar a cada edição. */
  function displayedIUPACName(signature) {
    const known = knownIUPACName(signature);
    if (known !== undefined) return { name: known || '', pending: false };
    iupacNameFor(signature).then(
      () => {
        if (moleculeGraphSignature() === signature) updateInfo2D();
      },
      () => {}
    );
    if (iupacNoticeSignature !== signature) {
      iupacNoticeSignature = signature;
      clearTimeout(iupacNoticeTimer);
      iupacNoticeTimer = setTimeout(() => {
        iupacNoticeTimer = 0;
        if (moleculeGraphSignature() === signature && knownIUPACName(signature) === undefined) updateInfo2D();
      }, NAME_PENDING_NOTICE_MS);
      return { name: '', pending: false };
    }
    return { name: '', pending: !iupacNoticeTimer };
  }
  async function loadNamedGraph(g, metadata) {
    const parseWarning = g.parseWarning || '';
    MoleculeIO.validateGraph(g);
    const taskId = ++layoutTaskId;
    layoutTaskStatus = 'running';
    cancelPending3DForLayout();
    let pos;
    try {
      pos = await runLocalCalculation('layout', { atoms: g.atoms, bonds: g.bonds });
    } catch (error) {
      if (taskId === layoutTaskId) layoutTaskStatus = 'idle';
      throw error;
    }
    if (taskId !== layoutTaskId) return;
    layoutTaskStatus = 'idle';
    loadGraph(
      { atoms: g.atoms.map((a, i) => ({ ...a, x: pos[i].x, y: pos[i].y })), bonds: g.bonds },
      metadata
    );
    if (parseWarning) toast(parseWarning);
  }

  /* ================= Interface ================= */
  function refreshUI() {
    const setPressed = (button, pressed) => {
      button.classList.toggle('on', pressed);
      button.setAttribute('aria-pressed', String(pressed));
    };
    $$('[data-tool]').forEach(b => setPressed(b, b.dataset.tool === tool));
    c2.classList.toggle('rotate-view-active', tool === 'rotate');
    c2.classList.toggle('chain-tool-active', tool === 'chain');
    $$('[data-order]').forEach(b =>
      setPressed(b, tool === 'draw' && bondStyle === 'normal' && +b.dataset.order === bondOrder)
    );
    $$('[data-bond-style]').forEach(b => setPressed(b, tool === 'draw' && bondStyle === b.dataset.bondStyle));
    $$('[data-el]').forEach(b => setPressed(b, tool === 'atom' && b.dataset.el === curEl));
    const moreElActive = tool === 'atom' && !['H', 'C', 'N', 'O'].includes(curEl);
    $('#moreElWrap').classList.toggle('on', moreElActive);
    $('#moreElSymbol').textContent = moreElActive ? curEl : '';
    $$('[data-ring]').forEach(b =>
      setPressed(
        b,
        tool === 'ring' &&
          ((b.dataset.ring === 'b' && ringSel.arom) ||
            (b.dataset.ring !== 'b' && !ringSel.custom && !ringSel.arom && +b.dataset.ring === ringSel.n))
      )
    );
    $('#ringMenu').value = '';
    $('#ringMenuWrap').classList.toggle(
      'on',
      tool === 'ring' && !ringSel.arom && (ringSel.custom || ringSel.n !== 6)
    );
  }
  $$('[data-tool]').forEach(
    b =>
      (b.onclick = () => {
        tool = b.dataset.tool;
        refreshUI();
      })
  );
  $$('[data-order]').forEach(
    b =>
      (b.onclick = () => {
        bondOrder = +b.dataset.order;
        bondStyle = 'normal';
        tool = 'draw';
        refreshUI();
      })
  );
  $$('[data-bond-style]').forEach(
    b =>
      (b.onclick = () => {
        bondStyle = b.dataset.bondStyle;
        bondOrder = 1;
        tool = 'draw';
        refreshUI();
      })
  );
  $$('[data-el]').forEach(
    b =>
      (b.onclick = () => {
        curEl = b.dataset.el;
        tool = 'atom';
        refreshUI();
      })
  );
  $$('[data-ring]').forEach(
    b =>
      (b.onclick = () => {
        const v = b.dataset.ring;
        ringSel = v === 'b' ? { n: 6, arom: true, custom: false } : { n: +v, arom: false, custom: false };
        tool = 'ring';
        refreshUI();
      })
  );
  $('#ringMenu').onchange = e => {
    const value = e.target.value;
    if (!value) return;
    if (value === 'custom') {
      $('#ringAtomCount').value = String(ringSel.custom ? ringSel.n : 8);
      $('#dlgCustomRing').showModal();
      $('#ringAtomCount').focus();
      return;
    }
    ringSel = { n: +value, arom: false, custom: false };
    tool = 'ring';
    refreshUI();
  };
  $('#dlgCustomRing').addEventListener('close', refreshUI);
  $('#btnUseCustomRing').onclick = () => {
    const input = $('#ringAtomCount'),
      n = input.valueAsNumber;
    if (!Number.isInteger(n) || n < 3 || n > MAX_LAYOUT_ATOMS) {
      toast('Informe um número inteiro de 3 a ' + MAX_LAYOUT_ATOMS + '.');
      input.focus();
      return;
    }
    ringSel = { n, arom: false, custom: true };
    tool = 'ring';
    $('#dlgCustomRing').close();
    refreshUI();
  };
  $('#btnExtras').onclick = () => {
    const button = $('#btnExtras'),
      panel = $('#extrasPanel'),
      open = panel.hidden;
    panel.hidden = !open;
    button.setAttribute('aria-expanded', String(open));
    button.classList.toggle('on', open);
  };
  document.addEventListener('pointerdown', event => {
    const button = $('#btnExtras'),
      panel = $('#extrasPanel');
    if (!panel.contains(event.target) && !button.contains(event.target)) {
      panel.hidden = true;
      button.setAttribute('aria-expanded', 'false');
      button.classList.remove('on');
    }
  });
  function set3DMenu(name, open) {
    const menus = {
      vibration: ['btnVibrationMenu', 'vibrationPanel'],
      view: ['btnViewMenu', 'viewPanel'],
      properties: ['btnPropertiesMenu', 'propertiesPanel']
    };
    for (const [key, [buttonId, panelId]] of Object.entries(menus)) {
      const active = key === name && open,
        button = $('#' + buttonId),
        panel = $('#' + panelId);
      panel.hidden = !active;
      button.setAttribute('aria-expanded', String(active));
      button.classList.toggle('on', active);
      if (key === 'view' && !active) {
        $('#styleOptions').hidden = true;
        $('#btnStyleMenu').setAttribute('aria-expanded', 'false');
      }
      if (key === 'vibration' && !active) {
        vibrationModeOptions.hidden = true;
        vibrationModeButton.setAttribute('aria-expanded', 'false');
      }
    }
  }
  $('#btnVibrationMenu').onclick = () => set3DMenu('vibration', $('#vibrationPanel').hidden);
  $('#btnViewMenu').onclick = () => set3DMenu('view', $('#viewPanel').hidden);
  $('#btnPropertiesMenu').onclick = () => set3DMenu('properties', $('#propertiesPanel').hidden);
  $$('.panel-switch-button').forEach(link =>
    link.addEventListener('click', event => {
      if (!window.matchMedia('(max-width:820px)').matches) return;
      event.preventDefault();
      document.body.classList.toggle('mobile-show-3d', link.getAttribute('href') === '#panel3d');
      scheduleCanvasResize();
    })
  );
  document.addEventListener('pointerdown', event => {
    if (!vibrationModeButton.contains(event.target) && !vibrationModeOptions.contains(event.target)) {
      vibrationModeOptions.hidden = true;
      vibrationModeButton.setAttribute('aria-expanded', 'false');
    }
    const styleButton = $('#btnStyleMenu'),
      styleOptions = $('#styleOptions');
    if (!styleButton.contains(event.target) && !styleOptions.contains(event.target)) {
      styleOptions.hidden = true;
      styleButton.setAttribute('aria-expanded', 'false');
    }
    const menuIds = [
      'vibrationPanel',
      'viewPanel',
      'propertiesPanel',
      'btnVibrationMenu',
      'btnViewMenu',
      'btnPropertiesMenu'
    ];
    if (!menuIds.some(id => $('#' + id).contains(event.target))) set3DMenu(null, false);
  });
  $('#moreEl').onchange = e => {
    if (e.target.value) {
      curEl = e.target.value;
      tool = 'atom';
      e.target.value = '';
      refreshUI();
    }
  };
  $('#btnUndo').onclick = undo;
  $('#btnRedo').onclick = redo;
  $('#btnClean').onclick = () =>
    cleanUp().catch(e => {
      if (!e.cancelled) toast('Não foi possível reorganizar o desenho (' + e.message + ')');
    });
  function copyTextFallback(text) {
    const area = document.createElement('textarea');
    area.value = text;
    area.setAttribute('readonly', '');
    area.style.cssText = 'position:fixed;left:-9999px;opacity:0';
    document.body.appendChild(area);
    area.select();
    area.setSelectionRange(0, text.length);
    let ok = false;
    try {
      ok = document.execCommand('copy');
    } finally {
      area.remove();
    }
    return ok;
  }
  function closeExtrasPanel() {
    const button = $('#btnExtras'),
      panel = $('#extrasPanel');
    panel.hidden = true;
    button.setAttribute('aria-expanded', 'false');
    button.classList.remove('on');
  }
  $('#btnIUPAC').onclick = async () => {
    closeExtrasPanel();
    if (!mol.atoms.length) {
      toast('Desenhe ou carregue uma estrutura primeiro.');
      return;
    }
    let name = null;
    try {
      name = await iupacNameFor();
    } catch (e) {
      toast(
        e.cancelled
          ? 'A estrutura mudou antes de o nome ficar pronto.'
          : 'Não foi possível gerar o nome IUPAC (' + (e.message || 'falha inesperada') + ').'
      );
      return;
    }
    if (!name) {
      toast('Não foi possível gerar um nome dentro do escopo local deste app.');
      return;
    }
    const onCopied = () => toast('Nome IUPAC copiado: ' + name);
    const onFailed = () => {
      if (copyTextFallback(name)) onCopied();
      else toast('Não foi possível copiar o nome IUPAC.');
    };
    if (navigator.clipboard && navigator.clipboard.writeText)
      navigator.clipboard.writeText(name).then(onCopied, onFailed);
    else onFailed();
  };
  $('#chkHexGrid').onchange = e => {
    showHexGrid = e.target.checked;
    draw2D();
  };
  $('#chkLonePairs').onchange = e => {
    showLonePairs = e.target.checked;
    draw2D();
  };
  $('#chkAutoCharge').onchange = e => {
    autoFormalCharges = e.target.checked;
    changed();
  };
  $('#btnClear').onclick = () => {
    if (!mol.atoms.length) return;
    pushUndo();
    mol = { atoms: [], bonds: [], nid: 1 };
    changed();
    view.r = 0;
    fitView();
    draw2D();
  };
  const STYLE_NAMES = { bs: 'Bolas e bastões', sticks: 'Bastões', sf: 'Esferas (CPK)', wire: 'Fios' };
  function syncStyleMenu() {
    $('#currentStyle').textContent = STYLE_NAMES[V.style];
    $$('[data-style-choice]').forEach(button =>
      button.setAttribute('aria-pressed', String(button.dataset.styleChoice === V.style))
    );
  }
  $('#btnStyleMenu').onclick = () => {
    const button = $('#btnStyleMenu'),
      panel = $('#styleOptions'),
      open = panel.hidden;
    panel.hidden = !open;
    button.setAttribute('aria-expanded', String(open));
  };
  $$('[data-style-choice]').forEach(
    button =>
      (button.onclick = () => {
        V.style = button.dataset.styleChoice;
        syncStyleMenu();
        $('#styleOptions').hidden = true;
        $('#btnStyleMenu').setAttribute('aria-expanded', 'false');
        draw3();
      })
  );
  syncStyleMenu();
  $('#btnStereo').onclick = () => {
    V.stereo = !V.stereo;
    $('#btnStereo').setAttribute('aria-pressed', String(V.stereo));
    if (!V.stereo) viewer3DRenderer.releaseStereoTargets(screen3DTarget);
    draw3();
  };
  $('#chkH').onchange = e => {
    V.showH = e.target.checked;
    draw3();
  };
  $('#chkLab').onchange = e => {
    V.labels = e.target.checked;
    draw3();
  };
  const BG_MODES = ['dark', 'light', 'gray'],
    BG_NAMES = { dark: 'escuro', light: 'claro', gray: 'cinza' };
  function syncBackgroundButton() {
    const button = $('#btnCycleBackground'),
      mode = V.bg,
      next = BG_MODES[(BG_MODES.indexOf(mode) + 1) % BG_MODES.length];
    const label = 'Fundo ' + BG_NAMES[mode] + '; clique para alternar para ' + BG_NAMES[next];
    button.dataset.bg = mode;
    button.title = label;
    button.setAttribute('aria-label', label);
  }
  $('#btnCycleBackground').onclick = () => {
    V.bg = BG_MODES[(BG_MODES.indexOf(V.bg) + 1) % BG_MODES.length];
    set3DMenu(null, false);
    syncBackgroundButton();
    draw3();
  };
  syncBackgroundButton();
  $('#chkAuto').onchange = e => {
    if (V.relaxing) {
      autoRotationAfterRelax = e.target.checked;
      V.auto = false;
      return;
    }
    V.auto = e.target.checked;
    if (V.auto && !raf) {
      lastAutoFrame = 0;
      loop();
    } else if (!V.auto) {
      lastAutoFrame = 0;
      draw3();
    }
  };
  $('#btnReset').onclick = () => {
    V.R = I3();
    V.zoom = 1;
    V.px = V.py = 0;
    draw3();
  };
  $('#chkPotential').onchange = e => {
    if (e.target.checked) {
      $('#chkDipoles').checked = false;
      V.showDipoles = false;
    }
    setPotentialMode(e.target.checked);
  };
  $('#chkDipoles').onchange = e => {
    V.showDipoles = e.target.checked;
    if (e.target.checked && $('#chkPotential').checked) {
      $('#chkPotential').checked = false;
      setPotentialMode(false);
    } else draw3();
  };
  $('#chkSymmetryPlanes').onchange = e => {
    V.showSymmetryPlanes = e.target.checked;
    draw3();
  };
  $('#chkAngles').onchange = e => {
    V.showBondAngles = e.target.checked;
    V.bondAngleTriplets = V.showBondAngles ? buildBondAngleTriplets(V.atoms, V.bonds) : [];
    draw3();
  };
  vibrationModeButton.onclick = () => {
    const open = vibrationModeOptions.hidden;
    vibrationModeOptions.hidden = !open;
    vibrationModeButton.setAttribute('aria-expanded', String(open));
  };
  $$('[data-vibration-mode]').forEach(
    button =>
      (button.onclick = () => {
        const mode = button.dataset.vibrationMode;
        setVibrationMode(mode);
        if (mode === 'off') {
          stopVibrations(true);
          return;
        }
        if (V.vibrating) {
          if (vibrationState) restartVibrationFrame();
          return;
        }
        startVibrations();
      })
  );
  syncVibrationMenu();
  setVibrationControlsDisabled(true);
  $('#potScale').oninput = e => {
    V.potScale = +e.target.value;
    updatePotentialColors();
    draw3();
  };
  $('#potDielectric').onchange = e => {
    V.potDielectric = +e.target.value;
    updatePotentialColors();
    draw3();
  };
  $('#btnRelax3D').onclick = () => {
    if (!last3D) return;
    if (V.vibrating) stopVibrations(true);
    clearTimeout(t3);
    t3 = 0;
    clearTimeout(tRelax3D);
    latest3DRun++;
    geometryTaskStatus = 'scheduled';
    setRelaxing(true);
    $('#btnRelax3D').disabled = true;
    $('#info3d').textContent = 'Relaxando geometria 3D (até 10 s)…';
    tRelax3D = setTimeout(() => {
      tRelax3D = 0;
      run3D(true);
    }, 20);
  };
  $('#searchForm').onsubmit = e => {
    e.preventDefault();
    const q = $('#search').value.trim();
    if (q) searchMol(q);
  };
  $$('dialog .close').forEach(b => (b.onclick = () => b.closest('dialog').close()));
  // Um clique fora da caixa (no fundo escurecido) fecha o diálogo, como o Esc. O clique só conta
  // se começar e terminar fora dela: selecionar texto e soltar o botão fora não fecha.
  const outsideDialog = (dialog, e) => {
    if (e.target !== dialog) return false;
    const r = dialog.getBoundingClientRect();
    return e.clientX < r.left || e.clientX > r.right || e.clientY < r.top || e.clientY > r.bottom;
  };
  $$('dialog').forEach(dialog => {
    let pressedOutside = false;
    dialog.addEventListener('pointerdown', e => (pressedOutside = outsideDialog(dialog, e)));
    dialog.addEventListener('click', e => {
      if (pressedOutside && outsideDialog(dialog, e)) dialog.close();
      pressedOutside = false;
    });
  });
  $('#btnCredits').onclick = () => $('#dlgCredits').showModal();
  function dl(name, data, type) {
    const b = data instanceof Blob ? data : new Blob([data], { type: type || 'text/plain' });
    const a = document.createElement('a');
    a.href = URL.createObjectURL(b);
    a.download = name;
    document.body.appendChild(a);
    a.click();
    setTimeout(() => {
      URL.revokeObjectURL(a.href);
      a.remove();
    }, 5000);
  }
  const svgNumber = value => (Number.isFinite(value) ? String(Math.round(value * 1000) / 1000) : '0');
  // Desenho da estrutura na vista atual, como função que monta o SVG de um recorte (em px da tela) na escala pedida.
  function create2DSvg() {
    if (!mol.atoms.length) throw new Error('Desenhe ou busque uma molécula antes de exportar.');
    const fs = labelFontSize(),
      parts = [];
    const line = (x1, y1, x2, y2, width) =>
      parts.push(
        '<line x1="' +
          svgNumber(x1) +
          '" y1="' +
          svgNumber(y1) +
          '" x2="' +
          svgNumber(x2) +
          '" y2="' +
          svgNumber(y2) +
          '" stroke="#222" stroke-width="' +
          svgNumber(width) +
          '" stroke-linecap="round"/>'
      );
    const stereoWedges = stereoWedgeMap();
    for (const b of mol.bonds) {
      for (const primitive of bondGeometry(b, fs, stereoWedges.get(b.id))) {
        if (primitive.type === 'fill') {
          const p = primitive.points;
          parts.push(
            '<path d="M ' +
              svgNumber(p[0][0]) +
              ' ' +
              svgNumber(p[0][1]) +
              ' L ' +
              svgNumber(p[1][0]) +
              ' ' +
              svgNumber(p[1][1]) +
              ' L ' +
              svgNumber(p[2][0]) +
              ' ' +
              svgNumber(p[2][1]) +
              ' Z" fill="#222"/>'
          );
        } else line(primitive.x1, primitive.y1, primitive.x2, primitive.y2, primitive.width);
      }
    }
    for (const atom of mol.atoms) {
      const [x, y] = toS(atom.x, atom.y);
      // Contornos em elementos à parte, por baixo: nem todo programa que abre SVG entende paint-order.
      const outline = `fill="#fff" stroke="#fff" stroke-width="${2 * LABEL_HALO}" stroke-linejoin="round"`,
        outlines = [],
        fills = [];
      const add = (color, element) => {
        outlines.push(element(outline));
        fills.push(element(`fill="${escapeMarkup(color)}"`));
      };
      for (const dot of lonePairDots(atom, x, y, fs))
        add(
          dot.color,
          paint =>
            `<circle cx="${svgNumber(dot.x)}" cy="${svgNumber(dot.y)}" r="${svgNumber(dot.r)}" ${paint}/>`
        );
      for (const run of hasLabel(atom) ? labelLayout(atom, x, y, fs) : []) {
        const anchor = run.align === 'center' ? 'middle' : run.align === 'left' ? 'start' : 'end';
        add(
          run.color,
          paint =>
            `<text x="${svgNumber(run.x)}" y="${svgNumber(run.y)}" ${paint} font-family="system-ui,sans-serif"` +
            ` font-size="${svgNumber(run.size)}" font-weight="600" text-anchor="${anchor}"` +
            ` dominant-baseline="central">${escapeMarkup(run.text)}</text>`
        );
      }
      parts.push(...outlines, ...fills);
    }
    return ({ x, y, width, height }, scale) => {
      const box = `x="${svgNumber(x)}" y="${svgNumber(y)}" width="${svgNumber(width)}" height="${svgNumber(height)}"`;
      return (
        `<svg xmlns="http://www.w3.org/2000/svg" width="${svgNumber(width * scale)}" height="${svgNumber(height * scale)}"` +
        ` viewBox="${[x, y, width, height].map(svgNumber).join(' ')}" role="img" aria-label="Estrutura molecular 2D">` +
        `<title>Estrutura molecular 2D</title><rect ${box} fill="#fff"/>${parts.join('')}</svg>`
      );
    };
  }
  // Margem branca em volta do conteúdo das imagens 2D exportadas.
  const EXPORT_MARGIN = 20;
  function export2DSize() {
    const width = Math.max(320, S2.w || 800),
      height = Math.max(240, S2.h || 600);
    return { width, height, scale: Math.max(1, Math.min(2, 4096 / Math.max(width, height))) };
  }
  function create2DSvgForExport() {
    const { width, height } = export2DSize();
    const saved = { w: S2.w, h: S2.h, s: view.s, x: view.x, y: view.y, r: view.r, pending: viewFitPending };
    S2.w = width;
    S2.h = height;
    try {
      fitView(true, false);
      return create2DSvg();
    } finally {
      S2.w = saved.w;
      S2.h = saved.h;
      view.s = saved.s;
      view.x = saved.x;
      view.y = saved.y;
      view.r = saved.r;
      viewFitPending = saved.pending;
    }
  }
  // Desenha em canvas a área inteira da exportação, de onde sai o retângulo ocupado pela estrutura.
  async function rasterize2D(renderSvg) {
    const { width, height, scale } = export2DSize(),
      svg = renderSvg({ x: 0, y: 0, width, height }, scale),
      url = URL.createObjectURL(new Blob([svg], { type: 'image/svg+xml;charset=utf-8' })),
      image = new Image();
    try {
      await new Promise((resolve, reject) => {
        image.onload = resolve;
        image.onerror = () => reject(new Error('Não foi possível renderizar a estrutura 2D.'));
        image.src = url;
      });
      const { canvas, context } = whiteCanvas(width * scale, height * scale);
      context.drawImage(image, 0, 0, canvas.width, canvas.height);
      return { canvas, ink: inkBounds(canvas), scale };
    } finally {
      URL.revokeObjectURL(url);
    }
  }
  function whiteCanvas(width, height) {
    const canvas = document.createElement('canvas');
    canvas.width = Math.ceil(width);
    canvas.height = Math.ceil(height);
    const context = canvas.getContext('2d', { alpha: false });
    if (!context) throw new Error('Não foi possível criar o canvas de exportação.');
    context.fillStyle = '#fff';
    context.fillRect(0, 0, canvas.width, canvas.height);
    return { canvas, context };
  }
  async function download2DSvg() {
    try {
      const renderSvg = create2DSvgForExport(),
        { ink, scale } = await rasterize2D(renderSvg),
        box = {
          x: ink.x / scale - EXPORT_MARGIN,
          y: ink.y / scale - EXPORT_MARGIN,
          width: ink.width / scale + 2 * EXPORT_MARGIN,
          height: ink.height / scale + 2 * EXPORT_MARGIN
        };
      dl('molecula-2d.svg', renderSvg(box, scale), 'image/svg+xml;charset=utf-8');
    } catch (error) {
      console.error(error);
      toast(error.message || 'Não foi possível exportar o SVG 2D.');
    }
  }
  function downloadCanvasPng(canvas, name) {
    try {
      canvas.toBlob(blob => {
        if (!blob) {
          toast('Não foi possível exportar a imagem PNG.');
          return;
        }
        dl(name, blob, 'image/png');
      }, 'image/png');
    } catch (error) {
      console.error(error);
      toast('Não foi possível exportar a imagem PNG.');
    }
  }
  /* Legenda do PNG 2D: o verbete do editor (#info2d) redesenhado em canvas. Os textos, as fontes e os tamanhos vêm do
     próprio verbete; as quebras de linha são refeitas para a largura da imagem. O aviso de valência fica de fora. */
  const CAPTION_COLUMN_GAP = 22,
    CAPTION_GAP = 24;
  // Caracteres de um elemento do verbete, cada um com o estilo do trecho a que pertence.
  function captionGlyphs(element) {
    const glyphs = [],
      walker = document.createTreeWalker(element, NodeFilter.SHOW_TEXT),
      color = element.matches('.entry-name,.entry-common') ? '#222' : '#4a4a4a';
    while (walker.nextNode()) {
      const parent = walker.currentNode.parentElement,
        css = getComputedStyle(parent),
        size = parseFloat(css.fontSize),
        baseSize = parseFloat(getComputedStyle(element).fontSize),
        style = {
          font: `${css.fontStyle} ${css.fontWeight} ${size}px ${css.fontFamily}`,
          color,
          dy: parent.tagName === 'SUB' ? baseSize * 0.2 : parent.tagName === 'SUP' ? -baseSize * 0.33 : 0
        };
      for (const char of walker.currentNode.data) glyphs.push({ char, style });
    }
    return glyphs;
  }
  // Trechos seguidos de mesmo estilo, com a largura de cada um.
  function captionRuns(context, glyphs) {
    const runs = [];
    for (const { char, style } of glyphs) {
      const run = runs[runs.length - 1];
      if (run && run.style === style) run.text += char;
      else runs.push({ text: char, style });
    }
    for (const run of runs) {
      context.font = run.style.font;
      run.width = context.measureText(run.text).width;
    }
    return { runs, width: runs.reduce((sum, run) => sum + run.width, 0) };
  }
  // Quebra depois de espaço ou hífen; um trecho maior que a linha quebra em qualquer ponto.
  function captionLines(context, glyphs, maxWidth) {
    const lines = [];
    let start = 0;
    while (start < glyphs.length) {
      let fit = start + 1,
        lastBreak = 0;
      while (fit < glyphs.length && captionRuns(context, glyphs.slice(start, fit + 1)).width <= maxWidth)
        fit++;
      if (fit < glyphs.length)
        for (let i = start + 1; i <= fit; i++) if (/[\s-]/.test(glyphs[i - 1].char)) lastBreak = i;
      const end = lastBreak || fit;
      lines.push(captionRuns(context, glyphs.slice(start, end)));
      start = end;
    }
    return lines;
  }
  function create2DCaption(width) {
    updateInfo2D();
    const info = $('#info2d');
    const context = document.createElement('canvas').getContext('2d'),
      maxWidth = width - 2 * EXPORT_MARGIN,
      rows = [],
      name = info.querySelector('.entry-name');
    if (name) {
      const size = parseFloat(getComputedStyle(name).fontSize);
      for (const line of captionLines(context, captionGlyphs(name), maxWidth))
        rows.push({ items: [line], width: line.width, height: size * 1.22 });
      rows[rows.length - 1].height += 3;
    }
    let metaRow = null;
    for (const element of info.querySelectorAll('.entry-meta > :not(.entry-warning)')) {
      for (const line of captionLines(context, captionGlyphs(element), maxWidth)) {
        if (metaRow && metaRow.width + CAPTION_COLUMN_GAP + line.width <= maxWidth) {
          metaRow.items.push(line);
          metaRow.width += CAPTION_COLUMN_GAP + line.width;
        } else rows.push((metaRow = { items: [line], width: line.width, height: 20 }));
      }
    }
    return {
      rows,
      width: Math.max(...rows.map(row => row.width)),
      height: rows.reduce((sum, row) => sum + row.height, 0)
    };
  }
  function draw2DCaption(context, caption, width, top) {
    context.textAlign = 'left';
    context.textBaseline = 'alphabetic';
    let y = top;
    for (const row of caption.rows) {
      let x = (width - row.width) / 2;
      for (const item of row.items) {
        for (const { text, style, width: runWidth } of item.runs) {
          context.font = style.font;
          context.fillStyle = style.color;
          context.fillText(text, x, y + row.height * 0.72 + style.dy);
          x += runWidth;
        }
        x += CAPTION_COLUMN_GAP;
      }
      y += row.height;
    }
  }
  // Retângulo ocupado pelo desenho (pixels que não são brancos).
  function inkBounds(canvas) {
    const { width, height } = canvas,
      pixels = new Uint32Array(canvas.getContext('2d').getImageData(0, 0, width, height).data.buffer);
    let left = width,
      right = -1,
      top = height,
      bottom = -1;
    for (let y = 0, i = 0; y < height; y++)
      for (let x = 0; x < width; x++, i++) {
        if (pixels[i] === 0xffffffff) continue;
        if (x < left) left = x;
        if (x > right) right = x;
        if (y < top) top = y;
        bottom = y;
      }
    return right < 0
      ? { x: 0, y: 0, width, height }
      : { x: left, y: top, width: right - left + 1, height: bottom - top + 1 };
  }
  // Recorta o branco em volta da estrutura; a legenda, se houver, fica logo abaixo, com as duas centradas.
  function crop2DImage({ canvas: drawing, ink, scale }, caption) {
    const margin = EXPORT_MARGIN * scale,
      captionTop = margin + ink.height + CAPTION_GAP * scale,
      contentWidth = caption ? Math.max(ink.width, caption.width * scale) : ink.width,
      contentBottom = caption ? captionTop + caption.height * scale : margin + ink.height,
      { canvas, context } = whiteCanvas(contentWidth + 2 * margin, contentBottom + margin),
      x = Math.round((canvas.width - ink.width) / 2);
    context.drawImage(drawing, ink.x, ink.y, ink.width, ink.height, x, margin, ink.width, ink.height);
    if (caption) {
      context.scale(scale, scale);
      draw2DCaption(context, caption, canvas.width / scale, captionTop / scale);
    }
    return canvas;
  }
  async function download2DPng({ withCaption = false } = {}) {
    try {
      let renderSvg = create2DSvgForExport(),
        caption = null;
      if (withCaption) {
        // O canvas não espera a fonte carregar: sem isso, o nome sairia na fonte reserva.
        const fonts = ['400 23px "Source Serif 4"', 'italic 400 23px "Source Serif 4"'];
        await Promise.all(fonts.map(font => document.fonts.load(font)));
        // Uma estrutura sem nome sai só com a fórmula e a massa, como no editor.
        await iupacNameFor(moleculeGraphSignature()).catch(() => {});
        renderSvg = create2DSvgForExport();
        caption = create2DCaption(export2DSize().width);
      }
      const image = crop2DImage(await rasterize2D(renderSvg), caption);
      downloadCanvasPng(image, caption ? 'molecula-2d-legenda.png' : 'molecula-2d.png');
    } catch (error) {
      console.error(error);
      toast(error.message || 'Não foi possível exportar o PNG 2D.');
    }
  }
  function downloadHighQuality3DPng(name) {
    if (geometryTaskStatus !== 'idle') {
      toast('Aguarde o cálculo da geometria 3D.');
      return;
    }
    if (!last3D) {
      toast('Nenhum modelo 3D disponível para exportar.');
      return;
    }
    let exportCanvas = null,
      renderError = null;
    const exportWidth = S3.w || 800,
      exportHeight = S3.h || 600,
      exportDpr = S3.dpr || window.devicePixelRatio || 1;
    const savedWidth = Math.max(1, Math.round(exportWidth * exportDpr)),
      savedHeight = Math.max(1, Math.round(exportHeight * exportDpr));
    const scale = Math.max(1, Math.min(2, MAX_3D_EXPORT_RASTER / Math.max(savedWidth, savedHeight, 1)));
    try {
      const target = create3DRenderTarget(
        savedWidth * scale,
        savedHeight * scale,
        exportWidth,
        exportHeight,
        exportDpr * scale
      );
      draw3(true, target);
      if (V.potentialMode && V.potentialData) drawPotentialLegendOnCanvas(target);
      exportCanvas = target.canvas;
    } catch (error) {
      renderError = error;
    }
    if (renderError) {
      console.error(renderError);
      toast('Não foi possível renderizar o PNG 3D em alta qualidade.');
      return;
    }
    downloadCanvasPng(exportCanvas, name);
  }
  function makeGifWorker() {
    return createInlineWorker(GIF_WORKER_SOURCE);
  }
  async function exportVibrationGif() {
    const button = $('#expGif'),
      status = $('#gifStatus');
    if (button.disabled) return;
    const model = last3D;
    if (!model) return toast('Nenhum modelo 3D disponível');
    if (V.relaxing) return toast('Aguarde o fim do relaxamento 3D.');
    if (geometryTaskStatus !== 'idle') return toast('Aguarde o cálculo da geometria 3D.');
    if (layoutTaskStatus !== 'idle') return toast('Aguarde o cálculo do layout 2D.');
    if (V.vibrating && !vibrationState) return toast('Aguarde o cálculo dos modos vibracionais.');
    if (V.vibrating && vibrationState.base !== model)
      return toast('A geometria 3D mudou; reinicie as vibrações antes de exportar.');
    const activeVibration = V.vibrating ? vibrationState : null,
      revision = geomRevision,
      runSerial = latest3DRun;
    const exportControls = [$('#expPng2'), $('#expPng2Caption'), $('#expSvg2'), $('#expPng3'), button];
    const exportControlStates = exportControls.map(control => control.disabled);
    const viewerControls = $('.panel-3d .viewer-controls'),
      viewerControlsWasInert = viewerControls.inert,
      viewerControlsWasLocked = viewerControls.classList.contains('gif-export-lock');
    const canvasPointerEvents = c3.style.pointerEvents,
      canvasTabIndex = c3.tabIndex;
    const saved = {
      atoms: V.atoms,
      bonds: V.bonds,
      bondAngleTriplets: V.bondAngleTriplets,
      rad: V.rad,
      R: V.R,
      zoom: V.zoom,
      px: V.px,
      py: V.py,
      auto: V.auto,
      showDipoles: V.showDipoles,
      showBondAngles: V.showBondAngles,
      potentialMode: V.potentialMode,
      potentialData: V.potentialData,
      potScale: V.potScale,
      potDielectric: V.potDielectric,
      relaxing: V.relaxing,
      vibrating: V.vibrating,
      vibrationState,
      vibrationBase,
      vibrationStart: vibrationState && vibrationState.start,
      potentialControls: $('#potentialControls').style.display,
      potentialLegend: $('#potentialLegend').style.display,
      potentialDisabled: $('#chkPotential').disabled,
      info: [...$('#info3d').childNodes].map(node => node.cloneNode(true)),
      s3w: S3.w || 800,
      s3h: S3.h || 600
    };
    const pendingPotential = saved.potentialMode && !saved.potentialData && !saved.vibrating;
    const pausedAt = performance.now();
    let gifWorker = null,
      gifWorkerUrl = null,
      pendingReply = null;
    exportControls.forEach(control => (control.disabled = true));
    viewerControls.classList.add('gif-export-lock');
    viewerControls.inert = true;
    if (viewerControls.contains(document.activeElement)) document.activeElement.blur();
    c3.style.pointerEvents = 'none';
    c3.tabIndex = -1;
    c3.blur();
    ptrs.clear();
    lastPinch = null;
    status.textContent = 'Preparando modos vibracionais…';
    try {
      if (pendingPotential) {
        potentialBuildSerial++;
        cancelPotentialWorker();
      }
      if (raf) {
        cancelAnimationFrame(raf);
        raf = 0;
      }
      if (draw3Queued) {
        cancelAnimationFrame(draw3Queued);
        draw3Queued = 0;
      }
      V.auto = false;
      V.relaxing = false;
      V.vibrating = false;
      V.potentialMode = false;
      $('#potentialLegend').style.display = 'none';
      lastAutoFrame = 0;

      let modesState = activeVibration;
      if (!modesState) {
        V.vibrating = true;
        vibrationBuildSerial++;
        const modes = await runLocalCalculation(
          'vibrations',
          { model },
          {
            onProgress: p => {
              status.textContent = 'Calculando modos vibracionais… ' + p + '%';
            }
          }
        );
        V.vibrating = false;
        if (!modes || !modes.length) throw new Error('Não foram encontrados modos vibracionais internos.');
        modesState = { base: model, modes };
      }
      if (last3D !== model || geomRevision !== revision || latest3DRun !== runSerial)
        throw new Error('A geometria mudou durante a gravação.');

      const scale = 480 / Math.max(1, saved.s3w, saved.s3h);
      const width = Math.max(1, Math.round(saved.s3w * scale)),
        height = Math.max(1, Math.round(saved.s3h * scale));
      const gifTarget = create3DRenderTarget(width, height, width, height, 1, { willReadFrequently: true });
      const fps = GIF_FPS,
        frameCount = GIF_FRAME_COUNT,
        turns = GIF_TURNS;
      const sampleIndices = [...new Set([0, 0.25, 0.5, 0.75, 1].map(t => Math.round((frameCount - 1) * t)))],
        sampleFrames = new Map();
      const renderFrame = frame => {
        const previousAtoms = V.atoms,
          previousBonds = V.bonds,
          previousRotation = V.R;
        try {
          const elapsed = frame / fps;
          setAllModesFrame(modesState, elapsed);
          const angle = (2 * PI * turns * frame) / frameCount;
          V.R = orth(mul(rot3(angle, 0), saved.R));
          draw3(true, gifTarget);
          return gifTarget.context.getImageData(0, 0, width, height).data;
        } finally {
          V.atoms = previousAtoms;
          V.bonds = previousBonds;
          V.R = previousRotation;
        }
      };
      for (let i = 0; i < sampleIndices.length; i++) {
        if (last3D !== model || geomRevision !== revision || latest3DRun !== runSerial)
          throw new Error('A geometria mudou durante a gravação.');
        sampleFrames.set(sampleIndices[i], renderFrame(sampleIndices[i]));
        status.textContent = 'Ajustando paleta de cores… amostra ' + (i + 1) + ' de ' + sampleIndices.length;
        await new Promise(resolve => setTimeout(resolve, 0));
      }
      const created = makeGifWorker();
      gifWorker = created.worker;
      gifWorkerUrl = created.url;
      gifWorker.onmessage = event => {
        const data = event.data;
        if (!pendingReply) return;
        if (data.type === 'error') {
          const pending = pendingReply;
          pendingReply = null;
          pending.reject(new Error(data.message));
        } else if (data.type === pendingReply.type) {
          const pending = pendingReply;
          pendingReply = null;
          pending.resolve(data);
        }
      };
      gifWorker.onerror = event => {
        event.preventDefault();
        if (pendingReply) {
          const pending = pendingReply;
          pendingReply = null;
          pending.reject(new Error(event.message || 'Falha no codificador de GIF.'));
        }
      };
      const request = (type, message, transfer = []) =>
        new Promise((resolve, reject) => {
          pendingReply = { type, resolve, reject };
          gifWorker.postMessage(message, transfer);
        });
      const samples = sampleIndices.map(index => sampleFrames.get(index).buffer);
      await request('ready', { type: 'init', width, height, samples });
      for (let frame = 0; frame < frameCount; frame++) {
        if (last3D !== model || geomRevision !== revision || latest3DRun !== runSerial)
          throw new Error('A geometria mudou durante a gravação.');
        const rgba = sampleFrames.get(frame) || renderFrame(frame);
        sampleFrames.delete(frame);
        const delay = Math.max(1, Math.round(100 / fps));
        const acknowledged = request('ack', { type: 'frame', index: frame, pixels: rgba.buffer, delay }, [
          rgba.buffer
        ]);
        if (frame % 8 === 0 || frame === frameCount - 1)
          status.textContent = 'Montando GIF… quadro ' + (frame + 1) + ' de ' + frameCount;
        await acknowledged;
        await new Promise(resolve => setTimeout(resolve, 0));
      }
      status.textContent = 'Finalizando o arquivo GIF…';
      const result = await request('complete', { type: 'finish' });
      const turnLabel = GIF_TURNS === 1 ? 'volta' : 'voltas',
        durationLabel = GIF_DURATION_SECONDS.toLocaleString('pt-BR', {
          minimumFractionDigits: 2,
          maximumFractionDigits: 2
        });
      dl(
        'molecula-vibrando-' + GIF_TURNS + '-' + turnLabel + '.gif',
        new Blob([result.buffer], { type: 'image/gif' })
      );
      status.textContent =
        'GIF de ' +
        GIF_TURNS +
        ' ' +
        turnLabel +
        ' exportado (' +
        durationLabel +
        ' s; ' +
        GIF_FPS +
        ' fps).';
    } catch (error) {
      console.error(error);
      status.textContent = error.message || 'Não foi possível exportar o GIF.';
      toast(status.textContent);
    } finally {
      if (gifWorker) gifWorker.terminate();
      if (gifWorkerUrl) URL.revokeObjectURL(gifWorkerUrl);
      const sameModel = last3D === model && geomRevision === revision;
      if (sameModel && saved.vibrating && saved.vibrationState)
        saved.vibrationState.start += performance.now() - pausedAt;
      Object.assign(V, {
        R: saved.R,
        zoom: saved.zoom,
        px: saved.px,
        py: saved.py,
        auto: saved.auto,
        showDipoles: saved.showDipoles,
        showBondAngles: saved.showBondAngles,
        relaxing: sameModel ? saved.relaxing : V.relaxing,
        vibrating: sameModel ? saved.vibrating : V.vibrating
      });
      if (sameModel) {
        Object.assign(V, {
          atoms: saved.atoms,
          bonds: saved.bonds,
          bondAngleTriplets: saved.bondAngleTriplets,
          rad: saved.rad,
          potentialMode: saved.potentialMode,
          potentialData: saved.potentialData,
          potScale: saved.potScale,
          potDielectric: saved.potDielectric
        });
        vibrationState = saved.vibrationState;
        vibrationBase = saved.vibrationBase;
        $('#potentialControls').style.display = saved.potentialControls;
        $('#potentialLegend').style.display = saved.potentialLegend;
        $('#chkPotential').disabled = saved.potentialDisabled;
        $('#info3d').replaceChildren(...saved.info);
      }
      viewerControls.inert = viewerControlsWasInert;
      viewerControls.classList.toggle('gif-export-lock', viewerControlsWasLocked);
      c3.style.pointerEvents = canvasPointerEvents;
      c3.tabIndex = canvasTabIndex;
      draw3();
      exportControls.forEach((control, index) => (control.disabled = exportControlStates[index]));
      if (sameModel && pendingPotential && V.potentialMode) schedulePotentialBuild();
      if ((V.auto && !V.relaxing) || (V.vibrating && vibrationState)) {
        lastAutoFrame = 0;
        loop();
      }
    }
  }
  function setExportMenu(open) {
    const menu = $('#exportMenu'),
      button = $('#btnExport');
    menu.hidden = !open;
    button.setAttribute('aria-expanded', String(open));
    if (open && !$('#expGif').disabled) $('#gifStatus').textContent = '';
  }
  // Submenus 2D e 3D: abrir um fecha o outro.
  const exportGroups = [...document.querySelectorAll('.export-group')];
  for (const group of exportGroups)
    group.onclick = () => {
      const open = group.getAttribute('aria-expanded') !== 'true';
      for (const other of exportGroups) {
        const expanded = other === group && open;
        other.setAttribute('aria-expanded', String(expanded));
        $('#' + other.getAttribute('aria-controls')).hidden = !expanded;
      }
    };
  $('#btnExport').onclick = () => setExportMenu($('#exportMenu').hidden);
  document.addEventListener('pointerdown', event => {
    if (!$('#exportDropdown').contains(event.target)) setExportMenu(false);
  });
  // Escape fecha o menu flutuante aberto (exportar, opções extras do 2D, menus do 3D) e devolve o foco ao seu botão.
  document.addEventListener('keydown', event => {
    if (event.key !== 'Escape' || document.querySelector('dialog[open]')) return;
    const menus = [
      ['btnExport', 'exportMenu', () => setExportMenu(false)],
      ['btnExtras', 'extrasPanel', () => $('#btnExtras').click()],
      ['btnVibrationMenu', 'vibrationPanel', () => set3DMenu('vibration', false)],
      ['btnViewMenu', 'viewPanel', () => set3DMenu('view', false)],
      ['btnPropertiesMenu', 'propertiesPanel', () => set3DMenu('properties', false)]
    ];
    for (const [buttonId, panelId, close] of menus) {
      const panel = $('#' + panelId);
      if (!panel || panel.hidden) continue;
      const hadFocus = panel.contains(document.activeElement);
      close();
      if (hadFocus) $('#' + buttonId).focus();
      event.preventDefault();
    }
  });
  $('#expPng2').onclick = () => {
    download2DPng();
    setExportMenu(false);
  };
  $('#expPng2Caption').onclick = () => {
    download2DPng({ withCaption: true });
    setExportMenu(false);
  };
  $('#expSvg2').onclick = () => {
    download2DSvg();
    setExportMenu(false);
  };
  $('#expPng3').onclick = () => {
    downloadHighQuality3DPng('molecula-3d.png');
    setExportMenu(false);
  };
  $('#expGif').onclick = exportVibrationGif;

  // Desfazer e refazer valem em toda a página; os atalhos de uma tecla só valem com o foco no painel 2D (canvas ou botões dele): fora dali, uma letra digitada ou
  // ditada por reconhecimento de voz não troca a ferramenta sem querer (WCAG 2.1.4).
  document.addEventListener('keydown', e => {
    if (/INPUT|TEXTAREA|SELECT/.test(e.target.tagName) || document.querySelector('dialog[open]')) return;
    const k = e.key.toLowerCase();
    if ((e.ctrlKey || e.metaKey) && k === 'z') {
      e.preventDefault();
      e.shiftKey ? redo() : undo();
      return;
    }
    if ((e.ctrlKey || e.metaKey) && k === 'y') {
      e.preventDefault();
      redo();
      return;
    }
    if (e.ctrlKey || e.metaKey || e.altKey) return;
    if (!$('#panel2d').contains(e.target)) return;
    if (k === 'delete' || k === 'backspace') {
      if (hover) {
        pushUndo();
        if (hover.a) {
          const id = hover.a.id;
          removeAtom(id);
          if (keyboardAtomId === id) keyboardAtomId = null;
        } else if (hover.b) removeBond(hover.b);
        hover = null;
        changed();
      }
      return;
    }
    const em = { c: 'C', n: 'N', o: 'O', s: 'S', p: 'P', f: 'F', l: 'Cl', b: 'Br', i: 'I', h: 'H' };
    if (k === 'v') tool = 'select';
    else if (k === 'd') tool = 'draw';
    else if (k === 'e') tool = 'erase';
    else if ('123'.includes(k) && k.length === 1) {
      bondOrder = +k;
      bondStyle = 'normal';
      if (tool !== 'draw' && tool !== 'atom') tool = 'draw';
    } else if (em[k]) {
      curEl = em[k];
      tool = 'atom';
    } else return;
    refreshUI();
  });

  /* ================= Inicialização ================= */
  function resizeAll() {
    for (const [cv, S] of [
      [c2, S2],
      [c3, S3]
    ]) {
      const r = cv.parentElement.getBoundingClientRect();
      S.dpr = window.devicePixelRatio || 1;
      S.w = r.width;
      S.h = r.height;
      cv.width = Math.max(1, Math.round(r.width * S.dpr));
      cv.height = Math.max(1, Math.round(r.height * S.dpr));
    }
    screen3DTarget.w = S3.w;
    screen3DTarget.h = S3.h;
    screen3DTarget.dpr = S3.dpr;
    if (viewFitPending && S2.w > 0 && S2.h > 0) fitView();
    draw2D();
    draw3();
  }
  let resizeFrame = 0;
  const scheduleCanvasResize = () => {
    if (resizeFrame) return;
    resizeFrame = requestAnimationFrame(() => {
      resizeFrame = 0;
      resizeAll();
    });
  };
  let dprMediaQuery = null;
  const watchDevicePixelRatio = () => {
    if (!window.matchMedia) return;
    if (dprMediaQuery) {
      if (dprMediaQuery.removeEventListener)
        dprMediaQuery.removeEventListener('change', handleDevicePixelRatioChange);
      else if (dprMediaQuery.removeListener) dprMediaQuery.removeListener(handleDevicePixelRatioChange);
    }
    dprMediaQuery = window.matchMedia('(resolution: ' + (window.devicePixelRatio || 1) + 'dppx)');
    if (dprMediaQuery.addEventListener)
      dprMediaQuery.addEventListener('change', handleDevicePixelRatioChange);
    else if (dprMediaQuery.addListener) dprMediaQuery.addListener(handleDevicePixelRatioChange);
  };
  const handleDevicePixelRatioChange = () => {
    scheduleCanvasResize();
    watchDevicePixelRatio();
  };
  window.addEventListener('resize', () => {
    scheduleCanvasResize();
    watchDevicePixelRatio();
  });
  watchDevicePixelRatio();
  const canvasResizeObserver = new ResizeObserver(scheduleCanvasResize);
  $$('main .canvaswrap').forEach(w => canvasResizeObserver.observe(w));
  refreshUI();
  resizeAll();
})();
