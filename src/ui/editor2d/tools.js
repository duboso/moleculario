// O que cada ferramenta do editor 2D faz com a molécula. `changed` é chamada depois de cada edição e `restored`, depois de
// desfazer ou refazer.
import { isCarbeneCenter, isRadical } from '../../modules/chemistry.js';
import { BL, MAX_BONDS, MAX_CHARGE, MAX_LAYOUT_ATOMS } from '../../modules/constants.js';
import { toast } from '../dom.js';
import { RING_SIZE_MESSAGE } from './construction.js';
import { pk } from './molecule.js';

export function createTools({
  model,
  editor,
  view: { toM },
  wedges,
  construction,
  draw,
  canvas,
  changed,
  restored
}) {
  const {
      canAddAtoms,
      canAddBonds,
      addAtom,
      addBond,
      removeAtom,
      removeBond,
      cycleBond,
      pushUndo,
      reindex,
      updateRingCenters,
      clearDrawBondStyle,
      clearStereoForAtom,
      clearExplicitHydrogen,
      hasUnpairedElectron,
      hasCarbeneElectrons
    } = model,
    { setDrawBondStyle, clearManualStereoWedges } = wedges,
    { snapDrawAngle, snapEnd, freeAngle, makeRingPlan, addRing } = construction,
    { draw2D, queueDraw2D, hitAtom } = draw;
  function addDrawBond(a, b, o = editor.bondOrder) {
    const bond = addBond(a, b, o);
    if (bond && editor.bondStyle !== 'normal' && o === 1) setDrawBondStyle(bond, editor.bondStyle, a.id);
    return bond;
  }
  /* Um átomo do elemento ou isótopo escolhido, com a ferramenta de ligação ou a de elemento. */
  function addChosenAtom(x, y) {
    const atom = addAtom(editor.curEl, x, y);
    if (atom && editor.curIsotope) atom.isotope = editor.curIsotope;
    return atom;
  }
  function addSubstituent(a) {
    if (!canAddAtoms() || !canAddBonds()) return false;
    const ang = freeAngle(a, false),
      n = addChosenAtom(a.x + BL * Math.cos(ang), a.y + BL * Math.sin(ang));
    addDrawBond(a, n, editor.bondOrder);
    return true;
  }
  /* Na ponta de uma cadeia, o ângulo que continua o zigue-zague: paralelo à penúltima ligação. Senão, null. */
  function zigzagAngle(end) {
    const others = (atom, ...known) =>
        model.adj
          .get(atom.id)
          .map(edge => model.amap.get(edge.n))
          .filter(other => !known.includes(other)),
      [previous, ...more] = others(end);
    if (!previous || more.length || model.bpair.get(pk(end.id, previous.id)).o === 3) return null;
    const [before, ...branches] = others(previous, end);
    return before && !branches.length ? Math.atan2(previous.y - before.y, previous.x - before.x) : null;
  }
  /* Pelo teclado, a cadeia cresce um carbono por vez, a partir do átomo dado ou do ponto (x, y). Devolve o átomo novo. */
  function extendChain(from, x, y) {
    if (!canAddAtoms() || (from && !canAddBonds())) return null;
    pushUndo();
    const angle = from && (zigzagAngle(from) ?? freeAngle(from, false)),
      added = from
        ? addAtom('C', from.x + BL * Math.cos(angle), from.y + BL * Math.sin(angle))
        : addAtom('C', x, y);
    if (from) addBond(from, added, 1);
    finishEdit();
    return added;
  }
  /* Um radical é o átomo com um hidrogênio a menos (CH₃•, HO•), e um carbeno ou nitreno, com dois. Cada clique tira um H;
     depois do último passo do átomo, a ferramenta os devolve. O desenho não diz se os dois elétrons estão emparelhados
     (singleto) ou não (tripleto). Uma ligação nova no átomo também desfaz o radical (addBond), porque usa o elétron. */
  function stepRadical(atom) {
    const isLastStep =
      hasCarbeneElectrons(atom) ||
      (hasUnpairedElectron(atom) && !(atom._h && isCarbeneCenter({ ...atom, hx: atom._h - 1 }, atom._bonds)));
    if (isLastStep) {
      pushUndo();
      clearExplicitHydrogen(atom);
      changed();
      return;
    }
    const hydrogens = (atom._h || 0) - 1;
    if (
      hydrogens < 0 ||
      !(hasUnpairedElectron(atom) || isRadical(atom.el, atom.q, atom._bonds + hydrogens))
    ) {
      toast('Este átomo não tem hidrogênio para perder e formar um radical.');
      return;
    }
    pushUndo();
    atom.hx = hydrogens;
    // O carbono deixa de ter quatro ligantes.
    clearStereoForAtom(atom.id);
    clearManualStereoWedges(new Set([atom.id]));
    changed();
  }
  /* O fim de um clique ou de uma ligação: sem mudança na molécula, o passo é descartado e nada é recalculado. A segunda
     comparação vale para o que `changed` repõe, como uma carga automática. */
  function finishEdit() {
    if (model.dropUnchangedStep()) return;
    changed();
    model.dropUnchangedStep();
  }
  function onToolUp(d, sx, sy) {
    const [mx, my] = toM(sx, sy);
    if (editor.tool === 'erase') {
      if (d.ha) {
        pushUndo();
        removeAtom(d.ha.id);
        finishEdit();
      } else if (d.hb) {
        pushUndo();
        removeBond(d.hb);
        finishEdit();
      }
      return;
    }
    if (editor.tool === 'charge+' || editor.tool === 'charge-') {
      if (d.ha) {
        const charge = d.ha.q + (editor.tool === 'charge+' ? 1 : -1);
        if (Math.abs(charge) > MAX_CHARGE) {
          toast('A carga de um átomo está limitada a ' + MAX_CHARGE + (charge > 0 ? '+.' : '−.'));
          return;
        }
        pushUndo();
        clearExplicitHydrogen(d.ha);
        d.ha.q = charge;
        d.ha.qManual = true;
        d.ha.qAuto = false;
        finishEdit();
      }
      return;
    }
    if (editor.tool === 'radical') {
      if (d.ha) stepRadical(d.ha);
      return;
    }
    if (editor.tool === 'ring') {
      if (d.moved) return;
      if (!editor.ringSel.n) return void toast(RING_SIZE_MESSAGE);
      const plan = makeRingPlan(d, mx, my);
      if (!plan) {
        toast('Não foi possível encaixar o anel porque as ligações coincidentes têm ordens incompatíveis.');
        return;
      }
      if (!plan.newAtoms && !plan.newBonds) return;
      if (!canAddAtoms(plan.newAtoms) || !canAddBonds(plan.newBonds)) return;
      pushUndo();
      if (!addRing(plan)) return void model.dropUnchangedStep();
      finishEdit();
      return;
    }
    if (editor.tool === 'draw' || editor.tool === 'atom') {
      const el = editor.curEl;
      if (!d.moved) {
        if (d.ha) {
          if (editor.tool === 'draw' && (!canAddAtoms() || !canAddBonds())) return;
          pushUndo();
          if (editor.tool === 'atom') {
            if (d.ha.el !== el) {
              delete d.ha.hx;
              d.ha.stereo = null;
            }
            d.ha.el = el;
            // O elemento comum tira a marcação.
            if (editor.curIsotope) d.ha.isotope = editor.curIsotope;
            else delete d.ha.isotope;
            if (d.ha.qAuto) {
              d.ha.q = 0;
              d.ha.qAuto = false;
            }
          } else addSubstituent(d.ha);
        } else if (d.hb) {
          if (editor.tool === 'draw') {
            if (editor.bondStyle !== 'normal') {
              if (d.hb.o !== 1) {
                toast('Cunhas e traços só podem ser aplicados a ligações simples.');
                return;
              }
              pushUndo();
              const storedStyle = editor.bondStyle === 'wedge' ? 'solid' : 'hashed',
                centerId =
                  d.hb.stereoStyle === storedStyle && d.hb.stereoFrom
                    ? d.hb.stereoFrom === d.hb.a
                      ? d.hb.b
                      : d.hb.a
                    : d.hb.a;
              setDrawBondStyle(d.hb, editor.bondStyle, centerId);
            } else {
              pushUndo();
              if (d.hb.stereoStyle && editor.bondOrder === 1) clearDrawBondStyle(d.hb);
              else cycleBond(d.hb, editor.bondOrder);
            }
          } else return;
        } else {
          if (!canAddAtoms()) return;
          pushUndo();
          addChosenAtom(mx, my);
        }
        finishEdit();
        return;
      }
      const endBefore = hitAtom(sx, sy),
        newAtoms = (d.ha ? 0 : 1) + (!endBefore || endBefore === d.ha ? 1 : 0);
      const needsBond =
        !endBefore || endBefore === d.ha || !d.ha || !model.bpair.has(pk(d.ha.id, endBefore.id));
      if (!canAddAtoms(newAtoms) || (needsBond && !canAddBonds())) return;
      pushUndo();
      let start = d.ha;
      if (!start) {
        const [x0, y0] = toM(d.sx, d.sy);
        start = addChosenAtom(x0, y0);
      }
      const end = hitAtom(sx, sy);
      if (end && end !== start) addDrawBond(start, end, editor.bondOrder);
      else {
        const p = snapEnd(start, mx, my),
          n = addChosenAtom(p[0], p[1]);
        addDrawBond(start, n, editor.bondOrder);
      }
      finishEdit();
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
    model.revision++;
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
  /* Guarda o estado antes da primeira mudança de um arrasto. */
  function rememberGestureUndo(d) {
    d.snapshot = model.snapshot();
    pushUndo();
    d.pushed = true;
  }
  function rollbackDrag() {
    if (editor.drag?.snapshot) model.rollback(editor.drag.snapshot);
    editor.drag = null;
    editor.hover = null;
    canvas.classList.remove('is-rotating-view');
    draw2D();
  }
  function undo() {
    if (!model.undo()) return;
    editor.drag = null;
    changed({ doubleBonds: 'accept' });
    restored();
  }
  function redo() {
    if (!model.redo()) return;
    editor.drag = null;
    changed({ doubleBonds: 'accept' });
    restored();
  }
  return Object.freeze({
    addDrawBond,
    finishEdit,
    extendChain,
    onToolUp,
    updateChainDrag,
    rememberGestureUndo,
    rollbackDrag,
    undo,
    redo
  });
}
