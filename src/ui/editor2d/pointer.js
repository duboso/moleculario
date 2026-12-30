// Mouse, caneta e toque no canvas do editor 2D.
import { MAX_BONDS, MAX_LAYOUT_ATOMS } from '../../modules/constants.js';
import { normalizedWheelDelta, toast } from '../dom.js';

// Distância, em px, que separa um arrasto de um clique com tremor: ao mover um átomo e nas ferramentas de desenho.
const DRAG_DISTANCE = { move: 4, tool: 6 };
const isDragged = ({ type, sx, sy }, x, y) => Math.hypot(x - sx, y - sy) > DRAG_DISTANCE[type];

export function bindPointer({
  model,
  editor,
  canvas,
  view: { view, toM, transformViewBetween },
  wedges,
  draw,
  tools,
  changed
}) {
  const { addAtom, reindex, updateRingCenters } = model,
    { clearManualStereoWedgesForAtomMove } = wedges,
    { draw2D, queueDraw2D, hitTarget, holdGrid } = draw,
    { onToolUp, updateChainDrag, rememberGestureUndo, rollbackDrag } = tools;
  // Pontos de toque ativos; com dois, a pinça move e amplia a vista.
  const touchPointers = new Map();
  let pinchGesture = null;
  function pointerPosition(e) {
    const r = canvas.getBoundingClientRect();
    return [e.clientX - r.left, e.clientY - r.top];
  }
  function startTouchPinch() {
    const ids = [...touchPointers.keys()].slice(0, 2);
    if (ids.length < 2) return;
    rollbackDrag();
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
  canvas.addEventListener('contextmenu', e => e.preventDefault());
  canvas.addEventListener('pointerdown', e => {
    canvas.setPointerCapture(e.pointerId);
    const [sx, sy] = pointerPosition(e);
    if (e.pointerType === 'touch') {
      touchPointers.set(e.pointerId, { x: sx, y: sy });
      if (pinchGesture) return;
      if (touchPointers.size >= 2) {
        startTouchPinch();
        return;
      }
    }
    const { a: ha, b: hb } = hitTarget(sx, sy);
    editor.keyboardAtomId = ha ? ha.id : null;
    editor.keyboardBondStartId = null;
    if (e.button === 1 || e.button === 2 || (editor.tool === 'select' && !ha)) {
      editor.drag = { type: 'pan', sx, sy, vx: view.x, vy: view.y };
      return;
    }
    if (e.button !== 0) return;
    if (editor.tool === 'rotate') {
      editor.drag = { type: 'rotate', sx, sy, rotation: view.r };
      canvas.classList.add('is-rotating-view');
      return;
    }
    if (editor.tool === 'chain') {
      if (model.mol.atoms.length >= MAX_LAYOUT_ATOMS) {
        toast('A estrutura está limitada a ' + MAX_LAYOUT_ATOMS + ' átomos no editor 2D.');
        return;
      }
      if (model.mol.bonds.length >= MAX_BONDS) {
        toast('A estrutura está limitada a ' + MAX_BONDS + ' ligações.');
        return;
      }
      const [mx, my] = toM(sx, sy),
        initialAtomCount = model.mol.atoms.length,
        rootIsNew = !ha;
      let anchor = ha || { x: mx, y: my };
      editor.drag = {
        type: 'chain',
        anchor,
        chainStartX: anchor.x,
        chainStartY: anchor.y,
        chainAtoms: [],
        maxNew: Math.min(
          MAX_LAYOUT_ATOMS - initialAtomCount - (rootIsNew ? 1 : 0),
          MAX_BONDS - model.mol.bonds.length
        ),
        rootIsNew,
        cur: [sx, sy],
        pushed: false,
        limitNotified: false
      };
      if (rootIsNew) {
        rememberGestureUndo(editor.drag);
        anchor = addAtom('C', mx, my);
        editor.drag.anchor = anchor;
        editor.drag.chainStartX = anchor.x;
        editor.drag.chainStartY = anchor.y;
        model.revision++;
      }
      if (rootIsNew) {
        reindex();
        draw2D();
      }
      return;
    }
    editor.drag = { type: 'tool', sx, sy, ha, hb, moved: false, cur: [sx, sy] };
    if (editor.tool === 'select' && ha) {
      const [mx, my] = toM(sx, sy);
      editor.drag.type = 'move';
      editor.drag.ox = ha.x - mx;
      editor.drag.oy = ha.y - my;
      editor.drag.pushed = false;
    }
  });
  canvas.addEventListener('pointermove', e => {
    editor.angleSnapReleased = e.shiftKey;
    const [sx, sy] = pointerPosition(e);
    editor.pointer = e.pointerType === 'touch' ? null : [sx, sy];
    if (e.pointerType === 'touch' && touchPointers.has(e.pointerId)) {
      touchPointers.set(e.pointerId, { x: sx, y: sy });
      if (pinchGesture) {
        if (pinchGesture.ids.includes(e.pointerId)) updateTouchPinch();
        return;
      }
    }
    if (!editor.drag) {
      const { a: ha, b: hb } = hitTarget(sx, sy);
      if (!editor.hover || editor.hover.a !== ha || editor.hover.b !== hb) {
        editor.hover = ha || hb ? { a: ha, b: hb } : null;
        queueDraw2D();
      }
      // A prévia do anel acompanha o mouse.
      if (editor.tool === 'ring') queueDraw2D();
      return;
    }
    if (editor.drag.type === 'pan') {
      const dx = sx - editor.drag.sx,
        dy = sy - editor.drag.sy,
        c = Math.cos(view.r),
        s = Math.sin(view.r);
      view.x = editor.drag.vx + dx * c + dy * s;
      view.y = editor.drag.vy - dx * s + dy * c;
      queueDraw2D();
    } else if (editor.drag.type === 'rotate') {
      view.r = editor.drag.rotation + (sx - editor.drag.sx) * 0.01;
      queueDraw2D();
    } else if (editor.drag.type === 'chain') {
      updateChainDrag(editor.drag, sx, sy);
    } else if (editor.drag.type === 'move') {
      if (!editor.drag.pushed && !isDragged(editor.drag, sx, sy)) return;
      model.revision++;
      if (!editor.drag.pushed) rememberGestureUndo(editor.drag);
      holdGrid();
      const [mx, my] = toM(sx, sy);
      editor.drag.ha.x = mx + editor.drag.ox;
      editor.drag.ha.y = my + editor.drag.oy;
      updateRingCenters();
      queueDraw2D();
    } else {
      editor.drag.cur = [sx, sy];
      if (isDragged(editor.drag, sx, sy)) editor.drag.moved = true;
      if (editor.drag.moved || editor.tool === 'ring') queueDraw2D();
    }
  });
  canvas.addEventListener('pointerup', e => {
    editor.angleSnapReleased = e.shiftKey;
    const [sx, sy] = pointerPosition(e);
    if (e.pointerType === 'touch' && touchPointers.has(e.pointerId)) {
      touchPointers.set(e.pointerId, { x: sx, y: sy });
      if (pinchGesture) {
        const endedPinch = pinchGesture.ids.includes(e.pointerId);
        if (endedPinch) updateTouchPinch();
        touchPointers.delete(e.pointerId);
        if (endedPinch) pinchGesture = null;
        editor.hover = null;
        draw2D();
        return;
      }
      touchPointers.delete(e.pointerId);
    }
    if (!editor.drag) return;
    const d = editor.drag;
    editor.drag = null;
    canvas.classList.remove('is-rotating-view');
    if (d.type === 'move') {
      if (d.pushed) {
        clearManualStereoWedgesForAtomMove(d.ha.id);
        changed({ reindexStructure: false });
      }
    } else if (d.type === 'chain') {
      updateChainDrag(d, sx, sy);
      if (d.pushed) {
        changed({ reindexStructure: false });
        model.dropUnchangedStep();
      }
    } else if (d.type === 'tool') {
      d.moved = isDragged(d, sx, sy);
      onToolUp(d, sx, sy);
    }
    editor.hover = null;
    draw2D();
  });
  const cancel2DPointer = e => {
    if (e && e.pointerType === 'touch') touchPointers.delete(e.pointerId);
    if (pinchGesture) {
      if (!e || pinchGesture.ids.includes(e.pointerId)) pinchGesture = null;
      editor.hover = null;
      draw2D();
      return;
    }
    if (!editor.drag) return;
    const moved = editor.drag.type === 'move' && editor.drag.pushed,
      movedAtomId = moved && editor.drag.ha ? editor.drag.ha.id : null,
      chainChanged = editor.drag.type === 'chain' && editor.drag.pushed;
    editor.drag = null;
    editor.hover = null;
    canvas.classList.remove('is-rotating-view');
    if (chainChanged) changed({ reindexStructure: false });
    else if (moved) {
      clearManualStereoWedgesForAtomMove(movedAtomId);
      changed({ reindexStructure: false });
    }
    draw2D();
  };
  canvas.addEventListener('pointercancel', cancel2DPointer);
  canvas.addEventListener('lostpointercapture', cancel2DPointer);
  canvas.addEventListener('pointerleave', () => {
    editor.pointer = null;
    if (!editor.drag && (editor.hover || editor.tool === 'ring')) {
      editor.hover = null;
      draw2D();
    }
  });
  canvas.addEventListener(
    'wheel',
    e => {
      e.preventDefault();
      const [sx, sy] = pointerPosition(e);
      const f = Math.exp(-normalizedWheelDelta(e) * 0.0015);
      transformViewBetween(sx, sy, sx, sy, f);
      draw2D();
    },
    { passive: false }
  );

  /* ================= Shift: ângulo livre ================= */
  function setAngleSnapReleased(released) {
    if (released === editor.angleSnapReleased) return;
    editor.angleSnapReleased = released;
    if (!editor.drag) return;
    if (editor.drag.type === 'chain' && editor.drag.cur)
      updateChainDrag(editor.drag, editor.drag.cur[0], editor.drag.cur[1]);
    else if (editor.drag.type === 'tool' && editor.drag.moved) queueDraw2D();
  }
  document.addEventListener('keydown', e => {
    if (e.key === 'Shift') setAngleSnapReleased(true);
  });
  document.addEventListener('keyup', e => {
    if (e.key === 'Shift') setAngleSnapReleased(false);
  });
  window.addEventListener('blur', () => setAngleSnapReleased(false));
}
